"""Kahe genoomi võrdlus v2: KING sugulusaste, paneelimarkerite kõrvutus, Mendeli pärandumise simulaator,
kogu genoomi võrguvaba ClinVar paari retsessiivse kandluse sõel (--carrier-screen), CPIC kõrvutus ja
valikuline polügeensete skooride (--pgs) võrdlus.
"""
from __future__ import annotations

import datetime as dt
import html
import json
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Optional

from . import REF_DIR
from .clinvar import run_clinvar_screen
from .formats import BASES, align_panel_call, iter_dna_variants, norm_chrom, parse_vcf_gt, scan_raw_vcf
from .i18n import ALERT_EN, REL_EN, fmt_num, fmt_pct, tr_gene_label, tr_pgs_label, tr_pgx_diplotype, tr_pgx_phenotype
from .pgs import prepare_pgs_models, score_pgs_models
from .pgx import evaluate_pgx_cpic


def _normalize_gt_pair(alleles_str: str) -> Optional[tuple[str, str]]:
    parts = [a.upper() for a in alleles_str.split("/") if a in BASES]
    if len(parts) != 2:
        return None
    return tuple(sorted(parts))  # type: ignore


def _punnett_probs(g1: tuple[str, str], g2: tuple[str, str], ea: str) -> dict[str, float]:
    """Täpsed Mendeli tõenäosused (0, 1 või 2 koopia saamine efekti-alleelist ea)."""
    counts = {0: 0, 1: 0, 2: 0}
    for a in g1:
        for b in g2:
            c = (1 if a == ea else 0) + (1 if b == ea else 0)
            counts[c] += 1
    return {"0_koopiat_pct": counts[0] * 25.0, "1_koopia_pct": counts[1] * 25.0, "2_koopiat_pct": counts[2] * 25.0}


def _collect_plp_by_gene(cv_res: dict[str, Any]) -> dict[str, list[dict]]:
    by_g: dict[str, list[dict]] = defaultdict(list)
    for rec in cv_res.get("acmg_sf_v32_pathogenic", []) + cv_res.get("pathogenic_or_likely", []):
        for g in str(rec.get("gene", "")).split(","):
            gn = g.strip().upper()
            if gn and gn != "—":
                by_g[gn].append(rec)
    return by_g


def _run_couple_clinvar_carrier_screen(
    vcf1: Path,
    vcf2: Path,
    build: str,
    ref_dir: Path,
    s1: str,
    s2: str,
    sample1_name: Optional[str] = None,
    sample2_name: Optional[str] = None,
) -> tuple[dict[str, Any], Optional[dict[str, Any]], Optional[dict[str, Any]]]:
    """Skaneerib MÕLEMAD genoomid 342k+ ClinVar P/LP indeksi vastu ja tuvastab ühised retsessiivse kandluse geenipaarid."""
    b_norm = "GRCh38" if str(build).upper() in ("GRCH38", "HG38") else "GRCh37"
    idx_path = ref_dir / f"clinvar_path_{b_norm.lower()}.tsv.gz"
    if not idx_path.exists():
        return {"status": "indeks_puudu", "build": b_norm, "shared_carrier_genes": []}, None, None

    cv1 = run_clinvar_screen(vcf1, b_norm, ref_dir, sample_id=s1, sample_name=sample1_name)
    cv2 = run_clinvar_screen(vcf2, b_norm, ref_dir, sample_id=s2, sample_name=sample2_name)
    if cv1.get("status") != "ok" or cv2.get("status") != "ok":
        return {"status": "viga", "build": b_norm, "shared_carrier_genes": []}, cv1, cv2

    g1 = _collect_plp_by_gene(cv1)
    g2 = _collect_plp_by_gene(cv2)
    shared_genes = sorted(set(g1.keys()) & set(g2.keys()))

    pairs = []
    for gene in shared_genes:
        v1_list = g1[gene]
        v2_list = g2[gene]
        v1_ids = {(r["chrom"], r["pos"], r["cv_ref"], r["cv_alt"]) for r in v1_list}
        v2_ids = {(r["chrom"], r["pos"], r["cv_ref"], r["cv_alt"]) for r in v2_list}
        same_var = bool(v1_ids & v2_ids)
        conds = sorted({r["condition"] for r in (v1_list + v2_list) if r.get("condition") and r["condition"] != "not provided"})
        is_acmg = any(r.get("acmg_sf_v32") for r in (v1_list + v2_list))
        p1_str = "; ".join(f"{r['rsid']} ({r['alleles']}, {r['clnsig']})" for r in v1_list[:4])
        p2_str = "; ".join(f"{r['rsid']} ({r['alleles']}, {r['clnsig']})" for r in v2_list[:4])
        note_et = (
            "Mõlemad partnerid kannavad SAMAS geenis patogeenset/tõenäoliselt patogeenset varianti "
            + ("(sama variant — 25% homosügootsuse risk retsessiivse pärandumise korral)." if same_var else "(erinevad variandid — 25% liit-heterosügootsuse risk retsessiivse pärandumise korral).")
            + " Soovitatav kliinilise geneetiku konsultatsioon enne pereplaneerimist."
        )
        note_en = (
            "Both partners carry a Pathogenic/Likely Pathogenic variant in the SAME gene "
            + ("(identical variant — 25% homozygosity risk if autosomal recessive)." if same_var else "(distinct variants — 25% compound-heterozygosity risk if autosomal recessive).")
            + " Clinical genetics counseling recommended before family planning."
        )
        pairs.append({
            "gene": gene,
            "is_acmg": is_acmg,
            "same_variant": same_var,
            "conditions": conds[:4],
            "partner1_summary": p1_str,
            "partner2_summary": p2_str,
            "partner1_variants": v1_list,
            "partner2_variants": v2_list,
            "risk_note_et": note_et,
            "risk_note_en": note_en,
        })

    pairs.sort(key=lambda x: (0 if x["is_acmg"] else 1, x["gene"]))
    summary = {
        "status": "ok",
        "build": b_norm,
        "index_variants": cv1.get("index_variants", 0),
        "partner1_plp_count": cv1.get("acmg_sf_v32_count", 0) + cv1.get("pathogenic_other_count", 0),
        "partner2_plp_count": cv2.get("acmg_sf_v32_count", 0) + cv2.get("pathogenic_other_count", 0),
        "shared_carrier_gene_count": len(pairs),
        "shared_carrier_genes": pairs,
    }
    return summary, cv1, cv2


def _build_pgx_side_by_side(
    panel_markers: list[dict],
    ph1: dict[int, dict],
    ph2: dict[int, dict],
    align_panel_fn: Callable,
    s1: str,
    s2: str,
    cv1: Optional[dict[str, Any]],
    cv2: Optional[dict[str, Any]],
) -> list[dict[str, Any]]:
    def to_panel_rows(ph: dict[int, dict]) -> list[dict]:
        rows = []
        for idx, m in enumerate(panel_markers):
            if idx not in ph:
                continue
            call = align_panel_fn(m, ph[idx])
            rows.append({"rsid": m["rsid"], "source": "RAW", "alleles": call["alleles"]})
        return rows

    pgx1 = evaluate_pgx_cpic(to_panel_rows(ph1), sample_id=s1, clinvar_res=cv1)
    pgx2 = evaluate_pgx_cpic(to_panel_rows(ph2), sample_id=s2, clinvar_res=cv2)
    m1 = {g["gene"]: g for g in pgx1["genes"]}
    m2 = {g["gene"]: g for g in pgx2["genes"]}
    all_genes = sorted(set(m1.keys()) | set(m2.keys()))
    rank = {"PUNANE": 0, "KOLLANE": 1, "ROHELINE": 2}
    rows = []
    for g in all_genes:
        r1, r2 = m1.get(g), m2.get(g)
        rows.append({
            "gene": g,
            "s1_alert": r1["alert"] if r1 else "—",
            "s1_diplotype": r1["diplotype"] if r1 else "—",
            "s1_phenotype": r1["phenotype"] if r1 else "—",
            "s2_alert": r2["alert"] if r2 else "—",
            "s2_diplotype": r2["diplotype"] if r2 else "—",
            "s2_phenotype": r2["phenotype"] if r2 else "—",
            "differs": (r1["diplotype"] if r1 else "") != (r2["diplotype"] if r2 else ""),
        })
    rows.sort(key=lambda x: (min(rank.get(x["s1_alert"], 9), rank.get(x["s2_alert"], 9)), 0 if x["differs"] else 1, x["gene"]))
    return rows


def _run_pgs_side_by_side(
    vcf1: Path,
    vcf2: Path,
    build: str,
    pgs_ids: Optional[list[str]],
    sample1_name: Optional[str],
    sample2_name: Optional[str],
) -> list[dict[str, Any]]:
    prepared = prepare_pgs_models(pgs_ids, build=build, offline=True)
    pgs_targets: dict[str, set[int]] = defaultdict(set)
    pgs_rsids: set[str] = set()
    for m in prepared:
        for v in m["variants"]:
            pgs_targets[v["chrom"]].add(v["pos"])
            if v["rsid"]:
                pgs_rsids.add(v["rsid"])
    raw1 = scan_raw_vcf(vcf1, build, pgs_targets=pgs_targets, pgs_rsids=pgs_rsids, sample_name=sample1_name)
    raw2 = scan_raw_vcf(vcf2, build, pgs_targets=pgs_targets, pgs_rsids=pgs_rsids, sample_name=sample2_name)
    res1 = score_pgs_models(prepared, raw1, None)
    res2 = score_pgs_models(prepared, raw2, None)
    m2 = {m["pgs_id"]: m for m in res2["models"]}
    out = []
    for m1 in res1["models"]:
        pid = m1["pgs_id"]
        o2 = m2.get(pid)
        if not o2:
            continue
        p1 = m1["stats_est"]["pct"]
        p2 = o2["stats_est"]["pct"]
        out.append({
            "pgs_id": pid,
            "label_et": m1["label_et"],
            "group": m1.get("group", "Muu"),
            "polarity": m1.get("polarity", "neutral"),
            "s1_pct": p1,
            "s1_z": m1["stats_est"]["z"],
            "s1_n": m1["stats_est"]["n"],
            "s2_pct": p2,
            "s2_z": o2["stats_est"]["z"],
            "s2_n": o2["stats_est"]["n"],
            "delta_pct": round(p1 - p2, 1),
        })
    return out


def compare_two_genomes(
    vcf1: Path,
    vcf2: Path,
    panel_markers: list[dict],
    build: str,
    open_text_fn: Optional[Callable] = None,
    norm_chrom_fn: Optional[Callable] = None,
    parse_gt_fn: Optional[Callable] = None,
    align_panel_fn: Optional[Callable] = None,
    out_dir: Optional[Path] = None,
    ref_dir: Optional[Path] = None,
    lang: str = "et",
    carrier_screen: bool = True,
    compare_pgs: bool = False,
    pgs_ids: Optional[list[str]] = None,
    sample1_name: Optional[str] = None,
    sample2_name: Optional[str] = None,
) -> dict[str, Any]:
    """Võrdleb kahte genoomi (toetab ristvorminguid, kogu genoomi ClinVar paari kandlussõela, CPIC-i ja PGS-i)."""
    norm_c = norm_chrom_fn or norm_chrom
    align_fn = align_panel_fn or align_panel_call
    odir = out_dir or Path(".")
    odir.mkdir(parents=True, exist_ok=True)
    auto_set = {str(i) for i in range(1, 23)}
    pos_key = "pos38" if build == "GRCh38" else "pos37"
    p_by_rs = {m["rsid"]: idx for idx, m in enumerate(panel_markers)}
    p_by_pos: dict[tuple[str, int], int] = {}
    for idx, m in enumerate(panel_markers):
        pv = m.get(pos_key) or m.get("pos37")
        if pv:
            p_by_pos[(norm_c(m["chrom"]), int(pv))] = idx
    rdir = ref_dir or REF_DIR

    def load_compact(vp: Path, sname: Optional[str]) -> tuple[str, dict[tuple[str, int], tuple[str, str]], dict[int, dict]]:
        sid = vp.stem
        auto_gts: dict[tuple[str, int], tuple[str, str]] = {}
        panel_hits: dict[int, dict] = {}
        for kind, payload in iter_dna_variants(vp, rdir, sample_name=sname):
            if kind == "META":
                sid = payload["sample_id"]
                continue
            ch, pos, rsid, ref, alt, ginfo = payload
            if ginfo["is_miss"]:
                continue
            pair = _normalize_gt_pair(ginfo["alleles"])
            if ch in auto_set and pair is not None:
                auto_gts[(ch, pos)] = pair
            idx = p_by_rs.get(rsid)
            if idx is None:
                idx = p_by_pos.get((ch, pos))
            if idx is not None and idx not in panel_hits:
                panel_hits[idx] = {
                    "chrom": ch, "pos": pos, "rsid": rsid, "ref": ref, "alt": alt,
                    "gt": ginfo["gt"], "alleles": ginfo["alleles"], "max_gp": 1.0,
                }
        return sid, auto_gts, panel_hits

    print("  Loading genome 1..." if lang == "en" else "  Loen 1. genoomi...")
    s1, gt1, ph1 = load_compact(vcf1, sample1_name)
    print("  Loading genome 2..." if lang == "en" else "  Loen 2. genoomi...")
    s2, gt2, ph2 = load_compact(vcf2, sample2_name)
    if s1 == s2:
        s1, s2 = f"{s1}_1", f"{s2}_2"

    # 1. KING-robust sugulusaste + IBS0/1/2
    shared_keys = gt1.keys() & gt2.keys()
    n_shared = len(shared_keys)
    ibs0 = ibs1 = ibs2 = het1 = het2 = both_het = 0
    for k in shared_keys:
        a1, b1 = gt1[k]
        a2, b2 = gt2[k]
        h1 = (a1 != b1)
        h2 = (a2 != b2)
        if h1:
            het1 += 1
        if h2:
            het2 += 1
        if h1 and h2:
            both_het += 1
        if (a1, b1) == (a2, b2):
            ibs2 += 1
        elif a1 in (a2, b2) or b1 in (a2, b2):
            ibs1 += 1
        else:
            ibs0 += 1

    min_het = min(het1, het2)
    if min_het > 0 and (het1 + het2) > 0:
        phi = (both_het - 2 * ibs0) / (het1 + het2) + 0.5 - 0.25 * (het1 + het2) / min_het
    else:
        phi = 0.0
    ibs0_rate = ibs0 / n_shared if n_shared else 0.0

    if phi >= 0.354:
        rel_et = "Identne genoom / ühemunakaksikud"
    elif phi >= 0.177:
        rel_et = "1. astme sugulus: vanem – laps" if ibs0_rate < 0.005 else "1. astme sugulus: õde – vend"
    elif phi >= 0.0884:
        rel_et = "2. astme sugulus (vanavanem / onu-tädi / poolõde-vend)"
    elif phi >= 0.0442:
        rel_et = "3. astme sugulus (nõbu)"
    else:
        rel_et = "Mittesugulased (või kaugem kui 3. aste)"

    # 2. Paneelimarkerite kõrvutus + Mendeli pärandumine
    diffs = []
    shared_notable = []
    offspring_table = []
    recessive_alerts = []

    for idx, m in enumerate(panel_markers):
        c1 = align_fn(m, ph1[idx]) if idx in ph1 else None
        c2 = align_fn(m, ph2[idx]) if idx in ph2 else None
        if not c1 or not c2:
            continue
        p1 = _normalize_gt_pair(c1["alleles"])
        p2 = _normalize_gt_pair(c2["alleles"])
        same = (c1["alt_count"] == c2["alt_count"])
        ci = m.get("clin_interp")
        desc_en = m.get("desc_en") or m.get("desc", "")
        lbl_et = ci["label_et"] if ci else m.get("desc", "")
        lbl_en = (ci.get("label_en") or desc_en) if ci else desc_en
        row = {
            "rsid": m["rsid"], "gene": m.get("gene", ""), "topic": m["topic"],
            "ref": m["ref"], "alt": m["alt"], "desc": m.get("desc", ""), "desc_en": desc_en,
            "sample1_alleles": c1["alleles"], "sample1_alt": c1["alt_count"],
            "sample2_alleles": c2["alleles"], "sample2_alt": c2["alt_count"],
            "same": same,
            "priority": ci["priority"] if ci else 3,
            "label_et": lbl_et,
            "label_en": lbl_en,
        }
        if not same:
            diffs.append(row)
        elif ci and c1["alt_count"] >= 1:
            shared_notable.append(row)

        if p1 and p2 and (ci or m["topic"] == "parilikud_kandlusvariandid"):
            ea = ci["ea"] if ci else m["alt"]
            probs = _punnett_probs(p1, p2, ea)
            o_rec = {
                "rsid": m["rsid"], "gene": m.get("gene", ""), "label_et": lbl_et, "label_en": lbl_en,
                "ea": ea, "sample1": c1["alleles"], "sample2": c2["alleles"], **probs,
            }
            if ci:
                offspring_table.append(o_rec)
            if m["topic"] == "parilikud_kandlusvariandid" and probs["2_koopiat_pct"] > 0:
                recessive_alerts.append(o_rec)

    diffs.sort(key=lambda x: (x["priority"], x["topic"], x["gene"]))
    offspring_table.sort(key=lambda x: (-x["2_koopiat_pct"], -x["1_koopia_pct"], x["gene"]))

    # 3. Kogu genoomi võrguvaba ClinVar paari retsessiivse kandluse sõel
    cv_carrier: dict[str, Any] = {"status": "disabled", "shared_carrier_gene_count": 0, "shared_carrier_genes": []}
    cv1 = cv2 = None
    if carrier_screen:
        print("  Screening both genomes against offline ClinVar P/LP index..." if lang == "en" else "  Sõelun mõlemat genoomi võrguvaba ClinVar P/LP indeksi vastu...")
        cv_carrier, cv1, cv2 = _run_couple_clinvar_carrier_screen(
            vcf1, vcf2, build, rdir, s1, s2, sample1_name=sample1_name, sample2_name=sample2_name,
        )

    # 4. CPIC v2 farmakogeneetika kõrvutus
    pgx_cmp = _build_pgx_side_by_side(panel_markers, ph1, ph2, align_fn, s1, s2, cv1, cv2)

    # 5. Valikuline PGS skooride kõrvutus (--pgs)
    pgs_cmp: list[dict[str, Any]] = []
    if compare_pgs:
        print("  Scoring PGS models on both genomes..." if lang == "en" else "  Arvutan PGS skoore mõlemale genoomile...")
        pgs_cmp = _run_pgs_side_by_side(vcf1, vcf2, build, pgs_ids, sample1_name, sample2_name)

    res = {
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "build": build,
        "sample1": s1, "sample2": s2,
        "kinship": {
            "shared_autosomal_snps": n_shared,
            "ibs0": ibs0, "ibs1": ibs1, "ibs2": ibs2,
            "ibs0_pct": round(100.0 * ibs0_rate, 3),
            "ibs2_pct": round(100.0 * ibs2 / n_shared, 2) if n_shared else 0.0,
            "king_kinship_phi": round(phi, 4),
            "relationship_et": rel_et,
        },
        "panel_compared_count": sum(1 for i in range(len(panel_markers)) if i in ph1 and i in ph2),
        "panel_diff_count": len(diffs),
        "recessive_pair_alerts": recessive_alerts,
        "clinvar_carrier_screen": cv_carrier,
        "pgx_comparison": pgx_cmp,
        "pgs_comparison": pgs_cmp,
        "top_differences": diffs[:120],
        "shared_notable": shared_notable[:60],
        "offspring_probabilities": offspring_table,
    }

    (odir / "vordlus_tulemused.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    _write_compare_md_and_html(res, odir, lang=lang)
    return res


def _write_compare_md_and_html(res: dict[str, Any], out_dir: Path, lang: str = "et") -> None:
    en = (lang == "en")
    k = res["kinship"]
    s1, s2 = res["sample1"], res["sample2"]
    rel_lbl = REL_EN.get(k["relationship_et"], k["relationship_et"]) if en else k["relationship_et"]
    cv_c = res.get("clinvar_carrier_screen") or {}
    shared_cv = cv_c.get("shared_carrier_genes") or []
    pgx_cmp = res.get("pgx_comparison") or []
    pgs_cmp = res.get("pgs_comparison") or []

    md = [
        f"# {'Two-Genome Comparison v2' if en else 'Kahe genoomi võrdlus v2'}: {s1} vs {s2}",
        "",
        (
            f"- **Estimated kinship:** **{rel_lbl}** (`KING φ = {k['king_kinship_phi']:+.4f}`, `IBS0 = {k['ibs0_pct']}%`, shared SNPs `{k['shared_autosomal_snps']:,}`)"
            if en else
            f"- **Tuvastatud sugulus:** **{rel_lbl}** (`KING φ = {k['king_kinship_phi']:+.4f}`, `IBS0 = {k['ibs0_pct']}%`, ühiseid SNP-e `{k['shared_autosomal_snps']:,}`)"
        ),
        (
            f"- **Panel markers compared:** {res['panel_compared_count']} (differences: **{res['panel_diff_count']}**)"
            if en else
            f"- **Võrreldud paneelimarkereid:** {res['panel_compared_count']} (erinevaid: **{res['panel_diff_count']}**)"
        ),
        (
            f"- **Whole-genome ClinVar shared recessive carrier genes:** **{len(shared_cv)}** (status: `{cv_c.get('status', 'disabled')}`)"
            if en else
            f"- **Täisgenoomi ClinVar ühised kandlusgeenid (partnerite sõel):** **{len(shared_cv)}** (olek: `{cv_c.get('status', 'disabled')}`)"
        ),
        (
            f"- **Curated panel recessive alerts:** {len(res['recessive_pair_alerts'])}"
            if en else
            f"- **Kureeritud paneeli retsessiivse kandluse paare:** {len(res['recessive_pair_alerts'])}"
        ),
        "",
    ]

    if cv_c.get("status") == "ok":
        md.append("## Whole-Genome ClinVar Couple Recessive Carrier Screen" if en else "## Täisgenoomi ClinVar paari retsessiivse kandluse sõel")
        md.append("")
        if shared_cv:
            md.append(f"| {'Gene' if en else 'Geen'} | {'Match' if en else 'Tüüp'} | {s1} | {s2} | {'Condition(s)' if en else 'Seisund(id)'} |")
            md.append("|---|---|---|---|---|")
            for p in shared_cv:
                mt = ("Same variant" if p["same_variant"] else "Compound het") if en else ("Sama variant" if p["same_variant"] else "Liit-heterosügoot")
                cond_s = ", ".join(p["conditions"]) or "—"
                md.append(f"| **{p['gene']}**{' (ACMG)' if p['is_acmg'] else ''} | {mt} | {p['partner1_summary']} | {p['partner2_summary']} | {cond_s} |")
        else:
            md.append(
                f"_No shared Pathogenic/Likely Pathogenic genes detected across {cv_c.get('index_variants', 0):,} offline ClinVar variants ({s1}: {cv_c.get('partner1_plp_count', 0)} P/LP, {s2}: {cv_c.get('partner2_plp_count', 0)} P/LP)._"
                if en else
                f"_Ühiseid patogeenseid / tõenäoliselt patogeenseid geene ei tuvastatud ({cv_c.get('index_variants', 0):,} ClinVar varianti; {s1}: {cv_c.get('partner1_plp_count', 0)} P/LP, {s2}: {cv_c.get('partner2_plp_count', 0)} P/LP)._"
            )
        md.append("")

    if pgx_cmp:
        md.append("## CPIC Pharmacogenetics Side-by-Side" if en else "## CPIC farmakogeneetika kõrvutus")
        md.append("")
        md.append(f"| {'Gene' if en else 'Geen'} | {s1} | {s2} |")
        md.append("|---|---|---|")
        for g in pgx_cmp:
            a1 = ALERT_EN.get(g["s1_alert"], g["s1_alert"]) if en else g["s1_alert"]
            a2 = ALERT_EN.get(g["s2_alert"], g["s2_alert"]) if en else g["s2_alert"]
            d1 = tr_pgx_diplotype(g["s1_diplotype"], lang)
            d2 = tr_pgx_diplotype(g["s2_diplotype"], lang)
            p1 = tr_pgx_phenotype(g["s1_phenotype"], lang)
            p2 = tr_pgx_phenotype(g["s2_phenotype"], lang)
            md.append(f"| **{g['gene']}** | **{a1}** {d1} ({p1}) | **{a2}** {d2} ({p2}) |")
        md.append("")

    if pgs_cmp:
        md.append("## Polygenic Risk Scores (PGS) Side-by-Side (gnomAD EST)" if en else "## Polügeensete skooride (PGS) kõrvutus (gnomAD EST)")
        md.append("")
        md.append(f"| {'Model' if en else 'Mudel'} | {'Trait' if en else 'Tunnus'} | {s1} EST % (Z) | {s2} EST % (Z) | Δ % |")
        md.append("|---|---|---:|---:|---:|")
        for r in pgs_cmp:
            lbl = tr_pgs_label(r, lang)
            md.append(
                f"| `{r['pgs_id']}` | **{lbl}** | {fmt_pct(r['s1_pct'], lang)} ({r['s1_z']:+.2f}) | "
                f"{fmt_pct(r['s2_pct'], lang)} ({r['s2_z']:+.2f}) | {r['delta_pct']:+.1f}% |"
            )
        md.append("")

    md += [
        "## Key Clinical Marker Differences" if en else "## Peamised erinevused kliinilistes markerites",
        "",
        f"| {'Gene' if en else 'Geen'} | rsID | {s1} | {s2} | {'Description' if en else 'Selgitus'} |",
        "|---|---|---|---|---|",
    ]
    for r in res["top_differences"][:45]:
        desc = (r.get("desc_en") or r["desc"]) if en else r["label_et"]
        g_disp = tr_gene_label(r["gene"], lang)
        md.append(f"| **{g_disp}** | `{r['rsid']}` | **{r['sample1_alleles']}** | **{r['sample2_alleles']}** | {desc[:85]} |")
    md += [
        "",
        "## Mendelian Offspring Inheritance Probabilities" if en else "## Pärandumise tõenäosused (Mendeli simulaator)",
        "",
        f"| {'Gene' if en else 'Geen'} | {'Marker' if en else 'Marker'} | {s1} | {s2} | {'0 copies' if en else '0 koopiat'} | {'1 copy' if en else '1 koopia'} | {'2 copies' if en else '2 koopiat'} |",
        "|---|---|---|---|---:|---:|---:|",
    ]
    for o in res["offspring_probabilities"][:40]:
        olbl = (o.get("label_en") or o["label_et"]) if en else o["label_et"]
        g_disp = tr_gene_label(o["gene"], lang)
        md.append(
            f"| **{g_disp}** | {olbl[:45]} (`{o['ea']}`) | {o['sample1']} | {o['sample2']} | "
            f"{o['0_koopiat_pct']:.0f}% | {o['1_koopia_pct']:.0f}% | **{o['2_koopiat_pct']:.0f}%** |"
        )
    (out_dir / "vordlus_kokkuvote.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    # HTML output
    def badge(alert: str) -> str:
        cls = "b-red" if alert == "PUNANE" else ("b-yel" if alert == "KOLLANE" else ("b-grn" if alert == "ROHELINE" else "b-neu"))
        txt = ALERT_EN.get(alert, alert) if en else alert
        return f'<span class="badge {cls}">{html.escape(txt)}</span>'

    cv_html = ""
    if cv_c.get("status") == "ok":
        if shared_cv:
            acmg_badge = ' <span class="badge b-red">ACMG</span>'
            cv_rows = "".join(
                f"<tr class='alert-row'><td><b>{html.escape(p['gene'])}</b>{acmg_badge if p['is_acmg'] else ''}</td>"
                f"<td>{html.escape(('Same variant' if p['same_variant'] else 'Compound het') if en else ('Sama variant' if p['same_variant'] else 'Liit-heterosügoot'))}</td>"
                f"<td>{html.escape(p['partner1_summary'])}</td><td>{html.escape(p['partner2_summary'])}</td>"
                f"<td><b>{html.escape(', '.join(p['conditions']) or '—')}</b><div class='s'>{html.escape(p['risk_note_en'] if en else p['risk_note_et'])}</div></td></tr>"
                for p in shared_cv
            )
            cv_body = (
                f"<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>{'Pair Type' if en else 'Paari tüüp'}</th>"
                f"<th>{html.escape(s1)}</th><th>{html.escape(s2)}</th><th>{'Conditions &amp; Risk' if en else 'Seisundid ja risk'}</th></tr></thead>"
                f"<tbody>{cv_rows}</tbody></table>"
            )
        else:
            cv_body = (
                f"<p class='ok-note'>{'No shared Pathogenic/Likely Pathogenic recessive carrier genes detected across' if en else 'Ühiseid patogeenseid kandlusgeene ei leitud'} "
                f"{cv_c.get('index_variants', 0):,} ClinVar {'variants' if en else 'variandi hulgast'} "
                f"({html.escape(s1)}: {cv_c.get('partner1_plp_count', 0)} P/LP · {html.escape(s2)}: {cv_c.get('partner2_plp_count', 0)} P/LP).</p>"
            )
        cv_html = f"<h2>{'Whole-Genome ClinVar Couple Carrier Screen' if en else 'Täisgenoomi ClinVar paari kandlussõel'} ({len(shared_cv)})</h2>{cv_body}"

    pgx_html = ""
    if pgx_cmp:
        pgx_rows = "".join(
            f"<tr><td><b>{html.escape(g['gene'])}</b></td>"
            f"<td>{badge(g['s1_alert'])} <b>{html.escape(tr_pgx_diplotype(g['s1_diplotype'], lang))}</b><div class='s'>{html.escape(tr_pgx_phenotype(g['s1_phenotype'], lang))}</div></td>"
            f"<td>{badge(g['s2_alert'])} <b>{html.escape(tr_pgx_diplotype(g['s2_diplotype'], lang))}</b><div class='s'>{html.escape(tr_pgx_phenotype(g['s2_phenotype'], lang))}</div></td></tr>"
            for g in pgx_cmp
        )
        pgx_html = (
            f"<h2>{'CPIC Pharmacogenetics Side-by-Side' if en else 'CPIC farmakogeneetika kõrvutus'}</h2>"
            f"<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>{html.escape(s1)}</th><th>{html.escape(s2)}</th></tr></thead>"
            f"<tbody>{pgx_rows}</tbody></table>"
        )

    pgs_html = ""
    if pgs_cmp:
        pgs_rows = "".join(
            f"<tr><td><code>{html.escape(r['pgs_id'])}</code></td><td><b>{html.escape(tr_pgs_label(r, lang))}</b></td>"
            f"<td><b>{fmt_pct(r['s1_pct'], lang)}</b> <span class='s'>(Z={r['s1_z']:+.2f})</span></td>"
            f"<td><b>{fmt_pct(r['s2_pct'], lang)}</b> <span class='s'>(Z={r['s2_z']:+.2f})</span></td>"
            f"<td>{fmt_num(r['delta_pct'], 1, '%', lang)}</td></tr>"
            for r in pgs_cmp
        )
        pgs_html = (
            f"<h2>{'Polygenic Risk Scores (PGS) Comparison' if en else 'Polügeensete skooride (PGS) võrdlus'}</h2>"
            f"<table><thead><tr><th>{'Model' if en else 'Mudel'}</th><th>{'Trait' if en else 'Tunnus'}</th>"
            f"<th>{html.escape(s1)} (EST)</th><th>{html.escape(s2)} (EST)</th><th>Δ</th></tr></thead>"
            f"<tbody>{pgs_rows}</tbody></table>"
        )

    diff_rows = "".join(
        f"<tr><td><b>{html.escape(tr_gene_label(r['gene'], lang))}</b></td><td><code>{html.escape(r['rsid'])}</code></td>"
        f"<td><b>{html.escape(r['sample1_alleles'])}</b></td><td><b>{html.escape(r['sample2_alleles'])}</b></td>"
        f"<td>{html.escape((r.get('desc_en') or r['desc']) if en else r['label_et'])}</td></tr>"
        for r in res["top_differences"][:80]
    )
    off_rows = "".join(
        f"<tr><td><b>{html.escape(tr_gene_label(o['gene'], lang))}</b></td><td>{html.escape((o.get('label_en') or o['label_et']) if en else o['label_et'])} (<code>{html.escape(o['ea'])}</code>)</td>"
        f"<td>{html.escape(o['sample1'])}</td><td>{html.escape(o['sample2'])}</td>"
        f"<td>{o['0_koopiat_pct']:.0f}%</td><td>{o['1_koopia_pct']:.0f}%</td><td><b>{o['2_koopiat_pct']:.0f}%</b></td></tr>"
        for o in res["offspring_probabilities"][:50]
    )
    doc = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{'Genome Comparison' if en else 'Genoomide võrdlus'}: {html.escape(s1)} vs {html.escape(s2)}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--warn:#d97706;--err:#dc2626;--tag:#e2e8f0;}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--warn:#f59e0b;--err:#ef4444;--tag:#334155;}}}}
body{{margin:0;padding:24px;background:var(--bg);color:var(--fg);font:14px/1.5 system-ui,sans-serif}}
.wrap{{max-width:1180px;margin:0 auto}} .cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:12px;margin:16px 0}}
.card{{background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:14px}}
.k{{font-size:12px;color:var(--muted);text-transform:uppercase}} .v{{font-size:19px;font-weight:700;margin:4px 0}} .s{{font-size:12px;color:var(--muted)}}
table{{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--bdr);font-size:13px;margin-bottom:20px}}
th,td{{padding:7px 9px;border-bottom:1px solid var(--bdr);text-align:left;vertical-align:top}} th{{background:var(--tag)}}
.badge{{display:inline-block;padding:2px 7px;border-radius:99px;font-size:11px;font-weight:700;color:#fff}}
.b-red{{background:var(--err)}} .b-yel{{background:var(--warn)}} .b-grn{{background:var(--ok)}} .b-neu{{background:#64748b}}
.alert-row{{background:rgba(220,38,38,.08)}} .ok-note{{padding:10px 12px;border-left:3px solid var(--ok);background:var(--card);border-radius:6px}}
</style></head><body><div class="wrap">
<h1>{'Two-Genome Comparison' if en else 'Kahe genoomi võrdlus'}: {html.escape(s1)} vs {html.escape(s2)}</h1>
<div class="cards">
  <div class="card"><div class="k">{'Kinship (KING)' if en else 'Sugulusaste (KING)'}</div><div class="v">{html.escape(rel_lbl)}</div><div class="k">φ = {k['king_kinship_phi']:+.4f} · IBS0 = {k['ibs0_pct']}% · {'shared' if en else 'ühiseid'} {k['shared_autosomal_snps']:,}</div></div>
  <div class="card"><div class="k">{'Panel Marker Differences' if en else 'Paneelimarkerite erinevused'}</div><div class="v">{res['panel_diff_count']} / {res['panel_compared_count']}</div><div class="k">{'Different genotypes among compared markers' if en else 'Erinevaid genotüüpe võrreldud markerites'}</div></div>
  <div class="card"><div class="k">{'ClinVar Shared Carrier Genes' if en else 'ClinVar ühised kandlusgeenid'}</div><div class="v">{len(shared_cv)}</div><div class="k">{'Whole-genome P/LP couple screen' if en else 'Täisgenoomi P/LP paaride sõel'}</div></div>
  <div class="card"><div class="k">{'Panel Recessive Pairs' if en else 'Paneeli kandlushoiatused'}</div><div class="v">{len(res['recessive_pair_alerts'])}</div><div class="k">{'Recessive 25% homozygosity pairs' if en else 'Retsessiivse 25% homosügootsuse riskiga paare'}</div></div>
</div>
{cv_html}{pgx_html}{pgs_html}
<h2>{'Key Differences' if en else 'Peamised erinevused'} ({html.escape(s1)} vs {html.escape(s2)})</h2>
<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>rsID</th><th>{html.escape(s1)}</th><th>{html.escape(s2)}</th><th>{'Description' if en else 'Selgitus'}</th></tr></thead><tbody>{diff_rows}</tbody></table>
<h2>{'Offspring Inheritance Simulator (Mendelian)' if en else 'Pärandumise simulaator (Mendeli tõenäosused)'}</h2>
<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>{'Trait (effect allele)' if en else 'Tunnus (efektialleel)'}</th><th>{html.escape(s1)}</th><th>{html.escape(s2)}</th><th>{'0 copies' if en else '0 koopiat'}</th><th>{'1 copy' if en else '1 koopia'}</th><th>{'2 copies' if en else '2 koopiat'}</th></tr></thead><tbody>{off_rows}</tbody></table>
</div></body></html>"""
    (out_dir / "vordlus_raport.html").write_text(doc, encoding="utf-8")
