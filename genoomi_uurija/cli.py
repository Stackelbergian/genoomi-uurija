"""Peamine käsujoone liides (CLI) ja paneelide hindamismootor (genoomi-uurija v4.0 — 100% puhas geneetika)."""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

from . import (
    DEFAULT_OUT_DIR,
    PANELS_FILE,
    REF_DIR,
    __version__,
    auto_discover_imputed,
    auto_discover_vcf,
)
from .ancestry import (
    call_mtdna_phylotree,
    call_ydna_isogg,
    estimate_autosomal_ancestry,
    load_aim_targets,
    render_ancestry_markdown,
)
from .clinvar import render_clinvar_markdown, run_clinvar_screen, update_clinvar_index
from .compare import compare_two_genomes
from .formats import (
    AUTO_CHROMS,
    BASES,
    align_panel_call,
    build_rare_audit,
    compute_qc_and_roh,
    detect_genome_build,
    detect_input_format,
    export_23andme_zip,
    iter_dna_variants,
    norm_chrom,
    open_text,
    parse_vcf_gt,
    resolve_imputed_dir,
    scan_imputed_vcfs,
    scan_raw_vcf,
)
from .hla_autoimmune import evaluate_hla_autoimmune, render_hla_autoimmune_markdown
from .i18n import (
    REL_EN,
    SEX_EN,
    STATUS_EN,
    TOPIC_LABELS,
    TOPIC_LABELS_ET,
    fmt_num,
    tr_gene_label,
    tr_pgs_label,
    tr_region_split,
    tr_source,
    tr_topic,
)
from .pgs import prepare_pgs_models, render_pgs_markdown, score_pgs_models
from .pgx import evaluate_pgx_cpic, export_pgx_wallet_html, render_pgx_markdown
from .report_html import export_full_html_report
from .web_ui import run_local_ui_server


def load_panels(topics: Optional[list[str]] = None, gene_filter: Optional[str] = None) -> tuple[dict, list[dict]]:
    if not PANELS_FILE.exists():
        raise FileNotFoundError(f"Puudub paneelifail: {PANELS_FILE}")
    data = json.loads(PANELS_FILE.read_text(encoding="utf-8"))
    markers = data["markers"]
    if topics:
        tset = {t.strip().lower() for t in topics if t.strip()}
        markers = [m for m in markers if m["topic"].lower() in tset or any(x.lower() in tset for x in m.get("topics", []))]
    if gene_filter:
        gf = gene_filter.strip().lower()
        markers = [
            m for m in markers
            if gf in (m.get("gene") or "").lower()
            or gf in tr_gene_label(m.get("gene") or "", "en").lower()
            or gf in (m.get("rsid") or "").lower()
            or gf in (m.get("desc") or "").lower()
            or gf in (m.get("desc_en") or "").lower()
            or gf in (m.get("topic") or "").lower()
            or any(gf in x.lower() for x in m.get("topics", []))
            or gf in tr_topic(m.get("topic") or "", "et").lower()
            or gf in tr_topic(m.get("topic") or "", "en").lower()
        ]
    return data, markers


def evaluate_panels(
    markers: list[dict],
    raw_hits: dict[int, list[dict]],
    imp_data: Optional[dict[str, Any]],
    sample_id: str,
    build: str,
) -> dict[str, Any]:
    imp_by_pos = (imp_data or {}).get("by_pos", {})
    imp_by_rs = (imp_data or {}).get("by_rsid", {})
    pos_key = "pos38" if build == "GRCh38" else "pos37"

    results, highlights = [], []
    counts = {"total": len(markers), "found_any": 0, "raw_and_imp": 0, "raw_only": 0, "imp_only": 0, "missing": 0}
    by_topic: dict[str, int] = defaultdict(int)

    for idx, m in enumerate(markers):
        ch = norm_chrom(m["chrom"])
        pos = int(m.get(pos_key) or m.get("pos37") or 0)
        rh = raw_hits.get(idx, [])
        ih = imp_by_pos.get(ch, {}).get(pos, []) or imp_by_rs.get(ch, {}).get(m["rsid"], [])
        raw_call = align_panel_call(m, rh[0]) if rh else None
        imp_call = align_panel_call(m, ih[0]) if ih else None

        if raw_call and imp_call:
            source, best = "RAW+IMP", (imp_call if imp_call["strand_note"] == "ok" else raw_call)
            counts["raw_and_imp"] += 1
            counts["found_any"] += 1
        elif raw_call:
            source, best = "RAW", raw_call
            counts["raw_only"] += 1
            counts["found_any"] += 1
        elif imp_call:
            source, best = "IMP", imp_call
            counts["imp_only"] += 1
            counts["found_any"] += 1
        else:
            source, best = "PUUDU", None
            counts["missing"] += 1

        interp_status = interp_label = interp_text = None
        interp_label_en = interp_text_en = None
        ci = m.get("clin_interp")
        if ci and best and best["alleles"] != "—":
            obs = [a.upper() for a in best["alleles"].split("/") if a in BASES]
            ea = ci["ea"].upper()
            ea_c = sum(1 for a in obs if a == ea)
            interp_label = ci["label_et"]
            interp_text = ci["hom_et"] if ea_c >= 2 else (ci["het_et"] if ea_c == 1 else ci["ref_et"])
            interp_label_en = ci.get("label_en") or m.get("desc_en") or interp_label
            interp_text_en = (
                ci.get("hom_en") if ea_c >= 2 else (ci.get("het_en") if ea_c == 1 else ci.get("ref_en"))
            ) or m.get("desc_en") or interp_text
            pol = ci.get("polarity", "info")
            if pol == "risk":
                if ea_c >= 2 or (ea_c == 1 and ci.get("priority") == 1):
                    interp_status = "kõrge"
                elif ea_c == 1:
                    interp_status = "tähelepanu"
                else:
                    interp_status = "soodne"
            elif pol == "good":
                interp_status = "soodne" if ea_c >= 1 else "neutraalne"
            else:
                interp_status = "info"

        by_topic[m["topic"]] += 1
        row = {
            "rsid": m["rsid"], "chrom": ch, "pos37": m.get("pos37"), "pos38": m.get("pos38"), "pos": pos,
            "ref": m["ref"], "alt": m["alt"], "gene": m.get("gene", ""),
            "gene_en": tr_gene_label(m.get("gene", ""), "en"),
            "topic": m["topic"], "topics": m.get("topics", [m["topic"]]),
            "topic_et": TOPIC_LABELS_ET.get(m["topic"], m["topic"]),
            "desc": m.get("desc", ""),
            "desc_en": m.get("desc_en") or m.get("desc", ""),
            "af_nfe": m.get("af_nfe"), "af_est": m.get("af_est"),
            "source": source, "alleles": best["alleles"] if best else "—", "gt": best["gt"] if best else "—",
            "alt_count": best["alt_count"] if best else None, "zygosity": best["zygosity"] if best else "puudu",
            "max_gp": best["max_gp"] if best else None, "strand_note": best["strand_note"] if best else None,
            "interp_status": interp_status,
            "interp_label": interp_label,
            "interp_label_en": interp_label_en,
            "interp_text": interp_text,
            "interp_text_en": interp_text_en,
        }
        results.append(row)
        if ci and interp_text:
            prio_rank = {"kõrge": 0, "tähelepanu": 1, "soodne": 2, "info": 3, "neutraalne": 4}.get(interp_status or "info", 5)
            highlights.append((prio_rank, ci.get("priority", 2), row))

    highlights.sort(key=lambda x: (x[0], x[1], x[2]["gene"]))
    return {
        "sample_id": sample_id, "build": build,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "summary": counts, "topics": dict(sorted(by_topic.items())),
        "highlights": [x[2] for x in highlights],
        "markers": results,
    }


def render_panels_markdown(panel_res: dict[str, Any], lang: str = "et") -> str:
    en = (lang == "en")
    s = panel_res["summary"]
    lines = [
        f"# {'Curated Gene Panels Summary' if en else 'Geenipaneelide kokkuvõte'} ({panel_res['sample_id']}, {panel_res.get('build', 'GRCh37')})",
        "",
        (
            f"Generated: `{panel_res['generated_at']}` | Found: **{s['found_any']}/{s['total']}** "
            f"(raw+imp: {s['raw_and_imp']}, raw only: {s['raw_only']}, imp only: {s['imp_only']}, missing: {s['missing']})"
            if en else
            f"Genereeritud: `{panel_res['generated_at']}` | Leitud: **{s['found_any']}/{s['total']}** "
            f"(otse + imp: {s['raw_and_imp']}, ainult otse: {s['raw_only']}, ainult imp: {s['imp_only']}, puudu: {s['missing']})"
        ),
        "",
    ]
    if panel_res.get("highlights"):
        lines += [
            "## Key Clinical Highlights" if en else "## Kõige olulisemad kliinilised leiud",
            "",
            "| Status | Gene | rsID | Genotype | Interpretation |" if en else "| Olek | Geen | rsID | Genotüüp | Tõlgendus |",
            "|---|---|---|---|---|",
        ]
        for h in panel_res["highlights"][:25]:
            st = STATUS_EN.get(h["interp_status"], h["interp_status"]) if en else h["interp_status"]
            if en:
                lbl = h.get("interp_label_en") or h.get("desc_en") or h.get("desc", "")
                body = h.get("interp_text_en") or h.get("desc_en") or ""
                txt = f"{lbl}: {body}" if body and body != lbl else lbl
            else:
                txt = f"{h['interp_label']}: {h['interp_text']}"
            gene_disp = tr_gene_label(h["gene"], lang)
            lines.append(f"| **{st}** | **{gene_disp}** | `{h['rsid']}` | **{h['alleles']}** | {txt} |")
        lines.append("")

    grouped: dict[str, list[dict]] = defaultdict(list)
    for r in panel_res["markers"]:
        grouped[r["topic"]].append(r)
    for topic in sorted(grouped.keys()):
        rows = grouped[topic]
        lines.append(f"## {tr_topic(topic, lang)} (`{topic}`, {len(rows)} {'markers' if en else 'markerit'})")
        lines.append("")
        lines.append("| rsID | Gene | Chr:Pos | Ref/Alt | Genotype | ALT | Source | GP | EST AF | Description / Interpretation |" if en else "| rsID | Geen | Chr:Pos | Ref/Alt | Genotüüp | ALT | Allikas | GP | EST AF | Kirjeldus / tõlgendus |")
        lines.append("|---|---|---|---|---|---:|---|---:|---:|---|")
        for r in rows:
            gp_s = fmt_num(r["max_gp"], 2, "", lang) if r["max_gp"] is not None else "—"
            af_s = fmt_num(r["af_est"] * 100.0, 1, "%", lang) if r["af_est"] is not None else (fmt_num(r["af_nfe"] * 100.0, 1, "%*", lang) if r["af_nfe"] is not None else "—")
            ac_s = str(r["alt_count"]) if r["alt_count"] is not None else "—"
            raw_desc = (r.get("interp_text_en") or r.get("desc_en") or r["desc"] or "") if en else (r.get("interp_text") or r["desc"] or "")
            desc = raw_desc.replace("|", "/").replace("\n", " ")[:110]
            gene_disp = tr_gene_label(r["gene"] or "—", lang)
            src_disp = tr_source(r["source"], lang)
            lines.append(f"| `{r['rsid']}` | **{gene_disp}** | {r['chrom']}:{r['pos']} | {r['ref']}/{r['alt']} | **{r['alleles']}** | {ac_s} | {src_disp} | {gp_s} | {af_s} | {desc} |")
        lines.append("")
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--vcf", "--input", "-i", dest="vcf", type=str, default=argparse.SUPPRESS, help="Sisend DNA-fail (.vcf, .vcf.gz, 23andMe/AncestryDNA .txt, MyHeritage .csv või .zip).")
    common.add_argument("--sample", type=str, default=argparse.SUPPRESS, help="Proovi nimi mitme prooviga VCF failis (vaikimisi 1. proov / veerg 10).")
    common.add_argument("--imputed-dir", type=str, default=argparse.SUPPRESS, help="Beagle/TOPMed imputeeritud kaust (GRCh37 & GRCh38: imputed_chr*.vcf.gz / chr*.dose.vcf.gz).")
    common.add_argument("--no-imputed", action="store_true", default=argparse.SUPPRESS, help="Kasuta ainult sisendfaili (ilma imputeeringuta).")
    common.add_argument("--build", choices=("auto", "grch37", "grch38"), default=argparse.SUPPRESS, help="Genoomi versioon (vaikimisi auto).")
    common.add_argument("--lang", choices=("et", "en"), default=argparse.SUPPRESS, help="Raporti ja liidese keel: et (eesti) või en (English).")
    common.add_argument("--out-dir", type=str, default=argparse.SUPPRESS, help="Väljundkaust (vaikimisi ./tulemused).")

    p = argparse.ArgumentParser(
        prog="genoomi-uurija",
        description=f"Ühtne kohalik genoomi analüsaator v{__version__} (100% puhas DNA-analüüs; VCF, multi-sample VCF, 23andMe, MyHeritage, AncestryDNA; GRCh37 & GRCh38; --lang et|en): QC/ROH, 17 elundkonda, CPIC v2 (17 kontrolli), 49 lahtipakitud PGS mudelit + HLA haplotüüpide süvaanalüüs + Big Five SVG, ClinVar/ACMG SF v3.2, päritolu v2 (Y/mtDNA/AIM), 2 genoomi võrdlus + paari kandlussõel ja kohalik veebiliides.",
    )
    p.add_argument("--version", action="version", version=f"genoomi-uurija {__version__}")
    p.add_argument("--vcf", "--input", "-i", dest="vcf", type=str, default=None, help="Sisend DNA-fail (.vcf, .vcf.gz, 23andMe/AncestryDNA .txt, MyHeritage .csv või .zip).")
    p.add_argument("--sample", type=str, default=None, help="Proovi nimi mitme prooviga VCF failis (vaikimisi 1. proov).")
    p.add_argument("--imputed-dir", type=str, default=None, help="Valikuline Beagle/TOPMed imputeeritud kaust (GRCh37 & GRCh38).")
    p.add_argument("--no-imputed", action="store_true", default=False, help="Kasuta ainult sisendfaili.")
    p.add_argument("--build", choices=("auto", "grch37", "grch38"), default="auto", help="Genoomi versioon (auto / grch37 / grch38).")
    p.add_argument("--lang", choices=("et", "en"), default="et", help="Raporti keel: et (vaikimisi) või en (English).")
    p.add_argument("--out-dir", type=str, default=str(DEFAULT_OUT_DIR), help="Väljundkaust (vaikimisi ./tulemused).")

    sub = p.add_subparsers(dest="cmd", required=True, help="Vali alamkäsk")
    sub.add_parser("qc", parents=[common], help="VCF kvaliteedikontroll, GRCh37/38 tuvastus, sugu ja ROH (F_ROH).")

    sp_pan = sub.add_parser("panels", parents=[common], help="Kureeritud markerite analüüs 17 tasakaalustatud elundkonnas + ET/EN tõlgendused.")
    sp_pan.add_argument("--topic", type=str, default=None, help="Filtreeri elundkonna järgi (komaga eraldatud).")
    sp_pan.add_argument("--gene", type=str, default=None, help="Filtreeri geeni, rsID või märksõna järgi.")
    sp_pan.add_argument("--list-topics", action="store_true", help="Kuva kõik 17 elundkonnakategooriat.")

    sub.add_parser("pgx", parents=[common], help="CPIC v2 farmakogeneetika mootor (17 kontrolli sh RYR1/CACNA1S) + prinditav ravimikaart.")

    sp_pgs = sub.add_parser("pgs", parents=[common], help="49 PGS skoori lahtipakitud ΔZ draiveritega + mehaaniline HLA & autoimmuunhaiguste süvaanalüüs.")
    sp_pgs.add_argument("--ids", type=str, default=None, help="Komaga eraldatud PGS ID-d (vaikimisi kõik 49 mudelit).")
    sp_pgs.add_argument("--offline", action="store_true", help="Keela internetipäringud ja kasuta ainult kohalikku vahemälu.")

    sp_cv = sub.add_parser("clinvar", parents=[common], help="Võrguvaba kogu genoomi ClinVar (ACMG SF v3.2 + P/LP + riskifaktorid + ravimivastus) sõel.")
    sp_cv.add_argument("--update-clinvar", action="store_true", help="Lae NCBI FTP-st alla värske ClinVar indeks (GRCh37/GRCh38).")
    sp_cv.add_argument("--include-imputed", action="store_true", help="Skaneeri lisaks toor-VCF-ile ka imputeeritud kromosoome (GP >= 0.90, GRCh37 & GRCh38).")

    sp_rare = sub.add_parser("rare", parents=[common], help="mtDNA 10 patogeense koha, chrX ja 12 peamise kliinilise geeni katvuse audit.")
    sp_rare.add_argument("--online", action="store_true", help="Kontrolli mitte-REF rsID-sid lisaks myvariant.info kaudu.")

    sub.add_parser("ancestry", parents=[common], help="Päritolu v2: Y-DNA (ISOGG GRCh37/38), mtDNA (PhyloTree 17) ja autosoomne AIM populatsioonisarnasus.")

    sp_cmp = sub.add_parser("compare", parents=[common], help="Võrdle 2 genoomi (KING sugulus, paari ClinVar kandlussõel, CPIC, valikuline --pgs ja Mendeli simulaator).")
    sp_cmp.add_argument("--vcf1", "--input1", dest="vcf1", type=str, required=True, help="1. genoomi DNA-fail (VCF, 23andMe, MyHeritage või AncestryDNA).")
    sp_cmp.add_argument("--vcf2", "--input2", dest="vcf2", type=str, required=True, help="2. genoomi DNA-fail (VCF, 23andMe, MyHeritage või AncestryDNA).")
    sp_cmp.add_argument("--sample1", type=str, default=None, help="Proovi nimi 1. mitme prooviga VCF-ist.")
    sp_cmp.add_argument("--sample2", type=str, default=None, help="Proovi nimi 2. mitme prooviga VCF-ist.")
    sp_cmp.add_argument("--carrier-screen", dest="carrier_screen", action="store_true", default=True, help="Sõelu mõlemat genoomi võrguvaba ClinVar P/LP indeksi vastu (vaikimisi sees).")
    sp_cmp.add_argument("--no-carrier-screen", dest="carrier_screen", action="store_false", help="Jäta täisgenoomi ClinVar paari kandlussõel vahele.")
    sp_cmp.add_argument("--pgs", dest="compare_pgs", action="store_true", default=False, help="Lisa võrdlusraportisse PGS skooride kõrvutus.")
    sp_cmp.add_argument("--ids", type=str, default=None, help="Valikulised PGS ID-d (--pgs jaoks).")

    sp_exp = sub.add_parser("export", parents=[common], help="Loo võrguvaba täisraport (HTML) ja/või 23andMe v5 ZIP.")
    sp_exp.add_argument("--format", choices=("html", "23andme", "both"), default="html", help="Ekspordi vorming (vaikimisi html).")
    sp_exp.add_argument("--include-imputed", action="store_true", help="Lisa 23andMe ZIP-i ka kõrge kindlusega imputeeritud SNP-id.")

    sp_ui = sub.add_parser("ui", parents=[common], help="Käivita kohalik käsureavaba veebiliides (127.0.0.1).")
    sp_ui.add_argument("--port", type=int, default=8765, help="Kohalik port (vaikimisi 8765).")
    sp_ui.add_argument("--no-browser", action="store_true", help="Ära ava brauserit automaatselt.")

    sp_all = sub.add_parser("all", parents=[common], help="Käivita KÕIK analüüsid (qc + 17 elundkonda + CPIC v2 + 49 pgs + HLA süvaanalüüs + clinvar + rare + ancestry v2 + HTML).")
    sp_all.add_argument("--ids", type=str, default=None, help="Valikuline PGS ID-de loend (vaikimisi kõik 49 mudelit).")
    sp_all.add_argument("--offline", action="store_true", help="Keela PGS internetipäringud (kõik 49 mudelit töötavad niikuinii võrguvabalt).")
    sp_all.add_argument("--online-rare", action="store_true", help="Käivita ka myvariant.info online-audit.")
    sp_all.add_argument("--clinvar-imputed", action="store_true", help="Kaasa ClinVar sõela ka imputeeritud kromosoomid (GP >= 0.90).")

    return p


def write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def main(argv: Optional[list[str]] = None) -> int:
    if hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass

    args = build_parser().parse_args(argv)
    lang = args.lang
    sample_name = args.sample
    out_dir = Path(args.out_dir)

    if args.cmd == "panels" and args.list_topics:
        pm, _ = load_panels()
        hdr = f"Total {pm['total_unique_markers']} unique markers across {len(pm['topics'])} balanced organ systems (GRCh37 + GRCh38):\n" if lang == "en" else f"Kokku {pm['total_unique_markers']} unikaalset markerit {len(pm['topics'])} tasakaalustatud elundkonnas (GRCh37 + GRCh38):\n"
        print(hdr)
        for t, cnt in pm["topics"].items():
            print(f"  {t:30s} {cnt:4d}  ({tr_topic(t, lang)})")
        return 0

    if args.cmd == "ui":
        out_dir.mkdir(parents=True, exist_ok=True)
        root_script = Path(__file__).resolve().parent.parent / "genoomi_analuusaator.py"
        run_local_ui_server(
            script_path=root_script if root_script.exists() else None,
            default_vcf=Path(args.vcf) if args.vcf else auto_discover_vcf(),
            default_imp=Path(args.imputed_dir) if args.imputed_dir else auto_discover_imputed(),
            default_out=out_dir,
            port=args.port, open_browser=not args.no_browser, default_lang=lang,
        )
        return 0

    if args.cmd == "compare":
        v1, v2 = Path(args.vcf1), Path(args.vcf2)
        for vp in (v1, v2):
            if not vp.exists():
                print(f"[VIGA] Faili ei leitud: {vp}", file=sys.stderr)
                return 1
        out_dir.mkdir(parents=True, exist_ok=True)
        build = detect_genome_build(v1, args.build)
        print(f"=== {'Genome Comparison v2' if lang == 'en' else 'Genoomide võrdlus v2'} ({build}) ===")
        _, all_markers = load_panels()
        pgs_ids = args.ids.split(",") if getattr(args, "ids", None) else None
        try:
            res = compare_two_genomes(
                v1, v2, all_markers, build, open_text, norm_chrom, parse_vcf_gt, align_panel_call,
                out_dir, ref_dir=REF_DIR, lang=lang,
                carrier_screen=bool(args.carrier_screen),
                compare_pgs=bool(args.compare_pgs),
                pgs_ids=pgs_ids,
                sample1_name=args.sample1 or sample_name,
                sample2_name=args.sample2,
            )
        except ValueError as exc:
            print(f"[VIGA] {exc}", file=sys.stderr)
            return 1
        k = res["kinship"]
        cv_cnt = (res.get("clinvar_carrier_screen") or {}).get("shared_carrier_gene_count", 0)
        if lang == "en":
            rel_s = REL_EN.get(k["relationship_et"], k["relationship_et"])
            print(f"  [KINSHIP] {rel_s} (KING phi={k['king_kinship_phi']:+.4f}, IBS0={k['ibs0_pct']}%, shared={k['shared_autosomal_snps']:,})")
            print(f"  [PANELS]  Differing markers: {res['panel_diff_count']}/{res['panel_compared_count']} | ClinVar shared carrier genes: {cv_cnt} | Panel pairs: {len(res['recessive_pair_alerts'])}")
            print(f"  [OK] Report -> {out_dir / 'vordlus_raport.html'}")
        else:
            print(f"  [SUGULUS] {k['relationship_et']} (KING phi={k['king_kinship_phi']:+.4f}, IBS0={k['ibs0_pct']}%, ühiseid={k['shared_autosomal_snps']:,})")
            print(f"  [PANEELID] Erinevaid markereid: {res['panel_diff_count']}/{res['panel_compared_count']} | ClinVar ühised kandlusgeenid: {cv_cnt} | Paneeli paarid: {len(res['recessive_pair_alerts'])}")
            print(f"  [OK] Raport -> {out_dir / 'vordlus_raport.html'}")
        return 0

    if args.cmd == "export" and args.format == "html":
        out_dir.mkdir(parents=True, exist_ok=True)
        rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], lang=lang)
        print(f"  [OK] {'HTML report created' if lang == 'en' else 'HTML raport loodud'} -> {rp}")
        return 0

    vcf_path = Path(args.vcf) if args.vcf else auto_discover_vcf()
    if not vcf_path or not vcf_path.exists():
        print("[VIGA] Sisend DNA-faili ei leitud. Anna fail lipuga --input / --vcf tee/genoom.vcf.gz (või 23andMe/MyHeritage/AncestryDNA fail).", file=sys.stderr)
        return 1

    out_dir.mkdir(parents=True, exist_ok=True)
    in_fmt = detect_input_format(vcf_path)
    build = detect_genome_build(vcf_path, args.build)
    imp_dir = resolve_imputed_dir(args.imputed_dir, args.no_imputed, build)
    t0 = time.time()
    en = (lang == "en")

    if en:
        print(f"=== Genoomi-uurija v{__version__} | cmd: {args.cmd} | format: {in_fmt} | build: {build} | lang: {lang} ===")
        print(f"  Input file    : {vcf_path}" + (f" (sample={sample_name})" if sample_name else ""))
        print(f"  Imputation    : {imp_dir if imp_dir else 'not used (direct genotypes only)'}")
        print(f"  Output dir    : {out_dir}")
    else:
        print(f"=== Genoomi-uurija v{__version__} | käsk: {args.cmd} | vorming: {in_fmt} | versioon: {build} | keel: {lang} ===")
        print(f"  Sisendfail    : {vcf_path}" + (f" (sample={sample_name})" if sample_name else ""))
        print(f"  Imputeering   : {imp_dir if imp_dir else 'ei kasutata (ainult sisendfail)'}")
        print(f"  Väljundkaust  : {out_dir}")

    if args.cmd == "export":
        if args.format in ("html", "both"):
            rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], lang=lang)
            print(f"  [OK] {'HTML report created' if en else 'HTML raport loodud'} -> {rp}")
        if args.format in ("23andme", "both"):
            try:
                export_23andme_zip(vcf_path, out_dir, build=build, imp_dir=imp_dir, include_imputed=args.include_imputed, sample_name=sample_name)
            except ValueError as exc:
                print(f"[VIGA] {exc}", file=sys.stderr)
                return 1
        return 0

    if args.cmd == "clinvar":
        if args.update_clinvar:
            update_clinvar_index(build, REF_DIR, norm_chrom)
        sid = vcf_path.stem
        try:
            for kind, payload in iter_dna_variants(vcf_path, REF_DIR, sample_name=sample_name):
                if kind == "META":
                    sid = payload["sample_id"]
                break
            cv_res = run_clinvar_screen(
                vcf_path, build, REF_DIR, open_text, norm_chrom, parse_vcf_gt, sid,
                imp_dir=imp_dir, include_imputed=args.include_imputed, sample_name=sample_name,
            )
        except ValueError as exc:
            print(f"[VIGA] {exc}", file=sys.stderr)
            return 1
        write_json(out_dir / "clinvar_soel.json", cv_res)
        (out_dir / "clinvar_soel.md").write_text(render_clinvar_markdown(cv_res, lang=lang), encoding="utf-8")
        if cv_res.get("status") == "ok":
            if en:
                print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Other P/LP: {cv_res['pathogenic_other_count']} | Risk factors: {cv_res.get('risk_factor_count', 0)} | Drug response: {cv_res['drug_response_count']} | Protective: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")
            else:
                print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Muud P/LP: {cv_res['pathogenic_other_count']} | Riskifaktorid: {cv_res.get('risk_factor_count', 0)} | Ravimivastus: {cv_res['drug_response_count']} | Kaitse: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")
        else:
            print(f"  [{'ERROR' if en else 'VIGA'}] {cv_res.get('error')}")
        return 0

    need_qc = args.cmd in ("qc", "all")
    need_panels = args.cmd in ("panels", "pgx", "pgs", "all")
    need_pgx = args.cmd in ("pgx", "all")
    need_pgs = args.cmd in ("pgs", "all")
    need_clinvar = args.cmd in ("all",)
    need_rare = args.cmd in ("rare", "pgx", "all")
    need_anc = args.cmd in ("ancestry", "all")

    panel_markers: Optional[list[dict]] = None
    if need_panels:
        if args.cmd == "pgx":
            _, panel_markers = load_panels(topics=["farmakogeneetika"])
        elif args.cmd == "pgs":
            _, panel_markers = load_panels()
        else:
            topics = args.topic.split(",") if getattr(args, "topic", None) else None
            _, panel_markers = load_panels(topics=topics, gene_filter=getattr(args, "gene", None))
        print(f"  {'Panel markers ' if en else 'Paneelimarkereid'}: {len(panel_markers)}")

    prepared_pgs: list[dict] = []
    pgs_targets: dict[str, set[int]] = defaultdict(set)
    pgs_rsids: set[str] = set()
    if need_pgs:
        req_ids = args.ids.split(",") if getattr(args, "ids", None) else None
        prepared_pgs = prepare_pgs_models(req_ids, build=build, offline=bool(getattr(args, "offline", False)))
        for m in prepared_pgs:
            for v in m["variants"]:
                pgs_targets[v["chrom"]].add(v["pos"])
                if v["rsid"]:
                    pgs_rsids.add(v["rsid"])
        print(f"  {'PGS models    ' if en else 'PGS mudeleid  '}: {len(prepared_pgs)} ({sum(len(s) for s in pgs_targets.values()):,} {'unique positions' if en else 'unikaalset positsiooni'})")

    aim_targets: Optional[dict[str, set[int]]] = None
    aim_rsids: Optional[set[str]] = None
    if need_anc:
        aim_targets, aim_rsids = load_aim_targets(build=build)

    try:
        raw_data = scan_raw_vcf(
            vcf_path=vcf_path, build=build, panel_markers=panel_markers,
            pgs_targets=pgs_targets if need_pgs else None, pgs_rsids=pgs_rsids if need_pgs else None,
            aim_targets=aim_targets, aim_rsids=aim_rsids,
            need_qc=need_qc, need_rare=need_rare, need_ancestry=need_anc,
            sample_name=sample_name,
        )
    except ValueError as exc:
        print(f"[VIGA] {exc}", file=sys.stderr)
        return 1

    imp_data = None
    if imp_dir is not None and (need_panels or need_pgs or need_anc):
        combined_pos: dict[str, set[int]] = defaultdict(set)
        panel_rs_by_chr: dict[str, set[str]] = defaultdict(set)
        pos_key = "pos38" if build == "GRCh38" else "pos37"
        if panel_markers:
            for m in panel_markers:
                ch = norm_chrom(m["chrom"])
                pv = m.get(pos_key) or m.get("pos37")
                if ch in AUTO_CHROMS and pv:
                    combined_pos[ch].add(int(pv))
                    panel_rs_by_chr[ch].add(m["rsid"])
        for ch, s in pgs_targets.items():
            combined_pos[ch].update(s)
        if aim_targets:
            for ch, s in aim_targets.items():
                combined_pos[ch].update(s)
        imp_data = scan_imputed_vcfs(imp_dir, combined_pos, panel_rs_by_chr, sample_name=sample_name)

    qc_res = None
    if need_qc:
        qc_res = compute_qc_and_roh(raw_data)
        write_json(out_dir / "qc_ja_roh.json", qc_res)
        if en:
            sx = SEX_EN.get(qc_res["inferred_sex"], qc_res["inferred_sex"])
            print(f"  [QC] Sex: {sx} | Call-rate: {qc_res['call_rate_pct']}% | Sparse: {qc_res['sparse_chromosomes']} | F_ROH: {qc_res['roh_strict_0het']['f_roh_1_5mb_pct']}% (tol. {qc_res['roh_tolerant_1het_per_100']['f_roh_1_5mb_pct']}%)")
        else:
            print(f"  [QC] Sugu: {qc_res['inferred_sex']} | Call-rate: {qc_res['call_rate_pct']}% | Hõredad: {qc_res['sparse_chromosomes']} | F_ROH: {qc_res['roh_strict_0het']['f_roh_1_5mb_pct']}% (tol. {qc_res['roh_tolerant_1het_per_100']['f_roh_1_5mb_pct']}%)")

    pan_res = None
    if need_panels and panel_markers is not None:
        pan_res = evaluate_panels(panel_markers, raw_data["raw_panel_hits"], imp_data, raw_data["sample_id"], build)
        if args.cmd in ("panels", "all"):
            write_json(out_dir / "paneelid_tulemused.json", pan_res)
            (out_dir / "paneelid_kokkuvote.md").write_text(render_panels_markdown(pan_res, lang=lang), encoding="utf-8")
            s = pan_res["summary"]
            if en:
                print(f"  [PANELS] Found {s['found_any']}/{s['total']} (RAW+IMP={s['raw_and_imp']}, RAW={s['raw_only']}, IMP={s['imp_only']}, MISSING={s['missing']}) | Highlights: {len(pan_res['highlights'])}")
            else:
                print(f"  [PANEELID] Leitud {s['found_any']}/{s['total']} (RAW+IMP={s['raw_and_imp']}, RAW={s['raw_only']}, IMP={s['imp_only']}, PUUDU={s['missing']}) | Tippleide: {len(pan_res['highlights'])}")

    cv_res = None
    if need_clinvar:
        cv_res = run_clinvar_screen(
            vcf_path, build, REF_DIR, open_text, norm_chrom, parse_vcf_gt, raw_data["sample_id"],
            imp_dir=imp_dir, include_imputed=bool(getattr(args, "clinvar_imputed", False)),
            sample_name=sample_name,
        )
        write_json(out_dir / "clinvar_soel.json", cv_res)
        (out_dir / "clinvar_soel.md").write_text(render_clinvar_markdown(cv_res, lang=lang), encoding="utf-8")
        if cv_res.get("status") == "ok":
            if en:
                print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Other P/LP: {cv_res['pathogenic_other_count']} | Risk factors: {cv_res.get('risk_factor_count', 0)} | Drug response: {cv_res['drug_response_count']} | Protective: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")
            else:
                print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Muud P/LP: {cv_res['pathogenic_other_count']} | Riskifaktorid: {cv_res.get('risk_factor_count', 0)} | Ravimivastus: {cv_res['drug_response_count']} | Kaitse: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")

    if need_pgx and pan_res is not None:
        pgx_cv = cv_res
        if pgx_cv is None:
            pgx_cv = run_clinvar_screen(
                vcf_path, build, REF_DIR, open_text, norm_chrom, parse_vcf_gt, raw_data["sample_id"],
                sample_name=sample_name, gene_filter={"RYR1", "CACNA1S"},
            )
            if pgx_cv.get("status") != "ok":
                pgx_cv = None
        pgx_res = evaluate_pgx_cpic(pan_res["markers"], raw_data["mt_pathogenic"], raw_data["sample_id"], clinvar_res=pgx_cv)
        write_json(out_dir / "pgx_tulemused.json", pgx_res)
        (out_dir / "pgx_ravimikaart.md").write_text(render_pgx_markdown(pgx_res, lang=lang), encoding="utf-8")
        wp = export_pgx_wallet_html(pgx_res, out_dir / "pgx_ravimikaart.html", lang=lang)
        if en:
            print(f"  [PGX] Evaluated {len(pgx_res['genes'])} drug checks: {pgx_res['red_count']} RED, {pgx_res['yellow_count']} YELLOW, {pgx_res['green_count']} GREEN -> {wp}")
        else:
            print(f"  [PGX] Hinnatud {len(pgx_res['genes'])} ravimikontrolli: {pgx_res['red_count']} PUNAST, {pgx_res['yellow_count']} KOLLAST, {pgx_res['green_count']} ROHELIST -> {wp}")

    if need_pgs:
        pgs_res = score_pgs_models(prepared_pgs, raw_data, imp_data)
        write_json(out_dir / "pgs_tulemused.json", pgs_res)
        hla_md = ""
        if pan_res is not None:
            hla_res = evaluate_hla_autoimmune(pan_res["markers"], pgs_res, build)
            write_json(out_dir / "hla_autoimmuun.json", hla_res)
            hla_md = render_hla_autoimmune_markdown(hla_res, lang=lang)
            if en:
                print(f"  [HLA] Mechanistic HLA & autoimmune dissection: {len(hla_res.get('cards', []))} conditions -> {out_dir / 'hla_autoimmuun.json'}")
            else:
                print(f"  [HLA] Mehaaniline HLA & autoimmuunhaiguste süvaanalüüs: {len(hla_res.get('cards', []))} seisundit -> {out_dir / 'hla_autoimmuun.json'}")
        inf_sex = qc_res["inferred_sex"] if qc_res else None
        (out_dir / "pgs_kokkuvote.md").write_text(
            render_pgs_markdown(pgs_res, lang=lang, inferred_sex=inf_sex, hla_markdown=hla_md),
            encoding="utf-8",
        )
        print(f"  [PGS] {'Results' if en else 'Tulemused'} (gnomAD EST):")
        for m in pgs_res["models"]:
            extra = ""
            if m.get("region_split"):
                sp_nm = tr_region_split(m["region_split"]["name"], lang)
                out_w = "outside" if en else "väljaspool"
                extra = f" | {out_w} {sp_nm}: {m['region_split']['outside_region_est']['pct']:.1f}%"
            print(f"    {m['pgs_id']} {tr_pgs_label(m, lang):34s} -> {m['stats_est']['pct']:5.1f}% (Z={m['stats_est']['z']:+.2f}, n={m['stats_est']['n']}/{m['total_snps']}, w2={m['w2_coverage_pct']}%){extra}")

    if args.cmd in ("rare", "all"):
        rare_res = build_rare_audit(raw_data, online=bool(getattr(args, "online", False) or getattr(args, "online_rare", False)))
        write_json(out_dir / "haruldased_ja_mt_chrx.json", rare_res)
        ms = rare_res["mt_summary"]
        if en:
            print(f"  [RARE] mtDNA: {ms['total']} probes, {ms['non_ref']} non-REF, heteroplasmy={ms['het_or_heteroplasmy']}, pathogenic={rare_res['mt_pathogenic_nonref_count']}/{rare_res['mt_pathogenic_tested_count']}")
        else:
            print(f"  [HARULDASED] mtDNA: {ms['total']} sondi, {ms['non_ref']} mitte-REF, heteroplasmiat={ms['het_or_heteroplasmy']}, patogeenseid={rare_res['mt_pathogenic_nonref_count']}/{rare_res['mt_pathogenic_tested_count']}")

    if need_anc:
        ydna_res = call_ydna_isogg(raw_data["y_rows"], build)
        mtdna_res = call_mtdna_phylotree(raw_data["mt_rows"])
        merged_aim = dict(raw_data.get("aim_obs", {}))
        if imp_data and aim_targets:
            imp_bp = imp_data.get("by_pos") or {}
            for ch, positions in aim_targets.items():
                ch_hits = imp_bp.get(ch)
                if not ch_hits:
                    continue
                for pos in positions:
                    k = f"{ch}:{pos}"
                    if k in merged_aim:
                        continue
                    recs = ch_hits.get(pos) or []
                    best = None
                    for r in recs:
                        if len(str(r.get("ref", ""))) == 1 and len(str(r.get("alt", ""))) == 1 and float(r.get("max_gp") or 0.0) >= 0.70:
                            if best is None or float(r.get("max_gp") or 0.0) > float(best.get("max_gp") or 0.0):
                                best = r
                    if best is not None:
                        merged_aim[k] = best
        autosomal_res = estimate_autosomal_ancestry(merged_aim, build=build)
        anc_res = {
            "sample_id": raw_data["sample_id"],
            "build": build,
            "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
            "ydna": ydna_res,
            "mtdna": mtdna_res,
            "autosomal_aim": autosomal_res,
        }
        write_json(out_dir / "paritolu_kokkuvote.json", anc_res)
        (out_dir / "paritolu_kokkuvote.md").write_text(render_ancestry_markdown(anc_res, lang=lang), encoding="utf-8")
        au_msg = f" | AIM: {autosomal_res.get('closest_population')} ({autosomal_res.get('matched_aims')} SNP)" if autosomal_res.get("status") == "ok" else ""
        if en:
            print(f"  [ANCESTRY] Y-DNA (ISOGG): {ydna_res.get('haplogroup')} | mtDNA (PhyloTree 17): {mtdna_res.get('haplogroup')} (score={mtdna_res.get('score')}){au_msg}")
        else:
            print(f"  [PÄRITOLU] Y-DNA (ISOGG): {ydna_res.get('haplogroup')} | mtDNA (PhyloTree 17): {mtdna_res.get('haplogroup')} (skoor={mtdna_res.get('score')}){au_msg}")

    if args.cmd == "all":
        rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], lang=lang)
        print(f"  [{'REPORT' if en else 'RAPORT'}] {'Offline full report' if en else 'Võrguvaba täisraport'} -> {rp}")

    print(f"=== {'DONE' if en else 'VALMIS'} ({time.time() - t0:.1f} s) ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
