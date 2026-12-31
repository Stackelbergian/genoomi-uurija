"""Võrguvaba ClinVar täisgenoomi + ACMG SF v3.2 patogeensuse sõel ja NCBI uuendaja (GRCh37 & GRCh38)."""
from __future__ import annotations

import datetime as dt
import gzip
import time
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Optional

from .formats import BASES, _resolve_vcf_sample_col, find_imputed_chrom_vcf, iter_dna_variants, norm_chrom, parse_vcf_gt
from .i18n import ZYG_EN

ACMG_SF_V32_GENES = {
    "ACTA2", "ACTC1", "ACVRL1", "APC", "APOB", "ATP7B", "BAG3", "BMPR1A", "BRCA1", "BRCA2",
    "BTD", "CACNA1S", "CALM1", "CALM2", "CALM3", "CASQ2", "COL3A1", "DES", "DSC2", "DSG2",
    "DSP", "ENG", "FBN1", "FLNC", "GAA", "GLA", "HFE", "HNF1A", "KCNH2", "KCNQ1", "LDLR",
    "LMNA", "MAX", "MEN1", "MLH1", "MSH2", "MSH6", "MUTYH", "MYBPC3", "MYH11", "MYH7",
    "MYL2", "MYL3", "NF2", "OTC", "PALB2", "PCSK9", "PKP2", "PLN", "PMS2", "PRKAG2", "PTEN",
    "RB1", "RBM20", "RET", "RPE65", "RYR1", "RYR2", "SCN5A", "SDHAF2", "SDHB", "SDHC", "SDHD",
    "SMAD3", "SMAD4", "STK11", "TGFBR1", "TGFBR2", "TMEM127", "TMEM43", "TNNC1", "TNNI3",
    "TNNT2", "TP53", "TPM1", "TRDN", "TSC1", "TSC2", "TTN", "TTR", "VHL", "WT1",
}


def update_clinvar_index(build: str, ref_dir: Path, norm_chrom_fn: Callable[[Any], str] = norm_chrom) -> Path:
    """Laeb NCBI FTP-st alla värske ClinVar VCF.gz ja salvestab kompaktse Pathogenic/drug_response TSV.gz indeksi."""
    ref_dir.mkdir(parents=True, exist_ok=True)
    b_norm = "GRCh38" if str(build).upper() in ("GRCH38", "HG38") else "GRCh37"
    dst = ref_dir / f"clinvar_path_{b_norm.lower()}.tsv.gz"
    url = f"https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_{b_norm}/clinvar.vcf.gz"
    print(f"  [NET] Uuendan ClinVar {b_norm} indeksit NCBI FTP-st -> {dst.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "GenoomiUurija/4.0"})
    kept = 0
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=240) as resp:
        with gzip.GzipFile(fileobj=resp, mode="rb") as gzin, gzip.open(dst, "wt", encoding="utf-8", compresslevel=6) as out:
            out.write("chrom\tpos\tref\talt\trsid\tvar_id\tgene\tclnsig\trevstat\tcondition\tacmg\n")
            for raw_line in gzin:
                if raw_line.startswith(b"#"):
                    continue
                line = raw_line.decode("utf-8", errors="replace")
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) < 8:
                    continue
                ilow = cols[7].lower()
                if not any(kw in ilow for kw in ("pathogenic", "drug_response", "protective", "risk_factor", "association")):
                    continue
                info = {}
                for tok in cols[7].split(";"):
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        info[k] = v
                clnsig = info.get("CLNSIG", "")
                cl = clnsig.lower()
                is_plp = ("pathogenic" in cl) and ("conflicting" not in cl) and ("benign" not in cl)
                is_drug = "drug_response" in cl
                is_prot = "protective" in cl
                is_risk = ("risk_factor" in cl or "association" in cl) and ("not_found" not in cl) and ("benign" not in cl)
                if not (is_plp or is_drug or is_prot or is_risk):
                    continue
                revstat = info.get("CLNREVSTAT", "")
                if is_plp and ("no_assertion_criteria" in revstat or "no_classification" in revstat):
                    continue
                ch = norm_chrom_fn(cols[0])
                rs_num = info.get("RS", "")
                rsid = f"rs{rs_num}" if rs_num else ""
                genes = [g.split(":")[0] for g in info.get("GENEINFO", "").split("|") if g]
                gene_str = ",".join(dict.fromkeys(genes))
                is_acmg = "1" if any(g in ACMG_SF_V32_GENES for g in genes) else "0"
                cond = info.get("CLNDN", "").replace("_", " ").split("|")[0][:120]
                out.write(f"{ch}\t{cols[1]}\t{cols[3].upper()}\t{cols[4].upper()}\t{rsid}\t{cols[2]}\t{gene_str}\t{clnsig}\t{revstat}\t{cond}\t{is_acmg}\n")
                kept += 1
    print(f"  [OK] ClinVar {b_norm} uuendatud: {kept:,} kirjet ({dst.stat().st_size/1048576:.2f} MB, {time.time()-t0:.1f} s)")
    return dst


def run_clinvar_screen(
    vcf_path: Path,
    build: str,
    ref_dir: Path,
    open_text_fn: Optional[Callable] = None,
    norm_chrom_fn: Optional[Callable] = None,
    parse_gt_fn: Optional[Callable] = None,
    sample_id: str = "PROOV",
    imp_dir: Optional[Path] = None,
    include_imputed: bool = False,
    sample_name: Optional[str] = None,
    gene_filter: Optional[set[str]] = None,
) -> dict[str, Any]:
    """Skaneerib kogu genoomi kompaktse kohaliku ClinVar indeksi vastu (GRCh37 & GRCh38, range REF/ALT kaitsega)."""
    parse_gt_impl = parse_gt_fn or parse_vcf_gt
    b_norm = "GRCh38" if str(build).upper() in ("GRCH38", "HG38") else "GRCh37"
    idx_path = ref_dir / f"clinvar_path_{b_norm.lower()}.tsv.gz"
    if not idx_path.exists():
        return {"status": "indeks_puudu", "build": b_norm, "error": f"Puudub {idx_path}. Käivita: clinvar --update-clinvar"}

    t0 = time.time()
    cv_by_pos: dict[tuple[str, int], list[tuple]] = defaultdict(list)
    cv_pos_by_chr: dict[str, set[int]] = defaultdict(set)
    n_idx = 0
    gf_upper = {g.upper() for g in gene_filter} if gene_filter else None
    with gzip.open(idx_path, "rt", encoding="utf-8", errors="replace") as gz:
        next(gz, None)
        for line in gz:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 11:
                continue
            if gf_upper is not None:
                row_genes = {g.strip().upper() for g in parts[6].split(",") if g.strip()}
                if not (row_genes & gf_upper):
                    continue
            ch = parts[0]
            pos = int(parts[1])
            cv_by_pos[(ch, pos)].append((parts[2], parts[3], parts[4], parts[5], parts[6], parts[7], parts[8], parts[9], parts[10] == "1"))
            cv_pos_by_chr[ch].add(pos)
            n_idx += 1

    acmg_hits: list[dict] = []
    plp_hits: list[dict] = []
    risk_hits: list[dict] = []
    drug_hits: list[dict] = []
    prot_hits: list[dict] = []
    seen_keys: set[tuple] = set()
    swaps_avoided = 0
    overlaps = 0

    def check_record(ch: str, pos: int, vid: str, ref_u: str, alt_u: str, ginfo: dict, source: str):
        nonlocal swaps_avoided, overlaps
        cands = cv_by_pos.get((ch, pos))
        if not cands or ginfo["is_miss"]:
            return
        obs = [a.upper() for a in ginfo["alleles"].split("/") if a not in (".", "?", "")]
        if not obs:
            return
        for cv_ref, cv_alt, rsid, var_id, gene, clnsig, revstat, cond, is_acmg in cands:
            overlaps += 1
            is_snp_c = len(cv_ref) == 1 and len(cv_alt) == 1 and cv_ref in BASES and cv_alt in BASES
            if not ref_u:
                if not is_snp_c or not all(a in BASES for a in obs) or not set(obs).issubset({cv_ref, cv_alt}):
                    continue
                alt_copies = sum(1 for a in obs if a == cv_alt)
                if alt_copies == 0:
                    continue
            else:
                is_snp_u = len(ref_u) == 1 and len(alt_u) == 1 and ref_u in BASES and alt_u in BASES
                if is_snp_u and is_snp_c:
                    if {ref_u, alt_u} != {cv_ref, cv_alt}:
                        continue
                    alt_copies = sum(1 for a in obs if a == cv_alt)
                    if alt_copies == 0:
                        if ref_u == cv_alt and ginfo["is_nonref"]:
                            swaps_avoided += 1
                        continue
                else:
                    alt_list_u = alt_u.split(",")
                    if ref_u != cv_ref or cv_alt not in alt_list_u:
                        continue
                    alt_copies = sum(1 for a in obs if a == cv_alt and cv_alt != cv_ref)
                    if alt_copies == 0:
                        continue

            uk = (ch, pos, cv_ref, cv_alt, var_id)
            if uk in seen_keys:
                continue
            seen_keys.add(uk)
            zyg = "homosügoot (2/2)" if alt_copies >= 2 else ("hemisügoot" if len(obs) == 1 else "kandja / het (1/2)")
            rec = {
                "chrom": ch, "pos": pos, "rsid": rsid or vid, "var_id": var_id,
                "gene": gene or "—", "cv_ref": cv_ref, "cv_alt": cv_alt,
                "alleles": ginfo["alleles"], "alt_copies": alt_copies, "zygosity": zyg,
                "clnsig": clnsig, "revstat": revstat, "condition": cond,
                "acmg_sf_v32": is_acmg, "source": source, "max_gp": ginfo["max_gp"],
            }
            cl = clnsig.lower()
            if "pathogenic" in cl and "benign" not in cl and "conflicting" not in cl:
                if is_acmg:
                    acmg_hits.append(rec)
                else:
                    plp_hits.append(rec)
            elif "drug_response" in cl:
                drug_hits.append(rec)
            elif "protective" in cl:
                prot_hits.append(rec)
            elif "risk_factor" in cl or "association" in cl:
                risk_hits.append(rec)

    resolved_sid = sample_id
    for kind, payload in iter_dna_variants(vcf_path, ref_dir, sample_name=sample_name):
        if kind == "META":
            if payload.get("sample_id") and (not resolved_sid or resolved_sid == "PROOV"):
                resolved_sid = payload["sample_id"]
            continue
        ch, pos, vid, ref_u, alt_u, ginfo = payload
        if pos not in cv_pos_by_chr.get(ch, ()):
            continue
        check_record(ch, pos, vid, ref_u, alt_u, ginfo, "RAW")

    # Valikuline imputeeritud autosoome skaneeriv laiendus (GP >= 0.90) nii GRCh37 kui GRCh38 peal!
    if include_imputed and imp_dir is not None:
        for cnum in range(1, 23):
            ch = str(cnum)
            tpos = cv_pos_by_chr.get(ch)
            vcf_gz = find_imputed_chrom_vcf(imp_dir, ch)
            if not tpos or vcf_gz is None:
                continue
            sample_col = 9
            with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    if line.startswith("#"):
                        if line.startswith("#CHROM"):
                            cols = line.rstrip("\r\n").split("\t")
                            sample_col, _, _ = _resolve_vcf_sample_col(cols, sample_name, "IMP")
                        continue
                    t1 = line.find("\t")
                    t2 = line.find("\t", t1 + 1)
                    if t1 < 0 or t2 < 0:
                        continue
                    pos = int(line[t1 + 1:t2])
                    if pos not in tpos:
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) <= sample_col:
                        continue
                    ref_u, alt_u = cols[3].upper(), cols[4].upper()
                    ginfo = parse_gt_impl(cols[8], cols[sample_col], ref_u, alt_u)
                    if ginfo["max_gp"] < 0.90:
                        continue
                    check_record(ch, pos, cols[2], ref_u, alt_u, ginfo, "IMP")

    elapsed = round(time.time() - t0, 2)
    return {
        "status": "ok",
        "sample_id": resolved_sid,
        "build": b_norm,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "index_variants": n_idx,
        "position_overlaps": overlaps,
        "ref_alt_swaps_avoided": swaps_avoided,
        "elapsed_s": elapsed,
        "acmg_sf_v32_count": len(acmg_hits),
        "pathogenic_other_count": len(plp_hits),
        "risk_factor_count": len(risk_hits),
        "drug_response_count": len(drug_hits),
        "protective_count": len(prot_hits),
        "acmg_sf_v32_pathogenic": acmg_hits,
        "pathogenic_or_likely": plp_hits,
        "risk_factors": risk_hits,
        "drug_response": drug_hits,
        "protective": prot_hits,
    }


def render_clinvar_markdown(cv_res: dict[str, Any], lang: str = "et") -> str:
    en = (lang == "en")
    if cv_res.get("status") != "ok":
        return f"# {'ClinVar Screen' if en else 'ClinVar sõel'}\n\n{'Error' if en else 'Viga'}: {cv_res.get('error', 'index missing')}\n"
    lines = [
        f"# {'Offline Whole-Genome ClinVar & ACMG SF v3.2 Screen' if en else 'Võrguvaba ClinVar täisgenoomi ja ACMG SF v3.2 sõel'} ({cv_res['sample_id']})",
        "",
        (
            f"Build: `{cv_res['build']}` | Indexed variants: **{cv_res['index_variants']:,}** | "
            f"ACMG SF v3.2: **{cv_res['acmg_sf_v32_count']}** | Other P/LP: **{cv_res['pathogenic_other_count']}** | "
            f"Risk factors/assoc: **{cv_res.get('risk_factor_count', 0)}** | "
            f"Drug response: **{cv_res['drug_response_count']}** | Protective: **{cv_res['protective_count']}** "
            f"(REF/ALT swaps avoided: {cv_res['ref_alt_swaps_avoided']})"
            if en else
            f"Versioon: `{cv_res['build']}` | Indeksis variante: **{cv_res['index_variants']:,}** | "
            f"ACMG SF v3.2: **{cv_res['acmg_sf_v32_count']}** | Muud P/LP: **{cv_res['pathogenic_other_count']}** | "
            f"Riskifaktorid/assotsiatsioonid: **{cv_res.get('risk_factor_count', 0)}** | "
            f"Ravimivastus: **{cv_res['drug_response_count']}** | Kaitsevariandid: **{cv_res['protective_count']}** "
            f"(REF/ALT vahetuse valepositiivseid välditud: {cv_res['ref_alt_swaps_avoided']})"
        ),
        "",
    ]
    sections = (
        (
            ("ACMG SF v3.2 Actionable Findings (Highest Priority)", "acmg_sf_v32_pathogenic"),
            ("Other Pathogenic / Likely Pathogenic Findings (incl. recessive carriers)", "pathogenic_or_likely"),
            ("Clinical Risk Factors & Associations", "risk_factors"),
            ("ClinVar Drug Response Variants", "drug_response"),
            ("ClinVar Protective Variants", "protective"),
        ) if en else (
            ("ACMG SF v3.2 kliiniliselt olulised leiud (kõrgeim prioriteet)", "acmg_sf_v32_pathogenic"),
            ("Muud patogeensed / tõenäoliselt patogeensed leiud (sh retsessiivne kandlus)", "pathogenic_or_likely"),
            ("Kliinilised riskifaktorid ja assotsiatsioonid (risk_factor / association)", "risk_factors"),
            ("ClinVar ravimivastuse (drug_response) variandid", "drug_response"),
            ("ClinVar kaitsevariandid (protective)", "protective"),
        )
    )
    for title, key in sections:
        items = cv_res.get(key, [])
        lines.append(f"## {title} ({len(items)})")
        lines.append("")
        if not items:
            lines.append("_No findings detected._" if en else "_Leide ei tuvastatud._")
            lines.append("")
            continue
        lines.append("| Gene | rsID | Chr:Pos | Genotype | Zygosity | ClinVar | Condition | Source |" if en else "| Geen | rsID | Chr:Pos | Genotüüp | Olek | ClinVar klass | Seisund | Allikas |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for r in items[:80]:
            zyg = ZYG_EN.get(r["zygosity"], r["zygosity"]) if en else r["zygosity"]
            lines.append(
                f"| **{r['gene']}** | `{r['rsid']}` | {r['chrom']}:{r['pos']} | **{r['alleles']}** (ALT={r['cv_alt']}) | "
                f"{zyg} | {r['clnsig']} | {r['condition']} | {r['source']} |"
            )
        lines.append("")
    return "\n".join(lines)
