#!/usr/bin/env python3
"""
Ühtne kohalik genoomi analüsaator v3.2 (GRCh37 & GRCh38 · Põhja-/Ida-Euroopa & soome-ugri fookus)
==================================================================================================
Välissõltuvusteta Python 3.9+ tööriist (ainult standardteek), mis koondab:
  - qc       : VCF kvaliteedikontroll, automaatne GRCh37/38 tuvastus, sugu, hõredad kromosoomid ja F_ROH
  - panels   : 700 kureeritud markerit 17 tasakaalustatud elundkonnas (sh neurodegeneratsioon ja Big Five / OCEAN)
  - pgx      : CPIC farmakogeneetika mootor + prinditav 1-leheline kakskeelne ravimikaart
  - pgs      : 48 tasakaalustatud PGS-mudelit üle 8 kategooria (gnomAD EST/FIN/NFE, GRCh37 & GRCh38)
  - clinvar  : Võrguvaba kogu genoomi ClinVar (ACMG SF v3.2 + P/LP + riskifaktorid + ravimivastus + kaitse)
  - rare     : mtDNA patogeensete kohtade, chrX ja 12 peamise ACMG/kliinilise geeni katvuse audit
  - ancestry : Y-DNA (täis-ISOGG) ja mtDNA (täis-PhyloTree 17 + rCRS) haplogrupid
  - compare  : Kahe genoomi võrdlus, KING sugulusaste ja Mendeli pärandumise simulaator
  - export   : Võrguvaba täisraport (raport.html koos laborianalüüsidega) ja/või 23andMe v5 ZIP
  - ui       : Kohalik käsureavaba veebiliides brauseris (127.0.0.1)
  - all      : Käivitab kõik analüüsid ühe kiire võrguvaba läbimisega
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

from analuusaator_formaadid import (
    TOPIC_LABELS,
    detect_input_format,
    fmt_num,
    fmt_pct,
    iter_dna_variants,
    open_dna_stream,
    parse_vcf_gt,
    pgs_direction_hint,
    sex_context_badge,
    tr_pgs_label,
    tr_region_split,
    tr_topic,
)
from analuusaator_lisad import (
    compare_two_genomes,
    evaluate_pgx_cpic,
    export_full_html_report,
    export_pgx_wallet_html,
    render_clinvar_markdown,
    render_pgx_markdown,
    run_clinvar_screen,
    run_local_ui_server,
    update_clinvar_index,
)

# ---------------------------------------------------------------------------
# Püsiväärtused ja failiteed
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_OUT_DIR = SCRIPT_DIR / "tulemused"
PANELS_FILE = SCRIPT_DIR / "paneelid.json"
PGS_CONFIG_FILE = SCRIPT_DIR / "pgs_mudelid.json"
PGS_CACHE_DIR = SCRIPT_DIR / "pgs_cache"
AF_CACHE_FILE = PGS_CACHE_DIR / "af_cache.json"
REF_DIR = SCRIPT_DIR / "viited"


def auto_discover_vcf() -> Optional[Path]:
    """Leiab mugavuseks kohaliku VCF faili, kui kasutaja --vcf lippu ei anna."""
    for cand in (
        SCRIPT_DIR / "genoom.vcf.gz",
        SCRIPT_DIR / "genoom.vcf",
        SCRIPT_DIR / "genome.vcf.gz",
        SCRIPT_DIR / "genome.vcf",
    ):
        if cand.exists():
            return cand
    orig_dir = SCRIPT_DIR.parent / "01_Originaalid"
    if orig_dir.exists() and orig_dir.is_dir():
        for ext in ("*.vcf.gz", "*.vcf"):
            found = sorted(orig_dir.glob(ext))
            if found:
                return found[0]
    return None


def auto_discover_imputed() -> Optional[Path]:
    for cand in (
        SCRIPT_DIR / "imputed_beagle",
        SCRIPT_DIR.parent / "03_Toodeldud_DNA" / "imputed_beagle",
    ):
        if cand.exists() and cand.is_dir():
            return cand
    return None


def auto_discover_labs() -> Optional[Path]:
    for cand in (SCRIPT_DIR / "vereanaluusid.json", SCRIPT_DIR / "labs.json"):
        if cand.exists():
            return cand
    med_dir = SCRIPT_DIR.parent / "02_Meditsiinianalyysid"
    if med_dir.exists() and med_dir.is_dir():
        found = sorted(med_dir.glob("vereanaluusid*.json"))
        if found:
            return found[-1]
    return None

BASES = {"A", "C", "G", "T"}
COMP_TABLE = str.maketrans("ACGT", "TGCA")
AUTO_CHROMS = {str(i) for i in range(1, 23)}

GRCH37_AUTO_MB = {
    "1": 249.25, "2": 243.20, "3": 198.02, "4": 191.15, "5": 180.92,
    "6": 171.12, "7": 159.14, "8": 146.36, "9": 141.21, "10": 135.53,
    "11": 135.01, "12": 133.85, "13": 115.17, "14": 107.35, "15": 102.53,
    "16": 90.35, "17": 81.20, "18": 78.08, "19": 59.13, "20": 63.03,
    "21": 48.13, "22": 51.30,
}

GRCH38_AUTO_MB = {
    "1": 248.96, "2": 242.19, "3": 198.30, "4": 190.21, "5": 181.54,
    "6": 170.81, "7": 159.35, "8": 145.14, "9": 138.39, "10": 133.80,
    "11": 135.09, "12": 133.28, "13": 114.36, "14": 107.04, "15": 101.99,
    "16": 90.34, "17": 83.26, "18": 80.37, "19": 58.62, "20": 64.44,
    "21": 46.71, "22": 50.82,
}

# Ankur-SNP-id automaatseks GRCh37 vs GRCh38 tuvastamiseks (kui VCF päises pole contig pikkusi)
BUILD_ANCHORS = {
    "rs1801133": (11856378, 11796321),
    "rs4988235": (136608646, 135851076),
    "rs4244285": (96541616, 94781859),
    "rs174546": (61569830, 61802358),
    "rs4149056": (21331549, 21178615),
    "rs12913832": (28365618, 28120472),
    "rs9923231": (31107689, 31096368),
    "rs429358": (45411941, 44908684),
}

MT_PATHOGENIC_SITES = {
    1494: "MT-RNR1 (aminoglükosiid-kurtus)",
    1555: "MT-RNR1 (aminoglükosiid-kurtus)",
    3243: "MT-TL1 (MELAS / MIDD)",
    3460: "MT-ND1 (LHON)",
    7445: "MT-TS1 (kurtus + palmoplantaarne keratoderma)",
    8344: "MT-TK (MERRF)",
    8993: "MT-ATP6 (NARP / Leigh)",
    11778: "MT-ND4 (LHON)",
    14459: "MT-ND6 (LHON + düstoonia)",
    14484: "MT-ND6 (LHON)",
}

# (start37, end37, start38, end38, kirjeldus)
CHRX_CLINICAL_WINDOWS = {
    "G6PD": (153_759_606, 153_775_469, 154_531_390, 154_547_586, "Glükoos-6-fosfaadi dehüdrogenaas (ravimihemolüüs)"),
    "DMD": (31_137_345, 33_357_726, 31_119_222, 33_339_609, "Düstrofiin (Duchenne/Becker)"),
    "F8": (154_064_064, 154_250_998, 154_835_788, 155_026_934, "VIII hüübimisfaktor (hemofiilia A)"),
    "F9": (138_612_895, 138_645_617, 139_530_739, 139_563_459, "IX hüübimisfaktor (hemofiilia B)"),
    "GLA": (100_652_791, 100_662_913, 101_397_803, 101_408_012, "Alfa-galaktosidaas A (Fabry tõbi)"),
    "ABCD1": (152_990_323, 153_010_216, 153_724_856, 153_744_755, "X-liiteline adrenoleukodüstroofia"),
    "AVPR2": (153_170_336, 153_172_620, 153_904_871, 153_907_155, "Nefrogeenne magediabeet"),
    "MAOA": (43_515_409, 43_606_068, 43_654_907, 43_746_824, "Monoamiini oksüdaas A (virgatsained)"),
    "HTR2C": (113_818_551, 114_144_624, 114_584_078, 114_910_061, "Serotoniini 2C retseptor"),
    "OPN1LW/MW": (153_409_724, 153_461_862, 154_144_243, 154_196_247, "Punase/rohelise värvinägemise opsiinid"),
}

# 12 peamist üldkliinilist / ACMG SF v3.2 ja Põhja-/Ida-Euroopa geeni katvuse auditiks (GRCh37 + GRCh38)
CLINICAL_GENE_WINDOWS = [
    ("BRCA1", "17", 41_196_312, 41_277_500, 43_044_295, 43_125_483, "Pärilik rinna- ja munasarjavähk (ACMG)"),
    ("BRCA2", "13", 32_889_611, 32_973_805, 32_315_474, 32_400_266, "Pärilik rinna-, munasarja- ja eesnäärmevähk (ACMG)"),
    ("LDLR", "19", 11_200_038, 11_244_506, 11_089_463, 11_133_820, "Perekondlik hüperkolesteroleemia (ACMG)"),
    ("APOB", "2", 21_224_301, 21_266_945, 21_001_429, 21_044_073, "Apolipoproteiin B / LDL transport (ACMG)"),
    ("PCSK9", "1", 55_505_221, 55_530_525, 55_039_476, 55_064_852, "LDL-retseptori regulatsioon (ACMG)"),
    ("MYBPC3", "11", 47_352_957, 47_374_253, 47_331_406, 47_352_702, "Hüpertroofiline kardiomüopaatia (ACMG)"),
    ("SCN5A", "3", 38_589_553, 38_691_164, 38_548_062, 38_649_672, "Südame naatriumikanal / Brugada, LQTS (ACMG)"),
    ("MLH1", "3", 37_034_841, 37_092_337, 36_993_350, 37_050_846, "Lynchi sündroom / jämesoolevähi eelsoodumus (ACMG)"),
    ("MSH2", "2", 47_630_108, 47_789_450, 47_403_067, 47_562_308, "Lynchi sündroom (ACMG)"),
    ("ATP7B", "13", 52_506_809, 52_585_630, 51_932_673, 52_011_494, "Wilsoni tõbi — Ida-Euroopa rajajamutatsioonid (ACMG)"),
    ("CFTR", "7", 117_120_017, 117_308_719, 117_480_025, 117_668_665, "Tsüstiline fibroos (Euroopa kandlusgeen)"),
    ("PAH", "12", 103_232_104, 103_352_186, 102_836_885, 102_958_441, "Fenüülketonuuria — Balti/Ida-Euroopa rajaja R408W"),
]

TOPIC_LABELS_ET = TOPIC_LABELS["et"]

MYVARIANT_FIELDS = (
    "dbsnp.rsid,dbsnp.chrom,dbsnp.hg19,dbsnp.ref,dbsnp.alt,"
    "gnomad_genome.af.af,gnomad_genome.af.af_nfe,gnomad_genome.af.af_fin,gnomad_genome.af.af_nfe_est,"
    "gnomad_exome.af.af,gnomad_exome.af.af_nfe,gnomad_exome.af.af_fin,gnomad_exome.af.af_nfe_est,"
    "cadd.consequence,cadd.gene,cadd.oaa,cadd.naa,cadd.phred,clinvar.rcv"
)

CODING_KEYWORDS = (
    "NON_SYNONYMOUS", "MISSENSE", "STOP_GAINED", "STOP_LOST",
    "FRAME_SHIFT", "FRAMESHIFT", "CANONICAL_SPLICE", "SPLICE",
    "INFRAME", "START_LOST", "INITIATOR", "CODING_SEQUENCE", "NONSENSE",
)

# ---------------------------------------------------------------------------
# Üldised abifunktsioonid ja GRCh37/38 tuvastus
# ---------------------------------------------------------------------------


def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def norm_chrom(ch: Any) -> str:
    s = str(ch or "").strip().upper()
    if s.startswith("CHR"):
        s = s[3:]
    if s in ("23", "25"):
        return "X"
    if s == "24":
        return "Y"
    if s in ("26", "M"):
        return "MT"
    return s


def revcomp(s: str) -> str:
    return s.translate(COMP_TABLE)[::-1]


def is_palindromic(a: str, b: str) -> bool:
    return {a, b} in ({"A", "T"}, {"C", "G"})


def norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def fmt_et(val: Optional[float], dec: int = 1, suffix: str = "") -> str:
    if val is None:
        return "—"
    return f"{val:.{dec}f}".replace(".", ",") + suffix


def fmt_pct_et(pct: Optional[float]) -> str:
    if pct is None:
        return "—"
    if pct >= 99.95:
        return ">99,9%"
    if pct <= 0.05:
        return "<0,1%"
    return f"{pct:.1f}".replace(".", ",") + "%"


def detect_genome_build(vcf_path: Path, requested: str = "auto") -> str:
    """Tuvastab DNA-faili genoomiversiooni (GRCh37 vs GRCh38) päisest või ankur-SNP koordinaatidest (VCF/23andMe/MyHeritage/Ancestry)."""
    req = (requested or "auto").strip().lower()
    if req in ("grch37", "hg19", "37"):
        return "GRCh37"
    if req in ("grch38", "hg38", "38"):
        return "GRCh38"

    votes_37 = votes_38 = 0
    seen_data = 0
    with open_dna_stream(vcf_path) as (fh, _):
        for line in fh:
            if line.startswith("##"):
                low = line.lower()
                if "grch38" in low or "hg38" in low or "length=248956422" in low:
                    return "GRCh38"
                if "grch37" in low or "hg19" in low or "length=249250621" in low or "build 37" in low:
                    return "GRCh37"
                continue
            if line.startswith("#") or not line.strip():
                continue
            seen_data += 1
            rs = pos_s = ""
            if "\t" in line:
                cols = line.split("\t", 4)
                if len(cols) >= 3:
                    if cols[0].startswith("rs"):
                        rs, pos_s = cols[0], cols[2]
                    elif cols[2].startswith("rs"):
                        rs, pos_s = cols[2], cols[1]
            elif "," in line:
                cols = [x.strip().strip('"') for x in line.split(",", 4)]
                if len(cols) >= 3 and cols[0].startswith("rs"):
                    rs, pos_s = cols[0], cols[2]
            if rs in BUILD_ANCHORS and pos_s.isdigit():
                p37, p38 = BUILD_ANCHORS[rs]
                p = int(pos_s)
                if p == p38:
                    votes_38 += 1
                elif p == p37:
                    votes_37 += 1
                if votes_38 >= 2:
                    return "GRCh38"
                if votes_37 >= 2:
                    return "GRCh37"
            if seen_data >= 250000 and (votes_37 or votes_38):
                break
    return "GRCh38" if votes_38 > votes_37 else "GRCh37"


def parse_gt_info(fmt_str: str, sample_str: str, ref: str, alt_str: str) -> dict[str, Any]:
    fkeys = fmt_str.split(":")
    fvals = sample_str.split(":")
    fmap = dict(zip(fkeys, fvals))
    gt = fmap.get("GT", "./.")
    sep = "|" if "|" in gt else "/"
    gt_parts = gt.split(sep)
    alts = alt_str.split(",")
    all_alleles = [ref] + alts

    is_miss = any(p == "." or p == "" for p in gt_parts)
    idxs, out_alleles = [], []
    for p in gt_parts:
        if p.isdigit():
            idx = int(p)
            idxs.append(idx)
            out_alleles.append(all_alleles[idx] if 0 <= idx < len(all_alleles) else "?")
        else:
            out_alleles.append(".")

    is_het = (not is_miss) and (len(idxs) == 2) and (idxs[0] != idxs[1])
    is_nonref = (not is_miss) and any(i != 0 for i in idxs)
    alleles_str = "/".join(out_alleles)

    gp_str = fmap.get("GP", "")
    ds_str = fmap.get("DS", "")
    gps: list[float] = []
    if gp_str and gp_str != ".":
        try:
            gps = [float(x) for x in gp_str.split(",")]
        except ValueError:
            gps = []
    max_gp = round(max(gps), 4) if gps else 1.0

    alt_ds: Optional[float] = None
    if ds_str and ds_str != ".":
        try:
            alt_ds = float(ds_str)
        except ValueError:
            alt_ds = None
    if alt_ds is None:
        if len(gps) == 3:
            alt_ds = gps[1] + 2.0 * gps[2]
        elif not is_miss and len(idxs) == 2:
            alt_ds = float(sum(1 for i in idxs if i == 1))
        elif not is_miss and len(idxs) == 1:
            alt_ds = float(2 if idxs[0] == 1 else 0)

    return {
        "gt": gt, "alleles": alleles_str, "idxs": idxs,
        "is_miss": is_miss, "is_het": is_het, "is_nonref": is_nonref,
        "alt_ds": alt_ds, "max_gp": max_gp,
    }


def resolve_imputed_dir(arg_dir: Optional[str], no_imputed: bool, build: str) -> Optional[Path]:
    if no_imputed or build == "GRCh38":
        return None
    p = Path(arg_dir) if arg_dir else auto_discover_imputed()
    if p and p.exists() and p.is_dir() and any(p.glob("imputed_chr*.vcf.gz")):
        return p
    return None


def align_panel_call(marker: dict, vcf_rec: dict) -> dict[str, Any]:
    m_ref = str(marker["ref"]).upper()
    m_alt = str(marker["alt"]).upper()
    v_ref = str(vcf_rec["ref"]).upper()
    v_alt = str(vcf_rec["alt"]).upper()
    obs_list = [a.upper() for a in vcf_rec["alleles"].split("/") if a not in (".", "?", "")]

    strand_note = "ok"
    aligned_obs = list(obs_list)
    if len(m_ref) == 1 and len(m_alt) == 1:
        if len(v_ref) == 1 and len(v_alt) == 1:
            if {v_ref, v_alt} == {m_ref, m_alt}:
                if v_ref == m_alt and v_alt == m_ref:
                    strand_note = "ref_alt_vahetus"
            elif not is_palindromic(m_ref, m_alt) and {revcomp(v_ref), revcomp(v_alt)} == {m_ref, m_alt}:
                aligned_obs = [revcomp(a) if a in BASES else a for a in obs_list]
                strand_note = "ahela_poore"
            else:
                strand_note = "alleelide_erinevus"
        elif not v_ref and obs_list:
            # Tarbijatest (23andMe / MyHeritage / AncestryDNA — edasisuunaline GRCh37 ahel)
            obs_set = {a for a in obs_list if a in BASES}
            if obs_set and obs_set.issubset({m_ref, m_alt}):
                strand_note = "ok"
            elif obs_set and not is_palindromic(m_ref, m_alt) and obs_set.issubset({revcomp(m_ref), revcomp(m_alt)}):
                aligned_obs = [revcomp(a) if a in BASES else a for a in obs_list]
                strand_note = "ahela_poore"
            elif obs_set:
                strand_note = "alleelide_erinevus"

    alt_count = sum(1 for a in aligned_obs if a == m_alt)
    if len(aligned_obs) == 1 and marker["chrom"] in ("X", "Y", "MT"):
        zyg = "hemisügootne ALT" if alt_count == 1 else "hemisügootne REF"
    elif len(aligned_obs) == 2:
        zyg = "homosügootne ALT (2/2)" if alt_count == 2 else ("heterosügootne (1/2)" if alt_count == 1 else "homosügootne REF (0/2)")
    else:
        zyg = "puudu"

    return {
        "alleles": "/".join(aligned_obs) if aligned_obs else "—",
        "raw_alleles": vcf_rec["alleles"], "gt": vcf_rec["gt"],
        "alt_count": alt_count, "zygosity": zyg,
        "max_gp": vcf_rec.get("max_gp", 1.0), "strand_note": strand_note,
    }


# ---------------------------------------------------------------------------
# Ühisskanner: ühe läbimisega toor-VCF + ühe läbimisega imputeeritud VCF-id
# ---------------------------------------------------------------------------


def scan_raw_vcf(
    vcf_path: Path,
    build: str,
    panel_markers: Optional[list[dict]] = None,
    pgs_targets: Optional[dict[str, set[int]]] = None,
    pgs_rsids: Optional[set[str]] = None,
    need_qc: bool = False,
    need_rare: bool = False,
    need_ancestry: bool = False,
) -> dict[str, Any]:
    sample_id = vcf_path.stem
    t0 = time.time()
    pos_key = "pos38" if build == "GRCh38" else "pos37"
    is_38 = (build == "GRCh38")

    by_rsid: dict[str, list[int]] = defaultdict(list)
    by_pos: dict[str, dict[int, list[int]]] = defaultdict(lambda: defaultdict(list))
    if panel_markers:
        for idx, m in enumerate(panel_markers):
            by_rsid[m["rsid"]].append(idx)
            pv = m.get(pos_key) or m.get("pos37")
            if pv:
                by_pos[norm_chrom(m["chrom"])][int(pv)].append(idx)

    pgs_pos_map = pgs_targets or {}
    pgs_rs_set = pgs_rsids or set()
    raw_pgs_pos: set[tuple[str, int]] = set()
    raw_pgs_rs: set[str] = set()
    raw_pgs_hits: dict[str, dict[int, list[dict]]] = defaultdict(dict)

    total_variants = total_called = total_missing = 0
    chrom_counts: dict[str, dict[str, int]] = defaultdict(
        lambda: {"n_snps": 0, "n_called": 0, "n_het": 0, "n_hom": 0, "n_miss": 0}
    )
    auto_snps: dict[str, list[tuple[int, int]]] = defaultdict(list)
    raw_panel_hits: dict[int, list[dict]] = defaultdict(list)

    mt_summary = {"total": 0, "missing": 0, "hom_ref": 0, "non_ref": 0, "het_or_heteroplasmy": 0}
    mt_nonref: list[dict] = []
    mt_pathogenic: dict[str, list[dict]] = {str(p): [] for p in MT_PATHOGENIC_SITES}
    chrx_windows = {
        g: {"start": s38 if is_38 else s37, "end": e38 if is_38 else e37, "desc": desc, "typed_total": 0, "typed_nonref": 0, "nonref_variants": []}
        for g, (s37, e37, s38, e38, desc) in CHRX_CLINICAL_WINDOWS.items()
    }
    chrx_all_nonref: list[dict] = []
    clin_genes = {
        g: {"chrom": ch, "start": s38 if is_38 else s37, "end": e38 if is_38 else e37, "desc": desc, "typed_total": 0, "typed_nonref": 0, "nonref_variants": []}
        for g, ch, s37, e37, s38, e38, desc in CLINICAL_GENE_WINDOWS
    }
    cg_by_chr: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for g, ch, s37, e37, s38, e38, _ in CLINICAL_GENE_WINDOWS:
        cg_by_chr[ch].append((g, s38 if is_38 else s37, e38 if is_38 else e37))

    y_rows: dict[int, dict] = {}
    y_by_rs: dict[str, dict] = {}
    mt_rows: list[dict] = []

    input_format = "vcf"
    for kind, payload in iter_dna_variants(vcf_path, REF_DIR):
        if kind == "META":
            input_format = payload["format"]
            sample_id = payload["sample_id"]
            continue
        ch, pos, rsid, ref, alt_str, ginfo = payload
        total_variants += 1

        if need_qc:
            cc = chrom_counts[ch]
            cc["n_snps"] += 1
            if ginfo["is_miss"]:
                cc["n_miss"] += 1
                total_missing += 1
            else:
                cc["n_called"] += 1
                total_called += 1
                cc["n_het" if ginfo["is_het"] else "n_hom"] += 1
            if ch in AUTO_CHROMS:
                auto_snps[ch].append((pos, -1 if ginfo["is_miss"] else (1 if ginfo["is_het"] else 0)))

        if panel_markers:
            matched: set[int] = set()
            if rsid in by_rsid:
                matched.update(by_rsid[rsid])
            if pos in by_pos.get(ch, {}):
                matched.update(by_pos[ch][pos])
            if matched and not ginfo["is_miss"]:
                rec = {"chrom": ch, "pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"], "max_gp": 1.0}
                for idx in matched:
                    raw_panel_hits[idx].append(rec)

        if pgs_pos_map:
            if rsid in pgs_rs_set:
                raw_pgs_rs.add(rsid)
            if pos in pgs_pos_map.get(ch, ()):
                raw_pgs_pos.add((ch, pos))
                if not ginfo["is_miss"] and (ginfo["alt_ds"] is not None or ginfo.get("is_consumer")):
                    raw_pgs_hits[ch].setdefault(pos, []).append({
                        "vcf_rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"],
                        "alleles": ginfo["alleles"], "alt_ds": ginfo["alt_ds"], "max_gp": 1.0,
                        "is_consumer": bool(ginfo.get("is_consumer")),
                    })

        if need_rare:
            if ch == "MT":
                mt_summary["total"] += 1
                if ginfo["is_miss"]:
                    mt_summary["missing"] += 1
                elif ginfo["is_het"]:
                    mt_summary["het_or_heteroplasmy"] += 1
                    mt_summary["non_ref"] += 1
                    mt_nonref.append({"pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"]})
                elif ginfo["is_nonref"]:
                    mt_summary["non_ref"] += 1
                    mt_nonref.append({"pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"]})
                else:
                    mt_summary["hom_ref"] += 1
                for mp in MT_PATHOGENIC_SITES:
                    if abs(pos - mp) <= 2:
                        mt_pathogenic[str(mp)].append({
                            "pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str,
                            "gt": ginfo["gt"], "alleles": ginfo["alleles"], "is_nonref": ginfo["is_nonref"],
                        })
            elif ch == "X":
                if ginfo["is_nonref"] and rsid.startswith("rs"):
                    chrx_all_nonref.append({"pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"]})
                for g, win in chrx_windows.items():
                    if win["start"] <= pos <= win["end"]:
                        win["typed_total"] += 1
                        if ginfo["is_nonref"]:
                            win["typed_nonref"] += 1
                            win["nonref_variants"].append({"pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"]})
            elif ch in cg_by_chr:
                for g, s, e in cg_by_chr[ch]:
                    if s <= pos <= e:
                        clin_genes[g]["typed_total"] += 1
                        if ginfo["is_nonref"]:
                            clin_genes[g]["typed_nonref"] += 1
                            clin_genes[g]["nonref_variants"].append({"chrom": ch, "pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str, "gt": ginfo["gt"], "alleles": ginfo["alleles"]})

        if need_ancestry and not ginfo["is_miss"]:
            fb = ginfo["alleles"].split("/")[0]
            if ch == "Y":
                yrec = {"pos": pos, "rsid": rsid, "vcf_ref": ref, "vcf_alt": alt_str, "gt": ginfo["gt"], "base": fb, "is_het": ginfo["is_het"]}
                y_rows[pos] = yrec
                if rsid.startswith("rs"):
                    y_by_rs[rsid] = yrec
            elif ch == "MT":
                mt_rows.append({"pos": pos, "rsid": rsid, "vcf_ref": ref, "vcf_alt": alt_str, "gt": ginfo["gt"], "base": fb, "is_het": ginfo["is_het"]})

    print(f"  [OK] Sisendfail ({input_format}) skaneeritud ({total_variants:,} rida, {time.time() - t0:.2f} s, proov={sample_id}, versioon={build})")
    return {
        "sample_id": sample_id, "build": build, "input_format": input_format,
        "total_variants": total_variants, "total_called": total_called, "total_missing": total_missing,
        "chrom_counts": dict(chrom_counts), "auto_snps": auto_snps,
        "raw_panel_hits": raw_panel_hits, "raw_pgs_pos": raw_pgs_pos, "raw_pgs_rs": raw_pgs_rs, "raw_pgs_hits": raw_pgs_hits,
        "mt_summary": mt_summary, "mt_nonref": mt_nonref, "mt_pathogenic": mt_pathogenic,
        "chrx_windows": chrx_windows, "chrx_all_nonref": chrx_all_nonref, "clinical_gene_windows": clin_genes,
        "y_rows": y_rows, "y_by_rs": y_by_rs, "mt_rows": mt_rows,
    }


def scan_imputed_vcfs(
    imp_dir: Path,
    target_pos_by_chr: dict[str, set[int]],
    panel_rsids_by_chr: Optional[dict[str, set[str]]] = None,
) -> dict[str, Any]:
    hits: dict[str, dict[int, list[dict]]] = defaultdict(dict)
    rs_hits: dict[str, dict[str, list[dict]]] = defaultdict(dict)
    t0 = time.time()
    chroms = sorted({c for c in target_pos_by_chr if c in AUTO_CHROMS and target_pos_by_chr[c]}, key=lambda x: int(x))
    scanned = 0
    for ch in chroms:
        vcf_p = imp_dir / f"imputed_chr{ch}.vcf.gz"
        if not vcf_p.exists():
            continue
        scanned += 1
        tpos = target_pos_by_chr[ch]
        trs = (panel_rsids_by_chr or {}).get(ch, set())
        with gzip.open(vcf_p, "rt", encoding="utf-8", errors="replace") as gz:
            for line in gz:
                if line.startswith("#"):
                    continue
                t1 = line.find("\t")
                t2 = line.find("\t", t1 + 1)
                pos = int(line[t1 + 1:t2])
                pos_hit = pos in tpos
                rs_hit = False
                if not pos_hit and trs:
                    t3 = line.find("\t", t2 + 1)
                    if line[t2 + 1:t3] in trs:
                        rs_hit = True
                if not pos_hit and not rs_hit:
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) < 10:
                    continue
                rsid, ref, alt_str = cols[2], cols[3].upper(), cols[4].upper()
                ginfo = parse_gt_info(cols[8], cols[9], ref, alt_str)
                rec = {
                    "chrom": ch, "pos": pos, "vcf_rsid": rsid, "rsid": rsid,
                    "ref": ref, "alt": alt_str, "gt": ginfo["gt"],
                    "alleles": ginfo["alleles"], "alt_ds": ginfo["alt_ds"], "max_gp": ginfo["max_gp"],
                }
                if pos_hit:
                    hits[ch].setdefault(pos, []).append(rec)
                if rs_hit:
                    rs_hits[ch].setdefault(rsid, []).append(rec)
    print(f"  [OK] Imputeeritud VCF-id skaneeritud ({scanned} kromosoomi, {time.time() - t0:.1f} s)")
    return {"by_pos": hits, "by_rsid": rs_hits}


# ---------------------------------------------------------------------------
# 1. QC ja ROH
# ---------------------------------------------------------------------------


def compute_qc_and_roh(raw_data: dict[str, Any]) -> dict[str, Any]:
    build = raw_data.get("build", "GRCh37")
    auto_mb_map = GRCH38_AUTO_MB if build == "GRCh38" else GRCH37_AUTO_MB
    per_chrom: dict[str, dict[str, Any]] = {}
    sparse_chroms: list[str] = []

    chr_order = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
    for ch in chr_order + sorted(set(raw_data["chrom_counts"].keys()) - set(chr_order)):
        cc = raw_data["chrom_counts"].get(ch)
        if not cc:
            continue
        nc = cc["n_called"]
        het_pct = round(100.0 * cc["n_het"] / nc, 3) if nc else 0.0
        mb = auto_mb_map.get(ch)
        snps_per_mb = round(nc / mb, 1) if mb else None
        is_sparse = (ch in AUTO_CHROMS) and ((snps_per_mb is not None and snps_per_mb < 40.0) or het_pct < 13.0)
        if is_sparse:
            sparse_chroms.append(ch)
        per_chrom[ch] = {**cc, "het_pct": het_pct, "snps_per_mb": snps_per_mb, "sparse_flag": is_sparse}

    y_called = per_chrom.get("Y", {}).get("n_called", 0)
    x_het = per_chrom.get("X", {}).get("het_pct", 0.0)
    if y_called >= 100 and x_het < 5.0:
        inferred_sex = "Mees (XY)"
    elif y_called < 50 and x_het > 10.0:
        inferred_sex = "Naine (XX)"
    else:
        inferred_sex = "Määramata"

    MAX_GAP, MIN_SNPS = 500_000, 50
    strict_tracts, tol_tracts = [], []
    auto_snps = raw_data["auto_snps"]
    for cnum in range(1, 23):
        ch = str(cnum)
        if ch in sparse_chroms:
            continue
        pts = sorted(auto_snps.get(ch, []), key=lambda x: x[0])
        called = [(p, st) for p, st in pts if st in (0, 1)]
        if not called:
            continue
        blocks, cur = [], [called[0]]
        for p, st in called[1:]:
            if p - cur[-1][0] <= MAX_GAP:
                cur.append((p, st))
            else:
                blocks.append(cur)
                cur = [(p, st)]
        blocks.append(cur)

        for blk in blocks:
            n = len(blk)
            i = 0
            while i < n:
                if blk[i][1] != 0:
                    i += 1
                    continue
                j = i
                while j < n and blk[j][1] == 0:
                    j += 1
                length = blk[j - 1][0] - blk[i][0]
                if (j - i) >= MIN_SNPS and length >= 1_000_000:
                    strict_tracts.append({"chrom": ch, "start": blk[i][0], "end": blk[j - 1][0], "length_bp": length, "length_mb": round(length / 1e6, 3), "n_snps": j - i, "n_het": 0})
                i = j
            het_idxs = [k for k, (_, st) in enumerate(blk) if st == 1]
            if not het_idxs:
                length = blk[-1][0] - blk[0][0]
                if n >= MIN_SNPS and length >= 1_000_000:
                    tol_tracts.append({"chrom": ch, "start": blk[0][0], "end": blk[-1][0], "length_bp": length, "length_mb": round(length / 1e6, 3), "n_snps": n, "n_het": 0})
            else:
                bounds = [-1] + het_idxs + [n]
                used_end, a = -1, 0
                while a < len(bounds) - 1:
                    if a <= used_end:
                        a += 1
                        continue
                    best_b = None
                    si = bounds[a] + 1
                    if si >= n:
                        break
                    for b in range(a + 1, len(bounds)):
                        ei = bounds[b] - 1
                        if ei < si:
                            continue
                        n_s, nh = ei - si + 1, b - a - 1
                        if nh > max(1, n_s // 100):
                            if nh >= 2 and b - a > 12:
                                break
                            continue
                        length = blk[ei][0] - blk[si][0]
                        if n_s >= MIN_SNPS and length >= 1_500_000:
                            best_b = (b, si, ei, n_s, nh, length)
                    if best_b is not None:
                        b, si, ei, n_s, nh, length = best_b
                        tol_tracts.append({"chrom": ch, "start": blk[si][0], "end": blk[ei][0], "length_bp": length, "length_mb": round(length / 1e6, 3), "n_snps": n_s, "n_het": nh})
                        used_end, a = b - 1, b
                    else:
                        a += 1

    strict_tracts.sort(key=lambda x: x["length_bp"], reverse=True)
    tol_tracts.sort(key=lambda x: x["length_bp"], reverse=True)
    total_auto_mb = round(sum(auto_mb_map.values()), 1)
    callable_mb = round(sum(v for k, v in auto_mb_map.items() if k not in sparse_chroms), 1)

    def summarize(tracts: list[dict]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for thr in (1.0, 1.5, 2.0, 5.0):
            sub = [t for t in tracts if t["length_mb"] >= thr]
            out[f"ge_{thr}_mb"] = {"count": len(sub), "total_mb": round(sum(t["length_bp"] for t in sub) / 1e6, 3)}
        out["f_roh_1_5mb_pct"] = round(out["ge_1.5_mb"]["total_mb"] / callable_mb * 100.0, 3) if callable_mb else 0.0
        out["top10"] = tracts[:10]
        return out

    cr = round(100.0 * raw_data["total_called"] / raw_data["total_variants"], 3) if raw_data["total_variants"] else 0.0
    return {
        "sample_id": raw_data["sample_id"], "build": build,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "total_variants": raw_data["total_variants"], "total_called": raw_data["total_called"],
        "total_missing": raw_data["total_missing"], "call_rate_pct": cr,
        "inferred_sex": inferred_sex, "sparse_chromosomes": sparse_chroms,
        "callable_autosomal_mb": callable_mb, "total_autosomal_mb": total_auto_mb,
        "per_chromosome": per_chrom, "roh_strict_0het": summarize(strict_tracts),
        "roh_tolerant_1het_per_100": summarize(tol_tracts),
    }


# ---------------------------------------------------------------------------
# 2. Paneelid (700 markerit, 17 puhast teemat + kliinilised tõlgendused)
# ---------------------------------------------------------------------------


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
        markers = [m for m in markers if gf in (m.get("gene") or "").lower() or gf in (m.get("rsid") or "").lower() or gf in (m.get("desc") or "").lower()]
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

        # Automaatne kliiniline tõlgendus
        interp_status = interp_label = interp_text = None
        ci = m.get("clin_interp")
        if ci and best and best["alleles"] != "—":
            obs = [a.upper() for a in best["alleles"].split("/") if a in BASES]
            ea = ci["ea"].upper()
            ea_c = sum(1 for a in obs if a == ea)
            interp_label = ci["label_et"]
            interp_text = ci["hom_et"] if ea_c >= 2 else (ci["het_et"] if ea_c == 1 else ci["ref_et"])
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
            "topic": m["topic"], "topics": m.get("topics", [m["topic"]]),
            "topic_et": TOPIC_LABELS_ET.get(m["topic"], m["topic"]),
            "desc": m.get("desc", ""), "af_nfe": m.get("af_nfe"), "af_est": m.get("af_est"),
            "source": source, "alleles": best["alleles"] if best else "—", "gt": best["gt"] if best else "—",
            "alt_count": best["alt_count"] if best else None, "zygosity": best["zygosity"] if best else "puudu",
            "max_gp": best["max_gp"] if best else None, "strand_note": best["strand_note"] if best else None,
            "interp_status": interp_status, "interp_label": interp_label, "interp_text": interp_text,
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
            "| Status | Gene | rsID | Genotype | Description |" if en else "| Olek | Geen | rsID | Genotüüp | Tõlgendus |",
            "|---|---|---|---|---|",
        ]
        for h in panel_res["highlights"][:25]:
            txt = h["desc"] if en else f"{h['interp_label']}: {h['interp_text']}"
            lines.append(f"| **{h['interp_status']}** | **{h['gene']}** | `{h['rsid']}` | **{h['alleles']}** | {txt} |")
        lines.append("")

    grouped: dict[str, list[dict]] = defaultdict(list)
    for r in panel_res["markers"]:
        grouped[r["topic"]].append(r)
    for topic in sorted(grouped.keys()):
        rows = grouped[topic]
        lines.append(f"## {tr_topic(topic, lang)} (`{topic}`, {len(rows)} {'markers' if en else 'markerit'})")
        lines.append("")
        lines.append("| rsID | Gene | Chr:Pos | Ref/Alt | Genotype | ALT | Source | GP | EST AF | Description |" if en else "| rsID | Geen | Chr:Pos | Ref/Alt | Genotüüp | ALT | Allikas | GP | EST AF | Kirjeldus / tõlgendus |")
        lines.append("|---|---|---|---|---|---:|---|---:|---:|---|")
        for r in rows:
            gp_s = fmt_num(r["max_gp"], 2, "", lang) if r["max_gp"] is not None else "—"
            af_s = fmt_num(r["af_est"] * 100.0, 1, "%", lang) if r["af_est"] is not None else (fmt_num(r["af_nfe"] * 100.0, 1, "%*", lang) if r["af_nfe"] is not None else "—")
            ac_s = str(r["alt_count"]) if r["alt_count"] is not None else "—"
            desc = (r["desc"] if en else (r.get("interp_text") or r["desc"] or "")).replace("|", "/").replace("\n", " ")[:95]
            lines.append(f"| `{r['rsid']}` | **{r['gene'] or '—'}** | {r['chrom']}:{r['pos']} | {r['ref']}/{r['alt']} | **{r['alleles']}** | {ac_s} | {r['source']} | {gp_s} | {af_s} | {desc} |")
        lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 3. Polügeensed skoorid (48 sisseehitatud mudelit + GRCh37/GRCh38)
# ---------------------------------------------------------------------------


def load_af_cache() -> tuple[dict[str, dict], dict[str, dict]]:
    by_pos: dict[str, dict] = {}
    by_rs: dict[str, dict] = {}
    if AF_CACHE_FILE.exists():
        try:
            by_pos = json.loads(AF_CACHE_FILE.read_text(encoding="utf-8"))
            for k, rec in by_pos.items():
                parts = k.split(":")
                rs = rec.get("rsid")
                if rs and len(parts) == 3:
                    by_rs[f"{rs}:{parts[2]}"] = rec
        except Exception:
            by_pos = {}
    return by_pos, by_rs


def save_af_cache(cache: dict[str, dict]) -> None:
    PGS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    AF_CACHE_FILE.write_text(json.dumps(cache, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")


def fetch_pgs_scoring_file(pgs_id: str, build: str, offline: bool) -> Path:
    PGS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    b_tag = "GRCh38" if build == "GRCh38" else "GRCh37"
    cached = PGS_CACHE_DIR / f"{pgs_id}_hmPOS_{b_tag}.txt.gz"
    if cached.exists():
        return cached
    if offline:
        raise FileNotFoundError(f"PGS mudel {pgs_id} ({b_tag}) puudub kohalikust vahemälust ja --offline on sees.")
    url = f"https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{pgs_id}/ScoringFiles/Harmonized/{pgs_id}_hmPOS_{b_tag}.txt.gz"
    print(f"  [NET] Laadin PGS Catalogist alla {pgs_id} ({b_tag})...")
    req = urllib.request.Request(url, headers={"User-Agent": "GenoomiAnaluusaator/2.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        cached.write_bytes(resp.read())
    return cached


def fetch_pgs_metadata(pgs_id: str, offline: bool) -> dict[str, Any]:
    if offline:
        return {"pgs_id": pgs_id, "label_et": pgs_id, "author": "PGS Catalog", "polarity": "neutral", "invert_sign": False}
    try:
        req = urllib.request.Request(f"https://www.pgscatalog.org/rest/score/{pgs_id}", headers={"User-Agent": "GenoomiAnaluusaator/2.0", "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            meta = json.loads(resp.read().decode("utf-8"))
        pub = meta.get("publication") or {}
        return {
            "pgs_id": pgs_id, "key": pgs_id.lower(), "label_et": meta.get("trait_reported") or meta.get("name") or pgs_id,
            "author": pub.get("firstauthor") or "PGS Catalog", "polarity": "neutral", "invert_sign": False,
            "note_et": f"Allalaaditud PGS Catalogist ({meta.get('name', pgs_id)}).",
        }
    except Exception:
        return {"pgs_id": pgs_id, "key": pgs_id.lower(), "label_et": pgs_id, "author": "PGS Catalog", "polarity": "neutral", "invert_sign": False}


def parse_pgs_file(gz_path: Path, invert_sign: bool = False) -> list[dict[str, Any]]:
    variants: list[dict[str, Any]] = []
    orig_is_37 = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        cols = None
        for line in gz:
            if line.startswith("#"):
                if line.lower().startswith("#genome_build="):
                    gb = line.split("=", 1)[1].strip().lower()
                    if any(tok in gb for tok in ("grch37", "hg19", "b37", "ncbi37")):
                        orig_is_37 = True
                continue
            parts = line.rstrip("\r\n").split("\t")
            if cols is None:
                cols = parts
                continue
            r = dict(zip(cols, parts))
            ch = norm_chrom(r.get("hm_chr") or r.get("chr_name") or "")
            pos_s = (r.get("hm_pos") or r.get("chr_position") or "").strip()
            if ch not in AUTO_CHROMS or not pos_s.isdigit():
                continue
            orig_ch = norm_chrom(r.get("chr_name") or ch)
            orig_pos_s = (r.get("chr_position") or "").strip()
            pos37 = int(orig_pos_s) if (orig_is_37 and orig_ch == ch and orig_pos_s.isdigit()) else None
            ea = (r.get("effect_allele") or "").strip().upper()
            oa = (r.get("other_allele") or r.get("hm_inferOtherAllele") or "").strip().upper()
            try:
                w = float((r.get("effect_weight") or "").strip())
            except ValueError:
                continue
            if invert_sign:
                w = -w
            rsid = (r.get("hm_rsID") or r.get("rsID") or "").strip()
            pgs_af = None
            af_s = (r.get("allelefrequency_effect") or "").strip()
            if af_s:
                try:
                    val = float(af_s)
                    if 0.0 < val < 1.0:
                        pgs_af = val
                except ValueError:
                    pass
            variants.append({"chrom": ch, "pos": int(pos_s), "pos37": pos37, "rsid": rsid, "ea": ea, "oa": oa, "w": w, "pgs_af": pgs_af})
    return variants


def post_myvariant_batch(queries: list[str], scopes: str, assembly: str = "hg19") -> list[dict]:
    body = urllib.parse.urlencode({"q": ",".join(queries), "scopes": scopes, "fields": MYVARIANT_FIELDS, "assembly": assembly}).encode("utf-8")
    req = urllib.request.Request("https://myvariant.info/v1/query", data=body, headers={"User-Agent": "GenoomiAnaluusaator/2.0", "Content-Type": "application/x-www-form-urlencoded"}, method="POST")
    with urllib.request.urlopen(req, timeout=45) as resp:
        res = json.loads(resp.read().decode("utf-8"))
        return res if isinstance(res, list) else []


def extract_mv_af(hit: dict) -> tuple[Optional[float], Optional[float], Optional[float]]:
    nfe = fin = est = None
    for sn in ("gnomad_genome", "gnomad_exome"):
        af = (hit.get(sn) or {}).get("af") if isinstance(hit.get(sn), dict) else None
        if isinstance(af, dict):
            if nfe is None and af.get("af_nfe") is not None:
                nfe = float(af["af_nfe"])
            if fin is None and af.get("af_fin") is not None:
                fin = float(af["af_fin"])
            if est is None and af.get("af_nfe_est") is not None:
                est = float(af["af_nfe_est"])
    return nfe, fin, est


def resolve_missing_pgs_afs_online(variants: list[dict], af_by_pos: dict[str, dict], af_by_rs: dict[str, dict]) -> int:
    missing = [
        v for v in variants
        if f"{v['chrom']}:{v['pos']}:{v['ea']}" not in af_by_pos
        and f"{v['rsid']}:{v['ea']}" not in af_by_rs
        and v.get("rsid", "").startswith("rs")
    ]
    if not missing:
        return 0
    print(f"  [NET] Pärin myvariant.info-st {len(missing)} puuduvat alleelisagedust...")
    by_rs = defaultdict(list)
    for v in missing:
        by_rs[v["rsid"]].append(v)
    rs_list = sorted(by_rs.keys())
    added = 0
    for i in range(0, len(rs_list), 200):
        try:
            hits = post_myvariant_batch(rs_list[i:i + 200], "dbsnp.rsid", assembly="hg19")
        except Exception as exc:
            print(f"  [HOIATUS] myvariant.info päring ebaõnnestus: {exc}")
            break
        for h in hits:
            if not isinstance(h, dict) or h.get("notfound"):
                continue
            qrs = h.get("query")
            dbsnp = h.get("dbsnp") or {}
            dref, dalt = str(dbsnp.get("ref") or "").upper(), str(dbsnp.get("alt") or "").upper()
            nfe, fin, est = extract_mv_af(h)
            if nfe is None or not dref or not dalt:
                continue
            for v in by_rs.get(qrs, []):
                ea = v["ea"]
                k = f"{v['chrom']}:{v['pos']}:{ea}"
                if ea == dalt:
                    rec = {"nfe": round(nfe, 6), "fin": round(fin, 6) if fin is not None else None, "est": round(est, 6) if est is not None else None, "rsid": qrs}
                elif ea == dref:
                    rec = {"nfe": round(1.0 - nfe, 6), "fin": round(1.0 - fin, 6) if fin is not None else None, "est": round(1.0 - est, 6) if est is not None else None, "rsid": qrs}
                else:
                    continue
                af_by_pos[k] = rec
                af_by_rs[f"{qrs}:{ea}"] = rec
                added += 1
        time.sleep(0.15)
    if added:
        save_af_cache(af_by_pos)
    return added


def calc_pgs_stats(items: list[dict], p_key: str) -> dict[str, Any]:
    sub = [x for x in items if x.get(p_key) is not None and 0.0 < x[p_key] < 1.0]
    if not sub:
        return {"n": 0, "sum": 0.0, "mu": 0.0, "sd": 1.0, "z": 0.0, "pct": 50.0}
    s = sum(x["w"] * x["ea_ds"] for x in sub)
    mu = sum(2.0 * x[p_key] * x["w"] for x in sub)
    var = sum(2.0 * x[p_key] * (1.0 - x[p_key]) * (x["w"] ** 2) for x in sub)
    sd = math.sqrt(var) if var > 0 else 1.0
    z = (s - mu) / sd
    return {"n": len(sub), "sum": round(s, 5), "mu": round(mu, 5), "sd": round(sd, 5), "z": round(z, 3), "pct": round(100.0 * norm_cdf(z), 1)}


def prepare_pgs_models(requested_ids: Optional[list[str]], build: str, offline: bool) -> list[dict[str, Any]]:
    cfg_data = json.loads(PGS_CONFIG_FILE.read_text(encoding="utf-8")) if PGS_CONFIG_FILE.exists() else {"models": []}
    cfg_by_id = {m["pgs_id"].upper(): m for m in cfg_data.get("models", [])}
    ids = [x.strip().upper() for x in requested_ids if x.strip()] if requested_ids else list(cfg_by_id.keys())
    af_by_pos, af_by_rs = load_af_cache()

    prepared = []
    for pid in ids:
        is_builtin = pid in cfg_by_id
        meta = dict(cfg_by_id[pid]) if is_builtin else fetch_pgs_metadata(pid, offline)
        gz_path = fetch_pgs_scoring_file(pid, build, offline)
        variants = parse_pgs_file(gz_path, invert_sign=bool(meta.get("invert_sign", False)))
        if not offline and not is_builtin:
            resolve_missing_pgs_afs_online(variants, af_by_pos, af_by_rs)
        prepared.append({**meta, "variants": variants, "is_builtin": is_builtin})
    return prepared


def score_pgs_models(prepared_models: list[dict[str, Any]], raw_data: dict[str, Any], imp_data: Optional[dict[str, Any]]) -> dict[str, Any]:
    af_by_pos, af_by_rs = load_af_cache()
    imp_by_pos = (imp_data or {}).get("by_pos", {})
    raw_pgs_hits = raw_data["raw_pgs_hits"]
    raw_pgs_pos = raw_data["raw_pgs_pos"]
    raw_pgs_rs = raw_data["raw_pgs_rs"]
    used_imputed = imp_data is not None
    build = raw_data.get("build", "GRCh37")

    results = []
    for m in prepared_models:
        scored, missing = [], []
        variants = m["variants"]
        total_w2 = sum(v["w"] ** 2 for v in variants)
        scored_w2 = 0.0
        n_typed = n_imp = 0

        for v in variants:
            ch, pos, ea, oa, w = v["chrom"], v["pos"], v["ea"], v["oa"], v["w"]
            cands = imp_by_pos.get(ch, {}).get(pos, []) if used_imputed else []
            if not cands:
                cands = raw_pgs_hits.get(ch, {}).get(pos, [])
            match = ea_is_alt = None
            consumer_ea_ds: Optional[float] = None
            for c in cands:
                ref, alt = c["ref"], c["alt"]
                if c.get("is_consumer") and not ref:
                    obs = [a.upper() for a in c["alleles"].split("/") if a in BASES]
                    if len(obs) != 2:
                        continue
                    oset = set(obs)
                    if oa in BASES and oset.issubset({ea, oa}):
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == ea))
                        break
                    elif oa in BASES and not is_palindromic(ea, oa) and oset.issubset({revcomp(ea), revcomp(oa)}):
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == revcomp(ea)))
                        break
                    elif oa not in BASES and len(ea) == 1:
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == ea))
                        break
                    continue
                if len(ref) != 1 or len(alt) != 1 or c.get("alt_ds") is None:
                    continue
                if oa in BASES and {ea, oa} == {ref, alt}:
                    match, ea_is_alt = c, (ea == alt)
                    break
                elif oa in BASES and not is_palindromic(ea, oa) and {revcomp(ea), revcomp(oa)} == {ref, alt}:
                    match, ea_is_alt = c, (revcomp(ea) == alt)
                    break
                elif oa not in BASES and ea in {ref, alt}:
                    match, ea_is_alt = c, (ea == alt)
                    break
                elif oa not in BASES and len(ea) == 1 and not is_palindromic(ref, alt) and revcomp(ea) in {ref, alt}:
                    match, ea_is_alt = c, (revcomp(ea) == alt)
                    break
            if not match:
                missing.append({"rsid": v["rsid"], "chrom": ch, "pos": pos, "w": round(w, 6)})
                continue

            ea_ds = consumer_ea_ds if consumer_ea_ds is not None else (match["alt_ds"] if ea_is_alt else (2.0 - match["alt_ds"]))
            is_t = (ch, pos) in raw_pgs_pos or (bool(v["rsid"]) and v["rsid"] in raw_pgs_rs)
            n_typed += 1 if is_t else 0
            n_imp += 0 if is_t else 1

            af_rec = af_by_pos.get(f"{ch}:{pos}:{ea}") if build == "GRCh37" else None
            if not af_rec and v["rsid"]:
                af_rec = af_by_rs.get(f"{v['rsid']}:{ea}")
            if not af_rec and v.get("pos37"):
                af_rec = af_by_pos.get(f"{ch}:{v['pos37']}:{ea}")
            if af_rec and af_rec.get("nfe") is not None and 0.0 < af_rec["nfe"] < 1.0:
                p_nfe = af_rec["nfe"]
                p_fin = af_rec["fin"] if (af_rec.get("fin") is not None and 0.0 < af_rec["fin"] < 1.0) else p_nfe
                p_est = af_rec["est"] if (af_rec.get("est") is not None and 0.0 < af_rec["est"] < 1.0) else p_nfe
            else:
                p_nfe = p_fin = p_est = v.get("pgs_af")

            if p_nfe is not None and 0.0 < p_nfe < 1.0:
                scored_w2 += w ** 2
            pal_pair = (match["ref"], match["alt"]) if (match["ref"] and match["alt"]) else (ea, oa if oa in BASES else "")
            amb_pal = bool(pal_pair[0] and pal_pair[1] and is_palindromic(pal_pair[0], pal_pair[1]) and (p_nfe is not None and 0.40 <= p_nfe <= 0.60))
            scored.append({
                "rsid": v["rsid"] or match["vcf_rsid"], "chrom": ch, "pos": pos,
                "ref": match["ref"], "alt": match["alt"], "ea": ea, "w": w,
                "alleles": match["alleles"], "ea_ds": round(ea_ds, 4), "max_gp": match["max_gp"],
                "is_typed": is_t, "p_nfe": p_nfe, "p_fin": p_fin, "p_est": p_est, "amb_pal": amb_pal,
                "contrib_est": round(w * (ea_ds - 2.0 * p_est), 6) if p_est is not None else 0.0,
            })

        w2_cov = round(100.0 * scored_w2 / total_w2, 2) if total_w2 else 0.0
        mean_gp = round(sum(x["max_gp"] for x in scored) / len(scored), 4) if scored else 0.0
        split_res = None
        if m.get("region_split"):
            rc = m["region_split"]
            rch = str(rc["chrom"])
            rstart = int(rc.get("start38", rc["start"]) if build == "GRCh38" else rc["start"])
            rend = int(rc.get("end38", rc["end"]) if build == "GRCh38" else rc["end"])
            in_r = [x for x in scored if x["chrom"] == rch and rstart <= x["pos"] <= rend]
            out_r = [x for x in scored if not (x["chrom"] == rch and rstart <= x["pos"] <= rend)]
            split_res = {
                "name": rc["name"], "in_region_count": len(in_r),
                "in_region_est": calc_pgs_stats(in_r, "p_est"), "in_region_nfe": calc_pgs_stats(in_r, "p_nfe"),
                "outside_region_count": len(out_r),
                "outside_region_est": calc_pgs_stats(out_r, "p_est"), "outside_region_nfe": calc_pgs_stats(out_r, "p_nfe"),
            }

        results.append({
            "pgs_id": m["pgs_id"], "key": m.get("key", m["pgs_id"].lower()),
            "label_et": m.get("label_et", m["pgs_id"]), "author": m.get("author", ""),
            "group": m.get("group", "Muu"), "polarity": m.get("polarity", "neutral"),
            "sex_specific": m.get("sex_specific"),
            "ocean_trait": m.get("ocean_trait"),
            "invert_sign": bool(m.get("invert_sign", False)), "note_et": m.get("note_et", ""),
            "total_snps": len(variants), "matched_snps": len(scored), "typed_snps": n_typed,
            "imputed_snps": n_imp, "w2_coverage_pct": w2_cov, "mean_max_gp": mean_gp,
            "stats_est": calc_pgs_stats(scored, "p_est"), "stats_nfe": calc_pgs_stats(scored, "p_nfe"),
            "stats_fin": calc_pgs_stats(scored, "p_fin"),
            "stats_nopal_est": calc_pgs_stats([x for x in scored if not x["amb_pal"]], "p_est"),
            "region_split": split_res,
            "top_positive_drivers": sorted(scored, key=lambda x: x["contrib_est"], reverse=True)[:5],
            "top_negative_drivers": sorted(scored, key=lambda x: x["contrib_est"])[:5],
            "missing_count": len(missing),
        })

    return {
        "sample_id": raw_data["sample_id"], "build": build,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "used_imputed": used_imputed, "models": results,
    }


def render_pgs_markdown(pgs_res: dict[str, Any], lang: str = "et", inferred_sex: Optional[str] = None) -> str:
    en = (lang == "en")
    mode = ("raw + Beagle 5.5 imputation" if pgs_res["used_imputed"] else "direct genotypes only") if en else ("toor-VCF + Beagle 5.5 imputeering" if pgs_res["used_imputed"] else "ainult sisendfail")
    lines = [
        f"# {'Polygenic Risk Scores (PGS) Summary' if en else 'Polügeensete skooride (PGS) kokkuvõte'} ({pgs_res['sample_id']}, {pgs_res.get('build', 'GRCh37')})",
        "",
        f"{'Generated' if en else 'Genereeritud'}: `{pgs_res['generated_at']}` | {'Mode' if en else 'Režiim'}: **{mode}** | {'Models' if en else 'Mudeleid'}: **{len(pgs_res['models'])}**",
        "",
        "| Model | Trait | SNPs | Weight cov. (w²) | EST Percentile (Z) | NFE Percentile (Z) | No-palindr. (EST) | Notes / Region Split |" if en else "| Mudel | Tunnus | SNP-e | Kaalu katvus (w²) | EST protsentiil (Z) | NFE protsentiil (Z) | Ilma palindr. (EST) | Märkus / regiooni jaotus |",
        "|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for r in pgs_res["models"]:
        est, nfe, np_est = r["stats_est"], r["stats_nfe"], r["stats_nopal_est"]
        note = pgs_direction_hint(r["pgs_id"], r.get("polarity", "risk"), lang) if en else (pgs_direction_hint(r["pgs_id"], r.get("polarity", "risk"), lang) or r.get("note_et", ""))
        s_badge, _ = sex_context_badge(r.get("sex_specific"), inferred_sex, lang)
        if s_badge:
            s_tag = f" *({s_badge} — {'carrier/offspring' if en else 'kandlus/järglastele'})*"
            note = (note + s_tag).strip()
        if r.get("region_split"):
            sp = r["region_split"]
            is_hla = ("MHC" in sp["name"] or "HLA" in sp["name"])
            ld_hint = (" *(HLA/LD inflation — interpret non-MHC primarily)*" if en else " *(HLA/LD võimendus — hinda eeskätt muu genoomi skoori)*") if is_hla else ""
            out_lbl = "Rest of genome" if en else "Muu genoom"
            sp_name = tr_region_split(sp["name"], lang)
            note = f"{sp_name}: {fmt_pct(sp['in_region_est']['pct'], lang)} ({sp['in_region_count']} SNP) | {out_lbl}: **{fmt_pct(sp['outside_region_est']['pct'], lang)}** ({sp['outside_region_count']} SNP){ld_hint}"
        lines.append(
            f"| `{r['pgs_id']}` | **{tr_pgs_label(r, lang)}** | {est['n']}/{r['total_snps']} | {fmt_num(r['w2_coverage_pct'], 1, '%', lang)} | "
            f"**{fmt_pct(est['pct'], lang)}** ({est['z']:+.2f}) | {fmt_pct(nfe['pct'], lang)} ({nfe['z']:+.2f}) | {fmt_pct(np_est['pct'], lang)} | {note} |"
        )
    has_neuro = any(
        r.get("group") in ("Neuroloogia ja neurodegeneratsioon", "Neuroloogia ja uni")
        or r.get("pgs_id") in ("PGS004116", "PGS004924", "PGS001827", "PGS001831", "ALS_GWAS15", "LBD_GWAS5")
        for r in pgs_res["models"]
    )
    has_ocean = any(
        r.get("ocean_trait") in ("O", "C", "E", "A", "N")
        or r.get("group") == "Isiksusejooned (Big Five / OCEAN)"
        for r in pgs_res["models"]
    )
    if has_neuro or has_ocean:
        lines.append("")
    if has_neuro:
        lines.append(
            "> **Neurodegeneration caveat:** SNP arrays and standard short-read VCFs CANNOT measure repeat expansions (`C9orf72` GGGGCC in ALS/FTD, `HTT` CAG in Huntington's disease); `rs3849942` tags the Northern European founder haplotype only. Offline `ClinVar` screens coding variants in major monogenic genes (`APP`, `PSEN1`, `PSEN2`, `MAPT`, `GRN`, `SOD1`, `LRRK2`, `GBA1`, `PRNP`, `TARDBP`, `FUS`)."
            if en else
            "> **Neurodegeneratsiooni märkus:** SNP-kiibid ja standardsed lühilugemiga VCF-id EI SUUDA mõõta kordusekspansioone (`C9orf72` GGGGCC ALS/FTD-s, `HTT` CAG Huntingtoni tõves); `rs3849942` tähistab vaid Põhja-Euroopa rajajahaplotüüpi. Võrguvaba `ClinVar` sõel kontrollib kodeerivaid variante peamistes monogeensetes geenides (`APP`, `PSEN1`, `PSEN2`, `MAPT`, `GRN`, `SOD1`, `LRRK2`, `GBA1`, `PRNP`, `TARDBP`, `FUS`)."
        )
    if has_ocean:
        lines.append(
            "> **Big Five (OCEAN) scientific note:** Polygenic personality indices reflect modest statistical tendencies (`h²_SNP ≈ 5–15%`, out-of-sample `PGS R² ≈ 1–3%`). These neutral shifts are NOT a psychological diagnosis, personality test, or destiny — environment, upbringing, and life experiences account for the vast majority of personality variation."
            if en else
            "> **Big Five (OCEAN) teaduslik märkus:** Isiksusejoonte polügeensed indeksid peegeldavad vaid tagasihoidlikku statistilist eelsoodumust (`h²_SNP ≈ 5–15%`, polügeenne seletusvõime `R² ≈ 1–3%`). Need neutraalsed populatsiooninihked EI OLE psühholoogiline diagnoos ega ettemääratus — keskkond, kasvatus ja elukogemus kujundavad lõviosa isiksusest."
        )
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 4. Haruldased / mtDNA / chrX / 12 kliinilise geeni katvuse audit
# ---------------------------------------------------------------------------


def _extract_mv_clinvar(hit: dict) -> list[str]:
    cv = hit.get("clinvar")
    if not isinstance(cv, dict):
        return []
    rcv = cv.get("rcv")
    if isinstance(rcv, dict):
        rcv = [rcv]
    if not isinstance(rcv, list):
        return []
    out = []
    for item in rcv:
        if isinstance(item, dict) and item.get("clinical_significance") and str(item["clinical_significance"]) not in out:
            out.append(str(item["clinical_significance"]))
    return out


def _audit_rsids_online(candidates: list[dict], label: str, build: str) -> dict[str, Any]:
    rsids = sorted({c["rsid"] for c in candidates if c.get("rsid", "").startswith("rs")})
    if not rsids:
        return {"queried": 0, "verified_alt": 0, "swaps_eliminated": 0, "flagged": []}
    print(f"  [NET] Kontrollin {label} ({len(rsids)} rsID-d) myvariant.info-st...")
    hits_by_rs: dict[str, list[dict]] = defaultdict(list)
    asm = "hg38" if build == "GRCh38" else "hg19"
    for i in range(0, len(rsids), 200):
        try:
            for h in post_myvariant_batch(rsids[i:i + 200], "dbsnp.rsid", assembly=asm):
                if isinstance(h, dict) and not h.get("notfound"):
                    hits_by_rs[h.get("query")].append(h)
        except Exception as exc:
            print(f"  [HOIATUS] myvariant.info {label} päring ebaõnnestus: {exc}")
            break
        time.sleep(0.15)

    verified = swaps = 0
    flagged = []
    for c in candidates:
        obs = set(c["alleles"].split("/"))
        matched = None
        for h in hits_by_rs.get(c.get("rsid", ""), []):
            dbsnp = h.get("dbsnp") or {}
            dalt = str(dbsnp.get("alt") or "").upper()
            if dalt and dalt in obs:
                matched = (h, str(dbsnp.get("ref") or "").upper(), dalt)
                break
        if not matched:
            swaps += 1
            continue
        verified += 1
        h, dref, dalt = matched
        nfe, fin, est = extract_mv_af(h)
        cadd = h.get("cadd") or {}
        if isinstance(cadd, list):
            cadd = cadd[0] if cadd else {}
        cons = cadd.get("consequence")
        cons = cons[0] if isinstance(cons, list) and cons else cons
        phred = cadd.get("phred")
        phred = phred[0] if isinstance(phred, list) and phred else phred
        cv = _extract_mv_clinvar(h)
        is_path = "pathogenic" in " ".join(cv).lower() and "benign" not in " ".join(cv).lower()
        is_rare = nfe is not None and nfe < 0.02
        is_coding = cons is not None and any(k in str(cons).upper() for k in CODING_KEYWORDS)
        if is_path or (is_rare and (is_coding or (phred is not None and float(phred) >= 20.0))):
            flagged.append({"rsid": c["rsid"], "pos": c["pos"], "alleles": c["alleles"], "dbsnp_ref": dref, "dbsnp_alt": dalt, "af_nfe": nfe, "af_est": est, "consequence": cons, "cadd_phred": phred, "clinvar": cv})
    return {"queried": len(rsids), "verified_alt": verified, "swaps_eliminated": swaps, "flagged": flagged}


def build_rare_audit(raw_data: dict[str, Any], online: bool = False) -> dict[str, Any]:
    path_sum, n_tested, n_nonref = [], 0, 0
    for pos, desc in MT_PATHOGENIC_SITES.items():
        hits = raw_data["mt_pathogenic"].get(str(pos), [])
        tested, nonref = len(hits) > 0, any(h["is_nonref"] for h in hits)
        n_tested += 1 if tested else 0
        n_nonref += 1 if nonref else 0
        path_sum.append({"pos": pos, "desc": desc, "tested": tested, "non_ref_found": nonref, "calls": hits})
    out: dict[str, Any] = {
        "sample_id": raw_data["sample_id"], "build": raw_data.get("build", "GRCh37"),
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"), "online_checked": online,
        "mt_summary": raw_data["mt_summary"], "mt_pathogenic_tested_count": n_tested,
        "mt_pathogenic_nonref_count": n_nonref, "mt_pathogenic_sites": path_sum,
        "mt_nonref_variants": raw_data["mt_nonref"], "chrx_clinical_windows": raw_data["chrx_windows"],
        "chrx_total_nonref_rsids": len(raw_data["chrx_all_nonref"]), "clinical_gene_windows": raw_data["clinical_gene_windows"],
    }
    if online:
        cg_cands = [v for info in raw_data["clinical_gene_windows"].values() for v in info["nonref_variants"]]
        out["online_audit"] = {
            "chrx": _audit_rsids_online(raw_data["chrx_all_nonref"], "chrX", out["build"]),
            "clinical_12genes": _audit_rsids_online(cg_cands, "12 kliinilist geeni", out["build"]),
        }
    return out


# ---------------------------------------------------------------------------
# 5. Päritolu (ISOGG Y-DNA + PhyloTree 17 mtDNA)
# ---------------------------------------------------------------------------


def call_ydna_isogg(y_rows: dict[int, dict], build: str = "GRCh37") -> dict[str, Any]:
    pos_file, tree_file = REF_DIR / "yleaf_isogg_positions_hg19.txt.gz", REF_DIR / "yleaf_isogg_tree.json.gz"
    if not y_rows:
        return {"status": "puuduvad_Y_andmed", "haplogroup": None}
    if build == "GRCh38":
        return {"status": "grch38_y_puu_puudu", "haplogroup": None, "note": "ISOGG kohalik Y-DNA koordinaadipuu on GRCh37 peal."}
    if not pos_file.exists() or not tree_file.exists():
        return {"status": "viitefailid_puudu", "haplogroup": None}

    with gzip.open(tree_file, "rt", encoding="utf-8") as fh:
        tree = json.load(fh)
    children = {c for chs in tree.values() for c in chs}
    paths: dict[str, list[str]] = {}

    def dfs(node: str, cur: list[str]) -> None:
        paths[node] = cur
        for ch in tree.get(node, []):
            if ch not in paths:
                dfs(ch, cur + [ch])

    for r in [n for n in tree if n not in children]:
        dfs(r, [r])

    hg_der: dict[str, dict[int, tuple]] = defaultdict(dict)
    hg_anc: dict[str, dict[int, tuple]] = defaultdict(dict)
    matched_pos = set()
    with gzip.open(pos_file, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7 or not parts[3].isdigit():
                continue
            marker, hg, pos, anc, der = parts[1], parts[2], int(parts[3]), parts[5].upper(), parts[6].upper()
            u = y_rows.get(pos)
            if not u or u["is_het"]:
                continue
            ub = u["base"].upper()
            if ub not in BASES or anc not in BASES or der not in BASES:
                continue
            su = {u["vcf_ref"].upper(), u["vcf_alt"].upper()} - {"."}
            if len(su) == 2 and su <= BASES and su != {anc, der}:
                continue
            matched_pos.add(pos)
            if ub == der:
                hg_der[hg][pos] = (marker, pos, f"{anc}->{der}", ub, u["rsid"])
            elif ub == anc:
                hg_anc[hg][pos] = (marker, pos, f"{anc}->{der}", ub, u["rsid"])

    def lookup(node: str):
        d, a = dict(hg_der.get(node, {})), dict(hg_anc.get(node, {}))
        d.update(hg_der.get(node + "~", {}))
        a.update(hg_anc.get(node + "~", {}))
        return d, a

    scored = []
    for node, path in paths.items():
        if node.endswith("*"):
            continue
        p_der, p_anc = {}, {}
        node_der, _ = lookup(node)
        for p in path:
            d, a = lookup(p)
            p_der.update(d)
            p_anc.update(a)
        if p_der:
            scored.append((len(p_der) - 3.0 * len(p_anc) + 0.01 * len(path), len(p_der), len(p_anc), len(node_der), len(path), node, path))

    if not scored:
        return {"status": "ei_leitud", "haplogroup": None, "matched_positions": len(matched_pos)}
    scored.sort(key=lambda x: (-x[0], -x[1], x[2], -x[3], -x[4]))
    supported_chain, deepest = [], scored[0][5]
    for p in scored[0][6]:
        d, a = lookup(p)
        if d:
            deepest = p
            supported_chain.append({"clade": p, "derived_count": len(d), "ancestral_count": len(a), "key_markers": [x[0] for x in list(d.values())[:6]]})
    return {"status": "ok", "haplogroup": deepest, "matched_y_positions": len(matched_pos), "path_derived_total": scored[0][1], "path_ancestral_total": scored[0][2], "supported_chain": supported_chain}


def call_mtdna_phylotree(mt_rows: list[dict]) -> dict[str, Any]:
    tree_f, w_f, rcrs_f = REF_DIR / "pt17_tree.xml.gz", REF_DIR / "pt17_weights.txt.gz", REF_DIR / "rCRS_NC_012920.1.fasta"
    if not mt_rows:
        return {"status": "puuduvad_MT_andmed", "haplogroup": None}
    if not (tree_f.exists() and w_f.exists() and rcrs_f.exists()):
        return {"status": "viitefailid_puudu", "haplogroup": None}

    rcrs = "".join(l.strip().upper() for l in rcrs_f.read_text(encoding="utf-8").splitlines() if not l.startswith(">"))
    weights: dict[str, float] = {}
    with gzip.open(w_f, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("\t")
            if len(parts) >= 2:
                try:
                    weights[parts[0].strip()] = float(parts[1])
                except ValueError:
                    pass

    tested = {
        r["pos"]: {**r, "rcrs_base": rcrs[r["pos"] - 1]}
        for r in mt_rows
        if 1 <= r["pos"] <= len(rcrs)
        and r["base"].upper() in BASES
        and (not r["vcf_ref"] or rcrs[r["pos"] - 1] in (r["vcf_ref"].upper(), r["vcf_alt"].upper()))
    }
    obs_diffs = {p: f"{p}{r['base'].upper()}" for p, r in tested.items() if r["base"].upper() != r["rcrs_base"]}
    obs_set = set(obs_diffs.values())

    with gzip.open(tree_f, "rb") as fh:
        root = ET.parse(fh).getroot()
    hg_profiles: dict[str, tuple[list[str], dict[int, str]]] = {}

    def dfs(el, path: list[str], cur: dict[int, str]) -> None:
        for child in el.findall("haplogroup"):
            name = child.attrib.get("name", "")
            ns = dict(cur)
            for p_el in child.findall("./details/poly"):
                if not p_el.text:
                    continue
                m = re.fullmatch(r"(\d+)([ACGTacgt])", p_el.text.strip().rstrip("!"))
                if m:
                    pos, base = int(m.group(1)), m.group(2).upper()
                    if 1 <= pos <= len(rcrs):
                        ns.pop(pos, None) if base == rcrs[pos - 1] else ns.__setitem__(pos, base)
            hg_profiles[name] = (path + [name], ns)
            dfs(child, path + [name], ns)

    dfs(root, [], {})
    mw = lambda mut: weights.get(mut, 10.0)
    w_obs = sum(mw(m) for m in obs_set)
    scored = []
    for name, (path, state) in hg_profiles.items():
        exp = {f"{pos}{b}" for pos, b in state.items() if pos in tested}
        found, miss, extra = exp & obs_set, exp - obs_set, obs_set - exp
        wf, we = sum(mw(m) for m in found), sum(mw(m) for m in exp)
        kulc = 1.0 if (we == 0 and w_obs == 0) else (0.0 if (we == 0 or w_obs == 0) else 0.5 * ((wf / we) + (wf / w_obs)))
        scored.append((kulc, len(found), len(miss), len(extra), len(exp), name, sorted(found), sorted(miss), sorted(extra), path))

    scored.sort(key=lambda x: (-x[0], -x[1], x[2], x[3], len(x[9])))
    best = scored[0]
    return {
        "status": "ok", "haplogroup": best[5], "score": round(best[0], 4), "valid_tested_mt_snps": len(tested),
        "observed_rcrs_diffs": sorted(obs_diffs.values()), "found_defining": best[6], "missing_defining": best[7], "extra_variants": best[8],
        "top5": [{"haplogroup": r[5], "score": round(r[0], 4), "found": r[1], "expected": r[4], "missing": r[2]} for r in scored[:5]],
    }


def export_23andme_zip(vcf_path: Path, out_dir: Path, build: str, imp_dir: Optional[Path] = None, include_imputed: bool = False) -> Path:
    by_chr: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    seen_pos: dict[str, set[int]] = defaultdict(set)
    seen_rs: set[str] = set()
    for kind, payload in iter_dna_variants(vcf_path, REF_DIR):
        if kind != "VAR":
            continue
        ch, pos, rsid, _, _, ginfo = payload
        if ch not in AUTO_CHROMS and ch not in ("X", "Y", "MT"):
            continue
        rs = rsid if rsid and rsid != "." else f"i{ch}_{pos}"
        if ginfo["is_miss"]:
            gstr = "--"
        else:
            parts = ginfo["alleles"].split("/")
            if any(a not in BASES for a in parts):
                continue
            gstr = "".join(sorted(parts)) if len(parts) == 2 else parts[0]
        by_chr[ch].append((pos, rs, gstr))
        seen_pos[ch].add(pos)
        seen_rs.add(rs)

    added_imp = 0
    if include_imputed and imp_dir is not None:
        for cnum in range(1, 23):
            ch = str(cnum)
            vcf_gz = imp_dir / f"imputed_chr{ch}.vcf.gz"
            if not vcf_gz.exists():
                continue
            last_pos = -10_000
            with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    if line.startswith("#"):
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    pos = int(cols[1])
                    if pos in seen_pos[ch] or pos - last_pos < 2_500:
                        continue
                    rs = cols[2]
                    if not rs.startswith("rs") or rs in seen_rs or not rs[2:].isdigit() or int(rs[2:]) >= 15_000_000:
                        continue
                    ref, alt = cols[3].upper(), cols[4].upper()
                    if ref not in BASES or alt not in BASES:
                        continue
                    ginfo = parse_gt_info(cols[8], cols[9], ref, alt)
                    if ginfo["is_miss"] or ginfo["max_gp"] < 0.95:
                        continue
                    parts = ginfo["alleles"].split("/")
                    if len(parts) == 2:
                        by_chr[ch].append((pos, rs, "".join(sorted(parts))))
                        seen_pos[ch].add(pos)
                        seen_rs.add(rs)
                        last_pos = pos
                        added_imp += 1

    txt_name = "genoom_23andme_imputed.txt" if (include_imputed and added_imp) else "genoom_23andme.txt"
    zip_path = out_dir / txt_name.replace(".txt", ".zip")
    lines = [f"# Generated locally by genoomi_analuusaator.py v2 ({build})", "# rsid\tchromosome\tposition\tgenotype"]
    total = 0
    for ch in [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]:
        recs = sorted(by_chr.get(ch, []), key=lambda x: (x[0], x[1]))
        for pos, rs, gstr in recs:
            lines.append(f"{rs}\t{ch}\t{pos}\t{gstr}")
            total += 1
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        zf.writestr(txt_name, "\n".join(lines) + "\n")
    print(f"  [OK] 23andMe eksport: {total:,} SNP-i (lisatud imp={added_imp:,}) -> {zip_path}")
    return zip_path


# ---------------------------------------------------------------------------
# Käsujoone liides (CLI)
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--vcf", "--input", "-i", dest="vcf", type=str, default=argparse.SUPPRESS, help="Sisend DNA-fail (.vcf, .vcf.gz, 23andMe/AncestryDNA .txt, MyHeritage .csv või .zip).")
    common.add_argument("--imputed-dir", type=str, default=argparse.SUPPRESS, help="Beagle imputeeritud kaust (imputed_chr1..22.vcf.gz).")
    common.add_argument("--no-imputed", action="store_true", default=argparse.SUPPRESS, help="Kasuta ainult sisendfaili (ilma imputeeringuta).")
    common.add_argument("--build", choices=("auto", "grch37", "grch38"), default=argparse.SUPPRESS, help="Genoomi versioon (vaikimisi auto).")
    common.add_argument("--lang", choices=("et", "en"), default=argparse.SUPPRESS, help="Raporti ja liidese keel: et (eesti) või en (English).")
    common.add_argument("--labs", type=str, default=argparse.SUPPRESS, help="Laboritulemuste JSON fail.")
    common.add_argument("--no-labs", action="store_true", default=argparse.SUPPRESS, help="Ära lisa laboritulemusi raportisse.")
    common.add_argument("--out-dir", type=str, default=argparse.SUPPRESS, help="Väljundkaust (vaikimisi ./tulemused).")

    p = argparse.ArgumentParser(
        prog="genoomi_analuusaator.py",
        description="Ühtne kohalik genoomi analüsaator v3.2 (VCF, 23andMe, MyHeritage, AncestryDNA; GRCh37 & GRCh38; --lang et|en): QC/ROH, 17 elundkonda (sh naiste reproduktiivtervis, neurodegeneratsioon ja Big Five / OCEAN), CPIC ravimikaart, 48 PGS mudelit, ClinVar/ACMG SF v3.2, päritolu, 2 genoomi võrdlus, laborid ja kohalik veebiliides.",
    )
    p.add_argument("--vcf", "--input", "-i", dest="vcf", type=str, default=None, help="Sisend DNA-fail (.vcf, .vcf.gz, 23andMe/AncestryDNA .txt, MyHeritage .csv või .zip).")
    p.add_argument("--imputed-dir", type=str, default=None, help="Valikuline Beagle imputeeritud kaust (imputed_chr1..22.vcf.gz).")
    p.add_argument("--no-imputed", action="store_true", default=False, help="Kasuta ainult sisendfaili.")
    p.add_argument("--build", choices=("auto", "grch37", "grch38"), default="auto", help="Genoomi versioon (auto / grch37 / grch38).")
    p.add_argument("--lang", choices=("et", "en"), default="et", help="Raporti keel: et (vaikimisi) või en (English).")
    p.add_argument("--labs", type=str, default=None, help="Valikuline laboritulemuste JSON fail (vaata vereanaluusid.naide.json).")
    p.add_argument("--no-labs", action="store_true", default=False, help="Eira laboritulemuste faili.")
    p.add_argument("--out-dir", type=str, default=str(DEFAULT_OUT_DIR), help="Väljundkaust (vaikimisi ./tulemused).")

    sub = p.add_subparsers(dest="cmd", required=True, help="Vali alamkäsk")
    sub.add_parser("qc", parents=[common], help="VCF kvaliteedikontroll, GRCh37/38 tuvastus, sugu ja ROH (F_ROH).")

    sp_pan = sub.add_parser("panels", parents=[common], help="Kureeritud markerite analüüs 17 tasakaalustatud elundkonnas + tõlgendused.")
    sp_pan.add_argument("--topic", type=str, default=None, help="Filtreeri elundkonna järgi (komaga eraldatud, nt neurodegeneratsioon,isiksusejooned_ocean,farmakogeneetika).")
    sp_pan.add_argument("--gene", type=str, default=None, help="Filtreeri geeni, rsID või märksõna järgi (nt APOE, CYP2C19, SOD1, WSCD2).")
    sp_pan.add_argument("--list-topics", action="store_true", help="Kuva kõik 17 elundkonnakategooriat.")

    sub.add_parser("pgx", parents=[common], help="CPIC farmakogeneetika mootor + prinditav 1-lk ravimikaart (MD + HTML).")

    sp_pgs = sub.add_parser("pgs", parents=[common], help="48 tasakaalustatud (või uute) PGS skooride arvutus (gnomAD EST/FIN/NFE, GRCh37 & GRCh38).")
    sp_pgs.add_argument("--ids", type=str, default=None, help="Komaga eraldatud PGS ID-d (vaikimisi kõik 48 mudelit).")
    sp_pgs.add_argument("--offline", action="store_true", help="Keela internetipäringud ja kasuta ainult kohalikku vahemälu.")

    sp_cv = sub.add_parser("clinvar", parents=[common], help="Võrguvaba kogu genoomi ClinVar (ACMG SF v3.2 + P/LP + riskifaktorid + ravimivastus) sõel.")
    sp_cv.add_argument("--update-clinvar", action="store_true", help="Lae NCBI FTP-st alla värske ClinVar indeks (GRCh37/GRCh38).")
    sp_cv.add_argument("--include-imputed", action="store_true", help="Skaneeri lisaks toor-VCF-ile ka imputeeritud kromosoome (GP >= 0.90).")

    sp_rare = sub.add_parser("rare", parents=[common], help="mtDNA 10 patogeense koha, chrX ja 12 peamise kliinilise geeni katvuse audit.")
    sp_rare.add_argument("--online", action="store_true", help="Kontrolli mitte-REF rsID-sid lisaks myvariant.info kaudu.")

    sub.add_parser("ancestry", parents=[common], help="Y-DNA (ISOGG) ja mtDNA (PhyloTree 17) haplogruppide määramine.")

    sp_cmp = sub.add_parser("compare", parents=[common], help="Võrdle 2 genoomi (KING sugulus, erinevused ja Mendeli pärandumine).")
    sp_cmp.add_argument("--vcf1", "--input1", dest="vcf1", type=str, required=True, help="1. genoomi DNA-fail (VCF, 23andMe, MyHeritage või AncestryDNA).")
    sp_cmp.add_argument("--vcf2", "--input2", dest="vcf2", type=str, required=True, help="2. genoomi DNA-fail (VCF, 23andMe, MyHeritage või AncestryDNA).")

    sp_exp = sub.add_parser("export", parents=[common], help="Loo võrguvaba täisraport (HTML) ja/või 23andMe v5 ZIP.")
    sp_exp.add_argument("--format", choices=("html", "23andme", "both"), default="html", help="Ekspordi vorming (vaikimisi html).")
    sp_exp.add_argument("--include-imputed", action="store_true", help="Lisa 23andMe ZIP-i ka kõrge kindlusega imputeeritud SNP-id.")

    sp_ui = sub.add_parser("ui", parents=[common], help="Käivita kohalik käsureavaba veebiliides (127.0.0.1).")
    sp_ui.add_argument("--port", type=int, default=8765, help="Kohalik port (vaikimisi 8765).")
    sp_ui.add_argument("--no-browser", action="store_true", help="Ära ava brauserit automaatselt.")

    sp_all = sub.add_parser("all", parents=[common], help="Käivita KÕIK analüüsid (qc + 17 elundkonda + pgx + 48 pgs + clinvar + rare + ancestry + HTML).")
    sp_all.add_argument("--ids", type=str, default=None, help="Valikuline PGS ID-de loend (vaikimisi kõik 48 mudelit).")
    sp_all.add_argument("--offline", action="store_true", help="Keela PGS internetipäringud (kõik 48 mudelit töötavad niikuinii võrguvabalt).")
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
    out_dir = Path(args.out_dir)
    if args.no_labs:
        labs_path = None
    elif args.labs:
        labs_path = Path(args.labs) if Path(args.labs).exists() else None
    else:
        labs_path = auto_discover_labs()

    if args.cmd == "panels" and args.list_topics:
        pm, _ = load_panels()
        hdr = f"Total {pm['total_unique_markers']} unique markers across {len(pm['topics'])} balanced organ systems (GRCh37 + GRCh38):\n" if lang == "en" else f"Kokku {pm['total_unique_markers']} unikaalset markerit {len(pm['topics'])} tasakaalustatud elundkonnas (GRCh37 + GRCh38):\n"
        print(hdr)
        for t, cnt in pm["topics"].items():
            print(f"  {t:30s} {cnt:4d}  ({tr_topic(t, lang)})")
        return 0

    if args.cmd == "ui":
        out_dir.mkdir(parents=True, exist_ok=True)
        run_local_ui_server(
            script_path=Path(__file__).resolve(),
            default_vcf=Path(args.vcf) if args.vcf else auto_discover_vcf(),
            default_imp=Path(args.imputed_dir) if args.imputed_dir else auto_discover_imputed(),
            default_out=out_dir,
            default_labs=labs_path,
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
        print(f"=== {'Genome Comparison' if lang == 'en' else 'Genoomide võrdlus'} ({build}) ===")
        _, all_markers = load_panels()
        res = compare_two_genomes(v1, v2, all_markers, build, open_text, norm_chrom, parse_gt_info, align_panel_call, out_dir, ref_dir=REF_DIR, lang=lang)
        k = res["kinship"]
        print(f"  [SUGULUS] {k['relationship_et']} (KING phi={k['king_kinship_phi']:+.4f}, IBS0={k['ibs0_pct']}%, ühiseid={k['shared_autosomal_snps']:,})")
        print(f"  [PANEELID] Erinevaid markereid: {res['panel_diff_count']}/{res['panel_compared_count']} | Retsessiivseid kandluspaare: {len(res['recessive_pair_alerts'])}")
        print(f"  [OK] Raport -> {out_dir / 'vordlus_raport.html'}")
        return 0

    if args.cmd == "export" and args.format == "html":
        out_dir.mkdir(parents=True, exist_ok=True)
        rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], labs_path=labs_path, lang=lang)
        print(f"  [OK] HTML raport loodud -> {rp}")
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

    print(f"=== Genoomi-uurija v3.2 | käsk: {args.cmd} | vorming: {in_fmt} | versioon: {build} | keel: {lang} ===")
    print(f"  Sisendfail    : {vcf_path}")
    print(f"  Imputeering   : {imp_dir if imp_dir else 'ei kasutata (ainult sisendfail)'}")
    print(f"  Väljundkaust  : {out_dir}")

    if args.cmd == "export":
        if args.format in ("html", "both"):
            rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], labs_path=labs_path, lang=lang)
            print(f"  [OK] HTML raport loodud -> {rp}")
        if args.format in ("23andme", "both"):
            export_23andme_zip(vcf_path, out_dir, build=build, imp_dir=imp_dir, include_imputed=args.include_imputed)
        return 0

    if args.cmd == "clinvar":
        if args.update_clinvar:
            update_clinvar_index(build, REF_DIR, norm_chrom)
        sid = vcf_path.stem
        for kind, payload in iter_dna_variants(vcf_path, REF_DIR):
            if kind == "META":
                sid = payload["sample_id"]
            break
        cv_res = run_clinvar_screen(vcf_path, build, REF_DIR, open_text, norm_chrom, parse_gt_info, sid, imp_dir=imp_dir, include_imputed=args.include_imputed)
        write_json(out_dir / "clinvar_soel.json", cv_res)
        (out_dir / "clinvar_soel.md").write_text(render_clinvar_markdown(cv_res, lang=lang), encoding="utf-8")
        if cv_res.get("status") == "ok":
            print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Muud P/LP: {cv_res['pathogenic_other_count']} | Riskifaktorid: {cv_res.get('risk_factor_count', 0)} | Ravimivastus: {cv_res['drug_response_count']} | Kaitse: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")
        else:
            print(f"  [VIGA] {cv_res.get('error')}")
        return 0

    need_qc = args.cmd in ("qc", "all")
    need_panels = args.cmd in ("panels", "pgx", "all")
    need_pgx = args.cmd in ("pgx", "all")
    need_pgs = args.cmd in ("pgs", "all")
    need_clinvar = args.cmd in ("all",)
    need_rare = args.cmd in ("rare", "pgx", "all")
    need_anc = args.cmd in ("ancestry", "all")

    panel_markers: Optional[list[dict]] = None
    if need_panels:
        if args.cmd == "pgx":
            _, panel_markers = load_panels(topics=["farmakogeneetika"])
        else:
            topics = args.topic.split(",") if getattr(args, "topic", None) else None
            _, panel_markers = load_panels(topics=topics, gene_filter=getattr(args, "gene", None))
        print(f"  Paneelimarkereid: {len(panel_markers)}")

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
        print(f"  PGS mudeleid  : {len(prepared_pgs)} ({sum(len(s) for s in pgs_targets.values()):,} unikaalset positsiooni)")

    raw_data = scan_raw_vcf(
        vcf_path=vcf_path, build=build, panel_markers=panel_markers,
        pgs_targets=pgs_targets if need_pgs else None, pgs_rsids=pgs_rsids if need_pgs else None,
        need_qc=need_qc, need_rare=need_rare, need_ancestry=need_anc,
    )

    imp_data = None
    if imp_dir is not None and (need_panels or need_pgs):
        combined_pos: dict[str, set[int]] = defaultdict(set)
        panel_rs_by_chr: dict[str, set[str]] = defaultdict(set)
        if panel_markers:
            for m in panel_markers:
                ch = norm_chrom(m["chrom"])
                if ch in AUTO_CHROMS and m.get("pos37"):
                    combined_pos[ch].add(int(m["pos37"]))
                    panel_rs_by_chr[ch].add(m["rsid"])
        for ch, s in pgs_targets.items():
            combined_pos[ch].update(s)
        imp_data = scan_imputed_vcfs(imp_dir, combined_pos, panel_rs_by_chr)

    qc_res = None
    if need_qc:
        qc_res = compute_qc_and_roh(raw_data)
        write_json(out_dir / "qc_ja_roh.json", qc_res)
        print(f"  [QC] Sugu: {qc_res['inferred_sex']} | Call-rate: {qc_res['call_rate_pct']}% | Hõredad: {qc_res['sparse_chromosomes']} | F_ROH: {qc_res['roh_strict_0het']['f_roh_1_5mb_pct']}% (tol. {qc_res['roh_tolerant_1het_per_100']['f_roh_1_5mb_pct']}%)")

    pan_res = None
    if need_panels and panel_markers is not None:
        pan_res = evaluate_panels(panel_markers, raw_data["raw_panel_hits"], imp_data, raw_data["sample_id"], build)
        if args.cmd != "pgx":
            write_json(out_dir / "paneelid_tulemused.json", pan_res)
            (out_dir / "paneelid_kokkuvote.md").write_text(render_panels_markdown(pan_res, lang=lang), encoding="utf-8")
            s = pan_res["summary"]
            print(f"  [PANEELID] Leitud {s['found_any']}/{s['total']} (RAW+IMP={s['raw_and_imp']}, RAW={s['raw_only']}, IMP={s['imp_only']}, PUUDU={s['missing']}) | Tippleide: {len(pan_res['highlights'])}")

    if need_pgx and pan_res is not None:
        pgx_res = evaluate_pgx_cpic(pan_res["markers"], raw_data["mt_pathogenic"], raw_data["sample_id"])
        write_json(out_dir / "pgx_tulemused.json", pgx_res)
        (out_dir / "pgx_ravimikaart.md").write_text(render_pgx_markdown(pgx_res, lang=lang), encoding="utf-8")
        wp = export_pgx_wallet_html(pgx_res, out_dir / "pgx_ravimikaart.html", lang=lang)
        print(f"  [PGX] Hinnatud {len(pgx_res['genes'])} ravimigeeni: {pgx_res['red_count']} PUNAST, {pgx_res['yellow_count']} KOLLAST, {pgx_res['green_count']} ROHELIST -> {wp}")

    if need_pgs:
        pgs_res = score_pgs_models(prepared_pgs, raw_data, imp_data)
        write_json(out_dir / "pgs_tulemused.json", pgs_res)
        inf_sex = qc_res["inferred_sex"] if qc_res else None
        (out_dir / "pgs_kokkuvote.md").write_text(render_pgs_markdown(pgs_res, lang=lang, inferred_sex=inf_sex), encoding="utf-8")
        print("  [PGS] Tulemused (gnomAD EST):")
        for m in pgs_res["models"]:
            extra = f" | väljaspool {m['region_split']['name']}: {m['region_split']['outside_region_est']['pct']:.1f}%" if m.get("region_split") else ""
            print(f"    {m['pgs_id']} {tr_pgs_label(m, lang):34s} -> {m['stats_est']['pct']:5.1f}% (Z={m['stats_est']['z']:+.2f}, n={m['stats_est']['n']}/{m['total_snps']}, w2={m['w2_coverage_pct']}%){extra}")

    if need_clinvar:
        cv_res = run_clinvar_screen(vcf_path, build, REF_DIR, open_text, norm_chrom, parse_gt_info, raw_data["sample_id"], imp_dir=imp_dir, include_imputed=bool(getattr(args, "clinvar_imputed", False)))
        write_json(out_dir / "clinvar_soel.json", cv_res)
        (out_dir / "clinvar_soel.md").write_text(render_clinvar_markdown(cv_res, lang=lang), encoding="utf-8")
        if cv_res.get("status") == "ok":
            print(f"  [CLINVAR] ACMG SF v3.2: {cv_res['acmg_sf_v32_count']} | Muud P/LP: {cv_res['pathogenic_other_count']} | Riskifaktorid: {cv_res.get('risk_factor_count', 0)} | Ravimivastus: {cv_res['drug_response_count']} | Kaitse: {cv_res['protective_count']} ({cv_res['elapsed_s']} s)")

    if args.cmd in ("rare", "all"):
        rare_res = build_rare_audit(raw_data, online=bool(getattr(args, "online", False) or getattr(args, "online_rare", False)))
        write_json(out_dir / "haruldased_ja_mt_chrx.json", rare_res)
        ms = rare_res["mt_summary"]
        print(f"  [HARULDASED] mtDNA: {ms['total']} sondi, {ms['non_ref']} mitte-REF, heteroplasmiat={ms['het_or_heteroplasmy']}, patogeenseid={rare_res['mt_pathogenic_nonref_count']}/{rare_res['mt_pathogenic_tested_count']}")

    if need_anc:
        anc_res = {"sample_id": raw_data["sample_id"], "build": build, "generated_at": dt.datetime.now().isoformat(timespec="seconds"), "ydna": call_ydna_isogg(raw_data["y_rows"], build), "mtdna": call_mtdna_phylotree(raw_data["mt_rows"])}
        write_json(out_dir / "paritolu_kokkuvote.json", anc_res)
        print(f"  [PÄRITOLU] Y-DNA (ISOGG): {anc_res['ydna'].get('haplogroup')} | mtDNA (PhyloTree 17): {anc_res['mtdna'].get('haplogroup')} (skoor={anc_res['mtdna'].get('score')})")

    if args.cmd == "all":
        rp = export_full_html_report(out_dir, TOPIC_LABELS[lang], labs_path=labs_path, lang=lang)
        print(f"  [RAPORT] Võrguvaba täisraport -> {rp}")

    print(f"=== VALMIS ({time.time() - t0:.1f} s) ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
