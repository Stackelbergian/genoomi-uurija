#!/usr/bin/env python3
"""Universaalne DNA-failide lugemine (VCF, 23andMe, MyHeritage, AncestryDNA, FTDNA, .zip/.gz)
ja kakskeelne lokaliseerimiskiht (--lang et|en). 0 välissõltuvust.
"""
from __future__ import annotations

import contextlib
import gzip
import io
import zipfile
from pathlib import Path
from typing import Any, Iterator, Optional

BASES = {"A", "C", "G", "T"}
_RCRS_CACHE: Optional[str] = None

# ---------------------------------------------------------------------------
# 1. Universaalne DNA-failide tugi (VCF, 23andMe, AncestryDNA, MyHeritage/FTDNA)
# ---------------------------------------------------------------------------


def norm_chrom(ch: Any) -> str:
    s = str(ch or "").strip().upper()
    if s.startswith("CHR"):
        s = s[3:]
    if s in ("23", "25", "XY"):
        return "X"
    if s == "24":
        return "Y"
    if s in ("26", "M", "MTDNA"):
        return "MT"
    return s


def load_rcrs_seq(ref_dir: Path) -> str:
    global _RCRS_CACHE
    if _RCRS_CACHE is not None:
        return _RCRS_CACHE
    p = ref_dir / "rCRS_NC_012920.1.fasta"
    if p.exists():
        _RCRS_CACHE = "".join(
            l.strip().upper() for l in p.read_text(encoding="utf-8", errors="replace").splitlines() if not l.startswith(">")
        )
    else:
        _RCRS_CACHE = ""
    return _RCRS_CACHE


@contextlib.contextmanager
def open_dna_stream(path: Path) -> Iterator[tuple[io.TextIOBase, str]]:
    """Avab läbipaistvalt .vcf, .vcf.gz, .txt, .txt.gz, .csv, .csv.gz või .zip arhiivi."""
    suf = path.suffix.lower()
    if suf == ".zip":
        with zipfile.ZipFile(path, "r") as zf:
            members = [
                n for n in zf.namelist()
                if not n.endswith("/") and "__MACOSX" not in n and not Path(n).name.lower().startswith("readme")
            ]
            chosen = None
            for ext in (".vcf.gz", ".vcf", ".txt", ".csv", ".tsv"):
                for n in members:
                    if n.lower().endswith(ext):
                        chosen = n
                        break
                if chosen:
                    break
            if not chosen:
                if not members:
                    raise ValueError(f"ZIP arhiiv on tühi: {path}")
                chosen = members[0]
            with zf.open(chosen, "r") as raw_bin:
                if chosen.lower().endswith(".gz"):
                    with gzip.open(raw_bin, "rt", encoding="utf-8", errors="replace") as gz:
                        yield gz, Path(chosen).stem
                else:
                    yield io.TextIOWrapper(raw_bin, encoding="utf-8", errors="replace"), Path(chosen).stem
    elif suf == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as gz:
            yield gz, path.stem
    else:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            yield fh, path.stem


def detect_input_format(path: Path) -> str:
    """Tuvastab sisendfaili vormingu: 'vcf', '23andme', 'ancestry' või 'myheritage'."""
    with open_dna_stream(path) as (fh, _):
        for i, line in enumerate(fh):
            if i > 60:
                break
            s = line.strip()
            if not s:
                continue
            low = s.lower()
            if s.startswith("##fileformat=VCF") or s.startswith("#CHROM\t"):
                return "vcf"
            if "ancestrydna" in low or low.startswith("rsid\tchromosome\tposition\tallele1\tallele2"):
                return "ancestry"
            if "myheritage" in low or "rsid,chromosome,position,result" in low.replace('"', "").replace(" ", ""):
                return "myheritage"
            if "23andme" in low or low.startswith("# rsid\tchromosome\tposition\tgenotype") or low.startswith("rsid\tchromosome\tposition\tgenotype"):
                return "23andme"
            if not s.startswith("#"):
                if "," in s and len(s.split(",")) == 4:
                    return "myheritage"
                tabs = s.split("\t")
                if len(tabs) >= 10:
                    return "vcf"
                if len(tabs) == 5:
                    return "ancestry"
                if len(tabs) == 4:
                    return "23andme"
    return "vcf"


def parse_vcf_gt(fmt_str: str, sample_str: str, ref: str, alt_str: str) -> dict[str, Any]:
    fmap = dict(zip(fmt_str.split(":"), sample_str.split(":")))
    gt = fmap.get("GT", "./.")
    sep = "|" if "|" in gt else "/"
    gt_parts = gt.split(sep)
    all_alleles = [ref] + alt_str.split(",")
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

    gp_str, ds_str = fmap.get("GP", ""), fmap.get("DS", "")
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
        "alt_ds": alt_ds, "max_gp": max_gp, "is_consumer": False,
    }


def _make_consumer_gt(ch: str, pos: int, raw_alleles: list[str], rcrs: str) -> dict[str, Any]:
    clean = [a.strip().upper() for a in raw_alleles if a.strip() and a.strip() not in ("-", "0", ".", "N", "?")]
    if not clean or any(a in ("--", "00", "NC") for a in clean):
        return {
            "gt": "./.", "alleles": "./.", "idxs": [], "is_miss": True,
            "is_het": False, "is_nonref": False, "alt_ds": None, "max_gp": 1.0, "is_consumer": True,
        }
    is_het = (len(clean) == 2 and clean[0] != clean[1])
    alleles_str = "/".join(clean)
    is_nonref = False
    if ch == "MT" and rcrs and 1 <= pos <= len(rcrs):
        rb = rcrs[pos - 1]
        is_nonref = any(a != rb for a in clean if a in BASES)
    return {
        "gt": alleles_str, "alleles": alleles_str, "idxs": [], "is_miss": False,
        "is_het": is_het, "is_nonref": is_nonref, "alt_ds": None, "max_gp": 1.0, "is_consumer": True,
    }


def iter_dna_variants(path: Path, ref_dir: Path) -> Iterator[tuple[str, Any]]:
    """Voogedastab ühtses vormingus kirjed nii VCF, 23andMe, AncestryDNA kui MyHeritage/FTDNA failist.
    Esimene kirje on ('META', {'format': ..., 'sample_id': ...}), järgnevad
    ('VAR', (ch, pos, rsid, ref, alt_str, ginfo)).
    """
    fmt = detect_input_format(path)
    rcrs = load_rcrs_seq(ref_dir) if fmt != "vcf" else ""

    with open_dna_stream(path) as (fh, inner_stem):
        sample_id = path.stem.replace(".vcf", "").replace(".txt", "").replace(".csv", "")
        if not sample_id or sample_id == inner_stem:
            sample_id = inner_stem.replace(".vcf", "")
        meta_sent = False

        if fmt == "vcf":
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("#CHROM"):
                        cols = line.rstrip("\r\n").split("\t")
                        if len(cols) >= 10 and cols[9].strip():
                            sample_id = cols[9].strip()
                    continue
                if not meta_sent:
                    yield "META", {"format": "vcf", "sample_id": sample_id}
                    meta_sent = True
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 10:
                    continue
                ch = norm_chrom(parts[0])
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue
                ref, alt_str = parts[3].upper(), parts[4].upper()
                yield "VAR", (ch, pos, parts[2], ref, alt_str, parse_vcf_gt(parts[8], parts[9], ref, alt_str))
            if not meta_sent:
                yield "META", {"format": "vcf", "sample_id": sample_id}
            return

        yield "META", {"format": fmt, "sample_id": sample_id}
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if fmt == "myheritage":
                parts = [p.strip().strip('"').strip("'") for p in s.split(",")]
                if len(parts) < 4 or parts[0].lower() == "rsid":
                    continue
                rsid, ch_raw, pos_s, res = parts[0], parts[1], parts[2], parts[3].upper()
                try:
                    pos = int(pos_s)
                except ValueError:
                    continue
                ch = norm_chrom(ch_raw)
                raw_a = list(res) if res not in ("--", "00", "NC", "") else []
                yield "VAR", (ch, pos, rsid, "", "", _make_consumer_gt(ch, pos, raw_a, rcrs))
            elif fmt == "ancestry":
                parts = s.split("\t")
                if len(parts) < 5 or parts[0].lower() == "rsid":
                    continue
                rsid, ch_raw, pos_s, a1, a2 = parts[0], parts[1], parts[2], parts[3].upper(), parts[4].upper()
                try:
                    pos = int(pos_s)
                except ValueError:
                    continue
                ch = norm_chrom(ch_raw)
                raw_a = [a for a in (a1, a2) if a not in ("0", "-", ".", "")]
                yield "VAR", (ch, pos, rsid, "", "", _make_consumer_gt(ch, pos, raw_a, rcrs))
            else:  # 23andme
                parts = s.split("\t")
                if len(parts) < 4 or parts[0].lower() == "rsid":
                    continue
                rsid, ch_raw, pos_s, gt_s = parts[0], parts[1], parts[2], parts[3].upper()
                try:
                    pos = int(pos_s)
                except ValueError:
                    continue
                ch = norm_chrom(ch_raw)
                raw_a = list(gt_s) if gt_s not in ("--", "00", "NC", "") else []
                yield "VAR", (ch, pos, rsid, "", "", _make_consumer_gt(ch, pos, raw_a, rcrs))


# ---------------------------------------------------------------------------
# 2. Kakskeelne lokaliseerimine (--lang et | en)
# ---------------------------------------------------------------------------

TOPIC_LABELS = {
    "et": {
        "ainevahetus_ja_toitumine": "Ainevahetus ja toitumine",
        "endokrinoloogia_ja_hormoonid": "Endokrinoloogia ja hormoonid",
        "farmakogeneetika": "Farmakogeneetika (CPIC ravimid)",
        "immuunsus_ja_poletik": "Immuunsus, põletik ja hingamisteed",
        "isiksusejooned_ocean": "Isiksusejooned (Big Five / OCEAN)",
        "naiste_reproduktiivtervis": "Naiste reproduktiivtervis ja günekoloogia",
        "narvisusteem_ja_uni": "Närvisüsteem, mälu ja uni",
        "neerud_ja_uroloogia": "Neerud ja uroloogia",
        "neurodegeneratsioon": "Neurodegeneratsioon ja aju vananemine",
        "onkoloogia_ja_vahiennetus": "Onkoloogia ja vähiennetus",
        "parilikud_kandlusvariandid": "Pärilikud kandlusvariandid (Põhja-/Ida-Euroopa)",
        "paritolu_ja_evolutsioon": "Päritolu ja evolutsioon",
        "seedetrakt_ja_maks": "Seedetrakt, maks ja sapiteed",
        "silmad_ja_nahk": "Silmad ja nahk",
        "suda_ja_veresoonkond": "Süda ja veresoonkond",
        "tugi_ja_liikumiselundkond": "Tugi- ja liikumiselundkond",
        "veregrupid_ja_tunnused": "Veregrupid ja igapäevatunnused",
    },
    "en": {
        "ainevahetus_ja_toitumine": "Metabolism & Nutrition",
        "endokrinoloogia_ja_hormoonid": "Endocrinology & Hormones",
        "farmakogeneetika": "Pharmacogenetics (CPIC)",
        "immuunsus_ja_poletik": "Immunity, Inflammation & Respiratory",
        "isiksusejooned_ocean": "Personality Traits (Big Five / OCEAN)",
        "naiste_reproduktiivtervis": "Women's Reproductive & Gynecological Health",
        "narvisusteem_ja_uni": "Neurology, Cognition & Sleep",
        "neerud_ja_uroloogia": "Renal & Urology",
        "neurodegeneratsioon": "Neurodegeneration & Brain Aging",
        "onkoloogia_ja_vahiennetus": "Oncology & Cancer Prevention",
        "parilikud_kandlusvariandid": "Hereditary Carrier Screen (N/E European)",
        "paritolu_ja_evolutsioon": "Ancestry & Evolution",
        "seedetrakt_ja_maks": "Gastrointestinal, Liver & Biliary",
        "silmad_ja_nahk": "Ophthalmology & Dermatology",
        "suda_ja_veresoonkond": "Cardiovascular",
        "tugi_ja_liikumiselundkond": "Musculoskeletal & Connective Tissue",
        "veregrupid_ja_tunnused": "Blood Groups & Traits",
    },
}

PGS_LABELS_EN = {
    "PGS012581": "Coronary Artery Disease (CAD)",
    "PGS020005": "Atrial Fibrillation (AFib)",
    "PGS000665": "Ischemic Stroke",
    "PGS003456": "Venous Thromboembolism (VTE)",
    "PGS005321": "Systolic Blood Pressure (SBP)",
    "PGS005317": "Diastolic Blood Pressure (DBP)",
    "PGS000313": "Lipoprotein(a) / Lp(a)",
    "PGS002274": "LDL Cholesterol",
    "PGS012516": "HDL Cholesterol",
    "PGS000312": "Triglycerides (TG)",
    "PGS003729": "Type 2 Diabetes (T2D)",
    "PGS004610": "Body Mass Index (BMI)",
    "PGS012571": "Omega-3 Fatty Acids",
    "PGS019960": "Vitamin D (25-OH-D)",
    "PGS004252": "Asthma",
    "PGS004133": "Rheumatoid Arthritis",
    "PGS005307": "Psoriasis",
    "PGS001876": "Ankylosing Spondylitis",
    "PGS000316": "Celiac Disease",
    "PGS000759": "Hypothyroidism (Hashimoto / Thyroid)",
    "PGS004114": "Gout & Serum Urate",
    "PGS000004": "Breast Cancer",
    "PGS003394": "Ovarian Cancer (Epithelial)",
    "PGS002737": "Endometrial Cancer",
    "PGS003460": "Prostate Cancer",
    "PGS012583": "Colorectal Cancer",
    "PGS004247": "Cutaneous Melanoma",
    "PGS004116": "Alzheimer's Disease",
    "PGS004924": "Parkinson's Disease",
    "PGS001827": "All-Cause Dementia",
    "PGS001831": "Multiple Sclerosis (MS)",
    "ALS_GWAS15": "Amyotrophic Lateral Sclerosis (ALS · 15-SNP GWAS)",
    "LBD_GWAS5": "Lewy Body Dementia (LBD · 5-SNP GWAS)",
    "PGS003859": "Insomnia",
    "PGS000336": "Chronotype (Morningness)",
    "PGS001322": "Glaucoma",
    "PGS001834": "Age-Related Macular Degeneration (AMD)",
    "PGS001256": "Gallstones (Cholelithiasis)",
    "PGS001883": "Osteoporosis / Bone Density",
    "PGS001866": "Endometriosis",
    "PGS001032": "Uterine Fibroids (Leiomyoma)",
    "PCOS_GWAS14": "Polycystic Ovary Syndrome (PCOS · 14-SNP GWAS)",
    "PGS002821": "Age at Natural Menopause",
    "OCEAN_O_GWAS": "Openness to Experience (O · 7-SNP GWAS)",
    "OCEAN_C_GWAS": "Conscientiousness (C · 9-SNP GWAS)",
    "OCEAN_E_GWAS": "Extraversion (E · 16-SNP GWAS)",
    "OCEAN_A_GWAS": "Agreeableness (A · 6-SNP GWAS)",
    "PGS002561": "Neuroticism (N · PGS002561)",
}

PGS_GROUPS_EN = {
    "Süda ja veresoonkond": "Cardiovascular",
    "Ainevahetus ja toitumine": "Metabolism & Nutrition",
    "Immuunsus ja liigesed": "Immunity, Respiratory & Joints",
    "Onkoloogia (sõeluuring)": "Oncology (Screening)",
    "Neuroloogia ja neurodegeneratsioon": "Neurology & Neurodegeneration",
    "Neuroloogia ja uni": "Neurology & Sleep",
    "Silmad, seedetrakt ja luustik": "Eyes, GI & Skeletal",
    "Naiste tervis ja günekoloogia": "Women's Health & Gynecology",
    "Isiksusejooned (Big Five / OCEAN)": "Personality Traits (Big Five / OCEAN)",
    "Muu": "Other",
}

LAB_NAMES_EN = {
    "CHOL": "Total Cholesterol", "LDL": "LDL Cholesterol", "NONHDL": "Non-HDL Cholesterol",
    "TG": "Triglycerides", "HDL": "HDL Cholesterol", "UA": "Uric Acid",
    "CRP": "C-Reactive Protein (CRP)", "HBA1C": "HbA1c", "ALAT": "ALT (Liver)",
    "CREA": "Creatinine", "EGFR": "eGFR (Kidney)", "UACR": "Urine ACR",
    "TSH": "TSH (Thyroid)", "FT4": "Free T4", "B12": "Vitamin B12",
    "VITD": "Vitamin D (25-OH-D)", "PSA": "PSA (Prostate)",
}

SEX_EN = {"Mees (XY)": "Male (XY)", "Naine (XX)": "Female (XX)", "Määramata": "Undetermined"}
ALERT_EN = {"PUNANE": "RED", "KOLLANE": "YELLOW", "ROHELINE": "GREEN"}
STATUS_EN = {
    "kõrge": "high", "tähelepanu": "attention", "soodne": "favorable",
    "neutraalne": "neutral", "info": "info", "normis": "normal",
    "kõrgenenud": "elevated", "madal": "low",
}
ZYG_EN = {
    "homosügoot (2/2)": "homozygote (2/2)", "kandja / het (1/2)": "carrier / het (1/2)",
    "hemisügoot": "hemizygote", "homosügootne ALT (2/2)": "homozygous ALT (2/2)",
    "heterosügootne (1/2)": "heterozygous (1/2)", "homosügootne REF (0/2)": "homozygous REF (0/2)",
    "hemisügootne ALT": "hemizygous ALT", "hemisügootne REF": "hemizygous REF", "puudu": "missing",
}
REL_EN = {
    "Identne genoom / ühemunakaksikud": "Identical genome / Monozygotic twins",
    "1. astme sugulus: vanem – laps": "1st degree: Parent – Child",
    "1. astme sugulus: õde – vend": "1st degree: Full Siblings",
    "2. astme sugulus (vanavanem / onu-tädi / poolõde-vend)": "2nd degree (Grandparent / Aunt-Uncle / Half-sibling)",
    "3. astme sugulus (nõbu)": "3rd degree (First cousin)",
    "Mittesugulased (või kaugem kui 3. aste)": "Unrelated (or >3rd degree)",
}
PGX_DRUGS_EN = {
    "CYP2C19": "Clopidogrel, omeprazole/PPIs, citalopram/escitalopram/sertraline, voriconazole",
    "SLCO1B1": "Simvastatin, atorvastatin, rosuvastatin, pravastatin",
    "CYP2C9": "Warfarin, ibuprofen, celecoxib, meloxicam, flurbiprofen",
    "VKORC1": "Warfarin (vitamin K antagonists)",
    "CYP2D6": "Codeine, tramadol, tricyclic antidepressants, tamoxifen, ondansetron",
    "DPYD": "5-fluorouracil (5-FU), capecitabine",
    "TPMT / NUDT15": "Azathioprine, mercaptopurine, thioguanine",
    "UGT1A1": "Irinotecan, atazanavir (and bilirubin metabolism)",
    "CYP3A5": "Tacrolimus",
    "G6PD": "Rasburicase, primaquine, dapsone",
    "HLA-B*57:01 / *58:01": "Abacavir, allopurinol",
    "MT-RNR1": "Gentamicin, streptomycin, amikacin (aminoglycosides)",
}
PGX_PHENOTYPE_EN = {
    "Aeglane metaboliseerija (PM)": "Poor Metabolizer (PM)",
    "Vahepealne metaboliseerija (IM)": "Intermediate Metabolizer (IM)",
    "Ülikiire metaboliseerija (UM)": "Ultrarapid Metabolizer (UM)",
    "Kiire metaboliseerija (RM)": "Rapid Metabolizer (RM)",
    "Normaalne metaboliseerija (NM)": "Normal Metabolizer (NM)",
    "Madal funktsioon (kõrge statiinirisk)": "Poor Function (high statin myopathy risk)",
    "Vähenenud funktsioon (mõõdukas risk)": "Decreased Function (moderate risk)",
    "Normaalne statiinitransport": "Normal Function",
    "Kõrge varfariinitundlikkus": "High Warfarin Sensitivity",
    "Mõõdukas varfariinitundlikkus": "Moderate Warfarin Sensitivity",
    "Tavaline varfariinitundlikkus": "Normal Warfarin Sensitivity",
    "Vahepealne/vähenenud aktiivsus (IM)": "Intermediate / Reduced Activity (IM)",
    "Normaalne* (ilma CNV kontrollita)": "Normal* (CNV not assayed)",
    "Vähenenud/puuduv DPD aktiivsus": "Reduced / Absent DPD Activity",
    "Normaalne metaboliseerija": "Normal Metabolizer",
    "Vähenenud tiopuriini lagundamine": "Reduced Thiopurine Metabolism",
    "Aeglane metaboliseerija (Gilbert)": "Poor Metabolizer (Gilbert)",
    "Vahepealne metaboliseerija": "Intermediate Metabolizer",
    "CYP3A5 ekspresseerija": "CYP3A5 Expresser",
    "Mitte-ekspresseerija (Euroopa norm)": "Non-expresser (European default)",
    "G6PD puudulikkuse risk": "G6PD Deficiency Risk",
    "Normaalne G6PD": "Normal G6PD",
    "Kõrge ülitundlikkuse risk": "High Hypersensitivity Risk",
    "Tavarisk": "Normal Risk",
    "Ülitundlikkus aminoglükosiididele": "Aminoglycoside Hypersensitivity (ototoxicity)",
    "Normaalne risk": "Normal Risk",
}


def tr_pgx_phenotype(phen: str, lang: str = "et") -> str:
    return PGX_PHENOTYPE_EN.get(phen, phen) if lang == "en" else phen


def tr_pgx_diplotype(dip: str, lang: str = "et") -> str:
    if lang != "en":
        return dip
    reps = (
        ("(testitud SNP-id puhtad)", "(tested SNPs clear)"),
        ("(testitud puhtad)", "(tested clear)"),
        ("Normaalne (peamised riskialleelid puuduvad)", "Normal (major risk alleles absent)"),
        ("Normaalne (Val68Met puudub)", "Normal (Val68Met absent)"),
        ("Negatiivne (*57:01 ja *58:01)", "Negative (*57:01 & *58:01)"),
        ("Normaalne (m.1555/m.1494 puhtad)", "Normal (m.1555/m.1494 wild-type)"),
        ("MT-RNR1 riskivariant leitud", "MT-RNR1 risk variant detected"),
        ("DPYD riskivariandi kandja", "DPYD risk variant carrier"),
        ("Riskivariandi kandja", "Risk variant carrier"),
        ("Val68Met kandja/hemisügoot", "Val68Met carrier/hemizygote"),
    )
    out = dip
    for a, b in reps:
        out = out.replace(a, b)
    return out


def tr_pgx_markers(mk: str, lang: str = "et") -> str:
    if lang != "en":
        return mk
    return mk.replace(" sondi", " probes").replace("(PUUDU)", "(MISSING)")


def fmt_num(val: Optional[float], dec: int = 1, suffix: str = "", lang: str = "et") -> str:
    if val is None:
        return "—"
    s = f"{val:.{dec}f}"
    if lang == "et":
        s = s.replace(".", ",")
    return s + suffix


def fmt_pct(pct: Optional[float], lang: str = "et") -> str:
    if pct is None:
        return "—"
    if pct >= 99.95:
        return ">99,9%" if lang == "et" else ">99.9%"
    if pct <= 0.05:
        return "<0,1%" if lang == "et" else "<0.1%"
    return fmt_num(pct, 1, "%", lang)


def tr_topic(topic_key: str, lang: str = "et") -> str:
    return TOPIC_LABELS.get(lang, TOPIC_LABELS["et"]).get(topic_key, topic_key)


def tr_pgs_label(model: dict, lang: str = "et") -> str:
    if lang == "en":
        return PGS_LABELS_EN.get(model.get("pgs_id", ""), model.get("label_et", model.get("pgs_id", "")))
    return model.get("label_et", model.get("pgs_id", ""))


def tr_pgs_group(group_et: str, lang: str = "et") -> str:
    return PGS_GROUPS_EN.get(group_et, group_et) if lang == "en" else group_et


PGS_DIRECTION_HINTS = {
    "et": {
        "PGS002821": "↑ suurem % = hilisem menopaus (~52+ a, pikem munasarjareserv) · ↓ väiksem % = varasem (<49 a; keskmine ~50–51 a)",
        "PGS000336": "↑ suurem % = hommikuinimene · ↓ väiksem % = õhtuinimene / öökull",
        "PGS004610": "↑ suurem % = geneetiliselt kõrgem KMI · ↓ väiksem % = madalam KMI",
        "OCEAN_O_GWAS": "↑ uudishimulik / loov · ↓ praktiline / tavapärane",
        "OCEAN_C_GWAS": "↑ süsteemne / distsiplineeritud · ↓ paindlik / spontaanne",
        "OCEAN_E_GWAS": "↑ seltskondlik / energiline · ↓ rahulik / vaikne",
        "OCEAN_A_GWAS": "↑ usaldav / koostööaldis · ↓ otsekohene / analüütiline",
        "PGS002561": "↑ tundlikum / reaktiivsem · ↓ rahulikum / stabiilsem",
    },
    "en": {
        "PGS002821": "↑ higher % = later natural menopause (~52+ yrs, longer ovarian reserve) · ↓ lower % = earlier (<49 yrs; avg ~50–51 yrs)",
        "PGS000336": "↑ higher % = morning person · ↓ lower % = evening person / night owl",
        "PGS004610": "↑ higher % = genetically higher BMI · ↓ lower % = lower BMI",
        "OCEAN_O_GWAS": "↑ curious / creative · ↓ practical / conventional",
        "OCEAN_C_GWAS": "↑ structured / disciplined · ↓ flexible / spontaneous",
        "OCEAN_E_GWAS": "↑ outgoing / energetic · ↓ reserved / quiet",
        "OCEAN_A_GWAS": "↑ trusting / cooperative · ↓ direct / analytical",
        "PGS002561": "↑ sensitive / reactive · ↓ calm / resilient",
    },
}


def pgs_direction_hint(pgs_id: str, polarity: str = "risk", lang: str = "et") -> str:
    """Tagastab selge üherealise skaala suunaselgituse mitte-haiguslike / neutraalsete ja kasulike PGS-ide jaoks."""
    tbl = PGS_DIRECTION_HINTS.get(lang, PGS_DIRECTION_HINTS["et"])
    if pgs_id in tbl:
        return tbl[pgs_id]
    if polarity == "good":
        return (
            "↑ higher % = higher (favorable) level · ↓ lower % = genetically lower level"
            if lang == "en"
            else "↑ suurem % = kõrgem (soodsam) tase · ↓ väiksem % = geneetiliselt madalam tase"
        )
    return ""


REGION_SPLIT_EN = {
    "APOE regioon (chr19)": "APOE region (chr19)",
    "ABCG5/8 piirkond": "ABCG5/8 region",
    "FADS1/2/3 klaster": "FADS1/2/3 cluster",
    "MHC (HLA-DRB1 ala)": "MHC (HLA-DRB1 region)",
    "MHC (HLA-C*06 ala)": "MHC (HLA-C*06 region)",
    "MHC (HLA-B*27 ala)": "MHC (HLA-B*27 region)",
    "MHC (HLA-DQ2/DQ8 ala)": "MHC (HLA-DQ2/DQ8 region)",
    "MHC (HLA-DRB1*15:01 ala)": "MHC (HLA-DRB1*15:01 region)",
}


def tr_region_split(name_et: str, lang: str = "et") -> str:
    if lang != "en":
        return name_et
    if name_et in REGION_SPLIT_EN:
        return REGION_SPLIT_EN[name_et]
    return (
        name_et.replace(" ala)", " region)")
        .replace(" regioon", " region")
        .replace(" piirkond", " region")
        .replace(" klaster", " cluster")
    )


def sex_context_badge(sex_specific: Optional[str], inferred_sex: Optional[str], lang: str = "et") -> tuple[str, str]:
    """Tagastab (lühimärgis, selgitus) kui PGS mudel on vastassoo-spetsiifiline (kandlus järglastele)."""
    if sex_specific == "XX" and inferred_sex == "Mees (XY)":
        if lang == "en":
            return (
                "XX-specific",
                "Female-specific trait — does not manifest clinically in XY males, but alleles can be inherited by daughters",
            )
        return (
            "XX-spetsiifiline",
            "Naistespetsiifiline tunnus — mehel (XY) kliiniliselt ei avaldu, kuid kandlus võib päranduda tütardele",
        )
    if sex_specific == "XY" and inferred_sex == "Naine (XX)":
        if lang == "en":
            return (
                "XY-specific",
                "Male-specific trait — does not manifest clinically in XX females, but alleles can be inherited by sons",
            )
        return (
            "XY-spetsiifiline",
            "Meestespetsiifiline tunnus — naisel (XX) kliiniliselt ei avaldu, kuid kandlus võib päranduda poegadele",
        )
    return ("", "")
