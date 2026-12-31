"""Universaalne DNA-failide lugemine (VCF, multi-sample VCF --sample, 23andMe, MyHeritage, AncestryDNA,
FTDNA, .zip/.gz), GRCh37/GRCh38 tuvastus ja imputeeringu tugi, QC/ROH, haruldaste audit ning 23andMe eksport.
0 välissõltuvust.
"""
from __future__ import annotations

import contextlib
import datetime as dt
import gzip
import io
import json
import math
import time
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterator, Optional

from . import REF_DIR, auto_discover_imputed

BASES = {"A", "C", "G", "T"}
COMP_TABLE = str.maketrans("ACGT", "TGCA")
AUTO_CHROMS = {str(i) for i in range(1, 23)}
_RCRS_CACHE: Optional[str] = None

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


def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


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


def revcomp(s: str) -> str:
    return s.translate(COMP_TABLE)[::-1]


def is_palindromic(a: str, b: str) -> bool:
    return {a, b} in ({"A", "T"}, {"C", "G"})


def norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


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


def detect_genome_build(vcf_path: Path, requested: str = "auto") -> str:
    """Tuvastab DNA-faili genoomiversiooni (GRCh37 vs GRCh38) päisest või ankur-SNP koordinaatidest."""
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


parse_gt_info = parse_vcf_gt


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


def _resolve_vcf_sample_col(header_cols: list[str], sample_name: Optional[str], fallback_id: str) -> tuple[int, str, list[str]]:
    """Valib mitme prooviga VCF päisest õige proovi veeru (vaikimisi veerg 9)."""
    samples = [c.strip() for c in header_cols[9:] if c.strip()]
    if sample_name:
        target = sample_name.strip()
        if target in samples:
            idx = 9 + samples.index(target)
            return idx, target, samples
        avail = ", ".join(samples) if samples else "(none)"
        raise ValueError(
            f"Proovi '{target}' ei leitud VCF päisest / Sample '{target}' not found in VCF header. "
            f"Saadaolevad proovid / Available samples: {avail}"
        )
    if samples:
        return 9, samples[0], samples
    return 9, fallback_id, samples


def iter_dna_variants(path: Path, ref_dir: Path, sample_name: Optional[str] = None) -> Iterator[tuple[str, Any]]:
    """Voogedastab ühtses vormingus kirjed VCF (sh multi-sample --sample), 23andMe, AncestryDNA või MyHeritage failist.
    Esimene kirje on ('META', {'format': ..., 'sample_id': ..., 'available_samples': ...}), järgnevad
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
            sample_col = 9
            avail_samples: list[str] = []
            seen_chrom_hdr = False
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("#CHROM"):
                        seen_chrom_hdr = True
                        cols = line.rstrip("\r\n").split("\t")
                        sample_col, sample_id, avail_samples = _resolve_vcf_sample_col(cols, sample_name, sample_id)
                    continue
                if not meta_sent:
                    if sample_name and not seen_chrom_hdr:
                        raise ValueError(f"VCF päiserida '#CHROM' puudub; proovi '{sample_name}' ei saa valida.")
                    yield "META", {"format": "vcf", "sample_id": sample_id, "available_samples": avail_samples}
                    meta_sent = True
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= sample_col:
                    continue
                ch = norm_chrom(parts[0])
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue
                ref, alt_str = parts[3].upper(), parts[4].upper()
                yield "VAR", (ch, pos, parts[2], ref, alt_str, parse_vcf_gt(parts[8], parts[sample_col], ref, alt_str))
            if not meta_sent:
                yield "META", {"format": "vcf", "sample_id": sample_id, "available_samples": avail_samples}
            return

        yield "META", {"format": fmt, "sample_id": sample_id, "available_samples": [sample_id]}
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


def find_imputed_chrom_vcf(imp_dir: Path, chrom: str) -> Optional[Path]:
    """Leiab kromosoomi imputeeritud VCF.gz faili (Beagle imputed_chr*.vcf.gz, TOPMed chr*.dose.vcf.gz või chr*.vcf.gz)."""
    ch = norm_chrom(chrom)
    for name in (
        f"imputed_chr{ch}.vcf.gz",
        f"chr{ch}.dose.vcf.gz",
        f"chr{ch}.vcf.gz",
        f"imputed_{ch}.vcf.gz",
        f"{ch}.dose.vcf.gz",
        f"{ch}.vcf.gz",
    ):
        cand = imp_dir / name
        if cand.exists() and cand.is_file():
            return cand
    return None


def resolve_imputed_dir(arg_dir: Optional[str], no_imputed: bool, build: str = "GRCh37") -> Optional[Path]:
    """Tuvastab imputeeritud VCF kausta nii GRCh37 kui GRCh38 (Beagle / TOPMed) genoomide jaoks."""
    if no_imputed:
        return None
    p = Path(arg_dir) if arg_dir else auto_discover_imputed()
    if p and p.exists() and p.is_dir():
        if any(find_imputed_chrom_vcf(p, str(c)) is not None for c in range(1, 23)):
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


def scan_raw_vcf(
    vcf_path: Path,
    build: str,
    panel_markers: Optional[list[dict]] = None,
    pgs_targets: Optional[dict[str, set[int]]] = None,
    pgs_rsids: Optional[set[str]] = None,
    aim_targets: Optional[dict[str, set[int]]] = None,
    aim_rsids: Optional[set[str]] = None,
    need_qc: bool = False,
    need_rare: bool = False,
    need_ancestry: bool = False,
    sample_name: Optional[str] = None,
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
    aim_pos_map = aim_targets or {}
    aim_rs_set = aim_rsids or set()
    raw_pgs_pos: set[tuple[str, int]] = set()
    raw_pgs_rs: set[str] = set()
    raw_pgs_hits: dict[str, dict[int, list[dict]]] = defaultdict(dict)
    aim_obs: dict[str, dict[str, Any]] = {}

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
    for kind, payload in iter_dna_variants(vcf_path, REF_DIR, sample_name=sample_name):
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

        if need_ancestry and not ginfo["is_miss"] and (aim_pos_map or aim_rs_set):
            if pos in aim_pos_map.get(ch, ()) or (rsid and rsid in aim_rs_set):
                arec = {
                    "chrom": ch, "pos": pos, "rsid": rsid, "ref": ref, "alt": alt_str,
                    "alleles": ginfo["alleles"], "gt": ginfo["gt"],
                    "is_consumer": bool(ginfo.get("is_consumer")),
                }
                aim_obs[f"{ch}:{pos}"] = arec
                if rsid and rsid.startswith("rs"):
                    aim_obs[rsid] = arec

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
        "y_rows": y_rows, "y_by_rs": y_by_rs, "mt_rows": mt_rows, "aim_obs": aim_obs,
    }


def scan_imputed_vcfs(
    imp_dir: Path,
    target_pos_by_chr: dict[str, set[int]],
    panel_rsids_by_chr: Optional[dict[str, set[str]]] = None,
    sample_name: Optional[str] = None,
) -> dict[str, Any]:
    hits: dict[str, dict[int, list[dict]]] = defaultdict(dict)
    rs_hits: dict[str, dict[str, list[dict]]] = defaultdict(dict)
    t0 = time.time()
    chroms = sorted({c for c in target_pos_by_chr if c in AUTO_CHROMS and target_pos_by_chr[c]}, key=lambda x: int(x))
    scanned = 0
    for ch in chroms:
        vcf_p = find_imputed_chrom_vcf(imp_dir, ch)
        if vcf_p is None:
            continue
        scanned += 1
        tpos = target_pos_by_chr[ch]
        trs = (panel_rsids_by_chr or {}).get(ch, set())
        sample_col = 9
        with gzip.open(vcf_p, "rt", encoding="utf-8", errors="replace") as gz:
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
                pos_hit = pos in tpos
                rs_hit = False
                if not pos_hit and trs:
                    t3 = line.find("\t", t2 + 1)
                    if t3 > t2 and line[t2 + 1:t3] in trs:
                        rs_hit = True
                if not pos_hit and not rs_hit:
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) <= sample_col:
                    continue
                rsid, ref, alt_str = cols[2], cols[3].upper(), cols[4].upper()
                ginfo = parse_vcf_gt(cols[8], cols[sample_col], ref, alt_str)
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


def post_myvariant_batch(queries: list[str], scopes: str, assembly: str = "hg19") -> list[dict]:
    body = urllib.parse.urlencode({"q": ",".join(queries), "scopes": scopes, "fields": MYVARIANT_FIELDS, "assembly": assembly}).encode("utf-8")
    req = urllib.request.Request("https://myvariant.info/v1/query", data=body, headers={"User-Agent": "GenoomiUurija/4.0", "Content-Type": "application/x-www-form-urlencoded"}, method="POST")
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


def export_23andme_zip(
    vcf_path: Path,
    out_dir: Path,
    build: str,
    imp_dir: Optional[Path] = None,
    include_imputed: bool = False,
    sample_name: Optional[str] = None,
) -> Path:
    by_chr: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    seen_pos: dict[str, set[int]] = defaultdict(set)
    seen_rs: set[str] = set()
    for kind, payload in iter_dna_variants(vcf_path, REF_DIR, sample_name=sample_name):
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
            vcf_gz = find_imputed_chrom_vcf(imp_dir, ch)
            if vcf_gz is None:
                continue
            last_pos = -10_000
            sample_col = 9
            with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    if line.startswith("#"):
                        if line.startswith("#CHROM"):
                            cols = line.rstrip("\r\n").split("\t")
                            sample_col, _, _ = _resolve_vcf_sample_col(cols, sample_name, "IMP")
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) <= sample_col:
                        continue
                    pos = int(cols[1])
                    if pos in seen_pos[ch] or pos - last_pos < 2_500:
                        continue
                    rs = cols[2]
                    if not rs.startswith("rs") or rs in seen_rs or not rs[2:].isdigit() or int(rs[2:]) >= 15_000_000:
                        continue
                    ref, alt = cols[3].upper(), cols[4].upper()
                    if ref not in BASES or alt not in BASES:
                        continue
                    ginfo = parse_vcf_gt(cols[8], cols[sample_col], ref, alt)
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
    lines = [f"# Generated locally by genoomi-uurija v4.0 ({build})", "# rsid\tchromosome\tposition\tgenotype"]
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
