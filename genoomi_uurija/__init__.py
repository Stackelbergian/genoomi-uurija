"""Genoomi-uurija v4.0 — 100% kohalik, välissõltuvusteta Python 3.9+ genoomianalüüsi pakett."""
from __future__ import annotations

from pathlib import Path
from typing import Optional

__version__ = "4.0.0"

PACKAGE_DIR = Path(__file__).resolve().parent


def _resolve_data_dir() -> Path:
    """Leiab andmefailide (paneelid.json, pgs_mudelid.json, pgs_cache/, viited/) juurkausta."""
    for cand in (PACKAGE_DIR.parent, PACKAGE_DIR, Path.cwd()):
        if (cand / "paneelid.json").exists() or (cand / "pgs_mudelid.json").exists():
            return cand
    return PACKAGE_DIR.parent


DATA_DIR = _resolve_data_dir()
SCRIPT_DIR = DATA_DIR
DEFAULT_OUT_DIR = DATA_DIR / "tulemused"
PANELS_FILE = DATA_DIR / "paneelid.json"
PGS_CONFIG_FILE = DATA_DIR / "pgs_mudelid.json"
PGS_CACHE_DIR = DATA_DIR / "pgs_cache"
AF_CACHE_FILE = PGS_CACHE_DIR / "af_cache.json"
REF_DIR = DATA_DIR / "viited"
PGS_GENE_MAP_FILE = REF_DIR / "pgs_gene_map.json.gz"


def auto_discover_vcf() -> Optional[Path]:
    """Leiab mugavuseks kohaliku VCF faili, kui kasutaja --vcf / -i lippu ei anna."""
    for cand in (
        DATA_DIR / "genoom.vcf.gz",
        DATA_DIR / "genoom.vcf",
        DATA_DIR / "genome.vcf.gz",
        DATA_DIR / "genome.vcf",
    ):
        if cand.exists():
            return cand
    orig_dir = DATA_DIR.parent / "01_Originaalid"
    if orig_dir.exists() and orig_dir.is_dir():
        for ext in ("*.vcf.gz", "*.vcf"):
            found = sorted(orig_dir.glob(ext))
            if found:
                return found[0]
    return None


def auto_discover_imputed() -> Optional[Path]:
    for cand in (
        DATA_DIR / "imputed_beagle",
        DATA_DIR / "imputed",
        DATA_DIR.parent / "03_Toodeldud_DNA" / "imputed_beagle",
    ):
        if cand.exists() and cand.is_dir():
            return cand
    return None
