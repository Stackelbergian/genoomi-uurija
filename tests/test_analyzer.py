#!/usr/bin/env python3
"""Automated stdlib-only test suite for genoomi-uurija v4.0 (100% pure genetics).

Covers:
  - Deliverable 1: 100% Pure Genetics verification (ZERO blood/urine labs & ZERO Doctor Visit mode in CLI/UI/HTML/repo,
    while preserving OPSEC guards blocking personal `vereanaluusid.json` in .gitignore & ci.yml)
  - Deliverable 2: Unboxed 49 PGS models — exact per-SNP Z-score decomposition (sum(delta_z) == Z within 1e-5),
    offline HGNC gene symbol resolution (>=90% from viited/pgs_gene_map.json.gz), relative odds / trait shift
    with MHC-LD inflation guard, predictive power badges, and interactive <details class="pgs-drivers"> breakdown
  - Deliverable 3: Mechanistic 6-disease HLA Haplotype Interaction & Key-Gene Dissector (T1D DR3×DR4 trans-heterozygote
    synergy vs homozygote vs dominant DR15-DQ6.2 protection + INS/PTPN22/IL2RA/CTLA4/IFIH1/SH2B3/TYK2/BACH2;
    Celiac Monsuur DQ2/DQ8 >99% exclusion vs permissive calls; AS HLA-B*27 × ERAP1 epistasis vs B*27-negative;
    RA Shared Epitope; Psoriasis HLA-C*06:02 × ERAP1; MS HLA-DRB1*15:01 vs HLA-A*02:01 & DR15 pleiotropy)
  - Full v4.0 core capabilities: multi-format streaming (VCF, multi-sample --sample, 23andMe, MyHeritage, AncestryDNA),
    GRCh37 & GRCh38 + imputation, CPIC v2 (17 checks incl. RYR1/CACNA1S), Ancestry v2 (440 AIMs + GRCh38 Y-DNA),
    Compare v2 (whole-genome offline ClinVar couple carrier screen), 100% pure English (--lang en, 0 Estonian leakage),
    and modular `genoomi_uurija` packaging.
"""
from __future__ import annotations

import gzip
import io
import json
import random
import re
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import analuusaator_formaadid as af
import analuusaator_lisad as al
import genoomi_analuusaator as ga
import genoomi_uurija as gu
from genoomi_uurija import ancestry as gu_anc
from genoomi_uurija import hla_autoimmune as gu_hla
from genoomi_uurija import pgs as gu_pgs
from genoomi_uurija import pgx as gu_pgx


SYNTH_VCF_37_ROWS = [
    # (chrom, pos, rsid, ref, alt, gt)
    # PGS012581 CAD SNPs
    ("1", 2245570, "rs2843152", "C", "G", "0/1"),
    ("1", 22132518, "rs35465346", "A", "G", "1/1"),
    ("1", 38386727, "rs28470722", "A", "G", "0/1"),
    ("1", 55496039, "rs11206510", "C", "T", "1/1"),
    ("1", 56965664, "rs9970807", "T", "C", "0/1"),
    # PGS002274 LDL SNPs
    ("1", 55505647, "rs11591147", "G", "T", "0/0"),
    ("2", 21263900, "rs1367117", "G", "A", "0/1"),
    # HLA & autoimmune panel SNPs for end-to-end #hla-autoimmune verification
    ("6", 32605884, "rs2187668", "C", "T", "0/1"),        # HLA-DR3-DQ2.5 (1 copy)
    ("6", 32681483, "rs7454108", "T", "C", "0/0"),        # HLA-DQ8 negative
    ("6", 32413051, "rs3135388", "A", "G", "1/1"),        # HLA-DR15-DQ6.2 negative (G/G)
    ("6", 31365787, "rs4349859", "G", "A", "0/0"),        # HLA-B*27 negative
    ("6", 31266090, "rs4406273", "G", "A", "0/1"),        # HLA-C*06:02 carrier
    ("5", 96124330, "rs30187", "T", "C", "0/1"),          # ERAP1 Lys528Arg
    ("1", 67705958, "rs11209026", "G", "A", "0/1"),       # IL23R Arg381Gln protective
    ("1", 114377568, "rs2476601", "A", "G", "0/1"),       # PTPN22 Arg620Trp carrier
    ("19", 10463118, "rs34536443", "G", "C", "0/1"),      # TYK2 Pro1104Ala protective
    # Clinical panel + build anchor SNPs
    ("1", 11856378, "rs1801133", "G", "A", "0/1"),        # MTHFR C677T
    ("1", 17345434, "rs_del_trap", "G", "A", "0/0"),      # 1-bp deletion anchor trap: MUST NOT trigger!
    ("1", 17349102, "rs2101513511", "C", "T", "0/1"),     # True ACMG SF v3.2 SDHB Pathogenic SNP
    ("2", 136608646, "rs4988235", "G", "A", "1/1"),       # LCT lactase persistence
    ("4", 89052323, "rs2231142", "G", "T", "0/1"),        # ABCG2 Q141K
    ("6", 26093141, "rs1800562", "G", "A", "0/0"),        # HFE C282Y wild-type
    ("8", 18257854, "rs1801280", "T", "C", "0/1"),        # NAT2 *5
    ("8", 18258103, "rs1799930", "G", "A", "0/1"),        # NAT2 *6 (*5/*6 Slow acetylator)
    ("8", 18258370, "rs1799931", "G", "A", "0/0"),        # NAT2 *7
    ("8", 18258316, "rs1208", "G", "A", "0/1"),           # NAT2 *12/*5B
    ("10", 96521657, "rs12248560", "C", "T", "0/0"),      # CYP2C19 *17
    ("10", 96541616, "rs4244285", "G", "A", "0/1"),       # CYP2C19 *2 (*1/*2 Intermediate)
    ("10", 96741053, "rs1057910", "A", "C", "0/0"),       # CYP2C9 *3
    ("11", 61569830, "rs174546", "C", "T", "0/1"),        # FADS1
    ("12", 21331549, "rs4149056", "T", "C", "0/1"),       # SLCO1B1 *5 (*1/*5 Decreased)
    ("15", 28365618, "rs12913832", "A", "G", "1/1"),      # HERC2 blue eyes
    ("16", 31107689, "rs9923231", "C", "T", "1/1"),       # VKORC1 -1639G>A (T/T high sensitivity)
    ("19", 15990431, "rs2108622", "C", "T", "0/1"),       # CYP4F2 *3 (*1/*3 warfarin modifier)
    ("19", 41512841, "rs3745274", "G", "T", "0/1"),       # CYP2B6 516G>T
    ("19", 41515263, "rs2279343", "A", "G", "0/1"),       # CYP2B6 785A>G (*1/*6 Intermediate)
    ("19", 41518221, "rs28399499", "T", "C", "0/0"),      # CYP2B6 *18
    ("19", 45411941, "rs429358", "T", "C", "0/0"),        # APOE e4
    ("19", 45412079, "rs7412", "C", "T", "0/1"),          # APOE e2 (e2/e3)
    # Extra autosomal variants for QC & KING kinship math
    ("3", 1000010, "rs1000001", "A", "G", "0/1"),
    ("3", 1005000, "rs1000002", "C", "T", "0/0"),
    ("4", 2000010, "rs1000003", "G", "A", "1/1"),
    ("4", 2005000, "rs1000004", "T", "C", "0/1"),
    ("5", 3000010, "rs1000005", "A", "C", "0/1"),
    ("7", 4000010, "rs1000006", "G", "T", "0/0"),
    ("8", 5000010, "rs1000007", "C", "A", "1/1"),
    # Sex chroms & MT (m.1555 A>G non-ref for MT-RNR1 red alert!)
    ("X", 5000000, "rs2000001", "A", "G", "0"),
    ("X", 6000000, "rs2000002", "C", "T", "1"),
    ("Y", 2655180, "rs2032597", "C", "T", "1"),
    ("MT", 1494, "rs267606619", "C", "T", "0"),
    ("MT", 1555, "rs267606617", "A", "G", "1"),
]


def _gt_to_bases(ref: str, alt: str, gt: str) -> str:
    parts = gt.replace("|", "/").split("/")
    alleles = [ref if p == "0" else (alt if p == "1" else "-") for p in parts]
    return "".join(alleles)


def write_synth_vcf37(path: Path, sample_id: str = "DEMO_SYNTH", rows=None, gzipped: bool = False) -> Path:
    rows = rows or SYNTH_VCF_37_ROWS
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=249250621>",
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}",
    ]
    for ch, pos, rsid, ref, alt, gt in rows:
        lines.append(f"{ch}\t{pos}\t{rsid}\t{ref}\t{alt}\t100\tPASS\t.\tGT\t{gt}")
    payload = "\n".join(lines) + "\n"
    if gzipped:
        with gzip.open(path, "wt", encoding="utf-8") as gz:
            gz.write(payload)
    else:
        path.write_text(payload, encoding="utf-8")
    return path


def write_synth_vcf38(path: Path, sample_id: str = "DEMO_38") -> Path:
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}",
        "chr1\t11796321\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0/1",
        "chr1\t17022607\trs2101513511\tC\tT\t100\tPASS\t.\tGT\t0/1",
        "chr2\t135851076\trs4988235\tG\tA\t100\tPASS\t.\tGT\t1/1",
        "chr10\t94781859\trs4244285\tG\tA\t100\tPASS\t.\tGT\t0/1",
        "chr12\t21178615\trs4149056\tT\tC\t100\tPASS\t.\tGT\t0/1",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_synth_23andme(path: Path, rows=None, as_zip: bool = False) -> Path:
    rows = rows or SYNTH_VCF_37_ROWS
    lines = [
        "# This data file generated by 23andMe synthetic fixture",
        "# rsid\tchromosome\tposition\tgenotype",
    ]
    for ch, pos, rsid, ref, alt, gt in rows:
        lines.append(f"{rsid}\t{ch}\t{pos}\t{_gt_to_bases(ref, alt, gt)}")
    lines.append("rs_missing\t1\t999999\t--")
    payload = "\n".join(lines) + "\n"
    if as_zip:
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("genome_demo_23andme.txt", payload)
    else:
        path.write_text(payload, encoding="utf-8")
    return path


def write_synth_ancestry(path: Path, rows=None) -> Path:
    rows = rows or SYNTH_VCF_37_ROWS
    lines = [
        "#AncestryDNA raw data synthetic fixture",
        "rsid\tchromosome\tposition\tallele1\tallele2",
    ]
    ch_map = {"X": "23", "Y": "24", "MT": "26"}
    for ch, pos, rsid, ref, alt, gt in rows:
        bases = _gt_to_bases(ref, alt, gt)
        a1 = bases[0]
        a2 = bases[1] if len(bases) > 1 else bases[0]
        lines.append(f"{rsid}\t{ch_map.get(ch, ch)}\t{pos}\t{a1}\t{a2}")
    lines.append("rs_missing\t1\t999999\t0\t0")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_synth_myheritage(path: Path, rows=None) -> Path:
    rows = rows or SYNTH_VCF_37_ROWS
    lines = [
        "##fileformat=MyHeritage",
        "RSID,CHROMOSOME,POSITION,RESULT",
    ]
    for ch, pos, rsid, ref, alt, gt in rows:
        lines.append(f'"{rsid}","{ch}","{pos}","{_gt_to_bases(ref, alt, gt)}"')
    lines.append('"rs_missing","1","999999","--"')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _find_clinvar_snps(gene: str, limit: int = 2, build: str = "grch37") -> list[tuple[str, int, str, str, str]]:
    idx_path = REPO_ROOT / "viited" / f"clinvar_path_{build}.tsv.gz"
    found = []
    seen_pos = set()
    gu_t = gene.upper()
    with gzip.open(idx_path, "rt", encoding="utf-8", errors="replace") as gz:
        next(gz, None)
        for line in gz:
            p = line.rstrip("\r\n").split("\t")
            if len(p) < 11:
                continue
            genes = {g.strip().upper() for g in p[6].split(",")}
            if gu_t not in genes:
                continue
            cl = p[7].lower()
            if "pathogenic" not in cl or "benign" in cl or "conflicting" in cl:
                continue
            ref, alt = p[2].upper(), p[3].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in af.BASES or alt not in af.BASES:
                continue
            pos = int(p[1])
            if (p[0], pos) in seen_pos:
                continue
            seen_pos.add((p[0], pos))
            found.append((p[0], pos, p[4] or f"cv_{p[5]}", ref, alt))
            if len(found) >= limit:
                break
    return found


class TestPureGeneticsCleanup(unittest.TestCase):
    """Deliverable 1: Verify 100% pure genetics (ZERO lab integration & ZERO Doctor Visit mode)."""

    def test_no_lab_or_doctor_files_cli_flags_or_code_remnants(self):
        self.assertFalse((REPO_ROOT / "vereanaluusid.naide.json").exists())
        self.assertFalse((REPO_ROOT / "docs" / "screenshot_pgs_labs.png").exists())

        # OPSEC guards in .gitignore and ci.yml MUST still block personal vereanaluusid.json!
        gi = (REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
        ci = (REPO_ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("vereanaluusid.json", gi)
        self.assertIn("vereanaluusid.json", ci)

        # CLI parser must reject --labs and --no-labs
        parser = ga.build_parser()
        help_txt = parser.format_help()
        for bad_tok in ("--labs", "--no-labs", "vereanaluusid", "Arstivaade", "doctor-mode"):
            self.assertNotIn(bad_tok, help_txt)
        for bad_flag in (["--labs", "x.json", "qc"], ["--no-labs", "qc"]):
            buf = io.StringIO()
            with redirect_stderr(buf), self.assertRaises(SystemExit):
                parser.parse_args(bad_flag)

        # Public modules must not expose removed lab symbols
        for mod in (gu, ga, af, al, gu.report_html, gu.i18n, gu.web_ui):
            for sym in ("auto_discover_labs", "evaluate_labs", "_svg_sparkline", "LAB_NAMES_EN", "LAB_PGS_MAP", "LAB_PRESETS"):
                self.assertFalse(hasattr(mod, sym), f"{mod.__name__} still exposes {sym}")

        # Scan all non-test repo files for forbidden remnants
        forbidden_tokens = (
            "--labs",
            "--no-labs",
            "/api/labs",
            "evaluate_labs",
            "vereanaluusid.naide.json",
            "screenshot_pgs_labs.png",
            "#labs",
            "Laborid",
            "Arstivaade",
            "Arstivisiidi",
            "Doctor View",
            "Print Doctor Summary",
            "doctor-mode",
            "doc-hide",
        )
        scan_files = (
            list((REPO_ROOT / "genoomi_uurija").glob("*.py"))
            + [
                REPO_ROOT / "genoomi_analuusaator.py",
                REPO_ROOT / "analuusaator_formaadid.py",
                REPO_ROOT / "analuusaator_lisad.py",
                REPO_ROOT / "README.md",
                REPO_ROOT / "KUIDAS_KASUTADA.txt",
                REPO_ROOT / "paneelid.json",
                REPO_ROOT / "pgs_mudelid.json",
            ]
        )
        for fp in scan_files:
            txt = fp.read_text(encoding="utf-8")
            for tok in forbidden_tokens:
                self.assertNotIn(tok, txt, f"Forbidden remnant {tok!r} found in {fp.name}")


class TestFormatsAndI18n(unittest.TestCase):
    def test_detect_and_stream_all_formats(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f_vcf = write_synth_vcf37(d / "sample.vcf")
            f_gz = write_synth_vcf37(d / "sample.vcf.gz", gzipped=True)
            f_23 = write_synth_23andme(d / "sample_23.txt")
            f_23z = write_synth_23andme(d / "sample_23.zip", as_zip=True)
            f_anc = write_synth_ancestry(d / "sample_anc.txt")
            f_mh = write_synth_myheritage(d / "sample_mh.csv")

            self.assertEqual(af.detect_input_format(f_vcf), "vcf")
            self.assertEqual(af.detect_input_format(f_gz), "vcf")
            self.assertEqual(af.detect_input_format(f_23), "23andme")
            self.assertEqual(af.detect_input_format(f_23z), "23andme")
            self.assertEqual(af.detect_input_format(f_anc), "ancestry")
            self.assertEqual(af.detect_input_format(f_mh), "myheritage")

            vars_anc = [p for k, p in af.iter_dna_variants(f_anc, ga.REF_DIR) if k == "VAR"]
            chroms = {v[0] for v in vars_anc}
            self.assertTrue({"X", "Y", "MT"}.issubset(chroms))
            miss = [v for v in vars_anc if v[2] == "rs_missing"]
            self.assertEqual(len(miss), 1)
            self.assertTrue(miss[0][5]["is_miss"])

            vars_23 = [p for k, p in af.iter_dna_variants(f_23z, ga.REF_DIR) if k == "VAR"]
            mt_1555 = [v for v in vars_23 if v[0] == "MT" and v[1] == 1555][0]
            mt_1494 = [v for v in vars_23 if v[0] == "MT" and v[1] == 1494][0]
            self.assertTrue(mt_1555[5]["is_nonref"])
            self.assertFalse(mt_1494[5]["is_nonref"])

    def test_build_detection_37_and_38(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            self.assertEqual(ga.detect_genome_build(write_synth_vcf37(d / "g37.vcf")), "GRCh37")
            self.assertEqual(ga.detect_genome_build(write_synth_vcf38(d / "g38.vcf")), "GRCh38")
            self.assertEqual(ga.detect_genome_build(write_synth_23andme(d / "g23.txt")), "GRCh37")
            self.assertEqual(ga.detect_genome_build(write_synth_myheritage(d / "gmh.csv")), "GRCh37")

    def test_percentile_clamping_and_i18n(self):
        self.assertEqual(af.fmt_pct(100.0, "et"), ">99,9%")
        self.assertEqual(af.fmt_pct(100.0, "en"), ">99.9%")
        self.assertEqual(af.fmt_pct(0.0, "et"), "<0,1%")
        self.assertEqual(af.fmt_pct(0.0, "en"), "<0.1%")
        self.assertEqual(af.fmt_pct(72.4, "et"), "72,4%")
        self.assertEqual(af.fmt_pct(72.4, "en"), "72.4%")
        self.assertEqual(af.tr_topic("farmakogeneetika", "en"), "Pharmacogenetics (CPIC)")
        self.assertEqual(af.tr_power_tier("high", "et"), "Kõrge ennustusvõime")
        self.assertEqual(af.tr_power_tier("high", "en"), "High predictive power")


class TestPgsUnboxingAndMath(unittest.TestCase):
    """Deliverable 2: Exact per-SNP ΔZ decomposition across all 49 models, offline gene symbols & MHC-LD guard."""

    def test_all_49_models_delta_z_sum_invariant_gene_map_and_mhc_ld_guard(self):
        prepared = ga.prepare_pgs_models(None, build="GRCh37", offline=True)
        self.assertEqual(len(prepared), 49)

        # Build synthetic VCF sampling up to 25 SNPs from EVERY one of the 49 PGS models
        rng = random.Random(202604)
        seen_loci: set[tuple[str, int]] = set()
        synth_rows = []
        for m in prepared:
            is_as = (m["pgs_id"] == "PGS001876")
            picked = m["variants"] if is_as else m["variants"][:25]
            for v in picked:
                key = (v["chrom"], v["pos"])
                if key in seen_loci:
                    continue
                ea = v["ea"]
                oa = v["oa"] if v["oa"] in af.BASES else ("G" if ea != "G" else "A")
                if len(ea) != 1 or ea not in af.BASES:
                    continue
                seen_loci.add(key)
                if is_as and v["chrom"] == "6" and 25_000_000 <= v["pos"] <= 34_000_000:
                    # Force positive MHC risk alleles on AS PGS001876 to trigger dense MHC-LD Z > 2.2!
                    gt = "1/1" if v["w"] > 0 else "0/0"
                else:
                    gt = rng.choice(("0/0", "0/1", "1/1"))
                synth_rows.append((v["chrom"], v["pos"], v["rsid"] or ".", oa, ea, gt))

        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            vcf = write_synth_vcf37(d / "pgs49.vcf", sample_id="SYNTH_49", rows=synth_rows)
            pgs_targets = {}
            pgs_rsids = set()
            for m in prepared:
                for v in m["variants"]:
                    pgs_targets.setdefault(v["chrom"], set()).add(v["pos"])
                    if v["rsid"]:
                        pgs_rsids.add(v["rsid"])
            buf = io.StringIO()
            with redirect_stdout(buf):
                raw_data = ga.scan_raw_vcf(vcf, "GRCh37", pgs_targets=pgs_targets, pgs_rsids=pgs_rsids)
            pgs_res = gu_pgs.score_pgs_models(prepared, raw_data, None, include_all_scored=True)

        total_drivers = 0
        mapped_genes = 0
        by_id = {}
        for m in pgs_res["models"]:
            by_id[m["pgs_id"]] = m
            scored_vars = m["scored_variants"]
            self.assertGreater(m["stats_est"]["n"], 0, f"0 scored SNPs for {m['pgs_id']}")
            dz_sum = sum(x["delta_z"] for x in scored_vars)
            self.assertLess(
                abs(dz_sum - m["stats_est"]["z"]),
                1e-5,
                f"ΔZ sum invariant violated on {m['pgs_id']}: sum={dz_sum} vs z={m['stats_est']['z']}",
            )
            self.assertLess(abs(m["delta_z_sum"] - m["stats_est"]["z"]), 1e-5)

            # Verify top_up_drivers (>0 descending) and top_down_drivers (<0 ascending)
            ups = m["top_up_drivers"]
            dns = m["top_down_drivers"]
            for u in ups:
                self.assertGreater(u["delta_z"], 0.0)
                for req_k in ("rsid", "gene", "chrom", "pos", "ea", "oa", "alleles_or_ds", "af_est", "weight", "delta_z"):
                    self.assertIn(req_k, u)
            self.assertEqual([u["delta_z"] for u in ups], sorted([u["delta_z"] for u in ups], reverse=True))

            for dn in dns:
                self.assertLess(dn["delta_z"], 0.0)
                for req_k in ("rsid", "gene", "chrom", "pos", "ea", "oa", "alleles_or_ds", "af_est", "weight", "delta_z"):
                    self.assertIn(req_k, dn)
            self.assertEqual([dn["delta_z"] for dn in dns], sorted([dn["delta_z"] for dn in dns]))

            for drv in ups + dns:
                total_drivers += 1
                if (drv.get("gene") or "").strip():
                    mapped_genes += 1

        # Verify offline gene map resolves >=90% of top drivers across all 49 models
        self.assertTrue((REPO_ROOT / "viited" / "pgs_gene_map.json.gz").exists(), "Missing viited/pgs_gene_map.json.gz")
        gene_cov = mapped_genes / total_drivers if total_drivers else 0.0
        self.assertGreaterEqual(gene_cov, 0.90, f"Driver gene symbol coverage {gene_cov:.1%} < 90%")

        # Verify MHC-LD guard on PGS001876 when |Z_est| > 2.2
        as_m = by_id["PGS001876"]
        self.assertGreater(as_m["stats_est"]["z"], 2.2)
        self.assertTrue(as_m["mhc_ld_guarded"])
        self.assertIsNone(as_m["relative_or"], "MHC-LD inflated model must NOT extrapolate naive OR ** Z!")
        self.assertIsNotNone(as_m["relative_or_non_mhc"])
        eff_et = gu_pgs.format_pgs_effect_summary(as_m, "et")
        eff_en = gu_pgs.format_pgs_effect_summary(as_m, "en")
        self.assertIn("Muu genoom:", eff_et)
        self.assertIn("Non-MHC genome:", eff_en)


class TestHlaAutoimmuneDissector(unittest.TestCase):
    """Deliverable 3: Synthetic edge-case verification for all 6 HLA autoimmune dissectors in ET & EN."""

    def test_t1d_synergy_vs_homozygote_vs_dr15_dominant_protection(self):
        # (i-a) DR3-DQ2.5 + DR4-DQ8 synergistic trans-heterozygote + INS rs689 T/T + PTPN22 A/G
        m_trans = [
            {"rsid": "rs2187668", "alleles": "C/T"},   # 1 copy DR3-DQ2.5
            {"rsid": "rs7454108", "alleles": "T/C"},   # 1 copy DR4-DQ8
            {"rsid": "rs660895", "alleles": "A/G"},    # DRB1*04:01+
            {"rsid": "rs3135388", "alleles": "G/G"},   # 0 copies DR15-DQ6.2 (ref=A is tag!)
            {"rsid": "rs689", "alleles": "T/T"},       # INS Class I/I risk
            {"rsid": "rs2476601", "alleles": "A/G"},   # PTPN22 Trp620 carrier
            {"rsid": "rs12722495", "alleles": "T/C"},  # IL2RA protective carrier
            {"rsid": "rs3757247", "alleles": "C/T"},   # BACH2 risk carrier (forward-strand T)
            {"rsid": "rs2975033", "alleles": "G/A"},   # HLA-A*02:01 carrier (forward-strand A)
        ]
        res_trans = gu_hla.evaluate_hla_autoimmune(m_trans)
        t1d_tr = {c["key"]: c for c in res_trans["cards"]}["t1d"]
        self.assertTrue(t1d_tr["trans_heterodimer_present"])
        self.assertFalse(t1d_tr["dr15_dominant_protection"])
        self.assertEqual(t1d_tr["risk_tier"], "high")
        self.assertIn("16–25×", t1d_tr["mechanism_en"])
        t1d_genes = {g["gene"] + ":" + g["rsid"]: g for g in t1d_tr["key_genes"]}
        self.assertEqual(t1d_genes["INS:rs689"]["copies"], 2)
        self.assertEqual(t1d_genes["PTPN22:rs2476601"]["copies"], 1)
        self.assertEqual(t1d_genes["IL2RA:rs12722495"]["copies"], 1)
        self.assertEqual(t1d_genes["BACH2:rs3757247"]["copies"], 1)
        self.assertEqual(t1d_genes["HLA-A*02:01:rs2975033"]["copies"], 1)

        # (i-b) DR3/DR3 homozygote without DR4 -> high, but trans_heterodimer_present is False!
        m_hom = [
            {"rsid": "rs2187668", "alleles": "T/T"},
            {"rsid": "rs7454108", "alleles": "T/T"},
            {"rsid": "rs3135388", "alleles": "G/G"},
        ]
        t1d_hom = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune(m_hom)["cards"]}["t1d"]
        self.assertFalse(t1d_hom["trans_heterodimer_present"])
        self.assertEqual(t1d_hom["risk_tier"], "high")
        self.assertIn("ABSENT", t1d_hom["mechanism_en"])

        # (i-c) Dominant DR15-DQ6.2 protection (rs3135388 A/G) overrides single DR3-DQ2.5 copy AND raises MS risk!
        m_dr15 = [
            {"rsid": "rs2187668", "alleles": "C/T"},
            {"rsid": "rs7454108", "alleles": "T/T"},
            {"rsid": "rs3135388", "alleles": "A/G"},   # 1 copy DR15-DQ6.2 (A = ~14% EUR tag!)
            {"rsid": "rs689", "alleles": "A/A"},       # INS Class III/III protective
        ]
        res_15 = gu_hla.evaluate_hla_autoimmune(m_dr15)
        cards_15 = {c["key"]: c for c in res_15["cards"]}
        self.assertTrue(cards_15["t1d"]["dr15_dominant_protection"])
        self.assertEqual(cards_15["t1d"]["risk_tier"], "protected")
        self.assertIn("0.04", cards_15["t1d"]["mechanism_en"])
        # Same DR15-DQ6.2 copy raises MS risk (pleiotropy!)
        self.assertEqual(cards_15["multiple_sclerosis"]["dr15_copies"], 1)
        self.assertEqual(cards_15["multiple_sclerosis"]["risk_tier"], "high")
        self.assertIn("25×", cards_15["multiple_sclerosis"]["pleiotropy_note_en"])

        # Per-card chip polarity: DR15 is protective on T1D (no gt-warn) and risk on MS (gt-warn!)
        html_15 = gu_hla.render_hla_autoimmune_html(res_15, "en")
        t1d_sec = html_15.split('id="hla-t1d"', 1)[1].split('id="hla-celiac"', 1)[0]
        ms_sec = html_15.split('id="hla-ms"', 1)[1]
        self.assertIn('<span class="gt-chip"><b>HLA-DR15-DQ6.2</b>: 1/2', t1d_sec)
        self.assertIn('<span class="gt-chip gt-warn"><b>HLA-DRB1*15:01 (DR15-DQ6.2)</b>: 1/2', ms_sec)

        # (i-d) Partial-missing T1D tags: DR3=1 with DR4 missing -> must note DR4-DQ8 not assessed
        t1d_part = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune([{"rsid": "rs2187668", "alleles": "C/T"}])["cards"]}["t1d"]
        self.assertFalse(t1d_part["trans_heterodimer_present"])
        self.assertIn("DR4-DQ8 not assessed", t1d_part["hla_call_en"])

        # Only DR15=0 tested while DR3 and DR4 are missing -> incomplete tier (never claims DR3/DR4 negative!)
        t1d_only15 = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune([{"rsid": "rs3135388", "alleles": "G/G"}])["cards"]}["t1d"]
        self.assertEqual(t1d_only15["risk_tier"], "incomplete")
        self.assertIn("not assessed", t1d_only15["hla_call_en"])

    def test_celiac_monsuur_exclusion_vs_permissive_haplotypes(self):
        # (ii-a) DQ2/DQ8/DQ2.2 negative -> >99% genetically excluded
        m_neg = [
            {"rsid": "rs2187668", "alleles": "C/C"},
            {"rsid": "rs7454108", "alleles": "T/T"},
            {"rsid": "rs2395182", "alleles": "G/G"},
            {"rsid": "rs7775228", "alleles": "T/T"},
        ]
        cel_neg = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune(m_neg)["cards"]}["celiac"]
        self.assertTrue(cel_neg["genetically_excluded"])
        self.assertEqual(cel_neg["risk_tier"], "excluded")
        self.assertIn(">99%", cel_neg["hla_call_et"])
        self.assertIn(">99%", cel_neg["hla_call_en"])
        self.assertIn("HLA-DQ2.2 are all negative", cel_neg["mechanism_en"])

        # (ii-a2) Partial-missing DQ tags MUST NEVER falsely exclude celiac disease!
        cel_no_dq25 = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune([{"rsid": "rs7454108", "alleles": "T/T"}])["cards"]}["celiac"]
        self.assertFalse(cel_no_dq25["genetically_excluded"])
        self.assertEqual(cel_no_dq25["risk_tier"], "incomplete")
        self.assertIn("exclusion is not possible", cel_no_dq25["hla_call_en"])

        cel_no_dq8 = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune([{"rsid": "rs2187668", "alleles": "C/C"}])["cards"]}["celiac"]
        self.assertFalse(cel_no_dq8["genetically_excluded"])
        self.assertEqual(cel_no_dq8["risk_tier"], "incomplete")
        self.assertIn("exclusion is not possible", cel_no_dq8["hla_call_en"])

        # When DQ2.5=0 and DQ8=0 are both genotyped, but DQ2.2 tags are missing: excluded, without claiming DQ2.2 negative
        cel_no_dq22 = {
            c["key"]: c
            for c in gu_hla.evaluate_hla_autoimmune([
                {"rsid": "rs2187668", "alleles": "C/C"},
                {"rsid": "rs7454108", "alleles": "T/T"},
            ])["cards"]
        }["celiac"]
        self.assertTrue(cel_no_dq22["genetically_excluded"])
        self.assertEqual(cel_no_dq22["risk_tier"], "excluded")
        self.assertNotIn("HLA-DQ2.2 are all negative", cel_no_dq22["mechanism_en"])
        self.assertIn("HLA-DQ2.2 tag SNPs were not covered", cel_no_dq22["mechanism_en"])

        # (ii-b) DQ2.5 + DQ2.2 high-permissiveness double DQB1*02
        m_25_22 = [
            {"rsid": "rs2187668", "alleles": "C/T"},
            {"rsid": "rs7454108", "alleles": "T/T"},
            {"rsid": "rs2395182", "alleles": "G/T"},
            {"rsid": "rs7775228", "alleles": "T/C"},
            {"rsid": "rs4713586", "alleles": "A/A"},
        ]
        cel_25_22 = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune(m_25_22)["cards"]}["celiac"]
        self.assertFalse(cel_25_22["genetically_excluded"])
        self.assertEqual(cel_25_22["risk_tier"], "high")
        self.assertIn("DQ2.5 + DQ2.2", cel_25_22["hla_call_et"])

    def test_ankylosing_spondylitis_b27_erap1_epistasis(self):
        # (iii-a) HLA-B*27+ with active-trimming ERAP1 -> epistasis active!
        m_b27_pos = [
            {"rsid": "rs4349859", "alleles": "G/A"},
            {"rsid": "rs30187", "alleles": "T/T"},
            {"rsid": "rs27044", "alleles": "G/G"},
            {"rsid": "rs11209026", "alleles": "G/G"},
        ]
        as_pos = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune(m_b27_pos)["cards"]}["ankylosing_spondylitis"]
        self.assertTrue(as_pos["hla_b27_positive"])
        self.assertTrue(as_pos["erap1_epistasis_active"])
        self.assertEqual(as_pos["risk_tier"], "high")

        # (iii-b) HLA-B*27- with identical active-trimming ERAP1 -> epistasis INACTIVE!
        m_b27_neg = [
            {"rsid": "rs4349859", "alleles": "G/G"},
            {"rsid": "rs30187", "alleles": "T/T"},
            {"rsid": "rs27044", "alleles": "G/G"},
            {"rsid": "rs11209026", "alleles": "G/A"},  # IL23R protective carrier
        ]
        as_neg = {c["key"]: c for c in gu_hla.evaluate_hla_autoimmune(m_b27_neg)["cards"]}["ankylosing_spondylitis"]
        self.assertFalse(as_neg["hla_b27_positive"])
        self.assertFalse(as_neg["erap1_epistasis_active"])
        self.assertEqual(as_neg["risk_tier"], "protected")
        self.assertIn("do NOT increase", as_neg["mechanism_en"])


class TestEndToEndPipelines(unittest.TestCase):
    def test_all_offline_vcf_et_and_100pct_pure_en_outputs(self):
        est_diacritics = re.compile(r"[õäöüÕÄÖÜ]")
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            vcf = write_synth_vcf37(d / "demo.vcf.gz", sample_id="DEMO_01", gzipped=True)

            # Estonian run
            out_et = d / "out_et"
            rc = ga.main([
                "--input", str(vcf), "--no-imputed",
                "--out-dir", str(out_et), "--lang", "et",
                "all", "--offline", "--ids", "PGS012581,PGS002274,PGS001876,PGS004117,PGS000316",
            ])
            self.assertEqual(rc, 0)
            for fn in (
                "qc_ja_roh.json", "paneelid_tulemused.json", "paneelid_kokkuvote.md",
                "pgx_tulemused.json", "pgx_ravimikaart.md", "pgx_ravimikaart.html",
                "pgs_tulemused.json", "pgs_kokkuvote.md", "hla_autoimmuun.json",
                "clinvar_soel.json", "clinvar_soel.md",
                "haruldased_ja_mt_chrx.json", "paritolu_kokkuvote.json", "paritolu_kokkuvote.md", "raport.html",
            ):
                self.assertTrue((out_et / fn).exists(), f"Missing output file {fn}")

            pgx = json.loads((out_et / "pgx_tulemused.json").read_text(encoding="utf-8"))
            pgx_by_g = {g["gene"]: g for g in pgx["genes"]}
            self.assertEqual(pgx_by_g["CYP2C19"]["diplotype"], "*1/*2")
            self.assertIn("*1/*5", pgx_by_g["SLCO1B1"]["diplotype"])
            self.assertEqual(pgx_by_g["MT-RNR1"]["alert"], "PUNANE")
            self.assertEqual(pgx_by_g["CYP2B6"]["diplotype"], "*1/*6")
            self.assertEqual(pgx_by_g["CYP4F2"]["diplotype"], "*1/*3 (C/T)")
            self.assertEqual(pgx_by_g["ABCG2"]["diplotype"], "c.421C/A (G/T)")
            self.assertEqual(pgx_by_g["NAT2"]["diplotype"], "*5/*6")
            self.assertEqual(pgx_by_g["RYR1 / CACNA1S"]["alert"], "ROHELINE")

            html_et = (out_et / "raport.html").read_text(encoding="utf-8")
            self.assertIn('lang="et"', html_et)
            self.assertIn('id="themeBtn"', html_et)
            self.assertIn('id="pgsToggleDriversBtn"', html_et)
            self.assertIn("Ava/sulge kõik detailid", html_et)
            self.assertIn('class="pgs-drivers"', html_et)
            self.assertIn("↑ Skoori tõstvad variandid sinu genoomis", html_et)
            self.assertIn('id="hla-autoimmune"', html_et)
            self.assertIn("HLA &amp; Autoimmuun", html_et)
            self.assertIn('@media print', html_et)
            for removed_tok in ("doctor-mode", "doc-hide", "Arstivaade", "Arstivisiidi", "#labs", "Laborid"):
                self.assertNotIn(removed_tok, html_et)
            self.assertNotIn("__MARKERS_JSON__", html_et)
            self.assertNotIn("__CFG_JSON__", html_et)

            # English run — must have ZERO Estonian leakage across all generated HTML & MD files!
            out_en = d / "out_en"
            rc_en = ga.main([
                "-i", str(vcf), "--no-imputed",
                "--out-dir", str(out_en), "--lang", "en",
                "all", "--offline", "--ids", "PGS012581,PGS002274,PGS001876,PGS004117,PGS000316",
            ])
            self.assertEqual(rc_en, 0)
            html_en = (out_en / "raport.html").read_text(encoding="utf-8")
            self.assertIn('lang="en"', html_en)
            self.assertIn("Local Personal Genome Report", html_en)
            self.assertIn("Expand/collapse all drivers", html_en)
            self.assertIn("↑ Score-increasing variants in your genome", html_en)
            self.assertIn('id="hla-autoimmune"', html_en)
            self.assertIn("HLA &amp; Autoimmune", html_en)
            self.assertIn('"source": "MISSING"', html_en)
            self.assertNotIn('"source": "PUUDU"', html_en)
            for removed_en in ("Doctor View", "Print Doctor Summary", "doctor-mode", "doc-hide", "#labs"):
                self.assertNotIn(removed_en, html_en)

            for en_file in (
                "raport.html",
                "pgs_kokkuvote.md",
                "paneelid_kokkuvote.md",
                "clinvar_soel.md",
                "paritolu_kokkuvote.md",
                "pgx_ravimikaart.md",
                "pgx_ravimikaart.html",
            ):
                txt_en = (out_en / en_file).read_text(encoding="utf-8")
                m_est = est_diacritics.search(txt_en)
                self.assertIsNone(
                    m_est,
                    f"Estonian diacritic leak in --lang en {en_file}: "
                    + (txt_en[max(0, m_est.start() - 35):m_est.end() + 35] if m_est else ""),
                )

    def test_consumer_formats_23andme_ancestry_myheritage(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f_23z = write_synth_23andme(d / "user_23andme.zip", as_zip=True)
            f_anc = write_synth_ancestry(d / "user_ancestry.txt")
            f_mh = write_synth_myheritage(d / "user_myheritage.csv")

            for name, fpath in (("23andme_zip", f_23z), ("ancestry", f_anc), ("myheritage", f_mh)):
                out = d / f"out_{name}"
                rc = ga.main([
                    "-i", str(fpath), "--no-imputed",
                    "--out-dir", str(out), "--lang", "en",
                    "all", "--offline", "--ids", "PGS012581",
                ])
                self.assertEqual(rc, 0, f"Failed for {name}")
                pgx = json.loads((out / "pgx_tulemused.json").read_text(encoding="utf-8"))
                by_g = {g["gene"]: g for g in pgx["genes"]}
                self.assertEqual(by_g["CYP2C19"]["diplotype"], "*1/*2", name)
                self.assertIn("*1/*5", by_g["SLCO1B1"]["diplotype"], name)
                self.assertEqual(by_g["MT-RNR1"]["alert"], "PUNANE", name)

                pgs = json.loads((out / "pgs_tulemused.json").read_text(encoding="utf-8"))
                self.assertEqual(pgs["models"][0]["matched_snps"], 5, name)
                self.assertTrue((out / "hla_autoimmuun.json").exists(), name)

                cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
                self.assertEqual(cv["acmg_sf_v32_count"], 1, name)
                self.assertEqual(cv["acmg_sf_v32_pathogenic"][0]["gene"], "SDHB", name)

    def test_grch38_clinvar_and_pgx(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            v38 = write_synth_vcf38(d / "demo38.vcf")
            out = d / "out38"
            rc1 = ga.main(["-i", str(v38), "--no-imputed", "--out-dir", str(out), "pgx"])
            rc2 = ga.main(["-i", str(v38), "--no-imputed", "--out-dir", str(out), "clinvar"])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)
            pgx = json.loads((out / "pgx_tulemused.json").read_text(encoding="utf-8"))
            by_g = {g["gene"]: g for g in pgx["genes"]}
            self.assertEqual(by_g["CYP2C19"]["diplotype"], "*1/*2")
            self.assertEqual(by_g["RYR1 / CACNA1S"]["alert"], "ROHELINE")
            cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
            self.assertEqual(cv["build"], "GRCh38")
            self.assertEqual(cv["acmg_sf_v32_count"], 1)
            self.assertEqual(cv["acmg_sf_v32_pathogenic"][0]["gene"], "SDHB")

    def test_clinvar_ref_alt_swap_and_indel_trap_immunity(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            rows = [
                ("1", 17349102, "rs2101513511", "T", "C", "1/1"),
                ("1", 17345434, "rs_del_trap", "G", "A", "0/0"),
            ]
            vcf = write_synth_vcf37(d / "swap.vcf", rows=rows)
            out = d / "out_swap"
            rc = ga.main(["-i", str(vcf), "--no-imputed", "--out-dir", str(out), "clinvar"])
            self.assertEqual(rc, 0)
            cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
            self.assertEqual(cv["acmg_sf_v32_count"], 0)
            self.assertGreaterEqual(cv["ref_alt_swaps_avoided"], 1)

    def test_cross_format_compare_and_mendelian_en_purity(self):
        est_diacritics = re.compile(r"[õäöüÕÄÖÜ]")
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f_vcf = write_synth_vcf37(d / "g1.vcf", sample_id="SAMPLE_A")
            f_23 = write_synth_23andme(d / "g2.txt")
            out = d / "out_cmp"
            rc = ga.main([
                "--out-dir", str(out), "--lang", "en",
                "compare", "--input1", str(f_vcf), "--input2", str(f_23),
                "--pgs", "--ids", "PGS012581,PGS002274",
            ])
            self.assertEqual(rc, 0)
            cmp_res = json.loads((out / "vordlus_tulemused.json").read_text(encoding="utf-8"))
            self.assertGreaterEqual(cmp_res["kinship"]["king_kinship_phi"], 0.354)
            self.assertEqual(cmp_res["panel_diff_count"], 0)
            self.assertEqual(len(cmp_res["pgs_comparison"]), 2)
            self.assertGreaterEqual(len(cmp_res["pgx_comparison"]), 5)
            html_cmp = (out / "vordlus_raport.html").read_text(encoding="utf-8")
            md_cmp = (out / "vordlus_kokkuvote.md").read_text(encoding="utf-8")
            self.assertIn("Two-Genome Comparison", html_cmp)
            self.assertIsNone(est_diacritics.search(html_cmp))
            self.assertIsNone(est_diacritics.search(md_cmp))

    def test_local_ui_server_v4_pure_genetics_endpoints(self):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            s.bind(("127.0.0.1", 0))
            port = s.getsockname()[1]

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            out = tdp / "out_ui"
            out.mkdir(parents=True, exist_ok=True)
            (out / "raport.html").write_text("<html><body>OK_REPORT</body></html>", encoding="utf-8")
            proc = subprocess.Popen(
                [
                    sys.executable, str(REPO_ROOT / "genoomi_analuusaator.py"),
                    "--out-dir", str(out), "--lang", "en",
                    "ui", "--port", str(port), "--no-browser",
                ],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
            try:
                ok = False
                last_err = None
                for _ in range(30):
                    try:
                        with opener.open(f"http://127.0.0.1:{port}/", timeout=2) as r:
                            body = r.read().decode("utf-8")
                            self.assertEqual(r.status, 200)
                            self.assertIn("Genome Analyzer v4.0", body)
                            self.assertNotIn("saveLabEntry", body)
                            self.assertNotIn("/api/labs", body)
                            self.assertNotIn("vereanaluusid", body)
                            self.assertNotIn("__UI_CFG__", body)
                        with opener.open(f"http://127.0.0.1:{port}/api/status", timeout=2) as r2:
                            st = json.loads(r2.read().decode("utf-8"))
                            self.assertFalse(st["running"])
                            self.assertIn("browse_available", st)
                        with opener.open(f"http://127.0.0.1:{port}/out/raport.html", timeout=2) as r3:
                            self.assertIn("OK_REPORT", r3.read().decode("utf-8"))

                        # Confirm /api/labs GET and POST are completely removed (404)
                        with self.assertRaises(urllib.error.HTTPError) as ctx_get:
                            opener.open(f"http://127.0.0.1:{port}/api/labs", timeout=2)
                        try:
                            self.assertEqual(ctx_get.exception.code, 404)
                        finally:
                            ctx_get.exception.close()

                        lab_post = urllib.request.Request(
                            f"http://127.0.0.1:{port}/api/labs",
                            data=b'{"date":"2026-04-01","tests":[]}',
                            headers={"Content-Type": "application/json"},
                            method="POST",
                        )
                        with self.assertRaises(urllib.error.HTTPError) as ctx_post:
                            opener.open(lab_post, timeout=2)
                        try:
                            self.assertEqual(ctx_post.exception.code, 404)
                        finally:
                            ctx_post.exception.close()

                        # Test POST /api/upload works cleanly
                        up_req = urllib.request.Request(
                            f"http://127.0.0.1:{port}/api/upload?filename=test_up.vcf",
                            data=b"##fileformat=VCFv4.2\n",
                            headers={"Content-Type": "application/octet-stream"},
                            method="POST",
                        )
                        with opener.open(up_req, timeout=2) as r4:
                            up_res = json.loads(r4.read().decode("utf-8"))
                            self.assertTrue(up_res["ok"])
                            self.assertTrue(Path(up_res["path"]).exists())

                        ok = True
                        break
                    except Exception as exc:
                        last_err = exc
                        time.sleep(0.2)
                self.assertTrue(ok, f"Local UI server did not respond in time: {last_err}")
            finally:
                proc.terminate()
                try:
                    proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    proc.kill()
                if proc.stdout:
                    proc.stdout.close()


class TestV4ClinicalAncestryAndDnaUpgrades(unittest.TestCase):
    def test_cpic_v2_all_new_genes_and_ryr1_malignant_hyperthermia_alert(self):
        synth_markers = [
            {"rsid": "rs3745274", "source": "RAW", "alleles": "T/T"},
            {"rsid": "rs2279343", "source": "RAW", "alleles": "G/G"},
            {"rsid": "rs28399499", "source": "RAW", "alleles": "T/T"},
            {"rsid": "rs1799853", "source": "RAW", "alleles": "C/T"},
            {"rsid": "rs1057910", "source": "RAW", "alleles": "A/A"},
            {"rsid": "rs9923231", "source": "RAW", "alleles": "C/T"},
            {"rsid": "rs2108622", "source": "RAW", "alleles": "T/T"},
            {"rsid": "rs2231142", "source": "RAW", "alleles": "T/T"},
            {"rsid": "rs1801280", "source": "RAW", "alleles": "T/C"},
            {"rsid": "rs1799930", "source": "RAW", "alleles": "G/A"},
            {"rsid": "rs1799931", "source": "RAW", "alleles": "G/G"},
            {"rsid": "rs1208", "source": "RAW", "alleles": "G/A"},
            {"rsid": "rs2395029", "source": "RAW", "alleles": "T/G"},
            {"rsid": "rs9263726", "source": "RAW", "alleles": "G/A"},
        ]
        fake_cv_hit = {
            "status": "ok",
            "build": "GRCh37",
            "acmg_sf_v32_pathogenic": [
                {"gene": "RYR1", "rsid": "rs121918592", "alleles": "C/T", "clnsig": "Pathogenic", "condition": "Malignant hyperthermia"}
            ],
            "pathogenic_or_likely": [],
        }
        res = gu_pgx.evaluate_pgx_cpic(synth_markers, sample_id="PGX_TEST", clinvar_res=fake_cv_hit)
        by_g = {g["gene"]: g for g in res["genes"]}
        self.assertEqual(by_g["CYP2B6"]["diplotype"], "*6/*6")
        self.assertEqual(by_g["CYP2B6"]["alert"], "PUNANE")
        self.assertEqual(by_g["CYP4F2"]["diplotype"], "*3/*3 (T/T)")
        self.assertEqual(by_g["CYP4F2"]["alert"], "KOLLANE")
        self.assertIn("Combined warfarin note", by_g["CYP4F2"]["advice_en"])
        self.assertEqual(by_g["ABCG2"]["diplotype"], "c.421A/A (T/T)")
        self.assertEqual(by_g["ABCG2"]["alert"], "PUNANE")
        self.assertEqual(by_g["NAT2"]["diplotype"], "*5/*6")
        self.assertEqual(by_g["NAT2"]["alert"], "KOLLANE")
        self.assertEqual(by_g["RYR1 / CACNA1S"]["alert"], "PUNANE")
        self.assertIn("AVOID volatile anesthetics", by_g["RYR1 / CACNA1S"]["advice_en"])
        self.assertEqual(by_g["HLA-B*57:01 / *58:01"]["alert"], "PUNANE")
        self.assertIn("AVOID abacavir", by_g["HLA-B*57:01 / *58:01"]["advice_en"])
        self.assertNotIn("VÄLDI", by_g["HLA-B*57:01 / *58:01"]["advice_en"])

        ryr1_snps = _find_clinvar_snps("RYR1", limit=1, build="grch37")
        self.assertEqual(len(ryr1_snps), 1)
        ch, pos, rsid, ref, alt = ryr1_snps[0]
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            rows = list(SYNTH_VCF_37_ROWS) + [(ch, pos, rsid, ref, alt, "0/1")]
            vcf = write_synth_vcf37(d / "ryr1_mh.vcf", sample_id="DEMO_MH", rows=rows)
            out = d / "out_mh"
            rc = ga.main(["-i", str(vcf), "--no-imputed", "--out-dir", str(out), "--lang", "en", "pgx"])
            self.assertEqual(rc, 0)
            pgx_res = json.loads((out / "pgx_tulemused.json").read_text(encoding="utf-8"))
            pgx_g = {g["gene"]: g for g in pgx_res["genes"]}
            self.assertEqual(pgx_g["RYR1 / CACNA1S"]["alert"], "PUNANE")
            wallet = (out / "pgx_ravimikaart.html").read_text(encoding="utf-8")
            self.assertIn("Malignant Hyperthermia", wallet)

    def test_compare_v2_couple_clinvar_recessive_carrier_screen(self):
        cftr_snps = _find_clinvar_snps("CFTR", limit=2, build="grch37")
        pah_snps = _find_clinvar_snps("PAH", limit=1, build="grch37")
        self.assertGreaterEqual(len(cftr_snps), 2)
        self.assertEqual(len(pah_snps), 1)

        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            base1 = [("1", 11856378, "rs1801133", "G", "A", "0/0"), ("2", 136608646, "rs4988235", "G", "A", "0/1")]
            base2 = [("1", 11856378, "rs1801133", "G", "A", "1/1"), ("2", 136608646, "rs4988235", "G", "A", "1/1")]
            c1, p1, r1, rf1, al1 = cftr_snps[0]
            c2, p2, r2, rf2, al2 = cftr_snps[1]
            cp, pp, rp, rfp, alp = pah_snps[0]
            rows1 = base1 + [(c1, p1, r1, rf1, al1, "0/1"), (c2, p2, r2, rf2, al2, "0/0"), (cp, pp, rp, rfp, alp, "0/1")]
            rows2 = base2 + [(c1, p1, r1, rf1, al1, "0/0"), (c2, p2, r2, rf2, al2, "0/1"), (cp, pp, rp, rfp, alp, "0/1")]
            v1 = write_synth_vcf37(d / "partner1.vcf", sample_id="PARTNER_1", rows=rows1)
            v2 = write_synth_vcf37(d / "partner2.vcf", sample_id="PARTNER_2", rows=rows2)
            out = d / "out_couple"
            rc = ga.main([
                "--out-dir", str(out), "--lang", "en",
                "compare", "--input1", str(v1), "--input2", str(v2), "--carrier-screen",
            ])
            self.assertEqual(rc, 0)
            res = json.loads((out / "vordlus_tulemused.json").read_text(encoding="utf-8"))
            cs = res["clinvar_carrier_screen"]
            self.assertEqual(cs["status"], "ok")
            shared = {x["gene"]: x for x in cs["shared_carrier_genes"]}
            self.assertIn("CFTR", shared)
            self.assertIn("PAH", shared)
            self.assertFalse(shared["CFTR"]["same_variant"])
            self.assertTrue(shared["PAH"]["same_variant"])

    def test_multi_sample_vcf_selection_and_error(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            vcf = d / "trio.vcf"
            vcf.write_text(
                "\n".join([
                    "##fileformat=VCFv4.2",
                    "##contig=<ID=1,length=249250621>",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMOM\tDAD\tCHILD",
                    "1\t11856378\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0/0\t1/1\t0/1",
                    "2\t136608646\trs4988235\tG\tA\t100\tPASS\t.\tGT\t0/0\t1/1\t0/1",
                    "10\t96541616\trs4244285\tG\tA\t100\tPASS\t.\tGT\t0/0\t1/1\t0/1",
                ]) + "\n",
                encoding="utf-8",
            )
            out_dad = d / "out_dad"
            rc = ga.main(["-i", str(vcf), "--sample", "DAD", "--no-imputed", "--out-dir", str(out_dad), "pgx"])
            self.assertEqual(rc, 0)
            pgx_dad = json.loads((out_dad / "pgx_tulemused.json").read_text(encoding="utf-8"))
            self.assertEqual(pgx_dad["sample_id"], "DAD")
            self.assertEqual({g["gene"]: g for g in pgx_dad["genes"]}["CYP2C19"]["diplotype"], "*2/*2")

            with self.assertRaises(ValueError) as ctx:
                list(af.iter_dna_variants(vcf, ga.REF_DIR, sample_name="NONEXISTENT"))
            self.assertIn("MOM", str(ctx.exception))
            self.assertIn("DAD", str(ctx.exception))
            self.assertIn("CHILD", str(ctx.exception))
            rc_bad = ga.main(["-i", str(vcf), "--sample", "NONEXISTENT", "--no-imputed", "--out-dir", str(d / "out_bad"), "qc"])
            self.assertEqual(rc_bad, 1)

    def test_grch38_imputation_support_panels_and_clinvar(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            raw38 = d / "raw38.vcf"
            raw38.write_text(
                "\n".join([
                    "##fileformat=VCFv4.2",
                    "##contig=<ID=chr1,length=248956422>",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_IMP38",
                    "chr1\t11796321\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0/1",
                    "chr2\t135851076\trs4988235\tG\tA\t100\tPASS\t.\tGT\t1/1",
                ]) + "\n",
                encoding="utf-8",
            )
            imp_dir = d / "imputed_38"
            imp_dir.mkdir()
            with gzip.open(imp_dir / "chr10.dose.vcf.gz", "wt", encoding="utf-8") as gz:
                gz.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_IMP38\n"
                    "chr10\t94781859\trs4244285\tG\tA\t.\tPASS\t.\tGT:DS:GP\t0|1:1.00:0.01,0.98,0.01\n"
                )
            with gzip.open(imp_dir / "chr1.dose.vcf.gz", "wt", encoding="utf-8") as gz:
                gz.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_IMP38\n"
                    "chr1\t17022607\trs2101513511\tC\tT\t.\tPASS\t.\tGT:DS:GP\t0|1:1.00:0.01,0.98,0.01\n"
                )

            self.assertIsNotNone(ga.resolve_imputed_dir(str(imp_dir), False, "GRCh38"))
            out = d / "out_imp38"
            rc1 = ga.main(["-i", str(raw38), "--imputed-dir", str(imp_dir), "--out-dir", str(out), "pgx"])
            rc2 = ga.main(["-i", str(raw38), "--imputed-dir", str(imp_dir), "--out-dir", str(out), "clinvar", "--include-imputed"])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)

            pgx = json.loads((out / "pgx_tulemused.json").read_text(encoding="utf-8"))
            by_g = {g["gene"]: g for g in pgx["genes"]}
            self.assertEqual(by_g["CYP2C19"]["diplotype"], "*1/*2")
            self.assertIn("(IMP)", by_g["CYP2C19"]["markers"])

            cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
            self.assertEqual(cv["build"], "GRCh38")
            self.assertEqual(cv["acmg_sf_v32_count"], 1)
            self.assertEqual(cv["acmg_sf_v32_pathogenic"][0]["source"], "IMP")

    def test_ancestry_v2_aim_recovery_svg_and_grch38_ydna(self):
        aim_ref = gu_anc.load_aim_reference()
        self.assertIsNotNone(aim_ref)
        markers = aim_ref["markers"]
        self.assertGreaterEqual(len(markers), 250)
        pops = aim_ref["population_order"]
        for req_p in ("EST", "FIN", "NFE_NW", "NFE_SE", "ASJ", "EAS", "SAS", "AFR", "AMR"):
            self.assertIn(req_p, pops)

        rng = random.Random(4242)
        for build in ("GRCh37", "GRCh38"):
            pos_key = "pos38" if build == "GRCh38" else "pos37"
            for true_pop in ("EST", "FIN", "EAS", "AFR"):
                obs = {}
                for m in markers:
                    p = m["af"][true_pop]
                    ac = (1 if rng.random() < p else 0) + (1 if rng.random() < p else 0)
                    al_s = f"{m['alt']}/{m['alt']}" if ac == 2 else (f"{m['ref']}/{m['alt']}" if ac == 1 else f"{m['ref']}/{m['ref']}")
                    obs[f"{m['chrom']}:{m[pos_key]}"] = {"chrom": m["chrom"], "pos": m[pos_key], "rsid": m["rsid"], "ref": m["ref"], "alt": m["alt"], "alleles": al_s}
                res = gu_anc.estimate_autosomal_ancestry(obs, build=build)
                self.assertEqual(res["status"], "ok")
                self.assertEqual(res["closest_population"], true_pop)
                for lang in ("et", "en"):
                    svg = gu_anc.render_aim_svg(res, lang=lang)
                    self.assertTrue(svg.startswith("<svg"))
                    ET.fromstring(svg)

        ydna_snps_38 = [
            (12702062, "C", "T", "1/1"),
            (19755427, "C", "T", "1/1"),
            (19568371, "C", "G", "1/1"),
            (13357844, "G", "A", "1/1"),
            (12810648, "T", "C", "1/1"),
            (19579869, "C", "T", "1/1"),
            (20600088, "C", "A", "1/1"),
            (12458624, "T", "C", "1/1"),
            (19124362, "C", "T", "1/1"),
        ]
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            v38 = d / "anc38.vcf"
            lines = [
                "##fileformat=VCFv4.2",
                "##contig=<ID=chr1,length=248956422>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_ANC38",
                "chr1\t11796321\trs1801133\tG\tA\t100\tPASS\t.\tGT\t0/1",
                "chr2\t135851076\trs4988235\tG\tA\t100\tPASS\t.\tGT\t1/1",
            ]
            for m in markers[:80]:
                gt = "1/1" if m["af"]["EST"] >= 0.5 else "0/0"
                lines.append(f"chr{m['chrom']}\t{m['pos38']}\t{m['rsid']}\t{m['ref']}\t{m['alt']}\t100\tPASS\t.\tGT\t{gt}")
            for pos, ref, alt, gt in ydna_snps_38:
                lines.append(f"chrY\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t.\tGT\t{gt}")
            v38.write_text("\n".join(lines) + "\n", encoding="utf-8")
            out = d / "out_anc38"
            rc = ga.main(["-i", str(v38), "--no-imputed", "--out-dir", str(out), "--lang", "en", "ancestry"])
            self.assertEqual(rc, 0)
            anc = json.loads((out / "paritolu_kokkuvote.json").read_text(encoding="utf-8"))
            self.assertEqual(anc["ydna"]["status"], "ok")
            self.assertEqual(anc["ydna"]["haplogroup"], "N1a1a1a1a1a1a")

    def test_packaging_pyproject_and_modular_shims(self):
        pp = REPO_ROOT / "pyproject.toml"
        self.assertTrue(pp.exists())
        raw = pp.read_text(encoding="utf-8")
        if sys.version_info >= (3, 11):
            import tomllib
            cfg = tomllib.loads(raw)
            self.assertEqual(cfg["project"]["name"], "genoomi-uurija")
            self.assertEqual(cfg["project"]["version"], "4.0.0")
            self.assertEqual(cfg["project"]["dependencies"], [])
            self.assertEqual(cfg["project"]["scripts"]["genoomi-uurija"], "genoomi_uurija.cli:main")
        else:
            self.assertIn("dependencies = []", raw)
            self.assertIn('genoomi-uurija = "genoomi_uurija.cli:main"', raw)
        self.assertEqual(gu.__version__, "4.0.0")
        self.assertEqual(gu.DATA_DIR, REPO_ROOT)
        self.assertIs(ga.main, gu.cli.main)
        self.assertIs(af.detect_input_format, ga.detect_input_format)
        self.assertIs(al.evaluate_pgx_cpic, gu_pgx.evaluate_pgx_cpic)
        self.assertIs(al.evaluate_hla_autoimmune, gu_hla.evaluate_hla_autoimmune)


class TestWomensHealthAndSexContext(unittest.TestCase):
    def test_sex_context_badges(self):
        b_xy_et, _ = af.sex_context_badge("XX", "Mees (XY)", "et")
        b_xy_en, _ = af.sex_context_badge("XX", "Mees (XY)", "en")
        self.assertEqual(b_xy_et, "XX-spetsiifiline")
        self.assertEqual(b_xy_en, "XX-specific")
        self.assertEqual(af.sex_context_badge("XY", "Mees (XY)", "et")[0], "")

        b_xx_et, _ = af.sex_context_badge("XY", "Naine (XX)", "et")
        b_xx_en, _ = af.sex_context_badge("XY", "Naine (XX)", "en")
        self.assertEqual(b_xx_et, "XY-spetsiifiline")
        self.assertEqual(b_xx_en, "XY-specific")
        self.assertEqual(af.sex_context_badge("XX", "Naine (XX)", "en")[0], "")

    def test_womens_health_panel_and_pcos_endometriosis_pgs(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            rows = [
                ("1", 22468215, "rs3820282", "C", "T", "0/1"),
                ("2", 11727507, "rs13394619", "G", "A", "0/1"),
                ("6", 152554014, "rs71575922", "C", "G", "0/1"),
                ("11", 30226528, "rs11031006", "G", "A", "0/1"),
                ("1", 169519049, "rs6025", "C", "T", "0/1"),
                ("2", 43561780, "rs7563201", "G", "A", "0/1"),
                ("2", 213391766, "rs2178575", "G", "A", "0/1"),
                ("5", 131813204, "rs13164856", "T", "C", "0/1"),
                ("8", 11623889, "rs804279", "A", "T", "0/1"),
                ("9", 5440589, "rs10739076", "A", "C", "0/1"),
                ("9", 97723266, "rs7864171", "G", "A", "0/1"),
                ("9", 126619233, "rs9696009", "G", "A", "0/1"),
                ("11", 30226356, "rs11031005", "T", "C", "0/1"),
                ("11", 102043240, "rs11225154", "G", "A", "0/1"),
                ("11", 113949232, "rs1784692", "T", "C", "0/1"),
                ("12", 56477694, "rs2271194", "A", "T", "0/1"),
                ("12", 75941042, "rs1795379", "T", "C", "0/1"),
                ("16", 52375777, "rs8043701", "A", "T", "0/1"),
                ("20", 31420757, "rs853854", "T", "A", "0/1"),
                ("22", 29416402, "rs145598156", "C", "T", "0/1"),
                ("2", 1407815, "rs11675434", "C", "T", "1/1"),
                ("13", 29138609, "rs4769613", "C", "T", "0/1"),
                ("20", 5948227, "rs16991615", "G", "A", "0/1"),
                *[("X", 10_000_000 + i * 50_000, f"rs_fx_{i}", "A", "G", "0/1" if i % 3 else "0/0") for i in range(1, 260)],
            ]
            vcf = write_synth_vcf37(d / "female_demo.vcf", sample_id="DEMO_XX", rows=rows)
            out = d / "out_xx"
            rc = ga.main([
                "-i", str(vcf), "--no-imputed",
                "--out-dir", str(out), "--lang", "en",
                "all", "--offline", "--ids", "PGS001866,PGS001032,PCOS_GWAS14,PGS002821,PGS003394,PGS002737,PGS000759,PGS003460",
            ])
            self.assertEqual(rc, 0)

            qc = json.loads((out / "qc_ja_roh.json").read_text(encoding="utf-8"))
            self.assertEqual(qc["inferred_sex"], "Naine (XX)")

            pgs = json.loads((out / "pgs_tulemused.json").read_text(encoding="utf-8"))
            by_id = {m["pgs_id"]: m for m in pgs["models"]}
            self.assertEqual(by_id["PCOS_GWAS14"]["matched_snps"], 14)
            self.assertGreaterEqual(by_id["PCOS_GWAS14"]["w2_coverage_pct"], 99.0)

            html_en = (out / "raport.html").read_text(encoding="utf-8")
            self.assertIn("Women&#x27;s Health &amp; Gynecology", html_en)
            self.assertIn("XY-specific", html_en)
            self.assertNotIn("XX-specific", html_en)


class TestNeuroAndOcean(unittest.TestCase):
    NEURO_OCEAN_SNPS = [
        ("1", 11856378, 11796321, "rs1801133", "G", "A", "0/1"),
        ("2", 136608646, 135851076, "rs4988235", "G", "A", "1/1"),
        ("21", 33039603, 31667290, "rs80265967", "A", "C", "0/1"),
        ("9", 27543281, 27543283, "rs3849942", "T", "C", "0/1"),
        ("17", 44081064, 46003698, "rs8070723", "A", "G", "0/1"),
        ("7", 12283787, 12244161, "rs1990622", "A", "G", "1/1"),
        ("1", 155206167, 155236376, "rs2230288", "C", "T", "0/1"),
        ("19", 17752689, 17641880, "rs12608932", "A", "C", "0/1"),
        ("20", 4680251, 4699605, "rs1799990", "A", "G", "0/1"),
        ("2", 127892810, 127135234, "rs6733839", "C", "T", "0/1"),
        ("19", 45411941, 44908684, "rs429358", "T", "C", "0/0"),
        ("19", 45412079, 44908822, "rs7412", "C", "T", "0/1"),
        ("6", 41129252, 41161514, "rs75932628", "C", "T", "0/0"),
        ("12", 40734202, 40340400, "rs34637584", "G", "A", "0/0"),
        ("1", 5902427, 5842367, "rs9729215", "A", "G", "0/1"),
        ("1", 14635852, 14309357, "rs946481", "A", "C", "1/1"),
        ("1", 32715641, 32250040, "rs10914539", "G", "T", "0/1"),
        ("1", 46024701, 45559029, "rs534534", "G", "A", "1/1"),
        ("3", 39508968, 39467477, "rs631312", "A", "G", "0/1"),
        ("4", 170583157, 169662006, "rs62333164", "G", "A", "0/1"),
        ("11", 66610645, 66843174, "rs7570", "G", "C", "0/1"),
        ("6", 135928772, 135607634, "rs117890891", "T", "G", "0/1"),
        ("8", 81443461, 80531226, "rs78446248", "G", "A", "0/1"),
        ("7", 114297180, 114657125, "rs936145", "G", "A", "1/1"),
        ("12", 108618630, 108224853, "rs3764002", "C", "T", "0/1"),
        ("5", 93347836, 94012131, "rs34322452", "A", "G", "1/1"),
        ("10", 56661362, 54901602, "rs6481128", "G", "A", "0/1"),
        ("7", 114210814, 114570759, "rs17137124", "T", "C", "0/1"),
        ("8", 10700266, 10842756, "rs7833945", "T", "G", "1/1"),
        ("17", 43776741, 45699375, "rs76761706", "T", "C", "0/1"),
        ("7", 2078981, 2039346, "rs56226325", "C", "T", "0/1"),
        ("1", 37170940, 36705339, "rs629167", "A", "G", "0/1"),
        ("1", 37197319, 36731718, "rs4653218", "C", "T", "1/1"),
        ("22", 19951271, 19963748, "rs4680", "G", "A", "0/1"),
        ("11", 27679916, 27658369, "rs6265", "C", "T", "0/1"),
        ("3", 8804371, 8762685, "rs53576", "A", "G", "0/1"),
    ]

    def _write_dual_build_vcfs(self, d: Path) -> tuple[Path, Path]:
        rows37 = [(ch, p37, rs, ref, alt, gt) for ch, p37, _, rs, ref, alt, gt in self.NEURO_OCEAN_SNPS]
        v37 = write_synth_vcf37(d / "neuro_ocean_37.vcf", sample_id="DEMO_NO37", rows=rows37)
        lines38 = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=248956422>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_NO38",
        ]
        for ch, _, p38, rs, ref, alt, gt in self.NEURO_OCEAN_SNPS:
            lines38.append(f"chr{ch}\t{p38}\t{rs}\t{ref}\t{alt}\t100\tPASS\t.\tGT\t{gt}")
        v38 = d / "neuro_ocean_38.vcf"
        v38.write_text("\n".join(lines38) + "\n", encoding="utf-8")
        return v37, v38

    def test_neuro_and_ocean_topics_return_new_and_cross_tagged_markers(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            v37, _ = self._write_dual_build_vcfs(d)

            out_neuro = d / "out_neuro"
            rc_n = ga.main([
                "-i", str(v37), "--no-imputed",
                "--out-dir", str(out_neuro), "--lang", "et",
                "panels", "--topic", "neurodegeneratsioon",
            ])
            self.assertEqual(rc_n, 0)
            pan_n = json.loads((out_neuro / "paneelid_tulemused.json").read_text(encoding="utf-8"))
            found_n = {m["rsid"]: m for m in pan_n["markers"] if m["source"] != "PUUDU"}
            for rs in ("rs80265967", "rs3849942", "rs8070723", "rs1990622", "rs2230288", "rs12608932", "rs1799990"):
                self.assertIn(rs, found_n)
            for rs in ("rs429358", "rs7412", "rs75932628", "rs34637584"):
                self.assertIn(rs, found_n)

            out_ocean = d / "out_ocean"
            rc_o = ga.main([
                "-i", str(v37), "--no-imputed",
                "--out-dir", str(out_ocean), "--lang", "en",
                "panels", "--topic", "isiksusejooned_ocean",
            ])
            self.assertEqual(rc_o, 0)
            pan_o = json.loads((out_ocean / "paneelid_tulemused.json").read_text(encoding="utf-8"))
            found_o = {m["rsid"]: m for m in pan_o["markers"] if m["source"] != "PUUDU"}
            for rs in ("rs7570", "rs936145", "rs3764002", "rs6481128", "rs17137124", "rs76761706", "rs56226325"):
                self.assertIn(rs, found_o)

    def test_neuro_and_ocean_pgs_grch37_grch38_and_svg_report(self):
        ids_csv = "PGS001827,PGS001831,ALS_GWAS15,LBD_GWAS5,OCEAN_O_GWAS,OCEAN_C_GWAS,OCEAN_E_GWAS,OCEAN_A_GWAS,PGS002561"
        target_ids = ids_csv.split(",")
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            v37, v38 = self._write_dual_build_vcfs(d)

            out_37_et = d / "out_37_et"
            rc1 = ga.main([
                "-i", str(v37), "--no-imputed",
                "--out-dir", str(out_37_et), "--lang", "et",
                "all", "--offline", "--ids", ids_csv,
            ])
            self.assertEqual(rc1, 0)

            out_38_en = d / "out_38_en"
            rc2 = ga.main([
                "-i", str(v38), "--no-imputed",
                "--out-dir", str(out_38_en), "--lang", "en",
                "all", "--offline", "--ids", ids_csv,
            ])
            self.assertEqual(rc2, 0)

            pgs37 = {m["pgs_id"]: m for m in json.loads((out_37_et / "pgs_tulemused.json").read_text(encoding="utf-8"))["models"]}
            pgs38 = {m["pgs_id"]: m for m in json.loads((out_38_en / "pgs_tulemused.json").read_text(encoding="utf-8"))["models"]}
            for pid in target_ids:
                self.assertIn(pid, pgs37)
                self.assertIn(pid, pgs38)
                self.assertGreaterEqual(pgs37[pid]["matched_snps"], 2)
                self.assertEqual(pgs37[pid]["matched_snps"], pgs38[pid]["matched_snps"])
                self.assertAlmostEqual(pgs37[pid]["stats_est"]["pct"], pgs38[pid]["stats_est"]["pct"], places=1)

            html_en = (out_38_en / "raport.html").read_text(encoding="utf-8")
            self.assertIn('id="ocean-profile"', html_en)
            self.assertIn('<svg class="ocean-svg" viewBox="0 0 520 324"', html_en)
            self.assertIn("Big Five (OCEAN) Polygenic Personality Profile", html_en)
            self.assertNotIn("doc-hide", html_en)

    def test_grch38_af_fallback_parity_when_rsid_missing(self):
        af_by_pos, af_by_rs = ga.load_af_cache()
        for pid, min_w2 in (("PGS002821", 95.0), ("PGS001256", 95.0), ("PGS003394", 99.0), ("PGS002561", 95.0)):
            v38 = ga.parse_pgs_file(REPO_ROOT / "pgs_cache" / f"{pid}_hmPOS_GRCh38.txt.gz")
            tot_w2 = sum(v["w"] ** 2 for v in v38)
            cov_w2 = 0.0
            for v in v38:
                rec = (af_by_rs.get(f"{v['rsid']}:{v['ea']}") if v["rsid"] else None) or (
                    af_by_pos.get(f"{v['chrom']}:{v['pos37']}:{v['ea']}") if v.get("pos37") else None
                )
                if rec and rec.get("nfe") is not None and 0.0 < rec["nfe"] < 1.0:
                    cov_w2 += v["w"] ** 2
            pct = 100.0 * cov_w2 / tot_w2 if tot_w2 else 0.0
            self.assertGreaterEqual(pct, min_w2)


class TestRepositoryDataIntegrity(unittest.TestCase):
    def test_panels_en_completeness_pgs_v4_metadata_and_references_present(self):
        panels = json.loads((REPO_ROOT / "paneelid.json").read_text(encoding="utf-8"))
        n_m = len(panels["markers"])
        self.assertGreaterEqual(n_m, 711)
        self.assertEqual(panels["total_unique_markers"], n_m)
        self.assertEqual(len({m["rsid"] for m in panels["markers"]}), n_m)
        self.assertEqual(len(panels["topics"]), 17)

        # Confirm new gold-standard T1D & HLA autoimmune markers exist in paneelid.json
        by_rs = {m["rsid"]: m for m in panels["markers"]}
        for req_rs in ("rs689", "rs12722495", "rs1990760", "rs3757247", "rs2975033", "rs2476601", "rs35667974", "rs11209026"):
            self.assertIn(req_rs, by_rs, f"Missing curated T1D/HLA marker {req_rs} in paneelid.json")
        self.assertNotIn("verify", by_rs["rs2476601"]["desc"].lower())

        est_diacritics = re.compile(r"[õäöüÕÄÖÜ]")
        for m in panels["markers"]:
            gene_en = af.tr_gene_label(m.get("gene", ""), "en")
            self.assertFalse(est_diacritics.search(gene_en), f"Estonian diacritic in gene_en on {m['rsid']}: {gene_en}")
            self.assertTrue((m.get("desc_en") or "").strip(), f"Missing desc_en on {m['rsid']}")
            self.assertFalse(est_diacritics.search(m["desc_en"]), f"Estonian diacritic in desc_en on {m['rsid']}: {m['desc_en']}")
            ci = m.get("clin_interp")
            if ci:
                self.assertIn(ci["ea"].upper(), {m["ref"].upper(), m["alt"].upper()}, f"ea mismatch on {m['rsid']}")
                for k in ("label_en", "hom_en", "het_en", "ref_en"):
                    self.assertTrue((ci.get(k) or "").strip(), f"Missing {k} on {m['rsid']}")
                    self.assertFalse(est_diacritics.search(ci[k]), f"Estonian diacritic in {k} on {m['rsid']}: {ci[k]}")

        pgs_cfg = json.loads((REPO_ROOT / "pgs_mudelid.json").read_text(encoding="utf-8"))
        self.assertEqual(len(pgs_cfg["models"]), 49)
        ocean_traits = set()
        for m in pgs_cfg["models"]:
            pid = m["pgs_id"]
            self.assertTrue((REPO_ROOT / "pgs_cache" / f"{pid}_hmPOS_GRCh37.txt.gz").exists(), f"Missing GRCh37 cache for {pid}")
            self.assertTrue((REPO_ROOT / "pgs_cache" / f"{pid}_hmPOS_GRCh38.txt.gz").exists(), f"Missing GRCh38 cache for {pid}")
            self.assertIn(m.get("power_tier"), ("high", "moderate", "low"), f"Invalid power_tier on {pid}")
            for req_f in ("metric_et", "metric_en", "note_et", "note_en"):
                self.assertTrue((m.get(req_f) or "").strip(), f"Missing {req_f} on {pid}")
            self.assertFalse(est_diacritics.search(m["note_en"]), f"Estonian diacritic in note_en on {pid}")
            self.assertFalse(est_diacritics.search(m["metric_en"]), f"Estonian diacritic in metric_en on {pid}")
            has_or = m.get("or_per_sd") is not None and float(m["or_per_sd"]) > 1.0
            has_shift = bool((m.get("sd_shift_et") or "").strip() and (m.get("sd_shift_en") or "").strip())
            self.assertTrue(has_or or has_shift, f"{pid} must define either or_per_sd or sd_shift_et/en")
            if has_shift:
                self.assertFalse(est_diacritics.search(m["sd_shift_en"]), f"Estonian diacritic in sd_shift_en on {pid}")
            if m.get("ocean_trait"):
                self.assertEqual(m["polarity"], "neutral")
                ocean_traits.add(m["ocean_trait"])
        self.assertEqual(ocean_traits, {"O", "C", "E", "A", "N"})

        for req_ref in (
            "aim_ref_pops.json.gz",
            "pgs_gene_map.json.gz",
            "clinvar_path_grch37.tsv.gz",
            "clinvar_path_grch38.tsv.gz",
            "pt17_tree.xml.gz",
            "pt17_weights.txt.gz",
            "rCRS_NC_012920.1.fasta",
            "yleaf_isogg_positions_hg19.txt.gz",
            "yleaf_isogg_positions_hg38.txt.gz",
            "yleaf_isogg_tree.json.gz",
        ):
            self.assertTrue((REPO_ROOT / "viited" / req_ref).exists(), f"Missing reference {req_ref}")


if __name__ == "__main__":
    unittest.main()
