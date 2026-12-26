#!/usr/bin/env python3
"""Automated stdlib-only test suite for genoomi-uurija v3.2.

Covers:
  - Input format auto-detection & streaming (VCF, VCF.GZ, 23andMe .txt/.zip, AncestryDNA .txt, MyHeritage .csv)
  - GRCh37 & GRCh38 build auto-detection and analysis
  - End-to-end `all --offline` in both Estonian (--lang et) and English (--lang en) with lab sparklines
  - CPIC pharmacogenetics (incl. MT-RNR1 rCRS check on consumer DNA)
  - PGS scoring on VCF & consumer DNA + extreme percentile clamping (>99.9% / <0.1%)
  - ClinVar offline screen + REF/ALT swap and 1-bp deletion anchor false-positive immunity
  - Cross-format two-genome comparison (VCF vs 23andMe, KING kinship & Mendelian simulator)
  - Local 127.0.0.1 Web UI HTTP probe
  - Neurodegeneration & Big Five (OCEAN) panels, offline GRCh37/GRCh38 PGS parity, inline SVG profile & caveats
  - Bundled reference & panel integrity checks (700 markers / 17 organ systems / 48 GRCh37+GRCh38 PGS models)
"""
from __future__ import annotations

import gzip
import json
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import urllib.request
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import analuusaator_formaadid as af
import genoomi_analuusaator as ga


SYNTH_VCF_37_ROWS = [
    # (chrom, pos, rsid, ref, alt, gt)
    # PGS012581 CAD SNPs
    ("1", 2245570, "rs2843152", "C", "G", "0/1"),
    ("1", 22132518, "rs35465346", "A", "G", "1/1"),
    ("1", 38386727, "rs28470722", "A", "G", "0/1"),
    ("1", 55496039, "rs11206510", "C", "T", "1/1"),
    ("1", 56965664, "rs9970807", "T", "C", "0/1"),
    # Clinical panel + build anchor SNPs
    ("1", 11856378, "rs1801133", "G", "A", "0/1"),       # MTHFR C677T (also ClinVar drug_response)
    ("1", 17345434, "rs_del_trap", "G", "A", "0/0"),     # 1-bp deletion anchor trap (ClinVar GC->G): MUST NOT trigger!
    ("1", 17349102, "rs2101513511", "C", "T", "0/1"),    # True ACMG SF v3.2 SDHB Pathogenic SNP
    ("2", 136608646, "rs4988235", "G", "A", "1/1"),      # LCT lactase persistence
    ("6", 26093141, "rs1800562", "G", "A", "0/0"),       # HFE C282Y wild-type
    ("10", 96521657, "rs12248560", "C", "T", "0/0"),     # CYP2C19 *17
    ("10", 96541616, "rs4244285", "G", "A", "0/1"),      # CYP2C19 *2 (*1/*2 Intermediate)
    ("10", 96741053, "rs1057910", "A", "C", "0/0"),      # CYP2C9 *3
    ("11", 61569830, "rs174546", "C", "T", "0/1"),       # FADS1
    ("12", 21331549, "rs4149056", "T", "C", "0/1"),      # SLCO1B1 *5 (*1/*5 Decreased)
    ("15", 28365618, "rs12913832", "A", "G", "1/1"),     # HERC2 blue eyes
    ("16", 31107689, "rs9923231", "C", "T", "1/1"),      # VKORC1 -1639G>A (T/T high sensitivity)
    ("19", 45411941, "rs429358", "T", "C", "0/0"),       # APOE e4
    ("19", 45412079, "rs7412", "C", "T", "0/1"),         # APOE e2 (e2/e3)
    # Extra autosomal variants for QC & KING kinship math (mixed hom/het)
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
    ("MT", 1494, "rs267606619", "C", "T", "0"),          # rCRS C (wild-type)
    ("MT", 1555, "rs267606617", "A", "G", "1"),          # rCRS A -> G (MT-RNR1 pathogenic!)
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
        "chr1\t17022607\trs2101513511\tC\tT\t100\tPASS\t.\tGT\t0/1",   # GRCh38 ACMG SF v3.2 SDHB
        "chr2\t135851076\trs4988235\tG\tA\t100\tPASS\t.\tGT\t1/1",
        "chr10\t94781859\trs4244285\tG\tA\t100\tPASS\t.\tGT\t0/1",      # CYP2C19 *2
        "chr12\t21178615\trs4149056\tT\tC\t100\tPASS\t.\tGT\t0/1",      # SLCO1B1 *5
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
        'RSID,CHROMOSOME,POSITION,RESULT',
    ]
    for ch, pos, rsid, ref, alt, gt in rows:
        lines.append(f'"{rsid}","{ch}","{pos}","{_gt_to_bases(ref, alt, gt)}"')
    lines.append('"rs_missing","1","999999","--"')
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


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

            # Verify Ancestry chrom normalization (23->X, 24->Y, 26->MT) and missing handling
            vars_anc = [p for k, p in af.iter_dna_variants(f_anc, ga.REF_DIR) if k == "VAR"]
            chroms = {v[0] for v in vars_anc}
            self.assertTrue({"X", "Y", "MT"}.issubset(chroms))
            miss = [v for v in vars_anc if v[2] == "rs_missing"]
            self.assertEqual(len(miss), 1)
            self.assertTrue(miss[0][5]["is_miss"])

            # Verify MT rCRS non-ref detection on consumer DNA (m.1555 A>G -> is_nonref=True, m.1494 C -> False)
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


class TestEndToEndPipelines(unittest.TestCase):
    def test_all_offline_vcf_et_and_en_with_labs(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            vcf = write_synth_vcf37(d / "demo.vcf.gz", sample_id="DEMO_01", gzipped=True)
            labs = REPO_ROOT / "vereanaluusid.naide.json"

            # Estonian run
            out_et = d / "out_et"
            rc = ga.main([
                "--input", str(vcf), "--no-imputed", "--labs", str(labs),
                "--out-dir", str(out_et), "--lang", "et",
                "all", "--offline", "--ids", "PGS012581,PGS001876",
            ])
            self.assertEqual(rc, 0)
            for fn in (
                "qc_ja_roh.json", "paneelid_tulemused.json", "paneelid_kokkuvote.md",
                "pgx_tulemused.json", "pgx_ravimikaart.md", "pgx_ravimikaart.html",
                "pgs_tulemused.json", "pgs_kokkuvote.md",
                "clinvar_soel.json", "clinvar_soel.md",
                "haruldased_ja_mt_chrx.json", "paritolu_kokkuvote.json", "raport.html",
            ):
                self.assertTrue((out_et / fn).exists(), f"Missing output file {fn}")

            pgx = json.loads((out_et / "pgx_tulemused.json").read_text(encoding="utf-8"))
            pgx_by_g = {g["gene"]: g for g in pgx["genes"]}
            self.assertEqual(pgx_by_g["CYP2C19"]["diplotype"], "*1/*2")
            self.assertIn("*1/*5", pgx_by_g["SLCO1B1"]["diplotype"])
            self.assertEqual(pgx_by_g["MT-RNR1"]["alert"], "PUNANE")

            cv = json.loads((out_et / "clinvar_soel.json").read_text(encoding="utf-8"))
            self.assertEqual(cv["status"], "ok")
            # True SDHB SNP hit = 1; 1-bp deletion trap at chr1:17345434 MUST NOT trigger!
            self.assertEqual(cv["acmg_sf_v32_count"], 1)
            self.assertEqual(cv["acmg_sf_v32_pathogenic"][0]["gene"], "SDHB")

            pgs = json.loads((out_et / "pgs_tulemused.json").read_text(encoding="utf-8"))
            cad = [m for m in pgs["models"] if m["pgs_id"] == "PGS012581"][0]
            self.assertEqual(cad["matched_snps"], 5)

            html_et = (out_et / "raport.html").read_text(encoding="utf-8")
            self.assertIn('lang="et"', html_et)
            self.assertIn("Kohalik genoomi analüüsi raport", html_et)
            self.assertIn("<polyline", html_et)  # Lab SVG sparkline rendered!

            # English run
            out_en = d / "out_en"
            rc_en = ga.main([
                "-i", str(vcf), "--no-imputed", "--labs", str(labs),
                "--out-dir", str(out_en), "--lang", "en",
                "all", "--offline", "--ids", "PGS012581",
            ])
            self.assertEqual(rc_en, 0)
            html_en = (out_en / "raport.html").read_text(encoding="utf-8")
            self.assertIn('lang="en"', html_en)
            self.assertIn("Local Personal Genome Report", html_en)
            self.assertIn("Pharmacogenetics (CPIC)", html_en)
            self.assertIn("Laboratory Results", html_en)
            self.assertIn("Coronary Artery Disease (CAD)", html_en)
            pgx_html_en = (out_en / "pgx_ravimikaart.html").read_text(encoding="utf-8")
            self.assertIn('lang="en"', pgx_html_en)
            self.assertIn("Pharmacogenomic Wallet Card (CPIC)", pgx_html_en)
            self.assertIn("Intermediate Metabolizer (IM)", pgx_html_en)
            self.assertIn("RED", pgx_html_en)

    def test_consumer_formats_23andme_ancestry_myheritage(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f_23z = write_synth_23andme(d / "user_23andme.zip", as_zip=True)
            f_anc = write_synth_ancestry(d / "user_ancestry.txt")
            f_mh = write_synth_myheritage(d / "user_myheritage.csv")

            for name, fpath in (("23andme_zip", f_23z), ("ancestry", f_anc), ("myheritage", f_mh)):
                out = d / f"out_{name}"
                rc = ga.main([
                    "-i", str(fpath), "--no-imputed", "--no-labs",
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

                cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
                # Consumer SNP-only match catches SDHB SNP and rejects 1-bp deletion trap!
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
            self.assertEqual({g["gene"]: g for g in pgx["genes"]}["CYP2C19"]["diplotype"], "*1/*2")
            cv = json.loads((out / "clinvar_soel.json").read_text(encoding="utf-8"))
            self.assertEqual(cv["build"], "GRCh38")
            self.assertEqual(cv["acmg_sf_v32_count"], 1)
            self.assertEqual(cv["acmg_sf_v32_pathogenic"][0]["gene"], "SDHB")

    def test_clinvar_ref_alt_swap_and_indel_trap_immunity(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            # Swapped REF/ALT at SDHB (REF=T, ALT=C, GT=1/1 -> C/C which is ClinVar REF!)
            # + 1-bp deletion anchor trap (chr1:17345434 GC>G vs wild-type G/G)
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

    def test_cross_format_compare_and_mendelian(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            f_vcf = write_synth_vcf37(d / "g1.vcf", sample_id="SAMPLE_A")
            f_23 = write_synth_23andme(d / "g2.txt")
            out = d / "out_cmp"
            rc = ga.main([
                "--out-dir", str(out), "--lang", "en",
                "compare", "--input1", str(f_vcf), "--input2", str(f_23),
            ])
            self.assertEqual(rc, 0)
            cmp_res = json.loads((out / "vordlus_tulemused.json").read_text(encoding="utf-8"))
            self.assertGreaterEqual(cmp_res["kinship"]["king_kinship_phi"], 0.354)
            self.assertEqual(cmp_res["panel_diff_count"], 0)
            self.assertTrue((out / "vordlus_raport.html").exists())
            html_cmp = (out / "vordlus_raport.html").read_text(encoding="utf-8")
            self.assertIn("Two-Genome Comparison", html_cmp)

    def test_local_ui_server_probe(self):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            s.bind(("127.0.0.1", 0))
            port = s.getsockname()[1]

        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out_ui"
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
                            self.assertIn("Genome Analyzer v3", body)
                        with opener.open(f"http://127.0.0.1:{port}/api/status", timeout=2) as r2:
                            st = json.loads(r2.read().decode("utf-8"))
                            self.assertFalse(st["running"])
                        with opener.open(f"http://127.0.0.1:{port}/out/raport.html", timeout=2) as r3:
                            self.assertIn("OK_REPORT", r3.read().decode("utf-8"))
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
            # Synthetic XX female genome with endometriosis, PCOS (Day 2018 + EstBB CHEK2), F5 Leiden, and thyroid loci
            rows = [
                # Endometriosis / adenomyosis / fibroids panel
                ("1", 22468215, "rs3820282", "C", "T", "0/1"),     # WNT4/CDC42
                ("2", 11727507, "rs13394619", "G", "A", "0/1"),    # GREB1
                ("6", 152554014, "rs71575922", "C", "G", "0/1"),   # SYNE1/ESR1
                ("11", 30226528, "rs11031006", "G", "A", "0/1"),   # FSHB
                ("1", 169519049, "rs6025", "C", "T", "0/1"),       # F5 Leiden (estrogen pill / HRT VTE alert!)
                # PCOS_GWAS14 (Day 2018) + EstBB/FinnGen CHEK2
                ("2", 43561780, "rs7563201", "G", "A", "0/1"),     # THADA
                ("2", 213391766, "rs2178575", "G", "A", "0/1"),    # ERBB4
                ("5", 131813204, "rs13164856", "T", "C", "0/1"),   # IRF1/RAD50
                ("8", 11623889, "rs804279", "A", "T", "0/1"),      # GATA4/NEIL2
                ("9", 5440589, "rs10739076", "A", "C", "0/1"),     # PLGRKT
                ("9", 97723266, "rs7864171", "G", "A", "0/1"),     # FANCC
                ("9", 126619233, "rs9696009", "G", "A", "0/1"),    # DENND1A
                ("11", 30226356, "rs11031005", "T", "C", "0/1"),   # ARL14EP/FSHB
                ("11", 102043240, "rs11225154", "G", "A", "0/1"),  # YAP1
                ("11", 113949232, "rs1784692", "T", "C", "0/1"),   # ZBTB16
                ("12", 56477694, "rs2271194", "A", "T", "0/1"),    # ERBB3/RAB5B
                ("12", 75941042, "rs1795379", "T", "C", "0/1"),    # KRR1
                ("16", 52375777, "rs8043701", "A", "T", "0/1"),    # TOX3
                ("20", 31420757, "rs853854", "T", "A", "0/1"),     # MAPRE1
                ("22", 29416402, "rs145598156", "C", "T", "0/1"),  # EstBB/FinnGen CHEK2 PCOS
                # Thyroid (TPO) & Menopause (MCM8) & Preeclampsia (FLT1)
                ("2", 1407815, "rs11675434", "C", "T", "1/1"),     # TPO Hashimoto
                ("13", 29138609, "rs4769613", "C", "T", "0/1"),    # FLT1 preeclampsia
                ("20", 5948227, "rs16991615", "G", "A", "0/1"),    # MCM8 menopause
                # Enough heterozygous chrX calls + zero chrY so QC infers Naine (XX)
                *[("X", 10_000_000 + i * 50_000, f"rs_fx_{i}", "A", "G", "0/1" if i % 3 else "0/0") for i in range(1, 260)],
            ]
            vcf = write_synth_vcf37(d / "female_demo.vcf", sample_id="DEMO_XX", rows=rows)
            out = d / "out_xx"
            rc = ga.main([
                "-i", str(vcf), "--no-imputed", "--no-labs",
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
            self.assertEqual(by_id["PGS003460"]["sex_specific"], "XY")
            self.assertEqual(by_id["PGS001866"]["sex_specific"], "XX")

            html_en = (out / "raport.html").read_text(encoding="utf-8")
            self.assertIn("Women&#x27;s Health &amp; Gynecology", html_en)
            self.assertIn("Adenomyosis shares estrogen", html_en)
            self.assertIn("XY-specific", html_en)       # Prostate cancer tagged on XX genome
            self.assertNotIn("XX-specific", html_en)    # Female traits NOT tagged as opposite-sex on XX genome

            # Also verify --topic naiste_reproduktiivtervis includes cross-tagged F5 Leiden with estrogen warning
            out_pan = d / "out_pan"
            rc2 = ga.main([
                "-i", str(vcf), "--no-imputed", "--no-labs",
                "--out-dir", str(out_pan), "--lang", "et",
                "panels", "--topic", "naiste_reproduktiivtervis",
            ])
            self.assertEqual(rc2, 0)
            pan = json.loads((out_pan / "paneelid_tulemused.json").read_text(encoding="utf-8"))
            found_rs = {m["rsid"]: m for m in pan["markers"] if m["source"] != "PUUDU"}
            self.assertIn("rs3820282", found_rs)
            self.assertIn("rs145598156", found_rs)
            self.assertIn("rs6025", found_rs)
            self.assertIn("östrogeenpille", found_rs["rs6025"]["interp_text"])


class TestNeuroAndOcean(unittest.TestCase):
    NEURO_OCEAN_SNPS = [
        # (chrom, pos37, pos38, rsid, ref, alt, gt)
        # Build anchors
        ("1", 11856378, 11796321, "rs1801133", "G", "A", "0/1"),
        ("2", 136608646, 135851076, "rs4988235", "G", "A", "1/1"),
        # Newly added Neurodegeneration panel markers
        ("21", 33039603, 31667290, "rs80265967", "A", "C", "0/1"),    # SOD1 D90A
        ("9", 27543281, 27543283, "rs3849942", "T", "C", "0/1"),      # C9orf72 founder haplotype tag
        ("17", 44081064, 46003698, "rs8070723", "A", "G", "0/1"),     # MAPT H1/H2
        ("7", 12283787, 12244161, "rs1990622", "A", "G", "1/1"),      # TMEM106B
        ("1", 155206167, 155236376, "rs2230288", "C", "T", "0/1"),    # GBA1 E326K (also in LBD_GWAS5)
        ("19", 17752689, 17641880, "rs12608932", "A", "C", "0/1"),    # UNC13A
        ("20", 4680251, 4699605, "rs1799990", "A", "G", "0/1"),       # PRNP M129V
        ("2", 127892810, 127135234, "rs6733839", "C", "T", "0/1"),    # BIN1 (also in LBD_GWAS5)
        # Cross-tagged Neurodegeneration markers (already in paneelid.json)
        ("19", 45411941, 44908684, "rs429358", "T", "C", "0/0"),      # APOE e4
        ("19", 45412079, 44908822, "rs7412", "C", "T", "0/1"),        # APOE e2
        ("6", 41129252, 41161514, "rs75932628", "C", "T", "0/0"),     # TREM2
        ("12", 40734202, 40340400, "rs34637584", "G", "A", "0/0"),    # LRRK2
        # Extra Neuro PGS loci (PGS001827, PGS001831, ALS_GWAS15)
        ("1", 5902427, 5842367, "rs9729215", "A", "G", "0/1"),        # PGS001827 Dementia
        ("1", 14635852, 14309357, "rs946481", "A", "C", "1/1"),       # PGS001827 Dementia
        ("1", 32715641, 32250040, "rs10914539", "G", "T", "0/1"),     # PGS001831 MS
        ("1", 46024701, 45559029, "rs534534", "G", "A", "1/1"),       # PGS001831 MS
        ("3", 39508968, 39467477, "rs631312", "A", "G", "0/1"),       # ALS_GWAS15
        ("4", 170583157, 169662006, "rs62333164", "G", "A", "0/1"),   # ALS_GWAS15
        # Newly added Big Five (OCEAN) panel + PGS markers
        ("11", 66610645, 66843174, "rs7570", "G", "C", "0/1"),        # OCEAN O (C11orf80)
        ("6", 135928772, 135607634, "rs117890891", "T", "G", "0/1"),  # OCEAN O (AHI1)
        ("8", 81443461, 80531226, "rs78446248", "G", "A", "0/1"),     # OCEAN C (ZNF704)
        ("7", 114297180, 114657125, "rs936145", "G", "A", "1/1"),     # OCEAN C (FOXP2)
        ("12", 108618630, 108224853, "rs3764002", "C", "T", "0/1"),   # OCEAN E (WSCD2)
        ("5", 93347836, 94012131, "rs34322452", "A", "G", "1/1"),     # OCEAN E (FAM172A)
        ("10", 56661362, 54901602, "rs6481128", "G", "A", "0/1"),     # OCEAN E (PCDH15)
        ("7", 114210814, 114570759, "rs17137124", "T", "C", "0/1"),   # OCEAN A (FOXP2)
        ("8", 10700266, 10842756, "rs7833945", "T", "G", "1/1"),      # OCEAN A (8p23.1)
        ("17", 43776741, 45699375, "rs76761706", "T", "C", "0/1"),    # OCEAN N (CRHR1)
        ("7", 2078981, 2039346, "rs56226325", "C", "T", "0/1"),       # OCEAN N (MAD1L1)
        ("1", 37170940, 36705339, "rs629167", "A", "G", "0/1"),       # PGS002561 N
        ("1", 37197319, 36731718, "rs4653218", "C", "T", "1/1"),      # PGS002561 N
        # Cross-tagged OCEAN temperament markers
        ("22", 19951271, 19963748, "rs4680", "G", "A", "0/1"),        # COMT
        ("11", 27679916, 27658369, "rs6265", "C", "T", "0/1"),        # BDNF
        ("3", 8804371, 8762685, "rs53576", "A", "G", "0/1"),          # OXTR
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
                "-i", str(v37), "--no-imputed", "--no-labs",
                "--out-dir", str(out_neuro), "--lang", "et",
                "panels", "--topic", "neurodegeneratsioon",
            ])
            self.assertEqual(rc_n, 0)
            pan_n = json.loads((out_neuro / "paneelid_tulemused.json").read_text(encoding="utf-8"))
            found_n = {m["rsid"]: m for m in pan_n["markers"] if m["source"] != "PUUDU"}
            # Newly added markers
            for rs in ("rs80265967", "rs3849942", "rs8070723", "rs1990622", "rs2230288", "rs12608932", "rs1799990"):
                self.assertIn(rs, found_n, f"Missing new neuro marker {rs}")
            # Cross-tagged existing markers (APOE, TREM2, LRRK2)
            for rs in ("rs429358", "rs7412", "rs75932628", "rs34637584"):
                self.assertIn(rs, found_n, f"Missing cross-tagged neuro marker {rs}")
            self.assertIn("GGGGCC", found_n["rs3849942"]["interp_text"])
            self.assertIn("SOD1 D90A", found_n["rs80265967"]["interp_text"])

            out_ocean = d / "out_ocean"
            rc_o = ga.main([
                "-i", str(v37), "--no-imputed", "--no-labs",
                "--out-dir", str(out_ocean), "--lang", "en",
                "panels", "--topic", "isiksusejooned_ocean",
            ])
            self.assertEqual(rc_o, 0)
            pan_o = json.loads((out_ocean / "paneelid_tulemused.json").read_text(encoding="utf-8"))
            found_o = {m["rsid"]: m for m in pan_o["markers"] if m["source"] != "PUUDU"}
            for rs in ("rs7570", "rs936145", "rs3764002", "rs6481128", "rs17137124", "rs76761706", "rs56226325"):
                self.assertIn(rs, found_o, f"Missing new OCEAN marker {rs}")
            for rs in ("rs4680", "rs6265", "rs53576"):
                self.assertIn(rs, found_o, f"Missing cross-tagged OCEAN marker {rs}")

    def test_neuro_and_ocean_pgs_grch37_grch38_and_svg_report(self):
        ids_csv = "PGS001827,PGS001831,ALS_GWAS15,LBD_GWAS5,OCEAN_O_GWAS,OCEAN_C_GWAS,OCEAN_E_GWAS,OCEAN_A_GWAS,PGS002561"
        target_ids = ids_csv.split(",")
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            v37, v38 = self._write_dual_build_vcfs(d)

            out_37_et = d / "out_37_et"
            rc1 = ga.main([
                "-i", str(v37), "--no-imputed", "--no-labs",
                "--out-dir", str(out_37_et), "--lang", "et",
                "all", "--offline", "--ids", ids_csv,
            ])
            self.assertEqual(rc1, 0)

            out_38_en = d / "out_38_en"
            rc2 = ga.main([
                "-i", str(v38), "--no-imputed", "--no-labs",
                "--out-dir", str(out_38_en), "--lang", "en",
                "all", "--offline", "--ids", ids_csv,
            ])
            self.assertEqual(rc2, 0)

            pgs37 = {m["pgs_id"]: m for m in json.loads((out_37_et / "pgs_tulemused.json").read_text(encoding="utf-8"))["models"]}
            pgs38 = {m["pgs_id"]: m for m in json.loads((out_38_en / "pgs_tulemused.json").read_text(encoding="utf-8"))["models"]}
            for pid in target_ids:
                self.assertIn(pid, pgs37)
                self.assertIn(pid, pgs38)
                self.assertGreaterEqual(pgs37[pid]["matched_snps"], 2, f"{pid} matched <2 in GRCh37")
                self.assertEqual(pgs37[pid]["matched_snps"], pgs38[pid]["matched_snps"], f"{pid} GRCh37/38 matched mismatch")
                self.assertAlmostEqual(pgs37[pid]["stats_est"]["pct"], pgs38[pid]["stats_est"]["pct"], places=1, msg=f"{pid} GRCh37/38 pct mismatch")
            for pid, tr in (("OCEAN_O_GWAS", "O"), ("OCEAN_C_GWAS", "C"), ("OCEAN_E_GWAS", "E"), ("OCEAN_A_GWAS", "A"), ("PGS002561", "N")):
                self.assertEqual(pgs37[pid]["polarity"], "neutral")
                self.assertEqual(pgs37[pid]["ocean_trait"], tr)

            # Verify ET report HTML & Markdown have inline SVG OCEAN profile + scientific caveats
            html_et = (out_37_et / "raport.html").read_text(encoding="utf-8")
            self.assertIn('id="ocean-profile"', html_et)
            self.assertIn('<svg class="ocean-svg" viewBox="0 0 520 324"', html_et)
            self.assertIn("<polygon", html_et)
            self.assertIn("Big Five (OCEAN) polügeenne isiksuseprofiil", html_et)
            self.assertIn("h²_SNP", html_et)
            self.assertIn("EI OLE psühholoogiline diagnoos", html_et)
            self.assertIn("C9orf72", html_et)
            self.assertIn("HTT", html_et)
            self.assertIn("kordusekspansioone", html_et)
            md_et = (out_37_et / "pgs_kokkuvote.md").read_text(encoding="utf-8")
            self.assertIn("kordusekspansioone", md_et)
            self.assertIn("h²_SNP", md_et)

            # Verify EN report HTML & Markdown have inline SVG OCEAN profile + translated region splits + caveats
            html_en = (out_38_en / "raport.html").read_text(encoding="utf-8")
            self.assertIn('id="ocean-profile"', html_en)
            self.assertIn('<svg class="ocean-svg" viewBox="0 0 520 324"', html_en)
            self.assertIn("<polygon", html_en)
            self.assertIn("Big Five (OCEAN) Polygenic Personality Profile", html_en)
            self.assertIn("Neurology &amp; Neurodegeneration", html_en)
            self.assertIn("Personality Traits (Big Five / OCEAN)", html_en)
            self.assertIn("APOE region (chr19)", html_en)
            self.assertIn("MHC (HLA-DRB1*15:01 region)", html_en)
            self.assertNotIn("APOE regioon", html_en)
            self.assertIn("h²_SNP", html_en)
            self.assertIn("NOT a psychological diagnosis", html_en)
            self.assertIn("CANNOT measure repeat expansions", html_en)
            self.assertIn("C9orf72", html_en)
            self.assertIn("HTT", html_en)
            md_en = (out_38_en / "pgs_kokkuvote.md").read_text(encoding="utf-8")
            self.assertIn("APOE region (chr19)", md_en)
            self.assertIn("MHC (HLA-DRB1*15:01 region)", md_en)
            self.assertIn("CANNOT measure repeat expansions", md_en)
            self.assertIn("NOT a psychological diagnosis", md_en)

    def test_grch38_af_fallback_parity_when_rsid_missing(self):
        # Regression check: GRCh37-lifted PGS files with blank hm_rsID must still resolve af_cache.json via pos37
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
            self.assertGreaterEqual(pct, min_w2, f"{pid} GRCh38 AF cache w2 coverage dropped to {pct:.2f}%")


class TestRepositoryDataIntegrity(unittest.TestCase):
    def test_panels_pgs_and_references_present(self):
        panels = json.loads((REPO_ROOT / "paneelid.json").read_text(encoding="utf-8"))
        self.assertEqual(panels["total_unique_markers"], 700)
        self.assertEqual(len(panels["markers"]), 700)
        self.assertEqual(len({m["rsid"] for m in panels["markers"]}), 700)
        self.assertEqual(len(panels["topics"]), 17)
        for req_topic in ("naiste_reproduktiivtervis", "neurodegeneratsioon", "isiksusejooned_ocean"):
            self.assertIn(req_topic, panels["topics"])
            self.assertIn(req_topic, af.TOPIC_LABELS["et"])
            self.assertIn(req_topic, af.TOPIC_LABELS["en"])

        pgs_cfg = json.loads((REPO_ROOT / "pgs_mudelid.json").read_text(encoding="utf-8"))
        self.assertEqual(len(pgs_cfg["models"]), 48)
        ocean_traits = set()
        for m in pgs_cfg["models"]:
            pid = m["pgs_id"]
            self.assertTrue((REPO_ROOT / "pgs_cache" / f"{pid}_hmPOS_GRCh37.txt.gz").exists(), f"Missing GRCh37 cache for {pid}")
            self.assertTrue((REPO_ROOT / "pgs_cache" / f"{pid}_hmPOS_GRCh38.txt.gz").exists(), f"Missing GRCh38 cache for {pid}")
            if m.get("ocean_trait"):
                self.assertEqual(m["polarity"], "neutral")
                ocean_traits.add(m["ocean_trait"])
        self.assertEqual(ocean_traits, {"O", "C", "E", "A", "N"})

        for req_ref in (
            "clinvar_path_grch37.tsv.gz",
            "clinvar_path_grch38.tsv.gz",
            "pt17_tree.xml.gz",
            "pt17_weights.txt.gz",
            "rCRS_NC_012920.1.fasta",
            "yleaf_isogg_positions_hg19.txt.gz",
            "yleaf_isogg_tree.json.gz",
        ):
            self.assertTrue((REPO_ROOT / "viited" / req_ref).exists(), f"Missing reference {req_ref}")


if __name__ == "__main__":
    unittest.main()
