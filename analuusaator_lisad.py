#!/usr/bin/env python3
"""Laiendusmoodulid ühtsele genoomianalüsaatorile (0 välissõltuvust):
  1. CPIC farmakogeneetika mootor + prinditav 1-leheline ravimikaart (pgx)
  2. Võrguvaba ClinVar täisgenoomi + ACMG SF v3.2 patogeensuse sõel + NCBI uuendaja (clinvar)
  3. Kahe genoomi võrdlus, KING sugulusaste ja pärandumise simulaator (compare)
  4. Laborianalüüside (vereanaluusid.json) hindaja + SVG ajatrendid (labs)
  5. Täiustatud võrguvaba HTML raport (raport.html)
  6. Kohalik käsureavaba brauseriliides 127.0.0.1 (ui)
"""
from __future__ import annotations

import datetime as dt
import gzip
import html
import json
import math
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
import webbrowser
from collections import defaultdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable, Optional

from analuusaator_formaadid import (
    ALERT_EN,
    LAB_NAMES_EN,
    PGX_DRUGS_EN,
    REL_EN,
    SEX_EN,
    STATUS_EN,
    ZYG_EN,
    fmt_num,
    fmt_pct,
    iter_dna_variants,
    pgs_direction_hint,
    sex_context_badge,
    tr_pgs_group,
    tr_pgs_label,
    tr_pgx_diplotype,
    tr_pgx_markers,
    tr_pgx_phenotype,
    tr_region_split,
    tr_topic,
)

BASES = {"A", "C", "G", "T"}
COMP_TABLE = str.maketrans("ACGT", "TGCA")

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


def _revcomp(s: str) -> str:
    return s.translate(COMP_TABLE)[::-1]


def _fmt_et(val: Optional[float], dec: int = 1, suffix: str = "") -> str:
    if val is None:
        return "—"
    return f"{val:.{dec}f}".replace(".", ",") + suffix


def _fmt_pct_et(pct: Optional[float]) -> str:
    """Kuvab PGS protsentiili ilma eksitava 0,0% või 100,0% ümarduseta."""
    if pct is None:
        return "—"
    if pct >= 99.95:
        return ">99,9%"
    if pct <= 0.05:
        return "<0,1%"
    return f"{pct:.1f}".replace(".", ",") + "%"


# ---------------------------------------------------------------------------
# 1. CPIC FARMAKOGENEETIKA MOOTOR + PRINDITAV RAVIMIKAART (pgx)
# ---------------------------------------------------------------------------


def _count_allele(marker_map: dict[str, dict], rsid: str, target_allele: str) -> tuple[Optional[int], str, str]:
    """Tagastab (sihtalleeli koopiate arv, genotüübi string, allikas)."""
    m = marker_map.get(rsid)
    if not m or m.get("source") == "PUUDU" or not m.get("alleles") or m["alleles"] == "—":
        return None, "—", "PUUDU"
    alleles = [a.upper() for a in m["alleles"].split("/") if a in BASES]
    if not alleles:
        return None, m["alleles"], m["source"]
    t = target_allele.upper()
    return sum(1 for a in alleles if a == t), m["alleles"], m["source"]


def evaluate_pgx_cpic(
    panel_markers_res: list[dict],
    mt_pathogenic_calls: Optional[dict[str, list[dict]]] = None,
    sample_id: str = "PROOV",
) -> dict[str, Any]:
    """Arvutab 13 peamise CPIC farmakogeneetika geeni täht-alleelid, fenotüübi ja ravimijuhised."""
    mm = {m["rsid"]: m for m in panel_markers_res}
    genes_out: list[dict[str, Any]] = []

    # 1. CYP2C19 (*2 rs4244285 A, *3 rs4986893 A, *17 rs12248560 T)
    c2, g2, s2 = _count_allele(mm, "rs4244285", "A")
    c3, g3, _ = _count_allele(mm, "rs4986893", "A")
    c17, g17, _ = _count_allele(mm, "rs12248560", "T")
    if c2 is not None or c17 is not None:
        lof = (c2 or 0) + (c3 or 0)
        inc = c17 or 0
        if lof >= 2:
            dip, phen, lvl = "*2/*2" if (c2 or 0) == 2 else "*2/*3", "Aeglane metaboliseerija (PM)", "PUNANE"
            et = "VÄLDI klopidogreeli (kasuta prasugreeli/tikagreloori). Omeprasool/pantoprasool ja SSRI-d (tsitalopraam/estsitalopraam/sertraliin): vähenda algannust 50% või vali alternatiiv."
            en = "AVOID clopidogrel (use prasugrel/ticagrelor). Reduce PPI & SSRI (citalopram/escitalopram/sertraline) dose by 50% or use alternative."
        elif lof == 1 and inc >= 1:
            dip, phen, lvl = "*2/*17", "Vahepealne metaboliseerija (IM)", "PUNANE"
            et = "VÄLDI klopidogreeli (vähenenud toime). PPI ja SSRI-de korral jälgi ravivastust; vorikonasooli puhul kaalu alternatiivi."
            en = "AVOID clopidogrel (reduced activation). Monitor PPI/SSRI response; consider alternative to voriconazole."
        elif lof == 1:
            dip, phen, lvl = "*1/*2" if (c2 or 0) == 1 else "*1/*3", "Vahepealne metaboliseerija (IM)", "PUNANE"
            et = "VÄLDI klopidogreeli (vähenenud trombotsüütide pärssimine — eelista prasugreeli/tikagreloori). PPI-d toimivad tugevamalt; SSRI-d (estsitalopraam/sertraliin) võivad vajada väiksemat annust."
            en = "AVOID clopidogrel (use prasugrel/ticagrelor). Standard/lower PPI dose often sufficient; monitor SSRI side effects."
        elif inc >= 2:
            dip, phen, lvl = "*17/*17", "Ülikiire metaboliseerija (UM)", "KOLLANE"
            et = "PPI-d (omeprasool/pantoprasool) ja osa SSRI-dest lagunevad kiiresti — võib vajada suuremat annust või rabeprasooli/alternatiivi."
            en = "Rapid clearance of PPIs & some SSRIs — consider higher PPI dose or alternative."
        elif inc == 1:
            dip, phen, lvl = "*1/*17", "Kiire metaboliseerija (RM)", "KOLLANE"
            et = "Kergelt kiirendatud PPI/SSRI lagundamine; klopidogreel toimib tavapäraselt."
            en = "Slightly increased PPI/SSRI metabolism; standard clopidogrel."
        else:
            dip, phen, lvl = "*1/*1", "Normaalne metaboliseerija (NM)", "ROHELINE"
            et = "Tavaline CYP2C19 aktiivsus — klopidogreel, PPI-d ja SSRI-d tavaannustes."
            en = "Normal CYP2C19 activity — standard dosing."
        genes_out.append({
            "gene": "CYP2C19", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Klopidogreel, omeprasool/PPI, tsitalopraam/estsitalopraam/sertraliin, vorikonasool",
            "advice_et": et, "advice_en": en,
            "markers": f"rs4244285={g2} ({s2}), rs4986893={g3}, rs12248560={g17}",
        })

    # 2. SLCO1B1 (*5/*15 rs4149056 C)
    cs, gs, ss = _count_allele(mm, "rs4149056", "C")
    if cs is not None:
        if cs == 2:
            dip, phen, lvl = "*5/*5 (C/C)", "Madal funktsioon (kõrge statiinirisk)", "PUNANE"
            et = "VÄLDI simvastatiini! Ka atorvastatiinil kõrgem lihasvalude risk — eelistatud madala annusega rosuvastatiin, fluvastatiin või pravastatiin."
            en = "AVOID simvastatin. High statin myopathy risk — prefer low-dose rosuvastatin/pravastatin/fluvastatin."
        elif cs == 1:
            dip, phen, lvl = "*1/*5 (T/C)", "Vähenenud funktsioon (mõõdukas risk)", "KOLLANE"
            et = "VÄLDI simvastatiini (>20 mg) ja suuri atorvastatiini algannuseid — eelistatud rosuvastatiin või pravastatiin."
            en = "AVOID simvastatin (>20 mg). Prefer rosuvastatin or pravastatin; start moderate dose."
        else:
            dip, phen, lvl = "*1/*1 (T/T)", "Normaalne statiinitransport", "ROHELINE"
            et = "Statiinide lihastoksilisuse geneetiline baasrisk ei ole tõusnud — tavaannused."
            en = "Normal SLCO1B1 function — standard statin dosing."
        genes_out.append({
            "gene": "SLCO1B1", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Simvastatiin, atorvastatiin, rosuvastatiin, pravastatiin",
            "advice_et": et, "advice_en": en, "markers": f"rs4149056={gs} ({ss})",
        })

    # 3. CYP2C9 (*2 rs1799853 T, *3 rs1057910 C) + 4. VKORC1 (rs9923231 T)
    c9_2, g9_2, s9_2 = _count_allele(mm, "rs1799853", "T")
    c9_3, g9_3, s9_3 = _count_allele(mm, "rs1057910", "C")
    if c9_2 is not None or c9_3 is not None:
        as_score = 2.0 - 0.5 * (c9_2 or 0) - 1.0 * (c9_3 or 0)
        alleles = ["*2"] * (c9_2 or 0) + ["*3"] * (c9_3 or 0)
        while len(alleles) < 2:
            alleles.insert(0, "*1")
        dip = "/".join(alleles[:2])
        if as_score <= 0.5:
            phen, lvl = "Aeglane metaboliseerija (PM)", "PUNANE"
            et = "VÄLDI või vähenda oluliselt MSPVA-de (ibuprofeen, meloksikaam, tselekoksiib, piroksikaam) ja varfariini annust — veritsus- ja maorisk!"
            en = "Poor CYP2C9 metabolizer — avoid/sharply reduce NSAIDs (ibuprofen/celecoxib/meloxicam) & warfarin."
        elif as_score < 2.0:
            phen, lvl = "Vahepealne metaboliseerija (IM)", "KOLLANE"
            et = "Alusta varfariini ja pikema poolestusajaga MSPVA-dega (meloksikaam, tselekoksiib, ibuprofeen) madalamast annusest."
            en = "Intermediate CYP2C9 — start warfarin and sensitive NSAIDs at lower dose."
        else:
            phen, lvl = "Normaalne metaboliseerija (NM)", "ROHELINE"
            et = "Tavaline CYP2C9 lagundamine — MSPVA-d tavaannustes."
            en = "Normal CYP2C9 — standard NSAID/warfarin metabolism."
        genes_out.append({
            "gene": "CYP2C9", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Varfariin, ibuprofeen, tselekoksiib, meloksikaam, flurbiprofeen",
            "advice_et": et, "advice_en": en, "markers": f"rs1799853={g9_2} ({s9_2}), rs1057910={g9_3} ({s9_3})",
        })

    cvk, gvk, svk = _count_allele(mm, "rs9923231", "T")
    if cvk is not None:
        if cvk == 2:
            dip, phen, lvl = "A/A (T/T)", "Kõrge varfariinitundlikkus", "PUNANE"
            et = "Varfariini alustamisel on vaja tavapärasest oluliselt madalamat algannust (sageli 30–50% väiksem) ja tihedat INR kontrolli."
            en = "High warfarin sensitivity — substantially lower starting dose required."
        elif cvk == 1:
            dip, phen, lvl = "G/A (C/T)", "Mõõdukas varfariinitundlikkus", "KOLLANE"
            et = "Varfariini korral võib piisata keskmisest veidi väiksemast annusest."
            en = "Moderate warfarin sensitivity — slightly lower dose often needed."
        else:
            dip, phen, lvl = "G/G (C/C)", "Tavaline varfariinitundlikkus", "ROHELINE"
            et = "Tavaline VKORC1 tundlikkus."
            en = "Normal VKORC1 sensitivity."
        genes_out.append({
            "gene": "VKORC1", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Varfariin (K-vitamiini antagonistid)",
            "advice_et": et, "advice_en": en, "markers": f"rs9923231={gvk} ({svk})",
        })

    # 5. CYP2D6 (*4 rs3892097 T, *10 rs1065852 A, *41 rs28371725 T)
    cd4, gd4, sd4 = _count_allele(mm, "rs3892097", "T")
    cd41, gd41, _ = _count_allele(mm, "rs28371725", "T")
    cd10, gd10, _ = _count_allele(mm, "rs1065852", "A")
    if cd4 is not None or cd41 is not None:
        lof = cd4 or 0
        dec_n = (cd41 or 0) + max(0, (cd10 or 0) - lof)
        if lof >= 2:
            dip, phen, lvl = "*4/*4", "Aeglane metaboliseerija (PM)", "PUNANE"
            et = "VÄLDI kodeiini ja tramadooli (ei muundu aktiivseks valuvaigistiks!). Tritsüklilised antidepressandid/tamoksifeen: vali alternatiiv. (NB: kiip ei tuvasta *5 deletsiooni/duplikatsioone.)"
            en = "AVOID codeine and tramadol (no analgesic activation). Consider alternatives to TCAs/tamoxifen."
        elif lof == 1 or dec_n >= 2:
            dip = "*1/*4" if lof == 1 else "*10/*41"
            phen, lvl = "Vahepealne/vähenenud aktiivsus (IM)", "KOLLANE"
            et = "Kodeiin ja tramadool võivad mõjuda nõrgemalt; jälgi antidepressantide annust. (NB: täpseks CYP2D6 koopiaarvuks on vaja kliinilist CNV-testi.)"
            en = "Reduced CYP2D6 activity — monitor codeine/tramadol efficacy. (Chip does not detect CNV/*5 deletions.)"
        else:
            dip, phen, lvl = "*1/*1 (testitud SNP-id puhtad)", "Normaalne* (ilma CNV kontrollita)", "ROHELINE"
            et = "Peamised funktsioonikao SNP-id (*4, *41) puuduvad. (Märkus: harvaesinevaid geenideletsioone/*5 ja duplikatsioone kiip ei näe.)"
            en = "No *4/*41 variants detected (note: copy-number variants not assayed on array)."
        genes_out.append({
            "gene": "CYP2D6", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Kodeiin, tramadool, tritsüklilised antidepressandid, tamoksifeen, ondansetroon",
            "advice_et": et, "advice_en": en, "markers": f"rs3892097={gd4} ({sd4}), rs28371725={gd41}, rs1065852={gd10}",
        })

    # 6. DPYD (*2A rs3918290 T, c.2846A>T rs67376798 A, HapB3 rs56038477 T)
    dp1, gdp1, sdp1 = _count_allele(mm, "rs3918290", "T")
    dp2, gdp2, _ = _count_allele(mm, "rs67376798", "A")
    dp3, gdp3, _ = _count_allele(mm, "rs56038477", "T")
    if any(x is not None for x in (dp1, dp2, dp3)):
        tot_dp = (dp1 or 0) + (dp2 or 0) + (dp3 or 0)
        if tot_dp >= 1:
            dip, phen, lvl = "DPYD riskivariandi kandja", "Vähenenud/puuduv DPD aktiivsus", "PUNANE"
            et = "ELUOHTLIK TOKSIILISUSE RISK 5-fluorouratsiili (5-FU) ja kapetsitabiiniga! Enne onkoloogilist ravi kohustuslik annuse vähendamine ≥50% või alternatiiv."
            en = "SEVERE TOXICITY RISK with 5-FU / capecitabine! Mandatory ≥50% dose reduction or alternative."
        else:
            dip, phen, lvl = "Normaalne (peamised riskialleelid puuduvad)", "Normaalne metaboliseerija", "ROHELINE"
            et = "Testitud peamised DPYD riskialleelid (*2A, c.2846A>T, HapB3) puuduvad."
            en = "Major DPYD risk alleles absent."
        genes_out.append({
            "gene": "DPYD", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "5-fluorouratsiil (5-FU), kapetsitabiin",
            "advice_et": et, "advice_en": en, "markers": f"rs3918290={gdp1} ({sdp1}), rs67376798={gdp2}, rs56038477={gdp3}",
        })

    # 7. TPMT & NUDT15 (tiopuriinid)
    tp1, gtp1, stp1 = _count_allele(mm, "rs1142345", "C")
    tp2, gtp2, _ = _count_allele(mm, "rs1800460", "T")
    nu1, gnu1, _ = _count_allele(mm, "rs116855232", "T")
    if any(x is not None for x in (tp1, tp2, nu1)):
        bad = (tp1 or 0) + (tp2 or 0) + (nu1 or 0)
        if bad >= 1:
            dip, phen, lvl = "Riskivariandi kandja", "Vähenenud tiopuriini lagundamine", "PUNANE"
            et = "Asatiopriini ja merkaptopuriini korral tugev luuüdi pärssimise risk — alusta vähendatud annusega (30–70% tavaannusest)!"
            en = "Thiopurine myelosuppression risk — reduce azathioprine/mercaptopurine starting dose."
        else:
            dip, phen, lvl = "*1/*1 (testitud puhtad)", "Normaalne metaboliseerija", "ROHELINE"
            et = "Peamised TPMT (*3B/*3C) ja NUDT15 (*3) riskivariandid puuduvad."
            en = "No major TPMT/NUDT15 risk variants detected."
        genes_out.append({
            "gene": "TPMT / NUDT15", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Asatiopriin, merkaptopuriin, tioguaniin",
            "advice_et": et, "advice_en": en, "markers": f"rs1142345={gtp1} ({stp1}), rs1800460={gtp2}, rs116855232={gnu1}",
        })

    # 8. UGT1A1 (*80/*28 tag rs887829 T)
    cu, gu, su = _count_allele(mm, "rs887829", "T")
    if cu is not None:
        if cu == 2:
            dip, phen, lvl = "*28/*28 tag (T/T)", "Aeglane metaboliseerija (Gilbert)", "KOLLANE"
            et = "Irinotekaani puhul vähenda algannust (neutropeenia risk); atasanaviir põhjustab sageli ohutut kollasust (eelista alternatiivi). Healoomuliselt kõrgem baasbilirubiin on ootuspärane."
            en = "Reduced irinotecan dose; avoid atazanavir due to jaundice risk (benign Gilbert hyperbilirubinemia)."
        elif cu == 1:
            dip, phen, lvl = "*1/*28 tag (C/T)", "Vahepealne metaboliseerija", "ROHELINE"
            et = "Enamik ravimeid tavaannustes; kerge bilirubiinitõus paastul on ohutu."
            en = "Standard dosing for most drugs."
        else:
            dip, phen, lvl = "*1/*1 (C/C)", "Normaalne metaboliseerija", "ROHELINE"
            et = "Tavaline UGT1A1 glükuroniseerimine."
            en = "Normal UGT1A1 activity."
        genes_out.append({
            "gene": "UGT1A1", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Irinotekaan, atasanaviir (ja bilirubiini tase)",
            "advice_et": et, "advice_en": en, "markers": f"rs887829={gu} ({su})",
        })

    # 9. CYP3A5 (rs776746: T = *1 ekspresseerija, C = *3 mitte-ekspresseerija)
    c3a, g3a, s3a = _count_allele(mm, "rs776746", "T")
    if c3a is not None:
        if c3a >= 1:
            dip, phen, lvl = "*1/*1" if c3a == 2 else "*1/*3", "CYP3A5 ekspresseerija", "KOLLANE"
            et = "Takroliimuse (elundisiirdamine) korral on vaja 1,5–2× suuremat algannust, sest ravim laguneb kiiremini."
            en = "CYP3A5 expresser — increase tacrolimus starting dose 1.5–2×."
        else:
            dip, phen, lvl = "*3/*3 (C/C)", "Mitte-ekspresseerija (Euroopa norm)", "ROHELINE"
            et = "Tavaline Euroopa fenotüüp — takroliimus tavaannuses."
            en = "CYP3A5 non-expresser (European default) — standard tacrolimus dose."
        genes_out.append({
            "gene": "CYP3A5", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Takroliimus",
            "advice_et": et, "advice_en": en, "markers": f"rs776746={g3a} ({s3a})",
        })

    # 10. G6PD (rs1050828 T)
    cg6, gg6, sg6 = _count_allele(mm, "rs1050828", "T")
    if cg6 is not None:
        if cg6 >= 1:
            dip, phen, lvl = "Val68Met kandja/hemisügoot", "G6PD puudulikkuse risk", "PUNANE"
            et = "VÄLDI rasburikaasi, primakviini, dapsooni ja suures annuses oksüdeerivaid ravimeid (hemolüütilise aneemia risk)."
            en = "G6PD deficiency variant — avoid rasburicase, primaquine, dapsone."
        else:
            dip, phen, lvl = "Normaalne (Val68Met puudub)", "Normaalne G6PD", "ROHELINE"
            et = "Testitud G6PD A- variant puudub."
            en = "No G6PD Val68Met variant detected."
        genes_out.append({
            "gene": "G6PD", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Rasburikaas, primakviin, dapsoon",
            "advice_et": et, "advice_en": en, "markers": f"rs1050828={gg6} ({sg6})",
        })

    # 11. HLA ülitundlikkuse tag-id (*57:01 rs2395029 G, *58:01 rs9263726 A)
    ch57, gh57, sh57 = _count_allele(mm, "rs2395029", "G")
    ch58, gh58, sh58 = _count_allele(mm, "rs9263726", "A")
    if ch57 is not None or ch58 is not None:
        if (ch57 or 0) >= 1 or (ch58 or 0) >= 1:
            which = []
            if (ch57 or 0) >= 1:
                which.append("HLA-B*57:01 (VÄLDI abakaviiri!)")
            if (ch58 or 0) >= 1:
                which.append("HLA-B*58:01 (VÄLDI allopurinooli — SJS/TEN nahareaktsiooni risk!)")
            dip, phen, lvl = ", ".join(which), "Kõrge ülitundlikkuse risk", "PUNANE"
            et = "Tõsine ravimi ülitundlikkuse risk: " + "; ".join(which)
            en = "Severe hypersensitivity risk: " + "; ".join(which)
        else:
            dip, phen, lvl = "Negatiivne (*57:01 ja *58:01)", "Tavarisk", "ROHELINE"
            et = "Abakaviiri ja allopurinooli peamised HLA ülitundlikkuse tag-markerid puuduvad."
            en = "Negative for HLA-B*57:01 and HLA-B*58:01 tag SNPs."
        genes_out.append({
            "gene": "HLA-B*57:01 / *58:01", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Abakaviir, allopurinool (podagraravim)",
            "advice_et": et, "advice_en": en, "markers": f"rs2395029={gh57} ({sh57}), rs9263726={gh58}",
        })

    # 12. MT-RNR1 (m.1555 / m.1494 aminoglükosiid-kurtus)
    if mt_pathogenic_calls is not None:
        h1555 = mt_pathogenic_calls.get("1555", [])
        h1494 = mt_pathogenic_calls.get("1494", [])
        if h1555 or h1494:
            bad_mt = any(x.get("is_nonref") for x in (h1555 + h1494))
            if bad_mt:
                dip, phen, lvl = "MT-RNR1 riskivariant leitud", "Ülitundlikkus aminoglükosiididele", "PUNANE"
                et = "VÄLDI aminoglükosiid-antibiootikume (gentamütsiin, streptomütsiin, tobramütsiin) — püsiva kuulmiskao risk!"
                en = "AVOID aminoglycosides (gentamicin, streptomycin) — high ototoxicity risk!"
            else:
                dip, phen, lvl = "Normaalne (m.1555/m.1494 puhtad)", "Normaalne risk", "ROHELINE"
                et = "Aminoglükosiididest tingitud mitokondriaalse kurtuse mutatsioonid puuduvad."
                en = "Normal MT-RNR1 (m.1555/m.1494 wild-type)."
            genes_out.append({
                "gene": "MT-RNR1", "diplotype": dip, "phenotype": phen, "alert": lvl,
                "drugs": "Gentamütsiin, streptomütsiin, amikatsiin (aminoglükosiidid)",
                "advice_et": et, "advice_en": en, "markers": f"m.1555={len(h1555)} sondi, m.1494={len(h1494)} sondi",
            })

    # Sorteeri: PUNANE enne KOLLANE enne ROHELINE
    order = {"PUNANE": 0, "KOLLANE": 1, "ROHELINE": 2}
    genes_out.sort(key=lambda x: (order.get(x["alert"], 9), x["gene"]))
    return {
        "sample_id": sample_id,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "red_count": sum(1 for g in genes_out if g["alert"] == "PUNANE"),
        "yellow_count": sum(1 for g in genes_out if g["alert"] == "KOLLANE"),
        "green_count": sum(1 for g in genes_out if g["alert"] == "ROHELINE"),
        "genes": genes_out,
    }


def render_pgx_markdown(pgx_res: dict[str, Any], lang: str = "et") -> str:
    en = (lang == "en")
    lines = [
        f"# {'Pharmacogenomic Medication Card (CPIC)' if en else 'Farmakogeneetiline ravimikaart (CPIC)'} — {pgx_res['sample_id']}",
        "",
        (
            f"Generated: `{pgx_res['generated_at']}` | Red alerts: **{pgx_res['red_count']}** | Yellow: **{pgx_res['yellow_count']}** | Normal: **{pgx_res['green_count']}**"
            if en else
            f"Genereeritud: `{pgx_res['generated_at']}` | Punaseid hoiatusi: **{pgx_res['red_count']}** | Kollaseid: **{pgx_res['yellow_count']}** | Normis: **{pgx_res['green_count']}**"
        ),
        "",
        (
            "> **Important:** Research-grade summary from personal genotyping/imputation data (not a clinical diagnostic test). Share with a physician or pharmacist before changing prescriptions."
            if en else
            "> **Tähtis:** Tegu on uurimusliku geenikiibi/imputeeringu põhise kokkuvõttega (ei asenda kliinilist laboritesti). Näita arstile või apteekrile enne uue retseptiravimi alustamist."
        ),
        "",
        "| Level | Gene | Diplotype / Phenotype | Affected Drugs | CPIC Guidance (EN) |" if en else "| Tase | Geen | Diplotüüp / fenotüüp | Mõjutatud ravimid | Praktiline juhis (ET) |",
        "|---|---|---|---|---|",
    ]
    for g in pgx_res["genes"]:
        alert = ALERT_EN.get(g["alert"], g["alert"]) if en else g["alert"]
        drugs = PGX_DRUGS_EN.get(g["gene"], g["drugs"]) if en else g["drugs"]
        dip = tr_pgx_diplotype(g["diplotype"], lang)
        phen = tr_pgx_phenotype(g["phenotype"], lang)
        adv = g["advice_en"] if en else g["advice_et"]
        lines.append(f"| **{alert}** | **{g['gene']}** | {dip} — {phen} | {drugs} | {adv} |")
    lines.append("")
    return "\n".join(lines)


def export_pgx_wallet_html(pgx_res: dict[str, Any], out_path: Path, lang: str = "et") -> Path:
    """Genereerib prinditava 1-lehelise kakskeelse (ET/EN) CPIC ravimikaardi HTML-ina."""
    en = (lang == "en")
    rows = []
    for g in pgx_res["genes"]:
        cls = "red" if g["alert"] == "PUNANE" else ("yel" if g["alert"] == "KOLLANE" else "grn")
        alert = ALERT_EN.get(g["alert"], g["alert"]) if en else g["alert"]
        drugs = PGX_DRUGS_EN.get(g["gene"], g["drugs"]) if en else g["drugs"]
        dip = tr_pgx_diplotype(g["diplotype"], lang)
        phen = tr_pgx_phenotype(g["phenotype"], lang)
        mk = tr_pgx_markers(g["markers"], lang)
        main_adv = g["advice_en"] if en else g["advice_et"]
        sub_adv = g["advice_et"] if en else g["advice_en"]
        rows.append(
            f'<tr class="row-{cls}">'
            f'<td><span class="pill pill-{cls}">{html.escape(alert)}</span></td>'
            f'<td><b>{html.escape(g["gene"])}</b><div class="sub">{html.escape(dip)}</div></td>'
            f'<td><b>{html.escape(phen)}</b><div class="sub">{html.escape(mk)}</div></td>'
            f'<td>{html.escape(drugs)}</td>'
            f'<td><div>{html.escape(main_adv)}</div><div class="en">{html.escape(sub_adv)}</div></td>'
            f'</tr>'
        )
    title_t = f"CPIC Medication Card · {pgx_res['sample_id']}" if en else f"CPIC Ravimikaart · {pgx_res['sample_id']}"
    h1_t = f"Pharmacogenomic Wallet Card (CPIC) · {pgx_res['sample_id']}" if en else f"Farmakogeneetiline ravimikaart (CPIC) · {pgx_res['sample_id']}"
    meta_t = (
        f"Generated {pgx_res['generated_at'][:10]} · Red: {pgx_res['red_count']} · Yellow: {pgx_res['yellow_count']} · Normal: {pgx_res['green_count']}"
        if en else
        f"Pharmacogenomic Wallet Card · Genereeritud {pgx_res['generated_at'][:10]} · Punaseid: {pgx_res['red_count']} · Kollaseid: {pgx_res['yellow_count']} · Normis: {pgx_res['green_count']}"
    )
    btn_t = "Print / Save PDF" if en else "Prindi / Salvesta PDF"
    th_row = "<th>Level</th><th>Gene</th><th>Phenotype</th><th>Drugs</th><th>CPIC Guidance (EN / ET)</th>" if en else "<th>Tase</th><th>Geen</th><th>Fenotüüp</th><th>Ravimid</th><th>CPIC soovitus (ET / EN)</th>"
    foot_t = (
        "Note: Derived from personal genotyping/imputation data (GRCh37/38). Confirm high-risk prescribing decisions (e.g., oncology, clopidogrel, warfarin, CYP2D6 CNV) with a clinical laboratory test."
        if en else
        "Märkus: põhineb isiklikul DNA-kiibil ja kohalikul imputeeringul (GRCh37/38). Kõrge riskiga ravimite puhul (nt onkoloogia, klopidogreel, varfariin, CYP2D6 CNV) kinnitada vajadusel kliinilise laboritestiga."
    )
    doc = f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title_t)}</title>
<style>
:root{{--bg:#ffffff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--red:#dc2626;--rbg:#fef2f2;--yel:#b45309;--ybg:#fffbeb;--grn:#15803d;--gbg:#f0fdf4;}}
body{{margin:0;padding:18px;background:var(--bg);color:var(--fg);font:12.5px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}}
.wrap{{max-width:1050px;margin:0 auto}}
.hdr{{display:flex;justify-content:space-between;align-items:flex-end;border-bottom:2px solid #0f172a;padding-bottom:8px;margin-bottom:12px}}
h1{{margin:0;font-size:20px}} .meta{{font-size:11.5px;color:var(--muted)}}
.btn{{padding:6px 12px;border:1px solid #0f172a;background:#0f172a;color:#fff;border-radius:6px;cursor:pointer;font-size:12px}}
table{{width:100%;border-collapse:collapse;font-size:12px}}
th,td{{padding:7px 8px;border:1px solid var(--bdr);text-align:left;vertical-align:top}}
th{{background:#f1f5f9;font-weight:700}}
.row-red{{background:var(--rbg)}} .row-yel{{background:var(--ybg)}}
.pill{{display:inline-block;padding:2px 7px;border-radius:99px;font-weight:700;font-size:10.5px;color:#fff}}
.pill-red{{background:var(--red)}} .pill-yel{{background:var(--yel)}} .pill-grn{{background:var(--grn)}}
.sub{{font-size:10.5px;color:var(--muted);margin-top:2px}}
.en{{font-size:11px;color:var(--muted);font-style:italic;margin-top:3px}}
.foot{{margin-top:10px;font-size:11px;color:var(--muted)}}
@media print{{.no-print{{display:none}} body{{padding:0}} @page{{margin:10mm}}}}
</style></head><body><div class="wrap">
<div class="hdr">
  <div><h1>{html.escape(h1_t)}</h1>
  <div class="meta">{html.escape(meta_t)}</div></div>
  <button class="btn no-print" onclick="window.print()">{btn_t}</button>
</div>
<table><thead><tr>{th_row}</tr></thead>
<tbody>{"".join(rows)}</tbody></table>
<div class="foot">{html.escape(foot_t)}</div>
</div></body></html>"""
    out_path.write_text(doc, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# 2. VÕRGUVABA CLINVAR TÄISGENOOMI + ACMG SF v3.2 SÕEL (clinvar)
# ---------------------------------------------------------------------------


def update_clinvar_index(build: str, ref_dir: Path, norm_chrom_fn: Callable[[Any], str]) -> Path:
    """Laeb NCBI FTP-st alla värske ClinVar VCF.gz ja salvestab kompaktse Pathogenic/drug_response TSV.gz indeksi."""
    ref_dir.mkdir(parents=True, exist_ok=True)
    b_norm = "GRCh38" if str(build).upper() in ("GRCH38", "HG38") else "GRCh37"
    dst = ref_dir / f"clinvar_path_{b_norm.lower()}.tsv.gz"
    url = f"https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_{b_norm}/clinvar.vcf.gz"
    print(f"  [NET] Uuendan ClinVar {b_norm} indeksit NCBI FTP-st -> {dst.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "GenoomiAnaluusaator/2.0"})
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
    open_text_fn: Callable,
    norm_chrom_fn: Callable,
    parse_gt_fn: Callable,
    sample_id: str,
    imp_dir: Optional[Path] = None,
    include_imputed: bool = False,
) -> dict[str, Any]:
    """Skaneerib kogu genoomi kompaktse kohaliku ClinVar indeksi vastu (range REF/ALT vahetuse kaitsega)."""
    b_norm = "GRCh38" if str(build).upper() in ("GRCH38", "HG38") else "GRCh37"
    idx_path = ref_dir / f"clinvar_path_{b_norm.lower()}.tsv.gz"
    if not idx_path.exists():
        return {"status": "indeks_puudu", "build": b_norm, "error": f"Puudub {idx_path}. Käivita: clinvar --update-clinvar"}

    t0 = time.time()
    # 1. Laadi ClinVar sihtpositsioonid mällu: (chrom, pos) -> list of records
    cv_by_pos: dict[tuple[str, int], list[tuple]] = defaultdict(list)
    cv_pos_by_chr: dict[str, set[int]] = defaultdict(set)
    n_idx = 0
    with gzip.open(idx_path, "rt", encoding="utf-8", errors="replace") as gz:
        next(gz, None)
        for line in gz:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 11:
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
                # Tarbijatest (23andMe / MyHeritage / AncestryDNA — edasisuunaline GRCh37 ahel, puudub REF/ALT veerg):
                # Lubame ainult ühe-aluspaari SNP sobivuse ja nõuame, et kõik vaadeldud alleelid kuuluvad {cv_ref, cv_alt} hulka!
                if not is_snp_c or not all(a in BASES for a in obs) or not set(obs).issubset({cv_ref, cv_alt}):
                    continue
                alt_copies = sum(1 for a in obs if a == cv_alt)
                if alt_copies == 0:
                    continue
            else:
                # VCF: range alleelikontroll (kaitseb 64k+ REF/ALT vahetuse ja 1-bp deletsiooni ankrute eest!)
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

    # 2. Skaneeri sisendfail (VCF, 23andMe, AncestryDNA, MyHeritage, .zip/.gz)
    for kind, payload in iter_dna_variants(vcf_path, ref_dir):
        if kind != "VAR":
            continue
        ch, pos, vid, ref_u, alt_u, ginfo = payload
        if pos not in cv_pos_by_chr.get(ch, ()):
            continue
        check_record(ch, pos, vid, ref_u, alt_u, ginfo, "RAW")

    # 3. Valikuline imputeeritud autosoome skaneeriv laiendus (GP >= 0.90)
    if include_imputed and imp_dir is not None and b_norm == "GRCh37":
        for cnum in range(1, 23):
            ch = str(cnum)
            tpos = cv_pos_by_chr.get(ch)
            vcf_gz = imp_dir / f"imputed_chr{ch}.vcf.gz"
            if not tpos or not vcf_gz.exists():
                continue
            with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as gz:
                for line in gz:
                    if line.startswith("#"):
                        continue
                    t1 = line.find("\t")
                    t2 = line.find("\t", t1 + 1)
                    pos = int(line[t1 + 1:t2])
                    if pos not in tpos:
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) < 10:
                        continue
                    ref_u, alt_u = cols[3].upper(), cols[4].upper()
                    ginfo = parse_gt_fn(cols[8], cols[9], ref_u, alt_u)
                    if ginfo["max_gp"] < 0.90:
                        continue
                    check_record(ch, pos, cols[2], ref_u, alt_u, ginfo, "IMP")

    elapsed = round(time.time() - t0, 2)
    return {
        "status": "ok",
        "sample_id": sample_id,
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


# ---------------------------------------------------------------------------
# 3. KAHE GENOOMI VÕRDLUS, SUGULUSASTE JA PÄRANDUMISE SIMULAATOR (compare)
# ---------------------------------------------------------------------------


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


def compare_two_genomes(
    vcf1: Path,
    vcf2: Path,
    panel_markers: list[dict],
    build: str,
    open_text_fn: Callable,
    norm_chrom_fn: Callable,
    parse_gt_fn: Callable,
    align_panel_fn: Callable,
    out_dir: Path,
    ref_dir: Optional[Path] = None,
    lang: str = "et",
) -> dict[str, Any]:
    """Võrdleb kahte genoomi (toetab ka ristvõrdlust nt VCF vs 23andMe/MyHeritage/AncestryDNA)."""
    auto_set = {str(i) for i in range(1, 23)}
    pos_key = "pos38" if build == "GRCh38" else "pos37"
    p_by_rs = {m["rsid"]: idx for idx, m in enumerate(panel_markers)}
    p_by_pos: dict[tuple[str, int], int] = {}
    for idx, m in enumerate(panel_markers):
        pv = m.get(pos_key) or m.get("pos37")
        if pv:
            p_by_pos[(norm_chrom_fn(m["chrom"]), int(pv))] = idx
    rdir = ref_dir or (out_dir.parent / "viited")

    def load_compact(vp: Path) -> tuple[str, dict[tuple[str, int], tuple[str, str]], dict[int, dict]]:
        sid = vp.stem
        auto_gts: dict[tuple[str, int], tuple[str, str]] = {}
        panel_hits: dict[int, dict] = {}
        for kind, payload in iter_dna_variants(vp, rdir):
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
    s1, gt1, ph1 = load_compact(vcf1)
    print("  Loading genome 2..." if lang == "en" else "  Loen 2. genoomi...")
    s2, gt2, ph2 = load_compact(vcf2)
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
        c1 = align_panel_fn(m, ph1[idx]) if idx in ph1 else None
        c2 = align_panel_fn(m, ph2[idx]) if idx in ph2 else None
        if not c1 or not c2:
            continue
        p1 = _normalize_gt_pair(c1["alleles"])
        p2 = _normalize_gt_pair(c2["alleles"])
        same = (c1["alt_count"] == c2["alt_count"])
        ci = m.get("clin_interp")
        row = {
            "rsid": m["rsid"], "gene": m.get("gene", ""), "topic": m["topic"],
            "ref": m["ref"], "alt": m["alt"], "desc": m.get("desc", ""),
            "sample1_alleles": c1["alleles"], "sample1_alt": c1["alt_count"],
            "sample2_alleles": c2["alleles"], "sample2_alt": c2["alt_count"],
            "same": same,
            "priority": ci["priority"] if ci else 3,
            "label_et": ci["label_et"] if ci else m.get("desc", ""),
        }
        if not same:
            diffs.append(row)
        elif ci and c1["alt_count"] >= 1:
            shared_notable.append(row)

        # Mendeli pärandumise kalkulatsioon oluliste kliiniliste markerite ja kandlusgeenide jaoks
        if p1 and p2 and (ci or m["topic"] == "parilikud_kandlusvariandid"):
            ea = ci["ea"] if ci else m["alt"]
            probs = _punnett_probs(p1, p2, ea)
            o_rec = {
                "rsid": m["rsid"], "gene": m.get("gene", ""), "label_et": row["label_et"],
                "ea": ea, "sample1": c1["alleles"], "sample2": c2["alleles"], **probs,
            }
            if ci:
                offspring_table.append(o_rec)
            if m["topic"] == "parilikud_kandlusvariandid" and probs["2_koopiat_pct"] > 0:
                recessive_alerts.append(o_rec)

    diffs.sort(key=lambda x: (x["priority"], x["topic"], x["gene"]))
    offspring_table.sort(key=lambda x: (-x["2_koopiat_pct"], -x["1_koopia_pct"], x["gene"]))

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
        "top_differences": diffs[:120],
        "shared_notable": shared_notable[:60],
        "offspring_probabilities": offspring_table,
    }

    (out_dir / "vordlus_tulemused.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    _write_compare_md_and_html(res, out_dir, lang=lang)
    return res


def _write_compare_md_and_html(res: dict[str, Any], out_dir: Path, lang: str = "et") -> None:
    en = (lang == "en")
    k = res["kinship"]
    s1, s2 = res["sample1"], res["sample2"]
    rel_lbl = REL_EN.get(k["relationship_et"], k["relationship_et"]) if en else k["relationship_et"]
    md = [
        f"# {'Two-Genome Comparison' if en else 'Kahe genoomi võrdlus'}: {s1} vs {s2}",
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
            f"- **Shared recessive carrier pair alerts:** {len(res['recessive_pair_alerts'])}"
            if en else
            f"- **Ühiseid retsessiivse kandluse hoiatusi (kui partnerid):** {len(res['recessive_pair_alerts'])}"
        ),
        "",
        "## Key Clinical Marker Differences" if en else "## Peamised erinevused kliinilistes markerites",
        "",
        f"| {'Gene' if en else 'Geen'} | rsID | {s1} | {s2} | {'Description' if en else 'Selgitus'} |",
        "|---|---|---|---|---|",
    ]
    for r in res["top_differences"][:45]:
        desc = r["desc"] if en else r["label_et"]
        md.append(f"| **{r['gene']}** | `{r['rsid']}` | **{r['sample1_alleles']}** | **{r['sample2_alleles']}** | {desc[:85]} |")
    md += [
        "",
        "## Mendelian Offspring Inheritance Probabilities" if en else "## Pärandumise tõenäosused (Mendeli simulaator)",
        "",
        f"| {'Gene' if en else 'Geen'} | {'Marker' if en else 'Marker'} | {s1} | {s2} | {'0 copies' if en else '0 koopiat'} | {'1 copy' if en else '1 koopia'} | {'2 copies' if en else '2 koopiat'} |",
        "|---|---|---|---|---:|---:|---:|",
    ]
    for o in res["offspring_probabilities"][:40]:
        md.append(
            f"| **{o['gene']}** | {o['label_et'][:45]} (`{o['ea']}`) | {o['sample1']} | {o['sample2']} | "
            f"{o['0_koopiat_pct']:.0f}% | {o['1_koopia_pct']:.0f}% | **{o['2_koopiat_pct']:.0f}%** |"
        )
    (out_dir / "vordlus_kokkuvote.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    diff_rows = "".join(
        f"<tr><td><b>{html.escape(r['gene'])}</b></td><td><code>{html.escape(r['rsid'])}</code></td>"
        f"<td><b>{html.escape(r['sample1_alleles'])}</b></td><td><b>{html.escape(r['sample2_alleles'])}</b></td>"
        f"<td>{html.escape(r['desc'] if en else r['label_et'])}</td></tr>"
        for r in res["top_differences"][:80]
    )
    off_rows = "".join(
        f"<tr><td><b>{html.escape(o['gene'])}</b></td><td>{html.escape(o['label_et'])} (<code>{html.escape(o['ea'])}</code>)</td>"
        f"<td>{html.escape(o['sample1'])}</td><td>{html.escape(o['sample2'])}</td>"
        f"<td>{o['0_koopiat_pct']:.0f}%</td><td>{o['1_koopia_pct']:.0f}%</td><td><b>{o['2_koopiat_pct']:.0f}%</b></td></tr>"
        for o in res["offspring_probabilities"][:50]
    )
    doc = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><title>{'Genome Comparison' if en else 'Genoomide võrdlus'}: {html.escape(s1)} vs {html.escape(s2)}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--tag:#e2e8f0;}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--tag:#334155;}}}}
body{{margin:0;padding:24px;background:var(--bg);color:var(--fg);font:14px/1.5 system-ui,sans-serif}}
.wrap{{max-width:1180px;margin:0 auto}} .cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;margin:16px 0}}
.card{{background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:14px}}
.k{{font-size:12px;color:var(--muted);text-transform:uppercase}} .v{{font-size:19px;font-weight:700;margin:4px 0}}
table{{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--bdr);font-size:13px;margin-bottom:20px}}
th,td{{padding:7px 9px;border-bottom:1px solid var(--bdr);text-align:left}} th{{background:var(--tag)}}
</style></head><body><div class="wrap">
<h1>{'Two-Genome Comparison' if en else 'Kahe genoomi võrdlus'}: {html.escape(s1)} vs {html.escape(s2)}</h1>
<div class="cards">
  <div class="card"><div class="k">{'Kinship (KING)' if en else 'Sugulusaste (KING)'}</div><div class="v">{html.escape(rel_lbl)}</div><div class="k">φ = {k['king_kinship_phi']:+.4f} · IBS0 = {k['ibs0_pct']}% · {'shared' if en else 'ühiseid'} {k['shared_autosomal_snps']:,}</div></div>
  <div class="card"><div class="k">{'Panel Marker Differences' if en else 'Paneelimarkerite erinevused'}</div><div class="v">{res['panel_diff_count']} / {res['panel_compared_count']}</div><div class="k">{'Different genotypes among compared markers' if en else 'Erinevaid genotüüpe võrreldud markerites'}</div></div>
  <div class="card"><div class="k">{'Shared Carrier Alerts' if en else 'Ühised kandlushoiatused'}</div><div class="v">{len(res['recessive_pair_alerts'])}</div><div class="k">{'Recessive 25% homozygosity pairs' if en else 'Retsessiivse 25% homosügootsuse riskiga paare'}</div></div>
</div>
<h2>{'Key Differences' if en else 'Peamised erinevused'} ({html.escape(s1)} vs {html.escape(s2)})</h2>
<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>rsID</th><th>{html.escape(s1)}</th><th>{html.escape(s2)}</th><th>{'Description' if en else 'Selgitus'}</th></tr></thead><tbody>{diff_rows}</tbody></table>
<h2>{'Offspring Inheritance Simulator (Mendelian)' if en else 'Pärandumise simulaator (Mendeli tõenäosused)'}</h2>
<table><thead><tr><th>{'Gene' if en else 'Geen'}</th><th>{'Trait (effect allele)' if en else 'Tunnus (efektialleel)'}</th><th>{html.escape(s1)}</th><th>{html.escape(s2)}</th><th>{'0 copies' if en else '0 koopiat'}</th><th>{'1 copy' if en else '1 koopia'}</th><th>{'2 copies' if en else '2 koopiat'}</th></tr></thead><tbody>{off_rows}</tbody></table>
</div></body></html>"""
    (out_dir / "vordlus_raport.html").write_text(doc, encoding="utf-8")


# ---------------------------------------------------------------------------
# 4. LABORIANALÜÜSIDE HINDAJA + SVG TRENDIGRAAFIKUD
# ---------------------------------------------------------------------------


def evaluate_labs(labs_path: Optional[Path]) -> Optional[dict[str, Any]]:
    if not labs_path or not labs_path.exists():
        return None
    raw = json.loads(labs_path.read_text(encoding="utf-8"))
    entries = sorted(raw.get("entries", []), key=lambda x: x.get("date", ""))
    if not entries:
        return None
    history: dict[str, list[tuple[str, float]]] = defaultdict(list)
    latest_map: dict[str, dict] = {}
    for e in entries:
        d = e.get("date", "")
        for t in e.get("tests", []):
            code = t["code"]
            val = float(t["value"])
            history[code].append((d, val))
            rmin, rmax = t.get("ref_min"), t.get("ref_max")
            status = "normis"
            if rmax is not None and val > float(rmax):
                status = "kõrgenenud"
            elif rmin is not None and val < float(rmin):
                status = "madal"
            latest_map[code] = {**t, "date": d, "lab": e.get("lab", ""), "status": status, "history": history[code]}
    return {
        "sample_id": raw.get("sample_id", "PROOV"),
        "dates": [e.get("date", "") for e in entries],
        "latest_date": entries[-1].get("date", ""),
        "tests": list(latest_map.values()),
    }


def _svg_sparkline(points: list[tuple[str, float]], rmin: Optional[float], rmax: Optional[float]) -> str:
    if len(points) < 2:
        return ""
    vals = [v for _, v in points]
    lo, hi = min(vals), max(vals)
    if lo == hi:
        lo -= 1.0
        hi += 1.0
    w, h = 110, 28
    coords = []
    for i, (_, v) in enumerate(points):
        x = 4 + (w - 8) * (i / (len(points) - 1))
        y = h - 4 - (h - 8) * ((v - lo) / (hi - lo))
        coords.append(f"{x:.1f},{y:.1f}")
    return (
        f'<svg width="{w}" height="{h}" viewBox="0 0 {w} {h}" style="vertical-align:middle">'
        f'<polyline fill="none" stroke="var(--pri)" stroke-width="2" points="{" ".join(coords)}"/>'
        f'</svg>'
    )


def _render_ocean_profile_html(pgs_models: list[dict[str, Any]], lang: str = "et") -> str:
    """Genereerib puhta inline-SVG Big Five (OCEAN) isiksuseprofiili (radar + spektriribad, 0 JS-teeki)."""
    en = (lang == "en")
    fallback_map = {
        "OCEAN_O_GWAS": "O",
        "OCEAN_C_GWAS": "C",
        "OCEAN_E_GWAS": "E",
        "OCEAN_A_GWAS": "A",
        "PGS002561": "N",
    }
    by_trait: dict[str, dict[str, Any]] = {}
    for m in pgs_models:
        tr = m.get("ocean_trait") or fallback_map.get(m.get("pgs_id", ""))
        if tr in ("O", "C", "E", "A", "N"):
            by_trait[tr] = m
    if not by_trait:
        return ""

    meta = (
        ("O", "Openness (O)" if en else "Avatus (O)", "Openness to Experience (O)" if en else "Avatus kogemustele (O)",
         "Practical / conventional" if en else "Praktiline / konventsionaalne",
         "Curious / creative" if en else "Uudishimulik / loov"),
        ("C", "Conscientiousness (C)" if en else "Kohusetundlikkus (C)", "Conscientiousness (C)" if en else "Kohusetundlikkus (C)",
         "Flexible / spontaneous" if en else "Paindlik / spontaanne",
         "Structured / disciplined" if en else "Süsteemne / sihikindel"),
        ("E", "Extraversion (E)" if en else "Ekstravertsus (E)", "Extraversion (E)" if en else "Ekstravertsus (E)",
         "Reserved / quiet" if en else "Introvertsem / rahulik",
         "Outgoing / energetic" if en else "Ekstravertsem / seltskondlik"),
        ("A", "Agreeableness (A)" if en else "Sõbralikkus (A)", "Agreeableness (A)" if en else "Sõbralikkus ja koostöö (A)",
         "Direct / analytical" if en else "Otsekohene / kriitiline",
         "Trusting / cooperative" if en else "Usaldav / koostööaldis"),
        ("N", "Neuroticism (N)" if en else "Neurootilisus (N)", "Neuroticism / Sensitivity (N)" if en else "Neurootilisus / tundlikkus (N)",
         "Calm / resilient" if en else "Rahulik / stabiilne",
         "Sensitive / reactive" if en else "Tundlik / stressireaktiivne"),
    )

    # Pure SVG 5-axis pentagon radar chart (dark/light theme aware via CSS vars, padded to avoid text clipping)
    cx, cy, r_max = 260.0, 164.0, 86.0
    angles = [math.radians(-90.0 + 72.0 * i) for i in range(5)]

    def pt(radius: float, ang: float) -> tuple[float, float]:
        return cx + radius * math.cos(ang), cy + radius * math.sin(ang)

    grid_parts = []
    for ring_pct in (25, 50, 75, 100):
        rr = r_max * (ring_pct / 100.0)
        pts_s = " ".join(f"{pt(rr, a)[0]:.1f},{pt(rr, a)[1]:.1f}" for a in angles)
        dash = ' stroke-dasharray="4,3"' if ring_pct == 50 else ""
        sw = "1.4" if ring_pct == 50 else "1"
        op = "0.85" if ring_pct == 50 else "0.55"
        grid_parts.append(f'<polygon points="{pts_s}" fill="none" stroke="var(--bdr)" stroke-width="{sw}" opacity="{op}"{dash}/>')
    grid_parts.append(f'<text x="{cx + 4:.1f}" y="{cy - r_max * 0.50 - 3:.1f}" font-size="9.5" fill="var(--muted)">50%</text>')

    spoke_parts = []
    label_parts = []
    poly_pts = []
    dot_parts = []
    for idx, (code, short_lbl, _, _, _) in enumerate(meta):
        ang = angles[idx]
        ox, oy = pt(r_max, ang)
        spoke_parts.append(f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{ox:.1f}" y2="{oy:.1f}" stroke="var(--bdr)" stroke-width="1" opacity="0.65"/>')
        m = by_trait.get(code)
        if m is not None:
            pct = float((m.get("stats_est") or {}).get("pct", 50.0))
            pr = r_max * (max(8.0, min(98.0, pct)) / 100.0)
            dx, dy = pt(pr, ang)
            poly_pts.append(f"{dx:.1f},{dy:.1f}")
            dot_parts.append(f'<circle cx="{dx:.1f}" cy="{dy:.1f}" r="4.5" fill="var(--pri)" stroke="var(--card)" stroke-width="1.8"/>')
            val_txt = fmt_pct(pct, lang)
        else:
            dx, dy = pt(r_max * 0.50, ang)
            poly_pts.append(f"{dx:.1f},{dy:.1f}")
            val_txt = "—"

        lx, ly = pt(r_max + 18.0, ang)
        anchor = "middle"
        if math.cos(ang) > 0.25:
            anchor = "start"
            lx -= 2.0
        elif math.cos(ang) < -0.25:
            anchor = "end"
            lx += 2.0
        if idx == 0:
            ly -= 4.0
        elif idx in (2, 3):
            ly += 8.0
        label_parts.append(
            f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" font-size="11" font-weight="700" fill="var(--fg)">{html.escape(short_lbl)}</text>'
            f'<text x="{lx:.1f}" y="{ly + 13.0:.1f}" text-anchor="{anchor}" font-size="10.5" fill="var(--pri)" font-weight="600">{html.escape(val_txt)}</text>'
        )

    radar_aria = "Big Five OCEAN polygenic percentile radar chart" if en else "Big Five OCEAN polügeensete protsentiilide radardiagramm"
    svg_radar = (
        f'<svg class="ocean-svg" viewBox="0 0 520 324" role="img" aria-label="{html.escape(radar_aria)}">'
        f'{"".join(grid_parts)}{"".join(spoke_parts)}'
        f'<polygon points="{" ".join(poly_pts)}" fill="var(--pri)" fill-opacity="0.22" stroke="var(--pri)" stroke-width="2.4" stroke-linejoin="round"/>'
        f'{"".join(dot_parts)}{"".join(label_parts)}'
        f'</svg>'
    )

    # 5-axis diverging spectrum bars (centered at 50% population median)
    bar_rows = []
    for code, _, full_lbl, low_lbl, high_lbl in meta:
        m = by_trait.get(code)
        if m is None:
            continue
        est = m["stats_est"]
        pct = float(est["pct"])
        z = float(est["z"])
        left_pos = min(pct, 50.0)
        seg_w = max(abs(pct - 50.0), 1.5)
        dot_left = max(2.0, min(98.0, pct))
        bar_rows.append(
            f'<div class="ocean-row">'
            f'<div class="ocean-row-top">'
            f'<span><b>{html.escape(full_lbl)}</b> <code class="muted">{html.escape(m["pgs_id"])}</code></span>'
            f'<span><b>{fmt_pct(pct, lang)}</b> <span class="muted">(Z={z:+.2f} · {est["n"]}/{m["total_snps"]} SNP)</span></span>'
            f'</div>'
            f'<div class="ocean-track">'
            f'<div class="ocean-mid"></div>'
            f'<div class="ocean-fill" style="left:{left_pos:.1f}%;width:{seg_w:.1f}%"></div>'
            f'<div class="ocean-dot" style="left:{dot_left:.1f}%"></div>'
            f'</div>'
            f'<div class="ocean-poles"><span>← {html.escape(low_lbl)}</span><span>50%</span><span>{html.escape(high_lbl)} →</span></div>'
            f'</div>'
        )

    title_t = "Big Five (OCEAN) Polygenic Personality Profile" if en else "Big Five (OCEAN) polügeenne isiksuseprofiil"
    sub_t = (
        "Neutral EST-calibrated population percentiles relative to the 50% median (higher/lower is neither good nor bad)."
        if en else
        "Neutraalsed gnomAD EST rahvastikuprotsentiilid 50% mediaani suhtes (kõrgem või madalam ei ole parem ega halvem)."
    )
    disc_t = (
        "Scientific note: Big Five (OCEAN) polygenic indices derive from large population GWAS studies (Gupta et al. 2024, Lo et al. 2017, Weissbrod et al. 2022) and reflect only modest statistical tendencies (SNP heritability h²_SNP ≈ 5–15%, out-of-sample PGS R² ≈ 1–3%). They are NOT a psychological diagnosis, personality test, or destiny — environment, upbringing, and life experiences shape the vast majority of personality."
        if en else
        "Teaduslik märkus: Big Five (OCEAN) polügeensed indeksid põhinevad rahvastiku-GWAS uuringutel (Gupta jt 2024, Lo jt 2017, Weissbrod jt 2022) ja peegeldavad vaid tagasihoidlikku statistilist eelsoodumust (SNP-päritavus h²_SNP ≈ 5–15%, polügeenne seletusvõime R² ≈ 1–3%). Need on neutraalsed populatsiooninihked ega ole psühholoogiline diagnoos, isiksusetest ega ettemääratus — keskkond, kasvatus ja elukogemus kujundavad lõviosa isiksusest."
    )
    return (
        f'<div class="ocean-card" id="ocean-profile">'
        f'<div class="ocean-hdr"><h3>{html.escape(title_t)}</h3><div class="s">{html.escape(sub_t)}</div></div>'
        f'<div class="ocean-grid">'
        f'<div class="ocean-radar-wrap">{svg_radar}</div>'
        f'<div class="ocean-bars">{"".join(bar_rows)}</div>'
        f'</div>'
        f'<div class="callout-note">{html.escape(disc_t)}</div>'
        f'</div>'
    )


# ---------------------------------------------------------------------------
# 5. TÄIUSTATUD VÕRGUVABA HTML RAPORT (raport.html)
# ---------------------------------------------------------------------------


def export_full_html_report(out_dir: Path, topic_labels: dict[str, str], labs_path: Optional[Path] = None, lang: str = "et") -> Path:
    en = (lang == "en")
    def load_if(name: str):
        p = out_dir / name
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    qc = load_if("qc_ja_roh.json")
    panels = load_if("paneelid_tulemused.json")
    pgs = load_if("pgs_tulemused.json")
    pgx = load_if("pgx_tulemused.json")
    cv = load_if("clinvar_soel.json")
    rare = load_if("haruldased_ja_mt_chrx.json")
    anc = load_if("paritolu_kokkuvote.json")
    labs = evaluate_labs(labs_path)

    sample_id = (qc or panels or pgs or pgx or cv or rare or anc or {}).get("sample_id", "PROOV")
    build_lbl = (qc or panels or pgs or cv or {}).get("build", "GRCh37")
    gen_time = dt.datetime.now().strftime("%Y-%m-%d %H:%M" if en else "%d.%m.%Y %H:%M")

    # Kokkuvõtte kaardid
    cards = []
    if qc:
        f_s = fmt_num(qc["roh_strict_0het"]["f_roh_1_5mb_pct"], 2, "%", lang)
        f_t = fmt_num(qc["roh_tolerant_1het_per_100"]["f_roh_1_5mb_pct"], 2, "%", lang)
        sp_list = qc["sparse_chromosomes"]
        if len(sp_list) > 6:
            sp = f"{len(sp_list)} chroms" if en else f"{len(sp_list)} kromosoomi"
        else:
            sp = ", ".join(f"chr{c}" for c in sp_list) or ("none" if en else "puuduvad")
        sex_s = SEX_EN.get(qc["inferred_sex"], qc["inferred_sex"]) if en else qc["inferred_sex"]
        cards.append(
            f'<div class="card"><div class="k">{"Genome &amp; QC" if en else "Genoom &amp; QC"} ({html.escape(build_lbl)})</div>'
            f'<div class="v">{qc["total_variants"]:,} {"variants" if en else "varianti"}</div>'
            f'<div class="s">{"Sex" if en else "Sugu"}: {html.escape(sex_s)} · F_ROH: {f_s} (tol. {f_t}) · {"Sparse" if en else "Hõre"}: {html.escape(sp)}</div></div>'
        )
    if pgx:
        cards.append(
            f'<div class="card"><div class="k">{"CPIC Medication Card" if en else "CPIC Ravimikaart"}</div>'
            f'<div class="v">{pgx["red_count"]} {"red" if en else "punast"} · {pgx["yellow_count"]} {"yellow" if en else "kollast"}</div>'
            f'<div class="s">{len(pgx["genes"])} {"PGx genes evaluated" if en else "ravimigeeni hinnatud"} · <a href="./pgx_ravimikaart.html">{"Open printable card →" if en else "Ava prinditav kaart →"}</a></div></div>'
        )
    if cv and cv.get("status") == "ok":
        cards.append(
            f'<div class="card"><div class="k">ClinVar &amp; ACMG SF v3.2</div>'
            f'<div class="v">{cv["acmg_sf_v32_count"]} ACMG · {cv["pathogenic_other_count"]} {"other P/LP" if en else "muud P/LP"}</div>'
            f'<div class="s">{"Screened against" if en else "Skaneeritud"} {cv["index_variants"]:,} {"variants" if en else "variandi vastu"} ({cv["elapsed_s"]} s, offline)</div></div>'
        )
    if anc:
        yh = (anc.get("ydna") or {}).get("haplogroup") or "—"
        mh = (anc.get("mtdna") or {}).get("haplogroup") or "—"
        cards.append(
            f'<div class="card"><div class="k">{"Ancestry" if en else "Päritolu"} (ISOGG / PhyloTree 17)</div>'
            f'<div class="v">Y: {html.escape(str(yh))} · mtDNA: {html.escape(str(mh))}</div>'
            f'<div class="s">{"mtDNA score" if en else "mtDNA skoor"}: {fmt_num((anc.get("mtdna") or {}).get("score"), 3, "", lang)} · Y-DNA: {(anc.get("ydna") or {}).get("path_derived_total", 0)} SNP</div></div>'
        )

    # Kliinilised tippleiud (Highlights)
    hl_html = ""
    if panels and panels.get("highlights"):
        hrows = []
        for h in panels["highlights"][:24]:
            st = h.get("interp_status", "info")
            st_lbl = STATUS_EN.get(st, st) if en else st
            bcls = "b-red" if st == "kõrge" else ("b-yel" if st == "tähelepanu" else ("b-grn" if st == "soodne" else "b-neu"))
            hl_title = h["desc"] if en else h["interp_label"]
            hl_sub = f"{h['interp_label']} — {h['interp_text']}" if not en else f"Zygosity: {ZYG_EN.get(h['zygosity'], h['zygosity'])} (ref/alt: {h['ref']}/{h['alt']})"
            hrows.append(
                f'<tr><td><span class="badge {bcls}">{html.escape(st_lbl)}</span></td>'
                f'<td><b>{html.escape(h["gene"])}</b> <code>{html.escape(h["rsid"])}</code></td>'
                f'<td><b>{html.escape(h["alleles"])}</b></td>'
                f'<td><b>{html.escape(hl_title)}</b><div class="s">{html.escape(hl_sub)}</div></td></tr>'
            )
        hl_html = (
            f'<section><h2>{"Key Clinical Highlights (Automated Interpretation)" if en else "Kõige olulisemad kliinilised leiud (automaatne tõlgendus)"}</h2>'
            f'<table><thead><tr><th>{"Status" if en else "Olek"}</th><th>{"Gene / rsID" if en else "Geen / rsID"}</th><th>{"Genotype" if en else "Genotüüp"}</th><th>{"Interpretation" if en else "Tõlgendus"}</th></tr></thead>'
            f'<tbody>{"".join(hrows)}</tbody></table></section>'
        )

    # CPIC PGx kokkuvõte
    pgx_html = ""
    if pgx and pgx.get("genes"):
        prows = []
        for g in pgx["genes"]:
            bcls = "b-red" if g["alert"] == "PUNANE" else ("b-yel" if g["alert"] == "KOLLANE" else "b-grn")
            al = ALERT_EN.get(g["alert"], g["alert"]) if en else g["alert"]
            dr = PGX_DRUGS_EN.get(g["gene"], g["drugs"]) if en else g["drugs"]
            dip = tr_pgx_diplotype(g["diplotype"], lang)
            phen = tr_pgx_phenotype(g["phenotype"], lang)
            adv = g["advice_en"] if en else g["advice_et"]
            prows.append(
                f'<tr><td><span class="badge {bcls}">{html.escape(al)}</span></td>'
                f'<td><b>{html.escape(g["gene"])}</b><div class="s">{html.escape(dip)}</div></td>'
                f'<td>{html.escape(phen)}</td><td>{html.escape(dr)}</td><td>{html.escape(adv)}</td></tr>'
            )
        pgx_html = (
            f'<section><h2>{"Pharmacogenetics (CPIC)" if en else "Ravimid (CPIC farmakogeneetika)"} · <a href="./pgx_ravimikaart.html">{"Printable 1-page wallet card →" if en else "Prinditav 1-lk ravimikaart →"}</a></h2>'
            f'<table><thead><tr><th>{"Level" if en else "Tase"}</th><th>{"Gene" if en else "Geen"}</th><th>{"Phenotype" if en else "Fenotüüp"}</th><th>{"Drugs" if en else "Ravimid"}</th><th>{"Guidance" if en else "Soovitus"}</th></tr></thead>'
            f'<tbody>{"".join(prows)}</tbody></table></section>'
        )

    # Laboritulemused + geeniseosed
    labs_html = ""
    if labs and labs.get("tests"):
        lrows = []
        for t in labs["tests"]:
            st = t["status"]
            st_lbl = STATUS_EN.get(st, st) if en else st
            bcls = "b-red" if st == "kõrgenenud" else ("b-yel" if st == "madal" else "b-grn")
            ref_s = ""
            if t.get("ref_min") is not None and t.get("ref_max") is not None:
                ref_s = f"{t['ref_min']}–{t['ref_max']}"
            elif t.get("ref_max") is not None:
                ref_s = f"≤ {t['ref_max']}"
            elif t.get("ref_min") is not None:
                ref_s = f"≥ {t['ref_min']}"
            spark = _svg_sparkline(t["history"], t.get("ref_min"), t.get("ref_max"))
            genes_s = ", ".join(t.get("genes", []))
            tname = LAB_NAMES_EN.get(t["code"], t["name"]) if en else t["name"]
            lrows.append(
                f'<tr><td><span class="badge {bcls}">{html.escape(st_lbl)}</span></td>'
                f'<td><b>{html.escape(tname)}</b></td>'
                f'<td><b>{fmt_num(t["value"], 2 if t["value"] < 10 else 1, "", lang)}</b> {html.escape(t["unit"])} {spark}</td>'
                f'<td>{html.escape(ref_s)}</td><td><code>{html.escape(genes_s)}</code></td></tr>'
            )
        labs_html = (
            f'<section id="labs"><h2>{"Laboratory Results &amp; Gene Links" if en else "Laborianalüüsid ja geeniseosed"} ({"latest" if en else "viimane"}: {html.escape(labs["latest_date"])}, {"dates" if en else "mõõtmisi"}: {len(labs["dates"])})</h2>'
            f'<table><thead><tr><th>{"Status" if en else "Olek"}</th><th>{"Marker" if en else "Näitaja"}</th><th>{"Value" if en else "Tulemus"}</th><th>{"Ref" if en else "Norm"}</th><th>{"Linked Genes" if en else "Seotud geenid"}</th></tr></thead>'
            f'<tbody>{"".join(lrows)}</tbody></table></section>'
        )

    # PGS sektsioon (grupeeritud 8 elundkonna/kategooria järgi + sooteadlik XX/XY märgis + Big Five SVG)
    pgs_html = ""
    if pgs and pgs.get("models"):
        inferred_sex = (qc or {}).get("inferred_sex")
        rows_h = []
        last_grp = None
        for m in pgs["models"]:
            grp_raw = m.get("group", "Muu")
            grp = tr_pgs_group(grp_raw, lang)
            if grp != last_grp:
                rows_h.append(f'<tr class="grp-row"><td colspan="5"><b>{html.escape(grp)}</b></td></tr>')
                if grp_raw in ("Neuroloogia ja neurodegeneratsioon", "Neuroloogia ja uni"):
                    n_note = (
                        "Note: SNP arrays and standard short-read VCFs CANNOT measure repeat expansions (e.g., C9orf72 GGGGCC in ALS/FTD or HTT CAG in Huntington's disease); rs3849942 tags the Northern European founder haplotype only. The offline ClinVar screen checks coding variants across major monogenic genes (APP, PSEN1, PSEN2, MAPT, GRN, SOD1, LRRK2, GBA1, PRNP, TARDBP, FUS)."
                        if en else
                        "Märkus: SNP-kiibid ja standardsed lühilugemiga VCF-id EI SUUDA mõõta kordusekspansioone (nt C9orf72 GGGGCC ALS/FTD-s või HTT CAG Huntingtoni tõves); rs3849942 tähistab vaid Põhja-Euroopa rajajahaplotüüpi. Võrguvaba ClinVar sõel kontrollib kodeerivaid variante peamistes monogeensetes geenides (APP, PSEN1, PSEN2, MAPT, GRN, SOD1, LRRK2, GBA1, PRNP, TARDBP, FUS)."
                    )
                    rows_h.append(f'<tr><td colspan="5" class="s">{n_note}</td></tr>')
                elif grp_raw == "Naiste tervis ja günekoloogia":
                    w_note = (
                        "Note: Adenomyosis shares estrogen &amp; uterine pathways with endometriosis and fibroids (WNT4/CDC42, ESR1/SYNE1, GREB1, FSHB, TP53 — see the Women's Health panel), but no standalone PGS exists yet; diagnosis is clinical (ultrasound/MRI). PCOS uses Day et al. 2018 14-SNP European GWAS weights; Estonian/Finnish CHEK2 variants are evaluated in the panel."
                        if en else
                        "Märkus: Adenomüoos jagab osaliselt östrogeeni- ja emakakoe geene endometrioosi ja emakamüoomiga (WNT4/CDC42, ESR1/SYNE1, GREB1, FSHB, TP53 — vt paneeli naiste_reproduktiivtervis), kuid eraldi PGS-mudel veel puudub; diagnoos on kliiniline (UH/MRT). PMOS-i indeks põhineb Day jt 2018 14-SNP Euroopa GWAS-il; Eesti/Soome CHEK2 variandid on eraldi paneelis."
                    )
                    rows_h.append(f'<tr><td colspan="5" class="s">{w_note}</td></tr>')
                elif grp_raw == "Isiksusejooned (Big Five / OCEAN)":
                    o_note = (
                        "Note: Neutral population-level polygenic tendencies (h²_SNP ≈ 5–15%, PGS R² ≈ 1–3%). Small statistical shifts only — NOT a psychological diagnosis or destiny (see the Big Five visual profile below)."
                        if en else
                        "Märkus: Neutraalsed rahvastikupõhised polügeensed kalduvused (h²_SNP ≈ 5–15%, PGS R² ≈ 1–3%). Väike statistiline nihe — EI OLE psühholoogiline diagnoos ega ettemääratus (vt Big Five visuaalprofiili allpool)."
                    )
                    rows_h.append(f'<tr><td colspan="5" class="s">{o_note}</td></tr>')
                last_grp = grp
            est, nfe = m["stats_est"], m["stats_nfe"]
            pct, pol = est["pct"], m.get("polarity", "neutral")
            sp = m.get("region_split")
            is_mhc_ld = bool(sp and ("MHC" in sp.get("name", "") or "HLA" in sp.get("name", "")))
            s_badge, s_tip = sex_context_badge(m.get("sex_specific"), inferred_sex, lang)
            if s_badge:
                bar_col = "#64748b"
            elif pol == "risk":
                bar_col = "var(--err)" if pct >= 80 else ("var(--warn)" if pct >= 60 else "var(--ok)")
            elif pol == "good":
                bar_col = "var(--err)" if pct <= 20 else ("var(--warn)" if pct <= 40 else "var(--ok)")
            else:
                bar_col = "var(--pri)"
            sp_line = ""
            ld_badge = ""
            if sp:
                out_lbl = "Rest of genome" if en else "Muu genoom"
                sp_name = tr_region_split(sp["name"], lang)
                sp_line = (
                    f'<div class="s">{html.escape(sp_name)}: <b>{fmt_pct(sp["in_region_est"]["pct"], lang)}</b> ({sp["in_region_count"]} SNP) · '
                    f'{out_lbl}: <b>{fmt_pct(sp["outside_region_est"]["pct"], lang)}</b> ({sp["outside_region_count"]} SNP)</div>'
                )
                if is_mhc_ld and abs(est["z"]) >= 2.0:
                    tip = "Dense HLA/MHC linkage block (LD) inflation — interpret non-MHC score primarily" if en else "Tiheda HLA/MHC aheldusploki (LD) mõju — hinda eeskätt muu genoomi skoori"
                    ld_badge = f' <span class="badge b-neu" title="{tip}">HLA/LD</span>'
            sex_html = f' <span class="badge b-neu" title="{html.escape(s_tip)}">{html.escape(s_badge)}</span>' if s_badge else ""
            hint_txt = pgs_direction_hint(m["pgs_id"], pol, lang)
            hint_line = f'<div class="s">{html.escape(hint_txt)}</div>' if hint_txt else ""
            mlbl = tr_pgs_label(m, lang)
            rows_h.append(
                f'<tr><td><code>{html.escape(m["pgs_id"])}</code></td>'
                f'<td><b>{html.escape(mlbl)}</b>{ld_badge}{sex_html}{hint_line}{sp_line}</td>'
                f'<td>{est["n"]}/{m["total_snps"]} <span class="muted">({fmt_num(m["w2_coverage_pct"], 1, "%", lang)})</span></td>'
                f'<td style="min-width:175px"><div class="bar-wrap"><div class="bar" style="width:{min(max(pct,2),100)}%;background:{bar_col}"></div></div>'
                f'<b>{fmt_pct(pct, lang)}</b> <span class="muted">(Z={est["z"]:+.2f})</span></td>'
                f'<td>{fmt_pct(nfe["pct"], lang)} <span class="muted">({nfe["z"]:+.2f})</span></td></tr>'
            )
        ocean_html = _render_ocean_profile_html(pgs["models"], lang=lang)
        pgs_legend = (
            "How to read percentiles: for diseases, higher % = higher genetic risk (green = lower, red = higher); for protective biomarkers (HDL, omega-3, vitamin D), higher % = higher level; for neutral traits (blue bar, e.g. menopause age, chronotype, BMI, Big Five), the sub-label explains the ↑/↓ scale direction."
            if en else
            "Kuidas protsentiili lugeda: haigustel tähendab suurem % kõrgemat geneetilist riski (roheline = madalam, punane = kõrgem); kasulikel näitajatel (HDL, oomega-3, D-vitamiin) tähendab suurem % kõrgemat taset; neutraalsetel tunnustel (sinine riba — nt menopausi iga, ööpäevarütm, KMI, Big Five) näitab alapealkiri ↑/↓ skaala suunda."
        )
        pgs_html = (
            f'<section id="pgs"><h2>{"Polygenic Risk Scores" if en else "Polügeensed skoorid"} ({len(pgs["models"])} {"PGS models · Northern/Eastern European gnomAD EST &amp; NFE" if en else "PGS mudelit · Põhja-/Ida-Euroopa gnomAD EST &amp; NFE"})</h2>'
            f'<p class="s" style="margin:-6px 0 10px">{html.escape(pgs_legend)}</p>'
            f'<table><thead><tr><th>{"Model" if en else "Mudel"}</th><th>{"Trait" if en else "Tunnus"}</th><th>{"SNPs (w²)" if en else "SNP-e (w²)"}</th><th>{"EST Percentile (Z)" if en else "EST protsentiil (Z)"}</th><th>{"NFE Percentile" if en else "NFE protsentiil"}</th></tr></thead>'
            f'<tbody>{"".join(rows_h)}</tbody></table>{ocean_html}</section>'
        )

    # ClinVar sektsioon (ACMG SF v3.2 + P/LP + Riskifaktorid)
    cv_html = ""
    if cv and cv.get("status") == "ok":
        all_cv = (
            [(r, "ACMG SF", "b-red") for r in cv["acmg_sf_v32_pathogenic"]]
            + [(r, "P/LP", "b-yel") for r in cv["pathogenic_or_likely"][:25]]
            + [(r, "Risk/Assoc" if en else "Risk/Assots.", "b-neu") for r in cv.get("risk_factors", [])[:25]]
        )
        if all_cv:
            crows = "".join(
                f'<tr><td><span class="badge {bcls}">{lbl}</span></td>'
                f'<td><b>{html.escape(r["gene"])}</b> <code>{html.escape(r["rsid"])}</code></td>'
                f'<td><b>{html.escape(r["alleles"])}</b> ({html.escape(ZYG_EN.get(r["zygosity"], r["zygosity"]) if en else r["zygosity"])})</td>'
                f'<td>{html.escape(r["clnsig"])}</td><td>{html.escape(r["condition"])}</td></tr>'
                for r, lbl, bcls in all_cv
            )
            cv_body = f'<table><thead><tr><th>{"Category" if en else "Kategooria"}</th><th>{"Gene / rsID" if en else "Geen / rsID"}</th><th>{"Genotype" if en else "Genotüüp"}</th><th>ClinVar</th><th>{"Condition" if en else "Seisund"}</th></tr></thead><tbody>{crows}</tbody></table>'
        else:
            cv_body = f'<p class="muted">{"No pathogenic / ACMG SF v3.2 variants detected." if en else "Patogeenseid / ACMG SF v3.2 leide ei tuvastatud."}</p>'
        cv_html = (
            f'<section><h2>{"Whole-Genome ClinVar Screen" if en else "ClinVar täisgenoomi sõel"} ({cv["acmg_sf_v32_count"]} ACMG SF v3.2 · '
            f'{cv["pathogenic_other_count"]} {"other P/LP" if en else "muud P/LP"} · {cv.get("risk_factor_count", 0)} {"risk factors" if en else "riskifaktorit"} · '
            f'{cv["drug_response_count"]} {"drug response" if en else "ravimivastust"})</h2>{cv_body}</section>'
        )

    # Interaktiivne paneelide tabel
    panels_html = ""
    if panels and panels.get("markers"):
        opts = [f'<option value="">{"All organ systems" if en else "Kõik elundkonnad"} ({len(panels["markers"])})</option>']
        for t, cnt in sorted(panels["topics"].items()):
            opts.append(f'<option value="{html.escape(t)}">{html.escape(tr_topic(t, lang))} ({cnt})</option>')
        localized_markers = [{**m, "topic_disp": tr_topic(m["topic"], lang)} for m in panels["markers"]]
        pjson = json.dumps(localized_markers, ensure_ascii=False).replace("</", "<\\/")
        dec_sep = "." if en else ","
        shown_pre = "Showing " if en else "Kuvatakse "
        shown_post = " markers" if en else " markerit"
        ph = "Search by rsID, gene, organ system, or note (e.g. APOE, CYP2C19, MTHFR, LCT, BRCA1)..." if en else "Otsi rsID, geeni, elundkonna või tõlgenduse järgi (nt APOE, CYP2C19, MTHFR, LCT, BRCA1)..."
        use_interp_js = "false" if en else "true"
        panels_html = f"""
<section>
  <h2>{"All Curated Gene Panels" if en else "Kõik geenipaneelid"} ({panels["summary"]["found_any"]}/{panels["summary"]["total"]} {"found" if en else "leitud"})</h2>
  <div class="controls">
    <input id="q" type="search" placeholder="{ph}">
    <select id="topicSel">{"".join(opts)}</select>
    <span id="shownCnt" class="muted"></span>
  </div>
  <div class="tbl-wrap"><table>
    <thead><tr><th>{"Organ System" if en else "Elundkond"}</th><th>{"Gene" if en else "Geen"}</th><th>rsID</th><th>Ref/Alt</th><th>{"Genotype" if en else "Genotüüp"}</th><th>ALT</th><th>{"Source" if en else "Allikas"}</th><th>EST AF</th><th>{"Description / Interpretation" if en else "Kirjeldus / tõlgendus"}</th></tr></thead>
    <tbody id="panelBody"></tbody>
  </table></div>
</section>
<script>
const MARKERS={pjson};
const qEl=document.getElementById('q'),tEl=document.getElementById('topicSel'),bEl=document.getElementById('panelBody'),cEl=document.getElementById('shownCnt');
function esc(s){{return String(s??'').replace(/[&<>"']/g,c=>({{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}}[c]));}}
function render(){{
  const q=qEl.value.trim().toLowerCase(),t=tEl.value;
  const rows=MARKERS.filter(m=>(!t||m.topic===t||(m.topics||[]).includes(t))&&(!q||(m.rsid+' '+m.gene+' '+m.desc+' '+(m.interp_text||'')+' '+m.topic_disp).toLowerCase().includes(q)));
  cEl.textContent='{shown_pre}'+rows.length+' / '+MARKERS.length+'{shown_post}';
  bEl.innerHTML=rows.slice(0,800).map(m=>{{
    const af=m.af_est!=null?(m.af_est*100).toFixed(1).replace('.','{dec_sep}')+'%':(m.af_nfe!=null?(m.af_nfe*100).toFixed(1).replace('.','{dec_sep}')+'%*':'—');
    const txt=({use_interp_js} && m.interp_text)?('<b>'+esc(m.interp_text)+'</b>'):esc(m.desc);
    return `<tr><td>${{esc(m.topic_disp)}}</td><td><b>${{esc(m.gene||'—')}}</b></td><td><code>${{esc(m.rsid)}}</code></td><td>${{esc(m.ref)}}/${{esc(m.alt)}}</td><td><b>${{esc(m.alleles)}}</b></td><td>${{m.alt_count??'—'}}</td><td><span class="tag">${{esc(m.source)}}</span></td><td>${{af}}</td><td>${{txt}}</td></tr>`;
  }}).join('');
}}
qEl.addEventListener('input',render);tEl.addEventListener('change',render);render();
</script>"""

    page_title = f"Personal Genome Analysis Report ({sample_id})" if en else f"Genoomi analüüsi raport ({sample_id})"
    h1_txt = f"Local Personal Genome Report · {sample_id}" if en else f"Kohalik genoomi analüüsi raport · {sample_id}"
    sub_txt = (
        f"Generated locally (<code>genoomi_analuusaator.py v3.2</code>, {gen_time}) · {html.escape(build_lbl)} · Northern/Eastern European &amp; Finno-Ugric calibration · Not a medical diagnosis."
        if en else
        f"Genereeritud kohalikult (<code>genoomi_analuusaator.py v3.2</code>, {gen_time}) · {html.escape(build_lbl)} · Põhja-/Ida-Euroopa &amp; soome-ugri fookus · Ei ole meditsiiniline diagnoos."
    )
    foot_txt = "Runs 100% locally offline — no DNA data leaves your computer." if en else "Töötab 100% kohalikult ilma internetiühenduseta."

    doc = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(page_title)}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--warn:#d97706;--err:#dc2626;--tag:#e2e8f0;}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--warn:#f59e0b;--err:#ef4444;--tag:#334155;}}}}
*{{box-sizing:border-box}} body{{margin:0;padding:24px;background:var(--bg);color:var(--fg);font:14px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}}
.wrap{{max-width:1280px;margin:0 auto}} a{{color:var(--pri);text-decoration:none}} a:hover{{text-decoration:underline}}
h1{{margin:0 0 4px;font-size:24px}} h2{{margin:28px 0 12px;font-size:18px;border-bottom:1px solid var(--bdr);padding-bottom:6px}}
.muted,.s{{color:var(--muted)}} .s{{font-size:12px}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:12px;margin:18px 0}}
.card{{background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:14px}}
.card .k{{font-size:11.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}}
.card .v{{font-size:20px;font-weight:700;margin:4px 0}}
table{{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--bdr);border-radius:8px;overflow:hidden;font-size:13px}}
th,td{{padding:8px 10px;border-bottom:1px solid var(--bdr);text-align:left;vertical-align:top}} th{{background:var(--tag);font-weight:600}} .grp-row td{{background:var(--tag);font-size:12px;text-transform:uppercase;letter-spacing:.04em}}
code{{font-family:ui-monospace,Consolas,monospace;font-size:12px}}
.bar-wrap{{height:8px;background:var(--tag);border-radius:99px;overflow:hidden;margin-bottom:4px}} .bar{{height:100%;border-radius:99px}}
.badge{{display:inline-block;padding:2px 7px;border-radius:99px;font-size:11px;font-weight:700;color:#fff}}
.b-red{{background:var(--err)}} .b-yel{{background:var(--warn)}} .b-grn{{background:var(--ok)}} .b-neu{{background:#64748b}}
.controls{{display:flex;flex-wrap:wrap;gap:10px;align-items:center;margin-bottom:10px}}
input,select{{padding:8px 10px;border:1px solid var(--bdr);border-radius:8px;background:var(--card);color:var(--fg);font:inherit}}
input{{flex:1;min-width:260px}} .tag{{display:inline-block;padding:2px 6px;border-radius:6px;background:var(--tag);font-size:11px;font-weight:600}}
.tbl-wrap{{overflow-x:auto}} footer{{margin-top:32px;font-size:12px;color:var(--muted)}}
.ocean-card{{margin-top:16px;background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:16px}}
.ocean-hdr h3{{margin:0 0 3px;font-size:16px}}
.ocean-grid{{display:grid;grid-template-columns:minmax(310px,430px) 1fr;gap:18px;align-items:center;margin-top:12px}}
@media(max-width:780px){{.ocean-grid{{grid-template-columns:1fr}}}}
.ocean-radar-wrap{{display:flex;justify-content:center}} .ocean-svg{{width:100%;max-width:430px;height:auto;display:block}}
.ocean-bars{{display:flex;flex-direction:column;gap:12px}}
.ocean-row-top{{display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;font-size:13px;margin-bottom:4px}}
.ocean-track{{position:relative;height:10px;background:var(--tag);border-radius:99px}}
.ocean-mid{{position:absolute;left:50%;top:-2px;bottom:-2px;width:2px;background:var(--muted);opacity:.65}}
.ocean-fill{{position:absolute;top:0;bottom:0;background:var(--pri);opacity:.55;border-radius:99px}}
.ocean-dot{{position:absolute;top:50%;width:12px;height:12px;border-radius:50%;background:var(--pri);border:2px solid var(--card);transform:translate(-50%,-50%)}}
.ocean-poles{{display:flex;justify-content:space-between;font-size:11px;color:var(--muted);margin-top:3px}}
.callout-note{{margin-top:14px;padding:10px 12px;border-left:3px solid var(--pri);background:var(--bg);border-radius:6px;font-size:12px;color:var(--muted)}}
</style></head><body><div class="wrap">
  <h1>{html.escape(h1_txt)}</h1>
  <div class="muted">{sub_txt}</div>
  <div class="cards">{"".join(cards)}</div>
  {hl_html}{pgx_html}{labs_html}{pgs_html}{cv_html}{panels_html}
  <footer>{foot_txt}</footer>
</div></body></html>"""
    out_path = out_dir / "raport.html"
    out_path.write_text(doc, encoding="utf-8")
    return out_path


# ---------------------------------------------------------------------------
# 6. KOHALIK KÄSUREAVABA BRAUSERILIIDES (127.0.0.1, 0 sõltuvust)
# ---------------------------------------------------------------------------


def run_local_ui_server(
    script_path: Path,
    default_vcf: Optional[Path],
    default_imp: Optional[Path],
    default_out: Path,
    default_labs: Optional[Path],
    port: int = 8765,
    open_browser: bool = True,
    default_lang: str = "et",
) -> None:
    """Käivitab kohaliku 127.0.0.1 veebiliidese, mis juhib genoomi_analuusaator.py alamkäske."""
    en = (default_lang == "en")
    state: dict[str, Any] = {"running": False, "last_cmd": "", "exit_code": None, "log": ("Ready. Choose an action on the left.\n" if en else "Valmis. Vali tegevus vasakult või ülal.\n")}
    lock = threading.Lock()

    def run_job(args_list: list[str]) -> None:
        with lock:
            state["running"] = True
            state["last_cmd"] = " ".join(args_list)
            state["exit_code"] = None
            state["log"] = f"$ python genoomi_analuusaator.py {' '.join(args_list)}\n\n"
        try:
            proc = subprocess.Popen(
                [sys.executable, "-u", str(script_path), *args_list],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace",
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                with lock:
                    state["log"] += line
            rc = proc.wait()
            with lock:
                state["exit_code"] = rc
        except Exception as exc:
            with lock:
                state["log"] += f"\n[VIGA] {exc}\n"
                state["exit_code"] = 1
        finally:
            with lock:
                state["running"] = False

    index_html = f"""<!doctype html><html lang="{default_lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{"Genome Analyzer · Local Web UI" if en else "Genoomi-uurija · Kohalik Veebiliides"}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--err:#dc2626;--code:#0f172a;--codefg:#e2e8f0;}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--err:#ef4444;--code:#020617;--codefg:#e2e8f0;}}}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--fg);font:14px/1.45 system-ui,sans-serif}}
.layout{{display:grid;grid-template-columns:360px 1fr;min-height:100vh}}
.side{{background:var(--card);border-right:1px solid var(--bdr);padding:18px;overflow-y:auto}}
.main{{padding:18px;display:flex;flex-direction:column;gap:12px}}
h1{{font-size:18px;margin:0 0 4px}} h2{{font-size:13px;text-transform:uppercase;color:var(--muted);margin:14px 0 6px}}
label{{display:block;font-size:12px;color:var(--muted);margin:6px 0 2px}}
input,select{{width:100%;padding:7px 9px;border:1px solid var(--bdr);border-radius:7px;background:var(--bg);color:var(--fg);font:12.5px inherit}}
.btns{{display:grid;grid-template-columns:1fr 1fr;gap:7px;margin-top:8px}}
button{{padding:8px 10px;border:1px solid var(--bdr);border-radius:7px;background:var(--bg);color:var(--fg);cursor:pointer;font:600 12.5px inherit}}
button:hover{{border-color:var(--pri)}} button.pri{{background:var(--pri);color:#fff;border-color:var(--pri);grid-column:span 2}}
button:disabled{{opacity:.5;cursor:not-allowed}}
.tabs{{display:flex;gap:8px;align-items:center}}
.tabs a,.tabs button{{padding:6px 12px;border-radius:7px;border:1px solid var(--bdr);background:var(--card);color:var(--fg);text-decoration:none;font-size:12.5px}}
pre{{margin:0;padding:12px;background:var(--code);color:var(--codefg);border-radius:9px;font:12px/1.4 ui-monospace,Consolas,monospace;height:210px;overflow:auto}}
iframe{{flex:1;min-height:520px;border:1px solid var(--bdr);border-radius:9px;background:#fff}}
.status{{font-size:12px;font-weight:600}}
</style></head><body>
<div class="layout">
  <div class="side">
    <h1>{"Genome Analyzer v3.2" if en else "Genoomi-uurija v3.2"}</h1>
    <div style="font-size:12px;color:var(--muted)">{"100% local (127.0.0.1) · data never leaves your PC" if en else "100% kohalik (127.0.0.1) · andmed ei lahku arvutist"}</div>
    <h2>{"Files &amp; Settings" if en else "Failid ja seaded"}</h2>
    <label>{"DNA file (VCF, 23andMe, MyHeritage, AncestryDNA, .zip)" if en else "DNA fail (VCF, 23andMe, MyHeritage, AncestryDNA, .zip)"}</label>
    <input id="vcf" value="{html.escape(str(default_vcf) if default_vcf else '')}" placeholder="C:\\path\\genome.vcf.gz / 23andme.txt / myheritage.csv">
    <label>{"Imputed directory (optional)" if en else "Imputeeritud kaust (valikuline)"}</label>
    <input id="imp" value="{html.escape(str(default_imp) if default_imp else '')}" placeholder="imputed_beagle">
    <label>{"Genome build" if en else "Genoomi versioon"}</label>
    <select id="build"><option value="auto">Auto</option><option value="grch37">GRCh37 / hg19</option><option value="grch38">GRCh38 / hg38</option></select>
    <label>{"Report language / Keel" if en else "Raporti keel / Language"}</label>
    <select id="lang"><option value="et" {"" if en else "selected"}>Eesti (ET)</option><option value="en" {"selected" if en else ""}>English (EN)</option></select>
    <label>{"Lab results JSON (optional)" if en else "Laborianalüüside JSON (valikuline)"}</label>
    <input id="labs" value="{html.escape(str(default_labs) if default_labs else '')}" placeholder="vereanaluusid.naide.json">
    <label>{"Optional PGS IDs (e.g. PGS012581,PGS002274)" if en else "Valikuline PGS ID filter (nt PGS012581,PGS002274)"}</label>
    <input id="pgs_ids" placeholder="{"Blank = all 48 models" if en else "Tühi = kõik 48 mudelit"}">
    <label>{"Organ system or gene (for panels)" if en else "Elundkond või geen (paneelidele)"}</label>
    <input id="filter" placeholder="{"e.g. APOE, SOD1, WSCD2 or CYP2C19" if en else "nt neurodegeneratsioon, isiksusejooned_ocean või APOE"}">
    <h2>{"Run Analysis" if en else "Käivita analüüs"}</h2>
    <div class="btns">
      <button class="pri" onclick="runCmd('all')">▶ {"Run ALL (offline)" if en else "Käivita KÕIK (offline)"}</button>
      <button onclick="runCmd('qc')">QC &amp; ROH</button>
      <button onclick="runCmd('panels')">{"17 Systems" if en else "17 Elundkonda"}</button>
      <button onclick="runCmd('pgs')">{"48 PGS Scores" if en else "48 PGS skoori"}</button>
      <button onclick="runCmd('pgx')">{"CPIC Card" if en else "CPIC Ravimikaart"}</button>
      <button onclick="runCmd('clinvar')">{"ClinVar Screen" if en else "ClinVar sõel"}</button>
      <button onclick="runCmd('ancestry')">Y-DNA / mtDNA</button>
      <button onclick="runCmd('export_23')">23andMe ZIP</button>
      <button onclick="runCmd('update_cv')">{"Update ClinVar" if en else "Uuenda ClinVar"}</button>
    </div>
    <h2>{"Compare 2 Genomes" if en else "Võrdle 2 genoomi (pere / partner)"}</h2>
    <label>{"2nd genome file (VCF / 23andMe / MyHeritage / Ancestry)" if en else "2. genoomi fail (VCF / 23andMe / MyHeritage / Ancestry)"}</label>
    <input id="vcf2" placeholder="C:\\path\\second_genome.txt">
    <div class="btns"><button class="pri" onclick="runCmd('compare')">{"Compare Genome 1 &amp; 2" if en else "Võrdle 1. ja 2. genoomi"}</button></div>
  </div>
  <div class="main">
    <div class="tabs">
      <span id="st" class="status">{"Ready" if en else "Valmis"}</span>
      <button onclick="loadFrame('/out/raport.html')">{"Full Report" if en else "Täisraport"}</button>
      <button onclick="loadFrame('/out/pgx_ravimikaart.html')">{"CPIC Card" if en else "CPIC Ravimikaart"}</button>
      <button onclick="loadFrame('/out/vordlus_raport.html')">{"Comparison" if en else "Võrdlusraport"}</button>
      <a href="/out/raport.html" target="_blank">{"Open in new tab ↗" if en else "Ava uuel vahelehel ↗"}</a>
    </div>
    <pre id="log">{"Loading..." if en else "Laadin..."}</pre>
    <iframe id="view" src="/out/raport.html"></iframe>
  </div>
</div>
<script>
let wasRunning=false;
function loadFrame(url){{document.getElementById('view').src=url+'?t='+Date.now();}}
async function runCmd(action){{
  const body={{action,vcf:document.getElementById('vcf').value,imp:document.getElementById('imp').value,
    build:document.getElementById('build').value,lang:document.getElementById('lang').value,
    labs:document.getElementById('labs').value,
    pgs_ids:document.getElementById('pgs_ids').value,filter:document.getElementById('filter').value,
    vcf2:document.getElementById('vcf2').value}};
  const r=await fetch('/api/run',{{method:'POST',headers:{{'Content-Type':'application/json'}},body:JSON.stringify(body)}});
  const j=await r.json();
  if(!j.ok) alert(j.error||'Viga');
  poll();
}}
async function poll(){{
  const r=await fetch('/api/status'); const s=await r.json();
  document.getElementById('log').textContent=s.log;
  const pre=document.getElementById('log'); pre.scrollTop=pre.scrollHeight;
  document.getElementById('st').textContent=s.running?'⏳ Töötab...':(s.exit_code===0?'✅ Valmis':(s.exit_code==null?'Valmis':'❌ Viga ('+s.exit_code+')'));
  document.querySelectorAll('button').forEach(b=>{{if(b.closest('.btns')) b.disabled=s.running;}});
  if(wasRunning && !s.running && s.exit_code===0){{
    if(s.last_cmd.includes('compare')) loadFrame('/out/vordlus_raport.html');
    else if(s.last_cmd.includes('pgx')) loadFrame('/out/pgx_ravimikaart.html');
    else loadFrame('/out/raport.html');
  }}
  wasRunning=s.running;
}}
setInterval(poll, 1200); poll();
</script></body></html>"""

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def _send(self, code: int, body: bytes, ctype: str):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            path = urllib.parse.urlparse(self.path).path
            if path in ("/", "/index.html"):
                self._send(200, index_html.encode("utf-8"), "text/html; charset=utf-8")
            elif path == "/api/status":
                with lock:
                    payload = json.dumps(state, ensure_ascii=False).encode("utf-8")
                self._send(200, payload, "application/json; charset=utf-8")
            elif path.startswith("/out/"):
                fname = Path(path[5:]).name
                fp = default_out / fname
                if fp.exists() and fp.is_file():
                    ct = "text/html; charset=utf-8" if fp.suffix == ".html" else "text/plain; charset=utf-8"
                    self._send(200, fp.read_bytes(), ct)
                else:
                    self._send(404, b"<html><body style='font-family:sans-serif;padding:24px'>Raportit pole veel genereeritud. Vajuta vasakult anal&uuml;&uuml;si nuppu.</body></html>", "text/html; charset=utf-8")
            else:
                self._send(404, b"Not found", "text/plain")

        def do_POST(self):
            if self.path != "/api/run":
                self._send(404, b'{"ok":false}', "application/json")
                return
            length = int(self.headers.get("Content-Length", "0"))
            data = json.loads(self.rfile.read(length).decode("utf-8"))
            with lock:
                if state["running"]:
                    self._send(409, b'{"ok":false,"error":"Eelmine t\\u00f6\\u00f6 veel k\\u00e4ib"}', "application/json")
                    return
            act = data.get("action", "all")
            vcf = data.get("vcf") or str(default_vcf)
            imp = (data.get("imp") or "").strip()
            bld = data.get("build") or "auto"
            lang_arg = data.get("lang") or default_lang
            labs = (data.get("labs") or "").strip()
            base = ["--vcf", vcf, "--build", bld, "--lang", lang_arg, "--out-dir", str(default_out)]
            if imp:
                base += ["--imputed-dir", imp]
            else:
                base += ["--no-imputed"]
            if labs:
                base += ["--labs", labs]

            if act == "all":
                cmd = [*base, "all", "--offline"]
                if data.get("pgs_ids"):
                    cmd += ["--ids", data["pgs_ids"]]
            elif act == "qc":
                cmd = [*base, "qc"]
            elif act == "panels":
                cmd = [*base, "panels"]
                flt = (data.get("filter") or "").strip()
                if flt:
                    cmd += ["--gene", flt]
            elif act == "pgs":
                cmd = [*base, "pgs"]
                if data.get("pgs_ids"):
                    cmd += ["--ids", data["pgs_ids"]]
                else:
                    cmd += ["--offline"]
            elif act == "pgx":
                cmd = [*base, "pgx"]
            elif act == "clinvar":
                cmd = [*base, "clinvar"]
            elif act == "update_cv":
                cmd = [*base, "clinvar", "--update-clinvar"]
            elif act == "ancestry":
                cmd = [*base, "ancestry"]
            elif act == "export_23":
                cmd = [*base, "export", "--format", "23andme"]
            elif act == "compare":
                vcf2 = (data.get("vcf2") or "").strip()
                if not vcf2:
                    self._send(400, b'{"ok":false,"error":"Sisesta 2. genoomi VCF failitee"}', "application/json")
                    return
                cmd = ["compare", "--vcf1", vcf, "--vcf2", vcf2, "--build", bld, "--lang", lang_arg, "--out-dir", str(default_out)]
            else:
                self._send(400, b'{"ok":false,"error":"Tundmatu tegevus"}', "application/json")
                return

            threading.Thread(target=run_job, args=(cmd,), daemon=True).start()
            self._send(200, b'{"ok":true}', "application/json")

    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}/"
    print(f"=== Kohalik Genoomi Analüsaatori veebiliides: {url} ===")
    print("  Sulgemiseks vajuta terminalis Ctrl+C.")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nVeebiliides suletud.")
    finally:
        srv.server_close()
