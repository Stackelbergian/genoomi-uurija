"""CPIC v2 farmakogeneetika mootor (17 ravimigeeni / ohutuskontrolli) + prinditav 1-leheline kakskeelne ravimikaart.

Hõlmab:
  1-12: CYP2C19, SLCO1B1, CYP2C9, VKORC1, CYP2D6, DPYD, TPMT/NUDT15, UGT1A1, CYP3A5, G6PD, HLA-B*57:01/*58:01, MT-RNR1
  13-17 (v4.0 CPIC v2): CYP2B6, CYP4F2 (+ kombineeritud CYP2C9/VKORC1/CYP4F2 varfariinimärkus), ABCG2, NAT2,
                        RYR1/CACNA1S (pahaloomulise hüpertermia anesteesiaohutus ClinVar ACMG sõelast)
"""
from __future__ import annotations

import datetime as dt
import html
from pathlib import Path
from typing import Any, Optional

from .formats import BASES
from .i18n import (
    ALERT_EN,
    PGX_DRUGS_EN,
    tr_pgx_diplotype,
    tr_pgx_markers,
    tr_pgx_phenotype,
)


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
    clinvar_res: Optional[dict[str, Any]] = None,
) -> dict[str, Any]:
    """Arvutab kuni 17 peamise CPIC farmakogeneetika geeni / ohutuskontrolli täht-alleelid, fenotüübi ja ravimijuhised."""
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

    # 3. ABCG2 (c.421C>A / Q141K rs2231142 T — rosuvastatiini ekspositsioon & allopurinooli toime)
    cab, gab, sab = _count_allele(mm, "rs2231142", "T")
    if cab is not None:
        if cab >= 2:
            dip, phen, lvl = "c.421A/A (T/T)", "Madal ABCG2 funktsioon (kõrge rosuvastatiini tase)", "PUNANE"
            et = "Rosuvastatiini ekspositsioon ~2× kõrgem — alusta ≤20 mg/p (suurema annuse vajadusel või koos SLCO1B1 riskiga vali alternatiivne statiin). Allopurinooli kusihapet langetav toime võib olla vähenenud."
            en = "~2× higher rosuvastatin systemic exposure — start ≤20 mg/day (choose alternative statin if >20 mg needed or combined with SLCO1B1 risk). Allopurinol urate-lowering response may be reduced."
        elif cab == 1:
            dip, phen, lvl = "c.421C/A (G/T)", "Vähenenud ABCG2 funktsioon", "KOLLANE"
            et = "Mõõdukalt kõrgem rosuvastatiini tase (~1,4×) — alusta ≤20 mg annusega; kui ka SLCO1B1 funktsioon on vähenenud, piira annust või kaalu alternatiivset statiini. Podagra ravis jälgi allopurinooli toimet."
            en = "Modestly higher rosuvastatin exposure (~1.4×) — start ≤20 mg/day; if SLCO1B1 is also reduced, limit dose or consider an alternative statin. Monitor allopurinol response in gout."
        else:
            dip, phen, lvl = "c.421C/C (G/G)", "Normaalne ABCG2 funktsioon", "ROHELINE"
            et = "Normaalne ABCG2 transporteri aktiivsus — rosuvastatiin ja allopurinool tavaannustes (statiinidel arvesta ka SLCO1B1-ga)."
            en = "Normal ABCG2 transporter function — standard rosuvastatin and allopurinol dosing (also review SLCO1B1 for statins)."
        genes_out.append({
            "gene": "ABCG2", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Rosuvastatiin (koos SLCO1B1-ga), allopurinool (podagra)",
            "advice_et": et, "advice_en": en, "markers": f"rs2231142={gab} ({sab})",
        })

    # 4. CYP2C9 (*2 rs1799853 T, *3 rs1057910 C) + 5. VKORC1 (rs9923231 T) + 6. CYP4F2 (*3 rs2108622 T)
    c9_2, g9_2, s9_2 = _count_allele(mm, "rs1799853", "T")
    c9_3, g9_3, s9_3 = _count_allele(mm, "rs1057910", "C")
    cvk, gvk, svk = _count_allele(mm, "rs9923231", "T")
    c4f, g4f, s4f = _count_allele(mm, "rs2108622", "T")

    warf_parts_et, warf_parts_en = [], []
    if c9_2 is not None or c9_3 is not None:
        as_score = 2.0 - 0.5 * (c9_2 or 0) - 1.0 * (c9_3 or 0)
        alleles = ["*2"] * (c9_2 or 0) + ["*3"] * (c9_3 or 0)
        while len(alleles) < 2:
            alleles.insert(0, "*1")
        dip9 = "/".join(alleles[:2])
        if as_score <= 0.5:
            phen, lvl = "Aeglane metaboliseerija (PM)", "PUNANE"
            et = "VÄLDI või vähenda oluliselt MSPVA-de (ibuprofeen, meloksikaam, tselekoksiib, piroksikaam) ja varfariini annust — veritsus- ja maorisk!"
            en = "Poor CYP2C9 metabolizer — avoid/sharply reduce NSAIDs (ibuprofen/celecoxib/meloxicam) & warfarin."
            warf_parts_et.append(f"CYP2C9 {dip9} (vähenda annust tugevalt)")
            warf_parts_en.append(f"CYP2C9 {dip9} (strongly lower dose)")
        elif as_score < 2.0:
            phen, lvl = "Vahepealne metaboliseerija (IM)", "KOLLANE"
            et = "Alusta varfariini ja pikema poolestusajaga MSPVA-dega (meloksikaam, tselekoksiib, ibuprofeen) madalamast annusest."
            en = "Intermediate CYP2C9 — start warfarin and sensitive NSAIDs at lower dose."
            warf_parts_et.append(f"CYP2C9 {dip9} (madalam annus)")
            warf_parts_en.append(f"CYP2C9 {dip9} (lower dose)")
        else:
            phen, lvl = "Normaalne metaboliseerija (NM)", "ROHELINE"
            et = "Tavaline CYP2C9 lagundamine — MSPVA-d tavaannustes."
            en = "Normal CYP2C9 — standard NSAID/warfarin metabolism."
            warf_parts_et.append("CYP2C9 *1/*1 (norm)")
            warf_parts_en.append("CYP2C9 *1/*1 (normal)")
        genes_out.append({
            "gene": "CYP2C9", "diplotype": dip9, "phenotype": phen, "alert": lvl,
            "drugs": "Varfariin, ibuprofeen, tselekoksiib, meloksikaam, flurbiprofeen",
            "advice_et": et, "advice_en": en, "markers": f"rs1799853={g9_2} ({s9_2}), rs1057910={g9_3} ({s9_3})",
        })

    if cvk is not None:
        if cvk == 2:
            dip, phen, lvl = "A/A (T/T)", "Kõrge varfariinitundlikkus", "PUNANE"
            et = "Varfariini alustamisel on vaja tavapärasest oluliselt madalamat algannust (sageli 30–50% väiksem) ja tihedat INR kontrolli."
            en = "High warfarin sensitivity — substantially lower starting dose required (often 30–50% lower) with close INR monitoring."
            warf_parts_et.append("VKORC1 T/T (30–50% madalam annus)")
            warf_parts_en.append("VKORC1 T/T (30–50% lower dose)")
        elif cvk == 1:
            dip, phen, lvl = "G/A (C/T)", "Mõõdukas varfariinitundlikkus", "KOLLANE"
            et = "Varfariini korral võib piisata keskmisest veidi väiksemast annusest."
            en = "Moderate warfarin sensitivity — slightly lower dose often needed."
            warf_parts_et.append("VKORC1 C/T (mõõdukalt madalam)")
            warf_parts_en.append("VKORC1 C/T (moderately lower)")
        else:
            dip, phen, lvl = "G/G (C/C)", "Tavaline varfariinitundlikkus", "ROHELINE"
            et = "Tavaline VKORC1 tundlikkus."
            en = "Normal VKORC1 sensitivity."
            warf_parts_et.append("VKORC1 C/C (norm)")
            warf_parts_en.append("VKORC1 C/C (normal)")
        genes_out.append({
            "gene": "VKORC1", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Varfariin (K-vitamiini antagonistid)",
            "advice_et": et, "advice_en": en, "markers": f"rs9923231={gvk} ({svk})",
        })

    if c4f is not None:
        if c4f >= 2:
            dip, phen, lvl = "*3/*3 (T/T)", "Vähenenud CYP4F2 aktiivsus (kõrgem varfariiniannus)", "KOLLANE"
            warf_parts_et.append("CYP4F2 *3/*3 (+10–15% kõrgem annus)")
            warf_parts_en.append("CYP4F2 *3/*3 (+10–15% higher dose)")
            et = "Kaks CYP4F2*3 alleeli — maksas laguneb K1-vitamiin aeglasemalt, suurendades keskmist varfariinivajadust ~10–15% (hinda koos CYP2C9 ja VKORC1 genotüübiga)."
            en = "Two CYP4F2*3 alleles — slower hepatic vitamin K1 oxidation typically increases warfarin dose requirement by ~10–15% (interpret alongside CYP2C9 and VKORC1)."
        elif c4f == 1:
            dip, phen, lvl = "*1/*3 (C/T)", "Kergelt vähenenud CYP4F2 aktiivsus (+5–10% varfariin)", "KOLLANE"
            warf_parts_et.append("CYP4F2 *1/*3 (+5–10% kõrgem annus)")
            warf_parts_en.append("CYP4F2 *1/*3 (+5–10% higher dose)")
            et = "Üks CYP4F2*3 alleel — CPIC varfariinijuhise järgi suurendab keskmist varfariinivajadust ~5–10% (hinda koos CYP2C9 ja VKORC1-ga)."
            en = "One CYP4F2*3 allele — per CPIC warfarin guideline, increases expected warfarin dose by ~5–10% when combined with CYP2C9 and VKORC1."
        else:
            dip, phen, lvl = "*1/*1 (C/C)", "Normaalne CYP4F2 aktiivsus", "ROHELINE"
            warf_parts_et.append("CYP4F2 *1/*1 (norm)")
            warf_parts_en.append("CYP4F2 *1/*1 (normal)")
            et = "Normaalne CYP4F2 K-vitamiini ainevahetus — varfariini annus lähtub peamiselt CYP2C9 ja VKORC1 genotüübist."
            en = "Normal CYP4F2 vitamin K metabolism — warfarin dosing guided primarily by CYP2C9 and VKORC1."
        if len(warf_parts_et) >= 2:
            et += " Varfariini kombineeritud hindamine (" + " + ".join(warf_parts_et) + "): püsiannus määratakse alati INR-i alusel."
            en += " Combined warfarin note (" + " + ".join(warf_parts_en) + "): always titrate maintenance dose to INR."
        genes_out.append({
            "gene": "CYP4F2", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Varfariin (annuse modifikaator koos CYP2C9 ja VKORC1-ga)",
            "advice_et": et, "advice_en": en, "markers": f"rs2108622={g4f} ({s4f})",
        })

    # 7. CYP2B6 (*6/*9 rs3745274 T, *4 rs2279343 G, *18 rs28399499 C)
    cb516, gb516, sb516 = _count_allele(mm, "rs3745274", "T")
    cb785, gb785, _ = _count_allele(mm, "rs2279343", "G")
    cb983, gb983, _ = _count_allele(mm, "rs28399499", "C")
    if any(x is not None for x in (cb516, cb785, cb983)):
        n18 = min(2, cb983 or 0)
        rem = 2 - n18
        n516_use = min(rem, cb516 or 0)
        n6 = min(n516_use, cb785) if cb785 is not None else n516_use
        n9 = n516_use - n6
        rem -= n516_use
        n4 = min(rem, max(0, (cb785 or 0) - n6)) if cb785 is not None else 0
        n1 = max(0, 2 - (n18 + n6 + n9 + n4))
        n_low = n6 + n9 + n18
        dip2b6 = "/".join((["*1"] * n1 + ["*4"] * n4 + ["*6"] * n6 + ["*9"] * n9 + ["*18"] * n18)[:2])
        if n_low >= 2:
            phen, lvl = "Aeglane metaboliseerija (PM)", "PUNANE"
            et = "Efavirens: kõrge KNS-kõrvaltoimete risk — kasuta vähendatud annust (200–400 mg/p) või alternatiivi. Sertraliin: alusta väiksemast annusest ja tiitri aeglasemalt. Metadoon ja bupropioon: aeglustunud lagundamine (jälgi kõrvaltoimeid/QTc)."
            en = "Efavirenz: high CNS toxicity risk — consider reduced dose (200–400 mg/day) or alternative therapy. Sertraline: consider lower starting dose and slower titration. Methadone/bupropion: reduced clearance — monitor adverse effects and QTc."
        elif n_low == 1:
            phen, lvl = "Vahepealne metaboliseerija (IM)", "KOLLANE"
            et = "Efavirens: kaalu vähendatud algannust (400 mg/p) KNS-kõrvaltoimete ennetamiseks. Sertraliin: tavaalgannus, kuid kõrvaltoimete korral kaalu aeglasemat tiitrimist (eriti koos aeglase CYP2C19-ga). Bupropioon/metadoon: jälgi ravivastust."
            en = "Efavirenz: consider reduced starting dose (400 mg/day) to limit CNS side effects. Sertraline: standard starting dose, consider slower titration if adverse effects occur (especially with reduced CYP2C19). Monitor bupropion/methadone response."
        elif n4 >= 2:
            phen, lvl = "Ülikiire metaboliseerija (UM)", "KOLLANE"
            et = "Kiirenenud CYP2B6 lagundamine — efavirensi või metadooni kontsentratsioon võib jääda madalamaks; bupropioonil kiirem aktiivse metaboliidi teke. Jälgi ravivastust."
            en = "Increased CYP2B6 clearance — efavirenz or methadone plasma levels may be lower; faster bupropion activation. Monitor clinical efficacy."
        elif n4 == 1:
            phen, lvl = "Kiire metaboliseerija (RM)", "ROHELINE"
            et = "Kiire CYP2B6 aktiivsus — efavirens, sertraliin, bupropioon ja metadoon üldjuhul tavaannustes."
            en = "Rapid CYP2B6 metabolizer — standard starting dose for efavirenz, sertraline, bupropion, and methadone."
        else:
            phen, lvl = "Normaalne metaboliseerija (NM)", "ROHELINE"
            et = "Normaalne CYP2B6 aktiivsus — efavirens, sertraliin, bupropioon ja metadoon tavaannustes."
            en = "Normal CYP2B6 activity — standard dosing for efavirenz, sertraline, bupropion, and methadone."
        genes_out.append({
            "gene": "CYP2B6", "diplotype": dip2b6, "phenotype": phen, "alert": lvl,
            "drugs": "Efavirens, sertraliin, bupropioon, metadoon",
            "advice_et": et, "advice_en": en,
            "markers": f"rs3745274={gb516} ({sb516}), rs2279343={gb785}, rs28399499={gb983}",
        })

    # 8. CYP2D6 (*4 rs3892097 T, *10 rs1065852 A, *41 rs28371725 T)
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

    # 9. DPYD (*2A rs3918290 T, c.2846A>T rs67376798 A, HapB3 rs56038477 T)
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

    # 10. TPMT & NUDT15 (tiopuriinid)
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

    # 11. UGT1A1 (*80/*28 tag rs887829 T)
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

    # 12. CYP3A5 (rs776746: T = *1 ekspresseerija, C = *3 mitte-ekspresseerija)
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

    # 13. NAT2 (*5 rs1801280 C, *6 rs1799930 A, *7 rs1799931 A, *12/*5B rs1208 G [GRCh37/38 ref=G])
    cn5, gn5, sn5 = _count_allele(mm, "rs1801280", "C")
    cn6, gn6, _ = _count_allele(mm, "rs1799930", "A")
    cn7, gn7, _ = _count_allele(mm, "rs1799931", "A")
    cn12, gn12, _ = _count_allele(mm, "rs1208", "G")
    if any(x is not None for x in (cn5, cn6, cn7)):
        slow_al = (["*5"] * (cn5 or 0) + ["*6"] * (cn6 or 0) + ["*7"] * (cn7 or 0))[:2]
        n_slow = len(slow_al)
        rem = 2 - n_slow
        extra_803g = max(0, (cn12 or 0) - (cn5 or 0)) if cn12 is not None else 0
        n12 = min(rem, extra_803g)
        n4 = max(0, rem - n12)
        dip_nat2 = "/".join((["*4"] * n4 + ["*12"] * n12 + slow_al)[:2])
        if n_slow >= 2:
            phen, lvl = "Aeglane atsetüülija (Slow)", "KOLLANE"
            et = "Aeglane NAT2 atsetüülimine (esineb ~55% eurooplastest). Isoniasiid: kõrgem maksatoksilisuse ja neuropaatia risk (kaalu vähendatud annust + B6-vitamiini). Hüdralasiin: kõrgem ravimlupuse risk. Sulfonamiidid (nt sulfasalasiin): suurem kõrvaltoimete risk; aeglasem kofeiini metaboliitide atsetüülimine."
            en = "Slow NAT2 acetylator (~55% of Europeans). Isoniazid: elevated hepatotoxicity and peripheral neuropathy risk (consider lower dose + pyridoxine/B6). Hydralazine: higher drug-induced lupus risk. Sulfonamides (e.g., sulfasalazine): higher adverse-effect risk; slower acetylation of caffeine metabolites."
        elif n_slow == 1:
            phen, lvl = "Vahepealne atsetüülija (Intermediate)", "ROHELINE"
            et = "Vahepealne NAT2 atsetüülimiskiirus — isoniasiid, hüdralasiin ja sulfonamiidid üldjuhul tavaannustes tavapärase kliinilise jälgimisega."
            en = "Intermediate NAT2 acetylator — standard dosing for isoniazid, hydralazine, and sulfonamides with routine clinical monitoring."
        else:
            phen, lvl = "Kiire atsetüülija (Rapid)", "ROHELINE"
            et = "Kiire NAT2 atsetüülimine — madalam isoniasiidi/hüdralasiini toksilisuse risk; isoniasiidi puhul jälgi ravitõhusust kiirema kliirensi tõttu."
            en = "Rapid NAT2 acetylator — lower toxicity risk with isoniazid/hydralazine; monitor isoniazid efficacy due to faster clearance."
        genes_out.append({
            "gene": "NAT2", "diplotype": dip_nat2, "phenotype": phen, "alert": lvl,
            "drugs": "Isoniasiid, hüdralasiin, sulfonamiidid (sulfasalasiin), kofeiini atsetüülimine",
            "advice_et": et, "advice_en": en,
            "markers": f"rs1801280={gn5} ({sn5}), rs1799930={gn6}, rs1799931={gn7}, rs1208={gn12}",
        })

    # 14. G6PD (rs1050828 T)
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

    # 15. HLA ülitundlikkuse tag-id (*57:01 rs2395029 G, *58:01 rs9263726 A)
    ch57, gh57, sh57 = _count_allele(mm, "rs2395029", "G")
    ch58, gh58, sh58 = _count_allele(mm, "rs9263726", "A")
    if ch57 is not None or ch58 is not None:
        if (ch57 or 0) >= 1 or (ch58 or 0) >= 1:
            which_et, which_en = [], []
            if (ch57 or 0) >= 1:
                which_et.append("HLA-B*57:01 (VÄLDI abakaviiri!)")
                which_en.append("HLA-B*57:01 (AVOID abacavir!)")
            if (ch58 or 0) >= 1:
                which_et.append("HLA-B*58:01 (VÄLDI allopurinooli — SJS/TEN nahareaktsiooni risk!)")
                which_en.append("HLA-B*58:01 (AVOID allopurinol — SJS/TEN skin reaction risk!)")
            dip, phen, lvl = ", ".join(which_et), "Kõrge ülitundlikkuse risk", "PUNANE"
            et = "Tõsine ravimi ülitundlikkuse risk: " + "; ".join(which_et)
            en = "Severe hypersensitivity risk: " + "; ".join(which_en)
        else:
            dip, phen, lvl = "Negatiivne (*57:01 ja *58:01)", "Tavarisk", "ROHELINE"
            et = "Abakaviiri ja allopurinooli peamised HLA ülitundlikkuse tag-markerid puuduvad."
            en = "Negative for HLA-B*57:01 and HLA-B*58:01 tag SNPs."
        genes_out.append({
            "gene": "HLA-B*57:01 / *58:01", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Abakaviir, allopurinool (podagraravim)",
            "advice_et": et, "advice_en": en, "markers": f"rs2395029={gh57} ({sh57}), rs9263726={gh58}",
        })

    # 16. MT-RNR1 (m.1555 / m.1494 aminoglükosiid-kurtus)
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

    # 17. RYR1 / CACNA1S (Pahaloomuline hüpertermia — anesteesia ohutuskontroll ClinVar ACMG sõelast + rs121918592)
    ryr_c, ryr_g, ryr_s = _count_allele(mm, "rs121918592", "T")
    if (clinvar_res is not None and clinvar_res.get("status") == "ok") or (ryr_c is not None and ryr_c >= 1):
        mh_hits = []
        if clinvar_res is not None and clinvar_res.get("status") == "ok":
            for rec in (clinvar_res.get("acmg_sf_v32_pathogenic", []) + clinvar_res.get("pathogenic_or_likely", [])):
                rg = {g.strip().upper() for g in str(rec.get("gene", "")).split(",")}
                if rg & {"RYR1", "CACNA1S"}:
                    mh_hits.append(rec)
        if mh_hits or (ryr_c is not None and ryr_c >= 1):
            parts_h = [f"{h['gene']} {h['rsid']} ({h['alleles']})" for h in mh_hits[:4]]
            if ryr_c is not None and ryr_c >= 1 and not any("rs121918592" in p for p in parts_h):
                parts_h.append(f"RYR1 rs121918592 ({ryr_g})")
            hit_desc = ", ".join(parts_h)
            dip = "RYR1/CACNA1S patogeenne variant leitud"
            phen = "Pahaloomulise hüpertermia risk (anesteesia!)"
            lvl = "PUNANE"
            et = (
                f"ELUOHTLIK ANESTEESIAHOIATUS! Leitud patogeenne RYR1/CACNA1S variant ({hit_desc}). "
                "VÄLDI inhalatsioonianesteetikume (sevofluraan, desfluraan, isofluraan) ja suktsinüülkoliini — "
                "teavita anestesioloogi enne iga operatsiooni ja kinnita kliinilise geenitestiga!"
            )
            en = (
                f"CRITICAL ANESTHESIA ALERT! Pathogenic RYR1/CACNA1S variant detected ({hit_desc}). "
                "AVOID volatile anesthetics (sevoflurane, desflurane, isoflurane) and succinylcholine — "
                "inform your anesthesiologist before any surgery and confirm with clinical genetic testing!"
            )
            mk = hit_desc
        else:
            dip = "ClinVar sõel puhas (RYR1/CACNA1S)"
            phen = "Tavarisk (testitud variandid puuduvad)"
            lvl = "ROHELINE"
            et = "ClinVar sõel ei tuvastanud patogeenseid RYR1 ega CACNA1S variante (NB: geenikiip ei kata kõiki haruldasi eksoonivariante)."
            en = "No pathogenic RYR1 or CACNA1S variants detected in ClinVar screen (note: genotyping arrays do not cover all rare coding variants)."
            mk = f"ClinVar ACMG täisgenoomi sõel ({clinvar_res.get('build', 'GRCh37')})" if clinvar_res else "panel"
        genes_out.append({
            "gene": "RYR1 / CACNA1S", "diplotype": dip, "phenotype": phen, "alert": lvl,
            "drugs": "Inhalatsioonianesteetikumid (sevofluraan, desfluraan, isofluraan), suktsinüülkoliin",
            "advice_et": et, "advice_en": en, "markers": mk,
        })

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
        f"# {'Pharmacogenomic Medication Card (CPIC v2)' if en else 'Farmakogeneetiline ravimikaart (CPIC v2)'} — {pgx_res['sample_id']}",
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
    """Genereerib prinditava 1-lehelise kakskeelse (ET/EN) CPIC v2 ravimikaardi HTML-ina."""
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
        sub_html = "" if en else f'<div class="en">{html.escape(g["advice_en"])}</div>'
        rows.append(
            f'<tr class="row-{cls}">'
            f'<td><span class="pill pill-{cls}">{html.escape(alert)}</span></td>'
            f'<td><b>{html.escape(g["gene"])}</b><div class="sub">{html.escape(dip)}</div></td>'
            f'<td><b>{html.escape(phen)}</b><div class="sub">{html.escape(mk)}</div></td>'
            f'<td>{html.escape(drugs)}</td>'
            f'<td><div>{html.escape(main_adv)}</div>{sub_html}</td>'
            f'</tr>'
        )
    title_t = f"CPIC v2 Medication Card · {pgx_res['sample_id']}" if en else f"CPIC v2 Ravimikaart · {pgx_res['sample_id']}"
    h1_t = f"Pharmacogenomic Wallet Card (CPIC v2) · {pgx_res['sample_id']}" if en else f"Farmakogeneetiline ravimikaart (CPIC v2) · {pgx_res['sample_id']}"
    meta_t = (
        f"Generated {pgx_res['generated_at'][:10]} · {len(pgx_res['genes'])} checks · Red: {pgx_res['red_count']} · Yellow: {pgx_res['yellow_count']} · Normal: {pgx_res['green_count']}"
        if en else
        f"Pharmacogenomic Wallet Card · Genereeritud {pgx_res['generated_at'][:10]} · {len(pgx_res['genes'])} kontrolli · Punaseid: {pgx_res['red_count']} · Kollaseid: {pgx_res['yellow_count']} · Normis: {pgx_res['green_count']}"
    )
    btn_t = "Print / Save PDF" if en else "Prindi / Salvesta PDF"
    th_row = "<th>Level</th><th>Gene</th><th>Phenotype</th><th>Drugs</th><th>CPIC Guidance</th>" if en else "<th>Tase</th><th>Geen</th><th>Fenotüüp</th><th>Ravimid</th><th>CPIC soovitus (ET / EN)</th>"
    foot_t = (
        "Note: Derived from personal genotyping/imputation data (GRCh37/38). Confirm high-risk prescribing or anesthesia decisions (e.g., oncology, clopidogrel, warfarin, CYP2D6 CNV, RYR1/CACNA1S) with a clinical laboratory test."
        if en else
        "Märkus: põhineb isiklikul DNA-kiibil ja kohalikul imputeeringul (GRCh37/38). Kõrge riskiga ravimi- või anesteesiaotsused (nt onkoloogia, klopidogreel, varfariin, CYP2D6 CNV, RYR1/CACNA1S) kinnitada kliinilise laboritestiga."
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
