"""Kakskeelne lokaliseerimiskiht (--lang et | en) ja vormindusabifunktsioonid. 0 välissõltuvust."""
from __future__ import annotations

from typing import Optional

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

TOPIC_LABELS_ET = TOPIC_LABELS["et"]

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
    "PGS004117": "Type 1 Diabetes (T1D)",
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

POWER_TIER_LABELS = {
    "et": {
        "high": "Kõrge ennustusvõime",
        "moderate": "Mõõdukas ennustusvõime",
        "low": "Madal ennustusvõime",
    },
    "en": {
        "high": "High predictive power",
        "moderate": "Moderate predictive power",
        "low": "Low predictive power",
    },
}


def tr_power_tier(tier: Optional[str], lang: str = "et") -> str:
    key = (tier or "moderate").strip().lower()
    tbl = POWER_TIER_LABELS.get(lang, POWER_TIER_LABELS["et"])
    return tbl.get(key, tbl["moderate"])


SEX_EN = {"Mees (XY)": "Male (XY)", "Naine (XX)": "Female (XX)", "Määramata": "Undetermined"}
ALERT_EN = {"PUNANE": "RED", "KOLLANE": "YELLOW", "ROHELINE": "GREEN"}
STATUS_EN = {
    "kõrge": "high",
    "tähelepanu": "attention",
    "soodne": "favorable",
    "neutraalne": "neutral",
    "info": "info",
}
ZYG_EN = {
    "homosügoot (2/2)": "homozygote (2/2)",
    "kandja / het (1/2)": "carrier / het (1/2)",
    "hemisügoot": "hemizygote",
    "homosügootne ALT (2/2)": "homozygous ALT (2/2)",
    "heterosügootne (1/2)": "heterozygous (1/2)",
    "homosügootne REF (0/2)": "homozygous REF (0/2)",
    "hemisügootne ALT": "hemizygous ALT",
    "hemisügootne REF": "hemizygous REF",
    "puudu": "missing",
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
    "ABCG2": "Rosuvastatin (with SLCO1B1), allopurinol (gout)",
    "CYP2C9": "Warfarin, ibuprofen, celecoxib, meloxicam, flurbiprofen",
    "VKORC1": "Warfarin (vitamin K antagonists)",
    "CYP4F2": "Warfarin (dose modifier alongside CYP2C9 & VKORC1)",
    "CYP2B6": "Efavirenz, sertraline, bupropion, methadone",
    "CYP2D6": "Codeine, tramadol, tricyclic antidepressants, tamoxifen, ondansetron",
    "DPYD": "5-fluorouracil (5-FU), capecitabine",
    "TPMT / NUDT15": "Azathioprine, mercaptopurine, thioguanine",
    "UGT1A1": "Irinotecan, atazanavir (and bilirubin metabolism)",
    "CYP3A5": "Tacrolimus",
    "NAT2": "Isoniazid, hydralazine, sulfonamides (sulfasalazine), caffeine acetylation",
    "G6PD": "Rasburicase, primaquine, dapsone",
    "HLA-B*57:01 / *58:01": "Abacavir, allopurinol",
    "MT-RNR1": "Gentamicin, streptomycin, amikacin (aminoglycosides)",
    "RYR1 / CACNA1S": "Volatile anesthetics (sevoflurane, desflurane, isoflurane), succinylcholine",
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
    "Madal ABCG2 funktsioon (kõrge rosuvastatiini tase)": "Poor Function (high rosuvastatin exposure)",
    "Vähenenud ABCG2 funktsioon": "Decreased Function",
    "Normaalne ABCG2 funktsioon": "Normal Function",
    "Kõrge varfariinitundlikkus": "High Warfarin Sensitivity",
    "Mõõdukas varfariinitundlikkus": "Moderate Warfarin Sensitivity",
    "Tavaline varfariinitundlikkus": "Normal Warfarin Sensitivity",
    "Vähenenud CYP4F2 aktiivsus (kõrgem varfariiniannus)": "Reduced CYP4F2 Activity (higher warfarin dose)",
    "Kergelt vähenenud CYP4F2 aktiivsus (+5–10% varfariin)": "Slightly Reduced CYP4F2 Activity (+5–10% warfarin)",
    "Normaalne CYP4F2 aktiivsus": "Normal CYP4F2 Activity",
    "Aeglane atsetüülija (Slow)": "Slow Acetylator",
    "Vahepealne atsetüülija (Intermediate)": "Intermediate Acetylator",
    "Kiire atsetüülija (Rapid)": "Rapid Acetylator",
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
    "Pahaloomulise hüpertermia risk (anesteesia!)": "Malignant Hyperthermia Susceptibility (anesthesia!)",
    "Tavarisk (testitud variandid puuduvad)": "Normal Risk (no pathogenic variants in screen)",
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
        ("ClinVar sõel puhas (RYR1/CACNA1S)", "ClinVar screen clear (RYR1/CACNA1S)"),
        ("RYR1/CACNA1S patogeenne variant leitud", "RYR1/CACNA1S pathogenic variant detected"),
        ("(VÄLDI abakaviiri!)", "(AVOID abacavir!)"),
        ("(VÄLDI allopurinooli — SJS/TEN nahareaktsiooni risk!)", "(AVOID allopurinol — SJS/TEN skin reaction risk!)"),
    )
    out = dip
    for a, b in reps:
        out = out.replace(a, b)
    return out


GENE_LABELS_EN = {
    "ABCG2 Q141K (podagra / rosuvastatiin)": "ABCG2 Q141K (gout / rosuvastatin)",
    "ABO O-alleel proxy (rs687289)": "ABO O-allele proxy (rs687289)",
    "ACTN3 R577X (jõud vs vastupidavus)": "ACTN3 R577X (power vs endurance)",
    "C9orf72 (GWAS tipp)": "C9orf72 (GWAS lead)",
    "C9orf72 (haplotüübi tag)": "C9orf72 (haplotype tag)",
    "CYP1A2 *1F (kofeiini lagundamise kiirus)": "CYP1A2 *1F (caffeine metabolism speed)",
    "CYP2C19 *17 (ülikiire metaboliseerija)": "CYP2C19 *17 (ultrarapid metabolizer)",
    "CYP2C19 *2 (aeglane metaboliseerija)": "CYP2C19 *2 (poor metabolizer)",
    "CYP2C19 *3 (aeglane metaboliseerija)": "CYP2C19 *3 (poor metabolizer)",
    "CYP2C9 *2 (varfariin / NSAID)": "CYP2C9 *2 (warfarin / NSAID)",
    "CYP2C9 *3 (varfariin / NSAID)": "CYP2C9 *3 (warfarin / NSAID)",
    "CYP2R1 rs10741657 (D-vitamiini tase)": "CYP2R1 rs10741657 (vitamin D level)",
    "CYP3A5 *3 (takroliimus)": "CYP3A5 *3 (tacrolimus)",
    "DHCR7 rs12785878 (D-vitamiini tase)": "DHCR7 rs12785878 (vitamin D level)",
    "F2 G20210A (protrombiin)": "F2 G20210A (prothrombin)",
    "F5 Leiden (trombofiilia)": "F5 Leiden (thrombophilia)",
    "FUT2 / RhD? (RHD ei ole SNP, ABO tag)": "FUT2 / RhD? (RHD is not a SNP, ABO tag)",
    "GC rs2282679 (D-vitamiini tase)": "GC rs2282679 (vitamin D level)",
    "HERC2 rs12913832 (silmavärv)": "HERC2 rs12913832 (eye color)",
    "HFE C282Y (hemokromatoos)": "HFE C282Y (hemochromatosis)",
    "HFE H63D (hemokromatoos)": "HFE H63D (hemochromatosis)",
    "LPA rs10455872 (Lp(a) tase)": "LPA rs10455872 (Lp(a) level)",
    "MCM6/LCT -13910C>T (laktoositaluvus)": "MCM6/LCT -13910C>T (lactose tolerance)",
    "MTHFR C677T (folaadi ainevahetus)": "MTHFR C677T (folate metabolism)",
    "NUDT15 *3 (tiopuriinid)": "NUDT15 *3 (thiopurines)",
    "OR6A2 (koriandri maitse)": "OR6A2 (cilantro taste)",
    "SERPINA1 Pi*S (alfa-1-antitrüpsiin)": "SERPINA1 Pi*S (alpha-1 antitrypsin)",
    "SERPINA1 Pi*Z (alfa-1-antitrüpsiin)": "SERPINA1 Pi*Z (alpha-1 antitrypsin)",
    "SLCO1B1 *5 (statiinide müopaatia)": "SLCO1B1 *5 (statin myopathy)",
    "TAS2R38 (kibeda maitse taju, P49A)": "TAS2R38 (bitter taste perception, P49A)",
    "TCF7L2 rs7903146 (peamine T2D marker)": "TCF7L2 rs7903146 (major T2D marker)",
    "VKORC1 -1639G>A (varfariin)": "VKORC1 -1639G>A (warfarin)",
}


def tr_gene_label(gene: str, lang: str = "et") -> str:
    if lang != "en" or not gene:
        return gene
    return GENE_LABELS_EN.get(gene, gene)


def tr_source(source: str, lang: str = "et") -> str:
    if lang == "en" and source == "PUUDU":
        return "MISSING"
    return source


def tr_pgx_markers(mk: str, lang: str = "et") -> str:
    if lang != "en":
        return mk
    return (
        mk.replace(" sondi", " probes")
        .replace("(PUUDU)", "(MISSING)")
        .replace("ClinVar ACMG täisgenoomi sõel", "ClinVar ACMG whole-genome screen")
    )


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


def fmt_et(val: Optional[float], dec: int = 1, suffix: str = "") -> str:
    return fmt_num(val, dec, suffix, "et")


def fmt_pct_et(pct: Optional[float]) -> str:
    return fmt_pct(pct, "et")


def tr_topic(topic_key: str, lang: str = "et") -> str:
    return TOPIC_LABELS.get(lang, TOPIC_LABELS["et"]).get(topic_key, topic_key)


def tr_pgs_label(model: dict, lang: str = "et") -> str:
    if lang == "en":
        return model.get("label_en") or PGS_LABELS_EN.get(model.get("pgs_id", ""), model.get("label_et", model.get("pgs_id", "")))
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
    "MHC (HLA-DR3/DR4-DQ2/DQ8 ala)": "MHC (HLA-DR3/DR4-DQ2/DQ8 region)",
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
