# Genoomi-uurija (`genoomi-uurija` v4.0)

[![CI](https://github.com/Stackelbergian/genoomi-uurija/actions/workflows/ci.yml/badge.svg)](https://github.com/Stackelbergian/genoomi-uurija/actions/workflows/ci.yml)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)
[![Dependencies: Zero](https://img.shields.io/badge/dependencies-zero%20(stdlib%20only)-brightgreen.svg)](#)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](./LICENSE)

**100% kohalik, välissõltuvusteta Python 3 genoomianalüüsi pakett ja tööriist** (`VCF` sh multi-sample `--sample`, `23andMe`, `MyHeritage`, `AncestryDNA`, `.zip`/`.gz` · GRCh37/hg19 & GRCh38/hg38 + GRCh38 imputeering · `--lang et|en`), mis keskendub **100% puhtale DNA-analüüsile** ning on kalibreeritud **Põhja- ja Ida-Euroopa ning soome-ugri** (*gnomAD EST, FIN, NFE*) genofondile.

Kõik analüüsid jooksevad **täielikult sinu enda arvutis** ilma ühtegi DNA-faili pilve või välisteenusesse saatmata. Lisapakette pole vaja — piisab tavalisest **Python 3.9+** paigaldusest (valikuliselt paigaldatav ka käsuga `pip install --no-deps -e .`, mis loob konsoolikäsurea `genoomi-uurija`).

> **Tähtis / Disclaimer:** Tööriist on mõeldud hariduslikuks ja informatiivseks eneseuurimiseks. See **ei ole meditsiiniline diagnoos ega asenda kliinilist geenitesti või arsti nõuannet**.

---

## Eelvaade (sünteetiline `DEMO_01` näidisgenoom)

### Kohalik võrguvaba täisraport (`raport.html`)
![Genoomi-uurija raport — kliinilised tippleiud ja kokkuvõte](docs/screenshot_report.png)

### Avatud PGS skoorid (49 mudelit): mõjutavad tipp-geenid (`ΔZ`), ennustusvõime ja suhteline risk (`OR`)
![Avatud PGS skoorid ja mõjutavad tipp-geenid](docs/screenshot_pgs_drivers.png)

### HLA ja autoimmuunhaiguste mehaaniline süvaanalüüs (haplotüüpide koostoimed ja epistaas)
![HLA ja autoimmuunhaiguste mehaaniline süvaanalüüs](docs/screenshot_hla_autoimmune.png)

### Big Five (OCEAN) polügeenne isiksuseprofiil — inline SVG radar ja spektriribad (`--lang en`)
![Big Five OCEAN polügeenne isiksuseprofiil](docs/screenshot_ocean.png)

### Päritolu v2 — võrguvaba autosoomne AIM populatsioonisarnasus (440 markerit, `--lang en`)
![Päritolu v2 — autosoomne AIM populatsioonisarnasus](docs/screenshot_ancestry.png)

### Prinditav 1-leheline kakskeelne CPIC v2 ravimikaart (`pgx_ravimikaart.html`)
![Prinditav kakskeelne CPIC v2 ravimikaart](docs/screenshot_pgx_card.png)

---

## Toetatud DNA-failivormingud (automaatne tuvastus)

Anna lihtsalt fail lipuga `-i` / `--input` (või `--vcf`) — vorming ja genoomi versioon tuvastatakse automaatselt:

| Vorming / Teenus | Laiendid | Märkused |
|---|---|---|
| **VCF / WGS / Geenivaramu / Geenikiip** | `.vcf`, `.vcf.gz`, `.zip` | Täielik GRCh37 & GRCh38 tugi, `GT`/`GP`/`DS`, **multi-sample VCF `--sample <PROOV>`** tugi + Beagle / TOPMed imputeeritud kaust (GRCh37 & GRCh38) |
| **23andMe** | `.txt`, `.tsv`, `.txt.gz`, `.zip` | Automaatne tuvastus (sh pakitud `.zip` otse 23andMe-st), MT rCRS kontroll |
| **MyHeritage / FTDNA** | `.csv`, `.csv.gz`, `.zip` | Jutumärkidega CSV tugi, `--` puuduvate kõnede käsitlemine |
| **AncestryDNA** | `.txt`, `.txt.gz`, `.zip` | 5-veeruline `allele1`/`allele2` tugi, kromosoomide `23/24/26 → X/Y/MT` teisendus |

> Kahe genoomi võrdlus (`compare`) toetab ka **ristvorminguid** (nt VCF vs 23andMe või MyHeritage vs AncestryDNA).

---

## Põhivõimekused (v4.0 — 100% puhas geneetika)

- **Lahtipakitud 49 polügeenset riskiskoori (`pgs` — PGS "musta kasti" avamine):** ükski skoor ei piirdu pelgalt protsentiiliribaga! Iga 49 mudeli juures arvutatakse ja kuvatakse:
  1. **Täpne SNP- ja geenipõhine Z-skoori dekompositsioon ($\Delta Z_i$):** $\sum_i \Delta Z_i = Z_{\text{est}}$, võrguvaba HGNC geenisümbolite sidumine (`viited/pgs_gene_map.json.gz`) ning interaktiivne avatav vaade (**`↑ Skoori tõstvad variandid sinu genoomis`** ja **`↓ Skoori langetavad / kaitsvad variandid`** koos sinu genotüübi, EST sageduse ja $\Delta Z$ panusega).
  2. **Suhteline risk rahvastiku keskmise suhtes (`OR vs keskmine`) / oodatav nihe ja ennustusvõime märgis:** haigusmudelitel relatiivne šansisuhe (koos **MHC-LD kaitsega**, mis väldib aheldusplokkidest moonutatud naivset eksponentsiaalset ekstrapolatsiooni) ning kvantitatiivsetel/neutraalsetel tunnustel füüsiline nihe + mudeli ennustusvõime (`Kõrge / Mõõdukas / Madal ennustusvõime` · `AUC` / `R²`).
- **Mehaaniline HLA haplotüüpide koostoime ja autoimmuunhaiguste võtmegeenide süvaanalüüs (`hla_autoimmune`):**
  1. **1. tüüpi diabeet (T1D · Sharp/Oram GRS2 HLA-DR/DQ koostoime + võtmegeenid):** hindab mittelineaarset `HLA-DR3-DQ2.5 × HLA-DR4-DQ8` trans-heterodimeeri sünergiat (`OR ≈ 16–25×`), domineerivat `HLA-DR15-DQ6.2` kaitset (`OR ≈ 0,04`, ~25× kaitse!) ning mitte-HLA võtmegeene (`INS rs689`, `PTPN22`, `IL2RA`, `CTLA4`, `IFIH1`, `SH2B3`, `TYK2`, `BACH2`, `HLA-A*02:01`) + mitte-MHC `PGS004117` tausta.
  2. **Tsöliaakia (`HLA-DQ2.5 / DQ8 / DQ2.2` Monsuuri haplotüübireegel + `SH2B3` / `BACH2`):** eristab täpselt lubavaid haplotüüpe või välistab tsöliaakia >99% tõenäosusega `DQ2/DQ8` negatiivsuse korral.
  3. **Anküloseeriv spondüliit (`HLA-B*27 × ERAP1 × IL23R` epistaatiline triaad):** selgitab `ERAP1` peptiidi-trimmimise epistaasi (toimib riskina ainult `HLA-B*27` positiivsuse korral!) + `IL23R` Arg381Gln kaitset.
  4. **Reumatoidartriit (`HLA-DRB1` Shared Epitope + `PTPN22` + `STAT4` + `CTLA4` + `TYK2`).**
  5. **Psoriaas (`HLA-C*06:02 × ERAP1` + `IL23R` + `TRAF3IP2` + `TYK2`).**
  6. **Sclerosis multiplex (`HLA-DRB1*15:01` vs kaitsev `HLA-A*02:01` + `IL7R` + `IL2RA` + `TYK2`),** tuues esile `DR15-DQ6.2` antagonistliku pleiotroopia (~3× kõrgem MS risk vs ~25× kaitse T1D vastu!).
- **Interaktiivne võrguvaba raport (`raport.html` v4):** kleepuv ülanavigatsiooniriba sektsioonilinkidega, manuaalne **Hele/Tume režiimi lüliti** (`localStorage`), PGS otsing (sh draivergeenide järgi!) + rühmafilter + **"Peida vastassoo (XX/XY) mudelid"** + **"Ava/sulge kõik detailid"** ning **1-klõpsuga CSV eksport** nii PGS kui paneelitabelile (100% kliendipoolne `Blob`, 0 välisteeki).
- **Kakskeelne režiim (`--lang et` / `--lang en` — 100% puhas inglise keel):** kõik **711 kureeritud markerit**, kõik PGS draiverivaated ja HLA süvaanalüüsi kaardid sisaldavad täielikku ingliskeelset lokaliseeringut — null eestikeelset leket `--lang en` raportites!
- **CPIC v2 farmakogeneetika mootor (`pgx` — 17 ravimikontrolli):** `CYP2C19`, `SLCO1B1`, `ABCG2`, `CYP2C9`, `VKORC1`, `CYP4F2` (koos kombineeritud varfariinimärkusega), `CYP2B6`, `CYP2D6`, `DPYD`, `TPMT/NUDT15`, `UGT1A1`, `CYP3A5`, `NAT2`, `G6PD`, `HLA-B*57:01/*58:01`, `MT-RNR1` ning **`RYR1 / CACNA1S` pahaloomulise hüpertermia anesteesiaohutus** otse võrguvabast ClinVar ACMG sõelast + prinditav 1-leheline kakskeelne ravimikaart (`pgx_ravimikaart.html`).
- **Päritolu v2 (`ancestry`):** täismahus **ISOGG Y-DNA puu nii GRCh37 (hg19) kui GRCh38 (hg38)** peal (`91 742` chrY markerit), **PhyloTree Build 17 mtDNA + rCRS** ning **võrguvaba autosoomne AIM populatsioonisarnasuse paneel** (`440` markerit üle 9 gnomAD viitepopulatsiooni: `EST`, `FIN`, `NFE_NW`, `NFE_SE`, `ASJ`, `EAS`, `SAS`, `AFR`, `AMR`) koos inline-SVG graafikuga.
- **Kahe genoomi võrdlus v2 (`compare`):** KING-robust sugulusaste, kureeritud markerite kõrvutus, Mendeli pärandumise simulaator, **kogu genoomi võrguvaba ClinVar paari retsessiivse kandluse sõel (`--carrier-screen`, vaikimisi sees)**, CPIC kõrvutus ning valikuline **`--pgs`** polügeensete skooride kõrvutus.
- **Võrguvaba ClinVar + ACMG SF v3.2 (`clinvar`):** 342 330+ (GRCh37) ja 342 345+ (GRCh38) varianti, toetab ka GRCh37 & GRCh38 imputeeritud kromosoome (`--include-imputed`) ning värskendust käsuga `--update-clinvar`.
- **Käsureavaba kohalik veebiliides (`ui` v4):** töötab ainult aadressil `127.0.0.1` — kohalik failivalija (`/api/browse`) ja lohistamisega DNA-faili laadimine (`/api/upload` ajutisse kausta väljaspool Giti).

---

## Kiirkäivitus

Klooni repositoorium (valikuliselt paigalda `genoomi-uurija` käsk):

```bash
git clone https://github.com/Stackelbergian/genoomi-uurija.git
cd genoomi-uurija

# Valikuline: paigalda käsureakäsk `genoomi-uurija` (0 välissõltuvust):
pip install --no-deps -e .
```
*(Kõik olemasolevad `python genoomi_analuusaator.py ...` ja `python -m genoomi_uurija ...` käsud töötavad ka ilma `pip install`-ita!)*

### 1. Käsureavaba veebiliides brauseris (lihtsaim viis)
```bash
python genoomi_analuusaator.py ui
# või inglise keeles:
python genoomi_analuusaator.py ui --lang en
```

### 2. Kõik analüüsid ühe käsuga (100% võrguvaba)
```bash
# VCF / WGS fail (sh mitme prooviga perekonna/trio VCF --sample lipuga):
python genoomi_analuusaator.py all -i tee/genoom.vcf.gz --offline
python genoomi_analuusaator.py all -i tee/trio.vcf.gz --sample PROOV_2 --offline

# 23andMe / MyHeritage / AncestryDNA fail (sh .zip):
python genoomi_analuusaator.py all -i tee/genome_23andme.zip --offline
python genoomi_analuusaator.py all -i tee/MyHeritage_raw_dna_data.csv --offline
python genoomi_analuusaator.py all -i tee/AncestryDNA.txt --offline

# Ingliskeelne raport (--lang en — 100% native English):
python genoomi_analuusaator.py all -i tee/genome_23andme.zip --offline --lang en
```
Kui sul on Beagle 5.5 või TOPMed imputeeritud autosoomide kaust (`imputed_chr1..22.vcf.gz` või `chr1..22.dose.vcf.gz`, nii GRCh37 kui GRCh38!), lisa `--imputed-dir tee/imputed_beagle`.

Tulemused kirjutatakse kausta `tulemused/` (mis on `.gitignore`-is):
- `tulemused/raport.html` — interaktiivne võrguvaba täisraport v4 (navigatsiooniriba, hele/tume teema, CPIC v2, 49 lahtipakitud PGS mudelit + ΔZ draiverid + Big Five SVG, HLA & autoimmuunhaiguste 6 kaarti, Päritolu v2 AIM SVG, ClinVar, 711 markeri otsing + CSV eksport)
- `tulemused/pgx_ravimikaart.html` — prinditav 1-leheline kakskeelne (ET/EN) CPIC v2 ravimikaart (17 kontrolli)
- `tulemused/hla_autoimmuun.json` — mehaaniline 6 HLA & autoimmuunhaiguse haplotüüpide ja võtmegeenide raport
- `tulemused/clinvar_soel.md`, `tulemused/pgs_kokkuvote.md`, `tulemused/paneelid_kokkuvote.md`, `tulemused/paritolu_kokkuvote.md` ja vastavad `.json` failid

### 3. Üksikud alamkäsud
```bash
# Kuva kõik 17 elundkonnakategooriat (ET või EN)
python genoomi_analuusaator.py panels --list-topics --lang en

# Filtreeri elundkonna või geeni järgi
python genoomi_analuusaator.py panels -i genoom.vcf.gz --topic neurodegeneratsioon,isiksusejooned_ocean,naiste_reproduktiivtervis
python genoomi_analuusaator.py panels -i genoom.vcf.gz --gene INS

# 49 lahtipakitud PGS mudelit + HLA & autoimmuunhaiguste süvaanalüüs
python genoomi_analuusaator.py pgs -i genoom.vcf.gz --offline --lang en

# CPIC v2 ravimikaart, ClinVar sõel ja Päritolu v2 (Y-DNA GRCh37/38 + mtDNA + AIM)
python genoomi_analuusaator.py pgx -i genome_23andme.zip --lang en
python genoomi_analuusaator.py ancestry -i genoom_grch38.vcf.gz --lang en
python genoomi_analuusaator.py clinvar -i genoom.vcf.gz --include-imputed
python genoomi_analuusaator.py clinvar -i genoom.vcf.gz --update-clinvar

# Kahe genoomi võrdlus v2 (KING + täisgenoomi ClinVar paari kandlussõel + CPIC + valikuline --pgs)
python genoomi_analuusaator.py compare --input1 genoom1.vcf.gz --input2 genoom2_23andme.txt --pgs

# 23andMe v5 stiilis ZIP eksport ja automaattestid
python genoomi_analuusaator.py export -i genoom.vcf.gz --format 23andme
python -m unittest discover -s tests -v
```

---

## Kausta struktuur (v4.0 modulaarne pakett)

```text
genoomi-uurija/
├── pyproject.toml               # Standardne Pythoni pakett (0 sõltuvust, `genoomi-uurija` CLI)
├── genoomi_uurija/              # Puhas stdlib-pakett (13 loogilist moodulit)
│   ├── __init__.py              # Versioon (4.0.0), DATA_DIR ja automaatse DNA-faili tuvastuse abid
│   ├── __main__.py              # `python -m genoomi_uurija` käiviti
│   ├── cli.py                   # Paneelide hindamine, Markdown ja peamine CLI dispatcher
│   ├── formats.py               # VCF (--sample), 23andMe, MyHeritage, AncestryDNA, GRCh37/38 imputeering, QC/ROH
│   ├── i18n.py                  # Kakskeelne ET/EN lokaliseerimiskiht
│   ├── pgx.py                   # CPIC v2 (17 kontrolli sh CYP2B6, CYP4F2, ABCG2, NAT2, RYR1/CACNA1S)
│   ├── pgs.py                   # 49 PGS mudelit, täpne ΔZ dekompositsioon, OR/SD + MHC-LD kaitse, Big Five SVG
│   ├── hla_autoimmune.py        # Mehaaniline HLA haplotüüpide (T1D, tsöliaakia, AS, RA, PsO, MS) süvaanalüüs
│   ├── clinvar.py               # Võrguvaba 342k+ ClinVar & ACMG SF v3.2 (GRCh37 & GRCh38)
│   ├── ancestry.py              # ISOGG Y-DNA (GRCh37 + GRCh38), PhyloTree 17 mtDNA, 440 AIM + SVG
│   ├── compare.py               # Kahe genoomi võrdlus v2: KING, paari ClinVar kandlussõel, CPIC & PGS
│   ├── report_html.py           # Interaktiivne raport.html v4 (lahtipakitud PGS + HLA kaardid + tume/hele teema)
│   └── web_ui.py                # Kohalik 127.0.0.1 veebiliides (/api/browse, /api/upload)
├── genoomi_analuusaator.py      # Tagasiühilduv juurkäiviti ja avalikud re-ekspordid
├── analuusaator_formaadid.py    # Tagasiühilduv shim -> genoomi_uurija.formats & i18n
├── analuusaator_lisad.py        # Tagasiühilduv shim -> genoomi_uurija.*
├── paneelid.json                # 711 kureeritud markerit 17 elundkonnas (100% ET + EN, GRCh37 + GRCh38)
├── pgs_mudelid.json             # 49 PGS mudeli metaandmed, ennustusvõime, OR/SD ja regiooni jaotused
├── pgs_cache/                   # 49 PGS mudeli kaalufailid (GRCh37 + GRCh38) + gnomAD EST/FIN/NFE sagedused
├── viited/                      # ISOGG Y-DNA (hg19 + hg38), PhyloTree 17 + rCRS, 440 AIM, PGS geenikaart, ClinVar
├── tests/test_analyzer.py       # Automaattestid (stdlib unittest)
├── .github/workflows/ci.yml     # GitHub Actions CI (Linux Python 3.10/3.12/3.13 + Windows + OPSEC kontroll)
└── LICENSE                      # MIT litsents
```

---

## English Quick Start & Overview

**Genoomi-uurija v4.0** is a zero-dependency, 100% local, **100% pure-genetics** Python 3.9+ (stdlib-only) modular personal genome analysis package supporting **VCF / multi-sample VCF (`--sample`)** (GRCh37 & GRCh38, incl. GRCh38 Beagle/TOPMed imputation), **23andMe** (`.txt` / `.zip`), **MyHeritage / FTDNA** (`.csv` / `.zip`), and **AncestryDNA** (`.txt` / `.zip`), calibrated for **Northern & Eastern European / Finno-Ugric** (*gnomAD EST, FIN, NFE*) populations.

```bash
# Optional zero-dependency editable install (registers `genoomi-uurija` CLI)
pip install --no-deps -e .

# Launch local browser UI in English (127.0.0.1 only — with drag-and-drop DNA upload & native file picker)
python genoomi_analuusaator.py ui --lang en

# Run full offline pure-DNA analysis in 100% native English
python genoomi_analuusaator.py all -i path/to/genome_23andme.zip --offline --lang en

# Select a specific sample from a multi-sample family/trio VCF
python genoomi_analuusaator.py all -i path/to/family_trio.vcf.gz --sample CHILD_01 --offline --lang en

# Compare two genomes with whole-genome offline ClinVar couple carrier screening & side-by-side PGS
python genoomi_analuusaator.py compare --input1 partner1.vcf.gz --input2 partner2_23andme.txt --pgs --lang en

# Run the automated stdlib test suite
python -m unittest discover -s tests -v
```

Key capabilities in **v4.0**:
- **Unboxed 49 Polygenic Risk Scores**: exact per-SNP Z-score contribution decomposition ($\sum_i \Delta Z_i = Z_{\text{est}}$) mapped offline to HGNC gene symbols (`viited/pgs_gene_map.json.gz`), interactive expandable Top-5 score-increasing / score-decreasing variant tables per model, relative odds vs population average (`OR/SD` with **MHC-LD inflation guard**) or quantitative trait shift, and predictive power badges (`AUC` / `R²`).
- **Mechanistic HLA Haplotype Interaction & Key-Gene Dissector (`#hla-autoimmune`)**: non-linear `HLA-DR3-DQ2.5 × HLA-DR4-DQ8` trans-heterodimer synergy vs dominant `HLA-DR15-DQ6.2` protection + `INS`/`PTPN22`/`IL2RA`/`CTLA4`/`IFIH1`/`SH2B3`/`TYK2`/`BACH2` in **Type 1 Diabetes**; Monsuur `HLA-DQ2.5/DQ8/DQ2.2` exclusion/permissiveness in **Celiac Disease**; `HLA-B*27 × ERAP1 × IL23R` epistasis in **Ankylosing Spondylitis**; `HLA-DRB1` Shared Epitope in **Rheumatoid Arthritis**; `HLA-C*06:02 × ERAP1` in **Psoriasis**; and `HLA-DRB1*15:01` vs protective `HLA-A*02:01` (highlighting `DR15-DQ6.2` pleiotropy) in **Multiple Sclerosis**.
- **CPIC v2 (17 Pharmacogenetic Checks) & Compare v2**: `CYP2C19`, `SLCO1B1`, `ABCG2`, `CYP2C9`, `VKORC1`, `CYP4F2`, `CYP2B6`, `CYP2D6`, `DPYD`, `TPMT/NUDT15`, `UGT1A1`, `CYP3A5`, `NAT2`, `G6PD`, `HLA-B*57:01/*58:01`, `MT-RNR1`, and `RYR1/CACNA1S` Malignant Hyperthermia safety card, plus whole-genome offline ClinVar couple recessive carrier screening.
- **Ancestry v2**: 440-SNP offline autosomal AIM panel across 9 gnomAD reference populations with inline SVG affinity chart + full GRCh37 & GRCh38 ISOGG Y-DNA and PhyloTree 17 mtDNA calling.

*Disclaimer: For educational and research purposes only — not a medical diagnosis or clinical genetic test.*

## Litsents

[MIT License](./LICENSE)
