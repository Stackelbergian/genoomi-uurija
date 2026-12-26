# Genoomi-uurija (`genoomi-uurija`)

[![CI](https://github.com/Stackelbergian/genoomi-uurija/actions/workflows/ci.yml/badge.svg)](https://github.com/Stackelbergian/genoomi-uurija/actions/workflows/ci.yml)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)
[![Dependencies: Zero](https://img.shields.io/badge/dependencies-zero%20(stdlib%20only)-brightgreen.svg)](#)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](./LICENSE)

**100% kohalik, välissõltuvusteta Python 3 genoomianalüüsi tööriist** (`VCF`, `23andMe`, `MyHeritage`, `AncestryDNA`, `.zip`/`.gz` · GRCh37/hg19 & GRCh38/hg38 · `--lang et|en`), mis on kalibreeritud **Põhja- ja Ida-Euroopa ning soome-ugri** (*gnomAD EST, FIN, NFE*) genofondile.

Kõik analüüsid jooksevad **täielikult sinu enda arvutis** ilma ühtegi DNA-faili pilve või välisteenusesse saatmata. Lisapakette (`pip install`) pole vaja — piisab tavalisest **Python 3.9+** paigaldusest.

> **Tähtis / Disclaimer:** Tööriist on mõeldud hariduslikuks ja informatiivseks eneseuurimiseks. See **ei ole meditsiiniline diagnoos ega asenda kliinilist geenitesti või arsti nõuannet**.

---

## Eelvaade (sünteetiline `DEMO_01` näidisgenoom)

### Kohalik võrguvaba täisraport (`raport.html`)
![Genoomi-uurija raport — kliinilised tippleiud ja kokkuvõte](docs/screenshot_report.png)

### Laborianalüüside SVG-trendid ja 48 PGS mudelit (`--lang en` režiimis)
![Laborianalüüside SVG trendid ja polügeensed riskiskoorid](docs/screenshot_pgs_labs.png)

### Big Five (OCEAN) polügeenne isiksuseprofiil — inline SVG radar ja spektriribad (`--lang en`)
![Big Five OCEAN polügeenne isiksuseprofiil](docs/screenshot_ocean.png)

### Prinditav 1-leheline kakskeelne CPIC ravimikaart (`pgx_ravimikaart.html`)
![Prinditav kakskeelne CPIC ravimikaart](docs/screenshot_pgx_card.png)

---

## Toetatud DNA-failivormingud (automaatne tuvastus)

Anna lihtsalt fail lipuga `-i` / `--input` (või `--vcf`) — vorming ja genoomi versioon tuvastatakse automaatselt:

| Vorming / Teenus | Laiendid | Märkused |
|---|---|---|
| **VCF / WGS / Geenivaramu / Geenikiip** | `.vcf`, `.vcf.gz`, `.zip` | Täielik GRCh37 & GRCh38 tugi, `GT`/`GP`/`DS` tugi + Beagle 5.5 imputeeritud kaust |
| **23andMe** | `.txt`, `.tsv`, `.txt.gz`, `.zip` | Automaatne tuvastus (sh pakitud `.zip` otse 23andMe-st), MT rCRS kontroll |
| **MyHeritage / FTDNA** | `.csv`, `.csv.gz`, `.zip` | Jutumärkidega CSV tugi, `--` puuduvate kõnede käsitlemine |
| **AncestryDNA** | `.txt`, `.txt.gz`, `.zip` | 5-veeruline `allele1`/`allele2` tugi, kromosoomide `23/24/26 → X/Y/MT` teisendus |

> Kahe genoomi võrdlus (`compare`) toetab ka **ristvorminguid** (nt VCF vs 23andMe või MyHeritage vs AncestryDNA).

---

## Põhivõimekused

- **Täielik privaatsus ja kiirus:** töötab 100% võrguvabalt (toor-VCF või 23andMe/MyHeritage fail u 2–5 sekundit; 30M variandiga Beagle-imputeeritud genoom u 50 sekundit).
- **Kakskeelne režiim (`--lang et` / `--lang en`):** kõik raportid (`raport.html`, `pgx_ravimikaart.html`/`.md`, `pgs_kokkuvote.md`, `paneelid_kokkuvote.md`, `clinvar_soel.md`, `vordlus_raport.html`/`.md`) ja kohalik veebiliides toetavad nii eesti kui inglise keelt koos keelepõhise numbrivormindusega.
- **GRCh37 ja GRCh38 tugi (`--build auto`):** tuvastab genoomi versiooni automaatselt päisest või ankur-SNP koordinaatidest (sobib nii tarbijatestidele, geenikiipidele kui ka 30× WGS täisgenoomidele).
- **Kvaliteedikontroll ja homosügootsus (`qc`):** call-rate, soo hindamine, hõredate kromosoomide tuvastus ja kogu genoomi `F_ROH` (range 0-het ja 1-het-tolerantne).
- **17 tasakaalustatud elundkonda (`panels`):** **700 kureeritud markerit** (GRCh37 + GRCh38) koos **101** automaatse kliinilise/informatiivse tõlgendusega, sh Eesti, soome-ugri (*Finnish Disease Heritage*) ja Ida-Euroopa rajajamutatsioonid (`PAH R408W`, `ATP7B H1069Q`, `GJB2 35delG`, `CFTR`, `HOXB13 G84E`, `CHEK2`, `BRCA1`, `SOD1 D90A`, `AGA`, `NPHS1`, `AIRE`, `POLG` jt), **naiste reproduktiivtervise ja günekoloogia paneel** (`naiste_reproduktiivtervis`), **neurodegeneratsiooni ja aju vananemise paneel** (`neurodegeneratsioon`: Alzheimer/dementsus `BIN1`/`CD33`/`APOE`/`TREM2`, Parkinson/LBD `GBA1 E326K`/`T369M`/`SNCA`/`TMEM175`/`LRRK2`, FTD/tauopaatiad `MAPT H1/H2`/`TMEM106B`/`GRN`, ALS `SOD1 D90A`/`C9orf72` haplotüübi tag/`UNC13A`/`KIF5A`/`CFAP410`, MS `IL7R`/`IL2RA`/`CD58` ja `PRNP M129V`) ning **Big Five (OCEAN) isiksusejoonte paneel** (`isiksusejooned_ocean`: `WSCD2`, `PCDH15`, `FOXP2`, `CRHR1`, `MAD1L1`, `BMAL1`, `RASA1`, `KATNAL2`, `OXTR`, `BDNF`, `COMT` jt — neutraalse, mittedeterministliku raamistusega).
- **CPIC farmakogeneetika mootor (`pgx`):** arvutab 12 peamise ravimigeeni (`CYP2C19`, `SLCO1B1`, `CYP2C9`, `VKORC1`, `CYP2D6`, `DPYD`, `TPMT/NUDT15`, `UGT1A1`, `CYP3A5`, `G6PD`, `HLA-B*57:01/*58:01`, `MT-RNR1`) täht-alleelid ja loob **prinditava 1-lehelise kakskeelse (ET/EN) ravimikaardi** (`pgx_ravimikaart.html`).
- **48 tasakaalustatud PGS-mudelit (`pgs`):** kardioloogia (7), ainevahetus ja toitumine (7), immuunsus, kilpnääre ja liigesed (7), onkoloogia (6), **neuroloogia ja neurodegeneratsioon (8 — Alzheimer `PGS004116`, Parkinson `PGS004924`, dementsus `PGS001827`, hulgiskleroos `PGS001831`, ALS `ALS_GWAS15`, Lewy kehakeste dementsus `LBD_GWAS5`, unetus ja kronotüüp)**, silmad, seedetrakt ja luustik (4), **naiste tervis ja günekoloogia (4)** ning **isiksusejooned Big Five / OCEAN (5 — avatus `OCEAN_O_GWAS`, kohusetundlikkus `OCEAN_C_GWAS`, ekstravertsus `OCEAN_E_GWAS`, sõbralikkus `OCEAN_A_GWAS`, neurootilisus `PGS002561`) koos inline-SVG radardiagrammi ja spektriribadega raportis**. Kalibreeritud **gnomAD EST, FIN ja NFE** sagedustele (8 812 eeltalletatud sagedust, 100% offline nii GRCh37 kui GRCh38 peal), koos regiooni jaotustega (`MHC/HLA`, `APOE`, `FADS`, `ABCG5/8`), `HLA/LD` märgisega, **sooteadlike `XX`/`XY` kontekstimärgistega**, kordusekspansioonide (`C9orf72`, `HTT`) ja tagasihoidliku SNP-päritavuse (`h²_SNP ≈ 5–15%`) teaduslike märkustega ning `w²` katvuse kontrolliga.
- **Võrguvaba ClinVar-i täisgenoomi sõel (`clinvar`):** 342 330+ (GRCh37) ja 342 345+ (GRCh38) kirjet koos **81 ACMG SF v3.2** kliinilise geeni, muude P/LP, riskifaktorite, ravimivastuse ja kaitsevariantidega ning sisseehitatud `REF/ALT` vahetuse ja 1-bp indeli ankrukaitsega. Värskendatav ühe käsuga (`--update-clinvar`).
- **Päritolu (`ancestry`):** täismahus **ISOGG Y-DNA puu** ja **PhyloTree Build 17 mtDNA puu + rCRS**.
- **Kahe genoomi võrdlus ja pärandumise simulaator (`compare`):** KING-robust sugulusaste, 700 markeri kõrvutus ja Mendeli pärandumistõenäosused (töötab ka eri failivormingute vahel).
- **Laborianalüüside liidestus (`--labs`):** seob vere- ja uriinianalüüsid geenidega ning joonistab raportis automaatsed SVG-ajatrendid (vt näidisfaili `vereanaluusid.naide.json`).
- **Käsureavaba kohalik veebiliides (`ui`):** käivitab kohaliku serveri ainult aadressil `127.0.0.1` koos reaalajas keelevalikuga (`ET` / `EN`).

---

## Kiirkäivitus

Klooni repositoorium ja ava kaust:

```bash
git clone https://github.com/Stackelbergian/genoomi-uurija.git
cd genoomi-uurija
```

### 1. Käsureavaba veebiliides brauseris (lihtsaim viis)
```bash
python genoomi_analuusaator.py ui
# või inglise keeles:
python genoomi_analuusaator.py ui --lang en
```

### 2. Kõik analüüsid ühe käsuga (100% võrguvaba)
```bash
# VCF / WGS fail:
python genoomi_analuusaator.py all -i tee/genoom.vcf.gz --offline

# 23andMe / MyHeritage / AncestryDNA fail (sh .zip):
python genoomi_analuusaator.py all -i tee/genome_23andme.zip --offline
python genoomi_analuusaator.py all -i tee/MyHeritage_raw_dna_data.csv --offline
python genoomi_analuusaator.py all -i tee/AncestryDNA.txt --offline

# Ingliskeelne raport (--lang en):
python genoomi_analuusaator.py all -i tee/genome_23andme.zip --offline --lang en
```
Kui sul on kohalikult Beagle 5.5-ga imputeeritud autosoomide kaust (`imputed_chr1..22.vcf.gz`), lisa `--imputed-dir tee/imputed_beagle`.

Tulemused kirjutatakse kausta `tulemused/` (mis on `.gitignore`-is):
- `tulemused/raport.html` — võrguvaba täisraport (kliinilised tippleiud, CPIC, laborid, 48 PGS mudelit + Big Five SVG profiil, ClinVar, 700 markeri otsing)
- `tulemused/pgx_ravimikaart.html` — prinditav 1-leheline kakskeelne (ET/EN) CPIC ravimikaart
- `tulemused/clinvar_soel.md`, `tulemused/pgs_kokkuvote.md`, `tulemused/paneelid_kokkuvote.md` ja vastavad `.json` failid

### 3. Üksikud alamkäsud
```bash
# Kuva kõik 17 elundkonnakategooriat (ET või EN)
python genoomi_analuusaator.py panels --list-topics
python genoomi_analuusaator.py panels --list-topics --lang en

# Filtreeri kindla elundkonna või geeni järgi
python genoomi_analuusaator.py panels -i genoom.vcf.gz --topic neurodegeneratsioon,isiksusejooned_ocean,naiste_reproduktiivtervis
python genoomi_analuusaator.py panels -i genoom.vcf.gz --gene APOE

# Ainult CPIC ravimikaart või ClinVar sõel
python genoomi_analuusaator.py pgx -i genome_23andme.zip --lang en
python genoomi_analuusaator.py clinvar -i genoom.vcf.gz
python genoomi_analuusaator.py clinvar -i genoom.vcf.gz --update-clinvar

# Kindlad PGS mudelid (toetab ka uusi PGSxxxxxx ID-sid internetist)
python genoomi_analuusaator.py pgs -i genoom.vcf.gz --ids PGS012581,PGS002274,PGS000004

# Kahe genoomi võrdlus (toetab ka ristvorminguid, nt VCF vs 23andMe)
python genoomi_analuusaator.py compare --input1 genoom1.vcf.gz --input2 genoom2_23andme.txt

# 23andMe v5 stiilis ZIP eksport
python genoomi_analuusaator.py export -i genoom.vcf.gz --format 23andme
```

### 4. Oma laborianalüüside lisamine
Kopeeri näidisfail `vereanaluusid.naide.json` nimega `vereanaluusid.json` (on `.gitignore`-is, ei satu kunagi Giti), sisesta enda mõõtmistulemused ja käivita `all` (või anna lipp `--labs minu_laborid.json`).

### 5. Automaattestide käivitamine
```bash
python -m unittest discover -s tests -v
```

---

## Kausta struktuur

```text
genoomi-uurija/
├── genoomi_analuusaator.py   # Peamine CLI ja tuummootor (Python 3 stdlib)
├── analuusaator_formaadid.py # Universaalne DNA-lugeja (VCF/23andMe/MyHeritage/Ancestry) + ET/EN i18n
├── analuusaator_lisad.py     # CPIC, ClinVar, võrdlus, laborid, HTML ja kohalik veebiliides
├── paneelid.json             # 700 kureeritud markerit 17 elundkonnas (GRCh37 + GRCh38)
├── pgs_mudelid.json          # 48 PGS mudeli metaandmed, soospetsiifika, OCEAN ja regiooni jaotused
├── vereanaluusid.naide.json  # Sünteetiline näidisfail laboritulemuste jaoks
├── pgs_cache/                # 48 PGS mudeli kaalufailid (GRCh37 + GRCh38) + 8 812 gnomAD EST/FIN/NFE sagedust
├── viited/                   # Pakitud ISOGG Y-DNA, PhyloTree 17 mtDNA + rCRS, ClinVar GRCh37 & GRCh38
├── tests/test_analyzer.py    # Automaattestid (stdlib unittest — kõik vormingud, GRCh37/38, ET/EN, UI)
├── docs/                     # Sünteetilised DEMO_01 ekraanipildid
├── .github/workflows/ci.yml  # GitHub Actions CI (Linux Python 3.10/3.12/3.13 + Windows Python 3.12)
├── KUIDAS_KASUTADA.txt       # Lühike eestikeelne kasutusjuhend
├── .gitignore                # Välistab tulemused/, *.vcf*, *.cdoc ja vereanaluusid.json
└── LICENSE                   # MIT litsents
```

---

## English Quick Start & Overview

**Genoomi-uurija** is a zero-dependency, 100% local Python 3 (stdlib-only) personal genome analysis toolkit supporting **VCF / VCF.GZ** (GRCh37 & GRCh38), **23andMe** (`.txt` / `.zip`), **MyHeritage / FTDNA** (`.csv` / `.zip`), and **AncestryDNA** (`.txt` / `.zip`), calibrated for **Northern & Eastern European / Finno-Ugric** (*gnomAD EST, FIN, NFE*) populations.

```bash
# Launch local browser UI in English (127.0.0.1 only)
python genoomi_analuusaator.py ui --lang en

# Run full offline analysis in English on 23andMe, MyHeritage, AncestryDNA, or VCF
python genoomi_analuusaator.py all -i path/to/genome_23andme.zip --offline --lang en

# Compare two genomes across formats (e.g., VCF vs 23andMe)
python genoomi_analuusaator.py compare --input1 genome1.vcf.gz --input2 genome2.txt --lang en

# Run the automated test suite (0 external dependencies)
python -m unittest discover -s tests -v
```

Key modules:
- **QC & ROH (`qc`)**: call rate, sex inference, sparse chromosome detection, strict & tolerant `F_ROH`.
- **700 Curated Markers across 17 Organ Systems (`panels`)**: GRCh37 + GRCh38, including Baltic, Slavic, and Finnish Disease Heritage founder variants plus dedicated panels for **Women's Reproductive & Gynecological Health** (`naiste_reproduktiivtervis`), **Neurodegeneration & Brain Aging** (`neurodegeneratsioon`: Alzheimer's/dementia, Parkinson's/LBD `GBA1 E326K`/`T369M`/`TMEM175`/`SNCA`, FTD/tauopathies `MAPT H1/H2`/`TMEM106B`/`GRN`, ALS incl. Nordic `SOD1 D90A`, `C9orf72` founder tag, `UNC13A`, `KIF5A`, MS, and `PRNP M129V`), and **Personality Traits (Big Five / OCEAN)** (`isiksusejooned_ocean`: curated GWAS & temperament markers with neutral non-deterministic framing).
- **12-Gene CPIC Pharmacogenomics (`pgx`)**: star-allele calling + printable 1-page bilingual (EN/ET) wallet card (`pgx_ravimikaart.html`).
- **48 Offline Polygenic Risk Score Models (`pgs`)**: gnomAD EST/FIN/NFE calibrated (8,812 pre-resolved AFs; 100% offline in both GRCh37 & GRCh38) across 8 groups — including **Neurology & Neurodegeneration** (Alzheimer's, Parkinson's, All-Cause Dementia `PGS001827`, Multiple Sclerosis `PGS001831`, ALS `ALS_GWAS15`, Lewy Body Dementia `LBD_GWAS5`, Insomnia, Chronotype — with explicit repeat-expansion caveats for `C9orf72`/`HTT`), **Women's Health & Gynecology**, and all 5 **Big Five (OCEAN) Personality Traits** (`OCEAN_O_GWAS`, `OCEAN_C_GWAS`, `OCEAN_E_GWAS`, `OCEAN_A_GWAS`, `PGS002561` — rendered with an inline pure-SVG pentagon radar chart, diverging spectrum bars, and explicit `h²_SNP ≈ 5–15%` non-deterministic caveats).
- **Offline Whole-Genome ClinVar & ACMG SF v3.2 (`clinvar`)**: ~342k GRCh37 & GRCh38 variants with REF/ALT swap and 1-bp deletion anchor protection.
- **Ancestry (`ancestry`)**: full ISOGG Y-DNA tree & PhyloTree Build 17 mtDNA + rCRS.
- **Kinship & Inheritance (`compare`)**: cross-format KING kinship estimator & Mendelian offspring simulator.
- **Lab Integration (`--labs`)**: links blood/urine biomarkers to genes with inline SVG trend sparklines.

*Disclaimer: For educational and research purposes only — not a medical diagnosis or clinical genetic test.*

## Litsents

[MIT License](./LICENSE)
