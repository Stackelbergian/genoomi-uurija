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

### Laborianalüüside SVG-trendid ja 32 PGS mudelit (`--lang en` režiimis)
![Laborianalüüside SVG trendid ja polügeensed riskiskoorid](docs/screenshot_pgs_labs.png)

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
- **14 tasakaalustatud elundkonda (`panels`):** **590 kureeritud markerit** (GRCh37 + GRCh38) koos automaatsete kliiniliste tõlgendustega, sh Eesti, soome-ugri (*Finnish Disease Heritage*) ja Ida-Euroopa rajajamutatsioonid (`PAH R408W`, `ATP7B H1069Q`, `GJB2 35delG`, `CFTR`, `HOXB13 G84E`, `CHEK2`, `BRCA1`, `AGA`, `NPHS1`, `AIRE`, `POLG` jt).
- **CPIC farmakogeneetika mootor (`pgx`):** arvutab 12 peamise ravimigeeni (`CYP2C19`, `SLCO1B1`, `CYP2C9`, `VKORC1`, `CYP2D6`, `DPYD`, `TPMT/NUDT15`, `UGT1A1`, `CYP3A5`, `G6PD`, `HLA-B*57:01/*58:01`, `MT-RNR1`) täht-alleelid ja loob **prinditava 1-lehelise kakskeelse (ET/EN) ravimikaardi** (`pgx_ravimikaart.html`).
- **32 tasakaalustatud PGS Catalogi mudelit (`pgs`):** kardioloogia (7), ainevahetus ja toitumine (7), immuunsus ja liigesed (6), onkoloogia (4 — sh nii rinna- kui eesnäärmevähk), neuroloogia ja uni (4), silmad, seedetrakt ja luustik (4). Kalibreeritud **gnomAD EST, FIN ja NFE** sagedustele (6 859 eeltalletatud sagedust, 100% offline), koos regiooni jaotustega (`MHC/HLA`, `APOE`, `FADS`, `ABCG5/8`), `HLA/LD` märgisega ja `w²` katvuse kontrolliga.
- **Võrguvaba ClinVar-i täisgenoomi sõel (`clinvar`):** 342 330+ (GRCh37) ja 342 345+ (GRCh38) kirjet koos **81 ACMG SF v3.2** kliinilise geeni, muude P/LP, riskifaktorite, ravimivastuse ja kaitsevariantidega ning sisseehitatud `REF/ALT` vahetuse ja 1-bp indeli ankrukaitsega. Värskendatav ühe käsuga (`--update-clinvar`).
- **Päritolu (`ancestry`):** täismahus **ISOGG Y-DNA puu** ja **PhyloTree Build 17 mtDNA puu + rCRS**.
- **Kahe genoomi võrdlus ja pärandumise simulaator (`compare`):** KING-robust sugulusaste, 590 markeri kõrvutus ja Mendeli pärandumistõenäosused (töötab ka eri failivormingute vahel).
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
- `tulemused/raport.html` — võrguvaba täisraport (kliinilised tippleiud, CPIC, laborid, 32 PGS mudelit, ClinVar, 590 markeri otsing)
- `tulemused/pgx_ravimikaart.html` — prinditav 1-leheline kakskeelne (ET/EN) CPIC ravimikaart
- `tulemused/clinvar_soel.md`, `tulemused/pgs_kokkuvote.md`, `tulemused/paneelid_kokkuvote.md` ja vastavad `.json` failid

### 3. Üksikud alamkäsud
```bash
# Kuva kõik 14 elundkonnakategooriat (ET või EN)
python genoomi_analuusaator.py panels --list-topics
python genoomi_analuusaator.py panels --list-topics --lang en

# Filtreeri kindla elundkonna või geeni järgi
python genoomi_analuusaator.py panels -i genoom.vcf.gz --topic farmakogeneetika,suda_ja_veresoonkond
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
├── paneelid.json             # 590 kureeritud markerit 14 elundkonnas (GRCh37 + GRCh38)
├── pgs_mudelid.json          # 32 PGS Catalogi mudeli metaandmed ja regiooni jaotused
├── vereanaluusid.naide.json  # Sünteetiline näidisfail laboritulemuste jaoks
├── pgs_cache/                # 32 PGS mudeli kaalufailid + 6 859 gnomAD EST/FIN/NFE sagedust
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
- **590 Curated Markers across 14 Organ Systems (`panels`)**: GRCh37 + GRCh38, including Baltic, Slavic, and Finnish Disease Heritage founder variants.
- **12-Gene CPIC Pharmacogenomics (`pgx`)**: star-allele calling + printable 1-page bilingual (EN/ET) wallet card (`pgx_ravimikaart.html`).
- **32 Offline PGS Catalog Models (`pgs`)**: gnomAD EST/FIN/NFE calibrated with MHC/HLA, APOE, FADS, and ABCG5/8 LD splits and `w²` coverage diagnostics.
- **Offline Whole-Genome ClinVar & ACMG SF v3.2 (`clinvar`)**: ~342k GRCh37 & GRCh38 variants with REF/ALT swap and 1-bp deletion anchor protection.
- **Ancestry (`ancestry`)**: full ISOGG Y-DNA tree & PhyloTree Build 17 mtDNA + rCRS.
- **Kinship & Inheritance (`compare`)**: cross-format KING kinship estimator & Mendelian offspring simulator.
- **Lab Integration (`--labs`)**: links blood/urine biomarkers to genes with inline SVG trend sparklines.

*Disclaimer: For educational and research purposes only — not a medical diagnosis or clinical genetic test.*

## Litsents

[MIT License](./LICENSE)
