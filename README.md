# Genoomi-uurija (`genoomi-uurija`)

**100% kohalik, välissõltuvusteta Python 3 genoomianalüüsi tööriist** (GRCh37/hg19 & GRCh38/hg38), mis on kalibreeritud **Põhja- ja Ida-Euroopa ning soome-ugri** (*gnomAD EST, FIN, NFE*) genofondile.

Kõik analüüsid jooksevad **täielikult sinu enda arvutis** ilma ühtegi DNA-faili pilve või välisteenusesse saatmata. Lisapakette (`pip install`) pole vaja — piisab tavalisest **Python 3.9+** paigaldusest.

> **Tähtis:** Tööriist on mõeldud hariduslikuks ja informatiivseks eneseuurimiseks. See **ei ole meditsiiniline diagnoos ega asenda kliinilist geenitesti või arsti nõuannet**.

---

## Põhivõimekused

- **Täielik privaatsus ja kiirus:** töötab 100% võrguvabalt (toor-VCF u 2–4 sekundit, 30M variandiga Beagle-imputeeritud genoom u 50 sekundit).
- **GRCh37 ja GRCh38 tugi (`--build auto`):** tuvastab genoomi versiooni automaatselt VCF päisest või ankur-SNP koordinaatidest (sobib nii geenikiipidele kui ka 30× WGS täisgenoomidele).
- **Kvaliteedikontroll ja homosügootsus (`qc`):** call-rate, soo hindamine, hõredate kromosoomide tuvastus ja kogu genoomi `F_ROH` (nii range 0-het kui 1-het-tolerantne).
- **14 tasakaalustatud elundkonda (`panels`):** **590 kureeritud markerit** (GRCh37 + GRCh38) koos automaatsete kliiniliste tõlgendustega, sh Eesti, soome-ugri (*Finnish Disease Heritage*) ja Ida-Euroopa rajajamutatsioonid (`PAH R408W`, `ATP7B H1069Q`, `GJB2 35delG`, `CFTR`, `HOXB13 G84E`, `CHEK2`, `BRCA1`, `AGA`, `NPHS1`, `AIRE`, `POLG` jt).
- **CPIC farmakogeneetika mootor (`pgx`):** arvutab 12 peamise ravimigeeni (`CYP2C19`, `SLCO1B1`, `CYP2C9`, `VKORC1`, `CYP2D6`, `DPYD`, `TPMT/NUDT15`, `UGT1A1`, `CYP3A5`, `G6PD`, `HLA-B*57:01/*58:01`, `MT-RNR1`) täht-alleelid ja loob **prinditava 1-lehelise ET/EN ravimikaardi** (`pgx_ravimikaart.html`).
- **32 tasakaalustatud PGS Catalogi mudelit (`pgs`):** kardioloogia (7), ainevahetus ja toitumine (7), immuunsus ja liigesed (6), onkoloogia (4 — sh nii rinna- kui eesnäärmevähk), neuroloogia ja uni (4), silmad, seedetrakt ja luustik (4). Kalibreeritud **gnomAD EST, FIN ja NFE** sagedustele (6 859 eeltalletatud sagedust, 100% offline), koos regiooni jaotustega (`MHC/HLA`, `APOE`, `FADS`, `ABCG5/8`) ja `w²` katvuse kontrolliga. Toetab ka suvalisi uusi `PGSxxxxxx` ID-sid PGS Catalogist.
- **Võrguvaba ClinVar-i täisgenoomi sõel (`clinvar`):** 342 330+ (GRCh37) ja 342 345+ (GRCh38) kirjet koos **81 ACMG SF v3.2** kliinilise geeni, muude P/LP, riskifaktorite, ravimivastuse ja kaitsevariantidega ning sisseehitatud `REF/ALT` vahetuse ja 1-bp indeli ankrukaitsega. Värskendatav ühe käsuga (`--update-clinvar`).
- **Päritolu (`ancestry`):** täismahus **ISOGG Y-DNA puu** ja **PhyloTree Build 17 mtDNA puu + rCRS**.
- **Kahe genoomi võrdlus ja pärandumise simulaator (`compare`):** KING-robust sugulusaste (vanem–laps, õde–vend, kauge sugulus, mittesugulased), 590 markeri kõrvutus ja Mendeli pärandumistõenäosused.
- **Laborianalüüside liidestus (`--labs`):** seob vere- ja uriinianalüüsid geenidega ning joonistab raportis automaatsed SVG-ajatrendid (vt näidisfaili `vereanaluusid.naide.json`).
- **Käsureavaba kohalik veebiliides (`ui`):** käivitab kohaliku serveri ainult aadressil `127.0.0.1` (ei paista võrku välja).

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
```

### 2. Kõik analüüsid ühe käsuga (100% võrguvaba)
```bash
python genoomi_analuusaator.py all --vcf tee/genoom.vcf.gz --offline
```
Kui sul on kohalikult Beagle 5.5-ga imputeeritud autosoomide kaust (`imputed_chr1..22.vcf.gz`), lisa `--imputed-dir tee/imputed_beagle`.

Tulemused kirjutatakse kausta `tulemused/` (mis on `.gitignore`-is):
- `tulemused/raport.html` — võrguvaba täisraport (kliinilised tippleiud, CPIC, laborid, 32 PGS mudelit, ClinVar, 590 markeri otsing)
- `tulemused/pgx_ravimikaart.html` — prinditav 1-leheline kakskeelne (ET/EN) CPIC ravimikaart
- `tulemused/clinvar_soel.md`, `tulemused/pgs_kokkuvote.md`, `tulemused/paneelid_kokkuvote.md` ja vastavad `.json` failid

### 3. Üksikud alamkäsud
```bash
# Kuva kõik 14 elundkonnakategooriat
python genoomi_analuusaator.py panels --list-topics

# Filtreeri kindla elundkonna või geeni järgi
python genoomi_analuusaator.py panels --vcf genoom.vcf.gz --topic farmakogeneetika,suda_ja_veresoonkond
python genoomi_analuusaator.py panels --vcf genoom.vcf.gz --gene APOE

# Ainult CPIC ravimikaart või ClinVar sõel
python genoomi_analuusaator.py pgx --vcf genoom.vcf.gz
python genoomi_analuusaator.py clinvar --vcf genoom.vcf.gz
python genoomi_analuusaator.py clinvar --vcf genoom.vcf.gz --update-clinvar

# Kindlad PGS mudelid (toetab ka uusi PGSxxxxxx ID-sid internetist)
python genoomi_analuusaator.py pgs --vcf genoom.vcf.gz --ids PGS012581,PGS002274,PGS000004

# Kahe genoomi võrdlus (sugulusaste + erinevused + pärandumine)
python genoomi_analuusaator.py compare --vcf1 genoom1.vcf.gz --vcf2 genoom2.vcf.gz

# 23andMe v5 stiilis ZIP eksport
python genoomi_analuusaator.py export --vcf genoom.vcf.gz --format 23andme
```

### 4. Oma laborianalüüside lisamine
Kopeeri näidisfail `vereanaluusid.naide.json` nimega `vereanaluusid.json` (on `.gitignore`-is, ei satu kunagi Giti), sisesta enda mõõtmistulemused ja käivita `all` (või anna lipp `--labs minu_laborid.json`).

---

## Kausta struktuur

```text
genoomi-uurija/
├── genoomi_analuusaator.py   # Peamine CLI ja tuummootor (Python 3 stdlib)
├── analuusaator_lisad.py     # CPIC, ClinVar, võrdlus, laborid, HTML ja kohalik UI
├── paneelid.json             # 590 kureeritud markerit 14 elundkonnas (GRCh37 + GRCh38)
├── pgs_mudelid.json          # 32 PGS Catalogi mudeli metaandmed ja regiooni jaotused
├── vereanaluusid.naide.json  # Sünteetiline näidisfail laboritulemuste jaoks
├── pgs_cache/                # 32 PGS mudeli kaalufailid + 6 859 gnomAD EST/FIN/NFE sagedust
├── viited/                   # Pakitud ISOGG Y-DNA, PhyloTree 17 mtDNA + rCRS, ClinVar GRCh37 & GRCh38
├── KUIDAS_KASUTADA.txt       # Lühike eestikeelne kasutusjuhend
├── .gitignore                # Välistab tulemused/, *.vcf*, *.cdoc ja vereanaluusid.json
└── LICENSE                   # MIT litsents
```

---

## English Summary

**Genoomi-uurija** is a zero-dependency, 100% local Python 3 (stdlib-only) personal genome analysis toolkit supporting both **GRCh37/hg19** and **GRCh38/hg38** VCF/VCF.GZ files, calibrated for **Northern & Eastern European / Finno-Ugric** (*gnomAD EST, FIN, NFE*) populations.

It includes VCF QC & `F_ROH`, 590 curated markers across 14 balanced organ systems (including Baltic, Slavic, and Finnish Disease Heritage founder variants), an automated 12-gene CPIC pharmacogenomics engine with printable bilingual wallet card, 32 balanced offline PGS Catalog models with MHC/APOE/FADS LD splits, offline whole-genome ClinVar & ACMG SF v3.2 screening (~342k variants for GRCh37 & GRCh38), full ISOGG Y-DNA and PhyloTree 17 mtDNA haplogroup calling, two-genome KING kinship & Mendelian inheritance comparison, lab-result integration with SVG trend sparklines, and a `127.0.0.1` local web UI (`python genoomi_analuusaator.py ui`).

*Disclaimer: For educational and research purposes only — not a medical diagnosis or clinical genetic test.*

## Litsents

[MIT License](./LICENSE)
