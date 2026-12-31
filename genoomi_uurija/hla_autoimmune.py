"""Mehaaniline HLA haplotüüpide koostoime (epistaasi) ja autoimmuunhaiguste võtmegeenide süvaanalüüs (v4.0).

Erinevalt lineaarsest polügeensest skoorist (kus MHC-piirkonna aheldusplokid võivad Z-skoori kunstlikult
võimendada ja kus mittelineaarsed trans-heterodimeerid või epistaatilised tingimused lähevad kaotsi),
hindab see moodul 6 klassikalist HLA-seoselist seisundit mehaaniliselt:
  1. 1. tüüpi diabeet (T1D): Sharp/Oram GRS2 stiilis HLA-DR3-DQ2.5 × HLA-DR4-DQ8 trans-heterodimeeri sünergia
     vs domineeriv HLA-DR15-DQ6.2 kaitse + INS, PTPN22, IL2RA, CTLA4, IFIH1, SH2B3, TYK2, BACH2, HLA-A*02:01.
  2. Tsöliaakia: Monsuuri HLA-DQ2.5 / DQ8 / DQ2.2 / DQ7.5 haplotüübireegel (>99% välistusvõime negatiivsetel).
  3. Anküloseeriv spondüliit: HLA-B*27 × ERAP1 peptiidi-trimmimise epistaas × IL23R Arg381Gln kaitse.
  4. Reumatoidartriit: HLA-DRB1 Shared Epitope + PTPN22 + STAT4 + CTLA4 + TYK2.
  5. Psoriaas: HLA-C*06:02 × ERAP1 epistaas + IL23R + TRAF3IP2 + TYK2.
  6. Sclerosis multiplex: HLA-DRB1*15:01 vs kaitsev HLA-A*02:01 + IL7R + IL2RA + TYK2 + DR15-DQ6.2 pleiotroopia.
"""
from __future__ import annotations

import datetime as dt
import html
from typing import Any, Optional

from .formats import BASES, is_palindromic, revcomp
from .i18n import fmt_num, fmt_pct, tr_source

# Kõik tag_allele väärtused on kontrollitud GRCh37/GRCh38 päriahela (forward strand) ja gnomAD EUR/EST
# alleelisageduste vastu (nt rs3135388 ref=A ~14% EUR = HLA-DRB1*15:01; rs2476601 ref=A ~11-14% EUR = PTPN22 Trp620).
HLA_TAG_SPECS: dict[str, dict[str, str]] = {
    # MHC Class II & Class I tags (chr6)
    "rs2187668": {"ref": "C", "alt": "T", "tag": "T", "label": "HLA-DR3-DQ2.5 (DQA1*05:01-DQB1*02:01)"},
    "rs7454108": {"ref": "T", "alt": "C", "tag": "C", "label": "HLA-DQ8 (DQA1*03-DQB1*03:02)"},
    "rs660895": {"ref": "A", "alt": "G", "tag": "G", "label": "HLA-DRB1*04:01 (Shared Epitope / DR4)"},
    "rs6910071": {"ref": "A", "alt": "G", "tag": "G", "label": "HLA-DRB1*04:01 SE tag 2"},
    "rs2073044": {"ref": "C", "alt": "T", "tag": "T", "label": "HLA-DRB1 RA lead tag"},
    "rs3135388": {"ref": "A", "alt": "G", "tag": "A", "label": "HLA-DR15-DQ6.2 (DRB1*15:01-DQB1*06:02)"},
    "rs9271366": {"ref": "G", "alt": "A", "tag": "G", "label": "HLA-DRB1*15:01 tag 2"},
    "rs2395182": {"ref": "G", "alt": "T", "tag": "T", "label": "HLA-DQ2.2 component 1 (Monsuur)"},
    "rs7775228": {"ref": "T", "alt": "C", "tag": "C", "label": "HLA-DQ2.2 component 2 (Monsuur)"},
    "rs4713586": {"ref": "A", "alt": "G", "tag": "G", "label": "HLA-DQ2.2 exclusion (DQ9.2)"},
    "rs4639334": {"ref": "G", "alt": "A", "tag": "A", "label": "HLA-DQ7.5 (DQA1*05:05-DQB1*03:01)"},
    "rs4349859": {"ref": "G", "alt": "A", "tag": "A", "label": "HLA-B*27 (EUR tag 1)"},
    "rs116488202": {"ref": "C", "alt": "T", "tag": "T", "label": "HLA-B*27 (EUR tag 2)"},
    "rs4406273": {"ref": "G", "alt": "A", "tag": "A", "label": "HLA-C*06:02 (EUR gold-standard tag)"},
    "rs10484554": {"ref": "C", "alt": "T", "tag": "T", "label": "HLA-C*06:02 tag 2"},
    "rs12191877": {"ref": "C", "alt": "T", "tag": "T", "label": "HLA-C*06:02 tag 3"},
    "rs2975033": {"ref": "G", "alt": "A", "tag": "A", "label": "HLA-A*02:01"},
    # Key non-HLA mechanistic loci
    "rs689": {"ref": "A", "alt": "T", "tag": "T", "label": "INS (-23HphI / VNTR Class I risk)"},
    "rs2476601": {"ref": "A", "alt": "G", "tag": "A", "label": "PTPN22 (Arg620Trp -> Trp620 risk)"},
    "rs12722495": {"ref": "T", "alt": "C", "tag": "C", "label": "IL2RA (CD25 protective haplotype)"},
    "rs2104286": {"ref": "T", "alt": "C", "tag": "C", "label": "IL2RA (CD25 protective variant)"},
    "rs3087243": {"ref": "G", "alt": "A", "tag": "G", "label": "CTLA4 (CT60 risk allele)"},
    "rs35667974": {"ref": "T", "alt": "C", "tag": "C", "label": "IFIH1 (Ile923Val protective)"},
    "rs1990760": {"ref": "C", "alt": "T", "tag": "T", "label": "IFIH1 (Ala946Thr -> Thr946 risk)"},
    "rs3184504": {"ref": "T", "alt": "C", "tag": "T", "label": "SH2B3 (Arg262Trp -> Trp262 risk)"},
    "rs34536443": {"ref": "G", "alt": "C", "tag": "C", "label": "TYK2 (Pro1104Ala protective)"},
    "rs3757247": {"ref": "C", "alt": "T", "tag": "T", "label": "BACH2 (T-reg autoimmune risk)"},
    "rs30187": {"ref": "T", "alt": "C", "tag": "T", "label": "ERAP1 (Lys528Arg -> Lys528 active trimmer)"},
    "rs27044": {"ref": "G", "alt": "C", "tag": "G", "label": "ERAP1 (Gln730Glu -> Gln730 active trimmer)"},
    "rs17482078": {"ref": "C", "alt": "T", "tag": "T", "label": "ERAP1 (Arg725Gln -> Gln725 protective)"},
    "rs11209026": {"ref": "G", "alt": "A", "tag": "A", "label": "IL23R (Arg381Gln protective)"},
    "rs7574865": {"ref": "T", "alt": "G", "tag": "T", "label": "STAT4 (RA/autoimmune risk)"},
    "rs6920220": {"ref": "G", "alt": "A", "tag": "A", "label": "TNFAIP3 (6q23 RA risk)"},
    "rs33980500": {"ref": "C", "alt": "T", "tag": "T", "label": "TRAF3IP2 (Asp10Asn psoriasis/PsA risk)"},
    "rs6897932": {"ref": "C", "alt": "T", "tag": "T", "label": "IL7R (Thr244Ile -> Ile244 protective)"},
    "rs2300747": {"ref": "A", "alt": "G", "tag": "G", "label": "CD58 (MS protective enhancer)"},
}

TIER_LABELS = {
    "et": {
        "high": "Kõrgenenud geneetiline eelsoodumus",
        "moderate": "Mõõdukas / kandluse taust",
        "baseline": "Tavapärane rahvastiku baastase",
        "protected": "Kaitsev / madal geneetiline risk",
        "excluded": "Geneetiliselt >99% välistatud",
        "incomplete": "Osaline HLA katvus",
        "missing": "HLA tag-markerid puuduvad",
    },
    "en": {
        "high": "Elevated genetic predisposition",
        "moderate": "Moderate / permissive carrier",
        "baseline": "Typical population baseline",
        "protected": "Protective / low genetic risk",
        "excluded": "Genetically >99% excluded",
        "incomplete": "Incomplete HLA tag coverage",
        "missing": "HLA tag markers missing",
    },
}


def _extract_aligned_alleles(m: Optional[dict[str, Any]], rsid: str) -> tuple[Optional[list[str]], str, str]:
    if not m or m.get("source") == "PUUDU":
        return None, "—", "PUUDU"
    raw = str(m.get("alleles") or "").strip().upper()
    src = str(m.get("source") or "RAW")
    if not raw or raw in ("—", "./.", ".|.", "--", "00"):
        return None, "—", "PUUDU"
    if "/" in raw:
        obs = [a.strip() for a in raw.split("/") if a.strip() in BASES]
    elif "|" in raw:
        obs = [a.strip() for a in raw.split("|") if a.strip() in BASES]
    elif len(raw) == 2 and set(raw) <= BASES:
        obs = [raw[0], raw[1]]
    else:
        return None, raw, src
    if len(obs) != 2:
        return None, raw, src

    spec = HLA_TAG_SPECS.get(rsid)
    ref_b = str(m.get("ref") or (spec["ref"] if spec else "")).upper()
    alt_b = str(m.get("alt") or (spec["alt"] if spec else "")).upper()
    if len(ref_b) == 1 and len(alt_b) == 1 and ref_b in BASES and alt_b in BASES:
        exp = {ref_b, alt_b}
        oset = set(obs)
        if not oset.issubset(exp) and not is_palindromic(ref_b, alt_b):
            rc_exp = {revcomp(ref_b), revcomp(alt_b)}
            if oset.issubset(rc_exp):
                obs = [revcomp(a) for a in obs]
    return obs, f"{obs[0]}/{obs[1]}", src


def _call_tag(mm: dict[str, dict[str, Any]], rsid: str, override_tag: Optional[str] = None) -> tuple[Optional[int], str, str]:
    """Tagastab `(tag_koopiad_0_1_2, joondatud_genotüüp, allikas)`."""
    obs, gt_s, src = _extract_aligned_alleles(mm.get(rsid), rsid)
    if obs is None:
        return None, gt_s, src
    tag = (override_tag or HLA_TAG_SPECS[rsid]["tag"]).upper()
    return sum(1 for a in obs if a == tag), gt_s, src


def _call_tag_with_fallback(mm: dict[str, dict[str, Any]], primary_rsid: str, fallback_rsids: tuple[str, ...] = ()) -> tuple[Optional[int], str, str, str]:
    c, gt, src = _call_tag(mm, primary_rsid)
    if c is not None:
        return c, gt, src, primary_rsid
    for fb in fallback_rsids:
        if fb in HLA_TAG_SPECS:
            c2, gt2, src2 = _call_tag(mm, fb)
            if c2 is not None:
                return c2, gt2, src2, fb
    return None, "—", "PUUDU", primary_rsid


def _make_gene_row(
    mm: dict[str, dict[str, Any]],
    gene: str,
    rsid: str,
    target_allele: str,
    polarity: str,
    role_et: str,
    role_en: str,
    effect_2_et: str,
    effect_1_et: str,
    effect_0_et: str,
    effect_2_en: str,
    effect_1_en: str,
    effect_0_en: str,
) -> dict[str, Any]:
    cnt, gt_s, src = _call_tag(mm, rsid, override_tag=target_allele)
    if cnt is None:
        eff_et = "Marker puudub sisendfailist"
        eff_en = "Marker not covered in input file"
        badge = "missing"
    elif cnt >= 2:
        eff_et, eff_en = effect_2_et, effect_2_en
        badge = "risk" if polarity == "risk" else ("prot" if polarity == "protective" else "info")
    elif cnt == 1:
        eff_et, eff_en = effect_1_et, effect_1_en
        badge = "mod" if polarity == "risk" else ("prot" if polarity == "protective" else "info")
    else:
        eff_et, eff_en = effect_0_et, effect_0_en
        badge = "neutral"
    return {
        "gene": gene,
        "rsid": rsid,
        "alleles": gt_s,
        "source": src,
        "target_allele": target_allele,
        "copies": cnt,
        "polarity": polarity,
        "badge": badge,
        "role_et": role_et,
        "role_en": role_en,
        "effect_et": eff_et,
        "effect_en": eff_en,
    }


def _extract_pgs_context(pgs_by_id: dict[str, dict[str, Any]], pgs_id: str) -> Optional[dict[str, Any]]:
    pm = pgs_by_id.get(pgs_id)
    if not pm:
        return None
    sp = pm.get("region_split") or {}
    out_est = sp.get("outside_region_est") or {}
    in_est = sp.get("in_region_est") or {}
    est = pm.get("stats_est") or {}
    return {
        "pgs_id": pgs_id,
        "total_pct_est": est.get("pct"),
        "total_z_est": est.get("z"),
        "non_mhc_pct_est": out_est.get("pct"),
        "non_mhc_z_est": out_est.get("z"),
        "non_mhc_snps": sp.get("outside_region_count"),
        "mhc_pct_est": in_est.get("pct"),
        "mhc_snps": sp.get("in_region_count"),
        "relative_or_non_mhc": pm.get("relative_or_non_mhc"),
    }


def evaluate_hla_autoimmune(
    panel_markers_evaluated: list[dict[str, Any]],
    pgs_res: Optional[dict[str, Any]] = None,
    build: str = "GRCh37",
) -> dict[str, Any]:
    """Hindab 6 HLA-seoselise autoimmuunhaiguse mehaanilist haplotüüpide koostoimet ja võtmegeene."""
    mm = {str(m["rsid"]): m for m in (panel_markers_evaluated or []) if m.get("rsid")}
    pgs_by_id = {str(m["pgs_id"]): m for m in ((pgs_res or {}).get("models") or []) if m.get("pgs_id")}
    sample_id = (pgs_res or {}).get("sample_id") or "PROOV"

    # Jagatud HLA haplotüüpide kõned
    dr3_c, dr3_gt, dr3_src = _call_tag(mm, "rs2187668")  # HLA-DR3-DQ2.5
    dq8_c, dq8_gt, dq8_src = _call_tag(mm, "rs7454108")  # HLA-DR4-DQ8
    dr0401_c, dr0401_gt, dr0401_src, dr0401_rs = _call_tag_with_fallback(mm, "rs660895", ("rs6910071",))
    dr15_c, dr15_gt, dr15_src, dr15_rs = _call_tag_with_fallback(mm, "rs3135388", ("rs9271366",))
    a0201_c, a0201_gt, a0201_src, a0201_rs = _call_tag_with_fallback(mm, "rs2975033")
    b27_c, b27_gt, b27_src, b27_rs = _call_tag_with_fallback(mm, "rs4349859", ("rs116488202",))
    c0602_c, c0602_gt, c0602_src, c0602_rs = _call_tag_with_fallback(mm, "rs4406273", ("rs10484554", "rs12191877"))

    cards: list[dict[str, Any]] = []

    # =========================================================================
    # KAART 1: 1. tüüpi diabeet (T1D · Sharp/Oram GRS2 HLA-DR/DQ + võtmegeenid)
    # =========================================================================
    t1d_trans_het = False
    t1d_dr15_prot = False
    if dr3_c is None and dq8_c is None and dr15_c is None:
        t1d_tier = "missing"
        t1d_call_et = "HLA-DR/DQ markerid puuduvad sisendfailist"
        t1d_call_en = "HLA-DR/DQ tag markers missing in input"
        t1d_mech_et = "1. tüüpi diabeedi HLA-DR3-DQ2.5, DR4-DQ8 ja DR15-DQ6.2 tag-SNP-id ei ole selles failis kaetud."
        t1d_mech_en = "Type 1 diabetes HLA-DR3-DQ2.5, DR4-DQ8, and DR15-DQ6.2 tag SNPs are not covered in this file."
        t1d_or_str_et = "—"
        t1d_or_str_en = "—"
    else:
        n3 = dr3_c or 0
        n4 = dq8_c or 0
        n15 = dr15_c or 0
        miss_t1d = [
            lbl for lbl, val in (("DR3-DQ2.5", dr3_c), ("DR4-DQ8", dq8_c), ("DR15-DQ6.2", dr15_c))
            if val is None
        ]
        dr4_sub_et = f" (sh DRB1*04:01 {dr0401_rs}={dr0401_gt})" if dr0401_c is not None and n4 >= 1 else ""
        dr4_sub_en = f" (incl. DRB1*04:01 {dr0401_rs}={dr0401_gt})" if dr0401_c is not None and n4 >= 1 else ""

        if n3 >= 1 and n4 >= 1:
            t1d_trans_het = True
            t1d_tier = "high"
            t1d_or_str_et = "OR ≈ 16–25× vs neutraalne HLA"
            t1d_or_str_en = "OR ≈ 16–25× vs neutral HLA"
            t1d_call_et = f"HLA-DR3-DQ2.5 + DR4-DQ8 sünergistlik trans-heterosügoot ESINEB{dr4_sub_et}"
            t1d_call_en = f"Synergistic HLA-DR3-DQ2.5 + DR4-DQ8 trans-heterozygote PRESENT{dr4_sub_en}"
            dr15_tail_et = "Domineeriva kaitsva DR15-DQ6.2 tag-marker on katmata." if dr15_c is None else "Domineeriv kaitsev DR15-DQ6.2 haplotüüp puudub."
            dr15_tail_en = "Dominant protective DR15-DQ6.2 tag was not assessed." if dr15_c is None else "Dominant protective DR15-DQ6.2 is absent."
            t1d_mech_et = (
                "Kõrge riskiga DR3/DR4 trans-heterodimeer ESINEB: DQA1*05:01 (DR3-lt) ja DQB1*03:02 (DR4-lt) moodustavad "
                "antigeeni esitlevatel rakkudel mittelineaarse sünergistliku trans-heterodimeeri (Sharp/Oram GRS2 OR ≈ 16–25×, "
                f"ületades üksiku alleeli liidetud mõju). {dr15_tail_et}"
            )
            t1d_mech_en = (
                "High-risk DR3/DR4 trans-heterodimer PRESENT: DQA1*05:01 (from DR3) pairs in trans with DQB1*03:02 (from DR4) "
                "to form a synergistic diabetogenic MHC-II heterodimer (Sharp/Oram GRS2 OR ≈ 16–25×, far exceeding additive effects). "
                f"{dr15_tail_en}"
            )
        elif n15 >= 1:
            t1d_dr15_prot = True
            t1d_tier = "protected"
            if n3 == 0 and n4 == 0:
                t1d_or_str_et = "OR ≈ 0,04 (~25× domineeriv kaitse!)"
                t1d_or_str_en = "OR ≈ 0.04 (~25× dominant protection!)"
                if dr3_c == 0 and dq8_c == 0:
                    t1d_call_et = f"Domineeriv kaitsev HLA-DR15-DQ6.2 ({n15} koopia{'t' if n15 > 1 else ''}) · DR3/DR4 puuduvad"
                    t1d_call_en = f"Dominant protective HLA-DR15-DQ6.2 ({n15} cop{'ies' if n15 > 1 else 'y'}) · DR3/DR4 absent"
                    t1d_mech_et = (
                        "Kõrge riskiga DR3/DR4 trans-heterodimeer PUUDUB ning esineb domineeriv kaitsev HLA-DR15-DQ6.2 "
                        "(DRB1*15:01-DQB1*06:02) haplotüüp (OR ≈ 0,04 ehk ~25× madalam T1D risk võrreldes neutraalse baasiga!). "
                        "DQ6.2 seob insuliini epitoope stabiilselt tüümuses, tagades tugeva tsentraalse T-rakkude tolerantsi."
                    )
                    t1d_mech_en = (
                        "High-risk DR3/DR4 trans-heterodimer is ABSENT and dominant protective HLA-DR15-DQ6.2 "
                        "(DRB1*15:01-DQB1*06:02) is PRESENT (OR ≈ 0.04, ~25× protection vs neutral baseline!). "
                        "DQ6.2 binds proinsulin epitopes tightly in the thymus, enforcing central T-cell tolerance."
                    )
                else:
                    miss_r = "/".join(lbl for lbl, val in (("DR3-DQ2.5", dr3_c), ("DR4-DQ8", dq8_c)) if val is None)
                    t1d_call_et = f"Domineeriv kaitsev HLA-DR15-DQ6.2 ({n15} koopia{'t' if n15 > 1 else ''}) · {miss_r} katmata"
                    t1d_call_en = f"Dominant protective HLA-DR15-DQ6.2 ({n15} cop{'ies' if n15 > 1 else 'y'}) · {miss_r} not assessed"
                    t1d_mech_et = (
                        f"Esineb domineeriv kaitsev HLA-DR15-DQ6.2 (DRB1*15:01-DQB1*06:02; üksi OR ≈ 0,04 ehk ~25× kaitse!), "
                        f"kuid {miss_r} tag-SNP puudub sisendfailist. DQ6.2 seob insuliini epitoope tüümuses ja annab tugeva T-rakkude tolerantsi."
                    )
                    t1d_mech_en = (
                        f"Dominant protective HLA-DR15-DQ6.2 (DRB1*15:01-DQB1*06:02; alone OR ≈ 0.04, ~25× protection!) is PRESENT, "
                        f"while {miss_r} was not covered in input. DQ6.2 binds proinsulin epitopes tightly in the thymus, enforcing central T-cell tolerance."
                    )
            else:
                which_r = "DR3-DQ2.5" if n3 >= 1 else "DR4-DQ8"
                other_untyped = (dr3_c is None) or (dq8_c is None)
                syn_et = "partner-tag katmata" if other_untyped else "DR3/DR4 trans-sünergia PUUDUB"
                syn_en = "partner risk tag not assessed" if other_untyped else "DR3/DR4 trans-synergy ABSENT"
                t1d_or_str_et = "OR ≈ 0,25–0,50× (DR15-DQ6.2 neutraliseerib riski)"
                t1d_or_str_en = "OR ≈ 0.25–0.50× (DR15-DQ6.2 overrides single risk copy)"
                t1d_call_et = f"{which_r} + domineeriv kaitsev HLA-DR15-DQ6.2 ({syn_et})"
                t1d_call_en = f"{which_r} + dominant protective HLA-DR15-DQ6.2 ({syn_en})"
                t1d_mech_et = (
                    f"Kuigi esineb 1 koopia {which_r}, neutraliseerib teisel kromosoomil paiknev domineeriv kaitsev "
                    "HLA-DR15-DQ6.2 (üksi OR ≈ 0,04, ~25× kaitse!) üksiku riskikoopia mõju "
                    "(Sharp/Oram GRS2 järgi jääb kombineeritud HLA risk alla rahvastiku keskmise)."
                )
                t1d_mech_en = (
                    f"Although 1 copy of {which_r} is present, dominant HLA-DR15-DQ6.2 protection on the homologous "
                    "chromosome (alone OR ≈ 0.04, ~25× protection!) overrides baseline single-copy HLA risk "
                    "(net Sharp/Oram GRS2 HLA odds remain below population average)."
                )
        elif n3 >= 2 or n4 >= 2:
            hom_lbl = "HLA-DR3-DQ2.5 homosügoot (2/2)" if n3 >= 2 else f"HLA-DR4-DQ8 homosügoot (2/2){dr4_sub_et}"
            hom_lbl_en = "HLA-DR3-DQ2.5 homozygote (2/2)" if n3 >= 2 else f"HLA-DR4-DQ8 homozygote (2/2){dr4_sub_en}"
            miss_note_et = f" ({', '.join(miss_t1d)} katmata)" if miss_t1d else ""
            miss_note_en = f" ({', '.join(miss_t1d)} not assessed)" if miss_t1d else ""
            t1d_tier = "high"
            t1d_or_str_et = "OR ≈ 7–11× (ilma DR3×DR4 trans-sünergiata)"
            t1d_or_str_en = "OR ≈ 7–11× (without DR3×DR4 trans-synergy)"
            t1d_call_et = f"{hom_lbl} · DR3/DR4 trans-heterodimeer PUUDUB{miss_note_et}"
            t1d_call_en = f"{hom_lbl_en} · DR3/DR4 trans-heterodimer ABSENT{miss_note_en}"
            dr15_m_et = "DR15-DQ6.2 tag on katmata" if dr15_c is None else "domineeriv kaitsev DR15-DQ6.2 puudub"
            dr15_m_en = "DR15-DQ6.2 was not assessed" if dr15_c is None else "dominant DR15-DQ6.2 protection is absent"
            t1d_mech_et = (
                f"Esineb {hom_lbl} (OR ≈ 7–11× vs neutraalne HLA), kuid kõrgeima riskiga mittelineaarne DR3-DQ2.5 × DR4-DQ8 "
                f"trans-heterodimeer (OR ≈ 16–25×) PUUDUB ({dr15_m_et})."
            )
            t1d_mech_en = (
                f"{hom_lbl_en} detected (OR ≈ 7–11× vs neutral HLA), whereas the highest-risk non-linear DR3-DQ2.5 × DR4-DQ8 "
                f"trans-heterodimer (OR ≈ 16–25×) is ABSENT ({dr15_m_en})."
            )
        elif n3 == 1 or n4 == 1:
            het_lbl = "HLA-DR3-DQ2.5 kandja (1 koopia)" if n3 == 1 else f"HLA-DR4-DQ8 kandja (1 koopia){dr4_sub_et}"
            het_lbl_en = "HLA-DR3-DQ2.5 carrier (1 copy)" if n3 == 1 else f"HLA-DR4-DQ8 carrier (1 copy){dr4_sub_en}"
            t1d_tier = "moderate"
            t1d_or_str_et = "OR ≈ 3,5–4,5× vs neutraalne HLA"
            t1d_or_str_en = "OR ≈ 3.5–4.5× vs neutral HLA"
            if dr3_c is None or dq8_c is None:
                other_r = "DR4-DQ8" if dq8_c is None else "DR3-DQ2.5"
                dr15_s_et = ", DR15-DQ6.2 katmata" if dr15_c is None else ""
                dr15_s_en = ", DR15-DQ6.2 not assessed" if dr15_c is None else ""
                t1d_call_et = f"{het_lbl} · {other_r} katmata{dr15_s_et}"
                t1d_call_en = f"{het_lbl_en} · {other_r} not assessed{dr15_s_en}"
                t1d_mech_et = (
                    f"Esineb {het_lbl}, kuid {other_r} tag-SNP puudub sisendfailist — seetõttu ei saa sünergistlikku "
                    "DR3-DQ2.5 × DR4-DQ8 trans-heterodimeeri olemasolu ega puudumist lõplikult hinnata."
                )
                t1d_mech_en = (
                    f"{het_lbl_en} detected, while the {other_r} tag SNP was not covered in input — therefore synergistic "
                    "DR3-DQ2.5 × DR4-DQ8 trans-heterozygosity could not be assessed."
                )
            else:
                dr15_s_et = " (DR15-DQ6.2 katmata)" if dr15_c is None else ""
                dr15_s_en = " (DR15-DQ6.2 not assessed)" if dr15_c is None else ""
                dr15_m_et = "DR15-DQ6.2 on katmata" if dr15_c is None else "kaitsev DR15-DQ6.2 puudub"
                dr15_m_en = "DR15-DQ6.2 was not assessed" if dr15_c is None else "DR15-DQ6.2 is absent"
                t1d_call_et = f"{het_lbl} · DR3/DR4 trans-heterodimeer PUUDUB{dr15_s_et}"
                t1d_call_en = f"{het_lbl_en} · DR3/DR4 trans-heterodimer ABSENT{dr15_s_en}"
                t1d_mech_et = (
                    f"Esineb üksik {het_lbl}, kuid kõrge riskiga DR3-DQ2.5 × DR4-DQ8 sünergistlik trans-heterodimeer (OR ≈ 16–25×) "
                    f"PUUDUB ({dr15_m_et}). ~20–25% põhjaeurooplastest kannab üht koopiat ning >98% ei haigestu kunagi T1D-sse."
                )
                t1d_mech_en = (
                    f"Single {het_lbl_en} detected, while the high-risk synergistic DR3-DQ2.5 × DR4-DQ8 trans-heterodimer (OR ≈ 16–25×) "
                    f"is ABSENT ({dr15_m_en}). ~20–25% of Northern Europeans carry 1 copy and >98% never develop T1D."
                )
        elif dr3_c == 0 and dq8_c == 0:
            t1d_tier = "baseline"
            t1d_or_str_et = "OR ≈ 1,0× (neutraalne HLA baas)"
            t1d_or_str_en = "OR ≈ 1.0× (neutral HLA baseline)"
            dr15_s_et = " · DR15-DQ6.2 katmata" if dr15_c is None else ""
            dr15_s_en = " · DR15-DQ6.2 not assessed" if dr15_c is None else ""
            dr15_m_et = "DR15-DQ6.2 tag on katmata" if dr15_c is None else "samuti puudub DR15-DQ6.2"
            dr15_m_en = "DR15-DQ6.2 tag not covered" if dr15_c is None else "DR15-DQ6.2 also absent"
            t1d_call_et = f"DR3-DQ2.5 ja DR4-DQ8 negatiivne (neutraalne HLA-DR/DQ taust{dr15_s_et})"
            t1d_call_en = f"DR3-DQ2.5 & DR4-DQ8 negative (neutral HLA-DR/DQ background{dr15_s_en})"
            t1d_mech_et = (
                "Kõrge riskiga HLA-DR3-DQ2.5 ja HLA-DR4-DQ8 haplotüübid ning DR3×DR4 trans-heterodimeer PUUDUVAD "
                f"({dr15_m_et}). Ilma DR3/DR4 riskihaplotüüpideta on 1. tüüpi diabeedi eluaegne baasrisk madal."
            )
            t1d_mech_en = (
                "High-risk HLA-DR3-DQ2.5 and HLA-DR4-DQ8 haplotypes and the DR3×DR4 trans-heterodimer are ABSENT "
                f"({dr15_m_en}). Without DR3/DR4 susceptibility haplotypes, baseline T1D risk is low."
            )
        else:
            neg_t = [lbl for lbl, val in (("DR3-DQ2.5", dr3_c), ("DR4-DQ8", dq8_c), ("DR15-DQ6.2", dr15_c)) if val == 0]
            t1d_tier = "incomplete"
            t1d_or_str_et = "Osaline katvus (koostoimet ei saa täielikult hinnata)"
            t1d_or_str_en = "Incomplete coverage (full DR/DQ interaction not assessable)"
            t1d_call_et = f"Osaline HLA-DR/DQ katvus ({', '.join(neg_t)} negatiivne; {', '.join(miss_t1d)} katmata)"
            t1d_call_en = f"Incomplete HLA-DR/DQ coverage ({', '.join(neg_t)} negative; {', '.join(miss_t1d)} not assessed)"
            t1d_mech_et = (
                f"Testitud HLA markeritest {', '.join(neg_t)} on negatiivne (0 koopiat), kuid {', '.join(miss_t1d)} "
                "tag-SNP puudub sisendfailist — täielikku T1D HLA-DR/DQ haplotüübikoostoimet ei saa hinnata."
            )
            t1d_mech_en = (
                f"Tested HLA tag(s) {', '.join(neg_t)} called negative (0 copies), whereas {', '.join(miss_t1d)} "
                "was not covered in input — full Type 1 diabetes HLA-DR/DQ haplotype interaction cannot be assessed."
            )

    t1d_genes = [
        _make_gene_row(
            mm, "INS", "rs689", "T", "risk",
            "Tüümuse insuliini ekspressioon (VNTR I vs III klass — #1 mitte-HLA T1D geen)",
            "Thymic proinsulin expression (VNTR Class I vs III — #1 non-HLA T1D locus)",
            "T/T (VNTR I/I) — madalam tüümuse insuliini esitlus (~2,2× T1D risk; ~50% EUR)",
            "A/T (VNTR I/III) — 1 kaitsev III klassi alleel (~2× madalam T1D risk vs T/T)",
            "A/A (VNTR III/III) — tugev tüümuse T-rakkude tolerants (~3–4× kaitse vs T/T!)",
            "T/T (VNTR I/I) — lower thymic insulin expression (~2.2× T1D risk; ~50% EUR)",
            "A/T (VNTR I/III) — 1 protective Class III allele (~2× lower T1D risk vs T/T)",
            "A/A (VNTR III/III) — high thymic insulin tolerance (~3–4× protection vs T/T!)",
        ),
        _make_gene_row(
            mm, "PTPN22", "rs2476601", "A", "risk",
            "Arg620Trp LYP fosfataas (T- ja B-rakkude retseptori lävi)",
            "Arg620Trp LYP phosphatase (T/B-cell receptor signaling threshold)",
            "A/A (Trp620 homosügoot) — tugev T1D/RA autoimmuunrisk (~3,4×)",
            "A/G (Trp620 kandja) — ~1,85× kõrgem T1D ja autoimmuunrisk",
            "G/G (Arg620/Arg620) — soodne tavavariant (riskialleel puudub)",
            "A/A (Trp620 homozygote) — strong T1D/RA autoimmune risk (~3.4×)",
            "A/G (Trp620 carrier) — ~1.85× higher T1D & autoimmune risk",
            "G/G (Arg620/Arg620) — favorable wild-type (no Trp620 risk allele)",
        ),
        _make_gene_row(
            mm, "IL2RA", "rs12722495", "C", "protective",
            "CD25 / IL-2 retseptor alfa (regulatoorsete T-rakkude stabiilsus)",
            "CD25 / IL-2 receptor alpha (regulatory T-cell homeostasis)",
            "C/C — 2 tugevalt kaitsvat IL2RA haplotüüpi (OR ≈ 0,38)",
            "T/C — 1 kaitsev IL2RA alleel (OR ≈ 0,62 T1D vastu)",
            "T/T — levinud baasgenotüüp (~78% EUR)",
            "C/C — 2 strongly protective IL2RA alleles (OR ≈ 0.38)",
            "T/C — 1 protective IL2RA allele (OR ≈ 0.62 against T1D)",
            "T/T — common baseline genotype (~78% EUR)",
        ),
        _make_gene_row(
            mm, "IL2RA", "rs2104286", "C", "protective",
            "IL2RA teisene T-reg kaitsemarker (T1D & MS)",
            "IL2RA secondary T-reg protective variant (T1D & MS)",
            "C/C — 2 kaitsvat C-alleeli (madalam T1D/MS risk)",
            "T/C — 1 kaitsev C-alleel (OR ≈ 0,85)",
            "T/T — levinud baasgenotüüp",
            "C/C — 2 protective C alleles (lower T1D/MS risk)",
            "T/C — 1 protective C allele (OR ≈ 0.85)",
            "T/T — common baseline genotype",
        ),
        _make_gene_row(
            mm, "CTLA4", "rs3087243", "G", "risk",
            "CTLA4 CT60 T-rakkude pidurdusretseptor (T1D ja kilpnääre)",
            "CTLA4 CT60 T-cell checkpoint receptor (T1D & thyroid autoimmunity)",
            "G/G — 2 CT60 riskialleeli (OR ≈ 1,4 vs A/A)",
            "A/G — vahepealne CTLA4 T-rakkude pidurdusprofiil",
            "A/A — kaitsev CTLA4 CT60 genotüüp",
            "G/G — 2 CT60 risk alleles (OR ≈ 1.4 vs A/A)",
            "A/G — intermediate CTLA4 checkpoint profile",
            "A/A — protective CTLA4 CT60 genotype",
        ),
        _make_gene_row(
            mm, "IFIH1", "rs35667974", "C", "protective",
            "MDA5 Ile923Val viirusliku dsRNA sensor (haruldane tugev T1D kaitse)",
            "MDA5 Ile923Val viral dsRNA sensor (rare strong T1D protection)",
            "C/C — tugev IFIH1 Val923 kaitse T1D vastu",
            "T/C — haruldane Val923 kandja (~2× madalam T1D risk, OR ≈ 0,51!)",
            "T/T — tavaline Ile923 taust (~96% EUR)",
            "C/C — strong IFIH1 Val923 protection against T1D",
            "T/C — rare Val923 carrier (~2× lower T1D risk, OR ≈ 0.51!)",
            "T/T — typical Ile923 background (~96% EUR)",
        ),
        _make_gene_row(
            mm, "IFIH1", "rs1990760", "T", "risk",
            "MDA5 Ala946Thr kaasasündinud viirusvastuse ja I tüüpi IFN lävi",
            "MDA5 Ala946Thr innate antiviral & type I interferon threshold",
            "T/T (Thr946/Thr946) — kõrgem MDA5 signaal (~1,35× T1D risk vs C/C)",
            "C/T (Ala946/Thr946) — vahepealne IFIH1 profiil",
            "C/C (Ala946/Ala946) — madalam T1D autoimmuunrisk (OR ≈ 0,84)",
            "T/T (Thr946/Thr946) — higher MDA5 signaling (~1.35× T1D risk vs C/C)",
            "C/T (Ala946/Thr946) — intermediate IFIH1 profile",
            "C/C (Ala946/Ala946) — lower T1D autoimmune risk (OR ≈ 0.84)",
        ),
        _make_gene_row(
            mm, "SH2B3", "rs3184504", "T", "risk",
            "LNK Arg262Trp lümfotsüütide tsütokiinisignaali pidur (T1D & tsöliaakia)",
            "LNK Arg262Trp lymphocyte cytokine adapter (T1D & celiac pleiotropy)",
            "T/T (Trp262/Trp262) — 2 riskialleeli (OR ≈ 1,6 vs C/C)",
            "C/T — 1 Trp262 riskialleel (OR ≈ 1,28)",
            "C/C (Arg262/Arg262) — kaitsev/soodne SH2B3 taust",
            "T/T (Trp262/Trp262) — 2 risk alleles (OR ≈ 1.6 vs C/C)",
            "C/T — 1 Trp262 risk allele (OR ≈ 1.28)",
            "C/C (Arg262/Arg262) — favorable/lower-risk SH2B3 background",
        ),
        _make_gene_row(
            mm, "TYK2", "rs34536443", "C", "protective",
            "TYK2 Pro1104Ala kinaasi aktiivsuse pidurdus (lai autoimmuunkaitse)",
            "TYK2 Pro1104Ala catalytic loss-of-function (broad autoimmune protection)",
            "C/C (Ala1104/Ala1104) — väga tugev kaitse T1D/RA/PsO/MS vastu",
            "G/C (Ala1104 kandja) — tugev kaitse T1D vastu (OR ≈ 0,60)",
            "G/G (Pro1104/Pro1104) — tavaline baastase (~93% EST)",
            "C/C (Ala1104/Ala1104) — very strong protection against T1D/RA/PsO/MS",
            "G/C (Ala1104 carrier) — strong protection against T1D (OR ≈ 0.60)",
            "G/G (Pro1104/Pro1104) — typical baseline (~93% EST)",
        ),
        _make_gene_row(
            mm, "BACH2", "rs3757247", "T", "risk",
            "BACH2 T-reg transkriptsiooniline stabiilsus (T1D, tsöliaakia, Hashimoto)",
            "BACH2 T-reg transcriptional stability (T1D, celiac & thyroid autoimmunity)",
            "T/T — 2 BACH2 riskialleeli (mõõdukas T1D riskilisand)",
            "C/T — 1 BACH2 riskialleel (OR ≈ 1,15)",
            "C/C — madalam BACH2 baasrisk",
            "T/T — 2 BACH2 risk alleles (modest T1D risk increment)",
            "C/T — 1 BACH2 risk allele (OR ≈ 1.15)",
            "C/C — lower BACH2 baseline risk",
        ),
        _make_gene_row(
            mm, "HLA-A*02:01", a0201_rs, HLA_TAG_SPECS[a0201_rs]["tag"], "info",
            "MHC I klassi CD8+ tsütotoksiliste T-rakkude modifikaator (T1D vs MS)",
            "MHC Class I CD8+ beta-cell attack modifier (accelerates T1D only if Class II+)",
            "2 koopiat HLA-A*02:01 — kiirendab CD8+ saarekeste rünnet vaid DR3/DR4 taustal (MS-is kaitsev!)",
            "1 koopia HLA-A*02:01 — mõõdukas I klassi modifikaator DR3/DR4 taustal (MS-is kaitsev!)",
            "HLA-A*02:01 negatiivne",
            "2 copies HLA-A*02:01 — accelerates CD8+ islet attack only on DR3/DR4 background (protective in MS!)",
            "1 copy HLA-A*02:01 — modest Class I modifier on DR3/DR4 background (protective in MS!)",
            "HLA-A*02:01 negative",
        ),
    ]

    cards.append({
        "id": "hla-t1d",
        "key": "t1d",
        "pgs_id": "PGS004117",
        "title_et": "1. tüüpi diabeet (T1D · HLA-DR/DQ koostoime ja võtmegeenid)",
        "title_en": "Type 1 Diabetes (T1D · Sharp/Oram HLA-DR/DQ Interaction & Key Genes)",
        "risk_tier": t1d_tier,
        "hla_call_et": t1d_call_et,
        "hla_call_en": t1d_call_en,
        "hla_odds_et": t1d_or_str_et,
        "hla_odds_en": t1d_or_str_en,
        "mechanism_et": t1d_mech_et,
        "mechanism_en": t1d_mech_en,
        "trans_heterodimer_present": t1d_trans_het,
        "dr15_dominant_protection": t1d_dr15_prot,
        "haplotypes": [
            {"name": "HLA-DR3-DQ2.5", "rsid": "rs2187668", "alleles": dr3_gt, "copies": dr3_c, "source": dr3_src, "polarity": "risk"},
            {"name": "HLA-DR4-DQ8", "rsid": "rs7454108", "alleles": dq8_gt, "copies": dq8_c, "source": dq8_src, "polarity": "risk"},
            {"name": "HLA-DRB1*04:01", "rsid": dr0401_rs, "alleles": dr0401_gt, "copies": dr0401_c, "source": dr0401_src, "polarity": "risk"},
            {"name": "HLA-DR15-DQ6.2", "rsid": dr15_rs, "alleles": dr15_gt, "copies": dr15_c, "source": dr15_src, "polarity": "protective"},
        ],
        "key_genes": t1d_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS004117"),
    })

    # =========================================================================
    # KAART 2: Tsöliaakia (Monsuur HLA-DQ2.5 / DQ8 / DQ2.2 / DQ7.5 reegel)
    # =========================================================================
    dq22_c1, dq22_gt1, dq22_s1 = _call_tag(mm, "rs2395182")  # T
    dq22_c2, dq22_gt2, dq22_s2 = _call_tag(mm, "rs7775228")  # C
    dq22_ex, dq22_gtex, _ = _call_tag(mm, "rs4713586")        # G excludes DQ9.2
    dq7_c, dq7_gt, dq7_src = _call_tag(mm, "rs4639334")       # A = DQ7.5 (DQA1*05:05)

    dq22_copies: Optional[int] = None
    if dq22_c1 is not None and dq22_c2 is not None:
        raw_dq22 = min(dq22_c1, dq22_c2)
        dq22_copies = max(0, raw_dq22 - (dq22_ex or 0))

    celiac_excluded = False
    if dr3_c is None and dq8_c is None and (dq22_copies is None or dq22_copies == 0):
        cel_tier = "missing"
        cel_call_et = "HLA-DQ2.5 / DQ8 markerid puuduvad sisendfailist"
        cel_call_en = "HLA-DQ2.5 / DQ8 markers missing in input"
        cel_odds_et = "—"
        cel_odds_en = "—"
        cel_mech_et = "Tsöliaakia HLA-DQ2.5 (rs2187668) ja HLA-DQ8 (rs7454108) tag-markerid ei ole kaetud."
        cel_mech_en = "Celiac HLA-DQ2.5 (rs2187668) and HLA-DQ8 (rs7454108) tag markers are not covered."
    else:
        n25 = dr3_c or 0
        n8 = dq8_c or 0
        n22 = dq22_copies or 0
        n7 = dq7_c or 0
        if n25 >= 2:
            cel_tier = "high"
            cel_call_et = "DQ2.5 homosügoot (2/2 koopiat)"
            cel_call_en = "HLA-DQ2.5 homozygote (2/2 copies)"
            cel_odds_et = "Kõrgeim HLA lubavus (~5× vs üksik DQ2.5 kandja)"
            cel_odds_en = "Highest HLA permissiveness (~5× vs single DQ2.5 carrier)"
            cel_mech_et = (
                "Kaks HLA-DQ2.5 (DQA1*05:01-DQB1*02:01) koopiat annavad maksimaalse deamideeritud gliadiini "
                "esitlustiheduse CD4+ T-rakkudele. HLA on vajalik eeltingimus, kuid enamik kandjaid ei haigestu."
            )
            cel_mech_en = (
                "Two copies of HLA-DQ2.5 (DQA1*05:01-DQB1*02:01) produce maximal cell-surface density of "
                "deamidated-gliadin-presenting DQ2.5 molecules. Permissive, though most carriers remain healthy."
            )
        elif n25 == 1 and n22 >= 1:
            cel_tier = "high"
            cel_call_et = "DQ2.5 + DQ2.2 (topelt DQB1*02 beeta-ahela doos)"
            cel_call_en = "HLA-DQ2.5 + DQ2.2 (double DQB1*02 beta-chain dose)"
            cel_odds_et = "Kõrge HLA lubavus (võrreldav DQ2.5 homosügoodiga)"
            cel_odds_en = "High HLA permissiveness (comparable to DQ2.5 homozygote)"
            cel_mech_et = (
                "Monsuuri haplotüübireegli järgi annab DQ2.5 koos DQ2.2-ga (DQA1*02:01-DQB1*02:02) kaks DQB1*02 "
                "beeta-ahelat, kahekordistades gluteeni peptiide siduva DQ2.5 molekuli hulka."
            )
            cel_mech_en = (
                "Under Monsuur's haplotype rule, DQ2.5 combined with DQ2.2 (DQA1*02:01-DQB1*02:02) supplies two "
                "DQB1*02 beta chains, doubling functional gluten-presenting DQ2 heterodimer density."
            )
        elif n25 == 1 and n8 >= 1:
            cel_tier = "high"
            cel_call_et = "DQ2.5 + DQ8 kaksik-kandja"
            cel_call_en = "HLA-DQ2.5 + HLA-DQ8 compound carrier"
            cel_odds_et = "Kõrgenenud HLA lubavus (mõlemad tsöliaakia heterodimeerid)"
            cel_odds_en = "Elevated HLA permissiveness (both celiac heterodimers present)"
            cel_mech_et = "Esinevad nii HLA-DQ2.5 kui ka HLA-DQ8 haplotüüp — mõlemad peamised gluteeni esitlevad heterodimeerid on olemas."
            cel_mech_en = "Both HLA-DQ2.5 and HLA-DQ8 haplotypes are present, enabling gliadin presentation via both classic pathways."
        elif n25 == 0 and n22 >= 1 and n7 >= 1:
            cel_tier = "moderate"
            miss_25_et = " (cis-DQ2.5 katmata)" if dr3_c is None else ""
            miss_25_en = " (cis-DQ2.5 not assessed)" if dr3_c is None else ""
            cel_call_et = f"DQ2.2 + DQ7.5 (funktsionaalne trans-DQ2.5 heterodimeer){miss_25_et}"
            cel_call_en = f"HLA-DQ2.2 + DQ7.5 (functional trans-DQ2.5 heterodimer){miss_25_en}"
            cel_odds_et = "Lubav HLA genotüüp (trans-DQA1*05 + DQB1*02)"
            cel_odds_en = "Permissive HLA genotype (trans-DQA1*05 + DQB1*02)"
            cel_mech_et = (
                "DQ7.5 alfa-ahel (DQA1*05:05) ja DQ2.2 beeta-ahel (DQB1*02:02) moodustavad "
                "trans-asendis funktsionaalse HLA-DQ2.5 gluteeniretseptori."
            )
            cel_mech_en = (
                "The DQA1*05:05 alpha chain (DQ7.5) pairs in trans with DQB1*02:02 (DQ2.2) "
                "to reconstitute a functional HLA-DQ2.5 heterodimer."
            )
        elif n25 == 1:
            cel_tier = "moderate"
            dq8_note_et = " · DQ8 katmata" if dq8_c is None else ""
            dq8_note_en = " · DQ8 not assessed" if dq8_c is None else ""
            cel_call_et = f"DQ2.5 kandja (1 koopia · geneetiliselt lubav{dq8_note_et})"
            cel_call_en = f"HLA-DQ2.5 carrier (1 copy · genetically permissive{dq8_note_en})"
            cel_odds_et = "Lubav taust (~3% eluaegne levimus vs ~1% üldrahvastikus)"
            cel_odds_en = "Permissive background (~3% lifetime risk vs ~1% population)"
            cel_mech_et = (
                "Esineb 1 koopia HLA-DQ2.5 haplotüüpi (~20–25% eurooplastest). Tsöliaakia teke on geneetiliselt "
                "võimalik, kuid ~97% DQ2.5 kandjatest püsib terve elu haigusvaba."
            )
            cel_mech_en = (
                "One copy of HLA-DQ2.5 is present (carried by ~20–25% of Europeans). Celiac disease is genetically "
                "permissive, though ~97% of carriers never develop clinical disease."
            )
        elif n8 >= 1:
            cel_tier = "moderate"
            dq25_note_et = " · DQ2.5 katmata" if dr3_c is None else ""
            dq25_note_en = " · DQ2.5 not assessed" if dr3_c is None else ""
            base_et = "DQ8 homosügoot (2/2)" if n8 >= 2 else "DQ8 kandja (1 koopia · geneetiliselt lubav)"
            base_en = "HLA-DQ8 homozygote (2/2)" if n8 >= 2 else "HLA-DQ8 carrier (1 copy · genetically permissive)"
            cel_call_et = f"{base_et}{dq25_note_et}"
            cel_call_en = f"{base_en}{dq25_note_en}"
            cel_odds_et = "Mõõdukas HLA lubavus (HLA-DQ8 rada)"
            cel_odds_en = "Moderate HLA permissiveness (HLA-DQ8 pathway)"
            if dr3_c is None:
                cel_mech_et = "HLA-DQ2.5 tag-marker puudub sisendfailist, kuid esineb HLA-DQ8 (DQA1*03-DQB1*03:02), mis muudab tsöliaakia tekke geneetiliselt võimalikuks."
                cel_mech_en = "HLA-DQ2.5 tag was not assessed in input, while HLA-DQ8 (DQA1*03-DQB1*03:02) is present, conferring moderate genetic permissiveness for celiac disease."
            else:
                cel_mech_et = "HLA-DQ2.5 puudub, kuid esineb HLA-DQ8 (DQA1*03-DQB1*03:02), mis esitleb spetsiifilisi gliadiini peptiide (~5–10% tsöliaakia juhtudest)."
                cel_mech_en = "HLA-DQ2.5 is absent, but HLA-DQ8 (DQA1*03-DQB1*03:02) is present, accounting for ~5–10% of celiac cases."
        elif dr3_c is None or dq8_c is None:
            celiac_excluded = False
            cel_tier = "incomplete"
            if dr3_c is None:
                neg_part_et = "HLA-DQ8 negatiivne, kuid " if dq8_c == 0 else ""
                neg_part_en = "HLA-DQ8 negative, but " if dq8_c == 0 else ""
                cel_call_et = f"{neg_part_et}HLA-DQ2.5 (rs2187668) katmata — välistamine pole võimalik"
                cel_call_en = f"{neg_part_en}HLA-DQ2.5 (rs2187668) not covered — exclusion is not possible"
                cel_odds_et = "Osaline katvus (DQ2.5 määramata)"
                cel_odds_en = "Incomplete coverage (DQ2.5 not assessed)"
                cel_mech_et = (
                    "Peamine tsöliaakia haplotüübi tag HLA-DQ2.5 (rs2187668) puudub sisendfailist — "
                    "seetõttu ei saa tsöliaakiat geneetiliselt välistada isegi juhul, kui HLA-DQ8 on negatiivne."
                )
                cel_mech_en = (
                    "Primary celiac tag HLA-DQ2.5 (rs2187668) was not covered in this input file — "
                    "therefore celiac disease cannot be genetically excluded even when HLA-DQ8 is negative."
                )
            else:
                cel_call_et = "HLA-DQ2.5 negatiivne, kuid HLA-DQ8 (rs7454108) katmata — välistamine pole võimalik"
                cel_call_en = "HLA-DQ2.5 negative, but HLA-DQ8 (rs7454108) not covered — exclusion is not possible"
                cel_odds_et = "Osaline katvus (DQ8 määramata)"
                cel_odds_en = "Incomplete coverage (DQ8 not assessed)"
                cel_mech_et = (
                    "HLA-DQ2.5 (rs2187668) on negatiivne, kuid HLA-DQ8 (rs7454108) tag-marker puudub sisendfailist — "
                    ">99% geneetiliseks välistamiseks peavad nii DQ2.5 kui ka DQ8 olema testitud ja negatiivsed."
                )
                cel_mech_en = (
                    "HLA-DQ2.5 (rs2187668) is negative, but the HLA-DQ8 (rs7454108) tag marker was not covered in this input file — "
                    ">99% genetic exclusion requires both DQ2.5 and DQ8 to be genotyped as negative."
                )
        elif n22 >= 1:
            cel_tier = "protected"
            dq7_note_et = " (DQ7.5 katmata)" if dq7_c is None else ""
            dq7_note_en = " (DQ7.5 not assessed)" if dq7_c is None else ""
            cel_call_et = f"ainult DQ2.2 (väga madal risk){dq7_note_et}"
            cel_call_en = f"HLA-DQ2.2 only (very low risk){dq7_note_en}"
            cel_odds_et = "Väga madal tsöliaakia tõenäosus (<1% juhtudest)"
            cel_odds_en = "Very low celiac probability (<1% of cases)"
            cel_mech_et = (
                "DQ2.5 ja DQ8 puuduvad; esineb ainult HLA-DQ2.2. Ilma DQA1*05 alfa-subühikuta on "
                "gliadiini sidumine ebastabiilne ning tsöliaakia risk on väga madal."
            )
            cel_mech_en = (
                "HLA-DQ2.5 and DQ8 are absent; only HLA-DQ2.2 is present. Without the DQA1*05 alpha subunit, "
                "gliadin peptide binding is unstable and celiac risk is very low."
            )
        else:
            celiac_excluded = True
            cel_tier = "excluded"
            cel_call_et = "DQ2/DQ8 negatiivne — tsöliaakia on >99% tõenäosusega geneetiliselt välistatud"
            cel_call_en = "HLA-DQ2/DQ8 negative — celiac disease is >99% genetically excluded"
            cel_odds_et = "Negatiivne ennustusväärtus (NPV) > 99%"
            cel_odds_en = "Negative predictive value (NPV) > 99%"
            if dq22_copies == 0:
                cel_mech_et = (
                    "Nii HLA-DQ2.5, HLA-DQ8 kui ka HLA-DQ2.2 on negatiivsed. Ilma DQ2 või DQ8 antigeeni esitleva "
                    "heterodimeerita ei saa CD4+ T-rakud käivitada klassikalist gluteeni autoimmuunreaktsiooni (NPV > 99%) — "
                    "isegi kõrge mitte-HLA polügeenne taust ei põhjusta tsöliaakiat ilma DQ2/DQ8-ta!"
                )
                cel_mech_en = (
                    "HLA-DQ2.5, HLA-DQ8, and HLA-DQ2.2 are all negative. Without DQ2 or DQ8 heterodimers on antigen-presenting "
                    "cells, CD4+ T-cells cannot mount the classic anti-gliadin autoimmune response (NPV > 99%) — even an elevated "
                    "non-HLA PGS does not confer celiac risk without DQ2/DQ8!"
                )
            else:
                cel_mech_et = (
                    "Peamised tsöliaakia haplotüübid HLA-DQ2.5 ja HLA-DQ8 on mõlemad negatiivsed (0 koopiat; sekundaarse "
                    "HLA-DQ2.2 tag-SNP-id ei olnud sisendfailis täielikult kaetud). Ilma DQ2.5 või DQ8 heterodimeerita ei "
                    "teki klassikalist gluteeni autoimmuunvastust (NPV > 99%)!"
                )
                cel_mech_en = (
                    "Primary celiac haplotypes HLA-DQ2.5 and HLA-DQ8 are both negative (0 copies; secondary HLA-DQ2.2 "
                    "tag SNPs were not covered in input). Without DQ2.5 or DQ8 heterodimers, CD4+ T-cells cannot mount "
                    "the classic anti-gliadin autoimmune response (NPV > 99%)!"
                )

    cel_genes = [
        _make_gene_row(
            mm, "SH2B3", "rs3184504", "T", "risk",
            "Peensoole intraepiteliaalsete lümfotsüütide aktivatsiooni lävi",
            "Intestinal intraepithelial lymphocyte cytokine threshold",
            "T/T — 2 riskialleeli (toimib ainult DQ2/DQ8 lubaval taustal)",
            "C/T — 1 riskialleel (OR ≈ 1,20 lubaval HLA taustal)",
            "C/C — soodne SH2B3 taust",
            "T/T — 2 risk alleles (relevant only on DQ2/DQ8 permissive background)",
            "C/T — 1 risk allele (OR ≈ 1.20 on permissive HLA background)",
            "C/C — favorable SH2B3 background",
        ),
        _make_gene_row(
            mm, "BACH2", "rs3757247", "T", "risk",
            "Limaskesta T-reg rakkude tolerantsi regulaator",
            "Mucosal T-reg tolerance transcriptional regulator",
            "T/T — 2 BACH2 riskialleeli",
            "C/T — 1 BACH2 riskialleel (OR ≈ 1,15)",
            "C/C — soodne BACH2 baastase",
            "T/T — 2 BACH2 risk alleles",
            "C/T — 1 BACH2 risk allele (OR ≈ 1.15)",
            "C/C — favorable BACH2 baseline",
        ),
        _make_gene_row(
            mm, "CTLA4", "rs3087243", "G", "risk",
            "CTLA4 CT60 T-rakkude kostimulatsiooni pidur",
            "CTLA4 CT60 T-cell costimulatory checkpoint",
            "G/G — 2 CT60 riskialleeli",
            "A/G — vahepealne CTLA4 profiil",
            "A/A — kaitsev CTLA4 genotüüp",
            "G/G — 2 CT60 risk alleles",
            "A/G — intermediate CTLA4 profile",
            "A/A — protective CTLA4 genotype",
        ),
    ]

    cards.append({
        "id": "hla-celiac",
        "key": "celiac",
        "pgs_id": "PGS000316",
        "title_et": "Tsöliaakia (Monsuuri HLA-DQ2.5 / DQ8 / DQ2.2 haplotüübireegel)",
        "title_en": "Celiac Disease (Monsuur HLA-DQ2.5 / DQ8 / DQ2.2 Haplotype Rule)",
        "risk_tier": cel_tier,
        "hla_call_et": cel_call_et,
        "hla_call_en": cel_call_en,
        "hla_odds_et": cel_odds_et,
        "hla_odds_en": cel_odds_en,
        "mechanism_et": cel_mech_et,
        "mechanism_en": cel_mech_en,
        "genetically_excluded": celiac_excluded,
        "haplotypes": [
            {"name": "HLA-DQ2.5", "rsid": "rs2187668", "alleles": dr3_gt, "copies": dr3_c, "source": dr3_src, "polarity": "risk"},
            {"name": "HLA-DQ8", "rsid": "rs7454108", "alleles": dq8_gt, "copies": dq8_c, "source": dq8_src, "polarity": "risk"},
            {"name": "HLA-DQ2.2 (Monsuur)", "rsid": "rs7775228", "alleles": dq22_gt2, "copies": dq22_copies, "source": dq22_s2, "polarity": "risk"},
            {"name": "HLA-DQ7.5 (trans-DQA1*05)", "rsid": "rs4639334", "alleles": dq7_gt, "copies": dq7_c, "source": dq7_src, "polarity": "risk" if (dq22_copies or 0) >= 1 else "info"},
        ],
        "key_genes": cel_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS000316"),
    })

    # =========================================================================
    # KAART 3: Anküloseeriv spondüliit (HLA-B*27 × ERAP1 × IL23R epistaas)
    # =========================================================================
    erap_528_c, erap_528_gt, erap_528_src = _call_tag(mm, "rs30187")     # T = Lys528 active/risk
    erap_730_c, erap_730_gt, erap_730_src = _call_tag(mm, "rs27044")     # G = Gln730 active/risk
    erap_725_c, erap_725_gt, erap_725_src = _call_tag(mm, "rs17482078")  # T = Gln725 protective
    il23r_c, _, _ = _call_tag(mm, "rs11209026")                          # A = Gln381 protective

    erap_high_trim = bool((erap_528_c is not None and erap_528_c >= 1) or (erap_730_c is not None and erap_730_c >= 2))
    erap_low_prot = bool((erap_528_c == 0) or (erap_725_c is not None and erap_725_c >= 1))
    as_epistasis_active = False

    if b27_c is None:
        as_tier = "missing"
        as_call_et = "HLA-B*27 tag-markerid puuduvad sisendfailist"
        as_call_en = "HLA-B*27 tag markers missing in input"
        as_odds_et = "—"
        as_odds_en = "—"
        as_mech_et = "HLA-B*27 (rs4349859 / rs116488202) ei ole selles failis kaetud."
        as_mech_en = "HLA-B*27 (rs4349859 / rs116488202) is not covered in this file."
    elif b27_c >= 1:
        b27_copy_et = "homosügoot (2/2)" if b27_c >= 2 else "positiivne kandja (1 koopia)"
        b27_copy_en = "homozygote (2/2)" if b27_c >= 2 else "positive carrier (1 copy)"
        if erap_low_prot and not (erap_528_c and erap_528_c >= 2):
            as_tier = "moderate"
            as_call_et = f"HLA-B*27 {b27_copy_et} + pehmendav madala trimmimisega ERAP1"
            as_call_en = f"HLA-B*27 {b27_copy_en} + protective low-trimming ERAP1"
            as_odds_et = "Pehmendatud HLA-B*27 profiil (~2–3× madalam kui kõrge ERAP1 korral)"
            as_odds_en = "Buffered HLA-B*27 profile (~2–3× lower risk than high-trimming ERAP1)"
            as_mech_et = (
                f"HLA-B*27 on POSITIIVNE ({b27_rs}={b27_gt}; ~8–10% eestlastest/soomlastest), kuid kaitsev aeglasema "
                "peptiidi-trimmimisega ERAP1 (Arg528 / Gln725) vähendab HLA-B*27 patogeense peptiidiesitluse koormust "
                "(Evans jt 2011 Nat Genet epistaas). >90% HLA-B*27 kandjatest ei haigestu kunagi AS-i."
            )
            as_mech_en = (
                f"HLA-B*27 is POSITIVE ({b27_rs}={b27_gt}; ~8–10% of Estonians/Finns), while slower-trimming protective "
                "ERAP1 (Arg528 / Gln725) epistatically buffers pathogenic 8–9-mer peptide loading onto HLA-B*27 "
                "(Evans et al. 2011 Nat Genet). Over 90% of HLA-B*27 carriers never develop ankylosing spondylitis."
            )
        else:
            as_epistasis_active = erap_high_trim
            as_tier = "high"
            erap_tag_et = " × aktiivse trimmimisega ERAP1 epistaas" if erap_high_trim else ""
            erap_tag_en = " × high-trimming ERAP1 epistasis" if erap_high_trim else ""
            as_call_et = f"HLA-B*27 {b27_copy_et}{erap_tag_et}"
            as_call_en = f"HLA-B*27 {b27_copy_en}{erap_tag_en}"
            as_odds_et = "HLA-B*27+ epistaatiline profiil (absoluutne eluaegne risk ~5–7%)"
            as_odds_en = "HLA-B*27+ epistatic profile (absolute lifetime risk ~5–7%)"
            il23_note_et = " Kaitsva IL23R Arg381Gln alleeli olemasolu pidurdab siiski Th17 põletikurada (~2,5× kaitse)!" if (il23r_c or 0) >= 1 else ""
            il23_note_en = " However, protective IL23R Arg381Gln dampens IL-23/Th17 signaling (~2.5× protection)!" if (il23r_c or 0) >= 1 else ""
            as_mech_et = (
                f"HLA-B*27 on POSITIIVNE ({b27_rs}={b27_gt}) ning ERAP1 (Lys528/Gln730) trimmib endoplasmaatilises "
                "retiikulumis peptiide aktiivselt HLA-B*27 antigeenivao jaoks — klassikaline B*27 × ERAP1 epistaas "
                f"(ERAP1 risk toimib AINULT HLA-B*27 positiivsuse korral). NB! PGS mudelis PGS001876 tekitab B*27 aheldusplokk "
                f"kõrge MHC Z-skoori, kuid tegelik absoluutne AS eluaegne tõenäosus ilma perekondliku anamneesita on ~5–7%.{il23_note_et}"
            )
            as_mech_en = (
                f"HLA-B*27 is POSITIVE ({b27_rs}={b27_gt}) alongside active-trimming ERAP1 (Lys528/Gln730), activating "
                "classic HLA-B*27 × ERAP1 peptide-trimming epistasis (ERAP1 risk acts ONLY when HLA-B*27 is positive). "
                f"Note: dense MHC LD inflates linear PGS001876 Z-scores in B*27 carriers, whereas true absolute lifetime AS risk "
                f"without family history is ~5–7%.{il23_note_en}"
            )
    else:
        as_tier = "protected" if (il23r_c or 0) >= 1 else "baseline"
        as_call_et = "HLA-B*27 negatiivne (ERAP1 epistaas inaktiivne)"
        as_call_en = "HLA-B*27 negative (ERAP1 epistasis inactive)"
        as_odds_et = "Madal baasrisk (<0,1–0,2% eluaegne risk)"
        as_odds_en = "Low baseline risk (<0.1–0.2% lifetime risk)"
        as_mech_et = (
            "HLA-B*27 on NEGATIIVNE. Klassikaline epistaasireegel (Evans jt 2011 Nat Genet): ERAP1 peptiidi-trimmimise "
            "variandid toimivad riskina AINULT HLA-B*27 positiivsel taustal — kuna HLA-B*27 puudub, EI SUURENDA isegi "
            "aktiivse trimmimisega ERAP1 (rs30187-T / rs27044-G) sinu anküloseeriva spondüliidi riski!"
        )
        as_mech_en = (
            "HLA-B*27 is NEGATIVE. Classic epistasis rule (Evans et al. 2011 Nat Genet): ERAP1 peptide-trimming risk variants "
            "act epistatically ONLY when HLA-B*27 is positive — because HLA-B*27 is absent, even high-trimming ERAP1 alleles "
            "(rs30187-T / rs27044-G) do NOT increase your ankylosing spondylitis risk!"
        )

    b27_is_neg = (b27_c == 0)
    as_genes = [
        _make_gene_row(
            mm, "ERAP1", "rs30187", "T", "info" if b27_is_neg else "risk",
            "Lys528Arg aminopeptidaas (epistaatiline AINULT HLA-B*27+ korral!)",
            "Lys528Arg aminopeptidase (epistatic ONLY when HLA-B*27 is positive!)",
            "T/T (Lys528/Lys528) — inaktiivne (HLA-B*27 on negatiivne!)" if b27_is_neg else "T/T (Lys528/Lys528) — aktiivne peptiidi-trimmimine (võimendab B*27 riski)",
            "C/T (Lys528/Arg528) — inaktiivne (HLA-B*27 on negatiivne)" if b27_is_neg else "C/T (Lys528/Arg528) — vahepealne ERAP1 trimmimisaktiivsus B*27+ taustal",
            "C/C (Arg528/Arg528) — kaitsev madalama trimmimisega ERAP1",
            "T/T (Lys528/Lys528) — inactive (no AS risk because HLA-B*27 is negative!)" if b27_is_neg else "T/T (Lys528/Lys528) — fast peptide trimming (amplifies HLA-B*27 risk)",
            "C/T (Lys528/Arg528) — inactive (HLA-B*27 is negative)" if b27_is_neg else "C/T (Lys528/Arg528) — intermediate ERAP1 trimming on B*27+ background",
            "C/C (Arg528/Arg528) — protective lower-trimming ERAP1 genotype",
        ),
        _make_gene_row(
            mm, "ERAP1", "rs27044", "G", "info" if b27_is_neg else "risk",
            "Gln730Glu peptiidi pikkuse selektiivsus (B*27 epistaas)",
            "Gln730Glu peptide-length selectivity (B*27 epistasis)",
            "G/G (Gln730/Gln730) — mõju puudub B*27- taustal" if b27_is_neg else "G/G (Gln730/Gln730) — aktiivne ERAP1 haplotüüp B*27+ taustal",
            "C/G (Gln730/Glu730) — mõju puudub B*27- taustal" if b27_is_neg else "C/G (Gln730/Glu730) — vahepealne ERAP1 profiil",
            "C/C (Glu730/Glu730) — kaitsev aeglasema trimmimisega alleel",
            "G/G (Gln730/Gln730) — neutral on B*27-negative background" if b27_is_neg else "G/G (Gln730/Gln730) — active ERAP1 haplotype on B*27+ background",
            "C/G (Gln730/Glu730) — neutral on B*27-negative background" if b27_is_neg else "C/G (Gln730/Glu730) — intermediate ERAP1 profile",
            "C/C (Glu730/Glu730) — protective slower-trimming allele",
        ),
        _make_gene_row(
            mm, "ERAP1", "rs17482078", "T", "protective",
            "Arg725Gln kaitsev ERAP1 haplotüüp (pehmendab B*27 esitlust)",
            "Arg725Gln protective ERAP1 haplotype (buffers B*27 loading)",
            "T/T (Gln725/Gln725) — tugevalt kaitsev madala trimmimisega ERAP1",
            "C/T (Arg725/Gln725) — 1 kaitsev Gln725 alleel",
            "C/C (Arg725/Arg725) — levinud baasgenotüüp (~63% EST)",
            "T/T (Gln725/Gln725) — strongly protective reduced-trimming ERAP1",
            "C/T (Arg725/Gln725) — 1 protective Gln725 allele",
            "C/C (Arg725/Arg725) — common baseline genotype (~63% EST)",
        ),
        _make_gene_row(
            mm, "IL23R", "rs11209026", "A", "protective",
            "Arg381Gln IL-23 retseptor (Th17 telje tugev kaitsevariatsioon)",
            "Arg381Gln IL-23 receptor (strong Th17 axis loss-of-function protection)",
            "A/A (Gln381/Gln381) — väga tugev kaitse AS, psoriaasi ja IBD vastu",
            "G/A (Gln381 kandja) — ~2,3–2,5× kaitse AS ja psoriaasi vastu (OR ≈ 0,42!)",
            "G/G (Arg381/Arg381) — tavaline baastase (~89% EST)",
            "A/A (Gln381/Gln381) — very strong protection against AS, psoriasis & IBD",
            "G/A (Gln381 carrier) — ~2.3–2.5× protection against AS & psoriasis (OR ≈ 0.42!)",
            "G/G (Arg381/Arg381) — typical baseline (~89% EST)",
        ),
        _make_gene_row(
            mm, "TYK2", "rs34536443", "C", "protective",
            "TYK2 Pro1104Ala IL-23 / I tüüpi IFN signaali pidur",
            "TYK2 Pro1104Ala IL-23 / type I IFN signaling brake",
            "C/C — tugev kaitse spondüloartriidi vastu",
            "G/C — 1 kaitsev Ala1104 alleel (OR ≈ 0,60)",
            "G/G — tavaline baastase",
            "C/C — strong protection against spondyloarthritis",
            "G/C — 1 protective Ala1104 allele (OR ≈ 0.60)",
            "G/G — typical baseline",
        ),
    ]

    cards.append({
        "id": "hla-as",
        "key": "ankylosing_spondylitis",
        "pgs_id": "PGS001876",
        "title_et": "Anküloseeriv spondüliit / spondüloartriit (HLA-B*27 × ERAP1 × IL23R epistaas)",
        "title_en": "Ankylosing Spondylitis / Spondyloarthritis (HLA-B*27 × ERAP1 × IL23R Epistasis)",
        "risk_tier": as_tier,
        "hla_call_et": as_call_et,
        "hla_call_en": as_call_en,
        "hla_odds_et": as_odds_et,
        "hla_odds_en": as_odds_en,
        "mechanism_et": as_mech_et,
        "mechanism_en": as_mech_en,
        "hla_b27_positive": bool(b27_c and b27_c >= 1),
        "erap1_epistasis_active": as_epistasis_active,
        "haplotypes": [
            {"name": "HLA-B*27", "rsid": b27_rs, "alleles": b27_gt, "copies": b27_c, "source": b27_src, "polarity": "risk"},
            {"name": "ERAP1 Lys528", "rsid": "rs30187", "alleles": erap_528_gt, "copies": erap_528_c, "source": erap_528_src, "polarity": "info" if b27_is_neg else "risk"},
            {"name": "ERAP1 Gln730", "rsid": "rs27044", "alleles": erap_730_gt, "copies": erap_730_c, "source": erap_730_src, "polarity": "info" if b27_is_neg else "risk"},
        ],
        "key_genes": as_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS001876"),
    })

    # =========================================================================
    # KAART 4: Reumatoidartriit (HLA-DRB1 Shared Epitope + PTPN22 + STAT4 + TYK2)
    # =========================================================================
    se_c, se_gt, se_src, se_rs = _call_tag_with_fallback(mm, "rs660895", ("rs6910071", "rs2073044"))
    if se_c is None:
        ra_tier = "missing"
        ra_call_et = "HLA-DRB1 Shared Epitope markerid puuduvad"
        ra_call_en = "HLA-DRB1 Shared Epitope markers missing"
        ra_odds_et = "—"
        ra_odds_en = "—"
        ra_mech_et = "HLA-DRB1*04:01 Shared Epitope tag-SNP-id (rs660895 / rs6910071) puuduvad sisendfailist."
        ra_mech_en = "HLA-DRB1*04:01 Shared Epitope tag SNPs (rs660895 / rs6910071) are not covered."
    elif se_c >= 2:
        ra_tier = "high"
        ra_call_et = "HLA-DRB1*04:01 Shared Epitope homosügoot (2/2 koopiat)"
        ra_call_en = "HLA-DRB1*04:01 Shared Epitope homozygote (2/2 copies)"
        ra_odds_et = "OR ≈ 6–9× ACPA+ reumatoidartriidi suunas (väldi suitsetamist!)"
        ra_odds_en = "OR ≈ 6–9× for ACPA+ rheumatoid arthritis (avoid smoking!)"
        ra_mech_et = (
            "Kaks HLA-DRB1*04:01 Shared Epitope (aminohapped 70–74 QKRAA) koopiat seovad tsitrullineeritud peptiide "
            "kõrge afiinsusega. Suitsetamine kopsudes tsitrullineerib valke ja omab tugevat geen×keskkond sünergiat SE alleeliga!"
        )
        ra_mech_en = (
            "Two copies of the HLA-DRB1*04:01 Shared Epitope (positions 70–74 QKRAA) bind citrullinated peptides with high "
            "affinity. Smoking drives pulmonary protein citrullination and interacts strongly with SE alleles!"
        )
    elif se_c == 1:
        ra_tier = "moderate"
        ra_call_et = "HLA-DRB1*04:01 Shared Epitope kandja (1 koopia)"
        ra_call_en = "HLA-DRB1*04:01 Shared Epitope carrier (1 copy)"
        ra_odds_et = "OR ≈ 2,5–3,2× vs SE-negatiivne (~30% põhjaeurooplastest)"
        ra_odds_en = "OR ≈ 2.5–3.2× vs SE-negative (~30% of Northern Europeans)"
        ra_mech_et = (
            "Esineb 1 koopia HLA-DRB1*04:01 Shared Epitope alleelist (~30% eestlastest). Tõstab mõõdukalt anti-CCP/ACPA "
            "autoantikehade eelsoodumust; suitsetamisest hoidumine hoiab absoluutse riski madalal."
        )
        ra_mech_en = (
            "One copy of the HLA-DRB1*04:01 Shared Epitope is present (~30% of Estonians), modestly increasing ACPA+ "
            "susceptibility; avoiding smoking removes the primary environmental trigger."
        )
    else:
        ra_tier = "baseline"
        ra_call_et = "HLA-DRB1*04:01 Shared Epitope negatiivne (0 koopiat)"
        ra_call_en = "HLA-DRB1*04:01 Shared Epitope negative (0 copies)"
        ra_odds_et = "Madal HLA-DRB1*04:01 baasrisk"
        ra_odds_en = "Low HLA-DRB1*04:01 baseline risk"
        ra_mech_et = "Peamine Põhja-Euroopa reumatoidartriidi Shared Epitope alleel (HLA-DRB1*04:01) puudub."
        ra_mech_en = "The primary Northern European rheumatoid arthritis Shared Epitope allele (HLA-DRB1*04:01) is absent."

    ra_genes = [
        _make_gene_row(
            mm, "PTPN22", "rs2476601", "A", "risk",
            "Arg620Trp (#1 mitte-HLA reumatoidartriidi geen Euroopas)",
            "Arg620Trp (#1 non-HLA rheumatoid arthritis locus in Europe)",
            "A/A (Trp620/Trp620) — ~2,8–3,2× kõrgem RA risk",
            "A/G (Trp620 kandja) — ~1,75× kõrgem RA risk",
            "G/G (Arg620/Arg620) — riskialleel puudub",
            "A/A (Trp620/Trp620) — ~2.8–3.2× higher RA risk",
            "A/G (Trp620 carrier) — ~1.75× higher RA risk",
            "G/G (Arg620/Arg620) — risk allele absent",
        ),
        _make_gene_row(
            mm, "STAT4", "rs7574865", "T", "risk",
            "IL-12 / Th1 ja I tüüpi interferooni transkriptsioonifaktor",
            "IL-12 / Th1 & type I interferon transcription factor",
            "T/T — 2 STAT4 riskialleeli (OR ≈ 1,6 vs G/G)",
            "G/T — 1 STAT4 riskialleel (OR ≈ 1,28)",
            "G/G — madalam STAT4 baasrisk (~64% EST)",
            "T/T — 2 STAT4 risk alleles (OR ≈ 1.6 vs G/G)",
            "G/T — 1 STAT4 risk allele (OR ≈ 1.28)",
            "G/G — lower STAT4 baseline risk (~64% EST)",
        ),
        _make_gene_row(
            mm, "CTLA4", "rs3087243", "G", "risk",
            "CTLA4 CT60 T-rakkude kostimulatsiooni pidur (abatatsepti sihtmärk)",
            "CTLA4 CT60 T-cell costimulation brake (pathway targeted by abatacept)",
            "G/G — 2 CT60 riskialleeli",
            "A/G — vahepealne CTLA4 profiil",
            "A/A — soodne/kaitsev CTLA4 genotüüp",
            "G/G — 2 CT60 risk alleles",
            "A/G — intermediate CTLA4 profile",
            "A/A — favorable/protective CTLA4 genotype",
        ),
        _make_gene_row(
            mm, "TNFAIP3", "rs6920220", "A", "risk",
            "A20 ubikvitiini redutaas (NF-κB põletikusignaali pidur 6q23)",
            "A20 deubiquitinase (NF-κB inflammatory brake at 6q23)",
            "A/A — 2 riskialleeli 6q23 lookuses (OR ≈ 1,45)",
            "G/A — 1 riskialleel (OR ≈ 1,20)",
            "G/G — soodne 6q23 baastase",
            "A/A — 2 risk alleles at 6q23 locus (OR ≈ 1.45)",
            "G/A — 1 risk allele (OR ≈ 1.20)",
            "G/G — favorable 6q23 baseline",
        ),
        _make_gene_row(
            mm, "TYK2", "rs34536443", "C", "protective",
            "TYK2 Pro1104Ala JAK/STAT tsütokiinisignaali pidurdus",
            "TYK2 Pro1104Ala JAK/STAT cytokine signaling brake",
            "C/C — väga tugev kaitse RA vastu",
            "G/C — tugev kaitse RA vastu (OR ≈ 0,55)",
            "G/G — tavaline baastase",
            "C/C — very strong protection against RA",
            "G/C — strong protection against RA (OR ≈ 0.55)",
            "G/G — typical baseline",
        ),
    ]

    cards.append({
        "id": "hla-ra",
        "key": "rheumatoid_arthritis",
        "pgs_id": "PGS004133",
        "title_et": "Reumatoidartriit (HLA-DRB1 Shared Epitope ja T-raku signaaligeenid)",
        "title_en": "Rheumatoid Arthritis (HLA-DRB1 Shared Epitope & T-Cell Signaling Genes)",
        "risk_tier": ra_tier,
        "hla_call_et": ra_call_et,
        "hla_call_en": ra_call_en,
        "hla_odds_et": ra_odds_et,
        "hla_odds_en": ra_odds_en,
        "mechanism_et": ra_mech_et,
        "mechanism_en": ra_mech_en,
        "haplotypes": [
            {"name": "HLA-DRB1*04:01 (SE)", "rsid": se_rs, "alleles": se_gt, "copies": se_c, "source": se_src, "polarity": "risk"},
        ],
        "key_genes": ra_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS004133"),
    })

    # =========================================================================
    # KAART 5: Psoriaas (HLA-C*06:02 × ERAP1 + IL23R + TRAF3IP2 + TYK2)
    # =========================================================================
    if c0602_c is None:
        pso_tier = "missing"
        pso_call_et = "HLA-C*06:02 tag-markerid puuduvad"
        pso_call_en = "HLA-C*06:02 tag markers missing"
        pso_odds_et = "—"
        pso_odds_en = "—"
        pso_mech_et = "PSORS1 / HLA-C*06:02 tag-SNP-id (rs4406273 / rs10484554) ei ole sisendfailis kaetud."
        pso_mech_en = "PSORS1 / HLA-C*06:02 tag SNPs (rs4406273 / rs10484554) are not covered."
    elif c0602_c >= 1:
        c6_copy_et = "homosügoot (2/2)" if c0602_c >= 2 else "kandja (1 koopia)"
        c6_copy_en = "homozygote (2/2)" if c0602_c >= 2 else "carrier (1 copy)"
        pso_tier = "high" if (c0602_c >= 2 or erap_high_trim) else "moderate"
        ep_et = " × aktiivse ERAP1 epistaas" if erap_high_trim else ""
        ep_en = " × active ERAP1 epistasis" if erap_high_trim else ""
        pso_call_et = f"HLA-C*06:02 (PSORS1) {c6_copy_et}{ep_et}"
        pso_call_en = f"HLA-C*06:02 (PSORS1) {c6_copy_en}{ep_en}"
        pso_odds_et = "OR ≈ 8–10×" if c0602_c >= 2 else "OR ≈ 3,5–4,5× vs C*06:02-negatiivne"
        pso_odds_en = "OR ≈ 8–10×" if c0602_c >= 2 else "OR ≈ 3.5–4.5× vs C*06:02-negative"
        pso_mech_et = (
            f"HLA-C*06:02 on POSITIIVNE ({c0602_rs}={c0602_gt}; ~15% eestlastest kannab ≥1 koopiat). Strange jt 2010 "
            "(Nat Genet) näitasid, et ERAP1 (rs30187-T) toimib psoriaasis epistaatiliselt just HLA-C*06:02 kandjatel, "
            "trimmides autoantigeenseid peptiide (nt ADAMTSL5) CD8+ T-rakkudele esitlemiseks."
        )
        pso_mech_en = (
            f"HLA-C*06:02 is POSITIVE ({c0602_rs}={c0602_gt}; ~15% of Estonians carry ≥1 copy). Strange et al. 2010 "
            "(Nat Genet) demonstrated HLA-C*06:02 × ERAP1 epistasis: ERAP1 (rs30187-T) trims epidermal autoantigenic "
            "peptides (such as ADAMTSL5) specifically for presentation by HLA-C*06:02."
        )
    else:
        pso_tier = "protected" if (il23r_c or 0) >= 1 else "baseline"
        pso_call_et = "HLA-C*06:02 (PSORS1) negatiivne"
        pso_call_en = "HLA-C*06:02 (PSORS1) negative"
        pso_odds_et = "Madal PSORS1 baasrisk (C*06:02×ERAP1 epistaas puudub)"
        pso_odds_en = "Low PSORS1 baseline risk (C*06:02×ERAP1 epistasis absent)"
        pso_mech_et = "Peamine varajase algusega psoriaasi alleel HLA-C*06:02 (PSORS1) puudub, mistõttu ka C*06:02 × ERAP1 epistaas ei rakendu."
        pso_mech_en = "The major Type I psoriasis susceptibility allele HLA-C*06:02 (PSORS1) is absent, leaving C*06:02 × ERAP1 epistasis inactive."

    c6_is_neg = (c0602_c == 0)
    pso_genes = [
        _make_gene_row(
            mm, "ERAP1", "rs30187", "T", "info" if c6_is_neg else "risk",
            "Lys528Arg peptiidi-trimmija (epistaatiline HLA-C*06:02 kandjatel)",
            "Lys528Arg peptide trimmer (epistatic in HLA-C*06:02 carriers)",
            "T/T — C*06:02 puudumisel epistaatiline mõju puudub" if c6_is_neg else "T/T — võimendab HLA-C*06:02 autoantigeeni esitlust",
            "C/T — C*06:02 puudumisel neutraalne" if c6_is_neg else "C/T — mõõdukas C*06:02 modifikaator",
            "C/C (Arg528/Arg528) — kaitsev aeglasema trimmimisega ERAP1",
            "T/T — neutral without HLA-C*06:02" if c6_is_neg else "T/T — amplifies HLA-C*06:02 peptide presentation",
            "C/T — neutral without HLA-C*06:02" if c6_is_neg else "C/T — moderate modifier on HLA-C*06:02 background",
            "C/C (Arg528/Arg528) — protective slower-trimming ERAP1",
        ),
        _make_gene_row(
            mm, "IL23R", "rs11209026", "A", "protective",
            "Arg381Gln IL-23 retseptori kaitsevariant (IL-23 bioloogilise ravi sihtmärk)",
            "Arg381Gln IL-23 receptor protection (genetic mimic of IL-23 biologics)",
            "A/A — väga tugev kaitse psoriaasi vastu",
            "G/A — ~2,2× madalam psoriaasirisk (OR ≈ 0,45!)",
            "G/G — tavaline baastase",
            "A/A — very strong protection against psoriasis",
            "G/A — ~2.2× lower psoriasis risk (OR ≈ 0.45!)",
            "G/G — typical baseline",
        ),
        _make_gene_row(
            mm, "TRAF3IP2", "rs33980500", "T", "risk",
            "ACT1 Asp10Asn IL-17 signaaliadapter (psoriaas ja psoriaatiline artriit)",
            "ACT1 Asp10Asn IL-17 signaling adaptor (psoriasis & psoriatic arthritis)",
            "T/T — kõrge psoriaasi / psoriaatilise artriidi eelsoodumus",
            "C/T — ~1,85× kõrgem psoriaasi ja psoriaatilise artriidi risk",
            "C/C — TRAF3IP2 riskivariant puudub (~86% EST)",
            "T/T — high psoriasis & psoriatic arthritis predisposition",
            "C/T — ~1.85× higher psoriasis & psoriatic arthritis risk",
            "C/C — TRAF3IP2 risk variant absent (~86% EST)",
        ),
        _make_gene_row(
            mm, "TYK2", "rs34536443", "C", "protective",
            "TYK2 Pro1104Ala (geneetiline mudel selektiivsetele TYK2 inhibiitoritele)",
            "TYK2 Pro1104Ala (natural human genetic model for TYK2 inhibitors)",
            "C/C — väga tugev kaitse psoriaasi vastu",
            "G/C — ~2,5× madalam psoriaasirisk (OR ≈ 0,40!)",
            "G/G — tavaline baastase",
            "C/C — very strong protection against psoriasis",
            "G/C — ~2.5× lower psoriasis risk (OR ≈ 0.40!)",
            "G/G — typical baseline",
        ),
    ]

    cards.append({
        "id": "hla-psoriasis",
        "key": "psoriasis",
        "pgs_id": "PGS005307",
        "title_et": "Psoriaas (HLA-C*06:02 × ERAP1 epistaas ja IL-23/IL-17 telg)",
        "title_en": "Psoriasis (HLA-C*06:02 × ERAP1 Epistasis & IL-23/IL-17 Axis)",
        "risk_tier": pso_tier,
        "hla_call_et": pso_call_et,
        "hla_call_en": pso_call_en,
        "hla_odds_et": pso_odds_et,
        "hla_odds_en": pso_odds_en,
        "mechanism_et": pso_mech_et,
        "mechanism_en": pso_mech_en,
        "haplotypes": [
            {"name": "HLA-C*06:02", "rsid": c0602_rs, "alleles": c0602_gt, "copies": c0602_c, "source": c0602_src, "polarity": "risk"},
            {"name": "ERAP1 Lys528", "rsid": "rs30187", "alleles": erap_528_gt, "copies": erap_528_c, "source": erap_528_src, "polarity": "info" if c6_is_neg else "risk"},
        ],
        "key_genes": pso_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS005307"),
    })

    # =========================================================================
    # KAART 6: Sclerosis multiplex (HLA-DRB1*15:01 vs kaitsev HLA-A*02:01 + pleiotroopia!)
    # =========================================================================
    pleio_et = (
        "Evolutsiooniline pleiotroopia (DR15-DQ6.2 kompromiss): täpselt sama HLA-DRB1*15:01-DQB1*06:02 haplotüüp "
        "tõstab sclerosis multiplex'i (MS) suhtelist riski ~3× koopia kohta, kuid annab samal ajal ~25× domineeriva "
        "kaitse (OR ≈ 0,04) 1. tüüpi diabeedi (T1D) vastu!"
    )
    pleio_en = (
        "Antagonistic pleiotropy (the DR15-DQ6.2 trade-off): the exact same HLA-DRB1*15:01-DQB1*06:02 haplotype "
        "increases Multiple Sclerosis (MS) odds ~3× per copy while simultaneously conferring ~25× dominant protection "
        "(OR ≈ 0.04) against Type 1 Diabetes (T1D)!"
    )

    if dr15_c is None and a0201_c is None:
        ms_tier = "missing"
        ms_call_et = "HLA-DRB1*15:01 ja HLA-A*02:01 markerid puuduvad"
        ms_call_en = "HLA-DRB1*15:01 and HLA-A*02:01 markers missing"
        ms_odds_et = "—"
        ms_odds_en = "—"
        ms_mech_et = f"MS HLA tag-markerid ei ole sisendfailis kaetud. {pleio_et}"
        ms_mech_en = f"MS HLA tag markers are not covered in this file. {pleio_en}"
    elif dr15_c is None:
        na2 = a0201_c or 0
        ms_tier = "incomplete"
        a2_s_et = f"kaitsev HLA-A*02:01 ({na2} koopia{'t' if na2 > 1 else ''})" if na2 >= 1 else "HLA-A*02:01 negatiivne"
        a2_s_en = f"protective HLA-A*02:01 ({na2} cop{'ies' if na2 > 1 else 'y'})" if na2 >= 1 else "HLA-A*02:01 negative"
        ms_call_et = f"HLA-DRB1*15:01 katmata · {a2_s_et}"
        ms_call_en = f"HLA-DRB1*15:01 not assessed · {a2_s_en}"
        ms_odds_et = "Osaline katvus (DRB1*15:01 määramata)"
        ms_odds_en = "Incomplete coverage (DRB1*15:01 not assessed)"
        ms_mech_et = f"Peamine MS II klassi riskihaplotüüp HLA-DRB1*15:01 (rs3135388 / rs9271366) puudub sisendfailist ({a2_s_et}). {pleio_et}"
        ms_mech_en = f"Primary MS Class II risk haplotype HLA-DRB1*15:01 (rs3135388 / rs9271366) was not covered in input ({a2_s_en}). {pleio_en}"
    else:
        n15 = dr15_c
        na2 = a0201_c or 0
        a2_missing = (a0201_c is None)
        comb_or = (3.1 ** n15) * (0.64 ** na2)
        if n15 >= 2:
            ms_tier = "high"
            a2_tag_et = " (HLA-A*02:01 katmata)" if a2_missing else (f", osaliselt pehmendatud HLA-A*02:01 poolt ({na2} koopiat)" if na2 >= 1 else "")
            a2_tag_en = " (HLA-A*02:01 not assessed)" if a2_missing else (f", partially buffered by HLA-A*02:01 ({na2} cop{'ies' if na2 > 1 else 'y'})" if na2 >= 1 else "")
            ms_call_et = f"HLA-DRB1*15:01 homosügoot (2/2){a2_tag_et}"
            ms_call_en = f"HLA-DRB1*15:01 homozygote (2/2){a2_tag_en}"
        elif n15 == 1 and na2 >= 1:
            ms_tier = "moderate"
            ms_call_et = f"HLA-DRB1*15:01 kandja (1) + kaitsev HLA-A*02:01 ({na2} koopia{'t' if na2 > 1 else ''})"
            ms_call_en = f"HLA-DRB1*15:01 carrier (1) + protective HLA-A*02:01 ({na2} cop{'ies' if na2 > 1 else 'y'})"
        elif n15 == 1:
            ms_tier = "high"
            a2_abs_et = "HLA-A*02:01 katmata" if a2_missing else "kaitsev HLA-A*02:01 puudub"
            a2_abs_en = "HLA-A*02:01 not assessed" if a2_missing else "protective HLA-A*02:01 absent"
            ms_call_et = f"HLA-DRB1*15:01 kandja (1 koopia · {a2_abs_et})"
            ms_call_en = f"HLA-DRB1*15:01 carrier (1 copy · {a2_abs_en})"
        elif na2 >= 1:
            ms_tier = "protected"
            ms_call_et = f"HLA-DRB1*15:01 negatiivne + kaitsev HLA-A*02:01 ({na2} koopia{'t' if na2 > 1 else ''})"
            ms_call_en = f"HLA-DRB1*15:01 negative + protective HLA-A*02:01 ({na2} cop{'ies' if na2 > 1 else 'y'})"
        else:
            ms_tier = "baseline"
            a2_n_et = " · HLA-A*02:01 katmata" if a2_missing else ""
            a2_n_en = " · HLA-A*02:01 not assessed" if a2_missing else ""
            ms_call_et = f"HLA-DRB1*15:01 negatiivne (neutraalne HLA baas{a2_n_et})"
            ms_call_en = f"HLA-DRB1*15:01 negative (neutral HLA baseline{a2_n_en})"

        a2_or_note_et = " (HLA-A*02:01 katmata)" if a2_missing else ""
        a2_or_note_en = " (HLA-A*02:01 not assessed)" if a2_missing else ""
        ms_odds_et = f"II klassi HLA OR ≈ {fmt_num(comb_or, 2, '×', 'et')}{a2_or_note_et}" if a2_missing else f"Kombineeritud II×I klassi HLA OR ≈ {fmt_num(comb_or, 2, '×', 'et')}"
        ms_odds_en = f"Class II HLA OR ≈ {fmt_num(comb_or, 2, '×', 'en')}{a2_or_note_en}" if a2_missing else f"Combined Class II×I HLA OR ≈ {fmt_num(comb_or, 2, '×', 'en')}"
        a2_m_et = "I klassi kaitsev HLA-A*02:01 (rs2975033) on katmata." if a2_missing else f"ja I klassi kaitsev HLA-A*02:01 ({na2} koopiat; OR ≈ 0,64 koopia kohta, vähendab müeliinireaktiivset CD8+ autoimmuunsust) toimivad teineteise suhtes multiplikatiivselt."
        a2_m_en = "protective Class I HLA-A*02:01 (rs2975033) was not assessed in input." if a2_missing else f"and protective Class I HLA-A*02:01 ({na2} cop{'ies' if na2 != 1 else 'y'}; OR ≈ 0.64 per copy, restraining CNS myelin-autoreactive CD8+ T-cells) act multiplicatively."
        ms_mech_et = (
            f"II klassi HLA-DRB1*15:01 ({n15} koopiat; ~14–16% alleelisagedus Põhja-Euroopas, OR ≈ 3,1 koopia kohta) "
            f"{a2_m_et} {pleio_et}"
        )
        ms_mech_en = (
            f"Class II HLA-DRB1*15:01 ({n15} cop{'ies' if n15 != 1 else 'y'}; ~14–16% allele frequency in Northern Europe, "
            f"OR ≈ 3.1 per copy); {a2_m_en} {pleio_en}" if a2_missing else
            f"Class II HLA-DRB1*15:01 ({n15} cop{'ies' if n15 != 1 else 'y'}; ~14–16% allele frequency in Northern Europe, "
            f"OR ≈ 3.1 per copy) {a2_m_en} {pleio_en}"
        )

    ms_genes = [
        _make_gene_row(
            mm, "IL7R", "rs6897932", "T", "protective",
            "CD127 Thr244Ile eksoni 6 splaissing (vähendab lahustuvat sIL7Rα retseptorit)",
            "CD127 Thr244Ile exon 6 splicing (reduces soluble sIL7Rα decoy receptor)",
            "T/T (Ile244/Ile244) — kaitsev genotüüp (OR ≈ 0,70 vs C/C)",
            "C/T (Thr244/Ile244) — 1 kaitsev T-alleel (OR ≈ 0,83)",
            "C/C (Thr244/Thr244) — levinud baasgenotüüp (~52% EST)",
            "T/T (Ile244/Ile244) — protective genotype (OR ≈ 0.70 vs C/C)",
            "C/T (Thr244/Ile244) — 1 protective T allele (OR ≈ 0.83)",
            "C/C (Thr244/Thr244) — common baseline genotype (~52% EST)",
        ),
        _make_gene_row(
            mm, "IL2RA", "rs2104286", "C", "protective",
            "CD25 / IL-2 retseptor alfa (T-reg homöostaas, daklisumabi rada)",
            "CD25 / IL-2 receptor alpha (T-reg homeostasis)",
            "C/C — 2 kaitsvat C-alleeli (OR ≈ 0,74)",
            "T/C — 1 kaitsev C-alleel (OR ≈ 0,86)",
            "T/T — levinud baasgenotüüp",
            "C/C — 2 protective C alleles (OR ≈ 0.74)",
            "T/C — 1 protective C allele (OR ≈ 0.86)",
            "T/T — common baseline genotype",
        ),
        _make_gene_row(
            mm, "CD58", "rs2300747", "G", "protective",
            "CD58 / LFA-3 T-reg kostimulatsiooni võimendaja (FoxP3 ekspressioon)",
            "CD58 / LFA-3 T-reg costimulatory enhancer (boosts FoxP3)",
            "G/G — tugev CD58 kaitse MS vastu",
            "A/G — 1 kaitsev G-alleel (OR ≈ 0,82)",
            "A/A — levinud baastase (~77% EST)",
            "G/G — strong CD58 protection against MS",
            "A/G — 1 protective G allele (OR ≈ 0.82)",
            "A/A — common baseline (~77% EST)",
        ),
        _make_gene_row(
            mm, "TYK2", "rs34536443", "C", "protective",
            "TYK2 Pro1104Ala Th1/Th17 tsütokiinikaskaadi pidur",
            "TYK2 Pro1104Ala Th1/Th17 cytokine signaling brake",
            "C/C — väga tugev kaitse MS vastu",
            "G/C — kaitsev Ala1104 kandja (OR ≈ 0,65)",
            "G/G — tavaline baastase",
            "C/C — very strong protection against MS",
            "G/C — protective Ala1104 carrier (OR ≈ 0.65)",
            "G/G — typical baseline",
        ),
    ]

    cards.append({
        "id": "hla-ms",
        "key": "multiple_sclerosis",
        "pgs_id": "PGS001831",
        "title_et": "Sclerosis multiplex (HLA-DRB1*15:01 vs kaitsev HLA-A*02:01 ja DR15 pleiotroopia)",
        "title_en": "Multiple Sclerosis (HLA-DRB1*15:01 vs Protective HLA-A*02:01 & DR15 Pleiotropy)",
        "risk_tier": ms_tier,
        "hla_call_et": ms_call_et,
        "hla_call_en": ms_call_en,
        "hla_odds_et": ms_odds_et,
        "hla_odds_en": ms_odds_en,
        "mechanism_et": ms_mech_et,
        "mechanism_en": ms_mech_en,
        "dr15_copies": dr15_c,
        "a0201_copies": a0201_c,
        "pleiotropy_note_et": pleio_et,
        "pleiotropy_note_en": pleio_en,
        "haplotypes": [
            {"name": "HLA-DRB1*15:01 (DR15-DQ6.2)", "rsid": dr15_rs, "alleles": dr15_gt, "copies": dr15_c, "source": dr15_src, "polarity": "risk"},
            {"name": "HLA-A*02:01 (protective Class I)", "rsid": a0201_rs, "alleles": a0201_gt, "copies": a0201_c, "source": a0201_src, "polarity": "protective"},
        ],
        "key_genes": ms_genes,
        "pgs_context": _extract_pgs_context(pgs_by_id, "PGS001831"),
    })

    return {
        "sample_id": sample_id,
        "build": build,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "cards": cards,
    }


def _tier_badge_cls(tier: str) -> str:
    return {
        "high": "b-red",
        "moderate": "b-yel",
        "protected": "b-grn",
        "excluded": "b-grn",
        "baseline": "b-neu",
        "incomplete": "b-neu",
        "missing": "b-neu",
    }.get(tier, "b-neu")


def render_hla_autoimmune_html(hla_res: Optional[dict[str, Any]], lang: str = "et") -> str:
    """Renderdab täisraporti `#hla-autoimmune` sektsiooni 6 mehaanilise HLA & võtmegeenide kaardiga."""
    if not hla_res or not hla_res.get("cards"):
        return ""
    en = (lang == "en")
    sec_title = (
        "HLA Haplotype Interactions & Autoimmune Key-Gene Dissection (6 Conditions)"
        if en else
        "HLA haplotüüpide koostoime ja autoimmuunhaiguste võtmegeenide süvaanalüüs (6 seisundit)"
    )
    sec_intro = (
        "Why separate HLA from linear PGS? In HLA-linked conditions, risk depends on non-linear haplotype combinations "
        "(e.g., T1D DR3×DR4 trans-heterodimers vs dominant DR15-DQ6.2 protection, Celiac DQ2/DQ8 exclusion, and AS HLA-B*27×ERAP1 epistasis), "
        "whereas linear PGS models sum dozens of correlated MHC tag SNPs."
        if en else
        "Miks eraldada HLA tavalisest PGS-protsentiilist? Autoimmuunhaigustes toimib HLA mittelineaarselt "
        "(nt T1D DR3×DR4 trans-heterodimeeri sünergia vs domineeriv DR15-DQ6.2 kaitse, tsöliaakia DQ2/DQ8 >99% välistusreegel "
        "ning AS HLA-B*27×ERAP1 epistaas), samas kui lineaarne PGS liidab kümneid omavahel aheldunud MHC tag-SNP-e."
    )

    card_blocks = []
    for c in hla_res["cards"]:
        tier = c.get("risk_tier", "baseline")
        t_lbl = TIER_LABELS["en" if en else "et"].get(tier, tier)
        b_cls = _tier_badge_cls(tier)
        title = c["title_en"] if en else c["title_et"]
        h_call = c["hla_call_en"] if en else c["hla_call_et"]
        h_odds = c["hla_odds_en"] if en else c["hla_odds_et"]
        mech = c["mechanism_en"] if en else c["mechanism_et"]

        hap_chips = []
        for h in c.get("haplotypes", []):
            cp = h.get("copies")
            if cp is None:
                cp_txt = "missing" if en else "puudu"
                c_cls = "gt-chip"
            else:
                cp_txt = f"{cp}/2"
                c_cls = "gt-chip gt-warn" if (cp >= 1 and h.get("polarity", "risk") == "risk") else "gt-chip"
            src_s = tr_source(h.get("source", "PUUDU"), lang)
            hap_chips.append(
                f'<span class="{c_cls}"><b>{html.escape(h["name"])}</b>: {html.escape(cp_txt)} '
                f'<span class="muted">(<code>{html.escape(h["rsid"])}</code>={html.escape(h["alleles"])}, {html.escape(src_s)})</span></span>'
            )

        pgs_line = ""
        pc = c.get("pgs_context")
        if pc and pc.get("non_mhc_pct_est") is not None:
            nm_pct = fmt_pct(pc["non_mhc_pct_est"], lang)
            nm_z = float(pc.get("non_mhc_z_est") or 0.0)
            rel_nm = pc.get("relative_or_non_mhc")
            rel_s = f" · ~{fmt_num(float(rel_nm), 2, '×', lang)}" if rel_nm is not None else ""
            if en:
                pgs_line = (
                    f'<div class="s" style="margin:4px 0 8px"><b>Polygenic background outside MHC (<code>{html.escape(pc["pgs_id"])}</code>):</b> '
                    f'<b>{nm_pct}</b> (Z={nm_z:+.2f}, {pc.get("non_mhc_snps", 0)} non-MHC SNPs{rel_s})</div>'
                )
            else:
                pgs_line = (
                    f'<div class="s" style="margin:4px 0 8px"><b>Polügeenne taust väljaspool MHC-regiooni (<code>{html.escape(pc["pgs_id"])}</code>):</b> '
                    f'<b>{nm_pct}</b> (Z={nm_z:+.2f}, {pc.get("non_mhc_snps", 0)} mitte-MHC SNP-i{rel_s})</div>'
                )

        g_rows = []
        for g in c.get("key_genes", []):
            g_role = g["role_en"] if en else g["role_et"]
            g_eff = g["effect_en"] if en else g["effect_et"]
            gb = g.get("badge", "neutral")
            if gb == "risk":
                eb_cls = "dz-up"
            elif gb == "prot":
                eb_cls = "dz-dn"
            else:
                eb_cls = ""
            g_rows.append(
                f'<tr>'
                f'<td><b>{html.escape(g["gene"])}</b><div class="s">{html.escape(g_role)}</div></td>'
                f'<td><code>{html.escape(g["rsid"])}</code></td>'
                f'<td><b>{html.escape(g["alleles"])}</b></td>'
                f'<td class="{eb_cls}">{html.escape(g_eff)}</td>'
                f'</tr>'
            )

        th_g = "Key Gene &amp; Mechanism" if en else "Võtmegeen ja mehhanism"
        th_gt = "Genotype" if en else "Genotüüp"
        th_ef = "Your Mechanistic Interpretation" if en else "Mehaaniline tõlgendus sinu genotüübile"

        card_blocks.append(
            f'<div class="hla-card" id="{html.escape(c["id"])}">'
            f'<div class="hla-card-hdr">'
            f'<div><h3>{html.escape(title)}</h3>'
            f'<div style="margin-top:3px"><b>{html.escape(h_call)}</b> · <span class="muted">{html.escape(h_odds)}</span></div></div>'
            f'<span class="badge {b_cls}">{html.escape(t_lbl)}</span>'
            f'</div>'
            f'<div class="hla-hap-chips">{"".join(hap_chips)}</div>'
            f'<div class="hla-mech">{html.escape(mech)}</div>'
            f'{pgs_line}'
            f'<div class="tbl-wrap hla-tbl-wrap"><table class="drv-tbl">'
            f'<thead><tr><th>{th_g}</th><th>rsID</th><th>{th_gt}</th><th>{th_ef}</th></tr></thead>'
            f'<tbody>{"".join(g_rows)}</tbody></table></div>'
            f'</div>'
        )

    return (
        f'<section id="hla-autoimmune">'
        f'<h2>{html.escape(sec_title)}</h2>'
        f'<p class="s" style="margin:-6px 0 10px">{html.escape(sec_intro)}</p>'
        f'<div class="hla-grid">{"".join(card_blocks)}</div>'
        f'</section>'
    )


def render_hla_autoimmune_markdown(hla_res: Optional[dict[str, Any]], lang: str = "et") -> str:
    """Renderdab Markdown-kokkuvõtte (lisatakse `pgs_kokkuvote.md` lõppu)."""
    if not hla_res or not hla_res.get("cards"):
        return ""
    en = (lang == "en")
    lines = [
        "## Mechanistic HLA Haplotype Interactions & Autoimmune Key Genes"
        if en else
        "## Mehaaniline HLA haplotüüpide koostoime ja autoimmuunhaiguste võtmegeenid",
        "",
    ]
    for c in hla_res["cards"]:
        title = c["title_en"] if en else c["title_et"]
        h_call = c["hla_call_en"] if en else c["hla_call_et"]
        h_odds = c["hla_odds_en"] if en else c["hla_odds_et"]
        mech = c["mechanism_en"] if en else c["mechanism_et"]
        lines.append(f"### {title}")
        lines.append(f"- **{'HLA Genotype Call' if en else 'HLA haplotüübi hinnang'}:** **{h_call}** ({h_odds})")
        hap_parts = []
        for h in c.get("haplotypes", []):
            cp_v = h.get("copies")
            cp_lbl = ("missing" if en else "puudu") if cp_v is None else f"{cp_v}/2"
            hap_parts.append(f"`{h['name']}` ({h['rsid']}={h['alleles']}, {cp_lbl})")
        hap_s = ", ".join(hap_parts)
        lines.append(f"- **{'Tag Haplotypes' if en else 'Tag-haplotüübid'}:** {hap_s}")
        pc = c.get("pgs_context")
        if pc and pc.get("non_mhc_pct_est") is not None:
            nm_pct = fmt_pct(pc["non_mhc_pct_est"], lang)
            nm_z = float(pc.get("non_mhc_z_est") or 0.0)
            lbl_p = "Non-MHC polygenic background" if en else "Mitte-MHC polügeenne taust"
            lines.append(f"- **{lbl_p} (`{pc['pgs_id']}`):** **{nm_pct}** (Z={nm_z:+.2f})")
        lines.append(f"- **{'Mechanism' if en else 'Mehhanism'}:** {mech}")
        lines.append("")
        lines.append(
            "| Gene | rsID | Genotype | Interpretation |"
            if en else
            "| Geen | rsID | Genotüüp | Tõlgendus |"
        )
        lines.append("|---|---|---|---|")
        for g in c.get("key_genes", []):
            eff = (g["effect_en"] if en else g["effect_et"]).replace("|", "/")
            lines.append(f"| **{g['gene']}** | `{g['rsid']}` | **{g['alleles']}** | {eff} |")
        lines.append("")
    return "\n".join(lines)
