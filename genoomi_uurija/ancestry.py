"""Päritolu v2 (Pillar C):
  1. ISOGG Y-DNA haplogrupid nii GRCh37 (hg19) kui GRCh38 (hg38) koordinaatidel.
  2. PhyloTree Build 17 mtDNA haplogrupid + rCRS.
  3. Võrguvaba autosoomne AIM populatsioonisarnasuse (afiinsuse) hindamine 9 gnomAD
     viitepopulatsiooni suhtes (EST, FIN, NFE_NW, NFE_SE, ASJ, EAS, SAS, AFR, AMR)
     koos inline-SVG graafiku ja kakskeelsete (ET/EN) teaduslike märkustega.
"""
from __future__ import annotations

import gzip
import html
import json
import math
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Optional

from . import REF_DIR
from .formats import BASES, is_palindromic, norm_chrom, revcomp
from .i18n import fmt_num

AIM_EPS = 0.001
AIM_AFFINITY_TAU = 0.25
AIM_EUR_TAU = 0.08
AIM_MIN_RECOMMENDED = 30

EUR_SUBPOPS = ("EST", "FIN", "NFE_NW", "NFE_SE", "ASJ")
CONTINENTAL_ORDER = ("EUR", "EAS", "SAS", "AFR", "AMR")

REGION_LABELS = {
    "et": {
        "EUR": "Euroopa (EUR)",
        "EAS": "Ida-Aasia (EAS)",
        "SAS": "Lõuna-Aasia (SAS)",
        "AFR": "Aafrika (AFR)",
        "AMR": "Ameerika segapäritolu (AMR)",
    },
    "en": {
        "EUR": "European (EUR)",
        "EAS": "East Asian (EAS)",
        "SAS": "South Asian (SAS)",
        "AFR": "African (AFR)",
        "AMR": "Admixed American (AMR)",
    },
}

REGION_COLORS = {
    "EUR": "#2563eb",
    "EUR_SUB": "#6366f1",
    "EAS": "#0d9488",
    "SAS": "#d97706",
    "AFR": "#9333ea",
    "AMR": "#e11d48",
}

CAVEAT_ET = (
    "Teaduslik märkus: Autosoomsed päritolumarkerid (AIM-id, gnomAD viitepopulatsioonid) "
    "hindavad geneetilist sarnasust (afiinsust) võrdlusrühmade suhtes Hardy-Weinbergi "
    "tõepära põhjal. Need skoorid EI OLE täpsed sugupuulised ega rahvuslikud protsendid — "
    "lähedased Euroopa rahvad (nt Eesti, Soome, Loode-Euroopa) jagavad enamikku variatsioonist "
    "ning segapäritolu korral võib tulemus langeda vahepealsete viiterühmade lähedale."
)

CAVEAT_EN = (
    "Scientific note: Autosomal Ancestry Informative Markers (AIMs, gnomAD reference populations) "
    "estimate relative genetic similarity (affinity) to reference cohorts via Hardy-Weinberg "
    "genotype log-likelihood. These indices are NOT exact genealogical or nationality percentages — "
    "closely related European groups (e.g., Estonian, Finnish, NW European) share the vast majority "
    "of genetic variation, and admixed individuals may show intermediate affinity across reference groups."
)


# ---------------------------------------------------------------------------
# 1. Y-DNA (ISOGG GRCh37 & GRCh38) ja mtDNA (PhyloTree 17 + rCRS)
# ---------------------------------------------------------------------------


def call_ydna_isogg(y_rows: dict[int, dict[str, Any]], build: str = "GRCh37", ref_dir: Optional[Path] = None) -> dict[str, Any]:
    """Määrab ISOGG Y-DNA haplogrupi nii GRCh37 (hg19) kui GRCh38 (hg38) koordinaatidel."""
    rdir = Path(ref_dir) if ref_dir is not None else REF_DIR
    is_38 = str(build).upper() in ("GRCH38", "HG38")
    b_norm = "GRCh38" if is_38 else "GRCh37"
    if not y_rows:
        return {"status": "puuduvad_Y_andmed", "build": b_norm, "haplogroup": None}

    pos_file = rdir / ("yleaf_isogg_positions_hg38.txt.gz" if is_38 else "yleaf_isogg_positions_hg19.txt.gz")
    tree_file = rdir / "yleaf_isogg_tree.json.gz"
    if not pos_file.exists() or not tree_file.exists():
        return {
            "status": "grch38_y_puu_puudu" if is_38 else "viitefailid_puudu",
            "build": b_norm,
            "haplogroup": None,
            "note": f"Puudub viitefail: {pos_file.name}",
        }

    with gzip.open(tree_file, "rt", encoding="utf-8") as fh:
        tree = json.load(fh)
    children = {c for chs in tree.values() for c in chs}
    paths: dict[str, list[str]] = {}

    def dfs(node: str, cur: list[str]) -> None:
        paths[node] = cur
        for ch in tree.get(node, []):
            if ch not in paths:
                dfs(ch, cur + [ch])

    for r in [n for n in tree if n not in children]:
        dfs(r, [r])

    hg_der: dict[str, dict[int, tuple]] = defaultdict(dict)
    hg_anc: dict[str, dict[int, tuple]] = defaultdict(dict)
    matched_pos: set[int] = set()
    with gzip.open(pos_file, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7 or not parts[3].isdigit():
                continue
            marker, hg, pos, anc, der = parts[1], parts[2], int(parts[3]), parts[5].upper(), parts[6].upper()
            u = y_rows.get(pos)
            if not u or u.get("is_het"):
                continue
            ub = str(u.get("base", "")).upper()
            if ub not in BASES or anc not in BASES or der not in BASES:
                continue
            v_ref = str(u.get("vcf_ref") or "").upper()
            v_alt = str(u.get("vcf_alt") or "").upper()
            su = {v_ref, v_alt} - {"", "."}
            if len(su) == 2 and su <= BASES and su != {anc, der}:
                continue
            matched_pos.add(pos)
            if ub == der:
                hg_der[hg][pos] = (marker, pos, f"{anc}->{der}", ub, u.get("rsid", ""))
            elif ub == anc:
                hg_anc[hg][pos] = (marker, pos, f"{anc}->{der}", ub, u.get("rsid", ""))

    def lookup(node: str):
        d, a = dict(hg_der.get(node, {})), dict(hg_anc.get(node, {}))
        d.update(hg_der.get(node + "~", {}))
        a.update(hg_anc.get(node + "~", {}))
        return d, a

    scored = []
    for node, path in paths.items():
        if node.endswith("*"):
            continue
        p_der, p_anc = {}, {}
        node_der, _ = lookup(node)
        for p in path:
            d, a = lookup(p)
            p_der.update(d)
            p_anc.update(a)
        if p_der:
            scored.append((len(p_der) - 3.0 * len(p_anc) + 0.01 * len(path), len(p_der), len(p_anc), len(node_der), len(path), node, path))

    if not scored:
        return {"status": "ei_leitud", "build": b_norm, "haplogroup": None, "matched_y_positions": len(matched_pos)}

    scored.sort(key=lambda x: (-x[0], -x[1], x[2], -x[3], -x[4]))
    supported_chain, deepest = [], scored[0][5]
    for p in scored[0][6]:
        d, a = lookup(p)
        if d:
            deepest = p
            supported_chain.append({"clade": p, "derived_count": len(d), "ancestral_count": len(a), "key_markers": [x[0] for x in list(d.values())[:6]]})
    return {
        "status": "ok",
        "build": b_norm,
        "ref_file": pos_file.name,
        "haplogroup": deepest,
        "matched_y_positions": len(matched_pos),
        "path_derived_total": scored[0][1],
        "path_ancestral_total": scored[0][2],
        "supported_chain": supported_chain,
    }


def call_mtdna_phylotree(mt_rows: list[dict], ref_dir: Optional[Path] = None) -> dict[str, Any]:
    rdir = Path(ref_dir) if ref_dir is not None else REF_DIR
    tree_f, w_f, rcrs_f = rdir / "pt17_tree.xml.gz", rdir / "pt17_weights.txt.gz", rdir / "rCRS_NC_012920.1.fasta"
    if not mt_rows:
        return {"status": "puuduvad_MT_andmed", "haplogroup": None}
    if not (tree_f.exists() and w_f.exists() and rcrs_f.exists()):
        return {"status": "viitefailid_puudu", "haplogroup": None}

    rcrs = "".join(l.strip().upper() for l in rcrs_f.read_text(encoding="utf-8").splitlines() if not l.startswith(">"))
    weights: dict[str, float] = {}
    with gzip.open(w_f, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split("\t")
            if len(parts) >= 2:
                try:
                    weights[parts[0].strip()] = float(parts[1])
                except ValueError:
                    pass

    tested = {
        r["pos"]: {**r, "rcrs_base": rcrs[r["pos"] - 1]}
        for r in mt_rows
        if 1 <= r["pos"] <= len(rcrs)
        and r["base"].upper() in BASES
        and (not r["vcf_ref"] or rcrs[r["pos"] - 1] in (r["vcf_ref"].upper(), r["vcf_alt"].upper()))
    }
    obs_diffs = {p: f"{p}{r['base'].upper()}" for p, r in tested.items() if r["base"].upper() != r["rcrs_base"]}
    obs_set = set(obs_diffs.values())

    with gzip.open(tree_f, "rb") as fh:
        root = ET.parse(fh).getroot()
    hg_profiles: dict[str, tuple[list[str], dict[int, str]]] = {}

    def dfs(el, path: list[str], cur: dict[int, str]) -> None:
        for child in el.findall("haplogroup"):
            name = child.attrib.get("name", "")
            ns = dict(cur)
            for p_el in child.findall("./details/poly"):
                if not p_el.text:
                    continue
                m = re.fullmatch(r"(\d+)([ACGTacgt])", p_el.text.strip().rstrip("!"))
                if m:
                    pos, base = int(m.group(1)), m.group(2).upper()
                    if 1 <= pos <= len(rcrs):
                        ns.pop(pos, None) if base == rcrs[pos - 1] else ns.__setitem__(pos, base)
            hg_profiles[name] = (path + [name], ns)
            dfs(child, path + [name], ns)

    dfs(root, [], {})
    mw = lambda mut: weights.get(mut, 10.0)
    w_obs = sum(mw(m) for m in obs_set)
    scored = []
    for name, (path, state) in hg_profiles.items():
        exp = {f"{pos}{b}" for pos, b in state.items() if pos in tested}
        found, miss, extra = exp & obs_set, exp - obs_set, obs_set - exp
        wf, we = sum(mw(m) for m in found), sum(mw(m) for m in exp)
        kulc = 1.0 if (we == 0 and w_obs == 0) else (0.0 if (we == 0 or w_obs == 0) else 0.5 * ((wf / we) + (wf / w_obs)))
        scored.append((kulc, len(found), len(miss), len(extra), len(exp), name, sorted(found), sorted(miss), sorted(extra), path))

    scored.sort(key=lambda x: (-x[0], -x[1], x[2], x[3], len(x[9])))
    best = scored[0]
    return {
        "status": "ok", "haplogroup": best[5], "score": round(best[0], 4), "valid_tested_mt_snps": len(tested),
        "observed_rcrs_diffs": sorted(obs_diffs.values()), "found_defining": best[6], "missing_defining": best[7], "extra_variants": best[8],
        "top5": [{"haplogroup": r[5], "score": round(r[0], 4), "found": r[1], "expected": r[4], "missing": r[2]} for r in scored[:5]],
    }


# ---------------------------------------------------------------------------
# 2. Autosoomsed päritolumarkerid (AIM) — gnomAD 9 populatsiooni
# ---------------------------------------------------------------------------


def load_aim_reference(aim_ref_path: Optional[Path] = None) -> Optional[dict[str, Any]]:
    p = Path(aim_ref_path) if aim_ref_path is not None else (REF_DIR / "aim_ref_pops.json.gz")
    if not p.exists():
        return None
    if p.suffix.lower() == ".gz":
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(p.read_text(encoding="utf-8"))


def load_aim_targets(build: str = "GRCh37", aim_ref_path: Optional[Path] = None) -> tuple[dict[str, set[int]], set[str]]:
    """Tagastab `(pos_by_chrom, rsid_set)` ühe läbimisega `scan_raw_vcf` skaneerimiseks."""
    ref_data = load_aim_reference(aim_ref_path)
    by_chr: dict[str, set[int]] = defaultdict(set)
    rsids: set[str] = set()
    if not ref_data:
        return {}, rsids
    pos_key = "pos38" if str(build).upper() in ("GRCH38", "HG38") else "pos37"
    for m in ref_data.get("markers", []):
        ch = norm_chrom(m["chrom"])
        pos = m.get(pos_key) or m.get("pos37")
        if pos:
            by_chr[ch].add(int(pos))
        rs = m.get("rsid")
        if rs:
            rsids.add(rs)
    return dict(by_chr), rsids


get_aim_targets = load_aim_targets


def _extract_alt_count(marker: dict[str, Any], obs: Any) -> Optional[int]:
    if obs is None:
        return None
    m_ref = str(marker["ref"]).upper()
    m_alt = str(marker["alt"]).upper()
    if isinstance(obs, int) and obs in (0, 1, 2):
        return obs

    alleles_str = ""
    v_ref = v_alt = ""
    if isinstance(obs, str):
        alleles_str = obs.strip().upper()
    elif isinstance(obs, dict):
        if obs.get("is_miss"):
            return None
        v_ref = str(obs.get("ref") or obs.get("vcf_ref") or "").upper()
        v_alt = str(obs.get("alt") or obs.get("vcf_alt") or "").upper()
        if "alleles" in obs and obs["alleles"] not in (None, "", "./.", "—"):
            alleles_str = str(obs["alleles"]).strip().upper()
        elif "alt_count" in obs and obs["alt_count"] in (0, 1, 2) and (not v_ref or (v_ref == m_ref and v_alt == m_alt)):
            return int(obs["alt_count"])
        elif "alt_ds" in obs and obs["alt_ds"] is not None and v_ref in BASES and v_alt in BASES:
            ds = float(obs["alt_ds"])
            if {v_ref, v_alt} == {m_ref, m_alt}:
                val = ds if v_alt == m_alt else (2.0 - ds)
                return max(0, min(2, int(round(val))))
            if not is_palindromic(m_ref, m_alt) and {revcomp(v_ref), revcomp(v_alt)} == {m_ref, m_alt}:
                val = ds if revcomp(v_alt) == m_alt else (2.0 - ds)
                return max(0, min(2, int(round(val))))
            return None
    else:
        return None

    if not alleles_str or any(tok in alleles_str for tok in (".", "-", "?", "0", "N")):
        return None
    if "/" in alleles_str:
        parts = [a.strip() for a in alleles_str.split("/") if a.strip()]
    elif "|" in alleles_str:
        parts = [a.strip() for a in alleles_str.split("|") if a.strip()]
    elif len(alleles_str) == 2:
        parts = [alleles_str[0], alleles_str[1]]
    else:
        return None

    if len(parts) != 2 or any(a not in BASES for a in parts):
        return None

    aligned = parts
    if v_ref in BASES and v_alt in BASES:
        if {v_ref, v_alt} == {m_ref, m_alt}:
            pass
        elif not is_palindromic(m_ref, m_alt) and {revcomp(v_ref), revcomp(v_alt)} == {m_ref, m_alt}:
            aligned = [revcomp(a) for a in parts]
        else:
            return None
    else:
        pset = set(parts)
        if pset.issubset({m_ref, m_alt}):
            pass
        elif not is_palindromic(m_ref, m_alt) and pset.issubset({revcomp(m_ref), revcomp(m_alt)}):
            aligned = [revcomp(a) for a in parts]
        else:
            return None

    if not set(aligned).issubset({m_ref, m_alt}):
        return None
    return sum(1 for a in aligned if a == m_alt)


def _normalize_obs_index(obs_variants: Any) -> tuple[dict[tuple[str, int], Any], dict[str, Any]]:
    by_pos: dict[tuple[str, int], Any] = {}
    by_rsid: dict[str, Any] = {}
    if not obs_variants:
        return by_pos, by_rsid
    if isinstance(obs_variants, dict):
        if "by_pos" in obs_variants or "by_rsid" in obs_variants:
            raw_bp = obs_variants.get("by_pos") or {}
            for k, v in raw_bp.items():
                if isinstance(k, tuple) and len(k) == 2:
                    by_pos[(norm_chrom(k[0]), int(k[1]))] = v
                elif isinstance(v, dict):
                    ch = norm_chrom(k)
                    for pos_k, rec in v.items():
                        by_pos[(ch, int(pos_k))] = rec
            for rs, rec in (obs_variants.get("by_rsid") or {}).items():
                by_rsid[str(rs)] = rec
            return by_pos, by_rsid
        for k, v in obs_variants.items():
            if isinstance(k, tuple) and len(k) == 2:
                by_pos[(norm_chrom(k[0]), int(k[1]))] = v
            elif isinstance(k, str):
                if k.startswith("rs"):
                    by_rsid[k] = v
                elif ":" in k:
                    parts = k.split(":")
                    if len(parts) >= 2 and parts[1].isdigit():
                        by_pos[(norm_chrom(parts[0]), int(parts[1]))] = v
        return by_pos, by_rsid
    if isinstance(obs_variants, Iterable):
        for rec in obs_variants:
            if not isinstance(rec, dict):
                continue
            rs = rec.get("rsid")
            if rs and str(rs).startswith("rs"):
                by_rsid[str(rs)] = rec
            ch, pos = rec.get("chrom"), rec.get("pos")
            if ch is not None and pos is not None:
                try:
                    by_pos[(norm_chrom(ch), int(pos))] = rec
                except ValueError:
                    pass
    return by_pos, by_rsid


def _hwe_log_prob(alt_count: int, p_raw: float, eps: float = AIM_EPS) -> float:
    p = max(eps, min(1.0 - eps, float(p_raw)))
    if alt_count == 2:
        return 2.0 * math.log(p)
    if alt_count == 0:
        return 2.0 * math.log(1.0 - p)
    return math.log(2.0 * p * (1.0 - p))


def estimate_autosomal_ancestry(
    obs_variants: Any,
    aim_ref_path: Optional[Path] = None,
    build: str = "GRCh37",
    eps: float = AIM_EPS,
    tau: float = AIM_AFFINITY_TAU,
) -> dict[str, Any]:
    """Hindab autosoomset geneetilist afiinsust 9 gnomAD viitepopulatsiooni suhtes (AIM Hardy-Weinberg LL)."""
    ref_path = Path(aim_ref_path) if aim_ref_path is not None else (REF_DIR / "aim_ref_pops.json.gz")
    ref_data = load_aim_reference(ref_path)
    if not ref_data:
        return {
            "status": "viitefail_puudu",
            "build": build,
            "matched_aims": 0,
            "total_aims": 0,
            "closest_population": None,
            "caveat_et": CAVEAT_ET,
            "caveat_en": CAVEAT_EN,
        }

    markers = ref_data.get("markers", [])
    pop_meta = ref_data.get("populations", {})
    pop_order = ref_data.get("population_order") or list(pop_meta.keys())
    pos_key = "pos38" if str(build).upper() in ("GRCH38", "HG38") else "pos37"
    by_pos, by_rsid = _normalize_obs_index(obs_variants)

    ll: dict[str, float] = {p: 0.0 for p in pop_order}
    matched = matched_by_pos = matched_by_rsid = 0

    for m in markers:
        ch = norm_chrom(m["chrom"])
        pos = m.get(pos_key)
        rsid = m.get("rsid", "")
        obs = by_pos.get((ch, int(pos))) if pos else None
        used_pos = obs is not None
        if obs is None and rsid:
            obs = by_rsid.get(rsid)
        alt_count = _extract_alt_count(m, obs)
        if alt_count is None:
            continue
        af_map = m["af"]
        for p in pop_order:
            ll[p] += _hwe_log_prob(alt_count, af_map[p], eps=eps)
        matched += 1
        if used_pos:
            matched_by_pos += 1
        else:
            matched_by_rsid += 1

    total_aims = len(markers)
    if matched == 0:
        return {
            "status": "puuduvad_AIM_andmed",
            "build": build,
            "matched_aims": 0,
            "total_aims": total_aims,
            "coverage_pct": 0.0,
            "closest_population": None,
            "populations": [],
            "continental": [],
            "european_subpops": [],
            "caveat_et": CAVEAT_ET,
            "caveat_en": CAVEAT_EN,
        }

    max_ll = max(ll.values())
    max_mean_ll = max_ll / matched
    raw_weights = {p: math.exp(((ll[p] / matched) - max_mean_ll) / tau) for p in pop_order}
    w_sum = sum(raw_weights.values()) or 1.0

    pop_rows = []
    for p in pop_order:
        meta = pop_meta.get(p, {}) if isinstance(pop_meta, dict) else {}
        mean_ll = ll[p] / matched
        delta_ll = ll[p] - max_ll
        delta_mean = mean_ll - max_mean_ll
        aff_idx = 100.0 * math.exp(delta_mean / tau)
        rel_share = 100.0 * raw_weights[p] / w_sum
        pop_rows.append({
            "code": p,
            "name_en": meta.get("name_en", p),
            "name_et": meta.get("name_et", p),
            "region": meta.get("region", p),
            "log_likelihood": round(ll[p], 3),
            "mean_ll": round(mean_ll, 5),
            "delta_ll": round(delta_ll, 3),
            "delta_mean_ll": round(delta_mean, 5),
            "affinity_index": round(aff_idx, 1),
            "relative_share_pct": round(rel_share, 1),
        })
    pop_rows.sort(key=lambda r: (-r["log_likelihood"], r["code"]))

    by_region: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in pop_rows:
        by_region[r["region"]].append(r)

    cont_best = []
    for reg in CONTINENTAL_ORDER:
        sub = by_region.get(reg)
        if sub:
            cont_best.append((reg, max(sub, key=lambda x: x["log_likelihood"])))

    cont_max_mean = max(r["mean_ll"] for _, r in cont_best)
    cont_weights = {reg: math.exp((r["mean_ll"] - cont_max_mean) / tau) for reg, r in cont_best}
    cont_w_sum = sum(cont_weights.values()) or 1.0
    continental_rows = []
    for reg, r in cont_best:
        d_mean = r["mean_ll"] - cont_max_mean
        continental_rows.append({
            "region": reg,
            "name_en": REGION_LABELS["en"].get(reg, reg),
            "name_et": REGION_LABELS["et"].get(reg, reg),
            "best_subpop": r["code"],
            "log_likelihood": r["log_likelihood"],
            "mean_ll": r["mean_ll"],
            "delta_ll": round(r["log_likelihood"] - max_ll, 3),
            "affinity_index": round(100.0 * math.exp(d_mean / tau), 1),
            "relative_share_pct": round(100.0 * cont_weights[reg] / cont_w_sum, 1),
        })
    continental_rows.sort(key=lambda r: (-r["log_likelihood"], r["region"]))

    eur_rows_raw = [r for r in pop_rows if r["code"] in EUR_SUBPOPS]
    eur_rows = []
    if eur_rows_raw:
        eur_max_ll = max(r["log_likelihood"] for r in eur_rows_raw)
        eur_max_mean = eur_max_ll / matched
        eur_w = {r["code"]: math.exp((r["mean_ll"] - eur_max_mean) / AIM_EUR_TAU) for r in eur_rows_raw}
        eur_w_sum = sum(eur_w.values()) or 1.0
        for r in eur_rows_raw:
            d_mean_eur = r["mean_ll"] - eur_max_mean
            eur_rows.append({
                "code": r["code"],
                "name_en": r["name_en"],
                "name_et": r["name_et"],
                "log_likelihood": r["log_likelihood"],
                "mean_ll": r["mean_ll"],
                "delta_ll_eur": round(r["log_likelihood"] - eur_max_ll, 3),
                "eu_affinity_index": round(100.0 * math.exp(d_mean_eur / AIM_EUR_TAU), 1),
                "eu_relative_share_pct": round(100.0 * eur_w[r["code"]] / eur_w_sum, 1),
            })
        eur_rows.sort(key=lambda r: (-r["log_likelihood"], r["code"]))

    top1 = pop_rows[0]
    top2 = pop_rows[1] if len(pop_rows) > 1 else None
    ll_gap = round(top1["log_likelihood"] - top2["log_likelihood"], 3) if top2 else 0.0

    return {
        "status": "ok",
        "build": build,
        "matched_aims": matched,
        "total_aims": total_aims,
        "coverage_pct": round(100.0 * matched / total_aims, 1) if total_aims else 0.0,
        "matched_by_pos": matched_by_pos,
        "matched_by_rsid": matched_by_rsid,
        "low_coverage_warning": matched < AIM_MIN_RECOMMENDED,
        "closest_population": top1["code"],
        "closest_name_en": top1["name_en"],
        "closest_name_et": top1["name_et"],
        "closest_region": top1["region"],
        "second_population": top2["code"] if top2 else None,
        "ll_gap_top2": ll_gap,
        "populations": pop_rows,
        "continental": continental_rows,
        "european_subpops": eur_rows,
        "caveat_et": CAVEAT_ET,
        "caveat_en": CAVEAT_EN,
    }


def render_aim_svg(aim_res: dict[str, Any], lang: str = "et") -> str:
    """Genereerib puhta inline-SVG horisontaalse AIM populatsiooniafiinsuse graafiku (0 JS-teeki)."""
    pops = aim_res.get("populations") or []
    if not aim_res or aim_res.get("status") != "ok" or not pops:
        return ""
    en = (lang == "en")

    width = 660
    left_pad = 196
    bar_max_w = 320
    right_x = left_pad + bar_max_w + 10
    top_pad = 44
    row_h = 28
    bar_h = 16
    bottom_pad = 30
    height = top_pad + len(pops) * row_h + bottom_pad

    closest_lbl = aim_res.get("closest_name_en" if en else "closest_name_et") or aim_res.get("closest_population") or "—"
    matched = aim_res.get("matched_aims", 0)
    total = aim_res.get("total_aims", 0)
    hdr_left = (
        f"Autosomal AIM Genetic Affinity ({matched}/{total} markers)"
        if en else
        f"Autosoomsete AIM-ide geneetiline afiinsus ({matched}/{total} markerit)"
    )
    hdr_right = f"Closest: {closest_lbl}" if en else f"Lähim viiterühm: {closest_lbl}"
    aria_lbl = (
        "Autosomal AIM population genetic affinity horizontal bar chart"
        if en else
        "Autosoomsete AIM-ide populatsiooni geneetilise afiinsuse tulpdiagramm"
    )

    parts = [
        f'<svg class="aim-svg" viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="{html.escape(aria_lbl)}">',
        f'<text x="12" y="20" font-size="13" font-weight="700" fill="var(--fg)">{html.escape(hdr_left)}</text>',
        f'<text x="{width - 12}" y="20" text-anchor="end" font-size="11.5" font-weight="600" fill="var(--pri)">{html.escape(hdr_right)}</text>',
    ]

    grid_bottom = top_pad + len(pops) * row_h - 4
    for tick in (0, 25, 50, 75, 100):
        gx = left_pad + bar_max_w * (tick / 100.0)
        parts.append(
            f'<line x1="{gx:.1f}" y1="{top_pad - 6}" x2="{gx:.1f}" y2="{grid_bottom}" '
            f'stroke="var(--bdr)" stroke-width="1" stroke-dasharray="3,3" opacity="0.6"/>'
        )
        parts.append(
            f'<text x="{gx:.1f}" y="{grid_bottom + 15}" text-anchor="middle" font-size="10" fill="var(--muted)">{tick}</text>'
        )

    axis_title = "Relative Affinity Index (0–100)" if en else "Suhteline afiinsusindeks (0–100)"
    parts.append(
        f'<text x="{left_pad + bar_max_w / 2:.1f}" y="{height - 3}" text-anchor="middle" font-size="10" fill="var(--muted)">{html.escape(axis_title)}</text>'
    )

    for idx, r in enumerate(pops):
        y_row = top_pad + idx * row_h
        y_bar = y_row + 2
        y_txt = y_row + 14
        aff = max(0.0, min(100.0, float(r.get("affinity_index", 0.0))))
        bw = max(3.0, bar_max_w * (aff / 100.0))
        reg = r.get("region", "EUR")
        if idx == 0:
            col = REGION_COLORS.get(reg, "var(--pri)")
        elif reg == "EUR":
            col = REGION_COLORS["EUR_SUB"]
        else:
            col = REGION_COLORS.get(reg, "#64748b")

        lbl = r.get("name_en" if en else "name_et") or r["code"]
        fw = "700" if idx == 0 else "500"
        d_ll = float(r.get("delta_ll", 0.0))
        d_txt = "ref (0)" if abs(d_ll) < 0.05 else f"ΔLL {d_ll:+.1f}"
        val_str = f"{fmt_num(aff, 1, '', lang)}  ({d_txt})"

        parts.append(
            f'<text x="{left_pad - 10}" y="{y_txt}" text-anchor="end" font-size="12" font-weight="{fw}" fill="var(--fg)">{html.escape(lbl)}</text>'
        )
        parts.append(
            f'<rect x="{left_pad}" y="{y_bar}" width="{bar_max_w}" height="{bar_h}" rx="5" fill="var(--tag)" opacity="0.65"/>'
        )
        parts.append(
            f'<rect x="{left_pad}" y="{y_bar}" width="{bw:.1f}" height="{bar_h}" rx="5" fill="{col}" opacity="{"0.95" if idx == 0 else "0.78"}"/>'
        )
        parts.append(
            f'<text x="{right_x}" y="{y_txt}" font-size="11.5" font-weight="{fw}" fill="var(--fg)">{html.escape(val_str)}</text>'
        )

    parts.append("</svg>")
    return "".join(parts)


_render_aim_svg = render_aim_svg


def render_ancestry_section_html(anc_res: Optional[dict[str, Any]], lang: str = "et") -> str:
    """Genereerib täisraporti Päritolu v2 sektsiooni (Y-DNA, mtDNA, autosoomne AIM SVG + Euroopa tabel + märkus)."""
    if not anc_res:
        return ""
    en = (lang == "en")
    ydna = anc_res.get("ydna") or {}
    mtdna = anc_res.get("mtdna") or {}
    aim = anc_res.get("autosomal_aim") or anc_res.get("autosomal") or {}

    y_hg = ydna.get("haplogroup") or "—"
    y_st = ydna.get("status", "")
    y_build = ydna.get("build", anc_res.get("build", "GRCh37"))
    y_der = ydna.get("path_derived_total", 0)
    y_anc = ydna.get("path_ancestral_total", 0)
    if y_st == "ok":
        y_detail = f"{y_der} derived / {y_anc} ancestral SNPs ({y_build})" if en else f"{y_der} tuletatud / {y_anc} eellase SNP-i ({y_build})"
    else:
        y_detail = ydna.get("note") or ("No Y-chromosome data (XX or missing)" if en else "Y-kromosoomi andmed puuduvad (XX või katmata)")

    m_hg = mtdna.get("haplogroup") or "—"
    m_score = fmt_num(mtdna.get("score"), 3, "", lang)
    m_n = mtdna.get("valid_tested_mt_snps", 0)
    if mtdna.get("status") == "ok":
        m_detail = f"{'PhyloTree 17 score' if en else 'PhyloTree 17 skoor'}: {m_score} · {m_n} mtDNA SNPs"
    else:
        m_detail = "No mtDNA data" if en else "mtDNA andmed puuduvad"

    cards_html = (
        f'<div class="cards" style="margin-top:8px">'
        f'<div class="card"><div class="k">{"Paternal Lineage · Y-DNA (ISOGG)" if en else "Isaliin · Y-DNA (ISOGG)"}</div>'
        f'<div class="v">{html.escape(str(y_hg))}</div><div class="s">{html.escape(str(y_detail))}</div></div>'
        f'<div class="card"><div class="k">{"Maternal Lineage · mtDNA (PhyloTree 17)" if en else "Emaliin · mtDNA (PhyloTree 17)"}</div>'
        f'<div class="v">{html.escape(str(m_hg))}</div><div class="s">{html.escape(str(m_detail))}</div></div>'
    )

    aim_block = ""
    if aim.get("status") == "ok":
        top_lbl = aim.get("closest_name_en" if en else "closest_name_et") or aim.get("closest_population") or "—"
        cov_s = fmt_num(aim.get("coverage_pct"), 1, "%", lang)
        gap_s = fmt_num(aim.get("ll_gap_top2"), 1, "", lang)
        cards_html += (
            f'<div class="card"><div class="k">{"Autosomal Affinity · AIMs (gnomAD)" if en else "Autosoomne afiinsus · AIM-id (gnomAD)"}</div>'
            f'<div class="v">{html.escape(str(top_lbl))}</div>'
            f'<div class="s">{aim["matched_aims"]}/{aim["total_aims"]} AIMs ({cov_s}) · ΔLL₂ = {gap_s}</div></div>'
        )
        svg = render_aim_svg(aim, lang=lang)
        cont_pills = []
        for c in aim.get("continental", []):
            cname = c.get("name_en" if en else "name_et") or c["region"]
            cont_pills.append(
                f'<span class="tag" style="margin:2px 4px 2px 0">'
                f'<b>{html.escape(cname)}</b>: {fmt_num(c["affinity_index"], 1, "", lang)}/100</span>'
            )
        eur_rows = []
        for e in aim.get("european_subpops", []):
            ename = e.get("name_en" if en else "name_et") or e["code"]
            eur_rows.append(
                f'<tr><td><b>{html.escape(ename)}</b> <code>{html.escape(e["code"])}</code></td>'
                f'<td>{fmt_num(e["eu_affinity_index"], 1, "", lang)} / 100</td>'
                f'<td>{fmt_num(e["mean_ll"], 3, "", lang)}</td>'
                f'<td>{fmt_num(e["delta_ll_eur"], 1, "", lang)}</td></tr>'
            )
        low_warn = ""
        if aim.get("low_coverage_warning"):
            low_warn = (
                f'<div class="s" style="color:var(--warn);margin-top:6px"><b>'
                f'{"Low AIM coverage (<30 markers matched) — interpret with caution." if en else "Madal AIM-katvus (<30 markerit leitud) — tõlgenda ettevaatusega."}'
                f'</b></div>'
            )
        caveat = aim.get("caveat_en" if en else "caveat_et") or (CAVEAT_EN if en else CAVEAT_ET)
        aim_block = (
            f'<div class="anc-aim-wrap">'
            f'<div style="max-width:720px">{svg}</div>'
            f'{low_warn}'
            f'<div style="margin-top:10px"><span class="s" style="margin-right:6px"><b>{"Continental affinity" if en else "Mandriline afiinsus"}:</b></span>{"".join(cont_pills)}</div>'
            f'<h3 style="margin:14px 0 6px;font-size:14px">{"European Sub-Population Affinity (gnomAD EST / FIN / NFE-NW / NFE-SE / ASJ)" if en else "Euroopa alampopulatsioonide afiinsus (gnomAD EST / FIN / NFE-NW / NFE-SE / ASJ)"}</h3>'
            f'<table><thead><tr><th>{"Reference Population" if en else "Viitepopulatsioon"}</th><th>{"Intra-EUR Affinity" if en else "Euroopa-sisene afiinsus"}</th><th>{"Mean LL / AIM" if en else "Keskm. LL / AIM"}</th><th>ΔLL (EUR)</th></tr></thead>'
            f'<tbody>{"".join(eur_rows)}</tbody></table>'
            f'<div class="callout-note">{html.escape(caveat)}</div>'
            f'</div>'
        )

    cards_html += "</div>"
    title = "Ancestry (Y-DNA · mtDNA · Autosomal AIMs)" if en else "Päritolu (Y-DNA · mtDNA · autosoomsed AIM-id)"
    return f'<section id="ancestry"><h2>{html.escape(title)}</h2>{cards_html}{aim_block}</section>'


render_ancestry_html = render_ancestry_section_html


def render_ancestry_markdown(anc_res: dict[str, Any], lang: str = "et") -> str:
    en = (lang == "en")
    ydna = anc_res.get("ydna") or {}
    mtdna = anc_res.get("mtdna") or {}
    aim = anc_res.get("autosomal_aim") or anc_res.get("autosomal") or {}

    lines = [
        f"# {'Ancestry Summary' if en else 'Päritolu kokkuvõte'} ({anc_res.get('sample_id', 'SAMPLE')}, {anc_res.get('build', 'GRCh37')})",
        "",
        f"- **Y-DNA (ISOGG):** `{ydna.get('haplogroup') or '—'}` (status: `{ydna.get('status')}`, derived={ydna.get('path_derived_total', 0)})",
        f"- **mtDNA (PhyloTree 17):** `{mtdna.get('haplogroup') or '—'}` (score={fmt_num(mtdna.get('score'), 3, '', lang)})",
    ]
    if aim.get("status") == "ok":
        top_lbl = aim.get("closest_name_en" if en else "closest_name_et") or aim.get("closest_population")
        lines += [
            f"- **{'Closest Autosomal AIM Reference' if en else 'Lähim autosoomne AIM viiterühm'}:** **{top_lbl}** (`{aim['closest_population']}`, {aim['matched_aims']}/{aim['total_aims']} AIMs)",
            "",
            "| Population | Region | Affinity (0–100) | Mean LL | ΔLL |" if en else "| Viitepopulatsioon | Piirkond | Afiinsus (0–100) | Keskm. LL | ΔLL |",
            "|---|---|---:|---:|---:|",
        ]
        for r in aim.get("populations", []):
            lbl = r.get("name_en" if en else "name_et") or r["code"]
            lines.append(
                f"| **{lbl}** (`{r['code']}`) | {r['region']} | {fmt_num(r['affinity_index'], 1, '', lang)} | {fmt_num(r['mean_ll'], 4, '', lang)} | {fmt_num(r['delta_ll'], 1, '', lang)} |"
            )
        lines += ["", f"> {aim.get('caveat_en' if en else 'caveat_et')}", ""]
    return "\n".join(lines)
