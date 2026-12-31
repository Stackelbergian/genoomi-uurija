"""Polügeensete riskiskooride (PGS) arvutus (49 mudelit, GRCh37 & GRCh38, gnomAD EST/FIN/NFE),
täpne SNP-taseme Z-skoori dekompositsioon (ΔZ_i), võrguvaba geenisümbolite sidumine,
suhtelise riski (OR vs keskmine, MHC-LD kaitsega) ja ennustusvõime hindamine,
regioonijaotused (MHC/HLA, APOE, FADS, ABCG5/8), Markdown-kokkuvõte ja Big Five (OCEAN) inline-SVG profiil.
"""
from __future__ import annotations

import datetime as dt
import gzip
import html
import json
import math
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

from . import AF_CACHE_FILE, PANELS_FILE, PGS_CACHE_DIR, PGS_CONFIG_FILE, PGS_GENE_MAP_FILE
from .formats import (
    AUTO_CHROMS,
    BASES,
    extract_mv_af,
    is_palindromic,
    norm_cdf,
    norm_chrom,
    post_myvariant_batch,
    revcomp,
)
from .i18n import (
    fmt_num,
    fmt_pct,
    pgs_direction_hint,
    sex_context_badge,
    tr_pgs_label,
    tr_power_tier,
    tr_region_split,
)

HLA_MODEL_ANCHORS: dict[str, str] = {
    "PGS004117": "hla-t1d",
    "PGS000316": "hla-celiac",
    "PGS001876": "hla-as",
    "PGS004133": "hla-ra",
    "PGS005307": "hla-psoriasis",
    "PGS001831": "hla-ms",
}

_GENE_MAP_CACHE: Optional[tuple[float, float, dict[str, str], dict[str, str], dict[str, str]]] = None
_SHIFT_RE = re.compile(r"^[+](\d+(?:[.,]\d+)?)\s+(.+?)\s+(?:per|/)\s*\+?1\b", re.IGNORECASE)


def _clean_hgnc_symbol(raw_gene: str) -> str:
    """Puhastab paneeli või viitefaili geeninime kompaktseks HGNC geenisümboliks (nt 'ABCG2 Q141K (...)' -> 'ABCG2')."""
    if not raw_gene:
        return ""
    head = str(raw_gene).split("(", 1)[0].strip()
    if not head:
        return ""
    parts_out: list[str] = []
    for chunk in head.split("/"):
        tok = chunk.strip().split()[0] if chunk.strip() else ""
        if not tok or "?" in tok:
            continue
        tok = tok.split("*", 1)[0].strip(",;:")
        if not tok or tok.lower().startswith("rs") or tok.startswith("-"):
            continue
        if tok.upper().startswith(("DQB1", "DQA1", "DRB1")) and not tok.upper().startswith("HLA-"):
            tok = "HLA-" + tok.upper()
        if tok not in parts_out:
            parts_out.append(tok)
    return "/".join(parts_out[:2])


def load_pgs_gene_map() -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    """Laeb võrguvaba PGS geenisümbolite kaardi (`viited/pgs_gene_map.json.gz`) + `paneelid.json` tagavara."""
    global _GENE_MAP_CACHE
    gm_mtime = PGS_GENE_MAP_FILE.stat().st_mtime if PGS_GENE_MAP_FILE.exists() else -1.0
    pan_mtime = PANELS_FILE.stat().st_mtime if PANELS_FILE.exists() else -1.0
    if _GENE_MAP_CACHE is not None and _GENE_MAP_CACHE[0] == gm_mtime and _GENE_MAP_CACHE[1] == pan_mtime:
        return _GENE_MAP_CACHE[2], _GENE_MAP_CACHE[3], _GENE_MAP_CACHE[4]

    by_rsid: dict[str, str] = {}
    by_pos37: dict[str, str] = {}
    by_pos38: dict[str, str] = {}

    if PANELS_FILE.exists():
        try:
            pdata = json.loads(PANELS_FILE.read_text(encoding="utf-8"))
            for m in pdata.get("markers", []):
                sym = _clean_hgnc_symbol(m.get("gene", ""))
                if not sym:
                    continue
                ch = norm_chrom(m.get("chrom", ""))
                rs = (m.get("rsid") or "").strip()
                if rs.startswith("rs"):
                    by_rsid[rs] = sym
                if m.get("pos37"):
                    by_pos37[f"{ch}:{int(m['pos37'])}"] = sym
                if m.get("pos38"):
                    by_pos38[f"{ch}:{int(m['pos38'])}"] = sym
        except Exception:
            pass

    if PGS_GENE_MAP_FILE.exists():
        try:
            with gzip.open(PGS_GENE_MAP_FILE, "rt", encoding="utf-8") as fh:
                gdata = json.load(fh)
            if isinstance(gdata, dict):
                rs_src = gdata.get("by_rsid") or gdata.get("rsid") or {}
                p37_src = gdata.get("by_pos37") or gdata.get("pos37") or gdata.get("grch37") or {}
                p38_src = gdata.get("by_pos38") or gdata.get("pos38") or gdata.get("grch38") or {}
                if not (rs_src or p37_src or p38_src):
                    # Flat map fallback
                    for k, val in gdata.items():
                        sym = _clean_hgnc_symbol(str(val or ""))
                        if not sym:
                            continue
                        if k.startswith("rs"):
                            by_rsid[k] = sym
                        elif ":" in k:
                            by_pos37[k] = sym
                else:
                    for k, val in rs_src.items():
                        sym = _clean_hgnc_symbol(str(val or ""))
                        if sym:
                            by_rsid[str(k)] = sym
                    for k, val in p37_src.items():
                        sym = _clean_hgnc_symbol(str(val or ""))
                        if sym:
                            parts = str(k).split(":")
                            ck = f"{norm_chrom(parts[0])}:{parts[1]}" if len(parts) >= 2 else str(k)
                            by_pos37[ck] = sym
                    for k, val in p38_src.items():
                        sym = _clean_hgnc_symbol(str(val or ""))
                        if sym:
                            parts = str(k).split(":")
                            ck = f"{norm_chrom(parts[0])}:{parts[1]}" if len(parts) >= 2 else str(k)
                            by_pos38[ck] = sym
        except Exception:
            pass

    _GENE_MAP_CACHE = (gm_mtime, pan_mtime, by_rsid, by_pos37, by_pos38)
    return by_rsid, by_pos37, by_pos38


def resolve_pgs_variant_gene(
    rsid: str,
    chrom: str,
    pos: int,
    pos37: Optional[int],
    build: str,
    gene_maps: Optional[tuple[dict[str, str], dict[str, str], dict[str, str]]] = None,
) -> str:
    by_rsid, by_pos37, by_pos38 = gene_maps if gene_maps is not None else load_pgs_gene_map()
    if rsid and rsid in by_rsid:
        return by_rsid[rsid]
    ch = norm_chrom(chrom)
    if build == "GRCh38":
        g = by_pos38.get(f"{ch}:{pos}")
        if g:
            return g
        if pos37:
            return by_pos37.get(f"{ch}:{pos37}", "")
        return ""
    return by_pos37.get(f"{ch}:{pos}", "")


def load_af_cache() -> tuple[dict[str, dict], dict[str, dict]]:
    by_pos: dict[str, dict] = {}
    by_rs: dict[str, dict] = {}
    if AF_CACHE_FILE.exists():
        try:
            by_pos = json.loads(AF_CACHE_FILE.read_text(encoding="utf-8"))
            for k, rec in by_pos.items():
                parts = k.split(":")
                rs = rec.get("rsid")
                if rs and len(parts) == 3:
                    by_rs[f"{rs}:{parts[2]}"] = rec
        except Exception:
            by_pos = {}
    return by_pos, by_rs


def save_af_cache(cache: dict[str, dict]) -> None:
    PGS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    AF_CACHE_FILE.write_text(json.dumps(cache, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")


def fetch_pgs_scoring_file(pgs_id: str, build: str, offline: bool) -> Path:
    PGS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    b_tag = "GRCh38" if build == "GRCh38" else "GRCh37"
    cached = PGS_CACHE_DIR / f"{pgs_id}_hmPOS_{b_tag}.txt.gz"
    if cached.exists():
        return cached
    if offline:
        raise FileNotFoundError(f"PGS mudel {pgs_id} ({b_tag}) puudub kohalikust vahemälust ja --offline on sees.")
    url = f"https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{pgs_id}/ScoringFiles/Harmonized/{pgs_id}_hmPOS_{b_tag}.txt.gz"
    print(f"  [NET] Laadin PGS Catalogist alla {pgs_id} ({b_tag})...")
    req = urllib.request.Request(url, headers={"User-Agent": "GenoomiUurija/4.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        cached.write_bytes(resp.read())
    return cached


def fetch_pgs_metadata(pgs_id: str, offline: bool) -> dict[str, Any]:
    if offline:
        return {"pgs_id": pgs_id, "label_et": pgs_id, "author": "PGS Catalog", "polarity": "neutral", "invert_sign": False}
    try:
        req = urllib.request.Request(
            f"https://www.pgscatalog.org/rest/score/{pgs_id}",
            headers={"User-Agent": "GenoomiUurija/4.0", "Accept": "application/json"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            meta = json.loads(resp.read().decode("utf-8"))
        pub = meta.get("publication") or {}
        return {
            "pgs_id": pgs_id, "key": pgs_id.lower(), "label_et": meta.get("trait_reported") or meta.get("name") or pgs_id,
            "author": pub.get("firstauthor") or "PGS Catalog", "polarity": "neutral", "invert_sign": False,
            "note_et": f"Allalaaditud PGS Catalogist ({meta.get('name', pgs_id)}).",
            "note_en": f"Downloaded from PGS Catalog ({meta.get('name', pgs_id)}).",
        }
    except Exception:
        return {"pgs_id": pgs_id, "key": pgs_id.lower(), "label_et": pgs_id, "author": "PGS Catalog", "polarity": "neutral", "invert_sign": False}


def parse_pgs_file(gz_path: Path, invert_sign: bool = False) -> list[dict[str, Any]]:
    variants: list[dict[str, Any]] = []
    orig_is_37 = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        cols = None
        for line in gz:
            if line.startswith("#"):
                if line.lower().startswith("#genome_build="):
                    gb = line.split("=", 1)[1].strip().lower()
                    if any(tok in gb for tok in ("grch37", "hg19", "b37", "ncbi37")):
                        orig_is_37 = True
                continue
            parts = line.rstrip("\r\n").split("\t")
            if cols is None:
                cols = parts
                continue
            r = dict(zip(cols, parts))
            ch = norm_chrom(r.get("hm_chr") or r.get("chr_name") or "")
            pos_s = (r.get("hm_pos") or r.get("chr_position") or "").strip()
            if ch not in AUTO_CHROMS or not pos_s.isdigit():
                continue
            orig_ch = norm_chrom(r.get("chr_name") or ch)
            orig_pos_s = (r.get("chr_position") or "").strip()
            pos37 = int(orig_pos_s) if (orig_is_37 and orig_ch == ch and orig_pos_s.isdigit()) else None
            ea = (r.get("effect_allele") or "").strip().upper()
            oa = (r.get("other_allele") or r.get("hm_inferOtherAllele") or "").strip().upper()
            try:
                w = float((r.get("effect_weight") or "").strip())
            except ValueError:
                continue
            if invert_sign:
                w = -w
            rsid = (r.get("hm_rsID") or r.get("rsID") or "").strip()
            pgs_af = None
            af_s = (r.get("allelefrequency_effect") or "").strip()
            if af_s:
                try:
                    val = float(af_s)
                    if 0.0 < val < 1.0:
                        pgs_af = val
                except ValueError:
                    pass
            variants.append({"chrom": ch, "pos": int(pos_s), "pos37": pos37, "rsid": rsid, "ea": ea, "oa": oa, "w": w, "pgs_af": pgs_af})
    return variants


def resolve_missing_pgs_afs_online(variants: list[dict], af_by_pos: dict[str, dict], af_by_rs: dict[str, dict]) -> int:
    missing = [
        v for v in variants
        if f"{v['chrom']}:{v['pos']}:{v['ea']}" not in af_by_pos
        and f"{v['rsid']}:{v['ea']}" not in af_by_rs
        and v.get("rsid", "").startswith("rs")
    ]
    if not missing:
        return 0
    print(f"  [NET] Pärin myvariant.info-st {len(missing)} puuduvat alleelisagedust...")
    by_rs = defaultdict(list)
    for v in missing:
        by_rs[v["rsid"]].append(v)
    rs_list = sorted(by_rs.keys())
    added = 0
    for i in range(0, len(rs_list), 200):
        try:
            hits = post_myvariant_batch(rs_list[i:i + 200], "dbsnp.rsid", assembly="hg19")
        except Exception as exc:
            print(f"  [HOIATUS] myvariant.info päring ebaõnnestus: {exc}")
            break
        for h in hits:
            if not isinstance(h, dict) or h.get("notfound"):
                continue
            qrs = h.get("query")
            dbsnp = h.get("dbsnp") or {}
            dref, dalt = str(dbsnp.get("ref") or "").upper(), str(dbsnp.get("alt") or "").upper()
            nfe, fin, est = extract_mv_af(h)
            if nfe is None or not dref or not dalt:
                continue
            for v in by_rs.get(qrs, []):
                ea = v["ea"]
                k = f"{v['chrom']}:{v['pos']}:{ea}"
                if ea == dalt:
                    rec = {"nfe": round(nfe, 6), "fin": round(fin, 6) if fin is not None else None, "est": round(est, 6) if est is not None else None, "rsid": qrs}
                elif ea == dref:
                    rec = {"nfe": round(1.0 - nfe, 6), "fin": round(1.0 - fin, 6) if fin is not None else None, "est": round(1.0 - est, 6) if est is not None else None, "rsid": qrs}
                else:
                    continue
                af_by_pos[k] = rec
                af_by_rs[f"{qrs}:{ea}"] = rec
                added += 1
        time.sleep(0.15)
    if added:
        save_af_cache(af_by_pos)
    return added


def _calc_pgs_stats_exact(items: list[dict], p_key: str) -> tuple[dict[str, Any], float, float]:
    sub = [x for x in items if x.get(p_key) is not None and 0.0 < x[p_key] < 1.0]
    if not sub:
        return {"n": 0, "sum": 0.0, "mu": 0.0, "sd": 1.0, "z": 0.0, "pct": 50.0}, 0.0, 0.0
    s = sum(x["w"] * x["ea_ds"] for x in sub)
    mu = sum(2.0 * x[p_key] * x["w"] for x in sub)
    var = sum(2.0 * x[p_key] * (1.0 - x[p_key]) * (x["w"] ** 2) for x in sub)
    sd = math.sqrt(var) if var > 0.0 else 1.0
    z = (s - mu) / sd if var > 0.0 else 0.0
    stats = {
        "n": len(sub),
        "sum": round(s, 5),
        "mu": round(mu, 5),
        "sd": round(sd, 6),
        "z": round(z, 6),
        "pct": round(100.0 * norm_cdf(z), 1),
    }
    return stats, (sd if var > 0.0 else 0.0), z


def calc_pgs_stats(items: list[dict], p_key: str) -> dict[str, Any]:
    return _calc_pgs_stats_exact(items, p_key)[0]


def prepare_pgs_models(requested_ids: Optional[list[str]], build: str, offline: bool) -> list[dict[str, Any]]:
    cfg_data = json.loads(PGS_CONFIG_FILE.read_text(encoding="utf-8")) if PGS_CONFIG_FILE.exists() else {"models": []}
    cfg_by_id = {m["pgs_id"].upper(): m for m in cfg_data.get("models", [])}
    ids = [x.strip().upper() for x in requested_ids if x.strip()] if requested_ids else list(cfg_by_id.keys())
    af_by_pos, af_by_rs = load_af_cache()

    prepared = []
    for pid in ids:
        is_builtin = pid in cfg_by_id
        meta = dict(cfg_by_id[pid]) if is_builtin else fetch_pgs_metadata(pid, offline)
        gz_path = fetch_pgs_scoring_file(pid, build, offline)
        variants = parse_pgs_file(gz_path, invert_sign=bool(meta.get("invert_sign", False)))
        if not offline and not is_builtin:
            resolve_missing_pgs_afs_online(variants, af_by_pos, af_by_rs)
        prepared.append({**meta, "variants": variants, "is_builtin": is_builtin})
    return prepared


def format_pgs_effect_summary(model: dict[str, Any], lang: str = "et") -> str:
    """Tagastab inimloetava suhtelise riski (OR vs keskmine, MHC-LD kaitsega!) või kvantitatiivse nihke teksti."""
    en = (lang == "en")
    est = model.get("stats_est") or {}
    n_snps = int(est.get("n") or 0)
    z_est = float(est.get("z") or 0.0)
    or_val = model.get("or_per_sd")

    if or_val is not None and float(or_val) > 0.0:
        if n_snps == 0:
            return "Insufficient matched SNPs for relative odds" if en else "Suhtelise riski arvutuseks pole leitud SNP-e"
        if model.get("mhc_ld_guarded"):
            rel_nm = model.get("relative_or_non_mhc")
            nm_s = fmt_num(float(rel_nm), 2, "×", lang) if rel_nm is not None else fmt_num(1.0, 2, "×", lang)
            if en:
                return f"Non-MHC genome: ~{nm_s} population average (see HLA deep-dive analysis below →)"
            return f"Muu genoom: ~{nm_s} keskmine (HLA mõju vaata allpool HLA süvaanalüüsis →)"
        rel = model.get("relative_or")
        if rel is None:
            rel = round(float(or_val) ** max(-4.0, min(4.0, z_est)), 2)
        rel_s = fmt_num(float(rel), 2, "×", lang)
        orsd_s = fmt_num(float(or_val), 2, "", lang)
        if en:
            return f"Relative odds: ~{rel_s} population average (OR/SD ≈ {orsd_s})"
        return f"Suhteline risk: ~{rel_s} rahvastiku keskmine (OR/SD ≈ {orsd_s})"

    shift_s = (model.get("sd_shift_en") if en else model.get("sd_shift_et")) or ""
    shift_val = model.get("sd_shift_val")
    if shift_val is not None and n_snps > 0:
        per_sd = float(shift_val)
        unit_s = ((model.get("sd_shift_unit_en") if en else model.get("sd_shift_unit_et")) or "").strip()
        user_shift = z_est * per_sd
        dec = 2 if per_sd < 1.0 else 1
        sign = "+" if user_shift >= 0.0 else ""
        val_s = sign + fmt_num(user_shift, dec, "", lang)
        u_part = f" {unit_s}" if unit_s else ""
        ctx_part = f" ({shift_s})" if shift_s else ""
        if en:
            return f"Expected shift: {val_s}{u_part} vs average{ctx_part}"
        return f"Eeldatav nihe: {val_s}{u_part} vs keskmine{ctx_part}"
    if shift_s:
        m_sh = _SHIFT_RE.match(shift_s.strip())
        if n_snps > 0 and m_sh:
            per_sd = float(m_sh.group(1).replace(",", "."))
            unit_s = m_sh.group(2).strip()
            user_shift = z_est * per_sd
            dec = 2 if per_sd < 1.0 else 1
            sign = "+" if user_shift >= 0.0 else ""
            val_s = sign + fmt_num(user_shift, dec, "", lang)
            if en:
                return f"Expected shift: {val_s} {unit_s} vs average ({shift_s})"
            return f"Eeldatav nihe: {val_s} {unit_s} vs keskmine ({shift_s})"
        return (f"Effect scale: {shift_s}" if en else f"Mõju skaala: {shift_s}")
    return ""


def score_pgs_models(
    prepared_models: list[dict[str, Any]],
    raw_data: dict[str, Any],
    imp_data: Optional[dict[str, Any]],
    include_all_scored: bool = False,
) -> dict[str, Any]:
    af_by_pos, af_by_rs = load_af_cache()
    gene_maps = load_pgs_gene_map()
    imp_by_pos = (imp_data or {}).get("by_pos", {})
    raw_pgs_hits = raw_data["raw_pgs_hits"]
    raw_pgs_pos = raw_data["raw_pgs_pos"]
    raw_pgs_rs = raw_data["raw_pgs_rs"]
    used_imputed = imp_data is not None
    build = raw_data.get("build", "GRCh37")

    results = []
    for m in prepared_models:
        scored, missing = [], []
        variants = m["variants"]
        total_w2 = sum(v["w"] ** 2 for v in variants)
        scored_w2 = 0.0
        n_typed = n_imp = 0

        for v in variants:
            ch, pos, ea, oa, w = v["chrom"], v["pos"], v["ea"], v["oa"], v["w"]
            cands = imp_by_pos.get(ch, {}).get(pos, []) if used_imputed else []
            if not cands:
                cands = raw_pgs_hits.get(ch, {}).get(pos, [])
            match = ea_is_alt = None
            consumer_ea_ds: Optional[float] = None
            for c in cands:
                ref, alt = c["ref"], c["alt"]
                if c.get("is_consumer") and not ref:
                    obs = [a.upper() for a in c["alleles"].split("/") if a in BASES]
                    if len(obs) != 2:
                        continue
                    oset = set(obs)
                    if oa in BASES and oset.issubset({ea, oa}):
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == ea))
                        break
                    elif oa in BASES and not is_palindromic(ea, oa) and oset.issubset({revcomp(ea), revcomp(oa)}):
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == revcomp(ea)))
                        break
                    elif oa not in BASES and len(ea) == 1:
                        match, consumer_ea_ds = c, float(sum(1 for a in obs if a == ea))
                        break
                    continue
                if len(ref) != 1 or len(alt) != 1 or c.get("alt_ds") is None:
                    continue
                if oa in BASES and {ea, oa} == {ref, alt}:
                    match, ea_is_alt = c, (ea == alt)
                    break
                elif oa in BASES and not is_palindromic(ea, oa) and {revcomp(ea), revcomp(oa)} == {ref, alt}:
                    match, ea_is_alt = c, (revcomp(ea) == alt)
                    break
                elif oa not in BASES and ea in {ref, alt}:
                    match, ea_is_alt = c, (ea == alt)
                    break
                elif oa not in BASES and len(ea) == 1 and not is_palindromic(ref, alt) and revcomp(ea) in {ref, alt}:
                    match, ea_is_alt = c, (revcomp(ea) == alt)
                    break
            if not match:
                missing.append({"rsid": v["rsid"], "chrom": ch, "pos": pos, "w": round(w, 6)})
                continue

            ea_ds = consumer_ea_ds if consumer_ea_ds is not None else (match["alt_ds"] if ea_is_alt else (2.0 - match["alt_ds"]))
            ea_ds_r = round(ea_ds, 4)
            is_t = (ch, pos) in raw_pgs_pos or (bool(v["rsid"]) and v["rsid"] in raw_pgs_rs)
            n_typed += 1 if is_t else 0
            n_imp += 0 if is_t else 1

            af_rec = af_by_pos.get(f"{ch}:{pos}:{ea}") if build == "GRCh37" else None
            if not af_rec and v["rsid"]:
                af_rec = af_by_rs.get(f"{v['rsid']}:{ea}")
            if not af_rec and v.get("pos37"):
                af_rec = af_by_pos.get(f"{ch}:{v['pos37']}:{ea}")
            if af_rec and af_rec.get("nfe") is not None and 0.0 < af_rec["nfe"] < 1.0:
                p_nfe = af_rec["nfe"]
                p_fin = af_rec["fin"] if (af_rec.get("fin") is not None and 0.0 < af_rec["fin"] < 1.0) else p_nfe
                p_est = af_rec["est"] if (af_rec.get("est") is not None and 0.0 < af_rec["est"] < 1.0) else p_nfe
            else:
                p_nfe = p_fin = p_est = v.get("pgs_af")

            if p_nfe is not None and 0.0 < p_nfe < 1.0:
                scored_w2 += w ** 2
            pal_pair = (match["ref"], match["alt"]) if (match["ref"] and match["alt"]) else (ea, oa if oa in BASES else "")
            amb_pal = bool(pal_pair[0] and pal_pair[1] and is_palindromic(pal_pair[0], pal_pair[1]) and (p_nfe is not None and 0.40 <= p_nfe <= 0.60))

            rs_eff = v["rsid"] or match["vcf_rsid"] or f"chr{ch}:{pos}"
            oa_eff = oa
            if oa_eff not in BASES and len(match["ref"]) == 1 and len(match["alt"]) == 1:
                if ea == match["ref"]:
                    oa_eff = match["alt"]
                elif ea == match["alt"]:
                    oa_eff = match["ref"]
            gene_sym = resolve_pgs_variant_gene(
                v["rsid"] or match["vcf_rsid"], ch, pos, v.get("pos37"), build, gene_maps=gene_maps,
            )
            scored.append({
                "rsid": rs_eff, "gene": gene_sym, "chrom": ch, "pos": pos,
                "ref": match["ref"], "alt": match["alt"], "ea": ea, "oa": oa_eff, "w": w,
                "alleles": match["alleles"], "ea_ds": ea_ds_r, "max_gp": match["max_gp"],
                "is_typed": is_t, "p_nfe": p_nfe, "p_fin": p_fin, "p_est": p_est, "amb_pal": amb_pal,
                "contrib_est": round(w * (ea_ds_r - 2.0 * p_est), 6) if (p_est is not None and 0.0 < p_est < 1.0) else 0.0,
            })

        est_stats, sd_est_exact, z_est_exact = _calc_pgs_stats_exact(scored, "p_est")
        nfe_stats = calc_pgs_stats(scored, "p_nfe")
        fin_stats = calc_pgs_stats(scored, "p_fin")
        nopal_stats = calc_pgs_stats([x for x in scored if not x["amb_pal"]], "p_est")

        driver_rows: list[dict[str, Any]] = []
        dz_total_exact = 0.0
        for x in scored:
            p_e = x["p_est"]
            if sd_est_exact > 0.0 and p_e is not None and 0.0 < p_e < 1.0:
                dz = (x["w"] * (x["ea_ds"] - 2.0 * p_e)) / sd_est_exact
            else:
                dz = 0.0
            dz_total_exact += dz
            x["delta_z"] = round(dz, 8)
            al_disp = x["alleles"]
            if not x["is_typed"] and abs(x["ea_ds"] - round(x["ea_ds"])) >= 0.05:
                al_disp = f"{x['alleles']} (DS={x['ea_ds']:.2f})"
            driver_rows.append({
                "rsid": x["rsid"],
                "gene": x["gene"],
                "chrom": x["chrom"],
                "pos": x["pos"],
                "ea": x["ea"],
                "oa": x["oa"],
                "alleles": x["alleles"],
                "ea_ds": x["ea_ds"],
                "alleles_or_ds": al_disp,
                "af_est": round(p_e, 6) if (p_e is not None and 0.0 < p_e < 1.0) else None,
                "weight": round(x["w"], 6),
                "delta_z": round(dz, 8),
                "is_typed": x["is_typed"],
            })

        if est_stats["n"] > 0:
            dz_tol = 1e-6 * max(1.0, abs(z_est_exact))
            if abs(dz_total_exact - z_est_exact) > dz_tol:
                print(
                    f"  [WARN] PGS ΔZ float drift on {m['pgs_id']}: "
                    f"sum(ΔZ)={dz_total_exact:.8f} vs Z={z_est_exact:.8f} (tol={dz_tol:.2e})",
                    file=sys.stderr,
                )

        up_all = [d for d in driver_rows if d["delta_z"] > 0.0]
        down_all = [d for d in driver_rows if d["delta_z"] < 0.0]
        up_all.sort(key=lambda d: (-d["delta_z"], d["rsid"]))
        down_all.sort(key=lambda d: (d["delta_z"], d["rsid"]))

        w2_cov = round(100.0 * scored_w2 / total_w2, 2) if total_w2 else 0.0
        mean_gp = round(sum(x["max_gp"] for x in scored) / len(scored), 4) if scored else 0.0
        split_res = None
        if m.get("region_split"):
            rc = m["region_split"]
            rch = str(rc["chrom"])
            rstart = int(rc.get("start38", rc["start"]) if build == "GRCh38" else rc["start"])
            rend = int(rc.get("end38", rc["end"]) if build == "GRCh38" else rc["end"])
            in_r = [x for x in scored if x["chrom"] == rch and rstart <= x["pos"] <= rend]
            out_r = [x for x in scored if not (x["chrom"] == rch and rstart <= x["pos"] <= rend)]
            split_res = {
                "name": rc["name"], "in_region_count": len(in_r),
                "in_region_est": calc_pgs_stats(in_r, "p_est"), "in_region_nfe": calc_pgs_stats(in_r, "p_nfe"),
                "outside_region_count": len(out_r),
                "outside_region_est": calc_pgs_stats(out_r, "p_est"), "outside_region_nfe": calc_pgs_stats(out_r, "p_nfe"),
            }

        # Suhteline geneetiline risk (OR vs rahvastiku keskmine) koos KRIITILISE MHC-LD KAITSEGA
        or_per_sd = m.get("or_per_sd")
        is_mhc_split = bool(split_res and ("MHC" in split_res.get("name", "") or "HLA" in split_res.get("name", "")))
        mhc_ld_guarded = False
        rel_or: Optional[float] = None
        rel_or_non_mhc: Optional[float] = None
        if or_per_sd is not None and float(or_per_sd) > 0.0:
            or_f = float(or_per_sd)
            if is_mhc_split and split_res is not None:
                out_est = split_res["outside_region_est"]
                z_out = max(-4.0, min(4.0, float(out_est["z"]))) if out_est["n"] > 0 else 0.0
                rel_or_non_mhc = round(or_f ** z_out, 2)
            if is_mhc_split and abs(z_est_exact) > 2.2:
                mhc_ld_guarded = True
                rel_or = None
            elif est_stats["n"] > 0:
                rel_or = round(or_f ** max(-4.0, min(4.0, z_est_exact)), 2)

        rec_out: dict[str, Any] = {
            "pgs_id": m["pgs_id"],
            "key": m.get("key", m["pgs_id"].lower()),
            "label_et": m.get("label_et", m["pgs_id"]),
            "label_en": m.get("label_en", ""),
            "author": m.get("author", ""),
            "group": m.get("group", "Muu"),
            "polarity": m.get("polarity", "neutral"),
            "sex_specific": m.get("sex_specific"),
            "ocean_trait": m.get("ocean_trait"),
            "invert_sign": bool(m.get("invert_sign", False)),
            "note_et": m.get("note_et", ""),
            "note_en": m.get("note_en", ""),
            "power_tier": m.get("power_tier", "moderate"),
            "or_per_sd": or_per_sd,
            "sd_shift_et": m.get("sd_shift_et"),
            "sd_shift_en": m.get("sd_shift_en"),
            "sd_shift_val": m.get("sd_shift_val"),
            "sd_shift_unit_et": m.get("sd_shift_unit_et"),
            "sd_shift_unit_en": m.get("sd_shift_unit_en"),
            "metric_et": m.get("metric_et", ""),
            "metric_en": m.get("metric_en", ""),
            "relative_or": rel_or,
            "relative_or_non_mhc": rel_or_non_mhc,
            "mhc_ld_guarded": mhc_ld_guarded,
            "hla_anchor": HLA_MODEL_ANCHORS.get(m["pgs_id"]),
            "total_snps": len(variants),
            "matched_snps": len(scored),
            "typed_snps": n_typed,
            "imputed_snps": n_imp,
            "w2_coverage_pct": w2_cov,
            "mean_max_gp": mean_gp,
            "stats_est": est_stats,
            "stats_nfe": nfe_stats,
            "stats_fin": fin_stats,
            "stats_nopal_est": nopal_stats,
            "region_split": split_res,
            "delta_z_sum": round(sum(d["delta_z"] for d in driver_rows), 6),
            "positive_driver_count": len(up_all),
            "negative_driver_count": len(down_all),
            "top_up_drivers": up_all[:5],
            "top_down_drivers": down_all[:5],
            "top_positive_drivers": up_all[:5],
            "top_negative_drivers": down_all[:5],
            "missing_count": len(missing),
        }
        if include_all_scored:
            rec_out["scored_variants"] = driver_rows
        results.append(rec_out)

    return {
        "sample_id": raw_data["sample_id"], "build": build,
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "used_imputed": used_imputed, "models": results,
    }


def _fmt_driver_brief(drv: dict[str, Any], lang: str) -> str:
    g = drv.get("gene") or "—"
    dz = float(drv.get("delta_z") or 0.0)
    sign = "+" if dz >= 0.0 else ""
    dz_s = sign + fmt_num(dz, 3, "", lang)
    return f"**{g}** `{drv['rsid']}` ({drv['alleles_or_ds']}, ΔZ={dz_s})"


def render_pgs_markdown(
    pgs_res: dict[str, Any],
    lang: str = "et",
    inferred_sex: Optional[str] = None,
    hla_markdown: str = "",
) -> str:
    en = (lang == "en")
    mode = ("raw + imputation" if pgs_res["used_imputed"] else "direct genotypes only") if en else ("toor-VCF + imputeering" if pgs_res["used_imputed"] else "ainult sisendfail")
    lines = [
        f"# {'Polygenic Risk Scores (PGS) Summary' if en else 'Polügeensete skooride (PGS) kokkuvõte'} ({pgs_res['sample_id']}, {pgs_res.get('build', 'GRCh37')})",
        "",
        f"{'Generated' if en else 'Genereeritud'}: `{pgs_res['generated_at']}` | {'Mode' if en else 'Režiim'}: **{mode}** | {'Models' if en else 'Mudeleid'}: **{len(pgs_res['models'])}**",
        "",
        (
            "| Model | Trait | SNPs (w²) | EST Percentile (Z) | Relative Effect / Shift | Predictive Power | Notes / Region Split |"
            if en else
            "| Mudel | Tunnus | SNP-e (w²) | EST protsentiil (Z) | Suhteline mõju / nihe | Ennustusvõime | Märkus / regiooni jaotus |"
        ),
        "|---|---|---:|---:|---|---|---|",
    ]
    for r in pgs_res["models"]:
        est = r["stats_est"]
        eff_txt = format_pgs_effect_summary(r, lang) or "—"
        pwr_lbl = tr_power_tier(r.get("power_tier"), lang)
        metric = (r.get("metric_en") if en else r.get("metric_et")) or ""
        pwr_cell = f"{pwr_lbl} ({metric})" if metric else pwr_lbl

        note = pgs_direction_hint(r["pgs_id"], r.get("polarity", "risk"), lang)
        if not note:
            note = (r.get("note_en") or "") if en else (r.get("note_et") or "")
        s_badge, _ = sex_context_badge(r.get("sex_specific"), inferred_sex, lang)
        if s_badge:
            s_tag = f" *({s_badge} — {'carrier/offspring' if en else 'kandlus/järglastele'})*"
            note = (note + s_tag).strip()
        if r.get("region_split"):
            sp = r["region_split"]
            is_hla = ("MHC" in sp["name"] or "HLA" in sp["name"])
            ld_hint = (" *(HLA/LD inflation — interpret non-MHC primarily)*" if en else " *(HLA/LD võimendus — hinda eeskätt muu genoomi skoori)*") if is_hla else ""
            out_lbl = "Rest of genome" if en else "Muu genoom"
            sp_name = tr_region_split(sp["name"], lang)
            note = f"{sp_name}: {fmt_pct(sp['in_region_est']['pct'], lang)} ({sp['in_region_count']} SNP) | {out_lbl}: **{fmt_pct(sp['outside_region_est']['pct'], lang)}** ({sp['outside_region_count']} SNP){ld_hint}"
        note_clean = note.replace("|", "/").replace("\n", " ")
        lines.append(
            f"| `{r['pgs_id']}` | **{tr_pgs_label(r, lang)}** | {est['n']}/{r['total_snps']} ({fmt_num(r['w2_coverage_pct'], 1, '%', lang)}) | "
            f"**{fmt_pct(est['pct'], lang)}** ({est['z']:+.2f}) | {eff_txt} | {pwr_cell} | {note_clean} |"
        )

    # Top SNP/gene drivers breakdown per model
    lines += [
        "",
        "## Top Score-Driving Genes & Variants per PGS Model (ΔZ Decomposition)" if en else "## Skoori mõjutavad tippgeenid ja variandid mudelite kaupa (ΔZ jaotus)",
        "",
    ]
    for r in pgs_res["models"]:
        up = r.get("top_up_drivers") or []
        dn = r.get("top_down_drivers") or []
        if not up and not dn:
            continue
        up_s = ", ".join(_fmt_driver_brief(d, lang) for d in up[:3]) or ("none" if en else "puuduvad")
        dn_s = ", ".join(_fmt_driver_brief(d, lang) for d in dn[:3]) or ("none" if en else "puuduvad")
        lines.append(
            f"- **`{r['pgs_id']}` {tr_pgs_label(r, lang)}** (Z={r['stats_est']['z']:+.2f}): "
            f"↑ {up_s} · ↓ {dn_s}"
        )

    has_neuro = any(
        r.get("group") in ("Neuroloogia ja neurodegeneratsioon", "Neuroloogia ja uni")
        or r.get("pgs_id") in ("PGS004116", "PGS004924", "PGS001827", "PGS001831", "ALS_GWAS15", "LBD_GWAS5")
        for r in pgs_res["models"]
    )
    has_ocean = any(
        r.get("ocean_trait") in ("O", "C", "E", "A", "N")
        or r.get("group") == "Isiksusejooned (Big Five / OCEAN)"
        for r in pgs_res["models"]
    )
    if has_neuro or has_ocean:
        lines.append("")
    if has_neuro:
        lines.append(
            "> **Neurodegeneration caveat:** SNP arrays and standard short-read VCFs CANNOT measure repeat expansions (`C9orf72` GGGGCC in ALS/FTD, `HTT` CAG in Huntington's disease); `rs3849942` tags the Northern European founder haplotype only. Offline `ClinVar` screens coding variants in major monogenic genes (`APP`, `PSEN1`, `PSEN2`, `MAPT`, `GRN`, `SOD1`, `LRRK2`, `GBA1`, `PRNP`, `TARDBP`, `FUS`)."
            if en else
            "> **Neurodegeneratsiooni märkus:** SNP-kiibid ja standardsed lühilugemiga VCF-id EI SUUDA mõõta kordusekspansioone (`C9orf72` GGGGCC ALS/FTD-s, `HTT` CAG Huntingtoni tõves); `rs3849942` tähistab vaid Põhja-Euroopa rajajahaplotüüpi. Võrguvaba `ClinVar` sõel kontrollib kodeerivaid variante peamistes monogeensetes geenides (`APP`, `PSEN1`, `PSEN2`, `MAPT`, `GRN`, `SOD1`, `LRRK2`, `GBA1`, `PRNP`, `TARDBP`, `FUS`)."
        )
    if has_ocean:
        lines.append(
            "> **Big Five (OCEAN) scientific note:** Polygenic personality indices reflect modest statistical tendencies (`h²_SNP ≈ 5–15%`, out-of-sample `PGS R² ≈ 1–3%`). These neutral shifts are NOT a psychological diagnosis, personality test, or destiny — environment, upbringing, and life experiences account for the vast majority of personality variation."
            if en else
            "> **Big Five (OCEAN) teaduslik märkus:** Isiksusejoonte polügeensed indeksid peegeldavad vaid tagasihoidlikku statistilist eelsoodumust (`h²_SNP ≈ 5–15%`, polügeenne seletusvõime `R² ≈ 1–3%`). Need neutraalsed populatsiooninihked EI OLE psühholoogiline diagnoos ega ettemääratus — keskkond, kasvatus ja elukogemus kujundavad lõviosa isiksusest."
        )
    if hla_markdown:
        lines += ["", "---", "", hla_markdown.strip()]
    lines.append("")
    return "\n".join(lines)


def render_ocean_profile_html(pgs_models: list[dict[str, Any]], lang: str = "et") -> str:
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


_render_ocean_profile_html = render_ocean_profile_html
