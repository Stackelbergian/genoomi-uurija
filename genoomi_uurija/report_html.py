"""Interaktiivne võrguvaba HTML raport v4 (raport.html — 100% puhas geneetika, 0 välissõltuvust):
  - Kleepuv ülanavigatsioon, hele/tume teema (localStorage), puhas @media print kujundus
  - Kliinilised tippleiud, CPIC v2 farmakogeneetika (17 kontrolli)
  - 49 PGS mudelit lahtipakitud SNP/geeni ΔZ draiverite, suhtelise riski (MHC-LD kaitsega) ja ennustusvõime märgistega + Big Five (OCEAN) inline SVG
  - Mehaaniline HLA haplotüüpide koostoime ja autoimmuunhaiguste võtmegeenide süvaanalüüs (#hla-autoimmune)
  - Päritolu v2 (ISOGG Y-DNA, PhyloTree 17 mtDNA, 440 AIM SVG), ClinVar & ACMG SF v3.2 ja otsitav geenipaneelide tabel + CSV eksport.
"""
from __future__ import annotations

import datetime as dt
import html
import json
from pathlib import Path
from typing import Any, Optional

from .ancestry import render_ancestry_section_html
from .i18n import (
    ALERT_EN,
    PGX_DRUGS_EN,
    SEX_EN,
    STATUS_EN,
    ZYG_EN,
    fmt_num,
    fmt_pct,
    pgs_direction_hint,
    sex_context_badge,
    tr_gene_label,
    tr_pgs_group,
    tr_pgs_label,
    tr_pgx_diplotype,
    tr_pgx_phenotype,
    tr_power_tier,
    tr_region_split,
    tr_source,
    tr_topic,
)
from .pgs import HLA_MODEL_ANCHORS, format_pgs_effect_summary, render_ocean_profile_html

_REPORT_SCRIPT = r"""
(function(){
  const PAYLOAD = JSON.parse(document.getElementById('genoomi-payload').textContent);
  const MARKERS = PAYLOAD.markers;
  const CFG = PAYLOAD.cfg;

  // 1. Light / Dark theme toggle with localStorage persistence
  const root = document.documentElement;
  const themeBtn = document.getElementById('themeBtn');
  function applyTheme(t){
    if(t === 'dark' || t === 'light'){
      root.setAttribute('data-theme', t);
      try { localStorage.setItem('genoomi_theme', t); } catch(e){}
    }
    if(themeBtn){
      const isDark = root.getAttribute('data-theme') === 'dark' || (!root.getAttribute('data-theme') && window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches);
      themeBtn.textContent = isDark ? CFG.lblLight : CFG.lblDark;
    }
  }
  try {
    const saved = localStorage.getItem('genoomi_theme');
    if(saved === 'dark' || saved === 'light') root.setAttribute('data-theme', saved);
  } catch(e){}
  applyTheme(root.getAttribute('data-theme'));
  if(themeBtn){
    themeBtn.addEventListener('click', function(){
      const curDark = root.getAttribute('data-theme') === 'dark' || (!root.getAttribute('data-theme') && window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches);
      applyTheme(curDark ? 'light' : 'dark');
    });
  }

  // CSV helper (UTF-8 BOM + RFC4180 quoting)
  function downloadCsv(filename, headers, rows){
    const needQuote = /[",\r\n]/;
    function cell(v){
      const s = String(v == null ? '' : v);
      return needQuote.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    }
    const lines = [headers.map(cell).join(',')].concat(rows.map(r => r.map(cell).join(',')));
    const blob = new Blob(['\uFEFF' + lines.join('\r\n')], {type: 'text/csv;charset=utf-8'});
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(function(){ document.body.removeChild(a); URL.revokeObjectURL(url); }, 250);
  }

  // 2. Interactive PGS search, group filter, opposite-sex hide, expand/collapse drivers, and CSV export
  const pgsQ = document.getElementById('pgsSearch');
  const pgsG = document.getElementById('pgsGroup');
  const pgsSex = document.getElementById('pgsHideOppSex');
  const pgsToggle = document.getElementById('pgsToggleDriversBtn');
  const pgsCnt = document.getElementById('pgsShownCnt');
  const pgsCsv = document.getElementById('pgsCsvBtn');
  const pgsBody = document.getElementById('pgsBody');

  function filterPgs(){
    if(!pgsBody) return;
    const q = (pgsQ ? pgsQ.value : '').trim().toLowerCase();
    const g = pgsG ? pgsG.value : '';
    const hideOpp = pgsSex ? pgsSex.checked : false;
    const rows = Array.from(pgsBody.querySelectorAll('tr.pgs-model-row'));
    const grpVisible = {};
    let shown = 0;
    rows.forEach(function(tr){
      const rg = tr.getAttribute('data-group') || '';
      const txt = (tr.getAttribute('data-search') || '').toLowerCase();
      const opp = tr.getAttribute('data-opp-sex') === '1';
      const ok = (!g || rg === g) && (!q || txt.includes(q)) && (!hideOpp || !opp);
      tr.style.display = ok ? '' : 'none';
      if(ok){
        shown += 1;
        grpVisible[rg] = true;
      }
    });
    Array.from(pgsBody.querySelectorAll('tr.pgs-grp-meta')).forEach(function(tr){
      const rg = tr.getAttribute('data-group') || '';
      tr.style.display = grpVisible[rg] ? '' : 'none';
    });
    if(pgsCnt) pgsCnt.textContent = CFG.shownPre + shown + ' / ' + rows.length + CFG.modelsPost;
  }
  if(pgsQ) pgsQ.addEventListener('input', filterPgs);
  if(pgsG) pgsG.addEventListener('change', filterPgs);
  if(pgsSex) pgsSex.addEventListener('change', filterPgs);
  if(pgsBody) filterPgs();
  if(pgsToggle && pgsBody){
    pgsToggle.addEventListener('click', function(){
      const visDetails = Array.from(pgsBody.querySelectorAll('tr.pgs-model-row'))
        .filter(function(tr){ return tr.style.display !== 'none'; })
        .map(function(tr){ return tr.querySelector('details.pgs-drivers'); })
        .filter(Boolean);
      const anyClosed = visDetails.some(function(d){ return !d.open; });
      visDetails.forEach(function(d){ d.open = anyClosed; });
    });
  }
  if(pgsCsv && pgsBody){
    pgsCsv.addEventListener('click', function(){
      const vis = Array.from(pgsBody.querySelectorAll('tr.pgs-model-row')).filter(tr => tr.style.display !== 'none');
      const data = vis.map(tr => [
        tr.getAttribute('data-pgs-id') || '',
        tr.getAttribute('data-group') || '',
        tr.getAttribute('data-label') || '',
        tr.getAttribute('data-snps') || '',
        tr.getAttribute('data-w2') || '',
        tr.getAttribute('data-est-pct') || '',
        tr.getAttribute('data-est-z') || '',
        tr.getAttribute('data-nfe-pct') || '',
        tr.getAttribute('data-nfe-z') || '',
        tr.getAttribute('data-effect') || '',
        tr.getAttribute('data-power') || ''
      ]);
      downloadCsv('pgs_scores.csv', ['PGS_ID','Group','Trait','SNPs','w2_pct','EST_pct','EST_Z','NFE_pct','NFE_Z','Relative_Effect','Predictive_Power'], data);
    });
  }

  // 3. Interactive curated panel table & CSV export
  const qEl = document.getElementById('q');
  const tEl = document.getElementById('topicSel');
  const bEl = document.getElementById('panelBody');
  const cEl = document.getElementById('shownCnt');
  const panCsv = document.getElementById('panelsCsvBtn');

  function esc(s){
    return String(s == null ? '' : s).replace(/[&<>"']/g, function(c){
      return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c];
    });
  }
  let filteredMarkers = MARKERS;
  function renderPanels(){
    if(!bEl) return;
    const q = (qEl ? qEl.value : '').trim().toLowerCase();
    const t = tEl ? tEl.value : '';
    filteredMarkers = MARKERS.filter(function(m){
      const matchT = !t || m.topic === t || (m.topics || []).includes(t);
      if(!matchT) return false;
      if(!q) return true;
      const hay = (m.rsid + ' ' + m.gene + ' ' + (m.desc_disp || m.desc || '') + ' ' + (m.interp_disp || '') + ' ' + m.topic_disp).toLowerCase();
      return hay.includes(q);
    });
    if(cEl) cEl.textContent = CFG.shownPre + filteredMarkers.length + ' / ' + MARKERS.length + CFG.markersPost;
    bEl.innerHTML = filteredMarkers.slice(0, 1000).map(function(m){
      const af = m.af_est != null
        ? (m.af_est * 100).toFixed(1).replace('.', CFG.decSep) + '%'
        : (m.af_nfe != null ? (m.af_nfe * 100).toFixed(1).replace('.', CFG.decSep) + '%*' : '—');
      const txt = m.interp_disp ? ('<b>' + esc(m.interp_disp) + '</b>') : esc(m.desc_disp || m.desc || '');
      return '<tr><td>' + esc(m.topic_disp) + '</td><td><b>' + esc(m.gene || '—') + '</b></td><td><code>' + esc(m.rsid) + '</code></td><td>' + esc(m.ref) + '/' + esc(m.alt) + '</td><td><b>' + esc(m.alleles) + '</b></td><td>' + (m.alt_count == null ? '—' : m.alt_count) + '</td><td><span class="tag">' + esc(m.source) + '</span></td><td>' + af + '</td><td>' + txt + '</td></tr>';
    }).join('');
  }
  if(qEl) qEl.addEventListener('input', renderPanels);
  if(tEl) tEl.addEventListener('change', renderPanels);
  if(bEl) renderPanels();
  if(panCsv){
    panCsv.addEventListener('click', function(){
      const data = filteredMarkers.map(m => [
        m.topic_disp || m.topic,
        m.gene || '',
        m.rsid || '',
        m.chrom || '',
        m.pos || '',
        (m.ref || '') + '/' + (m.alt || ''),
        m.alleles || '',
        m.alt_count == null ? '' : m.alt_count,
        m.source || '',
        m.af_est != null ? m.af_est : (m.af_nfe != null ? m.af_nfe : ''),
        m.interp_disp || m.desc_disp || m.desc || ''
      ]);
      downloadCsv('gene_panels.csv', ['Organ_System','Gene','rsID','Chrom','Pos','Ref_Alt','Genotype','ALT_Count','Source','AF','Interpretation'], data);
    });
  }
})();
"""


def _render_driver_mini_table(drivers: list[dict[str, Any]], is_up: bool, polarity: str, lang: str) -> str:
    en = (lang == "en")
    if is_up:
        hdr = "↑ Score-increasing variants in your genome" if en else "↑ Skoori tõstvad variandid sinu genoomis"
        empty_msg = "No score-increasing variants matched." if en else "Skoori tõstvaid variante ei leitud."
    else:
        if polarity == "risk":
            hdr = "↓ Score-decreasing / protective variants" if en else "↓ Skoori langetavad / kaitsvad variandid"
        else:
            hdr = "↓ Score-decreasing variants" if en else "↓ Skoori langetavad variandid"
        empty_msg = "No score-decreasing variants matched." if en else "Skoori langetavaid variante ei leitud."

    if not drivers:
        return (
            f'<div class="drv-box">'
            f'<div class="drv-hdr {"drv-hdr-up" if is_up else "drv-hdr-dn"}">{html.escape(hdr)}</div>'
            f'<div class="s" style="padding:6px 8px">{html.escape(empty_msg)}</div>'
            f'</div>'
        )

    th_gene = "Gene" if en else "Geen"
    th_gt = "Your genotype" if en else "Sinu genotüüp"
    th_af = "EST AF" if en else "EST sagedus"
    rows = []
    for d in drivers[:5]:
        g_sym = d.get("gene") or "—"
        rs = d.get("rsid") or "—"
        al = d.get("alleles_or_ds") or d.get("alleles") or "—"
        ea = d.get("ea") or ""
        ea_tag = f' <span class="muted">({html.escape(ea)})</span>' if ea else ""
        af_val = d.get("af_est")
        af_s = fmt_num(float(af_val) * 100.0, 1, "%", lang) if af_val is not None else "—"
        dz = float(d.get("delta_z") or 0.0)
        dz_s = ("+" if dz >= 0.0 else "") + fmt_num(dz, 3, "", lang)
        dz_cls = "dz-up" if dz >= 0.0 else "dz-dn"
        rows.append(
            f'<tr>'
            f'<td><b>{html.escape(g_sym)}</b></td>'
            f'<td><code>{html.escape(rs)}</code></td>'
            f'<td><b>{html.escape(al)}</b>{ea_tag}</td>'
            f'<td>{html.escape(af_s)}</td>'
            f'<td class="{dz_cls}"><b>{html.escape(dz_s)}</b></td>'
            f'</tr>'
        )
    return (
        f'<div class="drv-box">'
        f'<div class="drv-hdr {"drv-hdr-up" if is_up else "drv-hdr-dn"}">{html.escape(hdr)}</div>'
        f'<table class="drv-tbl"><thead><tr><th>{th_gene}</th><th>rsID</th><th>{th_gt}</th><th>{th_af}</th><th>ΔZ</th></tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table>'
        f'</div>'
    )


def export_full_html_report(out_dir: Path, topic_labels: Optional[dict[str, str]] = None, lang: str = "et") -> Path:
    en = (lang == "en")

    def load_if(name: str):
        p = out_dir / name
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    qc = load_if("qc_ja_roh.json")
    panels = load_if("paneelid_tulemused.json")
    pgs = load_if("pgs_tulemused.json")
    hla = load_if("hla_autoimmuun.json")
    pgx = load_if("pgx_tulemused.json")
    cv = load_if("clinvar_soel.json")
    rare = load_if("haruldased_ja_mt_chrx.json")
    anc = load_if("paritolu_kokkuvote.json")

    sample_id = (qc or panels or pgs or pgx or cv or rare or anc or {}).get("sample_id", "PROOV")
    build_lbl = (qc or panels or pgs or cv or {}).get("build", "GRCh37")
    gen_time = dt.datetime.now().strftime("%Y-%m-%d %H:%M" if en else "%d.%m.%Y %H:%M")

    # Kokkuvõtte kaardid (#overview)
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
            f'<div class="card"><div class="k">{"CPIC v2 Medication Card" if en else "CPIC v2 Ravimikaart"}</div>'
            f'<div class="v">{pgx["red_count"]} {"red" if en else "punast"} · {pgx["yellow_count"]} {"yellow" if en else "kollast"}</div>'
            f'<div class="s">{len(pgx["genes"])} {"PGx checks" if en else "ravimikontrolli"} · <a href="./pgx_ravimikaart.html">{"Open printable card →" if en else "Ava prinditav kaart →"}</a></div></div>'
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
        au = anc.get("autosomal_aim") or anc.get("autosomal") or {}
        au_sub = ""
        if au.get("status") == "ok":
            au_sub = f" · AIM: {au['closest_population']}"
        cards.append(
            f'<div class="card"><div class="k">{"Ancestry" if en else "Päritolu"} (ISOGG / PhyloTree 17)</div>'
            f'<div class="v">Y: {html.escape(str(yh))} · mtDNA: {html.escape(str(mh))}</div>'
            f'<div class="s">{"mtDNA score" if en else "mtDNA skoor"}: {fmt_num((anc.get("mtdna") or {}).get("score"), 3, "", lang)} · Y-DNA: {(anc.get("ydna") or {}).get("path_derived_total", 0)} SNP{html.escape(au_sub)}</div></div>'
        )

    # Kliinilised tippleiud (#highlights)
    hl_html = ""
    if panels and panels.get("highlights"):
        hrows = []
        for h in panels["highlights"][:24]:
            st = h.get("interp_status", "info")
            st_lbl = STATUS_EN.get(st, st) if en else st
            bcls = "b-red" if st == "kõrge" else ("b-yel" if st == "tähelepanu" else ("b-grn" if st == "soodne" else "b-neu"))
            if en:
                hl_title = h.get("interp_label_en") or h.get("desc_en") or h.get("desc", "")
                hl_sub = h.get("interp_text_en") or f"Zygosity: {ZYG_EN.get(h['zygosity'], h['zygosity'])} (ref/alt: {h['ref']}/{h['alt']})"
            else:
                hl_title = h.get("interp_label") or h.get("desc", "")
                hl_sub = f"{h['interp_label']} — {h['interp_text']}"
            gene_disp = tr_gene_label(h["gene"], lang)
            hrows.append(
                f'<tr><td><span class="badge {bcls}">{html.escape(st_lbl)}</span></td>'
                f'<td><b>{html.escape(gene_disp)}</b> <code>{html.escape(h["rsid"])}</code></td>'
                f'<td><b>{html.escape(h["alleles"])}</b></td>'
                f'<td><b>{html.escape(hl_title)}</b><div class="s">{html.escape(hl_sub)}</div></td></tr>'
            )
        hl_html = (
            f'<section id="highlights"><h2>{"Key Clinical Highlights (Automated Interpretation)" if en else "Kõige olulisemad kliinilised leiud (automaatne tõlgendus)"}</h2>'
            f'<table><thead><tr><th>{"Status" if en else "Olek"}</th><th>{"Gene / rsID" if en else "Geen / rsID"}</th><th>{"Genotype" if en else "Genotüüp"}</th><th>{"Interpretation" if en else "Tõlgendus"}</th></tr></thead>'
            f'<tbody>{"".join(hrows)}</tbody></table></section>'
        )

    # CPIC v2 PGx kokkuvõte (#pgx)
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
            f'<section id="pgx"><h2>{"Pharmacogenetics (CPIC v2)" if en else "Ravimid (CPIC v2 farmakogeneetika)"} · <a class="no-print" href="./pgx_ravimikaart.html">{"Printable 1-page wallet card →" if en else "Prinditav 1-lk ravimikaart →"}</a></h2>'
            f'<table><thead><tr><th>{"Level" if en else "Tase"}</th><th>{"Gene" if en else "Geen"}</th><th>{"Phenotype" if en else "Fenotüüp"}</th><th>{"Drugs" if en else "Ravimid"}</th><th>{"Guidance" if en else "Soovitus"}</th></tr></thead>'
            f'<tbody>{"".join(prows)}</tbody></table></section>'
        )

    # HLA & Autoimmuunhaiguste mehaaniline süvaanalüüs (#hla-autoimmune)
    hla_html = ""
    if hla and hla.get("cards"):
        try:
            from .hla_autoimmune import render_hla_autoimmune_html
            hla_html = render_hla_autoimmune_html(hla, lang=lang)
        except ImportError:
            hla_html = ""
    has_hla = bool(hla_html)

    # PGS sektsioon (#pgs) koos lahtipakitud ΔZ draiverite, OR/nihke, ennustusvõime ja Big Five SVG-ga
    pgs_html = ""
    has_ocean = False
    if pgs and pgs.get("models"):
        inferred_sex = (qc or {}).get("inferred_sex")
        rows_h = []
        grp_options = []
        seen_grps = []
        last_grp = None
        for m in pgs["models"]:
            grp_raw = m.get("group", "Muu")
            grp = tr_pgs_group(grp_raw, lang)
            if grp not in seen_grps:
                seen_grps.append(grp)
                grp_options.append(f'<option value="{html.escape(grp)}">{html.escape(grp)}</option>')
            if grp != last_grp:
                rows_h.append(f'<tr class="grp-row pgs-grp-meta" data-group="{html.escape(grp)}"><td colspan="5"><b>{html.escape(grp)}</b></td></tr>')
                if grp_raw in ("Neuroloogia ja neurodegeneratsioon", "Neuroloogia ja uni"):
                    n_note = (
                        "Note: SNP arrays and standard short-read VCFs CANNOT measure repeat expansions (e.g., C9orf72 GGGGCC in ALS/FTD or HTT CAG in Huntington's disease); rs3849942 tags the Northern European founder haplotype only. The offline ClinVar screen checks coding variants across major monogenic genes (APP, PSEN1, PSEN2, MAPT, GRN, SOD1, LRRK2, GBA1, PRNP, TARDBP, FUS)."
                        if en else
                        "Märkus: SNP-kiibid ja standardsed lühilugemiga VCF-id EI SUUDA mõõta kordusekspansioone (nt C9orf72 GGGGCC ALS/FTD-s või HTT CAG Huntingtoni tõves); rs3849942 tähistab vaid Põhja-Euroopa rajajahaplotüüpi. Võrguvaba ClinVar sõel kontrollib kodeerivaid variante peamistes monogeensetes geenides (APP, PSEN1, PSEN2, MAPT, GRN, SOD1, LRRK2, GBA1, PRNP, TARDBP, FUS)."
                    )
                    rows_h.append(f'<tr class="pgs-grp-meta" data-group="{html.escape(grp)}"><td colspan="5" class="s">{n_note}</td></tr>')
                elif grp_raw == "Naiste tervis ja günekoloogia":
                    w_note = (
                        "Note: Adenomyosis shares estrogen &amp; uterine pathways with endometriosis and fibroids (WNT4/CDC42, ESR1/SYNE1, GREB1, FSHB, TP53 — see the Women's Health panel), but no standalone PGS exists yet; diagnosis is clinical (ultrasound/MRI). PCOS uses Day et al. 2018 14-SNP European GWAS weights; Estonian/Finnish CHEK2 variants are evaluated in the panel."
                        if en else
                        "Märkus: Adenomüoos jagab osaliselt östrogeeni- ja emakakoe geene endometrioosi ja emakamüoomiga (WNT4/CDC42, ESR1/SYNE1, GREB1, FSHB, TP53 — vt paneeli naiste_reproduktiivtervis), kuid eraldi PGS-mudel veel puudub; diagnoos on kliiniline (UH/MRT). PMOS-i indeks põhineb Day jt 2018 14-SNP Euroopa GWAS-il; Eesti/Soome CHEK2 variandid on eraldi paneelis."
                    )
                    rows_h.append(f'<tr class="pgs-grp-meta" data-group="{html.escape(grp)}"><td colspan="5" class="s">{w_note}</td></tr>')
                elif grp_raw == "Isiksusejooned (Big Five / OCEAN)":
                    o_note = (
                        "Note: Neutral population-level polygenic tendencies (h²_SNP ≈ 5–15%, PGS R² ≈ 1–3%). Small statistical shifts only — NOT a psychological diagnosis or destiny (see the Big Five visual profile below)."
                        if en else
                        "Märkus: Neutraalsed rahvastikupõhised polügeensed kalduvused (h²_SNP ≈ 5–15%, PGS R² ≈ 1–3%). Väike statistiline nihe — EI OLE psühholoogiline diagnoos ega ettemääratus (vt Big Five visuaalprofiili allpool)."
                    )
                    rows_h.append(f'<tr class="pgs-grp-meta" data-group="{html.escape(grp)}"><td colspan="5" class="s">{o_note}</td></tr>')
                last_grp = grp

            est, nfe = m["stats_est"], m["stats_nfe"]
            pct, pol = est["pct"], m.get("polarity", "neutral")
            sp = m.get("region_split")
            is_mhc_ld = bool(sp and ("MHC" in sp.get("name", "") or "HLA" in sp.get("name", "")))
            s_badge, s_tip = sex_context_badge(m.get("sex_specific"), inferred_sex, lang)
            is_opp = "1" if s_badge else "0"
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

            # Predictive Power badge + Relative Risk / Trait Shift summary
            tier_raw = (m.get("power_tier") or "moderate").lower()
            pwr_cls = "pwr-high" if tier_raw == "high" else ("pwr-low" if tier_raw == "low" else "pwr-mod")
            pwr_lbl = tr_power_tier(tier_raw, lang)
            metric_txt = (m.get("metric_en") if en else m.get("metric_et")) or ""
            pwr_full = f"{pwr_lbl} · {metric_txt}" if metric_txt else pwr_lbl
            pwr_badge = f'<span class="pwr-badge {pwr_cls}">{html.escape(pwr_full)}</span>'

            eff_txt = format_pgs_effect_summary(m, lang)
            hla_anchor = m.get("hla_anchor") or HLA_MODEL_ANCHORS.get(m["pgs_id"])
            if eff_txt:
                if m.get("mhc_ld_guarded") and hla_anchor and has_hla:
                    eff_line = f'<div class="pgs-eff"><a href="#{html.escape(hla_anchor)}">{html.escape(eff_txt)}</a></div>'
                else:
                    eff_line = f'<div class="pgs-eff">{html.escape(eff_txt)}</div>'
            else:
                eff_line = ""

            hint_txt = pgs_direction_hint(m["pgs_id"], pol, lang)
            hint_line = f'<div class="s">{html.escape(hint_txt)}</div>' if hint_txt else ""

            # Expandable <details class="pgs-drivers"> breakdown
            up_drvs = m.get("top_up_drivers") or []
            dn_drvs = m.get("top_down_drivers") or []
            pos_cnt = m.get("positive_driver_count", len(up_drvs))
            neg_cnt = m.get("negative_driver_count", len(dn_drvs))
            sum_lbl = (
                f"Unbox score drivers (↑ {pos_cnt} increasing · ↓ {neg_cnt} decreasing SNPs)"
                if en else
                f"Vaata skoori mõjutavaid variante (↑ {pos_cnt} tõstvat · ↓ {neg_cnt} langetavat SNP-i)"
            )
            note_body = (m.get("note_en") or "") if en else (m.get("note_et") or "")
            hla_link_html = ""
            if hla_anchor and has_hla:
                hla_link_lbl = (
                    "→ Open mechanistic HLA haplotype interaction & key-gene dissection"
                    if en else
                    "→ Ava mehaaniline HLA haplotüüpide koostoime ja võtmegeenide süvaanalüüs"
                )
                hla_link_html = f' · <a class="hla-jump" href="#{html.escape(hla_anchor)}"><b>{html.escape(hla_link_lbl)}</b></a>'

            meta_parts = []
            if note_body:
                meta_parts.append(html.escape(note_body))
            if eff_txt:
                meta_parts.append(f'<b>{html.escape(eff_txt)}</b>')
            meta_line = " · ".join(meta_parts) + hla_link_html

            up_tbl = _render_driver_mini_table(up_drvs, is_up=True, polarity=pol, lang=lang)
            dn_tbl = _render_driver_mini_table(dn_drvs, is_up=False, polarity=pol, lang=lang)
            details_html = (
                f'<details class="pgs-drivers">'
                f'<summary>{html.escape(sum_lbl)}</summary>'
                f'<div class="pgs-drivers-body">'
                f'<div class="pgs-drv-meta">{meta_line}</div>'
                f'<div class="pgs-drv-grid">{up_tbl}{dn_tbl}</div>'
                f'</div></details>'
            )

            mlbl = tr_pgs_label(m, lang)
            drv_tokens = " ".join(
                f"{d.get('gene', '')} {d.get('rsid', '')}" for d in (up_drvs + dn_drvs)
            )
            search_str = f"{m['pgs_id']} {mlbl} {grp} {drv_tokens}"
            snps_str = f"{est['n']}/{m['total_snps']}"
            rows_h.append(
                f'<tr class="pgs-model-row" data-group="{html.escape(grp)}" data-opp-sex="{is_opp}" '
                f'data-search="{html.escape(search_str)}" data-pgs-id="{html.escape(m["pgs_id"])}" '
                f'data-label="{html.escape(mlbl)}" data-snps="{html.escape(snps_str)}" '
                f'data-w2="{m["w2_coverage_pct"]}" data-est-pct="{est["pct"]}" data-est-z="{est["z"]:+.3f}" '
                f'data-nfe-pct="{nfe["pct"]}" data-nfe-z="{nfe["z"]:+.3f}" '
                f'data-effect="{html.escape(eff_txt)}" data-power="{html.escape(pwr_full)}">'
                f'<td><code>{html.escape(m["pgs_id"])}</code></td>'
                f'<td><div class="pgs-title-row"><b>{html.escape(mlbl)}</b>{ld_badge}{sex_html} {pwr_badge}</div>'
                f'{eff_line}{hint_line}{sp_line}{details_html}</td>'
                f'<td>{snps_str} <span class="muted">({fmt_num(m["w2_coverage_pct"], 1, "%", lang)})</span></td>'
                f'<td style="min-width:175px"><div class="bar-wrap"><div class="bar" style="width:{min(max(pct,2),100)}%;background:{bar_col}"></div></div>'
                f'<b>{fmt_pct(pct, lang)}</b> <span class="muted">(Z={est["z"]:+.2f})</span></td>'
                f'<td>{fmt_pct(nfe["pct"], lang)} <span class="muted">({nfe["z"]:+.2f})</span></td></tr>'
            )
        ocean_html = render_ocean_profile_html(pgs["models"], lang=lang)
        has_ocean = bool(ocean_html)
        pgs_legend = (
            "How to read percentiles & drivers: for diseases, higher % = higher genetic risk (green = lower, red = higher); for protective biomarkers (HDL, omega-3, vitamin D), higher % = higher level; for neutral traits (blue bar, e.g. menopause age, chronotype, BMI, Big Five), the sub-label explains the ↑/↓ scale direction. Click any row to inspect the exact top variants (ΔZ) driving your score."
            if en else
            "Kuidas protsentiili ja draivereid lugeda: haigustel tähendab suurem % kõrgemat geneetilist riski (roheline = madalam, punane = kõrgem); kasulikel näitajatel (HDL, oomega-3, D-vitamiin) tähendab suurem % kõrgemat taset; neutraalsetel tunnustel (sinine riba — nt menopausi iga, ööpäevarütm, KMI, Big Five) näitab alapealkiri ↑/↓ skaala suunda. Klõpsa suvalisel real, et näha täpseid variante ja geene (ΔZ), mis sinu skoori kujundavad."
        )
        pgs_controls = (
            f'<div class="controls no-print">'
            f'<input id="pgsSearch" type="search" placeholder="{"Search PGS models or driver genes (e.g. LDL, TCF7L2, APOE, INS, PGS012581)..." if en else "Otsi PGS mudeleid või draivergeene (nt LDL, TCF7L2, APOE, INS, PGS012581)..."}">'
            f'<select id="pgsGroup"><option value="">{"All groups" if en else "Kõik rühmad"} ({len(pgs["models"])})</option>{"".join(grp_options)}</select>'
            f'<label class="chk-lbl"><input type="checkbox" id="pgsHideOppSex"> {"Hide opposite-sex (XX/XY) models" if en else "Peida vastassoo (XX/XY) mudelid"}</label>'
            f'<button type="button" class="btn-sm" id="pgsToggleDriversBtn">{"Expand/collapse all drivers" if en else "Ava/sulge kõik detailid"}</button>'
            f'<button type="button" class="btn-sm" id="pgsCsvBtn">⬇ {"Export CSV" if en else "Ekspordi CSV"}</button>'
            f'<span id="pgsShownCnt" class="muted"></span>'
            f'</div>'
        )
        pgs_html = (
            f'<section id="pgs"><h2>{"Polygenic Risk Scores — Unboxed" if en else "Polügeensed skoorid — lahtipakitud"} ({len(pgs["models"])} {"PGS models · Northern/Eastern European gnomAD EST &amp; NFE" if en else "PGS mudelit · Põhja-/Ida-Euroopa gnomAD EST &amp; NFE"})</h2>'
            f'<p class="s" style="margin:-6px 0 10px">{html.escape(pgs_legend)}</p>'
            f'{pgs_controls}'
            f'<div class="tbl-wrap"><table><thead><tr><th>{"Model" if en else "Mudel"}</th><th>{"Trait, Relative Effect &amp; Variant Drivers" if en else "Tunnus, suhteline mõju ja variandidraiverid"}</th><th>{"SNPs (w²)" if en else "SNP-e (w²)"}</th><th>{"EST Percentile (Z)" if en else "EST protsentiil (Z)"}</th><th>{"NFE Percentile" if en else "NFE protsentiil"}</th></tr></thead>'
            f'<tbody id="pgsBody">{"".join(rows_h)}</tbody></table></div>{ocean_html}</section>'
        )

    # Päritolu sektsioon (#ancestry) — Y-DNA + mtDNA + AIM inline SVG
    anc_html = render_ancestry_section_html(anc, lang=lang)

    # ClinVar sektsioon (#clinvar)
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
            f'<section id="clinvar"><h2>{"Whole-Genome ClinVar Screen" if en else "ClinVar täisgenoomi sõel"} ({cv["acmg_sf_v32_count"]} ACMG SF v3.2 · '
            f'{cv["pathogenic_other_count"]} {"other P/LP" if en else "muud P/LP"} · {cv.get("risk_factor_count", 0)} {"risk factors" if en else "riskifaktorit"} · '
            f'{cv["drug_response_count"]} {"drug response" if en else "ravimivastust"})</h2>{cv_body}</section>'
        )

    # Interaktiivne paneelide tabel (#panels) — 100% lokaliseeritud + CSV eksport
    panels_html = ""
    localized_markers: list[dict] = []
    if panels and panels.get("markers"):
        opts = [f'<option value="">{"All organ systems" if en else "Kõik elundkonnad"} ({len(panels["markers"])})</option>']
        for t, cnt in sorted(panels["topics"].items()):
            opts.append(f'<option value="{html.escape(t)}">{html.escape(tr_topic(t, lang))} ({cnt})</option>')
        for m in panels["markers"]:
            desc_disp = (m.get("desc_en") or m.get("desc") or "") if en else (m.get("desc") or "")
            interp_disp = (m.get("interp_text_en") or "") if en else (m.get("interp_text") or "")
            localized_markers.append({
                "topic": m["topic"],
                "topics": m.get("topics", [m["topic"]]),
                "topic_disp": tr_topic(m["topic"], lang),
                "gene": tr_gene_label(m.get("gene", ""), lang),
                "rsid": m["rsid"],
                "chrom": m.get("chrom", ""),
                "pos": m.get("pos", ""),
                "ref": m.get("ref", ""),
                "alt": m.get("alt", ""),
                "alleles": m.get("alleles", "—"),
                "alt_count": m.get("alt_count"),
                "source": tr_source(m.get("source", "PUUDU"), lang),
                "af_est": m.get("af_est"),
                "af_nfe": m.get("af_nfe"),
                "desc_disp": desc_disp,
                "interp_disp": interp_disp,
            })
        ph = "Search by rsID, gene, organ system, or note (e.g. APOE, INS, HLA, CYP2C19, MTHFR, LCT)..." if en else "Otsi rsID, geeni, elundkonna või tõlgenduse järgi (nt APOE, INS, HLA, CYP2C19, MTHFR, LCT)..."
        panels_html = (
            f'<section id="panels">'
            f'<h2>{"All Curated Gene Panels" if en else "Kõik geenipaneelid"} ({panels["summary"]["found_any"]}/{panels["summary"]["total"]} {"found" if en else "leitud"})</h2>'
            f'<div class="controls no-print">'
            f'<input id="q" type="search" placeholder="{ph}">'
            f'<select id="topicSel">{"".join(opts)}</select>'
            f'<button type="button" class="btn-sm" id="panelsCsvBtn">⬇ {"Export CSV" if en else "Ekspordi CSV"}</button>'
            f'<span id="shownCnt" class="muted"></span>'
            f'</div>'
            f'<div class="tbl-wrap"><table>'
            f'<thead><tr><th>{"Organ System" if en else "Elundkond"}</th><th>{"Gene" if en else "Geen"}</th><th>rsID</th><th>Ref/Alt</th><th>{"Genotype" if en else "Genotüüp"}</th><th>ALT</th><th>{"Source" if en else "Allikas"}</th><th>EST AF</th><th>{"Description / Interpretation" if en else "Kirjeldus / tõlgendus"}</th></tr></thead>'
            f'<tbody id="panelBody"></tbody>'
            f'</table></div></section>'
        )

    # Sticky top navigation bar pills
    nav_pills = [f'<a href="#overview">{"Overview" if en else "Ülevaade"}</a>']
    if hl_html:
        nav_pills.append(f'<a href="#highlights">{"Highlights" if en else "Tippleiud"}</a>')
    if pgx_html:
        nav_pills.append('<a href="#pgx">CPIC</a>')
    if pgs_html:
        nav_pills.append('<a href="#pgs">PGS</a>')
    if has_ocean:
        nav_pills.append('<a href="#ocean-profile">Big Five</a>')
    if has_hla:
        nav_pills.append(f'<a href="#hla-autoimmune">{"HLA &amp; Autoimmune" if en else "HLA &amp; Autoimmuun"}</a>')
    if anc_html:
        nav_pills.append(f'<a href="#ancestry">{"Ancestry" if en else "Päritolu"}</a>')
    if cv_html:
        nav_pills.append('<a href="#clinvar">ClinVar</a>')
    if panels_html:
        nav_pills.append(f'<a href="#panels">{"Panels" if en else "Paneelid"}</a>')

    nav_html = (
        f'<nav class="topnav no-print"><div class="topnav-inner">'
        f'<div class="nav-pills">{"".join(nav_pills)}</div>'
        f'<div class="nav-actions">'
        f'<button type="button" class="btn-sm" id="themeBtn">🌙 {"Dark" if en else "Tume"}</button>'
        f'</div></div></nav>'
    )

    cfg_js = {
        "decSep": "." if en else ",",
        "shownPre": "Showing " if en else "Kuvatakse ",
        "markersPost": " markers" if en else " markerit",
        "modelsPost": " models" if en else " mudelit",
        "lblLight": "☀ Light" if en else "☀ Hele",
        "lblDark": "🌙 Dark" if en else "🌙 Tume",
    }
    payload_json = json.dumps({"markers": localized_markers, "cfg": cfg_js}, ensure_ascii=False).replace("</", "<\\/")
    script_html = (
        '<script id="genoomi-payload" type="application/json">' + payload_json + "</script>"
        + "<script>" + _REPORT_SCRIPT + "</script>"
    )

    page_title = f"Personal Genome Analysis Report ({sample_id})" if en else f"Genoomi analüüsi raport ({sample_id})"
    h1_txt = f"Local Personal Genome Report · {sample_id}" if en else f"Kohalik genoomi analüüsi raport · {sample_id}"
    sub_txt = (
        f"Generated locally (<code>genoomi-uurija v4.0</code>, {gen_time}) · {html.escape(build_lbl)} · Northern/Eastern European &amp; Finno-Ugric calibration · Not a medical diagnosis."
        if en else
        f"Genereeritud kohalikult (<code>genoomi-uurija v4.0</code>, {gen_time}) · {html.escape(build_lbl)} · Põhja-/Ida-Euroopa &amp; soome-ugri fookus · Ei ole meditsiiniline diagnoos."
    )
    foot_txt = "Runs 100% locally offline — no DNA data leaves your computer." if en else "Töötab 100% kohalikult ilma internetiühenduseta."

    doc = f"""<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(page_title)}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--warn:#d97706;--err:#dc2626;--tag:#e2e8f0;--nav:rgba(248,250,252,.92);}}
@media(prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--warn:#f59e0b;--err:#ef4444;--tag:#334155;--nav:rgba(11,17,32,.92);}}}}
:root[data-theme="dark"]{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--warn:#f59e0b;--err:#ef4444;--tag:#334155;--nav:rgba(11,17,32,.92);}}
:root[data-theme="light"]{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--warn:#d97706;--err:#dc2626;--tag:#e2e8f0;--nav:rgba(248,250,252,.92);}}
*{{box-sizing:border-box}} html{{scroll-behavior:smooth}}
body{{margin:0;padding:0 0 36px;background:var(--bg);color:var(--fg);font:14px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}}
.topnav{{position:sticky;top:0;z-index:50;background:var(--nav);backdrop-filter:blur(8px);border-bottom:1px solid var(--bdr);padding:8px 16px}}
.topnav-inner{{max-width:1280px;margin:0 auto;display:flex;flex-wrap:wrap;gap:8px;justify-content:space-between;align-items:center}}
.nav-pills{{display:flex;flex-wrap:wrap;gap:6px;align-items:center}}
.nav-pills a{{padding:4px 10px;border-radius:99px;background:var(--card);border:1px solid var(--bdr);color:var(--fg);font-size:12.5px;font-weight:600;text-decoration:none}}
.nav-pills a:hover{{border-color:var(--pri);color:var(--pri)}}
.nav-actions{{display:flex;flex-wrap:wrap;gap:6px;align-items:center}}
.btn-sm{{padding:5px 10px;border-radius:7px;border:1px solid var(--bdr);background:var(--card);color:var(--fg);cursor:pointer;font:600 12px inherit}}
.btn-sm:hover{{border-color:var(--pri)}}
.btn-pri{{background:var(--pri);color:#fff;border-color:var(--pri)}}
.wrap{{max-width:1280px;margin:0 auto;padding:18px 24px 0}} a{{color:var(--pri);text-decoration:none}} a:hover{{text-decoration:underline}}
h1{{margin:0 0 4px;font-size:24px}} h2{{margin:28px 0 12px;font-size:18px;border-bottom:1px solid var(--bdr);padding-bottom:6px;scroll-margin-top:64px}}
section{{scroll-margin-top:64px}}
.muted,.s{{color:var(--muted)}} .s{{font-size:12px}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:12px;margin:18px 0}}
.card{{background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:14px}}
.card .k{{font-size:11.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}}
.card .v{{font-size:20px;font-weight:700;margin:4px 0}}
table{{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--bdr);border-radius:8px;overflow:hidden;font-size:13px}}
th,td{{padding:8px 10px;border-bottom:1px solid var(--bdr);text-align:left;vertical-align:top}} th{{background:var(--tag);font-weight:600}} .grp-row td{{background:var(--tag);font-size:12px;text-transform:uppercase;letter-spacing:.04em}}
code{{font-family:ui-monospace,Consolas,monospace;font-size:12px}}
.bar-wrap{{height:8px;background:var(--tag);border-radius:99px;overflow:hidden;margin-bottom:4px}} .bar{{height:100%;border-radius:99px}}
.badge{{display:inline-block;padding:2px 7px;border-radius:99px;font-size:11px;font-weight:700;color:#fff;white-space:nowrap}}
.b-red{{background:var(--err)}} .b-yel{{background:var(--warn)}} .b-grn{{background:var(--ok)}} .b-neu{{background:#64748b}}
.pgs-title-row{{display:flex;flex-wrap:wrap;gap:6px;align-items:center}}
.pwr-badge{{display:inline-block;padding:1.5px 7px;border-radius:99px;font-size:11px;font-weight:600;border:1px solid var(--bdr);white-space:nowrap}}
.pwr-high{{background:rgba(22,163,74,.13);color:var(--ok);border-color:rgba(22,163,74,.35)}}
.pwr-mod{{background:rgba(37,99,235,.12);color:var(--pri);border-color:rgba(37,99,235,.32)}}
.pwr-low{{background:var(--tag);color:var(--muted);border-color:var(--bdr)}}
.pgs-eff{{font-size:12px;font-weight:600;margin-top:3px;color:var(--fg)}}
details.pgs-drivers{{margin-top:6px;border:1px solid var(--bdr);border-radius:8px;background:var(--bg);padding:5px 9px}}
details.pgs-drivers > summary{{cursor:pointer;font-size:12px;font-weight:600;color:var(--pri);user-select:none}}
.pgs-drivers-body{{margin-top:7px;padding-top:7px;border-top:1px solid var(--bdr)}}
.pgs-drv-meta{{font-size:12px;color:var(--muted);margin-bottom:8px}}
.pgs-drv-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,275px),1fr));gap:10px}}
.drv-box{{min-width:0;border:1px solid var(--bdr);border-radius:7px;background:var(--card);overflow-x:auto}}
.drv-hdr{{padding:5px 8px;font-size:11.5px;font-weight:700;border-bottom:1px solid var(--bdr)}}
.drv-hdr-up{{background:rgba(217,119,6,.12);color:var(--warn)}}
.drv-hdr-dn{{background:rgba(37,99,235,.11);color:var(--pri)}}
table.drv-tbl{{border:none;border-radius:0;font-size:11.5px}}
table.drv-tbl th,table.drv-tbl td{{padding:5px 8px;overflow-wrap:break-word}}
.dz-up{{color:var(--warn)}} .dz-dn{{color:var(--pri)}}
.drv-box .dz-up,.drv-box .dz-dn{{white-space:nowrap}}
.hla-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,520px),1fr));gap:14px;margin-top:12px}}
@media(max-width:640px){{.hla-grid{{grid-template-columns:1fr}}}}
.hla-card{{min-width:0;background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:15px;scroll-margin-top:70px;overflow-wrap:break-word}}
.hla-tbl-wrap{{border:1px solid var(--bdr);border-radius:7px;overflow-x:auto}}
.hla-tbl-wrap table.drv-tbl td{{white-space:normal}}
.hla-tbl-wrap table.drv-tbl td:nth-child(2),.hla-tbl-wrap table.drv-tbl td:nth-child(3){{white-space:nowrap}}
.hla-card-hdr{{display:flex;flex-wrap:wrap;justify-content:space-between;gap:8px;align-items:flex-start;margin-bottom:8px}}
.hla-card-hdr h3{{margin:0;font-size:15.5px}}
.hla-mech{{margin:8px 0;padding:9px 11px;border-left:3px solid var(--pri);background:var(--bg);border-radius:6px;font-size:12.5px}}
.hla-hap-chips{{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0}}
.controls{{display:flex;flex-wrap:wrap;gap:10px;align-items:center;margin-bottom:10px}}
input[type="search"],select{{padding:7px 10px;border:1px solid var(--bdr);border-radius:8px;background:var(--card);color:var(--fg);font:inherit}}
input[type="search"]{{flex:1;min-width:220px}} .chk-lbl{{display:inline-flex;align-items:center;gap:6px;font-size:12.5px;cursor:pointer;user-select:none}}
.tag{{display:inline-block;padding:2px 6px;border-radius:6px;background:var(--tag);font-size:11px;font-weight:600}}
.gt-chip{{display:inline-block;padding:2px 7px;border-radius:6px;background:var(--tag);font-size:11.5px;border:1px solid var(--bdr)}}
.gt-warn{{border-color:var(--warn);background:rgba(217,119,6,.12)}}
.tbl-wrap{{overflow-x:auto}} footer{{margin-top:32px;font-size:12px;color:var(--muted)}}
.ocean-card,.anc-aim-wrap{{margin-top:16px;background:var(--card);border:1px solid var(--bdr);border-radius:10px;padding:16px}}
.ocean-hdr h3{{margin:0 0 3px;font-size:16px}} .anc-aim-hdr{{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-bottom:10px}}
.aim-svg{{width:100%;max-width:720px;height:auto;display:block}}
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
@media print{{
  .no-print{{display:none !important}}
  body{{background:#fff;color:#0f172a;padding:0;font-size:11.5px}}
  .wrap{{max-width:none;padding:0}}
  .card,table,.hla-card{{break-inside:avoid;border-color:#cbd5e1;background:#fff}}
  @page{{margin:12mm}}
}}
</style></head><body>
{nav_html}
<div class="wrap">
  <div id="overview">
    <h1>{html.escape(h1_txt)}</h1>
    <div class="muted">{sub_txt}</div>
    <div class="cards">{"".join(cards)}</div>
  </div>
  {hl_html}{pgx_html}{pgs_html}{hla_html}{anc_html}{cv_html}{panels_html}
  <footer>{foot_txt}</footer>
</div>
{script_html}
</body></html>"""
    out_path = out_dir / "raport.html"
    out_path.write_text(doc, encoding="utf-8")
    return out_path
