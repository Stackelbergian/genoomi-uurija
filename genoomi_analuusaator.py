#!/usr/bin/env python3
"""Tagasiühilduv käivitusskript ja avalikud re-ekspordid paketist `genoomi_uurija` (v4.0).

Säilitab 100% ühilduvuse olemasolevate `python genoomi_analuusaator.py ...` käskude ja importidega.
"""
from __future__ import annotations

from genoomi_uurija import (
    AF_CACHE_FILE,
    DATA_DIR,
    DEFAULT_OUT_DIR,
    PANELS_FILE,
    PGS_CACHE_DIR,
    PGS_CONFIG_FILE,
    PGS_GENE_MAP_FILE,
    REF_DIR,
    SCRIPT_DIR,
    __version__,
    auto_discover_imputed,
    auto_discover_vcf,
)
from genoomi_uurija.ancestry import (
    call_mtdna_phylotree,
    call_ydna_isogg,
    estimate_autosomal_ancestry,
    load_aim_reference,
    load_aim_targets,
    render_aim_svg,
    render_ancestry_html,
    render_ancestry_markdown,
)
from genoomi_uurija.cli import build_parser, evaluate_panels, load_panels, main, render_panels_markdown, write_json
from genoomi_uurija.clinvar import ACMG_SF_V32_GENES, render_clinvar_markdown, run_clinvar_screen, update_clinvar_index
from genoomi_uurija.compare import compare_two_genomes
from genoomi_uurija.formats import (
    AUTO_CHROMS,
    BASES,
    BUILD_ANCHORS,
    CHRX_CLINICAL_WINDOWS,
    CLINICAL_GENE_WINDOWS,
    COMP_TABLE,
    GRCH37_AUTO_MB,
    GRCH38_AUTO_MB,
    MT_PATHOGENIC_SITES,
    align_panel_call,
    build_rare_audit,
    compute_qc_and_roh,
    detect_genome_build,
    detect_input_format,
    export_23andme_zip,
    extract_mv_af,
    find_imputed_chrom_vcf,
    is_palindromic,
    iter_dna_variants,
    norm_cdf,
    norm_chrom,
    open_dna_stream,
    open_text,
    parse_gt_info,
    parse_vcf_gt,
    post_myvariant_batch,
    resolve_imputed_dir,
    revcomp,
    scan_imputed_vcfs,
    scan_raw_vcf,
)
from genoomi_uurija.hla_autoimmune import (
    evaluate_hla_autoimmune,
    render_hla_autoimmune_html,
    render_hla_autoimmune_markdown,
)
from genoomi_uurija.i18n import (
    TOPIC_LABELS,
    TOPIC_LABELS_ET,
    fmt_et,
    fmt_num,
    fmt_pct,
    fmt_pct_et,
    pgs_direction_hint,
    sex_context_badge,
    tr_gene_label,
    tr_pgs_label,
    tr_power_tier,
    tr_region_split,
    tr_source,
    tr_topic,
)
from genoomi_uurija.pgs import (
    HLA_MODEL_ANCHORS,
    calc_pgs_stats,
    fetch_pgs_metadata,
    fetch_pgs_scoring_file,
    format_pgs_effect_summary,
    load_af_cache,
    load_pgs_gene_map,
    parse_pgs_file,
    prepare_pgs_models,
    render_ocean_profile_html,
    render_pgs_markdown,
    resolve_missing_pgs_afs_online,
    resolve_pgs_variant_gene,
    save_af_cache,
    score_pgs_models,
)
from genoomi_uurija.pgx import evaluate_pgx_cpic, export_pgx_wallet_html, render_pgx_markdown
from genoomi_uurija.report_html import export_full_html_report
from genoomi_uurija.web_ui import run_local_ui_server

if __name__ == "__main__":
    raise SystemExit(main())
