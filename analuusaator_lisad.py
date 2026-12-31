#!/usr/bin/env python3
"""Tagasiühilduv re-eksport paketi `genoomi_uurija` laiendusmoodulitest (v4.0)."""
from __future__ import annotations

from genoomi_uurija.clinvar import ACMG_SF_V32_GENES, render_clinvar_markdown, run_clinvar_screen, update_clinvar_index
from genoomi_uurija.compare import compare_two_genomes
from genoomi_uurija.hla_autoimmune import (
    evaluate_hla_autoimmune,
    render_hla_autoimmune_html,
    render_hla_autoimmune_markdown,
)
from genoomi_uurija.pgs import _render_ocean_profile_html, render_ocean_profile_html
from genoomi_uurija.pgx import evaluate_pgx_cpic, export_pgx_wallet_html, render_pgx_markdown
from genoomi_uurija.report_html import export_full_html_report
from genoomi_uurija.web_ui import run_local_ui_server
