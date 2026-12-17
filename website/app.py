from __future__ import annotations

import base64
from datetime import date
import html
import json
import math
from pathlib import Path
import sys

# Support both the repository launcher and `streamlit run website/app.py`.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd
import streamlit as st

# Form context for the main-area widgets (see the comment before the price
# editor): pinned to streamlit==1.63.0, whose form internals these touch.
from streamlit.elements.lib.form_utils import FormData as _FormData

from economic_dna import (
    DNA_SENSITIVITY_PARAMETERS,
    PRESET_SCENARIOS,
    Scenario,
    dna_cost_sensitivity,
    dna_cost_advantage,
    find_breakeven_synthesis_cost,
    find_crossover_years,
    find_lifecycle_crossovers,
    load_observed_sequencing_costs,
    simulate_dna_unit_costs,
    simulate_dna_uncertainty_band,
    simulate_scenario,
    simulate_start_years,
    synthesis_historical_trend,
)
from economic_dna.assumptions import load_assumptions
from economic_dna.visualization import (
    breakdown_chart,
    breakeven_chart,
    dna_unit_cost_chart,
    format_display_number,
    lifecycle_chart,
    palette_for,
    technology_color,
    projection_chart,
    sensitivity_chart,
    viability_chart,
)


st.set_page_config(
    page_title="DNA Storage Cost Explorer",
    page_icon="🧬",
    layout="wide",
    # "auto" keeps the sidebar expanded on desktop and collapsed on phones,
    # where it renders as a full-screen overlay (see the mobile media query).
    initial_sidebar_state="auto",
)

def _scenario_container(key: str):
    # Only this session's container joins the sidebar form. Never mutate the
    # process-wide main DeltaGenerator: concurrent visitors share that object.
    container = st.container(key=key)
    container._form_data = _FormData("scenario_form")
    return container

@st.cache_data(show_spinner=False, max_entries=8)
def _asset_text(path: Path, modified_ns: int) -> str:
    return path.read_text(encoding="utf-8")


def _asset(filename: str) -> str:
    path = Path(__file__).parent / "assets" / filename
    return _asset_text(path, path.stat().st_mtime_ns)


st.html(f"<style>{_asset('ui.css')}</style>")

# Theme: an explicit choice (URL parameter or the sidebar toggle) wins; on a
# first visit Python starts from light and the component below redirects to
# dark when the system prefers it. The rendered marker drives the CSS via
# html:has(...), so every rerun reflects the resolved theme immediately.
theme = str(st.query_params.get("theme", ""))
if theme not in ("light", "dark"):
    theme = st.session_state.get("theme", "light")
    if theme not in ("light", "dark"):
        theme = "light"
st.session_state["theme"] = theme

st.markdown(
    f'<div class="theme-marker theme-{theme}" hidden></div>',
    unsafe_allow_html=True,
)


def _apply_system_dark() -> None:
    st.session_state["theme"] = "dark"
    st.query_params["theme"] = "dark"


_THEME_SYNC_JS = """
<script>
(() => {
  const params = new URLSearchParams(parent.location.search);
  if (params.get("theme")) return;
  if (!parent.matchMedia("(prefers-color-scheme: dark)").matches) return;
  // Apply the dark classes to the theme marker immediately: the whole CSS
  // dark palette hangs off html:has(.theme-marker.theme-dark), so flipping
  // the class re-themes the page in the same frame instead of waiting for
  // the server rerun (which is what made the tabs flash light for seconds).
  const tryApply = () => {
    const marker = parent.document.querySelector(".theme-marker");
    if (!marker) return false;
    marker.classList.remove("theme-light");
    marker.classList.add("theme-dark");
    return true;
  };
  const tryClick = () => {
    // Still click the hidden button so the SERVER also learns the theme and
    // the rerun re-renders charts and markers in dark consistently.
    const btn = parent.document.querySelector(".st-key-theme_auto_dark button");
    if (!btn || !parent.document.querySelector(".form-controls-marker")) return false;
    parent.requestAnimationFrame(() => parent.requestAnimationFrame(() => btn.click()));
    return true;
  };
  tryApply();
  if (tryClick()) return;
  let tries = 0;
  const timer = setInterval(() => {
    tries += 1;
    if (tryClick() || tries > 100) clearInterval(timer);
  }, 150);
})();
</script>
"""

st.iframe(_THEME_SYNC_JS, width=1, height=1)


def _toggle_theme() -> None:
    new_theme = "dark" if st.session_state["theme"] == "light" else "light"
    st.session_state["theme"] = new_theme
    st.query_params["theme"] = new_theme


# Widget keys per cost model, used by the per-model "Reset to defaults"
# buttons: only the listed keys are restored to the paper baseline.
MODEL_WIDGET_KEYS = {
    "dna": [
        "dna_cost_base_year", "dna_synthesis_cost", "dna_sequencing_cost",
        "synthesis_decline", "sequencing_decline", "dna_durability",
    ],
    "amazon": [
        "amazon_base_year", "amazon_put_per_1000", "amazon_restore_per_1000",
        "amazon_retrieval_per_tb", "amazon_storage_per_tb_month", "amazon_decline",
    ],
    "azure": [
        "azure_base_year", "azure_write_per_1000", "azure_read_per_1000",
        "azure_retrieval_per_tb", "azure_storage_per_tb_month", "azure_decline",
    ],
    "tape": [
        "tape_base_year", "tape_durability", "tape_media_per_tb",
        "tape_hardware_per_tb", "tape_energy_per_tb_year", "tape_media_decline",
        "tape_hardware_decline", "tape_energy_decline",
    ],
    "custom": [
        "custom_name", "custom_base_year", "custom_write_tb", "custom_write_asset",
        "custom_storage_tb_year", "custom_retrieval_tb", "custom_retrieval_asset",
        "custom_decline", "custom_replacement",
    ],
}

# Keep the stable simulation keys separate from the editable Custom name.
# The order matches the cost editor's model selector.
TECHNOLOGY_CONTROLS = {
    "DNA": ("dna", "DNA", "Archival storage using DNA synthesis and sequencing."),
    "Amazon Deep Archive": ("amazon", "Amazon S3", "Amazon S3 Glacier Deep Archive."),
    "Azure Blob Archive": ("azure", "Azure Blob", "Microsoft Azure Blob Storage Archive tier."),
    "Tape On-premise": ("tape", "Tape", "On-premise tape storage with periodic media replacement."),
    "Custom storage": ("custom", "Custom", "User-defined storage cost model."),
}


SIDEBAR_WIDGET_KEYS = [
    "archive_value",
    "archive_unit",
    "asset_value",
    "asset_unit",
    "retrieval",
    "start_year_widget",
    "horizon",
    "tech_dna",
    "tech_amazon",
    "tech_azure",
    "tech_tape",
    "tech_custom",
    "discount",
    "projection_end",
    "log_scale",
]


PRESET_WIDGET_KEYS = [
    "archive_value",
    "archive_unit",
    "asset_value",
    "asset_unit",
    "retrieval",
    "horizon",
]


PRESET_BUTTON_NAMES = [name for name in PRESET_SCENARIOS if name != "Paper baseline"]


NUMBER_INPUT_FORMATS = {
    "archive_value": "%.10g",
    "asset_value": "%.10g",
    "retrieval": "%.4g",
    "dna_synthesis_cost": "%.10g",
    "dna_sequencing_cost": "%.10g",
    "amazon_put_per_1000": "%.6f",
    "amazon_restore_per_1000": "%.6f",
    "amazon_retrieval_per_tb": "%.6f",
    "amazon_storage_per_tb_month": "%.6f",
    "azure_write_per_1000": "%.6f",
    "azure_read_per_1000": "%.6f",
    "azure_retrieval_per_tb": "%.6f",
    "azure_storage_per_tb_month": "%.6f",
    "tape_media_per_tb": "%.6f",
    "tape_hardware_per_tb": "%.6f",
    "tape_energy_per_tb_year": "%.6f",
}


WIDGET_KEYS = [
    "archive_value",
    "archive_unit",
    "asset_value",
    "asset_unit",
    "retrieval",
    "start_year_widget",
    "horizon",
    "tech_dna",
    "tech_amazon",
    "tech_azure",
    "tech_tape",
    "tech_custom",
    "discount",
    "dna_cost_base_year",
    "dna_synthesis_cost",
    "dna_sequencing_cost",
    "synthesis_decline",
    "sequencing_decline",
    "amazon_base_year",
    "amazon_put_per_1000",
    "amazon_restore_per_1000",
    "amazon_retrieval_per_tb",
    "amazon_storage_per_tb_month",
    "amazon_decline",
    "azure_base_year",
    "azure_write_per_1000",
    "azure_read_per_1000",
    "azure_retrieval_per_tb",
    "azure_storage_per_tb_month",
    "azure_decline",
    "tape_base_year",
    "tape_media_per_tb",
    "tape_hardware_per_tb",
    "tape_energy_per_tb_year",
    "tape_media_decline",
    "tape_hardware_decline",
    "tape_energy_decline",
    "dna_durability",
    "tape_durability",
    "custom_name",
    "custom_base_year",
    "custom_write_tb",
    "custom_write_asset",
    "custom_storage_tb_year",
    "custom_retrieval_tb",
    "custom_retrieval_asset",
    "custom_decline",
    "custom_replacement",
    "projection_end",
    "log_scale",
]


# These display limits are narrower than the reusable model's limits.
# Validate shared links against the same bounds used to create the widgets.
WIDGET_NUMBER_LIMITS = {
    "archive_value": (0.001, None),
    "asset_value": (0.001, None),
    "discount": (0.0, 99.0),
    "dna_durability": (1, 10_000),
    "tape_durability": (1, 1_000),
    **{key: (0.0, 99.99) for key in (
        "synthesis_decline", "sequencing_decline", "amazon_decline", "azure_decline",
        "tape_media_decline", "tape_hardware_decline", "tape_energy_decline", "custom_decline",
    )},
}


def _default_projection_end(scenario: Scenario, query: dict[str, str]) -> int:
    try:
        final_year = int(query.get("projection_end", 2350))
    except (TypeError, ValueError, OverflowError):
        final_year = 2350
    return min(2500, max(scenario.start_year, final_year))


def _query_mapping() -> dict[str, str]:
    return {key: str(value) for key, value in st.query_params.items()}


def _initial_scenario() -> Scenario:
    try:
        scenario = Scenario.from_mapping(_query_mapping())
        widgets = _widget_state_from_scenario(scenario)
        for key, value in widgets.items():
            if isinstance(value, (int, float)) and not math.isfinite(value):
                raise ValueError(f"{key} is outside the display range")
        for key, (minimum, maximum) in WIDGET_NUMBER_LIMITS.items():
            if widgets[key] < minimum or maximum is not None and widgets[key] > maximum:
                raise ValueError(f"{key} is outside the display range")
        _cached_simulation(scenario)
        return scenario
    except (TypeError, ValueError, OverflowError):
        st.warning("The shared URL contained invalid values. The paper baseline has been loaded instead.")
        return Scenario()


def _display_units(scenario: Scenario) -> tuple[float, str, float, str]:
    if scenario.archive_size_tb >= 1_000_000:
        archive_value, archive_unit = scenario.archive_size_tb / 1_000_000, "EB"
    elif scenario.archive_size_tb >= 1_000:
        archive_value, archive_unit = scenario.archive_size_tb / 1_000, "PB"
    else:
        archive_value, archive_unit = scenario.archive_size_tb, "TB"
    if scenario.average_asset_size_mb >= 1000:
        asset_value, asset_unit = scenario.average_asset_size_mb / 1000, "GB"
    else:
        asset_value, asset_unit = scenario.average_asset_size_mb, "MB"
    return archive_value, archive_unit, asset_value, asset_unit


def _widget_state_from_scenario(
    scenario: Scenario, query: dict[str, str] | None = None
) -> dict[str, bool | float | int | str]:
    archive_value, archive_unit, asset_value, asset_unit = _display_units(scenario)
    query = query or {}
    return {
        "archive_value": archive_value,
        "archive_unit": archive_unit,
        "asset_value": asset_value,
        "asset_unit": asset_unit,
        "retrieval": scenario.annual_retrieval_percent,
        "start_year_widget": scenario.start_year,
        "horizon": scenario.horizon_years,
        **{
            f"tech_{model}": technology in scenario.technologies
            for technology, (model, _, _) in TECHNOLOGY_CONTROLS.items()
        },
        "discount": scenario.discount_rate_percent,
        "dna_cost_base_year": scenario.dna_cost_base_year,
        "dna_synthesis_cost": scenario.dna_synthesis_cost_per_mb,
        "dna_sequencing_cost": scenario.dna_sequencing_cost_per_mb,
        "synthesis_decline": scenario.synthesis_decline_percent,
        "sequencing_decline": scenario.sequencing_decline_percent,
        "amazon_base_year": scenario.amazon_price_base_year,
        "amazon_put_per_1000": scenario.amazon_put_usd_per_request * 1_000,
        "amazon_restore_per_1000": scenario.amazon_bulk_restore_usd_per_request * 1_000,
        "amazon_retrieval_per_tb": scenario.amazon_bulk_retrieval_usd_per_mb * 1_000_000,
        "amazon_storage_per_tb_month": scenario.amazon_storage_usd_per_mb_month * 1_000_000,
        "amazon_decline": scenario.amazon_decline_percent,
        "azure_base_year": scenario.azure_price_base_year,
        "azure_write_per_1000": scenario.azure_write_usd_per_request * 1_000,
        "azure_read_per_1000": scenario.azure_read_usd_per_request * 1_000,
        "azure_retrieval_per_tb": scenario.azure_retrieval_usd_per_mb * 1_000_000,
        "azure_storage_per_tb_month": scenario.azure_storage_usd_per_mb_month * 1_000_000,
        "azure_decline": scenario.azure_decline_percent,
        "tape_base_year": scenario.tape_price_base_year,
        "tape_media_per_tb": scenario.tape_media_usd_per_tb,
        "tape_hardware_per_tb": scenario.tape_hardware_usd_per_tb,
        "tape_energy_per_tb_year": scenario.tape_energy_usd_per_tb_year,
        "tape_media_decline": scenario.tape_media_decline_percent,
        "tape_hardware_decline": scenario.tape_hardware_decline_percent,
        "tape_energy_decline": scenario.tape_energy_decline_percent,
        "dna_durability": scenario.dna_durability_years,
        "tape_durability": scenario.tape_durability_years,
        "custom_name": scenario.custom_storage_name,
        "custom_base_year": scenario.custom_cost_base_year,
        "custom_write_tb": scenario.custom_write_cost_per_tb,
        "custom_write_asset": scenario.custom_write_cost_per_asset,
        "custom_storage_tb_year": scenario.custom_storage_cost_per_tb_year,
        "custom_retrieval_tb": scenario.custom_retrieval_cost_per_tb,
        "custom_retrieval_asset": scenario.custom_retrieval_cost_per_asset,
        "custom_decline": scenario.custom_decline_percent,
        "custom_replacement": scenario.custom_replacement_years,
        "projection_end": _default_projection_end(scenario, query),
        "log_scale": query.get("log_scale", "True").lower() == "true",
    }


def _snapshot_widgets() -> dict[str, bool | float | int | str]:
    widgets = {key: st.session_state[key] for key in WIDGET_KEYS}
    widgets["projection_end"] = max(widgets["start_year_widget"], widgets["projection_end"])
    return widgets


def _scenario_from_widgets(widgets: dict[str, bool | float | int | str]) -> Scenario:
    archive_multiplier = {"TB": 1, "PB": 1000, "EB": 1_000_000}[widgets["archive_unit"]]
    asset_multiplier = {"MB": 1, "GB": 1000}[widgets["asset_unit"]]
    technologies = tuple(
        technology
        for technology, (model, _, _) in TECHNOLOGY_CONTROLS.items()
        if widgets[f"tech_{model}"]
    )
    return Scenario(
        archive_size_tb=widgets["archive_value"] * archive_multiplier,
        average_asset_size_mb=widgets["asset_value"] * asset_multiplier,
        annual_retrieval_percent=widgets["retrieval"],
        start_year=int(widgets["start_year_widget"]),
        horizon_years=int(widgets["horizon"]),
        discount_rate_percent=widgets["discount"],
        dna_cost_base_year=int(widgets["dna_cost_base_year"]),
        dna_synthesis_cost_per_mb=widgets["dna_synthesis_cost"],
        dna_sequencing_cost_per_mb=widgets["dna_sequencing_cost"],
        synthesis_decline_percent=widgets["synthesis_decline"],
        sequencing_decline_percent=widgets["sequencing_decline"],
        amazon_price_base_year=int(widgets["amazon_base_year"]),
        amazon_put_usd_per_request=widgets["amazon_put_per_1000"] / 1_000,
        amazon_bulk_restore_usd_per_request=widgets["amazon_restore_per_1000"] / 1_000,
        amazon_bulk_retrieval_usd_per_mb=widgets["amazon_retrieval_per_tb"] / 1_000_000,
        amazon_storage_usd_per_mb_month=widgets["amazon_storage_per_tb_month"] / 1_000_000,
        amazon_decline_percent=widgets["amazon_decline"],
        azure_price_base_year=int(widgets["azure_base_year"]),
        azure_write_usd_per_request=widgets["azure_write_per_1000"] / 1_000,
        azure_read_usd_per_request=widgets["azure_read_per_1000"] / 1_000,
        azure_retrieval_usd_per_mb=widgets["azure_retrieval_per_tb"] / 1_000_000,
        azure_storage_usd_per_mb_month=widgets["azure_storage_per_tb_month"] / 1_000_000,
        azure_decline_percent=widgets["azure_decline"],
        tape_price_base_year=int(widgets["tape_base_year"]),
        tape_media_usd_per_tb=widgets["tape_media_per_tb"],
        tape_hardware_usd_per_tb=widgets["tape_hardware_per_tb"],
        tape_energy_usd_per_tb_year=widgets["tape_energy_per_tb_year"],
        tape_media_decline_percent=widgets["tape_media_decline"],
        tape_hardware_decline_percent=widgets["tape_hardware_decline"],
        tape_energy_decline_percent=widgets["tape_energy_decline"],
        dna_durability_years=int(widgets["dna_durability"]),
        tape_durability_years=int(widgets["tape_durability"]),
        custom_storage_name=widgets["custom_name"],
        custom_cost_base_year=int(widgets["custom_base_year"]),
        custom_write_cost_per_tb=widgets["custom_write_tb"],
        custom_write_cost_per_asset=widgets["custom_write_asset"],
        custom_storage_cost_per_tb_year=widgets["custom_storage_tb_year"],
        custom_retrieval_cost_per_tb=widgets["custom_retrieval_tb"],
        custom_retrieval_cost_per_asset=widgets["custom_retrieval_asset"],
        custom_decline_percent=widgets["custom_decline"],
        custom_replacement_years=int(widgets["custom_replacement"]),
        technologies=technologies,
    )


def _money(value: float) -> str:
    absolute = abs(value)
    if absolute >= 1e15:
        return f"${format_display_number(value)}"
    for threshold, suffix in ((1e12, "T"), (1e9, "B"), (1e6, "M"), (1e3, "K")):
        if absolute >= threshold:
            return f"${value / threshold:,.2f}{suffix}"
    if absolute >= 1:
        return f"${value:,.2f}"
    return f"${value:,.3g}"


def _money_in_words(value: float) -> str:
    for threshold, unit in ((1e12, "trillion"), (1e9, "billion"), (1e6, "million")):
        if abs(value) >= threshold:
            return f"USD {value / threshold:,.6g} {unit}"
    return f"USD {value:,.6g}"


# These small line icons share a 24 x 24 view box.
_ICONS = {
    "DNA": '<path d="M5 3c0 11 14 7 14 18M19 3C19 14 5 10 5 21M6 5h12M6 19h12M9 8h6M9 16h6"/>',
    "Amazon Deep Archive": '<path d="M6 18a4.5 4.5 0 0 1-.7-8.94 7 7 0 0 1 13.45 1.07A4 4 0 0 1 18 18Z"/>',
    "Azure Blob Archive": '<path d="m12 3 10 5-10 5L2 8zM2 12l10 5 10-5M2 16l10 5 10-5"/>',
    "Tape On-premise": '<rect x="2" y="5" width="20" height="14" rx="3"/><circle cx="8" cy="12" r="2.5"/><circle cx="16" cy="12" r="2.5"/><path d="M8 14.5h8"/>',
    "Custom storage": '<ellipse cx="12" cy="5.5" rx="8" ry="3"/><path d="M4 5.5v13c0 4 16 4 16 0v-13M4 12c0 4 16 4 16 0"/>',
    "settings": '<path d="M4 7h6m4 0h6M4 17h1m4 0h11"/><circle cx="12" cy="7" r="2.5"/><circle cx="7" cy="17" r="2.5"/>',
    "edit": '<path d="m15 5 4 4M4 20l5-1L21 7a2 2 0 0 0 0-3l-1-1a2 2 0 0 0-3 0L5 15z"/>',
    "external": '<path d="M6 18 18 6M7 6h11v11"/>',
    "close": '<path d="M6 6l12 12M6 18 18 6"/>',
    "check": '<path d="m5 12 4 4L19 6"/>',
}


def _icon(name: str) -> str:
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" aria-hidden="true" width="20" height="20" viewBox="0 0 24 24" fill="none" '
        'stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">'
        f'{_ICONS[name]}</svg>'
    )
    encoded = base64.b64encode(svg.encode("utf-8")).decode("ascii")
    return f'<span aria-hidden="true" class="line-icon" style="mask-image:url(data:image/svg+xml;base64,{encoded})"></span>'


_NOTICE_TITLES = {
    "impressum": ("Impressum", "Impressum"),
    "privacy": ("Privacy Policy", "Datenschutzerklärung"),
}


def _legal_notice(kind: str, *, standalone: bool = False) -> str:
    """Render the same notice in a local dialog or at its own shareable URL."""
    title_en, title_de = _NOTICE_TITLES[kind]
    lang = "de" if standalone and st.query_params.get("lang") == "de" else "en"
    tag = "article" if standalone else "dialog"
    languages = "".join(
        f'<a href="?notice={kind}&amp;lang={code}" hreflang="{code}" aria-label="{label}" '
        f'aria-current="{str(code == lang).lower()}">{code.upper()}</a>'
        for code, label in (("en", "English"), ("de", "Deutsch"))
    )
    close = "" if standalone else (
        f'<button type="button" class="legal-close" aria-label="Close">{_icon("close")}</button>'
    )
    # Keep one contact block for the legal notice and the GDPR controller.
    address = """
        <address class="legal-address">
            <strong>Dr. Alex El-Shaikh</strong><br/>
            Leipziger Straße 79a<br/>
            60487 Frankfurt am Main, <span lang="en">Germany</span><span lang="de">Deutschland</span><br/>
            <a href="mailto:alex@el-shaikh.com">alex@el-shaikh.com</a>
        </address>
    """
    body = _asset(f"{kind}.html").replace("{{address}}", address)
    return f"""
        <{tag} class="legal-notice" id="notice-{kind}" lang="{lang}" aria-labelledby="title-{kind}">
            <div class="legal-head">
                <h2 id="title-{kind}" tabindex="-1">
                    <span lang="en">{title_en}</span><span lang="de">{title_de}</span>
                </h2>
                <nav class="legal-language" aria-label="Language / Sprache">{languages}</nav>
                {close}
            </div>
            <div class="legal-body" tabindex="0">{body}</div>
        </{tag}>
    """


def _render_footer(version: str = "") -> None:
    note = (
        f'<p class="model-note">Model v{html.escape(version)} · Scenario estimates in USD. '
        'Future prices depend on the assumed decline rates.</p>' if version else ""
    )
    links = "".join(
        f'<a href="?notice={kind}" aria-haspopup="dialog" aria-controls="notice-{kind}" '
        f'rel="noreferrer">{titles[0]}</a>'
        for kind, titles in _NOTICE_TITLES.items()
    )
    st.html(f"""
        <footer class="site-footer">
            <div class="footer-credit">
                <a href="https://el-shaikh.com/" target="_blank" rel="noopener noreferrer">© {date.today().year} Dr. Alex El-Shaikh</a>
                <span>Research project</span>
            </div>
            <nav aria-label="Project and legal information">
                {links}
                <a href="https://github.com/alexelshaikh/Economic_DNA" target="_blank" rel="noopener noreferrer">GitHub {_icon("external")}</a>
            </nav>
            {note}
        </footer>
        {''.join(_legal_notice(kind) for kind in _NOTICE_TITLES)}
    """)


# Direct links must work without a valid scenario or a successful calculation.
notice = st.query_params.get("notice")
if notice in _NOTICE_TITLES:
    st.html(
        '<div class="legal-page"><a class="legal-back" href="?">← DNA Storage Cost Explorer</a>'
        + _legal_notice(notice, standalone=True) + '</div>'
    )
    st.stop()


def _relative_cost(cost: float, minimum: float, count: int) -> str:
    if count == 1:
        return "Only selection"
    if cost == minimum:
        return f'{_icon("check")} Lowest cost'
    if minimum == 0:
        return f"{_money(cost)} above lowest"
    ratio = cost / minimum
    rounded = float(f"{ratio:.3g}")
    if not math.isfinite(rounded) or rounded == 1:
        return f"{_money(cost - minimum)} above lowest"
    return f"{format_display_number(rounded)}× lowest"


def _edit_cost_button(model: str, name: str, *, icon_only: bool = False) -> str:
    label = f"Edit {html.escape(name)} unit costs"
    text = "" if icon_only else " Edit"
    return (
        f'<button type="button" class="edit-costs" data-model="{model}" '
        f'title="{label}" aria-label="{label}">{_icon("edit")}{text}</button>'
    )


def _modified_badge(*, hidden: bool = False) -> str:
    visibility = ' hidden="hidden"' if hidden else ""
    return (
        f'<span class="modified-badge" title="Cost assumptions differ from the paper baseline"{visibility}>'
        'Modified</span>'
    )


def _comparison_summary(
    scenario: Scenario, totals: pd.DataFrame, value_column: str, modified_models: set[str],
) -> None:
    """Rank the committed totals, including zero costs omitted by log axes."""
    archive, unit, _, _ = _display_units(scenario)
    count = len(totals)
    end = scenario.start_year + scenario.horizon_years - 1
    period = str(end) if end == scenario.start_year else f"{scenario.start_year}–{end}"
    basis = (
        f"Present value at {scenario.discount_rate_percent:g}%"
        if scenario.discount_rate_percent else "Undiscounted"
    )
    objects = "object" if scenario.number_of_assets == 1 else "objects"
    st.html(f"""
        <h1 class="phone-brand"><span class="brand-mark">{_icon("DNA")}</span>DNA Storage Cost Explorer</h1>
        <div class="summary-header">
            <div class="summary-title">
                <h2>Cost comparison</h2>
                <span class="pending-notice" role="status" aria-live="polite"></span>
            </div>
            <div class="scenario-details">
                <span><b class="archive-size">{archive:,.6g} {unit}</b> archive</span>
                <span>{scenario.number_of_assets:,.6g} {objects}</span>
                <span>{period}</span>
                <span>{scenario.annual_retrieval_percent:,.6g}% retrieved annually</span>
                <span>{basis} USD</span>
            </div>
        </div>
    """)
    ranked = totals.sort_values(value_column, kind="stable")
    minimum = float(ranked.iloc[0][value_column])
    cards = []
    for row in ranked.to_dict("records"):
        key = row["technology_key"]
        model = TECHNOLOGY_CONTROLS[key][0]
        name = row["technology"]
        badge = _modified_badge() if model in modified_models else ""
        cost = float(row[value_column])
        relative = _relative_cost(cost, minimum, count)
        cheapest = " lowest" if count > 1 and cost == minimum else ""
        cards.append(
            f'<li class="cost-card{cheapest}" style="--tech:{technology_color(key, theme)}">'
            f'<div class="cost-heading"><div class="technology"><span>{_icon(key)}</span>{html.escape(name)}</div></div>'
            f'{_edit_cost_button(model, name, icon_only=True)}'
            f'<strong title="USD {cost:,.12g}">{_money(cost)}</strong>'
            f'<div class="cost-details"><div class="relative-cost">{relative}</div>{badge}</div></li>'
        )
    st.html(
        f'<ol aria-label="Lifecycle costs, lowest first" class="cost-ranking" '
        f'style="--count:{count}">{"".join(cards)}</ol>'
    )


def _section_intro(title: str, description: str) -> None:
    st.markdown(
        f'<div class="tab-intro"><h2>{title}</h2><p>{description}</p></div>',
        unsafe_allow_html=True,
    )


def _themed_table(columns: list[str], rows: list[list[str]]) -> None:
    header = "".join(f"<th>{html.escape(column)}</th>" for column in columns)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(cell))}</td>" for cell in row) + "</tr>"
        for row in rows
    )
    st.markdown(
        f'<div class="contract-card"><table class="contract-table">'
        f"<thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>",
        unsafe_allow_html=True,
    )


# One source for chart filenames and the delegated browser export handler.
CHART_FILES = {
    "lifecycle": "dna-storage-lifecycle",
    "breakdown": "dna-storage-cost-components",
    "projection": "dna-storage-start-year-outlook",
    "dna_synthesis": "dna-synthesis-cost-trajectory",
    "dna_sequencing": "dna-sequencing-cost-trajectory",
    "viability": "dna-cost-advantage",
    "breakeven": "dna-synthesis-breakeven",
    "sensitivity": "dna-cost-sensitivity",
}


def _chart_downloads(key: str, csv_data: pd.DataFrame) -> None:
    filename_base = CHART_FILES[key]
    columns = st.columns(3)
    columns[0].download_button(
        "CSV",
        lambda: csv_data.to_csv(index=False).encode("utf-8"),
        f"{filename_base}.csv",
        "text/csv",
        key=f"download_{key}_csv",
        icon=":material/download:",
        width="stretch",
        help="Download the data shown in this graph.",
        on_click="ignore",
    )
    columns[1].button(
        "PNG",
        key=f"download_{key}_png",
        icon=":material/download:",
        width="stretch",
        help="Download this graph as a high-resolution PNG image.",
    )
    columns[2].button(
        "SVG",
        key=f"download_{key}_svg",
        icon=":material/download:",
        width="stretch",
        help="Download this graph as an editable vector image.",
    )


def _plot_config(filename: str) -> dict:
    return {
        "displaylogo": False,
        "toImageButtonOptions": {"format": "png", "filename": filename, "scale": 2},
    }


def _render_chart(figure, *, key: str) -> None:
    # The page headings label these charts. Keep their titles in image exports.
    if key in {"lifecycle", "breakdown", "projection", "viability"}:
        figure.update_layout(margin_t=36)
    st.plotly_chart(
        figure,
        key=f"chart_{key}",
        width="stretch",
        theme=None,
        config=_plot_config(CHART_FILES[key]),
    )


@st.cache_data(show_spinner=False, max_entries=8, ttl=600)
def _cached_simulation(scenario: Scenario):
    return simulate_scenario(scenario)


@st.cache_data(show_spinner=False, max_entries=8, ttl=600)
def _cached_projection(scenario: Scenario, final_year: int) -> pd.DataFrame:
    return simulate_start_years(scenario, final_year)


@st.cache_data(show_spinner=False, max_entries=32, ttl=600)
def _cached_dna_costs(scenario: Scenario, final_year: int) -> pd.DataFrame:
    return simulate_dna_unit_costs(scenario, final_year)


@st.cache_data(show_spinner=False, max_entries=32, ttl=600)
def _cached_uncertainty_band(scenario: Scenario, use_present_value: bool) -> pd.DataFrame:
    return simulate_dna_uncertainty_band(scenario, use_present_value)


@st.cache_data(show_spinner=False, max_entries=32, ttl=600)
def _cached_sensitivity(scenario: Scenario, use_present_value: bool) -> pd.DataFrame:
    return dna_cost_sensitivity(scenario, use_present_value)


@st.cache_data(show_spinner=False, max_entries=16, ttl=600)
def _cached_viability(scenario: Scenario, field: str, comparison: str, use_present_value: bool, focus: bool, x_range=None):
    return dna_cost_advantage(scenario, field, comparison, use_present_value, focus=focus, x_range=x_range)


@st.cache_data(show_spinner=False, max_entries=32, ttl=600)
def _cached_breakeven(scenario: Scenario, use_present_value: bool) -> pd.DataFrame:
    return find_breakeven_synthesis_cost(scenario, use_present_value)


@st.cache_data(show_spinner=False, max_entries=1)
def _cached_synthesis_history(base_year: int) -> pd.DataFrame:
    return synthesis_historical_trend(2000, base_year)


@st.cache_data(show_spinner=False, max_entries=1)
def _cached_observed_sequencing_costs() -> pd.DataFrame:
    return load_observed_sequencing_costs(logical_mb=True)


# Only read the shared scenario on the first run. Parsing our own URL on
# every submission would also deserialize the previous simulation.
if "widget_defaults" not in st.session_state:
    st.session_state["widget_defaults"] = _widget_state_from_scenario(_initial_scenario(), _query_mapping())
widget_defaults = st.session_state["widget_defaults"]
baseline_widgets = _widget_state_from_scenario(Scenario())


def _reset_widget_keys(widget_keys: list[str]) -> None:
    for widget_key in widget_keys:
        st.session_state[widget_key] = baseline_widgets[widget_key]


def _apply_preset(preset_name: str) -> None:
    # Presets set workload fields; the form submits other pending edits too.
    preset_widgets = _widget_state_from_scenario(PRESET_SCENARIOS[preset_name], _query_mapping())
    for widget_key in PRESET_WIDGET_KEYS:
        value = preset_widgets[widget_key]
        st.session_state[widget_key] = value


def _preset_button_label(preset_name: str) -> str:
    scenario = PRESET_SCENARIOS[preset_name]
    archive_value, archive_unit, asset_value, asset_unit = _display_units(scenario)
    archive = f"{archive_value:g} {archive_unit}"
    asset = f"{asset_value:g} {asset_unit}/asset"
    retrieval = f"{scenario.annual_retrieval_percent:g}%/yr"
    retention = f"{scenario.horizon_years:g} yrs"
    return f"{preset_name}\n{archive} | {asset} | {retrieval} | {retention}"


def _displayed_values(values: dict) -> dict:
    """Match the precision of the browser's number inputs."""
    return {
        key: float(NUMBER_INPUT_FORMATS.get(key, "%.2f") % value) if isinstance(value, float) else value
        for key, value in values.items()
    }


def _bind_form_controls(committed: dict, *, close_editors: bool) -> None:
    # Keep Python callbacks as a fallback; the browser normally applies these
    # input-only actions to the existing form without submitting it.
    actions = {
        "global_reset": {"values": baseline_widgets},
        "sidebar_reset": {"values": {key: baseline_widgets[key] for key in SIDEBAR_WIDGET_KEYS}},
    }
    for model, keys in MODEL_WIDGET_KEYS.items():
        actions[f"reset_{model}"] = {"values": {key: baseline_widgets[key] for key in keys}}
    for index, name in enumerate(PRESET_SCENARIOS):
        if name in PRESET_BUTTON_NAMES:
            values = _widget_state_from_scenario(PRESET_SCENARIOS[name])
            actions[f"preset_{index}"] = {"values": {key: values[key] for key in PRESET_WIDGET_KEYS}}
    for key in ("dna_synthesis_cost", "dna_sequencing_cost"):
        for suffix, factor in (("div10", 0.1), ("mul10", 10)):
            actions[f"{key}_{suffix}"] = {"scale": key, "factor": factor}
    exports = {key: {"chartKey": f"chart_{key}", "filename": name} for key, name in CHART_FILES.items()}
    config = json.dumps({
        "committed": committed, "displayed": _displayed_values(committed),
        "defaultDisplayed": _displayed_values(baseline_widgets),
        "models": [model for model, _, _ in TECHNOLOGY_CONTROLS.values()],
        "actions": actions, "exports": exports,
        "closeEditors": close_editors, "submission": st.session_state.get("submission", 0),
    })
    script = _asset("form_controls.js")
    # Escape user-entered names before embedding JSON, so they remain data,
    # never executable HTML. Native st.html keeps handlers in the page realm.
    config = config.replace("<", r"\u003c")
    st.html(
        f'<span class="form-controls-marker" hidden></span>'
        f"<script>(() => {{ const config = {config};\n{script}\n }})();</script>",
        unsafe_allow_javascript=True,
    )


def _scenario_number_input(label: str, *, key: str, **kwargs) -> int | float:
    if key in NUMBER_INPUT_FORMATS:
        kwargs.setdefault("format", NUMBER_INPUT_FORMATS[key])
    if key in WIDGET_NUMBER_LIMITS:
        kwargs["min_value"], kwargs["max_value"] = WIDGET_NUMBER_LIMITS[key]
    return st.number_input(label, key=key, value=widget_defaults[key], **kwargs)


# Price and workload changes stay local until a Calculate button submits.
st.session_state.setdefault("committed_widgets", dict(widget_defaults))

with st.container(key="topbar", horizontal=True, vertical_alignment="center"):
    st.html(f'<span class="brand-mark">{_icon("DNA")}</span>')
    st.title("DNA Storage Cost Explorer", anchor=False)
    st.html(
        '<a class="preprint" href="https://doi.org/10.48550/arXiv.2608.26342" '
        f'target="_blank" rel="noopener noreferrer">Preprint {_icon("external")}</a>'
        '<span class="copy-status" role="status"></span>'
    )
    st.button("Copy link", key="copy_scenario_link", icon=":material/link:",
              help="Copy a link to the last calculated scenario")
    with _scenario_container("theme-toggle-anchor"):
        st.form_submit_button(
            label=None,
            icon=":material/dark_mode:" if theme == "light" else ":material/light_mode:",
            key="theme_toggle",
            help="Switch to dark mode" if theme == "light" else "Switch to light mode",
            on_click=_toggle_theme,
        )
    with _scenario_container("global-reset-btn"):
        st.form_submit_button(
            "Reset all", key="global_reset", icon=":material/restart_alt:",
            help="Restore all fields to the paper baseline, including prices",
            on_click=_reset_widget_keys, args=(WIDGET_KEYS,),
        )
    with _scenario_container("calculate-anchor"):
        calculate_header = st.form_submit_button(
            "Calculate", icon=":material/calculate:", key="calculate_header", type="primary",
        )

with st.sidebar:
    with st.form("scenario_form", border=False, enter_to_submit=False):
        with st.container(key="sidebar-heading", horizontal=True, vertical_alignment="center"):
            st.html(f'<div class="sidebar-title">{_icon("settings")} Scenario inputs</div>')
            st.form_submit_button(
                "Reset", key="sidebar_reset", on_click=_reset_widget_keys,
                args=(SIDEBAR_WIDGET_KEYS,), icon=":material/restart_alt:",
                help="Restore the workload, technologies and display options. Keep edited prices.",
            )
        with st.expander("Example scenarios", expanded=False):
            with st.container(key="sidebar-presets"):
                for index, preset_name in enumerate(PRESET_SCENARIOS):
                    if preset_name not in PRESET_BUTTON_NAMES:
                        continue
                    st.form_submit_button(
                        _preset_button_label(preset_name),
                        key=f"preset_{index}",
                        on_click=_apply_preset,
                        args=(preset_name,),
                        width="stretch",
                    )
        st.html('<h3 class="sidebar-section">Workload</h3>')
        col_a, col_b = st.columns([1.25, 1])
        with col_a:
            archive_input = _scenario_number_input(
                "Archive size",
                key="archive_value",
                help="Total logical data stored in the collection, before DNA coding, redundancy, or provider replication.",
            )
        with col_b:
            archive_unit_input = st.radio(
                "Unit", ["TB", "PB", "EB"], key="archive_unit", horizontal=True,
                index=["TB", "PB", "EB"].index(widget_defaults["archive_unit"]),
                help="Decimal capacity unit: 1 PB = 1,000 TB and 1 EB = 1,000,000 TB.",
            )

        col_a, col_b = st.columns([1.25, 1])
        with col_a:
            asset_input = _scenario_number_input(
                "Average asset size",
                key="asset_value",
                help="Average data object size. It determines object count.",
            )
        with col_b:
            asset_unit_input = st.radio(
                "Unit ", ["MB", "GB"], key="asset_unit", horizontal=True,
                index=["MB", "GB"].index(widget_defaults["asset_unit"]),
                help="Unit used for the average size of one asset.",
            )

        time_col_a, time_col_b = st.columns(2)
        with time_col_a:
            start_year = _scenario_number_input(
                "Start year", min_value=2025, max_value=2500,
                key="start_year_widget", help="Calendar year in which the archive is first written.",
            )
        with time_col_b:
            horizon = _scenario_number_input(
                "Retention (years)", min_value=1, max_value=10_000,
                key="horizon",
                help="Number of charged storage years, including the start year.",
            )

        finance_col_a, finance_col_b = st.columns(2)
        with finance_col_a:
            retrieval = _scenario_number_input(
                "Annual retrieval (%)", min_value=0.0, max_value=10_000.0,
                step=0.25, key="retrieval", format=NUMBER_INPUT_FORMATS["retrieval"],
                help="Expected share of the logical archive retrieved each year. 1% means reading 10 TB per year from a 1 PB archive.",
            )
        with finance_col_b:
            discount = _scenario_number_input(
                "Discount rate (%)",
                step=0.25, key="discount",
                help=(
                    "Annual real discount rate for present-value results. "
                    "Use 0% to count every future dollar at face value. "
                    "Use a higher rate, such as 2-5%, if future costs should count less "
                    "than costs paid near the start year."
                ),
            )

        st.html('<h3 class="sidebar-section">Technologies <span>Unit costs</span></h3>')
        with st.container(key="technology-list"):
            for model, label, help_text in TECHNOLOGY_CONTROLS.values():
                with st.container(key=f"technology-{model}", horizontal=True, vertical_alignment="center"):
                    key = f"tech_{model}"
                    st.checkbox(label, key=key, value=widget_defaults[key], help=help_text)
                    st.html(
                        f'<div class="technology-actions">{_modified_badge(hidden=True)}'
                        f'{_edit_cost_button(model, label)}</div>',
                        width="content",
                    )

        st.html('<h3 class="sidebar-section">Display</h3>')
        chart_col_a, chart_col_b = st.columns([1.4, 1])
        with chart_col_a:
            if st.session_state.get("projection_end", widget_defaults["projection_end"]) < start_year:
                st.session_state["projection_end"] = start_year
            projection_end = _scenario_number_input(
                "Outlook end year", min_value=2025, max_value=2500,
                key="projection_end",
                help="Final archive start year included in the start-year outlook chart.",
            )
        with chart_col_b:
            st.html('<div class="log-scale-label">Log scale</div>')
            log_scale = st.toggle(
                label="Log scale",
                label_visibility="collapsed",
                key="log_scale",
                value=widget_defaults["log_scale"],
                help="Recommended when technologies differ by several orders of magnitude.",
            )


        with st.container(key="scenario-action-rail"):
            calculate_scenario = st.form_submit_button(
                "Calculate", type="primary", key="calculate_scenario", width="stretch",
            )


def _render_model_reset(model_key: str) -> None:
    with st.container(key=f"model-reset-{model_key}"):
        st.form_submit_button(
            "Reset to defaults",
            key=f"reset_{model_key}",
            on_click=_reset_widget_keys,
            args=(MODEL_WIDGET_KEYS[model_key],),
            icon=":material/refresh:",
        )


def _scale_widget_value(widget_key: str, factor: float) -> None:
    # Same before-the-next-rerun timing as _reset_widget_keys: safe to write
    # even though this is a form widget.
    st.session_state[widget_key] = st.session_state[widget_key] * factor


def _render_order_of_magnitude_steppers(widget_key: str) -> None:
    """A cost spanning many orders of magnitude (DNA synthesis cost runs from
    a fraction of a cent to tens of thousands of dollars per MB) is tedious
    to explore by typing digits one at a time. These buttons jump by a full
    decade in either direction."""
    with st.container(key=f"steppers-{widget_key}"):
        step_columns = st.columns(2)
        step_columns[0].form_submit_button(
            "÷10",
            key=f"{widget_key}_div10",
            on_click=_scale_widget_value,
            args=(widget_key, 0.1),
            width="stretch",
        )
        step_columns[1].form_submit_button(
            "×10",
            key=f"{widget_key}_mul10",
            on_click=_scale_widget_value,
            args=(widget_key, 10.0),
            width="stretch",
        )


# The radio and price fields share the form. Switching between models
# changes only CSS visibility, preserving unsubmitted edits and chart state.
with _scenario_container("cost-panel"):
    st.html(
        '<div class="cost-panel-header"><h2>Unit costs</h2>'
        f'<button type="button" class="close-costs" aria-label="Close unit costs">{_icon("close")}</button></div>'
    )
    with st.container(key="cost-rail"):
        st.radio(
            "Cost model", options=["✕", "DNA", "Amazon", "Azure", "Tape", "Custom"],
            key="cost_model_radio", horizontal=True, label_visibility="collapsed",
        )
    st.html(
        '<div class="cost-title-dna">DNA storage</div>'
        '<div class="cost-title-amazon">Amazon S3 Glacier Deep Archive</div>'
        '<div class="cost-title-azure">Azure Blob Archive</div>'
        '<div class="cost-title-tape">On-premise tape</div>'
        '<div class="cost-title-custom">Custom storage</div>'
    )
    st.checkbox(
        "Show advanced cost assumptions", key="show_advanced",
        help="Edit price base years, media lifetimes and replacement intervals.",
    )

    with st.container(key="cost_model_dna"):
        _render_model_reset("dna")
        with st.container(key="advanced-dna_cost_base_year"):
            dna_cost_base_year = _scenario_number_input(
                "DNA cost base year", min_value=2000, max_value=2500,
                key="dna_cost_base_year",
                help="Year to which the editable synthesis and sequencing unit costs apply.",
            )
        dna_synthesis_cost = _scenario_number_input(
            "Synthesis cost (USD/MB)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["dna_synthesis_cost"], key="dna_synthesis_cost",
            help="Cost in the DNA cost base year to synthesize enough bases for 1 MB of logical data, before redundancy and indexing overhead. "
            "Shown in significant-figure notation (e.g. 1e-07) so very small values stay visible instead of displaying as 0.",
        )
        _render_order_of_magnitude_steppers("dna_synthesis_cost")
        dna_sequencing_cost = _scenario_number_input(
            "Sequencing cost (USD/MB)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["dna_sequencing_cost"], key="dna_sequencing_cost",
            help="Cost in the DNA cost base year to sequence 1 MB of retrieved logical data. "
            "Shown in significant-figure notation (e.g. 1e-07) so very small values stay visible instead of displaying as 0.",
        )
        _render_order_of_magnitude_steppers("dna_sequencing_cost")
        synthesis_decline = _scenario_number_input(
            "Synthesis annual decline (%)",
            key="synthesis_decline",
            help="Percentage by which synthesis cost is assumed to fall each calendar year.",
        )
        sequencing_decline = _scenario_number_input(
            "Sequencing annual decline (%)",
            key="sequencing_decline",
            help="Percentage by which sequencing cost is assumed to fall each calendar year.",
        )
        with st.container(key="advanced-dna_durability"):
            dna_durability = _scenario_number_input(
                "DNA durability (years)",
                key="dna_durability",
                help="Years before the archive must be synthesized again. No replacement occurs at the exact end of the horizon.",
            )

    with st.container(key="cost_model_amazon"):
        _render_model_reset("amazon")
        with st.container(key="advanced-amazon_reference"):
            st.caption("Price reference")
            amazon_base_year = _scenario_number_input(
                "Amazon price base year", min_value=2000, max_value=2500,
                key="amazon_base_year",
                help="Calendar year to which all Amazon prices below apply.",
            )
        amazon_decline = _scenario_number_input(
            "Amazon annual price decline (%)",
            key="amazon_decline",
            help="Annual reduction applied to Amazon request, retrieval, and storage prices.",
        )
        st.caption("Base-year prices")
        amazon_put_per_1000 = _scenario_number_input(
            "Write requests (USD/1,000)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["amazon_put_per_1000"],
            key="amazon_put_per_1000",
            help="Charge for 1,000 requests when the archive is initially written.",
        )
        amazon_restore_per_1000 = _scenario_number_input(
            "Bulk restore requests (USD/1,000)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["amazon_restore_per_1000"],
            key="amazon_restore_per_1000",
            help="Charge for 1,000 bulk restore-job requests. Asset size determines the request count.",
        )
        amazon_retrieval_per_tb = _scenario_number_input(
            "Bulk data retrieval (USD/TB)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["amazon_retrieval_per_tb"],
            key="amazon_retrieval_per_tb",
            help="Capacity charge for retrieving one TB of archived data.",
        )
        amazon_storage_per_tb_month = _scenario_number_input(
            "Storage (USD/TB/month)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["amazon_storage_per_tb_month"],
            key="amazon_storage_per_tb_month",
            help="Recurring monthly charge to retain one TB in Deep Archive.",
        )

    with st.container(key="cost_model_azure"):
        _render_model_reset("azure")
        with st.container(key="advanced-azure_reference"):
            st.caption("Price reference")
            azure_base_year = _scenario_number_input(
                "Azure price base year", min_value=2000, max_value=2500,
                key="azure_base_year",
                help="Calendar year to which all Azure prices below apply.",
            )
        azure_decline = _scenario_number_input(
            "Azure annual price decline (%)",
            key="azure_decline",
            help="Annual reduction applied to Azure request, retrieval, and storage prices.",
        )
        st.caption("Base-year prices")
        azure_write_per_1000 = _scenario_number_input(
            "Write requests (USD/1,000)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["azure_write_per_1000"],
            key="azure_write_per_1000",
            help="Charge for 1,000 requests when the archive is initially written.",
        )
        azure_read_per_1000 = _scenario_number_input(
            "Read requests (USD/1,000)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["azure_read_per_1000"],
            key="azure_read_per_1000",
            help="Charge for 1,000 retrieval requests. Asset size determines the request count.",
        )
        azure_retrieval_per_tb = _scenario_number_input(
            "Data retrieval (USD/TB)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["azure_retrieval_per_tb"],
            key="azure_retrieval_per_tb",
            help="Capacity charge for retrieving one TB from the Archive tier.",
        )
        azure_storage_per_tb_month = _scenario_number_input(
            "Storage (USD/TB/month)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["azure_storage_per_tb_month"],
            key="azure_storage_per_tb_month",
            help="Recurring monthly charge to retain one TB in the Archive tier.",
        )

    with st.container(key="cost_model_tape"):
        _render_model_reset("tape")
        with st.container(key="advanced-tape_reference"):
            st.caption("Price reference")
            tape_base_year = _scenario_number_input(
                "Tape price base year", min_value=2000, max_value=2500,
                key="tape_base_year",
                help="Calendar year to which the tape media, hardware, and energy prices apply.",
            )
            tape_durability = _scenario_number_input(
                "Tape durability (years)",
                key="tape_durability",
                help="Years between complete tape media replacement writes.",
            )
        st.caption("Base-year prices")
        st.caption(
            "Tape cartridge and hardware values are added together. If your hardware estimate already "
            "includes cartridges/media, set tape cartridges to 0 to avoid double counting."
        )
        tape_media_per_tb = _scenario_number_input(
            "Tape cartridges (USD/TB per write)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["tape_media_per_tb"],
            key="tape_media_per_tb",
            help=(
                "Physical tape cartridge/media cost for one TB. The model charges it on the initial "
                "archive write and on each replacement write. Set this to 0 if the hardware value "
                "already includes cartridges."
            ),
        )
        tape_hardware_per_tb = _scenario_number_input(
            "Tape library/drives (USD/TB amortized)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["tape_hardware_per_tb"],
            key="tape_hardware_per_tb",
            help=(
                "Tape library, drive, robotics, and supporting hardware cost allocated per TB. The "
                "model spreads this over the selected tape durability period as annual maintenance."
            ),
        )
        tape_energy_per_tb_year = _scenario_number_input(
            "Energy (USD/TB/year)", min_value=0.0,
            format=NUMBER_INPUT_FORMATS["tape_energy_per_tb_year"],
            key="tape_energy_per_tb_year",
            help="Annual energy cost to retain one TB in the tape system.",
        )
        st.caption("Annual price declines")
        tape_media_decline = _scenario_number_input(
            "Tape cartridge decline (%)",
            key="tape_media_decline",
            help="Annual reduction applied to tape cartridge/media purchase prices.",
        )
        tape_hardware_decline = _scenario_number_input(
            "Tape library/drives decline (%)",
            key="tape_hardware_decline",
            help="Annual reduction applied to amortized tape library, drive, and robotics costs.",
        )
        tape_energy_decline = _scenario_number_input(
            "Tape energy decline (%)",
            key="tape_energy_decline",
            help="Annual reduction applied to tape energy costs.",
        )

    with st.container(key="cost_model_custom"):
        _render_model_reset("custom")
        custom_name = st.text_input(
            "Display name", key="custom_name",
            value=widget_defaults["custom_name"],
            help="Name used for the custom technology in charts, tables, and downloads.",
        )
        st.caption("Calculating puts this name and your prices in the URL. Avoid personal or confidential details.")
        with st.container(key="advanced-custom_base_year"):
            custom_base_year = _scenario_number_input(
                "Price base year", min_value=2000, max_value=2500,
                key="custom_base_year", help="Year to which all custom prices apply.",
            )
        custom_write_tb = _scenario_number_input(
            "Initial write cost (USD/TB)", min_value=0.0,
            key="custom_write_tb", help="Capacity-based charge to write or replace one TB.",
        )
        custom_write_asset = _scenario_number_input(
            "Write request cost (USD/asset)", min_value=0.0,
            key="custom_write_asset",
            help="Per-file or per-object charge applied when the archive is written or replaced.",
        )
        custom_storage_tb_year = _scenario_number_input(
            "Annual storage cost (USD/TB)", min_value=0.0,
            key="custom_storage_tb_year",
            help="Recurring cost to retain one TB for one year.",
        )
        custom_retrieval_tb = _scenario_number_input(
            "Retrieval cost (USD/TB)", min_value=0.0,
            key="custom_retrieval_tb",
            help="Capacity-based charge for each TB retrieved.",
        )
        custom_retrieval_asset = _scenario_number_input(
            "Retrieval request cost (USD/asset)", min_value=0.0,
            key="custom_retrieval_asset",
            help="Per-file or per-object charge for the expected assets retrieved each year.",
        )
        custom_decline = _scenario_number_input(
            "Annual price decline (%)",
            key="custom_decline",
            help="Annual percentage reduction applied to every custom price.",
        )
        with st.container(key="advanced-custom_replacement"):
            custom_replacement = _scenario_number_input(
                "Replacement interval (years)", min_value=0, max_value=10_000,
                key="custom_replacement",
                help="Years between complete rewrites. Use 0 for a service with no replacement writes.",
            )

    calculate_panel = st.form_submit_button(
        "Calculate",
        key="calculate_panel",
        type="primary",
        width="stretch",
    )

# Theme detection must wait until all form widgets exist. Submitting the form
# also preserves edits made while a slow first page load is still finishing.
with _scenario_container("theme-auto-anchor"):
    st.form_submit_button(
        label=None,
        key="theme_auto_dark",
        on_click=_apply_system_dark,
        icon=":material/dark_mode:",
    )

submitted = calculate_header or calculate_scenario or calculate_panel

submitted_result = None
if submitted:
    # Each submission needs a fresh client effect even when both the inputs
    # and result match the previous one (Streamlit reuses identical HTML).
    st.session_state["submission"] = st.session_state.get("submission", 0) + 1
    try:
        submitted_widgets = _snapshot_widgets()
        candidate = _scenario_from_widgets(submitted_widgets)
        submitted_result = _cached_simulation(candidate)
    except (KeyError, ValueError) as error:
        message = str(error).rstrip(".").replace("average_asset_size_mb", "Average asset size")
        message = message.replace("archive_size_tb", "Archive size in TB").replace("custom_storage_name", "Display name")
        # On phones the sidebar closes on any click outside it. Keep the
        # warning inside that sheet so dismissing it leaves the form open.
        error_host = st.sidebar if calculate_scenario else st
        with error_host.container(key="scenario-error"):
            st.error(f"{message[0].upper()}{message[1:]}. Showing the last calculation.")
            st.html(f'<button class="dismiss-error" type="button" aria-label="Dismiss error">{_icon("close")}</button>')
    else:
        st.session_state["committed_widgets"] = submitted_widgets
        params = candidate.to_query_params()
        params.update(
            {
                "projection_end": str(int(submitted_widgets["projection_end"])),
                "log_scale": str(bool(submitted_widgets["log_scale"])),
                "theme": theme,
            }
        )
        st.query_params.from_dict(params)

committed_widgets = st.session_state["committed_widgets"]
_bind_form_controls(committed_widgets, close_editors=submitted_result is not None)

# All graphs render from the last calculated inputs; widget edits live inside
# the form and do not rerun the script, so the graphs only change when a
# Calculate submit commits a new snapshot.
try:
    scenario = _scenario_from_widgets(committed_widgets)
except ValueError as error:
    st.error(str(error))
    _render_footer()
    st.stop()
if not scenario.technologies:
    st.error("Select at least one storage technology.")
    _render_footer()
    st.stop()
projection_end = int(committed_widgets["projection_end"])
log_scale = bool(committed_widgets["log_scale"])

result = submitted_result if submitted_result is not None else _cached_simulation(scenario)
dna_curve_end = max(
    scenario.dna_cost_base_year,
    min(2500, scenario.start_year + scenario.horizon_years - 1),
)
use_present_value = scenario.discount_rate_percent > 0
value_column = "present_value_usd" if use_present_value else "total_cost_usd"
chart_palette = palette_for(theme)

# Sidebar badges follow live form edits. Cards describe the last calculation.
modified_models = {
    model for model, keys in MODEL_WIDGET_KEYS.items()
    if any(committed_widgets[key] != baseline_widgets[key] for key in keys)
}
_comparison_summary(scenario, result.totals, value_column, modified_models)


def _remember_chart_option(key: str) -> None:
    st.session_state[f"saved_{key}"] = st.session_state[key]


def _render_analysis() -> None:
    overview_tab, outlook_tab, dna_cost_tab, sensitivity_tab, assumptions_tab, about_tab = st.tabs(
        ["Lifecycle", "Start-year outlook", "DNA unit costs", "Sensitivity", "Assumptions", "About"],
        key="analysis_tabs", on_change="ignore",
    )

    @st.fragment
    def render_lifecycle():
        with st.container():
            scale = "logarithmic" if log_scale else "linear"
            _section_intro(
                "Cumulative lifecycle cost",
                f"Writing, retrieval, storage and media replacement on a {scale} scale.",
            )
            show_uncertainty = (
                "DNA" in scenario.technologies
                and st.checkbox(
                    "DNA uncertainty band",
                    key="show_uncertainty_band",
                    value=st.session_state.get("saved_show_uncertainty_band", False),
                    on_change=_remember_chart_option,
                    args=("show_uncertainty_band",),
                    help="Shades the P10-P90 range from sampling the synthesis and sequencing "
                    "decline rates +/-30% around your chosen values, everything else held fixed.",
                )
            )
            dna_uncertainty = None
            if show_uncertainty:
                try:
                    dna_uncertainty = _cached_uncertainty_band(scenario, use_present_value)
                except ValueError as error:
                    st.warning(f"Uncertainty band unavailable: {error}")
            lifecycle_crossovers = find_lifecycle_crossovers(result, use_present_value)
            lifecycle_figure = lifecycle_chart(
                result,
                use_present_value,
                log_scale,
                theme=theme,
                dna_uncertainty=dna_uncertainty,
                crossovers=lifecycle_crossovers,
            )
            _render_chart(lifecycle_figure, key="lifecycle")
            if log_scale and (result.totals[value_column] == 0).any():
                st.caption("A log scale cannot show zero costs. Switch off Log scale in Inputs to see them.")
            _chart_downloads("lifecycle", result.yearly)

    @st.fragment
    def render_breakdown():
        with st.container():
            st.markdown(
                """
                <div class="chart-divider">
                    <h3>Cost composition</h3>
                    <p>Undiscounted write and replacement, retrieval, and recurring storage or operating costs.</p>
                </div>
                """,
                unsafe_allow_html=True,
            )
            breakdown_figure = breakdown_chart(result, log_scale, theme=theme)
            _render_chart(breakdown_figure, key="breakdown")
            breakdown_columns = ["technology", *[component for component in (
                "write_cost_usd", "read_cost_usd", "maintenance_cost_usd", "total_cost_usd"
            )]]
            _chart_downloads("breakdown", result.totals[breakdown_columns])

    @st.fragment
    def render_outlook():
        with st.container():
            projection = _cached_projection(scenario, projection_end)
            _section_intro(
                "Start-year sensitivity",
                "How much would the same archive cost if you started in a different year? "
                "Each point includes the full retention period.",
            )
            crossovers = find_crossover_years(projection)
            projection_figure = projection_chart(
                projection, use_present_value, log_scale, theme=theme, crossovers=crossovers,
            )
            _render_chart(projection_figure, key="projection")
            _chart_downloads("projection", projection)
            st.markdown(
                """
                <div class="chart-divider">
                    <h3>Crossover years</h3>
                    <p>First modeled start year in which DNA reaches or undercuts each comparison technology.</p>
                </div>
                """,
                unsafe_allow_html=True,
            )
            if crossovers:
                crossover_rows = [
                    {
                        "Comparison": f"DNA <= {technology}",
                        "First start year": str(year) if year is not None else f"Not by {projection_end}",
                    }
                    for technology, year in crossovers.items()
                ]
                _themed_table(
                    ["Comparison", "First start year"],
                    [[row["Comparison"], row["First start year"]] for row in crossover_rows],
                )
            else:
                st.info("Include DNA and at least one comparison technology to calculate crossover years.")

    @st.fragment
    def render_unit_costs():
        with st.container():
            dna_costs = _cached_dna_costs(scenario, dna_curve_end)
            _section_intro(
                "DNA unit economics",
                f"Cost to write or read one logical MB, using the {scenario.dna_cost_base_year} prices "
                f"and annual declines through {dna_curve_end}.",
            )
            show_history = st.checkbox(
                "Show historical context",
                value=st.session_state.get("saved_show_dna_history", True),
                key="show_dna_history",
                on_change=_remember_chart_option,
                args=("show_dna_history",),
                help="Synthesis: the paper's fitted historical trend back to 2000. Sequencing: "
                "NHGRI's measured costs, 2001-2022, converted to USD per logical MB.",
            )
            synthesis_history = (
                _cached_synthesis_history(scenario.dna_cost_base_year) if show_history else None
            )
            observed_sequencing = _cached_observed_sequencing_costs() if show_history else None

            chart_columns = st.columns(2)
            with chart_columns[0]:
                synthesis_title = "DNA synthesis cost trajectory"
                synthesis_figure = dna_unit_cost_chart(
                    dna_costs,
                    "synthesis_cost_usd_per_mb",
                    synthesis_title,
                    chart_palette["unit_cost_colors"]["synthesis"],
                    log_scale,
                    theme=theme,
                    history=synthesis_history,
                )
                _render_chart(synthesis_figure, key="dna_synthesis")
                st.caption(
                    "Modeled cost to synthesize enough DNA bases for 1 MB of logical data. "
                    "Redundancy, indexing, and coding overhead are not added here. The dotted "
                    "trend is the paper's historical fit, not a raw dataset: no public per-MB "
                    "synthesis price series exists the way NHGRI's sequencing table does."
                )
                synthesis_data = dna_costs[["year", "synthesis_cost_usd_per_mb"]]
                _chart_downloads("dna_synthesis", synthesis_data)
            with chart_columns[1]:
                sequencing_title = "DNA sequencing cost trajectory"
                sequencing_figure = dna_unit_cost_chart(
                    dna_costs,
                    "sequencing_cost_usd_per_mb",
                    sequencing_title,
                    chart_palette["unit_cost_colors"]["sequencing"],
                    log_scale,
                    theme=theme,
                    observed=observed_sequencing,
                )
                _render_chart(sequencing_figure, key="dna_sequencing")
                st.caption(
                    "Modeled cost to sequence and retrieve 1 MB of logical data. "
                    "It is applied to the share of the archive retrieved each year. Observed "
                    "markers convert NHGRI's nominal-USD cost per million DNA bases to cost per "
                    "logical MB using the model's bases-per-byte assumption. They are not "
                    "inflation- or PPP-adjusted."
                )
                sequencing_data = dna_costs[["year", "sequencing_cost_usd_per_mb"]]
                _chart_downloads("dna_sequencing", sequencing_data)

    @st.fragment
    def render_sensitivity():
        with st.container():
            comparisons = [technology for technology in scenario.technologies if technology != "DNA"]
            if "DNA" in scenario.technologies and comparisons:
                _section_intro(
                    "DNA cost advantage",
                    "Positive values show how much DNA saves over the archive lifetime. "
                    "Negative values show how much more it costs.",
                )
                driver_specs = {spec.field: spec for spec in DNA_SENSITIVITY_PARAMETERS}
                driver_fields = list(driver_specs)
                with st.container(key="viability-controls"):
                    driver_column, comparison_column = st.columns(2)
                    with driver_column:
                        saved_driver = st.session_state.get("saved_viability_driver", driver_fields[0])
                        driver = st.selectbox(
                            "Cost driver", driver_fields,
                            index=driver_fields.index(saved_driver) if saved_driver in driver_fields else 0,
                            format_func=lambda field: driver_specs[field].label,
                            key="viability_driver", on_change=_remember_chart_option, args=("viability_driver",),
                        )
                    with comparison_column:
                        saved_comparison = st.session_state.get("saved_viability_comparison", comparisons[0])
                        comparison = st.selectbox(
                            "Compare DNA with", comparisons,
                            index=comparisons.index(saved_comparison) if saved_comparison in comparisons else 0,
                            format_func=lambda key: scenario.custom_storage_name if key == "Custom storage" else key,
                            key="viability_comparison", on_change=_remember_chart_option, args=("viability_comparison",),
                        )
                focus = st.toggle(
                    "Focus on break-even", value=st.session_state.get("saved_viability_focus", True),
                    key="viability_focus", on_change=_remember_chart_option, args=("viability_focus",),
                )
                try:
                    viability = _cached_viability(scenario, driver, comparison, use_present_value, focus)
                    automatic_viability = viability
                    default_range = (float(viability.curve.parameter_value.min()), float(viability.curve.parameter_value.max()))
                    range_context = (scenario, driver, comparison, use_present_value, focus)
                    if st.session_state.get("viability_range_context") != range_context:
                        st.session_state["viability_range_context"] = range_context
                        st.session_state["viability_applied_range"] = None
                        st.session_state["viability_min"] = str(default_range[0])
                        st.session_state["viability_max"] = str(default_range[1])

                    def reset_range():
                        st.session_state["viability_applied_range"] = None
                        st.session_state["viability_min"] = str(default_range[0])
                        st.session_state["viability_max"] = str(default_range[1])

                    with st.form("viability_range_form", border=False):
                        minimum_column, maximum_column = st.columns(2)
                        with minimum_column:
                            minimum = st.text_input(f"X-axis minimum ({driver_specs[driver].unit})", key="viability_min")
                        with maximum_column:
                            maximum = st.text_input(f"X-axis maximum ({driver_specs[driver].unit})", key="viability_max")
                        apply_column, reset_column = st.columns(2)
                        with apply_column:
                            apply_range = st.form_submit_button("Apply range", icon=":material/check:", key="viability_apply")
                        with reset_column:
                            st.form_submit_button("Reset range", icon=":material/restart_alt:", key="viability_reset", on_click=reset_range)
                    if apply_range:
                        try:
                            requested_range = (float(minimum), float(maximum))
                            _cached_viability(scenario, driver, comparison, use_present_value, focus, requested_range)
                        except ValueError as error:
                            st.error(f"Range not applied: {error}")
                        else:
                            st.session_state["viability_applied_range"] = requested_range
                    applied_range = st.session_state.get("viability_applied_range")
                    if applied_range is not None:
                        viability = _cached_viability(scenario, driver, comparison, use_present_value, focus, applied_range)
                except ValueError as error:
                    st.warning(str(error))
                else:
                    spec = viability.parameter
                    if spec.unit == "$/MB":
                        current_text = (
                            f"Current {spec.label.lower()}: USD {viability.current_value:,.6g} per MB "
                            f"({scenario.dna_cost_base_year} base-year assumption)."
                        )
                    else:
                        current_text = f"Current {spec.label.lower()}: {viability.current_value:,.6g} {spec.unit}."
                    if viability.current_gain == 0:
                        difference = f"DNA and {viability.comparison} have equal total costs."
                    else:
                        direction = "more" if viability.current_gain < 0 else "less"
                        difference = f"DNA costs about {_money_in_words(abs(viability.current_gain))} {direction} than {viability.comparison}."
                    basis = "present-value" if viability.use_present_value else "undiscounted"
                    totals = result.totals.set_index("technology_key")
                    cost_column = "present_value_usd" if viability.use_present_value else "total_cost_usd"
                    totals_text = (
                        f"{scenario.horizon_years}-year {basis} totals at calculated inputs: "
                        f"DNA: {_money_in_words(float(totals.loc['DNA', cost_column]))}; "
                        f"{viability.comparison}: {_money_in_words(float(totals.loc[comparison, cost_column]))}."
                    )
                    st.html('<div class="viability-summary">' + ''.join(
                        f'<p>{html.escape(text)}</p>' for text in (current_text, difference, totals_text)
                    ) + '</div>')
                    if spec.unit == "$/MB" and viability.curve.parameter_value.min() < 0:
                        service = "synthesis" if driver == "dna_synthesis_cost_per_mb" else "sequencing"
                        activity = "written" if service == "synthesis" else "retrieved"
                        other_service = "sequencing" if service == "synthesis" else "synthesis"
                        explanation = (
                            f"In the shaded region, a negative {service} price means receiving a credit per MB "
                            f"{activity}, instead of paying for {service}. "
                        )
                        negative_crossing = next((c for c in automatic_viability.crossings if c.value < 0), None)
                        if negative_crossing is not None:
                            explanation += (
                                f"Even free {service} cannot match {viability.comparison}: DNA's {other_service} "
                                f"cost alone exceeds that alternative's total. The theoretical break-even requires "
                                f"a credit of about USD {abs(negative_crossing.value):,.6g} per MB {activity} "
                                f"at the {scenario.dna_cost_base_year} base year. "
                            )
                        explanation += (
                            f"The credit follows the selected {service} price-decline rate in other years. "
                            "This is a hypothetical offset to DNA's costs, not a negative price for the comparison "
                            "model or a market-price forecast."
                        )
                        st.html(f'<p class="viability-explanation">{html.escape(explanation)}</p>')
                    _render_chart(viability_chart(viability, theme), key="viability")
                    if not viability.crossings:
                        if (viability.curve["gain_usd"] == 0).all():
                            st.caption("Equal cost throughout the sampled range.")
                        elif viability.curve["gain_usd"].nunique() == 1:
                            st.caption("This driver does not change the cost advantage in this scenario.")
                        else:
                            st.caption("No break-even crossing in the sampled range.")
                    if viability.curve["gain_usd"].isna().any():
                        st.caption("Gaps indicate assumptions outside the model's numeric range.")
                    _chart_downloads("viability", viability.curve)

    @st.fragment
    def render_breakeven_and_sensitivity():
        with st.container():
            _section_intro(
                "Synthesis price needed to break even",
                f"Maximum synthesis price in {scenario.dna_cost_base_year} at which DNA matches each "
                "alternative over the archive lifetime. All other assumptions stay fixed.",
            )
            if "DNA" not in scenario.technologies:
                st.info("Select DNA to see its break-even price and cost sensitivity.")
            else:
                try:
                    breakeven_frame = _cached_breakeven(scenario, use_present_value)
                except ValueError as error:
                    st.warning(f"Break-even prices unavailable: {error}")
                    breakeven_frame = pd.DataFrame()
                if breakeven_frame.empty and len(scenario.technologies) == 1:
                    st.info("Select at least one comparison technology to calculate a break-even price.")
                elif not breakeven_frame.empty:
                    breakeven_figure = breakeven_chart(
                        breakeven_frame, scenario.dna_synthesis_cost_per_mb, theme=theme
                    )
                    _render_chart(breakeven_figure, key="breakeven")
                    st.caption(
                        "Not reachable means DNA retrieval alone exceeds the alternative's total cost, "
                        "even with free synthesis. The preservation archive example uses 0.001% annual retrieval."
                    )
                    def _breakeven_cell(breakeven: float) -> str:
                        if pd.isna(breakeven):
                            return "Not reachable"
                        return f"${format_display_number(breakeven)}/MB"

                    def _direction_cell(breakeven: float, reduction_factor: float) -> str:
                        if pd.isna(breakeven):
                            return "—"
                        if pd.isna(reduction_factor):
                            return "Needs free synthesis"
                        if breakeven < scenario.dna_synthesis_cost_per_mb:
                            return f"{format_display_number(reduction_factor)}x lower needed"
                        if breakeven > scenario.dna_synthesis_cost_per_mb:
                            if scenario.dna_synthesis_cost_per_mb == 0:
                                return "Already cheaper (free synthesis)"
                            headroom = breakeven / scenario.dna_synthesis_cost_per_mb
                            return f"Already cheaper ({format_display_number(headroom)}x headroom)"
                        return "At parity"

                    breakeven_rows = [
                        [
                            row["technology"],
                            _breakeven_cell(row["breakeven_synthesis_cost_usd_per_mb"]),
                            _direction_cell(row["breakeven_synthesis_cost_usd_per_mb"], row["reduction_factor"]),
                        ]
                        for _, row in breakeven_frame.iterrows()
                    ]
                    _themed_table(
                        ["Comparison", "Break-even synthesis cost", f"{scenario.dna_cost_base_year} price vs. break-even"],
                        breakeven_rows,
                    )
                    _chart_downloads("breakeven", breakeven_frame)

                st.markdown(
                    """
                    <div class="chart-divider">
                        <h3>What drives DNA's own cost</h3>
                        <p>Each bar re-runs the model with one input moved 50% below and 50% above your
                    current value, within valid input limits. Other assumptions stay fixed.</p>
                    </div>
                    """,
                    unsafe_allow_html=True,
                )
                try:
                    sensitivity_frame = _cached_sensitivity(scenario, use_present_value)
                except ValueError as error:
                    st.warning(f"Cost sensitivity unavailable: {error}")
                    return
                unavailable = sensitivity_frame[sensitivity_frame[["low_cost", "high_cost"]].isna().any(axis=1)]
                if not unavailable.empty:
                    st.warning(
                        "Sensitivity bars omitted because a perturbed cost is outside the numeric range: "
                        + ", ".join(unavailable["parameter"]) + ". Other results remain available."
                    )
                sensitivity_figure = sensitivity_chart(sensitivity_frame, use_present_value, theme=theme)
                _render_chart(sensitivity_figure, key="sensitivity")
                st.caption(
                    "The dotted line marks DNA's cost at your actual inputs. A bar with no visible width "
                    "means that input has no effect on DNA's cost in this scenario — average asset size, "
                    "for example, never enters DNA's own cost formula. Hover a bar for the exact low/high "
                    "values and resulting costs."
                )
                _chart_downloads("sensitivity", sensitivity_frame)

    @st.fragment
    def render_assumptions():
        with st.container():
            assumptions = load_assumptions()
            _section_intro(
                "Assumptions and scope",
                "These inputs reflect the last calculation. Use the pencil on a cost card to change prices and annual declines.",
            )
            contract = pd.DataFrame(
                [
                    ("Archive period", f"{scenario.start_year}–{scenario.start_year + scenario.horizon_years - 1}"),
                    ("Archive size", f"{scenario.archive_size_tb:,.6g} TB"),
                    ("Average asset size", f"{scenario.average_asset_size_mb:,.6g} MB"),
                    ("Annual retrieval", f"{scenario.annual_assets_retrieved:,.6g} assets ({scenario.annual_retrieval_percent:,.6g}%)"),
                    ("Discounting", f"{scenario.discount_rate_percent:,.6g}% real, valued at the start of storage"),
                    ("Model", f"Version {result.metadata['model_version']} · Reviewed {result.metadata['last_reviewed']}"),
                    ("Currency", result.metadata["currency"]),
                    (
                        "DNA synthesis baseline",
                        f"${scenario.dna_synthesis_cost_per_mb:,.6g}/MB in {scenario.dna_cost_base_year}, "
                        f"declining {scenario.synthesis_decline_percent:,.6g}% per year",
                    ),
                    (
                        "DNA sequencing baseline",
                        f"${scenario.dna_sequencing_cost_per_mb:,.6g}/MB in {scenario.dna_cost_base_year}, "
                        f"declining {scenario.sequencing_decline_percent:,.6g}% per year",
                    ),
                    (
                        "Amazon baseline",
                        f"${scenario.amazon_storage_usd_per_mb_month * 1_000_000:,.6g}/TB/month storage; "
                        f"${scenario.amazon_bulk_retrieval_usd_per_mb * 1_000_000:,.6g}/TB retrieval "
                        f"in {scenario.amazon_price_base_year}",
                    ),
                    (
                        "Azure baseline",
                        f"${scenario.azure_storage_usd_per_mb_month * 1_000_000:,.6g}/TB/month storage; "
                        f"${scenario.azure_retrieval_usd_per_mb * 1_000_000:,.6g}/TB retrieval "
                        f"in {scenario.azure_price_base_year}",
                    ),
                    (
                        "Tape baseline",
                        f"${scenario.tape_media_usd_per_tb:,.6g}/TB media; "
                        f"${scenario.tape_hardware_usd_per_tb:,.6g}/TB hardware; "
                        f"${scenario.tape_energy_usd_per_tb_year:,.6g}/TB/year energy "
                        f"in {scenario.tape_price_base_year}",
                    ),
                    ("Media lifetimes", f"DNA {scenario.dna_durability_years:,} years, tape {scenario.tape_durability_years:,} years"),
                    ("Retention", "The start year counts as the first storage year."),
                ],
                columns=["Item", "Value"],
            )
            contract_column, context_column = st.columns([1.45, 1], gap="large")
            with contract_column:
                if "Custom storage" in scenario.technologies:
                    contract.loc[len(contract)] = [
                        scenario.custom_storage_name,
                        f"Write ${scenario.custom_write_cost_per_tb:,.6g}/TB + ${scenario.custom_write_cost_per_asset:,.6g}/asset. "
                        f"Store ${scenario.custom_storage_cost_per_tb_year:,.6g}/TB/year. "
                        f"Retrieve ${scenario.custom_retrieval_cost_per_tb:,.6g}/TB + ${scenario.custom_retrieval_cost_per_asset:,.6g}/asset. "
                        f"Prices start in {scenario.custom_cost_base_year} and decline {scenario.custom_decline_percent:g}% per year.",
                    ]
                st.subheader("Calculated inputs")
                _themed_table(
                    list(contract.columns),
                    [list(row) for row in contract.itertuples(index=False)],
                )
            with context_column:
                st.subheader("Cost scope")
                st.write(
                    "The model includes DNA synthesis and sequencing, cloud requests, retrieval and storage, "
                    "tape media, hardware and energy, and any custom charges you enter. It excludes labor, "
                    "cloud egress, taxes, retrieval latency, minimum-storage penalties, facilities and migrations "
                    "beyond modeled replacements."
                )
                st.subheader("Sources")
                for source in assumptions["sources"].values():
                    st.markdown(f"- [{source['label']}]({source['url']})")

    @st.fragment
    def render_about():
        with st.container():
            _section_intro(
                "About this explorer",
                "Compare the lifetime cost of storing the same archive with DNA, tape, cloud services or your own technology.",
            )
            about_column, paper_column = st.columns([1.25, 1], gap="large")
            with about_column:
                st.subheader("Try a scenario")
                st.write(
                    "Start with an example or set the archive size, retention period and retrieval rate in Inputs. "
                    "Select the technologies to compare. For a service of your own, select Custom and choose "
                    "Edit beside it to enter your rates."
                )
                st.write(
                    "Choose Update charts to apply your changes. Copy link shares the last calculated inputs. "
                    "The Start-year outlook shows when DNA could match each alternative. "
                    "Sensitivity shows which assumptions would have to change to reach that point."
                )
                st.subheader("Model boundary")
                st.write(
                    "These estimates depend on your workload and assumed price declines. Actual prices may "
                    "differ. The model excludes labor, taxes, cloud egress, retrieval latency and migration risk."
                )
            with paper_column:
                st.subheader("Reference paper")
                st.markdown(
                    "[An Economic Analysis of DNA-based Data Storage Systems](https://doi.org/10.48550/arXiv.2608.26342)  \n"
                    "Alex El-Shaikh, Bernhard Seeger and Thomas Heinis"
                )
                st.write(
                    "The linked preprint predates the revised DNA price fits. "
                    "See Assumptions for the inputs used in this calculation."
                )
                st.subheader("Contact")
                st.markdown("[alex@el-shaikh.com](mailto:alex@el-shaikh.com)")


    # Native client-side tabs retain their graphs. Controls rerun only their view.
    with overview_tab:
        render_lifecycle()
        render_breakdown()
    with outlook_tab:
        render_outlook()
    with dna_cost_tab:
        render_unit_costs()
    with sensitivity_tab:
        render_sensitivity()
        render_breakeven_and_sensitivity()
    with assumptions_tab:
        render_assumptions()
    with about_tab:
        render_about()


_render_analysis()
_render_footer(str(result.metadata["model_version"]))
