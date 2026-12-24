"""Global Clinical Trial Equity Intelligence dashboard.

Run locally with ``python app.py``. The application reads atomic parquet
snapshots produced by the Python pipeline and can refresh one disease directly
from ClinicalTrials.gov.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import replace
from datetime import datetime, timezone
from decimal import Decimal
from functools import lru_cache
import json
import os
from pathlib import Path
import re

from dash import Dash, Input, Output, State, callback, ctx, dash_table, dcc, html, no_update
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import yaml

from py.analytics import (
    alignment_score,
    allocate_sites,
    simulate_allocation,
    sites_to_parity,
    theil_index,
)
from py.activation_risk import benchmark_opening_groups, screen_sites, shortlist_sites, simulate_recruitment
from py.approved_allocation import allocate_protocol, read_approved_plans, usd_cents
from py.causal_design import causal_designs
from py.ctgov import MATCHER_VERSION, facility_key
from py.enrolment import read_snapshot as read_enrolment, snapshot_path as enrolment_path
from py.enrolment_model import analyse as analyse_enrolment
from py.enrolment_taxonomy import UNAVAILABLE, UNSPECIFIED, classifications, taxonomy, taxonomy_stamp
from py.forecasting import MODELS, project_activity, registry_predictors
from py.global_health_sources import DISEASE_GROUPS, DISEASE_PATTERNS
from py.indices import MIN_EXPECTED_PLACEMENTS, scope_for_years
from py.live import read_status, refresh
from py.registries import ICTRP_PATH, load_trial_activity
from py.registry_gap import (DRAWS_PATH as REGISTRY_GAP_DRAWS_PATH, ESTIMATED_REGISTRY,
                             PROFILES_PATH as REGISTRY_GAP_PROFILES_PATH,
                             WEIGHTS_PATH as REGISTRY_GAP_WEIGHTS_PATH, estimated_activity, range_shares,
                             range_uncertainty)
from py.registry_ratio import RATIO_PATH as REGISTRY_GAP_RATIO_PATH
from py.methods import display_math, sections as methods_sections
from py.trial_evidence import (
    DIMENSIONS, STOPPED, comparable_demographics, evidence_snapshot, reconciled_review_sites, reviewed_evidence,
)
from py.trial_planning import TrialAssumptions, allocate_trial, listed_site_counts
from py.validation import disease_interpretability, disease_review_metrics


ROOT = Path(__file__).resolve().parent
GOLD_PATH = ROOT / "data" / "gold" / "country_interval_disease.parquet"
CT_PATH = ROOT / "data" / "clean" / "ctgov_sites.parquet"
WHO_PATH = ROOT / "data" / "clean" / "who_daly_selected.parquet"
FACILITIES_PATH = ROOT / "data" / "clean" / "ctgov_facilities.parquet"
RESOURCES_PATH = ROOT / "data" / "clean" / "country_resources.parquet"
ICTRP_PROVENANCE_PATH = ROOT / "data" / "clean" / "ictrp_provenance.json"
ICTRP_OVERLAP_PATH = ROOT / "data" / "clean" / "ictrp_overlap.json"
REGISTRY_GAP_PATH = ROOT / "data" / "clean" / "registry_gap.parquet"
REGISTRY_GAP_SUMMARY_PATH = ROOT / "data" / "clean" / "registry_gap.json"
CFG = yaml.safe_load((ROOT / "config" / "sources.yaml").read_text(encoding="utf-8"))
PLANNING_BENCHMARKS = yaml.safe_load((ROOT / "config" / "planning_benchmarks.yaml").read_text(encoding="utf-8"))
TUFTS_SITE_LANDSCAPE_URL = PLANNING_BENCHMARKS["site_landscape"]["source"]
POLL_MS = int(CFG.get("live", {}).get("dashboard_poll_seconds", 300)) * 1000
FRESHNESS_WARNING_HOURS = int(CFG.get("live", {}).get("freshness_warning_hours", 36))
FORECAST_HORIZON = int(CFG.get("live", {}).get("forecast_horizon_years", 3))
FORECAST_LOOKBACK = int(CFG.get("live", {}).get("forecast_lookback_years", 8))
SIMULATION_DRAWS = int(CFG.get("live", {}).get("simulation_draws", 500))
CURRENT_YEAR = datetime.now(timezone.utc).year
PLANNER = CFG.get("planner", {})
FIRST_YEAR = int(CFG.get("years", {}).get("start", 2000))
# Default view: the five most recent complete years.
DEFAULT_YEARS = [CURRENT_YEAR - 5, CURRENT_YEAR - 1]
# Three views of trial activity: registry records as published (the reproducible baseline), the same plus the
# middle estimate of trials registered elsewhere (exploratory prioritisation), and that estimate's uncertainty
# (whether conclusions hold across simulations).
OBSERVED, ADJUSTED, UNCERTAINTY = "Observed", "Coverage-adjusted", "Uncertainty"
DATA_VIEWS = (OBSERVED, ADJUSTED, UNCERTAINTY)
DEFAULT_VIEW = OBSERVED
ROBUST = 0.95

# Teal for the reference scenario and rust or plum for decision risks.
PAPER = "#F4F1EA"
WASH = "#E8E2D5"      # no-data land, quiet fills
RULE = "#CFC8B8"      # hairlines
GRID = "#E0D9CB"
INK = "#16140F"       # text
INK2 = "#57534A"      # secondary text
FAINT = "#9A9486"     # tertiary text, baselines
PRUSSIAN = "#117A71"
VERMILION = "#B4532A"
PLUM = "#6751A6"
PRUSSIAN_SOFT = "rgba(17, 122, 113, 0.15)"
PRUSSIAN_BAND = "rgba(17, 122, 113, 0.35)"
SERIF = "Fraunces, Georgia, serif"
MONO = "'IBM Plex Mono', 'SFMono-Regular', Consolas, monospace"
# Diverging scale for the equity ratio on a log2 axis.
ER_SCALE = [[0.0, VERMILION], [0.25, "#E7A389"], [0.5, "#E6E0D3"], [0.75, "#97C9BF"], [1.0, PRUSSIAN]]
BAND_COLOURS = [VERMILION, "#E7A389", "#CBC4B4", "#97C9BF", PRUSSIAN]
# How each disease reads mid-sentence in the headline ("...the world's ___ burden...").
SENTENCE_NAMES = {
    "HIV": "HIV/AIDS", "TB": "tuberculosis", "MALARIA": "malaria", "LRI": "lower respiratory infection",
    "DIARR": "diarrhoeal disease", "HEPATITIS": "viral hepatitis", "MENING": "meningitis", "MEASLES": "measles",
    "NTD": "neglected tropical disease", "MATERNAL": "maternal", "NEON": "neonatal",
    "LUNG_CA": "lung cancer", "BREAST_CA": "breast cancer", "CERVIX_CA": "cervical cancer",
    "COLORECTAL_CA": "colorectal cancer", "LIVER_CA": "liver cancer", "STOMACH_CA": "stomach cancer",
    "PROSTATE_CA": "prostate cancer", "IHD": "ischaemic heart disease", "STROKE": "stroke",
    "HHD": "hypertensive heart disease", "DIAB": "diabetes", "KIDNEY": "kidney disease", "COPD": "COPD",
    "ASTHMA": "asthma", "DEPRESSION": "depression", "ANXIETY": "anxiety disorder",
    "ALZH": "Alzheimer's and dementia", "CIRRHOSIS": "liver cirrhosis", "RTI": "road injury",
    "SELF_HARM": "self-harm", "SICKLE": "sickle cell disease", "CONGENITAL": "congenital anomaly",
}

def _snapshot_token() -> str:
    paths = (GOLD_PATH, CT_PATH, ICTRP_PATH, WHO_PATH, FACILITIES_PATH, RESOURCES_PATH, REGISTRY_GAP_PATH)
    stamps = [path.stat().st_mtime_ns for path in paths if path.exists()]
    return str(max(stamps, default=0))


@lru_cache(maxsize=2)
def _annual_cached(token: str) -> pd.DataFrame:
    """Registry activity plus the middle estimate of trials registered only in other registries.

    Countries whose other registries are already imported from WHO ICTRP get no estimate, so nothing is
    counted twice.
    """
    frame = _registry_annual_cached(token)
    imported = _ictrp_home_countries() if ICTRP_PATH.exists() else ()
    estimate = estimated_activity(frame, REGISTRY_GAP_PATH, imported, _registry_gap_profiles(token),
                                  _registry_gap_ratio(token))
    return pd.concat([frame, estimate], ignore_index=True) if len(estimate) and len(frame) else frame


@lru_cache(maxsize=2)
def _registry_gap_profiles(_token: str) -> pd.DataFrame:
    """WHO year profiles by country (countries x years), or empty when no WHO counts are loaded."""
    try:
        profiles = pd.read_parquet(REGISTRY_GAP_PROFILES_PATH)
    except (OSError, ValueError):
        return pd.DataFrame()
    profiles.columns = [int(year) for year in profiles.columns]
    return profiles


@lru_cache(maxsize=2)
def _registry_gap_ratio(_token: str) -> pd.DataFrame | None:
    """MCMC draws of each WHO region's yearly ratio of trials in other registries, relative to the window."""
    try:
        return pd.read_parquet(REGISTRY_GAP_RATIO_PATH)
    except (OSError, ValueError):
        return None


def _ictrp_home_countries() -> tuple[str, ...]:
    return tuple((CFG.get("ictrp", {}).get("source_registers") or {}).values())


@lru_cache(maxsize=128)
def _estimated_placements(token: str, cause: str, start: int, end: int) -> pd.Series:
    """Estimated placements in other registries per country, for a disease and year range."""
    annual = _annual_cached(token)
    rows = annual[annual["registry"].eq(ESTIMATED_REGISTRY) & annual["cause_code"].eq(cause)
                  & annual["year"].between(start, end)]
    return rows.groupby("country_iso3")["trial_sites"].sum()


@lru_cache(maxsize=2)
def _registry_annual_cached(_token: str) -> pd.DataFrame:
    """Registry records only: ClinicalTrials.gov plus any imported WHO ICTRP activity."""
    if not CT_PATH.exists():
        return pd.DataFrame(columns=["country_iso3", "year", "cause_code", "trial_sites"])
    frame = load_trial_activity(CT_PATH, ICTRP_PATH)
    if "study_type" not in frame:
        raise RuntimeError("The trial snapshot is legacy/unfiltered. Run `python -m py.ctgov` before planning.")
    study_type = frame["study_type"].astype(str).str.upper()
    if set(study_type.dropna()) != {"INTERVENTIONAL"}:
        raise RuntimeError("Planning requires a fully rebuilt INTERVENTIONAL-only trial snapshot.")
    frame = frame[study_type == "INTERVENTIONAL"].copy()
    frame["trial_sites"] = pd.to_numeric(frame["trial_sites"], errors="coerce").fillna(0)
    frame["year"] = pd.to_numeric(frame["year"], errors="coerce")
    return frame.dropna(subset=["year"]).astype({"year": int})


@lru_cache(maxsize=2)
def _who_cached(_token: str) -> pd.DataFrame:
    if not WHO_PATH.exists():
        raise FileNotFoundError("Run `python -m py.global_health_sources` to create the burden layer.")
    return pd.read_parquet(WHO_PATH)


def _years_label(start: int, end: int) -> str:
    text = f"{start} to {end}" if start != end else str(start)
    return text + (f" ({CURRENT_YEAR} partial)" if end == CURRENT_YEAR else "")


@lru_cache(maxsize=128)
def _registry_provenance(token, cause):
    annual = _annual_cached(token)
    rows = annual[annual["cause_code"].eq(cause) & annual["registry"].eq("ClinicalTrials.gov")]
    versions = rows.get("registry_data_timestamp", pd.Series(dtype=str)).dropna().unique()
    status = read_status()
    date = str(versions[0]) if len(versions) == 1 else None
    if not date and not len(versions) and status.get("cause_code") in {"ALL", cause}:
        date = status.get("ctgov_data_timestamp")
    version = rows.get("classifier_version", pd.Series(dtype=str))
    current = bool(len(version) and version.eq(MATCHER_VERSION).all())
    return date, current


def _ictrp_provenance():
    """WHO ICTRP import details; WHO's terms ask for attribution and its processing date."""
    if not ICTRP_PATH.exists() or not ICTRP_PROVENANCE_PATH.exists():
        return None
    try:
        details = json.loads(ICTRP_PROVENANCE_PATH.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    registers = ", ".join(details.get("source_registers") or {})
    overlap = _ictrp_overlap()
    rate = overlap.get("rate")
    duplicates = (f" An estimated {rate:.1%} of the added trials may still duplicate ClinicalTrials.gov records."
                  if overlap.get("assessed") and overlap.get("calibrated") and rate is not None else "")
    return html.Div([html.B("Additional registries"), html.Span(f"WHO ICTRP: {registers}"),
                     html.Small(f"Processed by WHO ICTRP: {details.get('who_processing_date') or 'not recorded'}. "
                                "Records linked to ClinicalTrials.gov are excluded; no facility detail." + duplicates)])


def _missing_registries() -> dict[str, str]:
    """National registries configured for ICTRP whose records are not in the snapshot (register → ISO3)."""
    if ICTRP_PATH.exists():
        return {}
    return dict(CFG.get("ictrp", {}).get("source_registers") or {})


def _and_join(items: list[str]) -> str:
    return " and ".join([", ".join(items[:-1]), items[-1]] if len(items) > 1 else items)


def _missing_registry_notice(estimated: float = 0.0, window: list | None = None) -> list:
    """Say how trials registered only outside ClinicalTrials.gov are handled."""
    if estimated > 0 and window:
        return [html.Div([html.B(f"≈{estimated:,.0f}"), html.Span(
            "Placements estimated to be registered only in other registries, measured for "
            f"{window[0]} to {window[1]} and carried to other years by each WHO region's yearly ratio, estimated by "
            "MCMC from WHO registry counts. They change "
            "country counts but carry no facility detail. See Trials registered elsewhere."
        )])]
    imported = "" if _missing_registries() else " other than the imported WHO ICTRP registries"
    return [html.Div([html.B("Other registries"), html.Span(
        f"Trials registered only in registries{imported} are not counted in these years, so activity "
        "outside the United States is understated and gaps can look larger than they are."
    )])]


@lru_cache(maxsize=2)
def _registry_gap(_token: str) -> tuple[pd.DataFrame | None, dict]:
    """Estimated trials in other registries, by disease and country, with the run's summary."""
    if not REGISTRY_GAP_PATH.exists() or not REGISTRY_GAP_SUMMARY_PATH.exists():
        return None, {}
    try:
        return pd.read_parquet(REGISTRY_GAP_PATH), json.loads(REGISTRY_GAP_SUMMARY_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None, {}


@lru_cache(maxsize=2)
def _registry_gap_draws(_token: str) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    """Saved simulation draws of each country's missing trials, and each country's disease weights."""
    try:
        return pd.read_parquet(REGISTRY_GAP_DRAWS_PATH), pd.read_parquet(REGISTRY_GAP_WEIGHTS_PATH)
    except (OSError, ValueError):
        return None, None


@lru_cache(maxsize=96)
def _range_uncertainty(token: str, cause_code: str, start: int, end: int) -> dict:
    """How robust the comparison is to trials in other registries, for any selected years."""
    draws, weights = _registry_gap_draws(token)
    if draws is None or cause_code not in weights:
        return {}
    _, observed = _scope(token, cause_code, start, end, OBSERVED)
    observed = observed.set_index("country_iso3")
    imported = _ictrp_home_countries() if ICTRP_PATH.exists() else ()
    draws = draws.drop(index=[c for c in imported if c in draws.index])
    shares = range_shares(_registry_annual_cached(token), cause_code, start, end, observed.index,
                          profiles=_registry_gap_profiles(token), ratio=_registry_gap_ratio(token))
    return range_uncertainty(observed["trial_sites"], observed["burden_share"], shares, weights[cause_code], draws)


def _registry_gap_figure(rows: pd.DataFrame) -> go.Figure:
    """Equity ratio today against the estimate with other registries added, for the highest-burden countries."""
    er_floor = 1 / 16
    rows = rows.nlargest(15, "burden_share").sort_values("burden_share").assign(
        now=lambda d: d["equity_now"].fillna(0).clip(lower=er_floor),
        mid=lambda d: d["equity_adj_mid"].clip(lower=er_floor),
        low=lambda d: d["equity_adj_low"].clip(lower=er_floor),
        high=lambda d: d["equity_adj_high"].clip(lower=er_floor))
    figure = _base_figure()
    for row in rows.itertuples():
        figure.add_shape(type="line", x0=row.low, x1=row.high, y0=row.country_name, y1=row.country_name,
                         line=dict(color=PRUSSIAN_BAND, width=6), layer="below")
    figure.add_trace(go.Scatter(
        x=rows["now"], y=rows["country_name"], mode="markers", name="ClinicalTrials.gov only",
        marker=dict(color=FAINT, size=8), customdata=rows["equity_now"].fillna(0),
        hovertemplate="%{y}: %{customdata:.2f}<extra>ClinicalTrials.gov only</extra>"))
    figure.add_trace(go.Scatter(
        x=rows["mid"], y=rows["country_name"], mode="markers", name="With other registries (90% range)",
        marker=dict(color=PRUSSIAN, size=10, line=dict(color=PAPER, width=1.5)),
        customdata=np.column_stack([rows["equity_adj_mid"], rows["equity_adj_low"], rows["equity_adj_high"],
                                    rows["prob_under_represented"]]),
        hovertemplate=("%{y}: %{customdata[0]:.2f} (90% range %{customdata[1]:.2f} to %{customdata[2]:.2f})<br>"
                       "Chance under-represented: %{customdata[3]:.0%}<extra>With other registries</extra>")))
    figure.add_vline(x=1, line=dict(color=INK, width=1, dash="dot"))
    top = max(2.0, float(rows[["now", "high"]].max().max()) * 1.3)
    ticks = [v for v in (1 / 16, 1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16, 32) if v <= top]
    figure.update_xaxes(type="log", range=[np.log10(er_floor * 0.8), np.log10(top)],
                        tickvals=ticks, ticktext=["≈0" if v == er_floor else f"{v:g}" for v in ticks])
    return style_figure(figure, 440).update_yaxes(showgrid=False)


def _ictrp_overlap() -> dict:
    if not ICTRP_PATH.exists() or not ICTRP_OVERLAP_PATH.exists():
        return {}
    try:
        return json.loads(ICTRP_OVERLAP_PATH.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


def _fmt_count(value) -> str:
    return f"{value:,.0f}" if value >= 10 else f"{value:,.1f}".removesuffix(".0")


def _ictrp_quality(cause: str) -> list:
    """ICTRP trials added for a disease and how many may duplicate ClinicalTrials.gov."""
    overlap = _ictrp_overlap()
    if not overlap:
        return []
    if not overlap.get("assessed"):
        return [html.Div([html.B("Not assessed"), html.Span(
            "Possible double counts between WHO ICTRP and ClinicalTrials.gov")])]
    row = overlap.get("by_cause", {}).get(cause)
    if not row:
        return []
    estimate, low, high = row["estimated_duplicates"], row["low"], row["high"]
    if overlap.get("calibrated"):
        value = f"≈{_fmt_count(estimate)} ({_fmt_count(low)}–{_fmt_count(high)})"
        note = "of them may also be on ClinicalTrials.gov without a registry link (estimate, 95% interval)"
    else:
        value = f"At least {_fmt_count(estimate)}"
        note = ("of them may also be on ClinicalTrials.gov without a registry link "
                "(too few linked pairs to measure how many the matcher misses)")
    return [
        html.Div([html.B(f"{row['trials']:,}"), html.Span("Trials added from CTRI and ChiCTR, all years")]),
        html.Div([html.B(value), html.Span(note)]),
    ]


def _disease_quality(token, cause):
    return disease_interpretability(cause, _registry_provenance(token, cause)[1])


def _classifier_review_provenance(cause):
    metrics, current = disease_review_metrics(cause)
    title = html.B("Disease classifier review")
    if not metrics or not metrics["reviewed"]:
        return html.Div([title, html.Small("Scored review results are unavailable for this disease.")])
    scope = "Current matcher" if current else "Earlier matcher"
    details = html.Small("Weighted estimates within the sampled search frame.")
    values = [title, html.Span(f"{scope} · {metrics['reviewed']:.0f} scored labels of {metrics['sampled']:.0f} sampled"), details]
    for key in ("precision", "recall"):
        low, point, high = metrics[f"{key}_lower"], metrics[key], metrics[f"{key}_upper"]
        if np.isfinite([low, point, high]).all():
            values.append(html.Small(f"{key.capitalize()} {point:.1%} · 95% interval {low:.1%} to {high:.1%}"))
    if not current:
        values.append(html.Small("The revised matcher requires a separate independent validation."))
    elif metrics["interpretability"] != "passed":
        values.append(html.Small("Independent validation requirements are still open for this disease."))
    return html.Div(values)


@lru_cache(maxsize=128)
def _legacy_withdrawn_placements(token, cause, start, end):
    annual = _annual_cached(token)
    cohort = annual.loc[annual["cause_code"].eq(cause) & annual["year"].between(start, end)]
    excluded = cohort.get("withdrawn_excluded", pd.Series(dtype=bool))
    if (len(excluded) and excluded.eq(True).all()) or not FACILITIES_PATH.exists():
        return 0
    rows = pd.read_parquet(
        FACILITIES_PATH, columns=["nct_id", "country_iso3"],
        filters=[("cause_code", "==", cause), ("overall_status", "==", "WITHDRAWN"),
                 ("year", ">=", start), ("year", "<=", end)],
    )
    return len(rows.drop_duplicates())


def _enrolment_cohort_date(snapshot):
    stamp = snapshot.get("cohort_source_timestamp")
    if not stamp and snapshot.get("source_timestamp") == "2026-12-11T10:00:07":
        stamp = "2026-10-23T09:00:04"
    return stamp[:10] if stamp else "unrecorded"


def _view_annual(token: str, view: str) -> pd.DataFrame:
    """Observed registry records, or registry records plus the estimate of trials registered elsewhere."""
    return _registry_annual_cached(token) if view == OBSERVED else _annual_cached(token)


@lru_cache(maxsize=96)
def _country_scope(token: str, cause_code: str, start: int, end: int, view: str = DEFAULT_VIEW) -> pd.DataFrame:
    return scope_for_years(_view_annual(token, view), _who_cached(token), cause_code, start, end)


def _scope(token: str, cause_code: str, start: int, end: int,
           view: str = DEFAULT_VIEW) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return isolated copies because dashboard renderers add presentation fields."""
    scope = _country_scope(token, cause_code, start, end, view if view in DATA_VIEWS else DEFAULT_VIEW).copy()
    if scope.empty:
        raise ValueError("No data are available for the selected scope")
    selected = scope[scope["burden_dalys"].fillna(0) > 0].copy()
    return scope, selected


def _base_figure(title: str | None = None) -> go.Figure:
    figure = go.Figure()
    figure.update_layout(title=title)
    return style_figure(figure)


def style_figure(figure: go.Figure, height: int = 380) -> go.Figure:
    """Print-like chart styling: no boxes, dotted value grid, monospaced labels.

    The right margin balances the left axis gutter, and the legend is
    centred, so every plot sits in the middle of its panel.
    """
    figure.update_layout(
        height=height,
        margin=dict(l=8, r=40, t=42, b=38),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family=MONO, color=INK2, size=11),
        hoverlabel=dict(bgcolor=PAPER, bordercolor=INK, font=dict(family=MONO, color=INK, size=11)),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="center", x=0.5, traceorder="normal",
                    font=dict(size=11, color=INK2), bgcolor="rgba(0,0,0,0)"),
        bargap=0.45,
    )
    figure.update_xaxes(showgrid=False, zeroline=False, linecolor=RULE, ticks="outside", tickcolor=RULE,
                        ticklen=4, automargin=True, title_font=dict(size=11, color=INK2))
    figure.update_yaxes(gridcolor=GRID, griddash="dot", zeroline=False, showline=False,
                        automargin=True, title_standoff=8, title_font=dict(size=11, color=INK2))
    return figure


def style_geo(figure: go.Figure, height: int = 440) -> go.Figure:
    figure.update_geos(showframe=False, showcoastlines=False, showcountries=False, showland=True,
                       landcolor=WASH, showocean=False, showlakes=False, bgcolor="rgba(0,0,0,0)",
                       projection_type="equal earth", lataxis_range=[-58, 85])
    return style_figure(figure, height).update_layout(margin=dict(l=0, r=0, t=6, b=0))


def _pct_tick(value: float) -> str:
    return f"{value * 100:g}%"


def ledger_item(label: str, value_id: str, detail_id: str | None = None, detail: str = "") -> html.Div:
    return html.Div([
        html.Div(label, className="ledger-label"),
        html.Div(id=value_id, className="ledger-value"),
        html.Div(id=detail_id, className="ledger-detail") if detail_id else html.Div(detail, className="ledger-detail"),
    ], className="ledger-item")


def figure_block(number: int | None, title: str | html.Span, caption: str, graph_id: str,
                 x_title: str | None = None) -> html.Figure:
    """A chart panel: title, then how to read it, then the chart."""
    heading = [html.Span(f"Fig. {number:02d}", className="fig-no")] if number is not None else []
    return html.Figure([
        html.Div([*heading, html.H3(title)], className="fig-head"),
        html.Figcaption(caption),
        dcc.Loading(dcc.Graph(id=graph_id, config={"displayModeBar": False}), type="dot", color=VERMILION,
                    parent_className="fig-plot"),
        html.Div(x_title, className="chart-x-title") if x_title else None,
    ], className="fig")


@lru_cache(maxsize=2)
def _forecast_registry(_token: str) -> pd.DataFrame:
    columns = ["nct_id", "cause_code", "year", "country_iso3", "phase"]
    try:
        return pd.read_parquet(
            FACILITIES_PATH, columns=columns, filters=[("study_type", "==", "INTERVENTIONAL")],
        ).drop_duplicates()
    except (OSError, ValueError):
        return pd.DataFrame(columns=columns)


@lru_cache(maxsize=32)
def _activity_forecast(token: str, cause_code: str, view: str = DEFAULT_VIEW):
    context = registry_predictors(_forecast_registry(token), cause_code)
    # Every year carries an estimate (each WHO region's yearly ratio, estimated by MCMC), so the adjusted series
    # has no artificial jump at the window's edge.
    return project_activity(
        _view_annual(token, view), cause_code, context, last_complete=CURRENT_YEAR - 1,
        horizon=FORECAST_HORIZON, lookback=FORECAST_LOOKBACK,
    )


@callback(
    Output("forecast-chart", "figure"), Output("forecast-readout", "children"),
    Output("forecast-validation", "figure"), Output("forecast-disease-title", "children"),
    Input("cause", "value"), Input("snapshot-token", "data"), Input("data-view", "value"),
)
def render_forecast(cause_code, token, view=DEFAULT_VIEW):
    view = view if view in DATA_VIEWS else DEFAULT_VIEW
    projection, validation = _base_figure(), _base_figure()
    title = f"Trial activity forecast for {DISEASE_PATTERNS[cause_code][0]}"
    state, reason = _disease_quality(token, cause_code)
    if state == "not interpretable":
        return projection, html.P(reason, role="status"), validation, title
    forecast = _activity_forecast(token, cause_code, view)
    if forecast.future.empty:
        return projection, html.P("At least four covered years are needed for a forecast."), validation, title
    future = forecast.future
    history = forecast.history.tail(max(12, FORECAST_LOOKBACK))
    last_year, last_value = int(history.index[-1]), float(history.iloc[-1])
    bridge = [last_year, *future["year"]]
    if future["lower"].notna().any():
        projection.add_trace(go.Scatter(
            x=future["year"], y=future["upper"], mode="lines", line=dict(width=0),
            hoverinfo="skip", showlegend=False,
        ))
        projection.add_trace(go.Scatter(
            x=future["year"], y=future["lower"], mode="lines", fill="tonexty", fillcolor=PRUSSIAN_SOFT,
            line=dict(width=0), name="80% target range", hoverinfo="skip",
        ))
    projection.add_trace(go.Scatter(
        x=history.index, y=history, mode="lines+markers", name="Observed",
        line=dict(color=INK, width=2), hovertemplate="%{y:,.0f} placements<extra>Observed</extra>",
    ))
    projection.add_trace(go.Scatter(
        x=bridge, y=[last_value, *future["estimate"]], mode="lines+markers", name="Forecast",
        line=dict(color=PRUSSIAN, width=2.5, dash="dash"), marker=dict(size=8),
        hovertemplate="%{y:,.0f} placements<extra>Forecast</extra>",
    ))
    projection.update_layout(hovermode="x unified")
    style_figure(projection, 390).update_xaxes(dtick=1).update_yaxes(title="Placements per year", rangemode="tozero")

    for model, colour in zip(MODELS, (FAINT, INK2, PRUSSIAN)):
        rows = forecast.comparison[forecast.comparison["model"].eq(model)].dropna(subset=["wape"])
        if not rows.empty:
            validation.add_trace(go.Scatter(
                x=rows["horizon"], y=rows["wape"], name=model, mode="lines+markers",
                line=dict(color=colour, width=1.5), customdata=rows[["targets", "selected"]].to_numpy(),
                marker=dict(size=[11 if value else 7 for value in rows["selected"]],
                            symbol=["diamond" if value else "circle-open" for value in rows["selected"]]),
                hovertemplate="%{y:.1%} weighted absolute error<br>%{customdata[0]} comparable targets<extra>%{fullData.name}</extra>",
            ))
    if not validation.data:
        validation.add_annotation(text="Too few comparable outcomes for error rates", x=0.5, y=0.5,
                                  xref="paper", yref="paper", showarrow=False)
    style_figure(validation, 290).update_yaxes(tickformat=".0%", title="Weighted absolute error", rangemode="tozero")
    validation.update_xaxes(title="Years ahead", dtick=1)
    validation.update_layout(showlegend=True)

    end = future.iloc[-1]
    rows = []
    for row in future.itertuples():
        interval = f"{row.lower:,.0f}–{row.upper:,.0f}" if np.isfinite(row.lower) else "Insufficient history"
        rows.append(html.Tr([
            html.Th(str(row.year), scope="row"), html.Td(f"{row.estimate:,.0f}"), html.Td(interval),
        ]))
    readout = [
        html.Div(f"{end['estimate']:,.0f}", className="readout-big"),
        html.P(f"study-country placements in {int(end['year'])}"),
        html.Table([
            html.Thead(html.Tr([html.Th(label, scope="col") for label in ("Year", "Forecast", "80% range")])),
            html.Tbody(rows),
        ], className="protocol-cost-table"),
        html.P(f"Training ends in {last_year}, the last complete year used. Historical registry backfill is "
               f"unadjusted. {reason}",
               className="chapter-note"),
    ]
    return projection, readout, validation, title


def chapter(label: str, value: str, children: list) -> dcc.Tab:
    return dcc.Tab(label=label, value=value, className="chapter",
                   selected_className="chapter--active", children=html.Div(children, className="chapter-page"))


TABLE_STYLE = dict(
    style_table={"overflowX": "auto"},
    style_cell={"fontFamily": "'IBM Plex Sans', Arial, sans-serif", "fontSize": 12, "padding": "9px 12px",
                "border": "none", "borderBottom": f"1px solid {GRID}", "backgroundColor": "transparent",
                "color": INK, "whiteSpace": "normal", "minWidth": 90, "maxWidth": 260, "textAlign": "left"},
    style_header={"fontFamily": MONO, "fontSize": 10, "fontWeight": 500, "textTransform": "uppercase",
                  "letterSpacing": "0.06em", "color": INK2, "backgroundColor": "transparent",
                  "borderBottom": f"1px solid {INK}"},
    style_filter={"backgroundColor": "transparent", "borderBottom": f"1px solid {GRID}"},
    style_data_conditional=[{"if": {"state": "active"}, "backgroundColor": WASH, "border": "none"}],
)

# ------------------------------------------------------------ resource planner

@lru_cache(maxsize=2)
def _validate_facility_snapshot(_token: str) -> None:
    try:
        study_types = pd.read_parquet(FACILITIES_PATH, columns=["study_type"])
    except Exception as exc:
        raise RuntimeError(
            "The facility snapshot is legacy/unfiltered. Run `python -m py.ctgov` before planning."
        ) from exc
    types = {str(value).upper() for value in study_types["study_type"].dropna().unique()}
    if types != {"INTERVENTIONAL"}:
        raise RuntimeError("Planning requires a fully rebuilt INTERVENTIONAL-only facility snapshot.")


@lru_cache(maxsize=6)
def _facilities(token: str, cause: str = "", protocol: str = "") -> pd.DataFrame:
    columns = ["nct_id", "cause_code", "year", "country_iso3", "facility_key", "anonymised",
               "location_status", "overall_status", "facility", "city"]
    if not FACILITIES_PATH.exists():
        return pd.DataFrame(columns=columns)
    _validate_facility_snapshot(token)
    filters = []
    if cause:
        filters.append([("cause_code", "==", cause)])
    if protocol:
        filters.append([("nct_id", "==", protocol)])
    try:
        frame = pd.read_parquet(FACILITIES_PATH, columns=columns, filters=filters or None)
        mask = frame["anonymised"].eq(False) & frame["facility_key"].notna()
        keys = frame.loc[mask, "facility_key"].unique()
        canonical = {}
        for key in keys:
            parts = key.split("|", 2)
            if len(parts) == 3:
                iso, city, name = parts
                canonical[key] = facility_key(name, city, iso)
        frame.loc[mask, "facility_key"] = frame.loc[mask, "facility_key"].map(canonical).fillna(frame.loc[mask, "facility_key"])
        return frame
    except (KeyError, ValueError) as exc:
        raise RuntimeError("Rebuild the facility snapshot with site recruitment status before screening.") from exc


@lru_cache(maxsize=2)
def _resources(_token: str) -> pd.DataFrame:
    if not RESOURCES_PATH.exists():
        raise FileNotFoundError("Run `python -m py.resources` to create the country resource layer.")
    return pd.read_parquet(RESOURCES_PATH)


def _money(value: float) -> str:
    if not np.isfinite(value):
        return "Not available"
    if abs(value) >= 1e6:
        return f"US${value / 1e6:,.2f}M"
    return f"US${value:,.0f}"


TRIAL_FIELDS = (
    ("Enrolment target", "trial-target", 300, 1, 1, "Participants for this trial"),
    ("Recruitment window (months)", "trial-months", 12, 1, 1, "Months from the planned launch to the enrolment deadline"),
    ("Local rate override (optional)", "trial-rate-override", None, 0, 0.01, "Participants per open site per month"),
    ("Site budget (US$)", "trial-budget", 2_500_000, 0, 1000, "Amount available for site costs"),
    ("Start-up cost per site (US$)", "trial-startup", PLANNER.get("study_startup_cost", 25_000), 0, 1000,
     "One-time cost for each site"),
    ("Cost per enrolled participant (US$)", "trial-participant-cost", 5_000, 0, 100,
     "Direct site costs across the participant’s time in the study"),
)
SITE_MIXES = {"a": "Mix A", "b": "Mix B"}
SITE_MIX_METRICS = {
    "frequent_transit_pct": "Sites reporting very frequent participant public transport use (%)",
    "clinical_staff_per_site": "Clinical staff per site",
    "trials_per_site_year": "Trials per site per year",
}


def _site_mix_panel():
    site_types = causal_designs()["site"].site_types
    return html.Details([
        html.Summary("Compare site mixes with Tufts benchmarks"),
        html.P("Enter the number of sites of each type in up to two proposed mixes. "
               "The table weights the survey figures by your site counts. Blank counts contribute zero sites."),
        html.Div([
            html.Fieldset([
                html.Legend(mix_name),
                html.Div([
                    html.Div([
                        html.Label(label, htmlFor=f"site-mix-{mix}-{key}"),
                        dcc.Input(id=f"site-mix-{mix}-{key}", type="number", min=0, step=1, debounce=True,
                                  className="money-input", persistence=True, persistence_type="session"),
                    ], className="planner-field")
                    for key, label in site_types
                ], className="plan-fields"),
            ])
            for mix, mix_name in SITE_MIXES.items()
        ], className="plan-inputs"),
        html.Div(id="site-mix-benchmarks", role="status"),
        html.P(f"{PLANNING_BENCHMARKS['site_landscape']['survey_year']} site survey. "
               "Site staff reported public transport use, staffing and trial volume. "
               "Use the comparison to guide local feasibility checks.", className="workflow-hint"),
        html.A("Tufts CSDD study, Tables 6 and 7", href=TUFTS_SITE_LANDSCAPE_URL),
    ], className="workflow-disclosure activation-controls")


def trial_plan_content() -> list:
    def fields(items):
        return html.Div([
            html.Div([
                html.Label(label, htmlFor=input_id),
                dcc.Input(id=input_id, type="number", min=minimum, step=step, value=value,
                          max=120 if input_id == "trial-months" else None,
                          placeholder="Use published rate" if input_id == "trial-rate-override" else None,
                          debounce=True, className="money-input", persistence_type="session"),
                html.Small(note),
            ], className="planner-field")
            for label, input_id, value, minimum, step, note in items
        ], className="plan-fields")

    return [
        html.Header([
            html.H1(id="trial-plan-title", className="workflow-title"),
            html.P("Enter the enrolment target and site budget to see where to assess sites.",
                   className="workflow-intro"),
        ], className="workflow-header"),
        html.Div([
            html.Section([html.H2("Enrolment assumptions"), fields(TRIAL_FIELDS[:3]),
                          html.P(id="trial-rate-source", className="workflow-hint", role="status")],
                         className="workflow-card"),
            html.Section([html.H2("Site budget and costs"), fields(TRIAL_FIELDS[3:]),
                          html.P("These estimates use common site costs. Budget for central trial costs separately.",
                                 className="workflow-hint")], className="workflow-card"),
        ], className="plan-inputs"),
        html.Details([
            html.Summary("Screen site activation risks"),
            html.Label("Your protocol’s registry ID (optional)", htmlFor="trial-protocol-id"),
            dcc.Input(id="trial-protocol-id", type="text", debounce=True, className="money-input",
                      autoComplete="off", persistence_type="session"),
            dcc.Checklist(id="trial-competing-policy", value=["exclude"], persistence_type="session", options=[
                {"label": "Exclude sites with ongoing same-disease trials or unresolved registry status",
                 "value": "exclude"},
            ]),
            html.P("Atlas checks previously listed sites against the saved facility snapshot. "
                   "Matching sites for the same ongoing protocol are excluded from the new-site allocation.",
                   className="workflow-hint"),
        ], className="workflow-disclosure activation-controls"),
        dcc.Loading(html.Div(id="trial-plan-result"), type="dot", color=VERMILION),
        _site_mix_panel(),
        html.Button("Test a recruitment decision", id="open-causal-workspace", n_clicks=0,
                    className="workflow-action"),
    ]


@callback(
    [Output(input_id, "persistence") for _, input_id, *_ in TRIAL_FIELDS],
    Output("trial-protocol-id", "persistence"), Output("trial-competing-policy", "persistence"),
    Input("cause", "value"),
)
def trial_assumption_scope(cause_code):
    return [cause_code] * (len(TRIAL_FIELDS) + 2)


def _recruitment_benchmark(cause):
    evidence = PLANNING_BENCHMARKS["recruitment"]
    if cause in evidence["disease"]:
        return evidence["disease"][cause]
    return next((row for row in evidence["therapeutic"] if cause in row["diseases"]), evidence["industry"])


@callback(
    Output("trial-rate-source", "children"), Input("cause", "value"), Input("trial-rate-override", "value"),
)
def trial_rate_source(cause, override):
    benchmark = _recruitment_benchmark(cause)
    rate = benchmark["median"]
    label = benchmark["label"]
    if override is not None:
        return [f"Using your override of {override:g} participants per open site per month. Published comparison: ",
                html.A(f"{label}, {rate:.2f}", href=benchmark["source"]), "."]
    stage = benchmark.get("participant_stage")
    unit = f"{stage} participants" if stage else "participants"
    return [html.Strong(f"Using {rate:.2f} {unit} per site per month. "),
            html.A(label, href=benchmark["source"]), f". {benchmark['cohort']}."]


METHOD_PARAMS = {
    "lookback": FORECAST_LOOKBACK, "horizon": FORECAST_HORIZON,
    "sim_draws": SIMULATION_DRAWS, "seed": 42,
}


def methods_tab_content() -> html.Div:
    parts = methods_sections(METHOD_PARAMS)
    contents = html.Nav([html.B("Contents")] + [html.A(title, href=f"#{anchor}") for anchor, title, _ in parts]
                        + [html.A("Worked example on your selection", href="#worked-example")], className="methods-nav")
    blocks = [html.Section([html.H3(title), dcc.Markdown(body, mathjax=True, className="methods-md")],
                           id=anchor, className="methods-section") for anchor, title, body in parts]
    example = html.Section([
        html.H3("Worked example on your selection"),
        html.P("The formulas above, evaluated on the disease and years chosen at the top of the page.", className="methods-note"),
        dcc.Loading(dcc.Markdown(id="methods-example", mathjax=True, className="methods-md"), type="dot"),
    ], id="worked-example", className="methods-section")
    validation = html.Details([
        html.Summary("Forecast model validation"),
        figure_block(None, "Forecast errors by horizon", "Models are compared on the same past years within each horizon.",
                     "forecast-validation"),
    ], className="methods-section")
    return html.Div([contents, html.Div([*blocks, example, validation], className="methods-body")], className="methods-layout")


def evidence_roadmap_content() -> html.Section:
    """High-level pathway from public-data signals to decision-grade evidence."""
    rows = [
        (
            "Trial participation",
            "Registered study-country activity",
            "Actual participant enrolment by country",
            "Sponsor CTMS/EDC or verified study results with geography",
            "Public results pilot",
            "The Enrolment chapter shows reconciled counts and estimates where the model passes validation.",
        ),
        (
            "Site capability",
            "Historical facility listings",
            "Verified recruitment and operational capacity",
            "Site qualification plus activation, screening, enrolment, retention and quality metrics",
            "External validation required",
            "Past registry activity is a discovery signal, not measured spare capacity.",
        ),
        (
            "Clinical specificity",
            "Broad disease classification",
            "Disease subtype, stage and severity",
            "Eligibility and condition text mapped to controlled clinical terminology, then clinician-reviewed",
            "Registry classifications available",
            "The Enrolment filter shows narrower MeSH terms and explicit stage or severity labels from registered conditions.",
        ),
        (
            "Patient need",
            "WHO DALYs",
            "Incidence, prevalence and protocol-eligible population",
            "WHO and disease-specific surveillance; licensed burden estimates; protocol-specific eligibility funnel",
            "Public data partly available",
            "Eligible population is not prevalence: apply age, biomarker, severity, treatment and access criteria.",
        ),
        (
            "Representation",
            "Country-level equity",
            "Within-country and demographic representation",
            "Geocoded participant aggregates linked to appropriate population benchmarks and privacy controls",
            "External participant data required",
            "Compare like with like by disease, geography, age, sex and reporting period; suppress small cells.",
        ),
        (
            "Economics",
            "Entered site costs with budget and cost uncertainty",
            "Protocol- and country-specific actual costs",
            "Approved budgets, contracts, invoices and finance-coded actuals with a common cost taxonomy",
            "Public contract evidence available for a single protocol",
            "For budget decisions, reconcile historical contract evidence to current approved inputs and paid invoices.",
        ),
    ]

    header = html.Div([
        html.Div("Domain"), html.Div("Current methodology"), html.Div("Recommended enhancement"),
        html.Div("Validated evidence needed"), html.Div("Readiness"),
    ], className="roadmap-row roadmap-head")
    body = []
    for domain, current, enhancement, evidence, readiness, guardrail in rows:
        body.append(html.Div([
            html.Div(domain, className="roadmap-domain"),
            html.Div(current),
            html.Div(enhancement),
            html.Div([html.Span(evidence), html.Small(guardrail)]),
            html.Div(readiness, className="roadmap-status"),
        ], className="roadmap-row"))

    return html.Section([
        html.Div([
            html.Span("Evidence roadmap", className="fig-no"),
            html.H3("Advance the platform in evidence-gated stages"),
        ], className="fig-head"),
        html.P(
            "The current public-data model remains the reproducible screening layer. Enhanced measures are "
            "introduced only when their required evidence is available and validated; missing inputs remain "
            "explicit rather than being estimated from a weaker proxy.",
            className="roadmap-intro",
        ),
        html.Div([header] + body, className="roadmap-table"),
        html.Div([
            html.B("Minimum validation gate"),
            html.Span(
                "Record source owner, cohort definition, geography, observation period, refresh date, "
                "completeness, transformation logic and independent domain review before a new measure can "
                "influence prioritisation. Until then it is labelled contextual or experimental."
            ),
        ], className="roadmap-gate"),
    ], className="table-block evidence-roadmap")


def enrolment_tab_content() -> list:
    return [
        html.P(
            "Country counts come from posted ClinicalTrials.gov results. Estimates use the same disease, "
            "trial phase and geography, and appear only where comparable reported trials support them.",
            className="chapter-intro",
        ),
        html.Div([
            html.Label("Clinical classification", htmlFor="enrolment-class"),
            dcc.Dropdown(
                id="enrolment-class", value="all", clearable=False,
                options=[{"label": "All clinical classifications", "value": "all"}],
            ),
            html.Small(
                "Classifications describe the trial population. Trials can contribute to more than one classification."
            ),
        ], className="instrument enrolment-classification"),
        html.P(id="enrolment-status", className="chapter-intro", role="status"),
        html.Section([
            ledger_item("Studies checked", "enrolment-checked"),
            ledger_item("With reported country counts", "enrolment-observed"),
            ledger_item("With model estimates", "enrolment-estimated"),
            ledger_item("Country counts unresolved", "enrolment-unresolved"),
        ], className="ledger ledger-4"),
        html.Section([
            html.Div(html.H3("Where enrolment evidence is strongest"), className="fig-head"),
            dcc.Graph(id="enrolment-country-evidence", config={"displayModeBar": False}),
            dash_table.DataTable(
                id="enrolment-countries", page_size=12, filter_action="native", sort_action="native",
                export_format="csv", **TABLE_STYLE,
            ),
        ], className="table-block"),
        html.Details([
            html.Summary("How the enrolment model performed"),
            html.Div(id="enrolment-validation", className="narrative"),
        ], className="workflow-disclosure"),
    ]


CAUSAL_QUESTIONS = {
    "reminder": {
        "label": "Follow up unanswered postal invitations",
        "question": "Does telephone follow-up after an unanswered postal invitation improve enrolment?",
        "strategies": ("Telephone reminder", "Usual follow-up without a telephone reminder"),
        "before": "Random assignment within the source studies",
        "exposure": "Telephone reminder offered",
        "mediator": "Invitation revisited",
        "outcome": "Participant enrolment",
        "measure": "Absolute change in the proportion enrolling after an unanswered postal invitation.",
        "start": "After the initial postal invitation has gone unanswered.",
        "need": ("A similar recruitment pathway and a low starting recruitment rate", "Local staffing and call costs"),
        "timing": "The review reports less certainty of benefit where baseline recruitment exceeds 10%.",
    },
    "multimedia": {
        "label": "Add multimedia to an invitation",
        "question": "Does providing a link to multimedia alongside printed information improve enrolment?",
        "strategies": ("Printed information plus multimedia access", "Printed information only"),
        "before": "Random assignment within the source studies",
        "exposure": "Multimedia link offered",
        "mediator": "Opportunity to learn about the study",
        "outcome": "Participant enrolment",
        "measure": "Effect of offering multimedia on actual enrolment after invitation.",
        "start": "When the trial invitation is sent.",
        "need": ("Comparable invitation and consent process", "Local fit for the population and access to multimedia"),
        "timing": "The strategy measured is the offer of a link. Usage and subgroup effects require separate evidence.",
    },
    "trial": {
        "label": "Open more sites at launch",
        "question": "Would opening more sites at launch help the trial reach its target on time?",
        "strategies": ("Open more sites at launch", "Open fewer sites and add them as needed"),
        "before": "Trial size, eligibility and sponsor resources",
        "exposure": "Sites at launch",
        "mediator": "Recruitment opportunities",
        "outcome": "Trial target met on time",
        "measure": "Difference in the share of trials reaching their original enrolment target by the original deadline.",
        "start": "When the initial site strategy is agreed, before recruitment begins.",
        "need": ("Dated initial site plans for both strategies", "Original targets and deadlines",
                 "Enrolment counts as of those deadlines"),
        "timing": "Record sites added after slow recruitment separately. Those additions may be a response to an early shortfall.",
    },
    "site": {
        "label": "Activate sites sooner",
        "question": "Would a faster activation schedule help more sites meet their targets?",
        "strategies": ("Schedule opening within 30 days", "Schedule opening within 60 days"),
        "before": "Site staffing, patient access and local approvals",
        "exposure": "Early activation strategy",
        "mediator": "Days open to recruit",
        "outcome": "Site target met on time",
        "measure": "Difference in the share of sites reaching their quota by the same follow-up date.",
        "start": "At site authorisation, before either opening schedule begins.",
        "need": ("Dated activation schedules and actual opening dates", "Local quotas and a common follow-up horizon",
                 "Dated enrolment counts, including zero-enrolment sites"),
        "timing": "Count every eligible site from authorisation. Opening later must not give a site a different observation window.",
    },
    "representation": {
        "label": "Offer travel support",
        "question": "Would offering travel support increase participation among eligible patients?",
        "strategies": ("Offer travel support at invitation", "Use usual arrangements"),
        "before": "Distance, transport access and local patient mix",
        "exposure": "Travel support offered",
        "mediator": "Ability to attend",
        "outcome": "Enrolment by group",
        "measure": "Difference in the share of eligible invitees who enrol within the same follow-up period, by demographic group.",
        "start": "When an eligible person is first invited.",
        "need": ("Dated invitations and support offers", "Eligible invitees by demographic group",
                 "Enrolment outcomes by group at a common follow-up date"),
        "timing": "Use everyone eligible and invited as the denominator. Baseline demographics describe the people who joined.",
    },
}


def trial_evidence_content() -> list:
    return [
        html.Header([
            html.H1(id="trial-evidence-title", className="workflow-title"),
            html.P("Choose a decision to see what it would change, what to measure and where the evidence is incomplete.",
                   className="workflow-intro"),
        ], className="workflow-header"),
        html.Section([
            html.H2("Choose a recruitment decision", id="causal-question-label"),
            dcc.RadioItems(id="trial-evidence-question", value="reminder",
                           options=[{"label": q["label"], "value": key} for key, q in CAUSAL_QUESTIONS.items()],
                           className="decision-options"),
            html.Div(id="trial-evidence-causal"),
            html.Div([
                html.H3("How the decision could affect recruitment"),
                html.Div(id="trial-evidence-dag"),
            ], className="decision-graph-panel"),
            html.Details([html.Summary("Evidence requirements and applicability"),
                          html.Div(id="trial-evidence-requirements")], className="workflow-disclosure decision-requirements"),
        ], className="workflow-card causal-workspace"),
        html.Details([
            html.Summary("What past trials reported"),
            html.P(id="trial-evidence-summary", className="workflow-hint", role="status"),
            html.Div(id="trial-evidence-coverage"),
            html.Label("View", htmlFor="trial-evidence-dimension"),
            dcc.Dropdown(
                id="trial-evidence-dimension", value="countries", clearable=False,
                options=[{"label": "Where participants enrolled", "value": "countries"},
                         {"label": "Can recruitment outcomes be assessed?", "value": "coverage"},
                         {"label": "Source-checked reasons for stopping", "value": "stops"},
                         *[{"label": label, "value": key} for key, label in DIMENSIONS.items()]],
            ),
            dcc.Loading(dcc.Graph(id="trial-evidence-chart", config={"displayModeBar": False}), type="dot"),
            html.P(id="trial-evidence-chart-note", className="workflow-hint"),
        ], className="workflow-disclosure"),
    ]


@lru_cache(maxsize=3)
def _raw_enrolment_source(cause_code: str, _mtime: int) -> dict:
    return read_enrolment(cause_code)


@lru_cache(maxsize=3)
def _enrolment_source(cause_code: str, mtime: int, _taxonomy_mtime: int) -> dict:
    raw = _raw_enrolment_source(cause_code, mtime)
    narrower = taxonomy().get(cause_code, frozenset())
    records = [{**row, "classifications": classifications(cause_code, row, narrower)} for row in raw["records"]]
    counts = Counter(term for row in records if row["interventional"] for term in row["classifications"])
    return {**raw, "records": records, "classification_counts": dict(counts)}


@lru_cache(maxsize=4)
def _enrolment_analysis(cause_code: str, mtime: int, taxonomy_mtime: int, selected_class: str) -> tuple[dict, list, dict]:
    snapshot = _enrolment_source(cause_code, mtime, taxonomy_mtime)
    if selected_class != "all":
        snapshot = {
            **snapshot,
            "records": [row for row in snapshot["records"] if selected_class in row["classifications"]],
            "missing_from_api": [],
        }
    rows, report = analyse_enrolment(snapshot)
    return snapshot, rows, report


def _enrolment_snapshot(cause_code: str, selected_class: str | None = None) -> tuple[dict, list, dict] | None:
    if cause_code not in DISEASE_PATTERNS:
        return None
    try:
        mtime = enrolment_path(cause_code).stat().st_mtime_ns
    except FileNotFoundError:
        return None
    mesh_mtime = taxonomy_stamp()
    source = _enrolment_source(cause_code, mtime, mesh_mtime)
    selected_class = selected_class if selected_class in source["classification_counts"] else "all"
    return _enrolment_analysis(cause_code, mtime, mesh_mtime, selected_class)


def _enrolment_table(rows: list[dict], headers: tuple[str, ...]) -> tuple[list, list]:
    columns = [
        {"name": header, "id": header, "type": "text" if header == "Country" else "numeric"}
        for header in headers
    ]
    return rows, columns


def _enrolment_validation(report: dict, rows: list) -> list:
    checked = sum(row["decision"] == "Reported and reconciled" for row in rows)
    eligible = sum(bool(row["actual"] and row["interventional"]) for row in rows)
    parts = [
        html.P(f"{checked:,} of {eligible:,} studies with a positive actual total in this selection "
               "have country counts that reconcile to that total."),
        html.P(f"Multi-country model: {report['state']}. "
               f"{report['eligible_reported']} comparable reported trials were available. "
               f"{report['training']} used for fitting, {report['calibration']} of "
               f"{report['calibration_available']} for interval calibration, and {report['test']} of "
               f"{report['test_available']} for later testing."),
    ]
    if report["model_error"] is not None:
        parts.append(html.P(
            f"Average held-out allocation error: {report['model_error']:.1%} for the model, "
            f"{report['site_error']:.1%} when split by listed sites, and {report['equal_error']:.1%} "
            f"for an equal split. Lower is better. The trial-wide 90% target bands contained every "
            f"country count in {report['coverage']:.0%} of tested trials."
        ))
        phase_rows = [
            html.Li(f"Phase {phase}: {result['trials']} tested, {result['coverage']:.0%} interval coverage, "
                    f"{'passed' if result['passes'] and report['state'] == 'Estimation enabled' else 'withheld'}.")
            for phase, result in report["phase_test"].items()
        ]
        parts.append(html.Ul(phase_rows))
    single = report["single_country"]
    country_checks = [
        html.Li(f"{iso}: {check['matched']}/{check['tested']} later trials matched. "
                f"Lower agreement bound {check['lower']:.1%}. "
                + (f"Supported phases: {', '.join(check['phases'])}."
                   if check["phases"] else "No phase passed its agreement check."))
        for iso, check in sorted(single.items()) if check["passes"]
    ]
    bases = Counter(row["estimate_basis"] for row in rows if row["estimate_basis"])
    parts.append(html.P(
        f"Single-country inference filled {bases['Single listed country']:,} studies in this selection. "
        f"The multi-country model filled {bases['Multi-country model']:,}."
    ))
    if country_checks:
        parts.append(html.Details([html.Summary("Single-country validation results"), html.Ul(country_checks)]))
    skipped = Counter(row["decision"] for row in rows if not row["observed"] and not row["estimates"])
    if skipped:
        parts.append(html.Details([
            html.Summary("Why study counts are unresolved"),
            html.Ul([html.Li(f"{reason}: {total:,}") for reason, total in skipped.most_common()]),
        ]))
    parts.append(html.P(
        "Trials that publish a country breakdown may differ from trials that leave it blank. "
        "The country table covers the available study results and model estimates in this snapshot."
    ))
    return parts


# The disease menu is grouped: a disabled heading row precedes each group.
cause_options = []
for group_name, group_causes in DISEASE_GROUPS:
    cause_options.append({"label": group_name.upper(), "value": f"group:{group_name}", "disabled": True})
    cause_options.extend({"label": DISEASE_PATTERNS[code][0], "value": code} for code in group_causes)
initial_cause = DISEASE_GROUPS[0][1][0]
# Five-yearly ticks plus the current year, dropping ticks too close to it to read.
year_marks = {year: str(year) for year in range(FIRST_YEAR, CURRENT_YEAR - 2, 5)}
year_marks[CURRENT_YEAR] = str(CURRENT_YEAR)

app = Dash(
    __name__, title="Trial Equity Atlas", update_title="Recomputing…",
    meta_tags=[{"name": "viewport", "content": "width=device-width, initial-scale=1"}],
)
server = app.server


@server.get("/health")
def health() -> tuple[dict[str, str], int]:
    """Fast readiness endpoint for Railway and container health checks."""
    return {"status": "ok"}, 200

def exploration_tabs() -> dcc.Tabs:
    return dcc.Tabs(id="explore-tabs", value="overview", className="explore-tabs", mobile_breakpoint=0, children=[
        chapter("Overview", "overview", [
            html.Section([
                html.H1(id="headline", className="headline"),
                html.P(id="dek", className="dek"),
            ], className="summary"),
            html.Section([
                ledger_item("Trial placements", "kpi-sites", "kpi-sites-detail"),
                ledger_item("Countries reached", "kpi-countries", "kpi-countries-detail"),
                ledger_item("Alignment", "kpi-alignment", "kpi-alignment-detail"),
                ledger_item("Burden underserved", "kpi-underserved", "kpi-underserved-detail"),
                ledger_item("Theil divergence", "kpi-theil", "kpi-theil-detail"),
            ], className="ledger ledger-5"),
            html.Div([
                figure_block(1, "Where trials go, relative to where disease is", "Rust and teal show activity below and above a DALY-proportional reference. Unshaded areas have missing burden or fewer than five expected placements.", "equity-map"),
                figure_block(2, "The largest gaps", "Additional placements each country would need to reach parity on its own. Each figure assumes no other country changes, so they do not add up.", "priority-bars"),
            ], className="spread spread-2-1"),
            html.Div([
                figure_block(3, "Burden against trials, country by country", "Each circle is a country, sized by burden. On the dotted diagonal trials match burden exactly; below it, a country is under-researched. Both axes are logarithmic.", "alignment-scatter", "Share of burden"),
                figure_block(4, "Countries by equity band", "Count of countries in each band of the equity ratio, from critical (under half their fair share) to high (over double).", "er-distribution"),
            ], className="spread spread-1-1"),
            html.Div([
                figure_block(None, "Trials registered elsewhere", "The fifteen highest-burden countries. Grey counts ClinicalTrials.gov only. Teal adds trials estimated to be registered only in other registries, with the 90% range as a band. The Coverage-adjusted view uses the middle estimate. The dotted line marks parity.", "registry-gap-chart", "Equity ratio (log scale)"),
                html.Aside([html.Div("Estimate, 2021 to 2025", className="aside-title"),
                            html.Div(id="registry-gap-readout", className="narrative")], className="aside"),
            ], className="spread spread-2-1"),
            html.Section([
                html.Div([html.Span("Table", className="fig-no"), html.H3("Trials registered elsewhere, by country")], className="fig-head"),
                dash_table.DataTable(id="registry-gap-table", page_size=10, filter_action="native", sort_action="native",
                                     export_format="csv", **TABLE_STYLE),
            ], className="table-block"),
        ]),
        chapter("Forecast", "forecast", [
            html.Div([
                figure_block(None, html.Span(id="forecast-disease-title"),
                             "Annual interventional study-country placements. The shaded band shows the 80% target range.",
                             "forecast-chart", "Trial start year"),
                html.Aside([html.Div("Forecast by year", className="aside-title"), html.Div(id="forecast-readout", className="narrative")], className="aside"),
            ], className="spread spread-2-1"),
        ]),
        chapter("Portfolio scenarios", "scenario", [
            html.P("Add a number of new placements, choose how to share them out, and see how the distribution would change. Uncertainty comes from 500 simulations that vary burden and where the placements land.", className="chapter-intro"),
            html.Div([
                html.Div([html.Label("Placements to add"), dcc.Slider(id="extra-sites", min=0, max=1000, step=25, value=250, marks={0: "0", 250: "250", 500: "500", 750: "750", 1000: "1,000"}, className="plain-slider")], className="instrument"),
                html.Div([html.Label("Allocation rule"), dcc.RadioItems(id="strategy", options=["Equity gap", "Disease burden", "Hybrid"], value="Equity gap", inline=True, className="choice")], className="instrument"),
            ], className="instruments instruments-2"),
            html.Section([
                ledger_item("Projected alignment", "scenario-alignment", "scenario-alignment-range"),
                ledger_item("Projected Theil", "scenario-theil", "scenario-theil-range"),
                ledger_item("Countries receiving placements", "scenario-recipients", detail="Whole-number allocation"),
            ], className="ledger ledger-3"),
            html.Div([
                figure_block(6, "Where the new placements go", "Top recipients under the chosen rule.", "allocation-bars"),
                figure_block(7, "Equity ratio before and after", "The twenty highest-burden countries. Grey shows the baseline and teal shows the result. The dotted line marks parity.", "scenario-comparison", "Equity ratio (log scale)"),
            ], className="spread spread-1-1"),
        ]),
        chapter("Enrolment", "enrolment", enrolment_tab_content()),
        chapter("Methods", "methods", [methods_tab_content()]),
        chapter("Evidence quality", "quality", [
            html.Div([
                html.Section([html.Div("Coverage", className="aside-title"), html.Div(id="quality-summary", className="quality-grid")], className="aside"),
                html.Section([html.Div("Provenance", className="aside-title"), html.Div(id="provenance", className="provenance")], className="aside"),
            ], className="spread spread-1-1"),
            evidence_roadmap_content(),
            html.Section([
                html.Div([html.Span("Table", className="fig-no"), html.H3("Country-level analytical table")], className="fig-head"),
                dash_table.DataTable(id="country-table", page_size=15, filter_action="native", sort_action="native", export_format="csv", **TABLE_STYLE),
            ], className="table-block"),
        ]),
    ])


app.layout = html.Div(
    [
        dcc.Store(id="snapshot-token", data=_snapshot_token()),
        dcc.Interval(id="snapshot-poll", interval=POLL_MS, n_intervals=0),
        # Fixed control bar: what you are looking at is always in reach.
        html.Header([
            html.Div("Trial Equity Atlas", className="bar-brand"),
            html.Div([
                html.Label("Disease", htmlFor="cause", className="bar-label"),
                dcc.Dropdown(id="cause", options=cause_options, value=initial_cause, clearable=False, searchable=True,
                             maxHeight=460, optionHeight=34, placeholder="Search diseases", className="bar-select"),
            ], className="bar-field bar-disease"),
            html.Div([
                html.Div([html.Span("Evidence years", className="bar-label"), html.Span(id="years-label", className="years-label")],
                         className="bar-field-head"),
                dcc.RangeSlider(id="years", min=FIRST_YEAR, max=CURRENT_YEAR, step=1, value=DEFAULT_YEARS,
                                marks=year_marks, allowCross=False, pushable=0, updatemode="mouseup",
                                tooltip={"placement": "bottom", "always_visible": False}, className="year-slider"),
            ], className="bar-field bar-years"),
            html.Div([
                html.Label("Data view", htmlFor="data-view", className="bar-label"),
                dcc.Dropdown(id="data-view", options=[{"label": view, "value": view} for view in DATA_VIEWS],
                             value=DEFAULT_VIEW, clearable=False, searchable=False, className="bar-select"),
            ], className="bar-field bar-view",
               title="Observed: registry records only, the reproducible baseline. Coverage-adjusted: adds an "
                     "estimate of trials registered only in other registries, 2021 to 2025, for exploratory "
                     "prioritisation. Uncertainty: shows whether each country's gap holds across the estimate's "
                     "simulations."),
            html.Div([
                html.Span(id="freshness-badge", className="freshness-badge"),
                html.Span(id="last-updated", className="bar-updated"),
                html.Button("Refresh", id="refresh-live", n_clicks=0, className="text-button"),
                html.Div(id="refresh-message", className="refresh-message"),
            ], className="bar-meta"),
        ], className="control-bar"),
        dcc.Tabs(id="workspace-tabs", value="planner", className="chapters", parent_className="chapters-parent", mobile_breakpoint=0, children=[
            chapter("Plan a trial", "planner", trial_plan_content()),
            chapter("Test a decision", "trial-evidence", trial_evidence_content()),
            chapter("Evidence & methods", "explore", [exploration_tabs()]),
        ]),
        html.Footer([
            html.Span("Trial planning and research evidence"),
            html.Span("Sources: ClinicalTrials.gov" + (" · WHO ICTRP" if ICTRP_PATH.exists() else "")
                      + " · WHO Global Health Estimates · World Bank ICP and WDI"),
        ], className="colophon"),
    ],
    className="atlas",
)


@callback(
    Output("enrolment-class", "options"),
    Output("enrolment-class", "value"),
    Input("cause", "value"), Input("snapshot-poll", "n_intervals"),
    State("enrolment-class", "value"),
)
def enrolment_class_options(cause_code, _ticks, selected):
    default = [{"label": "All clinical classifications", "value": "all"}]
    if cause_code not in DISEASE_PATTERNS:
        return default, "all"
    try:
        source = _enrolment_source(cause_code, enrolment_path(cause_code).stat().st_mtime_ns, taxonomy_stamp())
    except FileNotFoundError:
        return default, "all"
    counts = source["classification_counts"]
    order = sorted(counts, key=lambda label: (label in (UNAVAILABLE, UNSPECIFIED), -counts[label], label))
    options = [{"label": f"{label} ({counts[label]:,} trials)", "value": label} for label in order]
    return default + options, selected if selected in counts else "all"


@callback(
    Output("enrolment-status", "children"),
    Output("enrolment-checked", "children"),
    Output("enrolment-observed", "children"),
    Output("enrolment-estimated", "children"),
    Output("enrolment-unresolved", "children"),
    Output("enrolment-countries", "data"),
    Output("enrolment-countries", "columns"),
    Output("enrolment-validation", "children"),
    Output("enrolment-country-evidence", "figure"),
    Input("cause", "value"), Input("years", "value"), Input("snapshot-poll", "n_intervals"),
    Input("enrolment-class", "value"),
)
def render_enrolment(cause_code, years, _ticks, selected_class):
    loaded = _enrolment_snapshot(cause_code, selected_class)
    if loaded is None:
        message = "No enrolment snapshot is available for the selected disease."
        return message, "—", "—", "—", "—", [], [], [], _distribution_plot({}, message, "Share (%)")
    snapshot, records, report = loaded
    start, end = sorted(years)
    selected = [row for row in records if start <= row["year"] <= end]
    unavailable = sum(start <= row["year"] <= end for row in snapshot["missing_from_api"])
    country_rows = {}
    names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
    resolved = 0
    estimated = 0
    headers = ("Country", "Reconciled participants", "Share of reconciled enrolment (%)",
               "Model-estimated participants", "Studies with unresolved country enrolment")
    for row in selected:
        observed, estimates = row["observed"], row["estimates"]
        resolved += bool(observed)
        estimated += bool(estimates)
        for iso in set(row["sites"]) | set(observed) | set(estimates):
            country = country_rows.setdefault(iso, [0, 0, 0])
            country[0] += observed.get(iso, 0)
            country[1] += estimates.get(iso, (0,))[0]
            if iso in row["sites"] and not observed and not estimates:
                country[2] += 1
    quantified = sum(direct for direct, _, _ in country_rows.values())
    table = []
    for iso, (direct, model, unresolved) in country_rows.items():
        table.append(dict(zip(headers, (
            names.get(iso, iso), direct or None,
            round(100 * direct / quantified, 2) if direct else None,
            model or None, unresolved,
        ))))
    table.sort(key=lambda row: (-(row[headers[1]] or 0), row["Country"]))
    chart = _distribution_plot(
        {row["Country"]: row[headers[2]] for row in table[:12] if row[headers[2]] is not None},
        "No reconciled country counts in this selection", "Share of reconciled enrolment (%)",
    )
    data, columns = _enrolment_table(table, headers)
    stamp = snapshot["source_timestamp"] or snapshot["fetched_at"]
    total = len(selected) + unavailable
    coverage = f"{resolved:,} of {total:,} selected studies ({resolved / total:.1%})" if total else "no selected studies"
    status = (f"Facility cohort date {_enrolment_cohort_date(snapshot)}. Enrolment evidence dated {stamp[:10]}. "
              f"Country shares describe the reported enrolment in {coverage} with reconciled counts. "
              "The table shows model estimates in a separate column. Results reporting is selective.")
    if unavailable:
        status += f" Registry records were unavailable for {unavailable:,} selected study IDs."
    if selected_class in snapshot["classification_counts"]:
        status += " Enrolment estimates use validation within this classification."
    return (
        status, f"{len(selected):,}", f"{resolved:,}", f"{estimated:,}",
        f"{len(selected) + unavailable - resolved - estimated:,}", data, columns,
        _enrolment_validation(report, selected), chart,
    )


@callback(
    Output("snapshot-token", "data"),
    Output("refresh-message", "children"),
    Input("snapshot-poll", "n_intervals"),
    Input("refresh-live", "n_clicks"),
    State("cause", "value"),
    prevent_initial_call=False,
)
def refresh_or_poll(_ticks: int, clicks: int, cause_code: str):
    if ctx.triggered_id == "refresh-live" and clicks:
        try:
            result = refresh(cause_code)
            return _snapshot_token(), f"Published {result['cause_name']} · {result['completed_at'][11:16]} UTC"
        except Exception as exc:
            return no_update, f"Refresh failed: {exc}"
    return _snapshot_token(), no_update


@callback(
    Output("years-label", "children"),
    Input("years", "value"),
    Input("cause", "value"),
    Input("snapshot-token", "data"),
    Input("data-view", "value"),
)
def describe_years(years: list[int], cause_code: str, token: str, view: str = DEFAULT_VIEW):
    start, end = int(years[0]), int(years[1])
    span = end - start + 1
    _, selected = _scope(token, cause_code, start, end, view)
    # Compact enough for the control bar; the full detail sits in the tooltip.
    detail = [f"{span} year{'s' if span != 1 else ''} of trial starts"]
    if end == CURRENT_YEAR:
        detail.append(f"{CURRENT_YEAR} counts studies registered so far this year")
    if len(selected):
        detail.append(f"burden from WHO estimates for {selected['burden_years'].iloc[0]}")
    return html.Span([html.B(_years_label(start, end))], title="; ".join(detail).capitalize())


@callback(
    Output("registry-gap-chart", "figure"), Output("registry-gap-readout", "children"),
    Output("registry-gap-table", "data"), Output("registry-gap-table", "columns"),
    Input("cause", "value"), Input("snapshot-token", "data"),
)
def render_registry_gap(cause_code: str, token: str):
    frame, summary = _registry_gap(token)
    empty = _base_figure()
    if frame is None or cause_code not in summary.get("by_cause", {}):
        empty.add_annotation(text="Estimate not built: run python -m py.registry_gap", x=.5, y=.5,
                             xref="paper", yref="paper", showarrow=False)
        return empty, [html.P("No estimate of trials in other registries is available.")], [], []
    quality_state, quality_reason = _disease_quality(token, cause_code)
    if quality_state == "not interpretable":
        empty.add_annotation(text="Equity comparison withheld", x=.5, y=.5, xref="paper", yref="paper", showarrow=False)
        return empty, [html.P(quality_reason)], [], []
    names = _resources(token).set_index("country_iso3")["country_name"]
    rows = frame[(frame["cause_code"] == cause_code) & (frame["burden_share"] > 0)].copy()
    rows["country_name"] = rows["country_iso3"].map(names).fillna(rows["country_iso3"])
    result = summary["by_cause"][cause_code]
    start, end = summary["window"]
    missing, align = result["missing"], result["alignment_adjusted"]
    # Name the highest-burden countries whose under-representation is no longer certain.
    lost = rows[rows["country_iso3"].isin(result["no_longer_secure"])].nlargest(5, "burden_share")["country_name"].tolist()
    others = len(result["no_longer_secure"]) - len(lost)
    if others:
        lost.append(f"{others} other{'s' if others > 1 else ''}")
    readout = [
        html.Div(f"≈{missing[1]:,.0f}", className="readout-big"),
        html.P(f"more study–country placements are likely registered outside ClinicalTrials.gov "
               f"(90% range {missing[0]:,.0f} to {missing[2]:,.0f}), beside the {result['trials_have']:,} it holds."),
        html.P(f"Alignment would be {align[1]:.0f} out of 100 (90% range {align[0]:.0f} to {align[2]:.0f}), "
               f"against {result['alignment_now']:.0f} from ClinicalTrials.gov alone."),
        html.P(f"{result['countries_securely_under']} of the {result['countries_under_now']} countries "
               f"under-represented today stay under-represented in at least "
               f"{summary['secure_probability']:.0%} of simulations."
               + (f" Not certain once other registries are added: {_and_join(lost).rstrip('.')}." if lost else "")
               + (f" {len(result['newly_under'])} more countries at or above parity today fall below it."
                  if len(result.get("newly_under", [])) > 1 else
                  " One more country at or above parity today falls below it." if result.get("newly_under") else "")),
        html.P(f"Covers trials starting {start} to {end}, whatever years are selected above. Missing trials are "
               "estimated by country from published registry totals and split across diseases using each "
               "country's disease mix. Ranges for many countries are assumed (see the evidence column). "
               "The Coverage-adjusted and Uncertainty views add the estimate to every year. Each WHO region's ratio of "
               "trials in other registries changes by year; it is estimated by MCMC from WHO Global Observatory "
               "counts by region and year and India's CTRI totals, and its uncertainty is carried into the "
               "Uncertainty view. The Observed "
               "view counts registry records only. "
               "Facilities in other registries are unknown, so facility shortlists use registry records only; "
               "the forecast follows the selected view.",
               className="chapter-note"),
    ]
    table = rows.sort_values("burden_share", ascending=False).assign(
        missing=lambda d: [f"{m:,.0f} ({lo:,.0f}–{hi:,.0f})" for m, lo, hi in
                           zip(d["missing_mid"], d["missing_low"], d["missing_high"])],
        now=lambda d: d["equity_now"].map(lambda v: f"{v:.2f}"),
        adjusted=lambda d: [f"{m:.2f} ({lo:.2f}–{hi:.2f})" for m, lo, hi in
                            zip(d["equity_adj_mid"], d["equity_adj_low"], d["equity_adj_high"])],
        chance=lambda d: d["prob_under_represented"].map(lambda v: f"{v:.0%}"),
    )[["country_name", "trials_have", "missing", "now", "adjusted", "chance", "evidence"]]
    table.columns = ["Country", "ClinicalTrials.gov placements", "Estimated in other registries (90% range)",
                     "Equity ratio today", "Equity ratio with other registries (90% range)",
                     "Chance under-represented", "Evidence"]
    return (_registry_gap_figure(rows), readout, table.to_dict("records"),
            [{"name": column, "id": column} for column in table.columns])


@callback(
    Output("kpi-sites", "children"), Output("kpi-sites-detail", "children"),
    Output("kpi-countries", "children"), Output("kpi-countries-detail", "children"),
    Output("kpi-alignment", "children"), Output("kpi-alignment-detail", "children"),
    Output("kpi-underserved", "children"), Output("kpi-underserved-detail", "children"),
    Output("kpi-theil", "children"), Output("kpi-theil-detail", "children"),
    Output("equity-map", "figure"), Output("priority-bars", "figure"),
    Output("alignment-scatter", "figure"), Output("er-distribution", "figure"),
    Output("scenario-alignment", "children"), Output("scenario-alignment-range", "children"),
    Output("scenario-theil", "children"), Output("scenario-theil-range", "children"),
    Output("scenario-recipients", "children"), Output("allocation-bars", "figure"),
    Output("scenario-comparison", "figure"), Output("quality-summary", "children"),
    Output("provenance", "children"), Output("country-table", "data"), Output("country-table", "columns"),
    Output("freshness-badge", "children"), Output("freshness-badge", "className"), Output("last-updated", "children"),
    Output("headline", "children"), Output("dek", "children"),
    Input("cause", "value"), Input("years", "value"), Input("extra-sites", "value"),
    Input("strategy", "value"), Input("snapshot-token", "data"), Input("data-view", "value"),
)
def render_dashboard(cause_code: str, years: list[int], extra_sites: int, strategy: str, token: str,
                     view: str = DEFAULT_VIEW):
    start, end = int(years[0]), int(years[1])
    view = view if view in DATA_VIEWS else DEFAULT_VIEW
    scope, selected = _scope(token, cause_code, start, end, view)
    total_sites = selected["trial_sites"].sum()
    quality_state, quality_reason = _disease_quality(token, cause_code)
    outside_count = int(scope.loc[scope["burden_dalys"].isna(), "trial_sites"].sum())
    zero_burden_count = int(scope.loc[scope["burden_dalys"].eq(0), "trial_sites"].sum())
    covered = int((selected["trial_sites"] > 0).sum())
    all_countries = len(selected)
    estimated = (_estimated_placements(token, cause_code, start, end) if view != OBSERVED
                 else pd.Series(dtype=float))
    estimated_total = float(estimated.reindex(selected["country_iso3"]).fillna(0).sum())
    gap_frame, gap_summary = _registry_gap(token)
    # The simulations describe one window. Their ranges and robustness apply only when exactly those years are
    # selected; other ranges would mix simulated and unsimulated years.
    robustness = _range_uncertainty(token, cause_code, start, end) if view == UNCERTAINTY else {}
    uncertainty_applies = bool(robustness)
    sites_detail = (f"Study–country pairs, ≈{estimated_total:,.0f} estimated in other registries"
                    if estimated_total >= 0.5 else "Study–country pairs")
    align = alignment_score(selected["trial_share"], selected["burden_share"])
    underserved_burden = selected.loc[selected["equity_ratio_display"].lt(0.8), "burden_share"].sum()
    theil = theil_index(selected["trial_share"], selected["burden_share"])
    parity = sites_to_parity(selected["trial_sites"], selected["burden_share"])
    selected["sites_to_parity"] = np.ceil(parity)
    selected["er_log"] = np.log2(selected["equity_ratio_display"].clip(lower=0.125, upper=8))

    names = _resources(token).set_index("country_iso3")["country_name"]
    selected["country_name"] = selected["country_iso3"].map(names).fillna(selected["country_iso3"])

    # Fig. 1: equity ratio map on a log2 scale, vermilion below parity.
    map_fig = go.Figure(go.Choropleth(
        locations=selected["country_iso3"], z=selected["er_log"], zmin=-3, zmax=3, colorscale=ER_SCALE,
        marker=dict(line=dict(color=PAPER, width=0.6)),
        customdata=np.column_stack([selected["country_name"], selected["equity_ratio"].fillna(0),
                                    selected["trial_sites"], selected["burden_share"]]),
        hovertemplate="<b>%{customdata[0]}</b><br>Equity ratio %{customdata[1]:.2f}<br>Placements %{customdata[2]:,.0f}"
                      "<br>Burden share %{customdata[3]:.2%}<extra></extra>",
        colorbar=dict(orientation="h", x=0.5, xanchor="center", y=-0.02, yanchor="top", len=0.46, thickness=7,
                      outlinewidth=0, tickvals=[-3, -2, -1, 0, 1, 2, 3],
                      ticktext=["0.125", "0.25", "0.5", "parity", "2", "4", "8"], tickfont=dict(size=10, color=INK2)),
    ))
    style_geo(map_fig, 460)
    if uncertainty_applies:
        chance = selected["country_iso3"].map(robustness["prob_under_represented"])
        robust_class = np.select([chance >= ROBUST, chance <= 1 - ROBUST], [-1, 1], 0).astype(float)
        robust_class[chance.isna().to_numpy()] = np.nan
        map_fig = go.Figure(go.Choropleth(
            locations=selected["country_iso3"], z=robust_class, zmin=-1, zmax=1,
            colorscale=[[0, VERMILION], [1 / 3, VERMILION], [1 / 3, "#E6E0D3"], [2 / 3, "#E6E0D3"],
                        [2 / 3, PRUSSIAN], [1, PRUSSIAN]],
            marker=dict(line=dict(color=PAPER, width=0.6)),
            customdata=np.column_stack([selected["country_name"], chance.fillna(-1),
                                        selected["equity_ratio"].fillna(0)]),
            hovertemplate="<b>%{customdata[0]}</b><br>Under-represented in %{customdata[1]:.0%} of simulations"
                          "<br>Equity ratio, middle estimate %{customdata[2]:.2f}<extra></extra>",
            colorbar=dict(orientation="h", x=0.5, xanchor="center", y=-0.02, yanchor="top", len=0.6, thickness=7,
                          outlinewidth=0, tickvals=[-2 / 3, 0, 2 / 3],
                          ticktext=[f"Under in ≥{ROBUST:.0%}", "Uncertain", f"At or above parity in ≥{ROBUST:.0%}"],
                          tickfont=dict(size=10, color=INK2)),
        ))
        style_geo(map_fig, 460)

    # Fig. 2: parity gaps, one colour (they are all gaps).
    priority = selected[selected["equity_ratio_display"].notna()].nlargest(12, "sites_to_parity").sort_values("sites_to_parity")
    priority_fig = _distribution_plot(
        dict(zip(priority["country_name"], priority["sites_to_parity"].astype(int))),
        "No countries with burden coverage", "Placements to parity", VERMILION,
    )
    if quality_state == "exploratory":
        priority_fig = _distribution_plot({}, "Ranking withheld for this exploratory cohort", "Placements to parity")

    # Fig. 3: burden share against trial share on log axes; countries with no
    # trials sit on a labelled floor so they stay visible.
    positive = selected.loc[selected["trial_share"] > 0, "trial_share"]
    # The "none" row sits half a decade below the lowest decade with data, so it
    # never collides with a percentage tick.
    floor = 10 ** (np.floor(np.log10(positive.min())) - 0.5) if len(positive) else 1e-4
    plotted = selected.assign(y=np.where(selected["trial_share"] > 0, selected["trial_share"], floor),
                              size=6 + 30 * np.sqrt(selected["burden_share"] / selected["burden_share"].max()))
    reliable = plotted["equity_ratio_display"].notna()
    under = reliable & (plotted["equity_ratio_display"] < 0.8)
    scatter = _base_figure()
    low = min(floor, plotted["burden_share"].min()) * 0.7
    high = max(plotted["y"].max(), plotted["burden_share"].max()) * 1.4
    scatter.add_trace(go.Scatter(x=[low, high], y=[low, high], mode="lines", name="Parity",
                                 line=dict(color=INK2, width=1, dash="dot"), hoverinfo="skip"))
    for mask, name, colour in ((reliable & ~under, "At or above 0.8×", PRUSSIAN), (under, "Below 0.8×", VERMILION),
                               (~reliable, "Ratio withheld", FAINT)):
        group = plotted[mask]
        ratios = group["equity_ratio_display"].map(lambda value: f"{value:.2f}" if pd.notna(value) else "Withheld")
        scatter.add_trace(go.Scatter(
            x=group["burden_share"], y=group["y"], mode="markers", name=name,
            marker=dict(color=colour, size=group["size"], opacity=0.72, line=dict(color=PAPER, width=1)),
            customdata=np.column_stack([group["country_name"], group["trial_share"], ratios, group["who_data_quality"]]),
            hovertemplate="<b>%{customdata[0]}</b><br>Burden share %{x:.2%}<br>Trial share %{customdata[1]:.2%}"
                          "<br>Equity ratio %{customdata[2]}<br>WHO data quality %{customdata[3]}<extra></extra>"))
    span_low, span_high = np.log10(low), np.log10(high)
    # The largest-burden countries cluster in one corner, so their labels are set in a
    # column to the left of the cluster, spaced apart, with a leader line to each circle.
    labelled = plotted.nlargest(6, "burden_share").assign(
        lx=lambda d: np.log10(d["burden_share"]), ly=lambda d: np.log10(d["y"])).sort_values("ly", ascending=False)
    column_x = max(labelled["lx"].min() - 0.18 * (span_high - span_low), span_low + 0.05 * (span_high - span_low))
    gap = 0.075 * (np.log10(high) - np.log10(floor))
    previous = None
    for row in labelled.itertuples():
        label_y = row.ly if previous is None else min(row.ly, previous - gap)
        previous = label_y
        scatter.add_annotation(x=row.lx, y=row.ly, ax=column_x, ay=label_y, axref="x", ayref="y",
                               text=row.country_name, showarrow=True, arrowhead=0, arrowwidth=0.8,
                               arrowcolor=INK2, standoff=row.size / 2 + 1, xanchor="right",
                               font=dict(family=MONO, size=10, color=INK), bgcolor=PAPER, borderpad=1)
    ticks = [v for v in (1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1) if low <= v <= high]
    scatter.update_xaxes(type="log", tickvals=ticks, ticktext=[_pct_tick(v) for v in ticks],
                         range=[span_low, span_high])
    y_ticks = [v for v in ticks if v > floor * 2]
    scatter.update_yaxes(type="log", title="Share of trials", tickvals=[floor] + y_ticks,
                         ticktext=["none"] + [_pct_tick(v) for v in y_ticks], range=[span_low, span_high])
    style_figure(scatter, 420)

    # Fig. 4: countries per equity band, ordinal colours matching the map.
    band_labels = ["Critical <0.5", "Under 0.5–0.8", "Aligned 0.8–1.25", "Above 1.25–2", "High >2"]
    bands = pd.cut(selected["equity_ratio_display"], [-np.inf, .5, .8, 1.25, 2, np.inf], labels=band_labels, right=False)
    distribution = bands.value_counts(sort=False).reindex(band_labels).fillna(0)
    dist_fig = _base_figure()
    dist_fig.add_trace(go.Scatter(
        x=band_labels, y=distribution.to_numpy(), mode="lines+markers+text", line=dict(color=RULE, width=2),
        marker=dict(color=BAND_COLOURS, size=13, line=dict(color=INK2, width=0.5)),
        text=distribution.astype(int).astype(str), textposition="top center", cliponaxis=False,
        hovertemplate="%{x}<br>%{y} countries<extra></extra>",
    ))
    style_figure(dist_fig, 360).update_yaxes(title="Countries", rangemode="tozero")

    # Figs. 6 and 7: scenario.
    scenario = allocate_sites(selected, int(extra_sites or 0), strategy)
    sim = simulate_allocation(selected, int(extra_sites or 0), strategy, SIMULATION_DRAWS)
    scenario_align = alignment_score(scenario["trial_share_after"], scenario["burden_share"])
    scenario_theil = theil_index(scenario["trial_share_after"], scenario["burden_share"])
    recipients = int((scenario["allocated_sites"] > 0).sum())
    allocations = scenario[scenario["allocated_sites"] > 0].nlargest(15, "allocated_sites").sort_values("allocated_sites")
    allocation_fig = _distribution_plot(
        dict(zip(allocations["country_name"], allocations["allocated_sites"].astype(int))),
        "No additional placements under the current scenario", "Additional placements",
    )
    # Fig. 7 uses the map's log scale, so every country fits and halving reads
    # the same distance as doubling. Ratios below 1/16 (including none) sit on
    # the axis floor.
    er_floor = 1 / 16
    compare = scenario.loc[scenario["equity_ratio_display"].notna()].nlargest(20, "burden_share").sort_values("burden_share").assign(
        before=lambda d: d["equity_ratio"].fillna(0).clip(lower=er_floor),
        after=lambda d: d["equity_ratio_after"].fillna(0).clip(lower=er_floor))
    compare_fig = _base_figure()
    for row in compare.itertuples():
        compare_fig.add_shape(type="line", x0=row.before, x1=row.after, y0=row.country_name, y1=row.country_name,
                              line=dict(color=RULE, width=2), layer="below")
    compare_fig.add_trace(go.Scatter(x=compare["before"], y=compare["country_name"], mode="markers", name="Today",
                                     marker=dict(color=FAINT, size=8), customdata=compare["equity_ratio"].fillna(0),
                                     hovertemplate="%{y}: %{customdata:.2f}<extra>Today</extra>"))
    compare_fig.add_trace(go.Scatter(x=compare["after"], y=compare["country_name"], mode="markers", name="After scenario",
                                     marker=dict(color=PRUSSIAN, size=10, line=dict(color=PAPER, width=1.5)),
                                     customdata=compare["equity_ratio_after"].fillna(0),
                                     hovertemplate="%{y}: %{customdata:.2f}<extra>After scenario</extra>"))
    compare_fig.add_vline(x=1, line=dict(color=INK, width=1, dash="dot"))
    er_top = max(2.0, float(compare[["before", "after"]].max().max()) * 1.3)
    er_ticks = [v for v in (1 / 16, 1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16, 32) if v <= er_top]
    compare_fig.update_xaxes(type="log", range=[np.log10(er_floor * 0.8), np.log10(er_top)],
                             tickvals=er_ticks, ticktext=["≈0" if v == er_floor else f"{v:g}" for v in er_ticks])
    style_figure(compare_fig, 440).update_yaxes(showgrid=False)

    zero_site = int((selected["trial_sites"] == 0).sum())
    quality = [
        html.Div([html.B(f"{all_countries}/{len(scope)}"), html.Span("Countries with a burden estimate")]),
        html.Div([html.B(f"{covered}/{all_countries}"), html.Span("Countries with any placement")]),
        html.Div([html.B(str(zero_site)), html.Span("Countries with none")]),
        html.Div([html.B("Weekdays"), html.Span("ClinicalTrials.gov refresh cadence")]),
        html.Div([html.B(f"{outside_count:,}"), html.Span("Placements without a WHO estimate")]),
        html.Div([html.B(f"{zero_burden_count:,}"), html.Span("Placements with zero estimated DALYs")]),
        html.Div([html.B(quality_state.capitalize()), html.Span(quality_reason)]),
    ]
    quality.extend(_ictrp_quality(cause_code))
    quality.insert(0, html.Div([html.B(view), html.Span(
        "Registry records only: the reproducible baseline" if view == OBSERVED else
        "Registry records plus estimated trials in other registries: exploratory" if view == ADJUSTED else
        f"Whether each gap holds in at least {ROBUST:.0%} of simulations"
    )]))
    quality.extend(_missing_registry_notice(estimated_total, gap_summary.get("window")))
    withdrawn = _legacy_withdrawn_placements(token, cause_code, start, end)
    if withdrawn:
        quality.append(html.Div([html.B(f"{withdrawn:,}"), html.Span(
            "Withdrawn study–country listings identified within the historical snapshot"
        )]))
    status = read_status()
    completed = status.get("completed_at")
    ct_timestamp, _ = _registry_provenance(token, cause_code)
    gold_time = datetime.fromtimestamp(GOLD_PATH.stat().st_mtime, tz=timezone.utc)
    shown_time = completed or gold_time.isoformat().replace("+00:00","Z")
    freshness_hours = (datetime.now(timezone.utc) - gold_time).total_seconds() / 3600
    badge = "Live snapshot" if completed and freshness_hours < FRESHNESS_WARNING_HOURS else "Repository snapshot"
    badge_class = "freshness-badge live" if badge == "Live snapshot" else "freshness-badge"
    provenance = [
        html.Div([html.B("Clinical trial activity"), html.Span("ClinicalTrials.gov API v2"), html.Small(f"Upstream dataset: {ct_timestamp or 'not recorded'}")]),
        html.Div([html.B("Results and recruitment evidence"),
                  html.Small(f"Separate registry freeze: {evidence_snapshot().get('source_timestamp') or 'unavailable'}")]),
        *([ictrp] if (ictrp := _ictrp_provenance()) else []),
        _classifier_review_provenance(cause_code),
        html.Div([html.B("Disease burden"), html.Span("WHO Global Health Estimates 2023, DALYs by country"), html.Small(f"Absolute DALYs per year; {_years_label(start, end)} uses estimate year(s) {selected['burden_years'].iloc[0]}")]),
        html.Div([html.B("Country economic context"), html.Span("World Bank ICP 2021 and World Development Indicators"),
                  html.Small("Country context. Budget scenarios use entered site costs.")]),
        html.Div([html.B("Snapshot integrity"), html.Span(status.get("message", "Bundled repository snapshot")), html.Small(f"Dashboard file: {shown_time}")]),
        html.Div([html.B("Metric definition"), html.Span("ER = study-country activity share / burden indicator share"), html.Small("Alignment score = 1 minus total variation distance")]),
        html.Div([html.B("Activity unit"), html.Span("Unique NCT study-country placement"), html.Small("Multiple facilities in one country are counted once in the current historical extract")]),
    ]
    table = scenario[["country_iso3","trial_sites","burden_dalys","burden_rate_per_100k","trial_share","burden_share",
                      "who_data_quality","expected_placements","equity_ratio_display","sites_to_parity"]].copy()
    table.insert(2, "estimated", table["country_iso3"].map(estimated).fillna(0).round().astype(int))
    table["sites_to_parity"] = table["sites_to_parity"].where(table["equity_ratio_display"].notna())
    table["burden_dalys"] = table["burden_dalys"].round(0)
    table["burden_rate_per_100k"] = table["burden_rate_per_100k"].round(1)
    table["expected_placements"] = table["expected_placements"].round(2)
    table.columns = ["Country","Study–country placements","Of which estimated in other registries",
                     "DALYs per year","DALYs per 100k","Trial share","Burden share",
                     "WHO data quality","Expected placements","Equity ratio","Placements to parity"]
    table["Trial share"] = table["Trial share"].map(lambda x: f"{x:.2%}")
    table["Burden share"] = table["Burden share"].map(lambda x: f"{x:.2%}")
    table["Equity ratio"] = table["Equity ratio"].map(lambda x: f"{x:.2f}" if pd.notna(x) else "Not available")
    table = table.sort_values("Placements to parity", ascending=False)
    columns = [{"name": column, "id": column} for column in table.columns]

    sentence_name = SENTENCE_NAMES.get(cause_code, DISEASE_PATTERNS[cause_code][0])
    if total_sites > 0:
        widest = selected.assign(gap=selected["burden_share"] - selected["trial_share"]).nlargest(1, "gap").iloc[0]
        headline = (f"{underserved_burden:.0%} of the world's {sentence_name} burden falls in countries that receive "
                    f"less than four-fifths of their fair share of trials.")
        dek = (f"{_years_label(start, end)}: {total_sites:,.0f} trial placements reached {covered} of {all_countries} countries. "
               f"Alignment with burden stands at {align:.0f} out of 100. The widest gap is {widest['country_name']}, "
               f"with {widest['burden_share']:.1%} of the burden and {widest['trial_share']:.1%} of the trials. "
               f"Burden uses WHO estimates for {selected['burden_years'].iloc[0]}.")
    else:
        headline = f"No {sentence_name} trials started in {_years_label(start, end)}."
        dek = "Widen the range of years to compare research activity with burden."
    if quality_state != "validated":
        headline = f"Registered trial activity for {DISEASE_PATTERNS[cause_code][0]}"
        dek = (f"{_years_label(start, end)} includes {total_sites:,.0f} study–country placements in the burden cohort. "
               f"{quality_reason} The reference assumes activity proportional to DALYs.")
    dek += (f" {outside_count:,} placements lack a comparable WHO burden estimate. "
            f"Ratios are withheld below {MIN_EXPECTED_PLACEMENTS} expected placements.")
    if withdrawn:
        dek += f" At least {withdrawn:,} withdrawn listings remain in these legacy activity totals."
    window = gap_summary.get("window")
    year_ratio = gap_summary.get("year_ratio")
    ratio_note = ""
    if window and (start < window[0] or end > window[1]):
        ratio_note = (f" The estimate is measured for {window[0]} to {window[1]}; other years use each WHO region's "
                      "yearly ratio, estimated by MCMC from WHO registry counts by year."
                      if year_ratio else
                      f" The estimate is measured for {window[0]} to {window[1]}; the yearly ratio has not been "
                      "estimated, so other years assume the window's ratio. Run the build to estimate it.")
    if uncertainty_applies and quality_state == "validated":
        low, mid, high = robustness["alignment"]
        lost = len(robustness["no_longer_secure"])
        dek += (f" Across the simulations of trials in other registries, alignment is {mid:.0f} (90% range "
                f"{low:.0f} to {high:.0f}). {robustness['countries_securely_under']} of "
                f"{robustness['countries_under_now']} under-represented countries stay so in at least "
                f"{ROBUST:.0%} of them; {lost} {'is' if lost == 1 else 'are'} uncertain. The map shows which."
                + ratio_note)
    elif estimated_total >= 0.5 and window:
        dek += (f" Counts include about {estimated_total:,.0f} placements estimated to be registered only in "
                "other registries." + ratio_note)
        widest_gap = pd.DataFrame()
        if total_sites > 0 and quality_state == "validated" and gap_frame is not None:
            widest_gap = gap_frame[(gap_frame["cause_code"] == cause_code)
                                   & (gap_frame["country_iso3"] == widest["country_iso3"])]
        if not widest_gap.empty and not ratio_note:
            chance = float(widest_gap["prob_under_represented"].iloc[0])
            dek += (f" Across that estimate's uncertainty, {widest['country_name']} is under-represented in "
                    f"{chance:.0%} of simulations.")
    elif view == OBSERVED:
        dek += (" Counts are registry records only. Trials registered only in other registries are not counted, so "
                "some gaps look larger than they are; the Coverage-adjusted view adds an estimate.")
    else:
        dek += (" Trials registered only outside ClinicalTrials.gov are not counted in these years, so some gaps "
                "look larger than they are.")
    if quality_state == "not interpretable":
        empty = _base_figure()
        empty.add_annotation(text="Equity comparison withheld", x=.5, y=.5, xref="paper", yref="paper", showarrow=False)
        table["Equity ratio"] = "Withheld"
        table["Placements to parity"] = None
        table = table.sort_values("Study–country placements", ascending=False)
        return (
            f"{total_sites:,.0f}", sites_detail, f"{covered}", "Countries with trial activity",
            "—", "Withheld", "—", "Withheld", "—", "Withheld",
            empty, empty, empty, empty, "—", "Withheld", "—", "Withheld", "—", empty, empty,
            quality, provenance, table.to_dict("records"), columns, badge, badge_class,
            f"Updated {gold_time:%d %b %Y, %H:%M} UTC", headline, dek,
        )

    return (
        f"{total_sites:,.0f}", sites_detail,
        f"{covered}", f"of {all_countries} with a burden estimate",
        f"{align:.0f}", (f"of 100; 90% range {robustness['alignment'][0]:.0f} to {robustness['alignment'][2]:.0f}"
                         if uncertainty_applies else "of 100; 100 is proportional"),
        f"{underserved_burden:.0%}", "in countries with a reportable ratio below 0.8×",
        f"{theil:.2f}", "0 is proportional",
        map_fig, priority_fig, scatter, dist_fig,
        f"{scenario_align:.1f}", f"Assumption sensitivity P10 to P90: {sim.alignment_p10:.1f} to {sim.alignment_p90:.1f}",
        f"{scenario_theil:.3f}", f"Assumption sensitivity P10 to P90: {sim.theil_p10:.3f} to {sim.theil_p90:.3f}",
        str(recipients), allocation_fig, compare_fig, quality, provenance,
        table.to_dict("records"), columns, badge, badge_class, f"Updated {gold_time:%d %b %Y, %H:%M} UTC",
        headline, dek,
    )


@lru_cache(maxsize=48)
def _trial_site_counts(token: str, cause_code: str, start: int, end: int) -> pd.Series:
    rows = _facilities(token, cause_code)
    return listed_site_counts(rows[rows["overall_status"].ne("WITHDRAWN")], cause_code, start, end)


@lru_cache(maxsize=48)
def _activation_screen(token, cause, start, end, protocol, facility_date, enrolment_stamp):
    statuses, _, enrolment_date = _planner_enrolment_source(cause, enrolment_stamp)
    newer = statuses if facility_date and enrolment_date and enrolment_date > facility_date else None
    return screen_sites(_facilities(token, cause, protocol), cause, start, end, protocol, newer), enrolment_date if newer else None


@lru_cache(maxsize=8)
def _planner_enrolment_source(cause, stamp):
    if stamp is None:
        return {}, {}, None
    source = _raw_enrolment_source(cause, stamp)
    statuses = {}
    counts_by_year = defaultdict(Counter)
    for row in source["records"]:
        if not row["interventional"]:
            continue
        if row["status"]:
            statuses[row["nct_id"]] = row["status"]
        counts_by_year[row["year"]].update(row["observed"])
    return statuses, dict(counts_by_year), source.get("source_timestamp")


def _scenario_table(frame, *, filter_action="none"):
    return dash_table.DataTable(
        data=frame.to_dict("records"),
        columns=[dict(name=label, id=label, type="numeric" if pd.api.types.is_numeric_dtype(dtype) else "text")
                 for label, dtype in frame.dtypes.items()],
        page_size=12, sort_action="native", filter_action=filter_action, export_format="csv", **TABLE_STYLE,
    )


@callback(
    Output("site-mix-benchmarks", "children"),
    {mix: {key: Input(f"site-mix-{mix}-{key}", "value") for key, _ in causal_designs()["site"].site_types}
     for mix in SITE_MIXES},
)
def render_site_mix_benchmarks(a, b):
    benchmarks = PLANNING_BENCHMARKS["site_landscape"]["segments"]
    site_types = causal_designs()["site"].site_types
    table = {"Survey measure": list(SITE_MIX_METRICS.values())}
    for key, label in site_types:
        table[label] = [benchmarks[key][metric] for metric in SITE_MIX_METRICS]
    notes = []
    for mix_name, inputs in zip(SITE_MIXES.values(), (a, b), strict=True):
        counts = {key: 0 if value is None else value for key, value in inputs.items()}
        if any(not np.isfinite(value) or value < 0 or value % 1 for value in counts.values()):
            notes.append(html.P(f"Enter whole, non-negative site counts for {mix_name}."))
            continue
        total = sum(counts.values())
        if total:
            table[f"{mix_name} ({total:,.0f} sites)"] = [
                round(sum((count / total) * benchmarks[key][metric] for key, count in counts.items()), 1)
                for metric in SITE_MIX_METRICS
            ]
    return [*notes, _scenario_table(pd.DataFrame(table))]


def _approved_budget_panel(cause, protocol, baseline, names, token):
    path = os.getenv("ATLAS_APPROVED_PLAN_INPUTS")
    if not path:
        return None
    items = []
    try:
        plans = [plan for plan in read_approved_plans(Path(path))
                 if plan.cause == cause and (not protocol or plan.protocol.upper() == protocol)]
        if len(plans) != 1:
            return None
        plan = plans[0]
        if re.fullmatch(r"NCT[0-9]{8}", plan.protocol.upper()):
            facilities = _facilities(token, protocol=plan.protocol.upper())
            registered = set(facilities.loc[facilities["nct_id"].eq(plan.protocol.upper()), "country_iso3"].dropna())
            snapshot = enrolment_path(cause)
            if snapshot.exists():
                source = _enrolment_source(cause, snapshot.stat().st_mtime_ns, taxonomy_stamp())
                match = next((row for row in source["records"] if row["nct_id"] == plan.protocol.upper()), None)
                if match:
                    registered.update(set(match["sites"]) | set(match.get("removed_countries", ())) | set(match["observed"]))
            plan = replace(plan, registered=plan.registered | registered)
        result = allocate_protocol(baseline, plan, datetime.now(timezone.utc).date())
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, yaml.YAMLError):
        items.append(html.P("The approved budget scenario could not be verified for this selection.", role="status"))
    else:
        central = sum(row.central_cents for row in result.selected) / 100
        upper = sum(row.upper_cents for row in result.selected) / 100
        items.append(html.P(
            f"Within the reviewed {plan.window_from} to {plan.window_through} window, the proposed allocation "
            f"supports {sum(row.planned_participants for row in result.selected):,} participants in "
            f"{len(result.selected):,} additional countries. Central cost is {_money(central)} and upper cost "
            f"is {_money(upper)} against an approved budget of {_money(plan.budget_cents / 100)}. "
            f"The equity score moves from {result.score_before:.1f} to {result.score_after:.1f}."
        ))
        if result.selected:
            items.append(_scenario_table(pd.DataFrame([{
                "Country": names.get(row.country, row.country),
                "Planned participants": row.planned_participants,
                "Central cost (US$)": row.central_cents / 100,
                "Upper cost (US$)": row.upper_cents / 100,
            } for row in result.selected])))
        else:
            items.append(html.P("No eligible country package improves geographic alignment within the limits."))
        if result.excluded:
            reasons = Counter(result.excluded.values())
            items.append(html.Ul([html.Li(f"{count} country packages. {reason}.") for reason, count in reasons.items()]))
    return html.Details([html.Summary("Allocation using approved costs and feasibility"), *items],
                        className="workflow-disclosure")


def _published_cost_comparison(cause, plan):
    evidence = PLANNING_BENCHMARKS["costs"]
    match = next((entry for entry in evidence["areas"] if cause in entry["diseases"]), None)
    country = plan[plan["country_iso3"].eq(evidence["country"]) & plan["participants"].gt(0)]
    if not match or country.empty:
        return None
    people = int(country["participants"].sum())
    planned = int(country["cost_cents"].sum()) / 100
    comparison = pd.DataFrame([{
        "Phase": phase,
        "Published all-in site cost per participant (US$)": price,
        "Implied U.S. site spend (US$)": price * people,
    } for phase, price in zip(("I", "II", "III", "IV"), match["phase_costs"], strict=True)])
    return html.Details([
        html.Summary("Published cost context for allocated U.S. sites"),
        html.P(f"The plan allocates {people:,} participants to U.S. sites at {_money(planned)} in entered costs. "
               f"The comparison uses the {match['area'].lower()} averages for U.S. industry-sponsored studies "
               f"in {evidence['price_year']} dollars."),
        _scenario_table(comparison),
        html.P("Published averages include fixed and variable site costs. The implied spend multiplies that all-in "
               "average by the U.S. participant count shown above. Quoted prices and cost variability are outside the source data.",
               className="workflow-hint"),
        html.A("TEConomy / PhRMA site-cost study, table 3", href=evidence["source"]),
    ], className="workflow-disclosure")


def _country_activation_comparison(plan, names, facilities):
    activation = PLANNING_BENCHMARKS["activation"]
    evidence = activation["countries"]
    facilities = facilities.loc[facilities["country_iso3"].isin(evidence)].copy()
    matches = plan.loc[plan["country_iso3"].isin(facilities["country_iso3"])]
    if matches.empty:
        return None
    counts = facilities.groupby("country_iso3", observed=True)["passes_screen"].sum()
    comparison = pd.DataFrame([{
        "Candidate country": names.get(row.country_iso3, row.country_iso3),
        "Sites passing registry screen": int(counts.get(row.country_iso3, 0)),
        "Sites in this plan": row.sites,
        "Median days to half open": evidence[row.country_iso3]["days"][1],
        "Median days to full opening": evidence[row.country_iso3]["days"][3],
    } for row in matches.itertuples()]).sort_values("Median days to full opening")
    return html.Details([
        html.Summary("Compare historical opening times in candidate countries"),
        html.P("Times are measured from a country's first site opening in the 2024 commercial phase II–III benchmark.",
               className="workflow-hint"),
        _scenario_table(comparison),
        html.A("ABPI activation benchmarks, appendix 3", href=activation["source"]),
    ], className="workflow-disclosure")


def _site_shortlist(plan, names, facilities, coverage_note):
    planned = plan.loc[plan["sites"].gt(0), "country_iso3"]
    benchmark_countries = PLANNING_BENCHMARKS["activation"]["countries"]
    sites = shortlist_sites(facilities, set(planned) | set(benchmark_countries))
    if sites.empty:
        return [html.P("No facility with completed trial experience passed the registry screen for this selection.",
                       role="status")]
    sites = sites.assign(in_plan=sites["country_iso3"].isin(planned))
    sites = sites.sort_values("in_plan", ascending=False, kind="stable")
    table = pd.DataFrame({
        "Country": sites["country_iso3"].map(names).fillna(sites["country_iso3"]),
        "Facility": sites["facility"],
        "City": sites["city"],
        "Completed trials listing site": sites["completed_trials"],
    })
    if sites["confirmed_local_completions"].notna().any():
        table["Reported completions at site"] = sites["confirmed_local_completions"]
    return [
        html.P("Up to three facilities per country that passed the registry screen, ranked by experience "
               "in completed trials for this disease."),
        _scenario_table(table, filter_action="native"),
        html.P(f"{coverage_note} Confirm site availability and recruitment capacity before selecting a facility.",
               className="workflow-hint"),
    ]


def _planner_chart(figure, height, x_title):
    style_figure(figure, height).update_layout(showlegend=True, margin=dict(b=26))
    return html.Figure([
        dcc.Graph(figure=figure, responsive=True, style={"height": f"{height}px"},
                  config={"displayModeBar": False}),
        html.Figcaption(x_title, className="chart-x-title"),
    ], className="planner-chart")


def _recruitment_scenarios(assumptions, cause, sites_by_country, use_benchmark):
    active_sites = sum(sites_by_country.values())
    if not active_sites:
        return None, html.P("The current allocation opens zero sites. Change the assumptions or review the site screen "
                            "to evaluate a recruitment trajectory.", role="status")

    rate = _recruitment_benchmark(cause)
    median = rate["median"]
    lo, hi = rate.get("trial_iqr", (median, median))
    quantiles = (lo, median, hi)
    published = simulate_recruitment(assumptions, active_sites, effective_rate_quantiles=quantiles)
    if use_benchmark:
        cases = [("Published rate", PRUSSIAN, "solid", published)]
        stress = simulate_recruitment(assumptions, active_sites, extra_delay=2, cost_multiplier=1.25,
                                      rate_multiplier=0.75, effective_rate_quantiles=quantiles)
        for comparator, colour, dash in zip(rate.get("comparisons", ()), (PLUM, "#4F5C53"), ("dot", "longdash")):
            cases.append((comparator["label"], colour, dash, simulate_recruitment(
                assumptions, active_sites, effective_rate_quantiles=(comparator["median"],) * 3,
            )))
    else:
        cases = [
            ("Staggered opening", PRUSSIAN, "solid", simulate_recruitment(assumptions, active_sites)),
            ("All open in month 1", PLUM, "dot", simulate_recruitment(assumptions, active_sites, opening_span=1)),
            ("Published rate", "#4F5C53", "longdash", published),
        ]
        stress = simulate_recruitment(assumptions, active_sites, extra_delay=2, cost_multiplier=1.25,
                                      rate_multiplier=0.75)
    cases.append(("Delayed, slower and costlier", VERMILION, "dash", stress))
    benchmark_notes = [
        html.P(f"{rate['label']} uses {rate['cohort']}. The published median is {median:.2f} "
               "participants per listed site per month, averaged over the recruitment period."),
        html.P(f"The effective rate distribution matches the published trial median and quartiles of "
               f"{lo:.2f} and {hi:.2f}." if lo != hi else
               "The reference holds the published median fixed. Recruitment counts and the budget still vary "
               "in the simulation. The source does not supply a trial-level prediction interval."),
        html.A("Published recruitment evidence", href=rate["source"]),
    ]
    if rate.get("country_medians") and sites_by_country.get("USA"):
        local = rate["country_medians"]["USA"]
        sites_us = sites_by_country["USA"]
        weighted = (sites_us * local + (active_sites - sites_us) * median) / active_sites
        cases.append(("U.S. rate sensitivity", "#815E35", "longdashdot", simulate_recruitment(
            assumptions, active_sites, effective_rate_quantiles=(weighted,) * 3,
        )))
        benchmark_notes.append(html.P(
            f"The U.S. comparison uses {local:.2f} participants per site per month for {sites_us:,} planned U.S. "
            f"sites, based on {rate['country_scope']}. It retains the pooled {median:.2f} rate for other sites."
        ))
    if rate.get("participant_stage") == "randomised":
        benchmark_notes.append(html.P(
            "This benchmark measures randomised participants. The published-rate scenario uses that stage "
            "throughout. A target at another enrolment stage needs a matching rate."
        ))
    activation = PLANNING_BENCHMARKS["activation"]
    groups, matched = benchmark_opening_groups(sites_by_country, activation["countries"], assumptions.months)
    if groups:
        timing_assumptions = assumptions
        if use_benchmark:
            # Match the effective benchmark under the reference schedule before testing a different ramp.
            exposure = sum(max(0, assumptions.months - offset) for offset in range(3))
            timing_assumptions = replace(
                assumptions, per_site_month=assumptions.per_site_month * (3 * assumptions.months) / exposure,
            )
        cases.append(("Published opening", "#25628B", "dashdot",
                      simulate_recruitment(timing_assumptions, active_sites, opening_groups=groups)))
        benchmark_notes.extend([
            html.P(
                f"The country opening comparison covers {sum(matched.values()):,} of the {active_sites:,} planned "
                f"sites across {len(matched)} countries. It uses {activation['year']} median times to reach 25%, 50%, "
                "75% and full opening in completed commercial phase II–III trials. The model interpolates between "
                "those milestones and assumes the first site in each matched country opens in month 1. Other sites "
                "keep the reference opening schedule."
            ),
            html.A("ABPI activation benchmarks, appendix 3", href=activation["source"]),
        ])
        if use_benchmark:
            benchmark_notes.append(html.P(
                "For this timing comparison, the model converts the published effective rate to an open-site rate "
                "that reproduces its median under the reference three-month ramp. It then swaps in the published "
                "country opening milestones. This keeps the reference rate and opening delay from being counted twice."
            ))
    else:
        benchmark_notes.append(html.P(
            "This allocation has no country with at least two sites covered by the seven-country opening benchmark."
        ))
    base = cases[0][3]
    months = list(range(assumptions.months + 1))
    figure = _base_figure()
    for values, shade in [(base.lower, None), (base.upper, "tonexty")]:
        figure.add_trace(go.Scatter(
            x=months, y=values, mode="lines", line=dict(width=0), fill=shade, fillcolor=PRUSSIAN_SOFT,
            showlegend=False, hoverinfo="skip",
        ))
    for label, colour, dash, result in cases:
        figure.add_trace(go.Scatter(
            x=months, y=result.median, mode="lines",
            name="Stress scenario" if label == "Delayed, slower and costlier" else label,
            line=dict(color=colour, width=3, dash=dash),
            customdata=np.column_stack((result.lower, result.upper)),
            hovertemplate=("Month %{x}<br>Median %{y:,}<br>80% simulation range "
                           "%{customdata[0]:,}–%{customdata[1]:,}"),
        ))
    figure.add_hline(y=assumptions.target, line_dash="dash", line_color=INK2,
                     annotation_text=f"Target {assumptions.target:,}", annotation_position="bottom right")
    figure.update_xaxes(dtick=max(1, assumptions.months // 8))
    figure.update_yaxes(title="Cumulative participants", range=[0, assumptions.target * 1.06])
    comparisons = pd.DataFrame([{
        "Scenario": label,
        "Chance of meeting target (%)": round(100 * result.reached, 1),
        "Median at deadline": int(result.median[-1]),
        "80% simulation range": f"{result.lower[-1]:,}–{result.upper[-1]:,}",
        "Recruitment shortfall (%)": round(100 * result.recruitment_shortfall, 1),
        "Budget shortfall (%)": round(100 * result.budget_shortfall, 1),
    } for label, _, _, result in cases])
    return base, html.Section([
        html.H2("How likely are you to meet the deadline?"),
        html.P("Lines show median accrual. The teal band shows the middle 80% of reference simulations.",
               className="workflow-hint"),
        _planner_chart(figure, 390, "Months since planned launch"),
        _scenario_table(comparisons),
        html.P("Recruitment shortfall measures whether sites can enrol the target by the deadline before the budget "
               "cap is applied. Budget shortfall measures whether the budget can pay for the full target. "
               "Both can occur in the same simulation.", className="workflow-hint"),
        html.Details([html.Summary("Which benchmarks apply to this plan?"), *benchmark_notes],
                     className="workflow-disclosure"),
        html.Details([
            html.Summary("Simulation assumptions"),
            html.P("The model holds the country allocation’s site count fixed and runs 4,000 simulations per scenario. "
                   "Published effective rates reflect historical opening patterns. With a local open-site rate, the "
                   "reference opens sites across months 1–3. The stress scenario adds two months of delay, lowers "
                   "recruitment by 25% and raises site costs by 25%."),
            html.P("Monthly recruitment is Poisson conditional on the rate. Models with explicit site openings "
                   "assume a 50% coefficient of variation between sites. A shared lognormal cost shock has "
                   "log standard deviation 0.15. Accrual stops at the target or the budget cap."),
        ], className="workflow-disclosure"),
    ], className="workflow-card plan-shortlist")


@callback(
    Output("trial-plan-title", "children"), Output("trial-plan-result", "children"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("trial-target", "value"), Input("trial-months", "value"), Input("trial-rate-override", "value"),
    Input("trial-budget", "value"), Input("trial-startup", "value"), Input("trial-participant-cost", "value"),
    Input("snapshot-token", "data"), Input("trial-protocol-id", "value"), Input("trial-competing-policy", "value"),
    Input("data-view", "value"),
)
def render_trial_plan(tab, cause_code, years, target, months, rate, budget, startup, participant_cost, token,
                      protocol=None, competing_policy=("exclude",), view=DEFAULT_VIEW):
    if tab != "planner":
        return no_update, no_update
    view = view if view in DATA_VIEWS else DEFAULT_VIEW
    title = f"Plan a trial for {DISEASE_PATTERNS[cause_code][0]}" + (
        "" if view == OBSERVED else " (country priorities include estimated trials in other registries)")
    quality_state, quality_reason = _disease_quality(token, cause_code)
    if quality_state == "not interpretable":
        return title, html.P(f"Burden-based allocation is withheld for this disease. {quality_reason}", role="status")
    if any(value is None for value in (target, months, budget, startup, participant_cost)):
        return title, html.P("Complete the planning assumptions to calculate the country plan.", role="status")
    use_benchmark = rate is None
    if use_benchmark:
        rate = _recruitment_benchmark(cause_code)["median"]
    try:
        if not all(np.isfinite(value) for value in (target, months, rate, budget, startup, participant_cost)):
            raise ValueError("Enter finite values for the planning assumptions.")
        if int(target) != target or int(months) != months or target < 1 or not 1 <= months <= 120 or rate < 0:
            raise ValueError("Enter a whole-number target, a 1–120 month window and a non-negative recruitment rate.")
        protocol = (protocol or "").strip().upper()
        if protocol and not re.fullmatch(r"NCT[0-9]{8}", protocol):
            raise ValueError("Enter a registry ID in the format NCT followed by eight digits, or leave it blank.")
        assumptions = TrialAssumptions(int(target), int(months), Decimal(str(rate)),
                                       usd_cents(budget), usd_cents(startup), usd_cents(participant_cost))
        start, end = sorted(years)
        _, baseline = _scope(token, cause_code, start, end, view)
        facility_date, _ = _registry_provenance(token, cause_code)
        snapshot = enrolment_path(cause_code)
        enrolment_stamp = snapshot.stat().st_mtime_ns if snapshot.exists() else None
        screened, study_date = _activation_screen(
            token, cause_code, max(start, end - 4), end, protocol, facility_date, enrolment_stamp,
        )
    except (ValueError, RuntimeError) as exc:
        return title, html.P(str(exc), role="status")
    pool = screened.countries.reindex(baseline["country_iso3"], fill_value=0)
    exclude = "exclude" in (competing_policy or [])
    pool_key = "without_ongoing" if exclude else "without_duplicates"
    plan = allocate_trial(baseline, pool[pool_key], assumptions)
    selected = plan[plan["participants"] > 0].copy()
    names = _resources(token).set_index("country_iso3")["country_name"].reindex(plan["country_iso3"])
    names = names.fillna(names.index.to_series())
    participants = int(selected["participants"].sum())
    spend = int(selected["cost_cents"].sum())
    listed = int(plan["listed_sites"].sum())
    active_sites = int(selected["sites"].sum())
    short = assumptions.target - participants
    recruitment, stress_panel = _recruitment_scenarios(
        assumptions, cause_code, dict(zip(selected["country_iso3"], selected["sites"])), use_benchmark,
    )
    result = html.Section([
        html.Div([
            html.H2("What the proposed allocation supports"),
            html.P([
                html.Strong(f"{participants:,} of {assumptions.target:,}"), " participants",
            ], className="plan-result-number"),
            html.Progress(value=participants, max=assumptions.target, **{"aria-label": "Participants supported by the plan"}),
            html.P(f"The allocation is {short:,} below target under this scenario." if short else
                   "The allocation funds the full target under this scenario.",
                   className="workflow-hint"),
        ]),
        html.Dl([
            html.Div([html.Dt("Sites to assess"), html.Dd(f"{active_sites:,} across {len(selected):,} countries")]),
            html.Div([html.Dt("Estimated site spend"), html.Dd(_money(spend / 100))]),
            html.Div([html.Dt("Site budget remaining"), html.Dd(_money((assumptions.budget - spend) / 100))]),
            html.Div([html.Dt("Simulated chance of reaching target"),
                      html.Dd(f"{100 * recruitment.reached:.1f}%" if recruitment else "0 sites to simulate")]),
        ], className="plan-result-facts"),
    ], className="workflow-card plan-result")

    _, counts_by_year, _ = _planner_enrolment_source(cause_code, enrolment_stamp)
    historical = Counter()
    for year in range(start, end + 1):
        historical.update(counts_by_year.get(year, {}))
    view = plan.set_index("country_iso3").join(pool)
    view = view[view["candidates"].gt(0)].copy()
    historical_total = sum(historical.values())
    table = pd.DataFrame({
        "Country": view.index.map(names),
        "Planned participants": view["participants"],
        "Sites to assess": view["sites"],
        "Candidate pool": view["candidates"],
        "Eligible under screen": view["listed_sites"],
        "Existing protocol matches": view["protocol_overlap"],
        "Ongoing same-disease studies": view["ongoing_same_disease"],
        "Unresolved local status": view["unresolved_same_disease"],
        "Sites passing registry screen": view["without_ongoing"],
        "Disease burden share (%)": view["burden_share"].mul(100).round(2),
        "Share of reconciled enrolment (%)": (
            view.index.to_series().map(historical).div(historical_total).mul(100).round(2)
            if historical_total else None
        ),
        "Estimated site cost (US$)": view["cost_cents"] / 100,
    }).sort_values(["Planned participants", "Candidate pool"], ascending=[False, False])
    coverage_note = f"Site-level statuses come from the {facility_date[:10]} facility snapshot." if facility_date else (
        "The date of site-level status coverage for this disease is unavailable."
    )
    if study_date:
        coverage_note += f" Study-level status was cross-checked against the {study_date[:10]} enrolment snapshot."
    shortlist = html.Section([
        html.H2("Sites to contact"),
        html.P("The supplied protocol was absent from the saved facility snapshot.", role="status")
        if protocol and not screened.protocol_seen else None,
        *_site_shortlist(plan, names, screened.facilities, coverage_note),
        html.Details([
            html.Summary("Check patient access and site readiness"),
            html.Ul([
                html.Li("Verify the site's affiliation and the staff available for this protocol."),
                html.Li("Estimate door-to-door travel time and cost for eligible patients, including repeated visits."),
                html.Li("Check public transport at visit times and ask which communities the site can reach through referrals."),
            ]),
            html.P("Tufts CSDD observed differences in patient travel and staffing across site types. "
                   "Confirm these details with each candidate facility.", className="workflow-hint"),
            html.A("Tufts CSDD site landscape study", href=TUFTS_SITE_LANDSCAPE_URL),
        ], className="workflow-disclosure"),
        _country_activation_comparison(plan, names, screened.facilities),
        html.Details([html.Summary("Country allocation and activation risks"), _scenario_table(table)],
                     className="workflow-disclosure") if not table.empty else
        html.P("No named candidate site with measured disease burden is available in this selection.", role="status"),
    ], className="workflow-card plan-shortlist")

    gaps = plan[plan["country_iso3"].isin(pool.index[pool["candidates"].eq(0)]) & (plan["gap"] > 0)]
    note = [html.P(
        f"Using facility listings from {_years_label(max(start, end - 4), end)}, "
        f"{int(pool['candidates'].sum()):,} candidate facilities are in "
        f"countries with measured disease burden. {listed:,} remain under the current screen. The allocation favours "
        "countries whose historical trial activity share falls below their share of disease burden. "
        "Country-level enrolment adds representation evidence wherever totals reconcile. Site budgets use entered "
        "costs until compatible local quotes can substantiate different costs."
    )]
    note.append(html.P(f"{quality_reason} Listed facilities provide historical feasibility leads. "
                       "The scenario uses the selected recruitment and cost assumptions."))
    feasibility_note = None
    if short:
        needed = assumptions.minimum_cost(assumptions.target) if assumptions.per_site * listed >= assumptions.target else None
        feasibility_note = _shortfall_graphic(participants, assumptions.target, assumptions.budget, needed)
    if len(gaps):
        gap_names = ", ".join(gaps["country_iso3"].head(3).map(names))
        note.append(html.P(f"Consider feasibility outreach in {gap_names}. These countries have an equity gap and no "
                           "named registry facility in the selected years."))
    return title, [
        result,
        feasibility_note,
        shortlist,
        stress_panel,
        _approved_budget_panel(cause_code, protocol, baseline, names, token),
        html.Details([html.Summary("Evidence behind this allocation"), *note,
                      _published_cost_comparison(cause_code, plan)], className="workflow-disclosure"),
    ]


def _gap_bar(label, have, need, have_text, need_text):
    """One scaled row: the solid part is what the plan has, the hatched part what it lacks."""
    scale = max(have, need, 1)
    return html.Div([
        html.Span(label, className="gap-label"),
        html.Div([
            html.Span(className="gap-have", style={"width": f"{100 * min(have, need) / scale:.2f}%"}),
            html.Span(className="gap-miss", style={"width": f"{100 * max(need - have, 0) / scale:.2f}%"}),
        ], className="gap-track"),
        html.Span([html.B(have_text), " of ", need_text], className="gap-value"),
    ], className="gap-row")


def _shortfall_graphic(participants, target, budget_cents, needed_cents):
    """Draw the capacity shortfall as scaled bars instead of a written warning."""
    rows = [_gap_bar("Participants", participants, target, f"{participants:,}", f"{target:,}")]
    if needed_cents is not None:
        rows.append(_gap_bar("Site budget", budget_cents, needed_cents,
                             _money(budget_cents / 100), _money(needed_cents / 100)))
    caption = ("Hatching marks the scenario shortfall. If every listed facility recruited at the planning rate, "
               "the target would require at least the cost shown. A more distributed plan can require more sites."
               if needed_cents is not None else
               "Hatching marks what is missing. The named-site shortlist, recruitment rate and window "
               "cannot reach the target.")
    return html.Figure([
        html.Div([html.Span("Shortfall", className="gap-kicker"),
                  html.Span(f"{target - participants:,}", className="gap-number"),
                  html.Span("participants below target", className="gap-unit")], className="gap-head"),
        html.Div(rows, className="gap-rows"),
        html.Figcaption(caption),
    ], className="plan-gap", role="img",
        **{"aria-label": f"{participants:,} of {target:,} participants supported"})


def _trial_evidence_scope(cause, years):
    try:
        stamp = enrolment_path(cause).stat().st_mtime_ns
    except (FileNotFoundError, ValueError):
        return [], {}, False, "unrecorded"
    cohort = _enrolment_source(cause, stamp, taxonomy_stamp())
    earlier, later = sorted(years)
    records = [row for row in cohort["records"] if row["interventional"] and earlier <= row["year"] <= later]
    evidence = evidence_snapshot()
    aligned = cohort["source_timestamp"] == evidence["source_timestamp"]
    return records, evidence["records"] if aligned else {}, aligned, _enrolment_cohort_date(cohort)


def _distribution_plot(counts, empty, unit, colour=PRUSSIAN):
    figure = _base_figure()
    if counts:
        rows = sorted(counts.items(), key=lambda pair: pair[1])
        values = [value for _, value in rows]
        labels = [label for label, _ in rows]
        figure.add_trace(go.Scatter(
            x=[item for value in values for item in (0, value, None)],
            y=[item for label in labels for item in (label, label, None)],
            mode="lines", line=dict(color="#A8CEC5", width=2), hoverinfo="skip", showlegend=False,
        ))
        figure.add_trace(go.Scatter(
            x=values, y=labels, mode="markers+text", marker=dict(color=colour, size=10),
            text=[f"{value:,.1f}%" if unit.endswith("(%)") else f"{value:,}" for value in values],
            textposition="middle right", cliponaxis=False, showlegend=False,
            hovertemplate="%{y}<br>%{text}<extra></extra>",
        ))
    else:
        figure.add_annotation(x=0.5, y=0.5, xref="paper", yref="paper", text=empty, showarrow=False)
    style_figure(figure, max(255, 100 + 23 * len(counts))).update_xaxes(rangemode="tozero", title=unit.capitalize())
    figure.update_yaxes(showgrid=False, automargin=True)
    return figure


@callback(
    Output("trial-evidence-title", "children"), Output("trial-evidence-summary", "children"),
    Output("trial-evidence-coverage", "children"), Output("trial-evidence-chart", "figure"),
    Output("trial-evidence-chart-note", "children"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("trial-evidence-dimension", "value"), Input("snapshot-poll", "n_intervals"),
)
def render_trial_evidence(tab, cause, years, dimension, _ticks):
    if tab != "trial-evidence":
        return (no_update,) * 5
    rows, evidence, aligned, cohort_date = _trial_evidence_scope(cause, years)
    reviewed = reviewed_evidence()
    names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
    country_counts, stop_categories, typed_evidence = Counter(), Counter(), []
    actual = posted = country_trials = stop_text = stopped = sites = targets = met_target = 0
    for row in rows:
        nct_id = row["nct_id"]
        record = evidence.get(nct_id, {})
        reviewed_trial = reviewed["trials"].get(nct_id, {})
        actual += row["actual"] is not None
        posted += bool(row["results_posted"])
        country_trials += bool(row["observed"])
        country_counts.update(row["observed"])
        if row["status"] in STOPPED:
            stopped += 1
            stop_text += bool(record.get("reason"))
        if reviewed_trial.get("stop_category"):
            stop_categories[reviewed_trial["stop_category"]] += 1
        sites += bool(reconciled_review_sites(reviewed, nct_id, row["actual"]))
        if (reviewed_trial.get("target_basis") in {"Original documented target", "Documented design target"}
                and row["actual"] is not None and reviewed_trial.get("published") == row["actual"]):
            targets += 1
            met_target += row["actual"] >= reviewed_trial["target"]
        if record:
            typed_evidence.append(record)
    ledger = html.Section([
        html.Div([
            html.Div(label, className="ledger-label"),
            html.Div(str(value), className="ledger-value"),
            html.Div(detail, className="ledger-detail"),
        ], className="ledger-item")
        for label, value, detail in (
            ("Actual enrolment", f"{actual:,}", f"of {len(rows):,} studies in scope"),
            ("Stop reasons recorded", f"{stop_text:,}" if aligned else "Unavailable", f"{stopped:,} registered stops"),
            ("Reconciled country counts", f"{country_trials:,}", f"of {len(rows):,} studies in scope"),
            ("Comparable planned and actual counts", f"{targets:,}", f"{sites:,} studies with reconciled site counts"),
        )
    ], className="ledger ledger-4")
    summary = f"Interventional studies in {_years_label(*sorted(years))}. Facility cohort date {cohort_date}."
    if aligned:
        data_version = evidence_snapshot()["source_timestamp"].split("T")[0]
        summary += f" Registry evidence as of {data_version}."
    else:
        summary += " Stop reasons and demographics require an evidence snapshot matched to these registry records."
    if dimension == "coverage":
        coverage = {}
        for label, count, cohort in [
            ("Actual enrolment of studies in scope", actual, len(rows)),
            ("Country counts of studies with results", country_trials, posted),
            ("Stop reasons of registered stops", stop_text, stopped if aligned else 0),
            ("Reconciled site counts of studies in scope", sites, len(rows)),
            ("Comparable target and actual of studies in scope", targets, len(rows)),
        ]:
            if cohort:
                coverage[label] = round(100 * count / cohort, 2)
        chart = _distribution_plot(coverage, "No outcome coverage in this selection", "Coverage (%)")
        detail = "Coverage uses the denominator shown for each measure."
        if targets:
            detail += (f" {met_target:,} of {targets:,} source-checked comparable studies reached the target in "
                       "their final reported count. This review does not estimate attainment by the planned deadline.")
    elif dimension == "stops":
        chart = _distribution_plot(stop_categories, "No independently checked stop categories in this selection", "Studies")
        detail = (f"Published evidence confirms {sum(stop_categories.values()):,} early stops in the source-checked "
                  "subset. Stopping recruitment early and ending the entire trial are distinct events. "
                  "Unverified sponsor descriptions contribute to coverage only.")
    elif dimension in DIMENSIONS:
        counts, pooled, measured = comparable_demographics(typed_evidence, dimension)
        detail = (f"{pooled:,} of {measured:,} trials reporting this measure use the categories shown. "
                  f"Their reported baseline populations total {sum(counts.values()):,} participants."
                  if counts else "Comparable category counts are unavailable in this selection.")
        if dimension == "age":
            age_summaries = sum(bool(record.get("age_summary")) for record in typed_evidence)
            detail += f" {age_summaries:,} trials report a continuous age summary."
        total = sum(counts.values())
        shares = {label: 100 * value / total for label, value in counts.items()} if total else {}
        chart = _distribution_plot(shares, "No comparable categories in this selection", "Share of comparable group (%)")
    else:
        total = sum(country_counts.values())
        mapped = {names.get(key, key): 100 * value / total for key, value in country_counts.most_common(12)} if total else {}
        chart = _distribution_plot(mapped, "No reconciled country totals in this selection", "Share of reconciled enrolment (%)")
        detail = (f"Top countries among {total:,} participants across {country_trials:,} of {len(rows):,} "
                  "selected studies with reconciled country totals. This is a selected reporting subset.")
    return (f"Recruitment decisions for {DISEASE_PATTERNS[cause][0]}", summary, ledger, chart, detail)


@callback(
    Output("workspace-tabs", "value"), Input("open-causal-workspace", "n_clicks"), prevent_initial_call=True,
)
def open_causal_workspace(clicks):
    return "trial-evidence" if clicks else no_update


def _effect_plot(label, estimate, low, high, reference, axis, *, log=False):
    figure = _base_figure()
    figure.add_vline(x=reference, line=dict(color=INK2, dash="dot", width=1.5),
                     annotation_text="No effect", annotation_position="top right")
    figure.add_trace(go.Scatter(
        x=[estimate], y=[label], mode="markers", marker=dict(size=14, color=PLUM),
        error_x=dict(array=[high - estimate], arrayminus=[estimate - low], symmetric=False,
                     color=PLUM, thickness=2.5, width=7),
        customdata=[[low, high]],
        hovertemplate="%{x:.3~f} (95% CI %{customdata[0]:.2~f} to %{customdata[1]:.2~f})<extra></extra>",
        showlegend=False,
    ))
    style_figure(figure, 170).update_xaxes(title=axis, type="log" if log else "linear",
                                           rangemode="normal", zeroline=False)
    figure.update_yaxes(showticklabels=False, showgrid=False)
    return dcc.Graph(figure=figure, config={"displayModeBar": False})


def _published_causal_evidence(question, cause):
    if question not in {"reminder", "multimedia"}:
        return []
    effect = (6, 3, 9) if question == "reminder" else (0, -1, 1)
    takeaway = ("6 more enrolments per 100 people offered follow-up in the source studies (95% CI 3 to 9). "
                "The evidence covers 2 trials and 1,450 people in Canada and Norway."
                if question == "reminder" else
                "The pooled change was 0 enrolments per 100 invited (95% CI −1 to +1), "
                "across 7 trials and 11,612 people in the UK.")
    evidence = [
        html.P([html.Strong("Randomised evidence across trial settings"), takeaway],
               className="decision-verdict decision-supported"),
        _effect_plot("Cochrane review", *effect, 0, "Absolute change in enrolment (percentage points)"),
        html.P("The pooled effect applies to recruitment pathways represented in the review. "
               "Atlas leaves your disease-specific recruitment assumptions editable.",
               className="workflow-hint"),
        html.A("Cochrane review of recruitment strategies", href="https://www.cochrane.org/evidence/MR000013_what-improves-trial-recruitment"),
    ]
    if question == "multimedia" and cause == "COPD":
        evidence.append(html.Details([
            html.Summary("COPD-specific randomised evidence"),
            html.P("In a UK primary-care COPD trial, offering multimedia gave an adjusted enrolment odds ratio "
                   "of 0.84 (95% CI 0.58 to 1.22). The interval includes both a decrease and an increase "
                   "in enrolment. The 58 participating practices were randomised as groups."),
            _effect_plot("COPD trial", 0.844, 0.58, 1.22, 1, "Enrolment odds ratio", log=True),
            html.A("COPD recruitment study by Jolly and colleagues", href="https://pubmed.ncbi.nlm.nih.gov/31340853/"),
        ], className="workflow-disclosure", open=True))
    return evidence


@callback(
    Output("trial-evidence-dag", "children"), Output("trial-evidence-causal", "children"),
    Output("trial-evidence-requirements", "children"),
    Input("workspace-tabs", "value"), Input("trial-evidence-question", "value"), Input("cause", "value"),
)
def render_causal_question(tab, question_key, cause=None):
    if tab != "trial-evidence":
        return no_update, no_update, no_update
    q = CAUSAL_QUESTIONS.get(question_key, CAUSAL_QUESTIONS["trial"])
    causal = causal_designs().get(question_key, causal_designs()["trial"])
    published = _published_causal_evidence(question_key, cause)
    design = ("Assignment determines which strategy is offered." if published else
              f"{q['before']} can influence both {q['exposure'].lower()} and {q['outcome'].lower()}.")
    graph_label = f"{design} {q['exposure']} could affect {q['outcome'].lower()} through {q['mediator'].lower()}."
    graph = html.Figure([
        html.Div([
            html.Span("Study design" if published else "Can influence both the decision and the outcome"),
            html.Strong(q["before"]),
        ], className="causal-baseline"),
        html.Div(className="causal-branch causal-assignment" if published else "causal-branch",
                 **{"aria-hidden": "true"}),
        html.Div([
            html.Div([html.Span(label), html.Strong(q[key])], className=f"causal-node causal-{key}")
            for key, label in (("exposure", "Decision"), ("mediator", "What may change"), ("outcome", "Outcome"))
        ], className="causal-pathway"),
        html.Figcaption("The arrows show the proposed pathways to test.", className="workflow-hint"),
    ], className="causal-figure", role="img", **{"aria-label": graph_label})
    verdict = [
        html.H3(q["question"], className="decision-question"),
        html.Div([html.Span(q["strategies"][0]), html.Span("vs", className="decision-versus"),
                  html.Span(q["strategies"][1])], className="decision-compare"),
        *published,
    ]
    if not published:
        verdict.append(html.P([html.Strong("Causal estimate unavailable"),
                               "This comparison needs outcomes measured at the same follow-up point "
                               "for comparable groups assigned to each strategy."],
                              className="decision-verdict", role="status"))
    requirements = [
        html.Dl([
            html.Div([html.Dt("Comparison groups"), html.Dd(causal.comparison)]),
            html.Div([html.Dt("Start follow-up"), html.Dd(causal.time_zero)]),
            html.Div([html.Dt("Outcome period"), html.Dd(causal.outcome)]),
            html.Div([html.Dt("Measure the effect"), html.Dd(q["measure"])]),
        ], className="decision-protocol"),
        html.P([html.Strong("Adjust only for pre-decision factors: "),
                ", ".join(item.replace("_", " ") for item in causal.confounders) + "."]),
        html.P([html.Strong("Do not adjust for responses after the decision: "),
                ", ".join(item.replace("_", " ") for item in causal.post_exposure) + "."],
               className="workflow-hint"),
        html.Ul([html.Li(requirement) for requirement in q["need"]]),
        html.P(q["timing"], className="workflow-hint"),
        html.A("Target trial design and assumptions", href="https://www.bmj.com/content/378/bmj-2022-071108"),
    ]
    if causal.site_types:
        requirements.insert(1, html.Div([
            html.P("Match sites within the same protocol, country, quota band and site type. "
                   "Verify affiliation as of site authorisation."),
            html.Ul([html.Li(label) for _, label in causal.site_types]),
            html.P("Sites with unresolved affiliation stay outside the comparison. Count authorised sites with "
                   "documented zero enrolment at the same elapsed follow-up as other sites."),
            html.A("Tufts CSDD site landscape study", href=TUFTS_SITE_LANDSCAPE_URL),
        ]))
    return graph, verdict, requirements


def _fmt_share(value: float, math: bool = False) -> str:
    return f"{100 * value:.2f}" + ("\\%" if math else "%")


def _num(value: float, decimals: int = 0) -> str:
    """A number for use inside MathJax: braces keep the thousands comma tight."""
    return f"{value:,.{decimals}f}".replace(",", "{,}")


@callback(
    Output("methods-example", "children"),
    Input("cause", "value"), Input("years", "value"), Input("snapshot-token", "data"), Input("data-view", "value"),
)
def render_methods_example(cause_code: str, years: list[int], token: str, view: str = DEFAULT_VIEW):
    state, reason = _disease_quality(token, cause_code)
    if state == "not interpretable":
        return html.P(reason, role="status")
    start, end = int(years[0]), int(years[1])
    _, selected = _scope(token, cause_code, start, end, view)
    cause_name = DISEASE_PATTERNS[cause_code][0]
    n, total = len(selected), selected["trial_sites"].sum()
    p_share, b_share = selected["trial_share"].to_numpy(), selected["burden_share"].to_numpy()
    tvd = 0.5 * np.abs(p_share - b_share).sum()
    theil = theil_index(p_share, b_share)
    under = selected.loc[selected["equity_ratio_display"].lt(0.8), "burden_share"].sum()
    selected = selected.assign(parity=sites_to_parity(selected["trial_sites"], selected["burden_share"]))
    top = selected.sort_values("burden_share", ascending=False).head(6)
    rows = "\n".join(
        f"| {row.country_iso3} | {row.trial_sites:,.0f} | {_fmt_share(row.trial_share)} | {_fmt_share(row.burden_share)} "
        f"| {f'{row.equity_ratio_display:.2f}' if pd.notna(row.equity_ratio_display) else 'Withheld'} | "
        f"{f'{row.parity:,.1f}' if pd.notna(row.equity_ratio_display) else 'Withheld'} |"
        for row in top.itertuples()
    )
    reportable = top[top["equity_ratio_display"].notna()]
    lead = reportable.iloc[0] if not reportable.empty else None
    worked = f"No country shown reaches {MIN_EXPECTED_PLACEMENTS} expected placements."
    if lead is not None:
        worked = rf"""
For {lead.country_iso3}, $\text{{ER}} = {lead.trial_share:.4f} / {lead.burden_share:.4f} = {lead.equity_ratio_display:.2f}$.
The parity comparison for this country is $x = \max\big(({lead.burden_share:.4f} \times {_num(total)} -
{_num(lead.trial_sites)}) / (1 - {lead.burden_share:.4f}),\, 0\big) = {_num(lead.parity, 1)}$ additional placements.
"""

    text = [f"""
**Scope.** {cause_name}, {_years_label(start, end)}. The cohort has $N = {n}$ countries with measured burden and
$S = {_num(total)}$ study–country placements. Burden uses WHO estimate year(s) {selected['burden_years'].iloc[0]}.

**Largest burden countries.**

| Country | $s_c$ | $p_c$ | $b_c$ | $\\text{{ER}}_c$ | $x_c$ (parity need) |
| --- | ---: | ---: | ---: | ---: | ---: |
{rows}

{worked}

**Distribution measures.**

$$\\tfrac{{1}}{{2}}\\sum_c |p_c - b_c| = {tvd:.4f} \\quad\\Rightarrow\\quad A = 100\\,(1 - {tvd:.4f}) = {100 * (1 - tvd):.1f}$$

$$T = \\sum_c p_c \\ln(p_c / b_c) = {theil:.4f}, \\qquad U = {_fmt_share(under, math=True)} \\text{{ of burden in countries with ER}} < 0.8$$
"""]

    forecast = _activity_forecast(token, cause_code, view)
    if forecast.future.empty:
        text.append("**Forecast.** At least four covered years of history are required.")
    else:
        rows = []
        for row in forecast.future.itertuples():
            interval = f"{row.lower:,.0f}–{row.upper:,.0f}" if np.isfinite(row.lower) else "Insufficient history"
            rows.append(f"| {row.year} | {row.model} | {row.estimate:,.0f} | {interval} | {row.calibration_count} |")
        text.append("\n".join([
            f"**Forecast.** {len(forecast.history)} years of registry history through {forecast.history.index[-1]}.",
            "", "| Year | Selected model | Placements | 80% range | Calibration errors |",
            "| --- | --- | ---: | --- | ---: |", *rows,
        ]))

    sites = _trial_site_counts(token, cause_code, max(start, end - 4), end)
    in_cohort = sites.reindex(selected["country_iso3"], fill_value=0)
    text.append(f"**Trial planning evidence.** {int(in_cohort.sum()):,} distinct named {cause_name} facilities across "
                f"{int((in_cohort > 0).sum()):,} countries with measured burden for {_years_label(start, end)}.")
    return display_math("\n".join(text))


if __name__ == "__main__":
    port = int(os.getenv("PORT", "8050"))
    app.run(host="0.0.0.0", port=port, debug=os.getenv("DASH_DEBUG", "0") == "1")
