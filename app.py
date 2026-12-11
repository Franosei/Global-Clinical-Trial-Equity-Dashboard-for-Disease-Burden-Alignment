"""Global Clinical Trial Equity Intelligence dashboard.

Run locally with ``python app.py``. The application reads atomic parquet
snapshots produced by the Python pipeline and can refresh one disease directly
from ClinicalTrials.gov.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import replace
from datetime import datetime, timezone
from functools import lru_cache
import os
from pathlib import Path

from dash import Dash, Input, Output, State, callback, ctx, dash_table, dcc, html, no_update
from dash.dash_table.Format import Format, Group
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
from py.approved_allocation import allocate_protocol, read_approved_plans
from py.cms_research_payments import PATH as PAYMENT_PATH, read_snapshot as read_payment_snapshot
from py.enrolment import read_snapshot as read_enrolment, snapshot_path as enrolment_path
from py.enrolment_model import analyse as analyse_enrolment
from py.enrolment_taxonomy import UNAVAILABLE, UNSPECIFIED, classifications, taxonomy, taxonomy_stamp
from py.forecasting import MODELS, project_activity, registry_predictors
from py.global_health_sources import DISEASE_GROUPS, DISEASE_PATTERNS
from py.indices import scope_for_years
from py.live import read_status, refresh
from py.methods import display_math, sections as methods_sections
from py.planner import (
    CAPACITY_PERCENTILES,
    assign_to_facilities,
    cost_scale,
    facility_capacity,
    new_site_capacity,
    optimise_plan,
    research_cities,
)
from py.protocol_costs import (
    EVIDENCE_KINDS,
    UNITS,
    comparable_site_rates,
    estimate_rate,
    load_protocol_costs,
    scheduled_visit_scenario,
)


ROOT = Path(__file__).resolve().parent
GOLD_PATH = ROOT / "data" / "gold" / "country_interval_disease.parquet"
CT_PATH = ROOT / "data" / "clean" / "ctgov_sites.parquet"
WHO_PATH = ROOT / "data" / "clean" / "who_daly_selected.parquet"
FACILITIES_PATH = ROOT / "data" / "clean" / "ctgov_facilities.parquet"
RESOURCES_PATH = ROOT / "data" / "clean" / "country_resources.parquet"
CFG = yaml.safe_load((ROOT / "config" / "sources.yaml").read_text(encoding="utf-8"))
POLL_MS = int(CFG.get("live", {}).get("dashboard_poll_seconds", 300)) * 1000
FRESHNESS_WARNING_HOURS = int(CFG.get("live", {}).get("freshness_warning_hours", 36))
FORECAST_HORIZON = int(CFG.get("live", {}).get("forecast_horizon_years", 3))
FORECAST_LOOKBACK = int(CFG.get("live", {}).get("forecast_lookback_years", 8))
SIMULATION_DRAWS = int(CFG.get("live", {}).get("simulation_draws", 500))
CURRENT_YEAR = datetime.now(timezone.utc).year
PLANNER = CFG.get("planner", {})
FIRST_YEAR = int(CFG.get("years", {}).get("start", 2000))
RECENCY_WINDOWS = int(PLANNER.get("recency_windows", 1))
# Default view: the five most recent complete years.
DEFAULT_YEARS = [CURRENT_YEAR - 5, CURRENT_YEAR - 1]

# Two-ink print palette on warm paper. Prussian blue carries data; vermilion is
# reserved for under-representation (the gap) and for new ground in the plan.
# Both validated together for colour-vision deficiency (protan dE 20.8).
PAPER = "#F4F1EA"
WASH = "#E8E2D5"      # no-data land, quiet fills
RULE = "#CFC8B8"      # hairlines
GRID = "#E0D9CB"
INK = "#16140F"       # text
INK2 = "#57534A"      # secondary text
FAINT = "#9A9486"     # tertiary text, baselines
PRUSSIAN = "#2560A6"
VERMILION = "#D2491F"
PRUSSIAN_SOFT = "rgba(37, 96, 166, 0.12)"
SERIF = "Fraunces, Georgia, serif"
MONO = "'IBM Plex Mono', 'SFMono-Regular', Consolas, monospace"
# Diverging scale for the equity ratio on a log2 axis: vermilion below parity,
# warm neutral at parity, Prussian above.
ER_SCALE = [[0.0, VERMILION], [0.25, "#E7A389"], [0.5, "#E6E0D3"], [0.75, "#9DB2D1"], [1.0, PRUSSIAN]]
BAND_COLOURS = [VERMILION, "#E7A389", "#CBC4B4", "#9DB2D1", PRUSSIAN]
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
    paths = (GOLD_PATH, CT_PATH, WHO_PATH, FACILITIES_PATH, RESOURCES_PATH)
    stamps = [path.stat().st_mtime_ns for path in paths if path.exists()]
    return str(max(stamps, default=0))


@lru_cache(maxsize=2)
def _annual_cached(_token: str) -> pd.DataFrame:
    if not CT_PATH.exists():
        return pd.DataFrame(columns=["country_iso3", "year", "cause_code", "trial_sites"])
    frame = pd.read_parquet(CT_PATH)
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
    return text + (" (to date)" if end == CURRENT_YEAR else "")


def _scope(token: str, cause_code: str, start: int, end: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """All countries for the selected disease and years, and the burden-observed cohort."""
    scope = scope_for_years(_annual_cached(token), _who_cached(token), cause_code, start, end)
    if scope.empty:
        raise ValueError("No data are available for the selected scope")
    selected = scope[scope["burden_dalys"].fillna(0) > 0].copy()
    return scope, selected


def _base_figure(title: str | None = None) -> go.Figure:
    figure = go.Figure()
    figure.update_layout(title=title)
    return style_figure(figure)


def style_figure(figure: go.Figure, height: int = 380) -> go.Figure:
    """Print-like chart styling: no boxes, dotted value grid, monospaced labels."""
    figure.update_layout(
        height=height,
        margin=dict(l=6, r=18, t=30, b=6),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family=MONO, color=INK2, size=11),
        hoverlabel=dict(bgcolor=PAPER, bordercolor=INK, font=dict(family=MONO, color=INK, size=11)),
        legend=dict(orientation="h", yanchor="bottom", y=1.0, xanchor="left", x=0,
                    font=dict(size=10, color=INK2), bgcolor="rgba(0,0,0,0)"),
        bargap=0.45,
    )
    figure.update_xaxes(showgrid=False, zeroline=False, linecolor=RULE, ticks="outside", tickcolor=RULE,
                        ticklen=4, title_font=dict(size=10, color=FAINT))
    figure.update_yaxes(gridcolor=GRID, griddash="dot", zeroline=False, showline=False,
                        title_font=dict(size=10, color=FAINT))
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


def figure_block(number: int | None, title: str, caption: str, graph_id: str) -> html.Figure:
    """A chart panel: title, then how to read it, then the chart."""
    heading = [html.Span(f"Fig. {number:02d}", className="fig-no")] if number is not None else []
    return html.Figure([
        html.Div([*heading, html.H3(title)], className="fig-head"),
        html.Figcaption(caption),
        dcc.Loading(dcc.Graph(id=graph_id, config={"displayModeBar": False}), type="dot", color=VERMILION),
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
def _activity_forecast(token: str, cause_code: str):
    context = registry_predictors(_forecast_registry(token), cause_code)
    return project_activity(
        _annual_cached(token), cause_code, context, last_complete=CURRENT_YEAR - 1,
        horizon=FORECAST_HORIZON, lookback=FORECAST_LOOKBACK,
    )


@callback(
    Output("forecast-chart", "figure"), Output("forecast-readout", "children"),
    Output("forecast-validation", "figure"),
    Input("cause", "value"), Input("snapshot-token", "data"),
)
def render_forecast(cause_code, token):
    forecast = _activity_forecast(token, cause_code)
    projection, validation = _base_figure(), _base_figure()
    if forecast.future.empty:
        return projection, html.P("At least four covered years are needed for a forecast."), validation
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
        x=bridge, y=[last_value, *future["benchmark"]], mode="lines", name="Last-year benchmark",
        line=dict(color=FAINT, width=1.5, dash="dot"), hovertemplate="%{y:,.0f}<extra>Benchmark</extra>",
    ))
    projection.add_trace(go.Scatter(
        x=bridge, y=[last_value, *future["estimate"]], mode="lines+markers", name="Selected forecast",
        line=dict(color=PRUSSIAN, width=2.5, dash="dash"), marker=dict(size=8),
        customdata=["Observed cutoff", *future["model"]],
        hovertemplate="%{y:,.0f} placements<br>%{customdata}<extra>Selected forecast</extra>",
    ))
    projection.update_layout(hovermode="x unified")
    style_figure(projection, 390).update_xaxes(dtick=1).update_yaxes(title="Placements per year", rangemode="tozero")

    for model, colour in zip(MODELS, (FAINT, INK2, PRUSSIAN)):
        rows = forecast.comparison[forecast.comparison["model"].eq(model)].dropna(subset=["wape"])
        if not rows.empty:
            validation.add_trace(go.Bar(
                x=[f"{lead} yr ahead" for lead in rows["horizon"]], y=rows["wape"], name=model,
                marker=dict(color=colour), customdata=rows[["targets", "selected"]].to_numpy(),
                text=["Selected" if value else "" for value in rows["selected"]], textposition="outside",
                hovertemplate="%{y:.1%} weighted absolute error<br>%{customdata[0]} comparable targets<extra>%{fullData.name}</extra>",
            ))
    if not validation.data:
        validation.add_annotation(text="Too few comparable outcomes for error rates", x=0.5, y=0.5,
                                  xref="paper", yref="paper", showarrow=False)
    style_figure(validation, 290).update_yaxes(tickformat=".0%", title="Weighted absolute error", rangemode="tozero")
    validation.update_layout(barmode="group")

    end = future.iloc[-1]
    rows = []
    for row in future.itertuples():
        interval = f"{row.lower:,.0f}–{row.upper:,.0f}" if np.isfinite(row.lower) else "Insufficient history"
        rows.append(html.Tr([
            html.Th(str(row.year), scope="row"), html.Td(f"{row.estimate:,.0f}"), html.Td(interval), html.Td(row.model),
        ]))
    context_note = {
        0: "Too little comparable registry history to fit the context model.",
        1: "The context model uses other-disease activity. Later-phase share is omitted where coverage or variation is too low.",
        2: "The context model uses other-disease activity and later-phase share where reporting coverage is sufficient.",
    }[future["factors"].max()]
    readout = [
        html.Div(f"{end['estimate']:,.0f}", className="readout-big"),
        html.P(f"study-country placements in {int(end['year'])}"),
        html.Table([
            html.Thead(html.Tr([html.Th(label, scope="col") for label in ("Year", "Forecast", "80% range", "Model")])),
            html.Tbody(rows),
        ], className="protocol-cost-table"),
        html.P(context_note, className="chapter-note"),
    ]
    return projection, readout, validation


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

PLAN_TABLE_COLUMNS = [
    ("Country", "country_name"), ("Burden share", "burden_share"),
    ("Equity ratio now", "equity_ratio_before"), ("Equity ratio after", "equity_ratio_after"),
    ("Placements", "placements"), ("Against historical headroom", "placements_existing"),
    ("New sites", "new_sites"), ("Assumed studies per new site", "new_site_capacity"),
    ("Throughput-assumption basis", "capacity_basis"), ("Cost (US$)", "cost"),
    ("Cost index vs reference", "cost_scale"), ("Cost basis", "cost_basis"),
    ("Candidate cities for new sites", "candidate_cities"),
    ("Physicians per 1,000", "physicians_per_1000"), ("Hospital beds per 1,000", "hospital_beds_per_1000"),
    ("Electricity access %", "electricity_access_pct"),
    ("Health spend per capita (US$)", "health_spend_per_capita_usd"),
    ("Logistics index (1 to 5)", "logistics_performance_index"),
    ("Researchers per million", "researchers_per_million"),
]


@lru_cache(maxsize=2)
def _facilities(_token: str) -> pd.DataFrame:
    if not FACILITIES_PATH.exists():
        return pd.DataFrame(columns=["nct_id", "cause_code", "year", "country_iso3", "facility_key",
                                     "facility", "city", "lat", "lon", "anonymised"])
    try:
        study_types = pd.read_parquet(FACILITIES_PATH, columns=["study_type"])
    except Exception as exc:
        raise RuntimeError(
            "The facility snapshot is legacy/unfiltered. Run `python -m py.ctgov` before planning."
        ) from exc
    if set(study_types["study_type"].dropna().astype(str).str.upper()) != {"INTERVENTIONAL"}:
        raise RuntimeError("Planning requires a fully rebuilt INTERVENTIONAL-only facility snapshot.")
    return pd.read_parquet(FACILITIES_PATH, columns=[
        "nct_id", "cause_code", "year", "country_iso3", "facility_key",
        "facility", "city", "lat", "lon", "anonymised",
    ])


@lru_cache(maxsize=2)
def _resources(_token: str) -> pd.DataFrame:
    if not RESOURCES_PATH.exists():
        raise FileNotFoundError("Run `python -m py.resources` to create the country resource layer.")
    return pd.read_parquet(RESOURCES_PATH)


@lru_cache(maxsize=32)
def _capacity(token: str, cause_code: str, start: int, end: int) -> pd.DataFrame:
    return facility_capacity(_facilities(token), cause_code, start, end, RECENCY_WINDOWS)


@lru_cache(maxsize=8)
def _cities(token: str, start: int, end: int) -> pd.DataFrame:
    return research_cities(_facilities(token), start, end, RECENCY_WINDOWS)


@lru_cache(maxsize=64)
def _plan_inputs(token: str, cause_code: str, start: int, end: int, reference: str, percentile: float, scaled: bool):
    _, selected = _scope(token, cause_code, start, end)
    portfolio = selected[["country_iso3", "trial_sites", "burden_share", "equity_ratio"]].reset_index(drop=True)
    capacity = _capacity(token, cause_code, start, end)
    resources = _resources(token)
    headroom = capacity.groupby("country_iso3")["headroom"].sum()
    hubs = new_site_capacity(capacity, resources, portfolio["country_iso3"], percentile,
                             int(PLANNER.get("min_facilities_for_benchmark", 5))).set_index("country_iso3")
    if scaled:
        scale = cost_scale(resources, portfolio["country_iso3"], reference).set_index("country_iso3")
    else:
        scale = pd.DataFrame({"cost_scale": 1.0, "cost_basis": "Not scaled"}, index=portfolio["country_iso3"])
    return portfolio, capacity, headroom, hubs, scale


@lru_cache(maxsize=64)
def _plans(token: str, cause_code: str, start: int, end: int, budget: float, study_cost: float,
           site_cost: float, reference: str, percentile: float, scaled: bool):
    portfolio, _, headroom, hubs, scale = _plan_inputs(token, cause_code, start, end, reference, percentile, scaled)
    args = (portfolio, headroom, hubs["new_site_capacity"], scale["cost_scale"], study_cost)
    smart = optimise_plan(*args, site_cost, budget)
    naive = optimise_plan(*args, site_cost, budget, reuse_capacity=False)
    # The frontier extends past the budget so the planner can see what more money buys.
    smart_curve = optimise_plan(*args, site_cost, 3 * budget).steps
    naive_curve = optimise_plan(*args, site_cost, 3 * budget, reuse_capacity=False).steps
    sensitivity = [(factor, optimise_plan(*args, site_cost * factor, budget)) for factor in (0.5, 1, 2, 4)]
    return smart, naive, smart_curve, naive_curve, sensitivity


def _money(value: float) -> str:
    if not np.isfinite(value):
        return "Not available"
    if abs(value) >= 1e6:
        return f"US${value / 1e6:,.2f}M"
    return f"US${value:,.0f}"


def _cost_to_reach(curve: pd.DataFrame, target: float) -> float:
    reached = curve[curve["alignment"] >= target - 1e-9]
    return float(reached["cumulative_cost"].iloc[0]) if len(reached) else np.nan


def planner_controls() -> html.Div:
    resources = _resources(_snapshot_token())
    priced = resources[resources["health_price_level"].notna()].sort_values("country_name")
    reference_options = [{"label": f"{row.country_name} (health price level {row.health_price_level:.0f})",
                          "value": row.country_iso3} for row in priced.itertuples()]

    def money_input(label: str, input_id: str, value: float, note: str) -> html.Div:
        return html.Div([
            html.Label(label),
            dcc.Input(id=input_id, type="number", min=0, step=1000, value=value, debounce=True, className="money-input"),
            html.Small(note),
        ], className="planner-field")

    return html.Div([
        money_input("Budget (US$)", "plan-budget", PLANNER.get("budget", 5_000_000),
                    "Total spend available for site start-up"),
        money_input("Study start-up cost per site (US$)", "plan-study-cost", PLANNER.get("study_startup_cost", 25_000),
                    "Activating one study at one qualified site. Default: widely cited Tufts CSDD figure, US prices"),
        money_input("Extra one-time cost of a new site (US$)", "plan-site-cost", PLANNER.get("new_site_cost", 100_000),
                    "Qualifying and equipping a facility new to this disease. No public benchmark: enter your own"),
        html.Div([
            html.Label("Costs are entered at the prices of"),
            dcc.Dropdown(id="plan-reference", options=reference_options,
                         value=PLANNER.get("reference_country", "USA"), clearable=False),
            dcc.Checklist(id="plan-scaled", options=[{"label": " Scale each country's costs by its health price level", "value": "scaled"}],
                          value=["scaled"], className="planner-check"),
        ], className="planner-field"),
        html.Div([
            html.Label("Studies a new site can host in a range this long"),
            dcc.RadioItems(id="plan-capacity", options=list(CAPACITY_PERCENTILES), value="Median",
                           inline=True, className="choice"),
            html.Small("Measured from comparable facilities: same country, else income group, else all countries"),
        ], className="planner-field"),
    ], className="planner-controls")


@lru_cache(maxsize=1)
def _protocol_cost_studies():
    return load_protocol_costs()


def protocol_cost_panel() -> html.Section:
    countries = _resources(_snapshot_token()).sort_values("country_name")
    options = [{"label": row.country_name, "value": row.country_iso3} for row in countries.itertuples()]
    return html.Section([
        html.Div(html.H3("Protocol cost evidence"), className="fig-head"),
        html.P("Published contract evidence and reported research payments for the selected protocol.",
               className="chapter-intro"),
        html.Div(id="protocol-cost-coverage", className="narrative"),
        html.Div([
            html.Div([
                html.Label("Protocol", htmlFor="protocol-cost-study"),
                dcc.Dropdown(id="protocol-cost-study", placeholder="Select a study", clearable=False),
            ], className="planner-field"),
            html.Div([
                html.Label("Country", htmlFor="protocol-cost-country"),
                dcc.Dropdown(id="protocol-cost-country", options=options, value="CZE", clearable=False),
            ], className="planner-field"),
            html.Div([
                html.Label("Participants per site", htmlFor="protocol-cost-participants"),
                dcc.Input(id="protocol-cost-participants", type="number", min=1, step=1, debounce=True,
                          placeholder="e.g. 10", className="money-input"),
            ], className="planner-field"),
        ], className="planner-controls protocol-cost-controls"),
        html.Div(id="protocol-cost-evidence", className="narrative", role="status"),
    ], className="table-block")


@lru_cache(maxsize=2)
def _payment_snapshot(_mtime):
    return read_payment_snapshot()


def payment_evidence():
    try:
        return _payment_snapshot(PAYMENT_PATH.stat().st_mtime_ns)
    except FileNotFoundError:
        return {"studies": {}, "sources": {}, "cohort_counts": {}}


@callback(
    Output("protocol-cost-study", "options"), Output("protocol-cost-study", "value"),
    Output("protocol-cost-coverage", "children"),
    Input("cause", "value"), Input("snapshot-poll", "n_intervals"), State("protocol-cost-study", "value"),
)
def select_cost_protocol(cause_code, _ticks, current):
    contracts = [
        {"label": f"{study.title} ({study.nct_id})", "value": study.nct_id}
        for study in _protocol_cost_studies() if study.cause_code == cause_code
    ]
    contract_ids = {row["value"] for row in contracts}
    cms = payment_evidence()
    matched = sorted(nct_id for nct_id, record in cms["studies"].items() if cause_code in record["causes"])
    options = contracts + [
        {"label": f"{nct_id} · U.S. research payments", "value": nct_id}
        for nct_id in matched if nct_id not in contract_ids
    ]
    checked = cms["cohort_counts"].get(cause_code)
    coverage = [
        html.P(f"{len(contracts):,} protocols with checked public contracts for this disease."),
    ]
    if checked is not None:
        years = sorted(cms["sources"])
        coverage.append(html.P(
            f"{len(matched):,} of {checked:,} U.S.-listed Atlas trials linked to reported payments "
            f"in CMS payment years {years[0]}–{years[-1]}. Payment coverage differs from approved cost coverage."
        ))
        matched_counts = Counter(cause for record in cms["studies"].values() for cause in record["causes"])
        diseases = sorted(cms["cohort_counts"], key=lambda cause: DISEASE_PATTERNS[cause][0])
        coverage_rows = [
            html.Tr([
                html.Td(DISEASE_PATTERNS[cause][0]), html.Td(f"{cms['cohort_counts'][cause]:,}"),
                html.Td(f"{matched_counts[cause]:,}"),
            ])
            for cause in diseases
        ]
        plotted = [cause for cause in diseases if cms["cohort_counts"][cause]]
        counts = [(matched_counts[cause], cms["cohort_counts"][cause]) for cause in plotted]
        chart = _base_figure()
        chart.add_trace(go.Bar(
            x=[matched_count / checked_count for matched_count, checked_count in counts],
            y=[DISEASE_PATTERNS[cause][0] for cause in plotted], orientation="h", customdata=counts,
            marker_color=[PRUSSIAN if cause == cause_code else "#9aafbf" for cause in plotted],
            hovertemplate="%{y}<br>%{customdata[0]:,} of %{customdata[1]:,} linked (%{x:.1%})<extra></extra>",
        ))
        style_figure(chart, max(280, 84 + 22 * len(plotted))).update_xaxes(
            title="Share of checked U.S.-listed trials linked to a payment record", tickformat=".0%", rangemode="tozero",
        ).update_yaxes(autorange="reversed", showgrid=False, automargin=True)
        coverage.append(html.Details([
            html.Summary("U.S. research-payment coverage across diseases"),
            dcc.Graph(figure=chart, config={"displayModeBar": False}),
            html.Div(html.Table([
                html.Thead(html.Tr([html.Th(label, scope="col") for label in ("Disease", "Studies checked", "Matched studies")])),
                html.Tbody(coverage_rows),
            ], className="protocol-cost-table"), className="protocol-cost-scroll"),
        ]))
    if not options:
        return [], None, coverage
    value = current if any(option["value"] == current for option in options) else options[0]["value"]
    return options, value, coverage


@callback(
    Output("protocol-cost-country", "value"),
    Input("protocol-cost-study", "value"), State("protocol-cost-country", "value"),
)
def select_cost_country(nct_id, current):
    countries = {line.country for study in _protocol_cost_studies() if study.nct_id == nct_id for line in study.costs}
    if nct_id in payment_evidence()["studies"]:
        countries.add("USA")
    return current if current in countries or not countries else sorted(countries)[0]


def _recorded_money(currency: str, value) -> str:
    text = f"{value:,.2f}"
    return f"{currency} {text.removesuffix('.00')}"


@callback(
    Output("protocol-cost-evidence", "children"),
    Input("protocol-cost-study", "value"), Input("protocol-cost-country", "value"),
    Input("protocol-cost-participants", "value"),
)
def render_protocol_costs(nct_id, country, participants):
    study = next((item for item in _protocol_cost_studies() if item.nct_id == nct_id), None)
    cms = payment_evidence()
    matched = cms["studies"].get(nct_id)
    if study is None and matched is None:
        return html.P("No matched public payment or contract records for this selection.")
    registry = html.A(f"{nct_id} · Protocol {study.protocol_id}" if study else nct_id,
                      href=f"https://clinicaltrials.gov/study/{nct_id}", target="_blank", rel="noopener")
    lines = [line for line in study.costs if line.country == country] if study else []
    payments = []
    if matched and country == "USA":
        payments = [
            html.H4("Reported research payments to U.S. recipients"),
            html.P("These records cover disclosed cash or equivalent payments linked by exact trial ID. They do not measure full study spend, which country incurred the expense, or the cost of activating a site."),
            html.Ul([
                html.Li([
                    f"{year} · {_recorded_money('USD', cents / 100)} across {count:,} records · ",
                    html.A("CMS source", href=cms["sources"][year]["dataset"], target="_blank", rel="noopener"),
                ]) for year, (cents, count) in sorted(matched["payments"].items())
            ]),
        ]
    if not lines:
        if payments:
            return [html.P(registry), *payments, html.P("No checked contract rates for this protocol in the selected country.")]
        return [html.P(registry), html.P("No source-checked cost records for this protocol in the selected country.")]

    evidence = []
    scenarios = []
    valid_participants = (
        type(participants) is int and participants >= 1
        or isinstance(participants, float) and participants.is_integer() and participants >= 1
    )
    for line in lines:
        amount = "Unavailable" if line.amount is None else _recorded_money(line.currency, line.amount)
        evidence.append(html.Tr([
            html.Td(line.site), html.Td(line.component),
            html.Td([amount, html.Small(UNITS[line.unit])]),
            html.Td([EVIDENCE_KINDS[line.kind], html.Small(line.note)]),
            html.Td(html.A(line.source_date.isoformat(), href=line.source, target="_blank", rel="noopener")),
        ]))
        if valid_participants and line.kind == "contracted_rate" and line.unit == "per_participant":
            partial = scheduled_visit_scenario(line, int(participants))
            scenarios.append(html.Li([
                html.B(_recorded_money(line.currency, partial)),
                f" for {int(participants):,} participants at {line.site}, using the published "
                f"{line.source_date.year} rate for {line.component.lower()}.",
            ]))

    items = [
        html.P(registry),
        html.Div(html.Table([
            html.Thead(html.Tr([html.Th(label, scope="col") for label in ("Site", "Cost item", "Amount", "Evidence", "Source date")])),
            html.Tbody(evidence),
        ], className="protocol-cost-table"), className="protocol-cost-scroll"),
    ]
    if scenarios:
        items.extend([
            html.H4("Partial cost scenario at the source site"),
            html.Ul(scenarios),
            html.P("The scenario covers the listed participant rate. Site start-up and other unpriced items remain unresolved."),
        ])

    estimates = []
    for group in comparable_site_rates(study, country):
        line = group[0]
        estimate = estimate_rate(group)
        detail = estimate.status
        if estimate.rate is not None and estimate.interval is not None:
            lo, hi = (_recorded_money(line.currency, value) for value in estimate.interval)
            detail = (f"{_recorded_money(line.currency, estimate.rate)} {UNITS[line.unit]}, "
                      f"{line.price_year} prices. Modelled 80% range {lo} to {hi}.")
        if estimate.coverage is not None and estimate.median_percent_error is not None:
            detail += (f" Held-out coverage {estimate.coverage:.0%} across {estimate.held_out} sites. "
                       f"Median absolute percentage error {estimate.median_percent_error:.1%}.")
        estimates.append(html.Li(f"{line.component} · {len(group)} comparable records. {detail}"))
    items.append(html.H4("Estimate for another site"))
    if estimates:
        items.append(html.Ul(estimates))
    else:
        items.append(html.P("Withheld pending comparable site rates for the same protocol, country and cost scope."))
    return items + payments


def _approved_plans():
    location = os.getenv("ATLAS_APPROVED_PLAN_INPUTS")
    return read_approved_plans(Path(location)) if location else ()


def approved_allocation_panel():
    return html.Section([
        html.Div(html.H3("Allocation using approved protocol inputs"), className="fig-head"),
        html.P("Uses documented site capacity and finance-reviewed cost ranges for a specific protocol.",
               className="chapter-intro"),
        dcc.Dropdown(id="approved-protocol", placeholder="No approved protocols available", clearable=False),
        html.Div(id="approved-allocation", className="narrative", role="status"),
    ], className="table-block")


@callback(
    Output("approved-protocol", "options"), Output("approved-protocol", "value"),
    Input("cause", "value"),
)
def approved_protocol_options(cause_code):
    try:
        plans = _approved_plans()
    except (OSError, ValueError, TypeError, KeyError, yaml.YAMLError):
        return [], None
    options = [{"label": plan.protocol, "value": plan.protocol} for plan in plans if plan.cause == cause_code]
    return options, options[0]["value"] if options else None


@callback(
    Output("approved-allocation", "children"),
    Input("approved-protocol", "value"), Input("cause", "value"), Input("years", "value"),
    Input("snapshot-token", "data"),
)
def render_approved_allocation(protocol, cause_code, years, token):
    try:
        plans = _approved_plans()
    except (OSError, ValueError, TypeError, KeyError, yaml.YAMLError):
        return html.P("The approved-input file could not be validated. Check the input format and evidence dates.")
    plan = next((plan for plan in plans if plan.cause == cause_code and plan.protocol == protocol), None)
    if plan is None:
        return html.P("No approved protocol inputs for this disease. Use the scenario below for exploration.")
    try:
        if plan.protocol.startswith("NCT"):
            observed = _enrolment_snapshot(cause_code)
            match = next((row for row in observed[1] if row["nct_id"] == plan.protocol), None) if observed else None
            if match:
                registered = set(match["sites"]) | set(match.get("removed_countries", ())) | set(match["observed"])
                plan = replace(plan, registered=plan.registered | registered)
        _, baseline = _scope(token, cause_code, *sorted(years))
        result = allocate_protocol(baseline, plan, datetime.now(timezone.utc).date())
    except (ValueError, RuntimeError) as exc:
        return html.P(str(exc))
    items = [html.P(
        f"Allocation window {plan.window_from} to {plan.window_through}. "
        f"Budget {_money(plan.budget_cents / 100)} and {plan.remaining_participants:,} available enrolment slots. "
        f"Registry-based alignment {result.score_before:.1f} to {result.score_after:.1f}."
    )]
    if result.selected:
        central_spend = sum(row.central_cents for row in result.selected) / 100
        upper_spend = sum(row.upper_cents for row in result.selected) / 100
        planned = sum(row.planned_participants for row in result.selected)
        items.append(html.P(
            f"{len(result.selected)} new study-country placements using {planned:,} enrolment slots. "
            f"Central cost {_money(central_spend)} with an upper cost of {_money(upper_spend)}."
        ))
        countries = [row.country for row in result.selected]
        sites = [row.site for row in result.selected]
        costs, slots = _base_figure(), _base_figure()
        for figure, values, label, color, value_format in (
            (costs, [row.central_cents / 100 for row in result.selected], "Central cost", PRUSSIAN, "$,.0f"),
            (costs, [row.upper_cents / 100 for row in result.selected], "Upper cost", VERMILION, "$,.0f"),
            (slots, [row.planned_participants for row in result.selected], "Planned participants", PRUSSIAN, ","),
            (slots, [row.confirmed_capacity for row in result.selected], "Confirmed capacity", FAINT, ","),
        ):
            figure.add_trace(go.Bar(
                x=values, y=countries, orientation="h", name=label, marker_color=color, customdata=sites,
                hovertemplate=f"<b>%{{y}} · %{{customdata}}</b><br>%{{x:{value_format}}}<extra>{label}</extra>",
            ))
        for figure, title in ((costs, "Country package cost (US$)"), (slots, "Participants by country")):
            style_figure(figure, max(250, 100 + 34 * len(countries))).update_xaxes(title=title, rangemode="tozero")
            figure.update_layout(barmode="group")
            figure.update_yaxes(autorange="reversed", showgrid=False)
        items.append(html.Div([
            dcc.Graph(figure=costs, config={"displayModeBar": False}),
            dcc.Graph(figure=slots, config={"displayModeBar": False}),
        ], className="spread spread-1-1"))
        items.append(html.Ul([html.Li(f"{row.country} · {row.site}") for row in result.selected]))
    else:
        items.append(html.P("No qualifying allocation improves alignment within the budget."))
    if result.excluded:
        items.append(html.Details([
            html.Summary("Why candidates were excluded"),
            html.Ul([html.Li(f"{country} · {reason}") for country, reason in result.excluded.items()]),
        ]))
    return items


METHOD_PARAMS = {
    "lookback": FORECAST_LOOKBACK, "horizon": FORECAST_HORIZON,
    "sim_draws": SIMULATION_DRAWS, "seed": 42, "recency": RECENCY_WINDOWS,
    "min_facilities": int(PLANNER.get("min_facilities_for_benchmark", 5)),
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
    return html.Div([contents, html.Div(blocks + [example], className="methods-body")], className="methods-layout")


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
            "Estimated site costs and price-level scaling",
            "Protocol- and country-specific actual costs",
            "Approved budgets, contracts, invoices and finance-coded actuals with a common cost taxonomy",
            "Public contract evidence available for CELIA",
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
            html.B("Minimum validation gate. "),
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
                options=[{"label": "All trials for the selected disease", "value": "all"}],
            ),
            html.Small(
                "Classification describes the trial’s registered focus. A trial can carry several labels. "
                "The filter lists studies across all years. Country counts cover all participants in the selected trials."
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
            html.Div(html.H3("Participants by country"), className="fig-head"),
            dash_table.DataTable(
                id="enrolment-countries", page_size=12, filter_action="native", sort_action="native",
                export_format="csv", **TABLE_STYLE,
            ),
        ], className="table-block"),
        html.Div([
            html.Section([
                html.H3("How the model performed", className="aside-title"),
                html.Div(id="enrolment-validation", className="narrative"),
            ], className="aside"),
            html.Section([
                html.H3("Inspect a study", className="aside-title"),
                dcc.Dropdown(id="enrolment-study", placeholder="Search by NCT ID", clearable=True),
                html.Div(id="enrolment-study-details", className="chapter-note"),
                dash_table.DataTable(id="enrolment-study-countries", page_size=8, **TABLE_STYLE),
            ], className="aside"),
        ], className="spread spread-1-1"),
    ]


@lru_cache(maxsize=3)
def _enrolment_source(cause_code: str, _mtime: int, _taxonomy_mtime: int) -> dict:
    snapshot = read_enrolment(cause_code)
    narrower = taxonomy().get(cause_code, frozenset())
    for row in snapshot["records"]:
        row["classifications"] = classifications(cause_code, row, narrower)
    snapshot["classification_counts"] = dict(Counter(
        term for row in snapshot["records"] if row["interventional"] for term in row["classifications"]
    ))
    return snapshot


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

app = Dash(__name__, title="Trial Equity Atlas", update_title="Recomputing…")
server = app.server


@server.get("/health")
def health() -> tuple[dict[str, str], int]:
    """Fast readiness endpoint for Railway and container health checks."""
    return {"status": "ok"}, 200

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
                html.Div([html.Span("Years", className="bar-label"), html.Span(id="years-label", className="years-label")],
                         className="bar-field-head"),
                dcc.RangeSlider(id="years", min=FIRST_YEAR, max=CURRENT_YEAR, step=1, value=DEFAULT_YEARS,
                                marks=year_marks, allowCross=False, pushable=0, updatemode="mouseup",
                                tooltip={"placement": "bottom", "always_visible": False}, className="year-slider"),
            ], className="bar-field bar-years"),
            html.Div([
                html.Span(id="freshness-badge", className="freshness-badge"),
                html.Span(id="last-updated", className="bar-updated"),
                html.Button("Refresh", id="refresh-live", n_clicks=0, className="text-button"),
                html.Div(id="refresh-message", className="refresh-message"),
            ], className="bar-meta"),
        ], className="control-bar"),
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
        dcc.Tabs(id="workspace-tabs", value="overview", className="chapters", parent_className="chapters-parent", mobile_breakpoint=0, children=[
            chapter("Overview", "overview", [
                html.Div([
                    figure_block(1, "Where trials go, relative to where disease is", "Equity ratio: a country's share of trials divided by its share of burden. Vermilion countries host fewer trials than their burden implies; blue, more. Unshaded land has no burden estimate.", "equity-map"),
                    figure_block(2, "The largest gaps", "Additional placements each country would need to reach parity on its own. Each figure assumes no other country changes, so they do not add up.", "priority-bars"),
                ], className="spread spread-2-1"),
                html.Div([
                    figure_block(3, "Burden against trials, country by country", "Each circle is a country, sized by burden. On the dotted diagonal trials match burden exactly; below it, a country is under-researched. Both axes are logarithmic.", "alignment-scatter"),
                    figure_block(4, "Countries by equity band", "Count of countries in each band of the equity ratio, from critical (under half their fair share) to high (over double).", "er-distribution"),
                ], className="spread spread-1-1"),
            ]),
            chapter("Forecast", "forecast", [
                html.Div([
                    figure_block(None, "Global trial activity and forecast", "Annual interventional study-country placements. The shaded band shows the range calibrated from earlier forecasts where enough history is available.", "forecast-chart"),
                    html.Aside([html.Div("Forecast by year", className="aside-title"), html.Div(id="forecast-readout", className="narrative")], className="aside"),
                ], className="spread spread-2-1"),
                figure_block(None, "Which models predicted past years best?", "Lower error is better. Models are compared on the same years within each horizon. The selection also requires any registry-context improvement to hold up in the more recent years.", "forecast-validation"),
                html.P("The model tests whether activity in other diseases and the selected disease’s phase mix improve projections of registry activity. Funding, policy and sponsor pipeline changes lack consistent time series in this snapshot.", className="chapter-note"),
            ]),
            chapter("Scenarios", "scenario", [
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
                    figure_block(7, "Equity ratio before and after", "The twenty highest-burden countries. Grey: today. Blue: after the scenario. The dotted line is parity.", "scenario-comparison"),
                ], className="spread spread-1-1"),
            ]),
            chapter("Resource plan", "planner", [
                approved_allocation_panel(),
                html.H3("Exploratory allocation scenario"),
                html.P("Explore changes in historical study-country alignment using assumed costs and registered facility activity. The protocol allocation above uses separate evidence for feasible capacity and costs.", className="chapter-intro"),
                planner_controls(),
                html.Section([
                    ledger_item("Alignment for this budget", "plan-alignment", "plan-alignment-detail"),
                    ledger_item("Sites involved", "plan-sites", "plan-sites-detail"),
                    ledger_item("Budget used", "plan-spent", "plan-spent-detail"),
                    ledger_item("Saving for the same equity", "plan-saving", "plan-saving-detail"),
                ], className="ledger ledger-4"),
                html.Div([
                    figure_block(8, "Alignment and spending", "The curves show the order in which the model adds placements. The dots show the plans recalculated at your budget.", "plan-frontier"),
                    figure_block(9, "Where the placements go", "Top recipients. Blue: studies assigned against historical activity headroom. Vermilion: studies assigned to assumed new sites.", "plan-countries"),
                ], className="spread spread-1-1"),
                figure_block(None, "How sensitive is the plan to cost and capacity?", "Each cell shows the alignment gain at the same budget. Hover for spending, placements and new sites. The outlined cell uses the costs entered and all historical headroom.", "plan-stress-test"),
                html.Div([
                    figure_block(10, "Sites in the plan", "Blue circles: existing facilities taking extra studies, sized by studies added. Vermilion diamonds: new sites, placed at the country's most research-active city.", "plan-map"),
                    html.Aside([html.Div("If a new site costs more or less", className="aside-title"), html.Div(id="plan-sensitivity", className="sensitivity")], className="aside"),
                ], className="spread spread-2-1"),
                html.Section([
                    html.Div([html.Span("Table", className="fig-no"), html.H3("Country plan with cost and infrastructure")], className="fig-head"),
                    dash_table.DataTable(id="plan-table", page_size=15, filter_action="native", sort_action="native", export_format="csv", **TABLE_STYLE),
                    html.Div(id="plan-excluded", className="plan-excluded"),
                ], className="table-block"),
                html.Div(id="plan-method", className="chapter-note"),
                protocol_cost_panel(),
            ]),
            chapter("Enrolment", "enrolment", enrolment_tab_content()),
            chapter("Methods", "methods", [methods_tab_content()]),
            chapter("Data & sources", "quality", [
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
        ]),
        html.Footer([
            html.Span("Descriptive analytics and planning scenarios. Not causal evidence, and not medical advice."),
            html.Span("Sources: ClinicalTrials.gov · WHO Global Health Estimates · World Bank ICP and WDI"),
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
    default = [{"label": "All trials for the selected disease", "value": "all"}]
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
    Output("enrolment-study", "options"),
    Output("enrolment-study", "value"),
    Input("cause", "value"), Input("years", "value"), Input("snapshot-poll", "n_intervals"),
    Input("enrolment-class", "value"),
    State("enrolment-study", "value"),
)
def render_enrolment(cause_code, years, _ticks, selected_class, chosen):
    loaded = _enrolment_snapshot(cause_code, selected_class)
    if loaded is None:
        message = "No enrolment snapshot is available for the selected disease."
        return message, "—", "—", "—", "—", [], [], [], [], None
    snapshot, records, report = loaded
    start, end = sorted(years)
    selected = [row for row in records if start <= row["year"] <= end]
    unavailable = sum(start <= row["year"] <= end for row in snapshot["missing_from_api"])
    country_rows = {}
    names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
    trials = []
    resolved = 0
    estimated = 0
    headers = ("Country", "Reported participants", "Estimated participants", "Listed studies without country counts")
    for row in selected:
        observed, estimates = row["observed"], row["estimates"]
        resolved += bool(observed)
        estimated += bool(estimates)
        if observed or estimates:
            trial_status = "reported" if observed else row["estimate_basis"]
            trials.append({"label": f"{row['nct_id']} · {row['year']} · {trial_status}", "value": row["nct_id"]})
        for iso in set(row["sites"]) | set(observed) | set(estimates):
            country = country_rows.setdefault(iso, dict(zip(headers, (f"{names.get(iso, iso)} ({iso})", None, None, 0))))
            if iso in observed:
                country[headers[1]] = (country[headers[1]] or 0) + observed[iso]
            if iso in estimates:
                country[headers[2]] = (country[headers[2]] or 0) + estimates[iso][0]
            if iso in row["sites"] and not observed and not estimates:
                country[headers[3]] += 1
    table = sorted(country_rows.values(), key=lambda row: (-(row[headers[1]] or 0), row["Country"]))
    data, columns = _enrolment_table(table, headers)
    stamp = snapshot["source_timestamp"] or snapshot["fetched_at"]
    status = (
        f"ClinicalTrials.gov snapshot dated {stamp[:10]}. Years refer to the Atlas study cohort. "
        "Reported counts reconcile to actual study totals. Blank cells mean no counts of that type were available."
    )
    if unavailable:
        status += f" Registry records were unavailable for {unavailable:,} selected study IDs."
    if selected_class in snapshot["classification_counts"]:
        status += " Enrolment estimates use validation within this classification."
    return (
        status, f"{len(selected):,}", f"{resolved:,}", f"{estimated:,}",
        f"{len(selected) + unavailable - resolved - estimated:,}", data, columns,
        _enrolment_validation(report, selected), sorted(trials, key=lambda item: item["value"]),
        chosen if any(trial["value"] == chosen for trial in trials) else None,
    )


@callback(
    Output("enrolment-study-details", "children"),
    Output("enrolment-study-countries", "data"),
    Output("enrolment-study-countries", "columns"),
    Input("enrolment-study", "value"), Input("cause", "value"),
    Input("enrolment-class", "value"),
)
def render_enrolment_study(nct_id, cause_code, selected_class):
    loaded = _enrolment_snapshot(cause_code, selected_class) if nct_id else None
    row = next((study for study in loaded[1] if study["nct_id"] == nct_id), None) if loaded else None
    if not row or not (row["observed"] or row["estimates"]):
        return "", [], []
    source = html.A(nct_id, href=f"https://clinicaltrials.gov/study/{nct_id}?tab=results")
    if row["observed"]:
        headers = ("Country", "Reported participants")
        records = [dict(zip(headers, (iso, count))) for iso, count in sorted(row["observed"].items())]
    elif row["estimate_basis"] == "Single listed country":
        headers = ("Country", "Estimated participants")
        records = [dict(zip(headers, (iso, values[0]))) for iso, values in row["estimates"].items()]
    else:
        headers = ("Country", "Estimated participants", "Lower", "Upper")
        records = [dict(zip(headers, (iso, *values))) for iso, values in sorted(row["estimates"].items())]
    details = [source, f" · Phase {row['phase']} · Actual study total {row['actual']:,}"]
    if row["estimate_basis"] == "Multi-country model":
        details.append(" · Country ranges target 90% simultaneous coverage within a comparable trial.")
    elif row["estimate_basis"] == "Single listed country":
        details.append(" · Inferred from the only listed country and the reconciled validation cohort.")
    details.append(html.P("Clinical classification: " + ", ".join(row["classifications"])))
    if row.get("registered_conditions"):
        details.append(html.Details([
            html.Summary("Registered conditions"),
            html.Ul([html.Li(term) for term in row["registered_conditions"]]),
        ]))
    data, columns = _enrolment_table(records, headers)
    return details, data, columns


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
)
def describe_years(years: list[int], cause_code: str, token: str):
    start, end = int(years[0]), int(years[1])
    span = end - start + 1
    _, selected = _scope(token, cause_code, start, end)
    # Compact enough for the control bar; the full detail sits in the tooltip.
    detail = [f"{span} year{'s' if span != 1 else ''} of trial starts"]
    if end == CURRENT_YEAR:
        detail.append(f"{CURRENT_YEAR} counts studies registered so far this year")
    if len(selected):
        detail.append(f"burden from WHO estimates for {selected['burden_years'].iloc[0]}")
    return html.Span([html.B(_years_label(start, end))], title="; ".join(detail).capitalize())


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
    Input("strategy", "value"), Input("snapshot-token", "data"),
)
def render_dashboard(cause_code: str, years: list[int], extra_sites: int, strategy: str, token: str):
    start, end = int(years[0]), int(years[1])
    scope, selected = _scope(token, cause_code, start, end)
    total_sites = selected["trial_sites"].sum()
    covered = int((selected["trial_sites"] > 0).sum())
    all_countries = len(selected)
    align = alignment_score(selected["trial_share"], selected["burden_share"])
    underserved_burden = selected.loc[selected["equity_ratio"].fillna(0) < 0.8, "burden_share"].sum()
    theil = theil_index(selected["trial_share"], selected["burden_share"])
    parity = sites_to_parity(selected["trial_sites"], selected["burden_share"])
    selected["sites_to_parity"] = np.ceil(parity)
    selected["er_log"] = np.log2(selected["equity_ratio"].clip(lower=0.125, upper=8).fillna(0.125))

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
        colorbar=dict(orientation="h", x=0, xanchor="left", y=-0.02, yanchor="top", len=0.42, thickness=7,
                      outlinewidth=0, tickvals=[-3, -2, -1, 0, 1, 2, 3],
                      ticktext=["0.125", "0.25", "0.5", "parity", "2", "4", "8"], tickfont=dict(size=10, color=INK2)),
    ))
    style_geo(map_fig, 460)

    # Fig. 2: parity gaps, one colour (they are all gaps).
    priority = selected.nlargest(12, "sites_to_parity").sort_values("sites_to_parity")
    priority_fig = _base_figure()
    priority_fig.add_trace(go.Bar(
        x=priority["sites_to_parity"], y=priority["country_name"], orientation="h", marker=dict(color=VERMILION),
        text=[f"{v:,.0f}" for v in priority["sites_to_parity"]], textposition="outside", cliponaxis=False,
        textfont=dict(family=MONO, size=10, color=INK2), customdata=priority[["equity_ratio", "burden_share"]].to_numpy(),
        hovertemplate="<b>%{y}</b><br>%{x:,.0f} placements to parity<br>Equity ratio %{customdata[0]:.2f}"
                      "<br>Burden share %{customdata[1]:.2%}<extra></extra>"))
    priority_fig.update_xaxes(showticklabels=False, ticks="", showline=False).update_yaxes(showgrid=False, title=None)
    style_figure(priority_fig, 460).update_xaxes(showticklabels=False, ticks="", showline=False)

    # Fig. 3: burden share against trial share on log axes; countries with no
    # trials sit on a labelled floor so they stay visible.
    positive = selected.loc[selected["trial_share"] > 0, "trial_share"]
    # The "none" row sits half a decade below the lowest decade with data, so it
    # never collides with a percentage tick.
    floor = 10 ** (np.floor(np.log10(positive.min())) - 0.5) if len(positive) else 1e-4
    plotted = selected.assign(y=np.where(selected["trial_share"] > 0, selected["trial_share"], floor),
                              size=6 + 30 * np.sqrt(selected["burden_share"] / selected["burden_share"].max()))
    under = plotted["equity_ratio"].fillna(0) < 0.8
    scatter = _base_figure()
    low = min(floor, plotted["burden_share"].min()) * 0.7
    high = max(plotted["y"].max(), plotted["burden_share"].max()) * 1.4
    scatter.add_trace(go.Scatter(x=[low, high], y=[low, high], mode="lines", name="Parity",
                                 line=dict(color=INK2, width=1, dash="dot"), hoverinfo="skip"))
    for mask, name, colour in ((~under, "At or above 0.8× fair share", PRUSSIAN), (under, "Below 0.8× fair share", VERMILION)):
        group = plotted[mask]
        scatter.add_trace(go.Scatter(
            x=group["burden_share"], y=group["y"], mode="markers", name=name,
            marker=dict(color=colour, size=group["size"], opacity=0.72, line=dict(color=PAPER, width=1)),
            customdata=np.column_stack([group["country_name"], group["trial_share"], group["equity_ratio"].fillna(0)]),
            hovertemplate="<b>%{customdata[0]}</b><br>Burden share %{x:.2%}<br>Trial share %{customdata[1]:.2%}"
                          "<br>Equity ratio %{customdata[2]:.2f}<extra></extra>"))
    span_low, span_high = np.log10(low), np.log10(high)
    for row in plotted.nlargest(6, "burden_share").itertuples():
        # Labels on the right half of the chart sit to the left of their circle.
        right_half = np.log10(row.burden_share) > span_low + 0.6 * (span_high - span_low)
        scatter.add_annotation(x=np.log10(row.burden_share), y=np.log10(row.y), text=row.country_name, showarrow=False,
                               xanchor="right" if right_half else "left",
                               xshift=-(row.size / 2 + 4) if right_half else row.size / 2 + 4,
                               font=dict(family=MONO, size=10, color=INK))
    ticks = [v for v in (1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1) if low <= v <= high]
    scatter.update_xaxes(type="log", title="Share of burden", tickvals=ticks, ticktext=[_pct_tick(v) for v in ticks],
                         range=[span_low, span_high])
    y_ticks = [v for v in ticks if v > floor * 2]
    scatter.update_yaxes(type="log", title="Share of trials", tickvals=[floor] + y_ticks,
                         ticktext=["none"] + [_pct_tick(v) for v in y_ticks], range=[span_low, span_high])
    style_figure(scatter, 420)

    # Fig. 4: countries per equity band, ordinal colours matching the map.
    band_labels = ["Critical <0.5", "Under 0.5–0.8", "Aligned 0.8–1.25", "Above 1.25–2", "High >2"]
    bands = pd.cut(selected["equity_ratio"].fillna(0), [-np.inf, .5, .8, 1.25, 2, np.inf], labels=band_labels, right=False)
    distribution = bands.value_counts(sort=False).reindex(band_labels).fillna(0)
    dist_fig = _base_figure()
    dist_fig.add_trace(go.Bar(x=band_labels, y=distribution.to_numpy(), marker=dict(color=BAND_COLOURS),
                              text=[f"{int(v)}" for v in distribution], textposition="outside", cliponaxis=False,
                              textfont=dict(family=SERIF, size=18, color=INK),
                              hovertemplate="%{x}<br>%{y} countries<extra></extra>"))
    dist_fig.update_yaxes(showticklabels=False, showgrid=False, title=None)
    style_figure(dist_fig, 420).update_yaxes(showticklabels=False, showgrid=False)

    # Figs. 6 and 7: scenario.
    scenario = allocate_sites(selected, int(extra_sites or 0), strategy)
    sim = simulate_allocation(selected, int(extra_sites or 0), strategy, SIMULATION_DRAWS)
    scenario_align = alignment_score(scenario["trial_share_after"], scenario["burden_share"])
    scenario_theil = theil_index(scenario["trial_share_after"], scenario["burden_share"])
    recipients = int((scenario["allocated_sites"] > 0).sum())
    allocations = scenario[scenario["allocated_sites"] > 0].nlargest(15, "allocated_sites").sort_values("allocated_sites")
    allocation_fig = _base_figure()
    allocation_fig.add_trace(go.Bar(
        x=allocations["allocated_sites"], y=allocations["country_name"], orientation="h", marker=dict(color=PRUSSIAN),
        text=[f"{v:,.0f}" for v in allocations["allocated_sites"]], textposition="outside", cliponaxis=False,
        textfont=dict(family=MONO, size=10, color=INK2), customdata=allocations[["equity_ratio", "equity_ratio_after"]].to_numpy(),
        hovertemplate="<b>%{y}</b><br>+%{x} placements<br>Equity ratio %{customdata[0]:.2f} → %{customdata[1]:.2f}<extra></extra>"))
    style_figure(allocation_fig, 440).update_xaxes(showticklabels=False, ticks="", showline=False).update_yaxes(showgrid=False)
    # Fig. 7 uses the map's log scale, so every country fits and halving reads
    # the same distance as doubling. Ratios below 1/16 (including none) sit on
    # the axis floor.
    er_floor = 1 / 16
    compare = scenario.nlargest(20, "burden_share").sort_values("burden_share").assign(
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
    compare_fig.update_xaxes(type="log", title="Equity ratio (log scale)", range=[np.log10(er_floor * 0.8), np.log10(er_top)],
                             tickvals=er_ticks, ticktext=["≈0" if v == er_floor else f"{v:g}" for v in er_ticks])
    style_figure(compare_fig, 440).update_yaxes(showgrid=False)

    zero_site = int((selected["trial_sites"] == 0).sum())
    quality = [
        html.Div([html.B(f"{all_countries}/{len(scope)}"), html.Span("Countries with a burden estimate")]),
        html.Div([html.B(f"{covered}/{all_countries}"), html.Span("Countries with any placement")]),
        html.Div([html.B(str(zero_site)), html.Span("Countries with none")]),
        html.Div([html.B("Weekdays"), html.Span("ClinicalTrials.gov refresh cadence")]),
    ]
    status = read_status()
    completed = status.get("completed_at")
    ct_timestamp = status.get("ctgov_data_timestamp")
    gold_time = datetime.fromtimestamp(GOLD_PATH.stat().st_mtime, tz=timezone.utc)
    shown_time = completed or gold_time.isoformat().replace("+00:00","Z")
    freshness_hours = (datetime.now(timezone.utc) - gold_time).total_seconds() / 3600
    badge = "Live snapshot" if completed and freshness_hours < FRESHNESS_WARNING_HOURS else "Repository snapshot"
    badge_class = "freshness-badge live" if badge == "Live snapshot" else "freshness-badge"
    provenance = [
        html.Div([html.B("Clinical trial activity"), html.Span("ClinicalTrials.gov API v2"), html.Small(f"Upstream dataset: {ct_timestamp or 'not recorded'}")]),
        html.Div([html.B("Disease burden"), html.Span("WHO Global Health Estimates 2023, DALYs by country"), html.Small(f"Absolute DALYs per year; {_years_label(start, end)} uses estimate year(s) {selected['burden_years'].iloc[0]}")]),
        html.Div([html.B("Costs and infrastructure"), html.Span("World Bank ICP 2021 health price levels; World Development Indicators"), html.Small("Used by the resource planner; no values are imputed")]),
        html.Div([html.B("Snapshot integrity"), html.Span(status.get("message", "Bundled repository snapshot")), html.Small(f"Dashboard file: {shown_time}")]),
        html.Div([html.B("Metric definition"), html.Span("ER = study-country activity share / burden indicator share"), html.Small("Alignment score = 1 minus total variation distance")]),
        html.Div([html.B("Activity unit"), html.Span("Unique NCT study-country placement"), html.Small("Multiple facilities in one country are counted once in the current historical extract")]),
    ]
    table = scenario[["country_iso3","trial_sites","burden_dalys","burden_rate_per_100k","trial_share","burden_share","equity_ratio","sites_to_parity"]].copy()
    table["burden_dalys"] = table["burden_dalys"].round(0)
    table["burden_rate_per_100k"] = table["burden_rate_per_100k"].round(1)
    table.columns = ["Country","Sites","DALYs per year","DALYs per 100k","Trial share","Burden share","Equity ratio","Sites to parity"]
    table["Trial share"] = table["Trial share"].map(lambda x: f"{x:.2%}")
    table["Burden share"] = table["Burden share"].map(lambda x: f"{x:.2%}")
    table["Equity ratio"] = table["Equity ratio"].map(lambda x: f"{x:.2f}" if pd.notna(x) else "Not available")
    table = table.sort_values("Sites to parity", ascending=False)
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

    return (
        f"{total_sites:,.0f}", "Study–country pairs",
        f"{covered}", f"of {all_countries} with a burden estimate",
        f"{align:.0f}", "of 100; 100 is proportional",
        f"{underserved_burden:.0%}", "in countries below 0.8× fair share",
        f"{theil:.2f}", "0 is proportional",
        map_fig, priority_fig, scatter, dist_fig,
        f"{scenario_align:.1f}", f"Assumption sensitivity P10 to P90: {sim.alignment_p10:.1f} to {sim.alignment_p90:.1f}",
        f"{scenario_theil:.3f}", f"Assumption sensitivity P10 to P90: {sim.theil_p10:.3f} to {sim.theil_p90:.3f}",
        str(recipients), allocation_fig, compare_fig, quality, provenance,
        table.to_dict("records"), columns, badge, badge_class, f"Updated {gold_time:%d %b %Y, %H:%M} UTC",
        headline, dek,
    )


@callback(
    Output("plan-alignment", "children"), Output("plan-alignment-detail", "children"),
    Output("plan-sites", "children"), Output("plan-sites-detail", "children"),
    Output("plan-spent", "children"), Output("plan-spent-detail", "children"),
    Output("plan-saving", "children"), Output("plan-saving-detail", "children"),
    Output("plan-frontier", "figure"), Output("plan-countries", "figure"), Output("plan-map", "figure"),
    Output("plan-sensitivity", "children"), Output("plan-table", "data"), Output("plan-table", "columns"),
    Output("plan-excluded", "children"), Output("plan-method", "children"),
    Input("cause", "value"), Input("years", "value"), Input("plan-budget", "value"),
    Input("plan-study-cost", "value"), Input("plan-site-cost", "value"), Input("plan-reference", "value"),
    Input("plan-scaled", "value"), Input("plan-capacity", "value"), Input("snapshot-token", "data"),
)
def render_planner(cause_code, years, budget, study_cost, site_cost, reference, scaled, capacity_choice, token):
    start, end = int(years[0]), int(years[1])
    span = end - start + 1
    budget = max(float(budget or 0), 0.0)
    study_cost = max(float(study_cost or 0), 0.0)
    site_cost = max(float(site_cost or 0), 0.0)
    if study_cost <= 0:
        return (*([no_update] * 15), "Enter a positive study start-up cost to update the plan.")
    percentile = CAPACITY_PERCENTILES.get(capacity_choice, 0.5)
    is_scaled = "scaled" in (scaled or [])
    portfolio, capacity, _, hubs, scale = _plan_inputs(token, cause_code, start, end, reference, percentile, is_scaled)
    smart, naive, smart_curve, naive_curve, sensitivity = _plans(
        token, cause_code, start, end, budget, study_cost, site_cost, reference, percentile, is_scaled)
    resources = _resources(token).set_index("country_iso3")

    # ---- headline numbers
    facilities_used = assign_to_facilities(capacity, smart.countries)
    n_facilities = int(len(facilities_used))
    gain, naive_gain = smart.alignment_after - smart.alignment_before, naive.alignment_after - naive.alignment_before
    cost_same = _cost_to_reach(smart_curve, naive.alignment_after) if naive.placements else np.nan
    saving = naive.spent - cost_same if np.isfinite(cost_same) else np.nan
    saving_text = _money(saving) if np.isfinite(saving) and saving > 0 else "None"
    saving_detail = (f"Reaches the one-site-per-placement result ({naive.alignment_after:.1f}) for {_money(cost_same)}, "
                     f"{saving / naive.spent:.0%} less" if np.isfinite(saving) and saving > 0 and naive.spent
                     else "No cheaper route to the same alignment in this scope")

    # ---- frontier
    frontier = _base_figure()
    for curve, name, colour, dash in ((naive_curve, "One new site per placement", FAINT, "dash"),
                                      (smart_curve, "Registry-proxy plan", PRUSSIAN, "solid")):
        x = np.concatenate([[0], curve["cumulative_cost"].to_numpy()])
        y = np.concatenate([[smart.alignment_before], curve["alignment"].to_numpy()])
        frontier.add_trace(go.Scatter(x=x, y=y, mode="lines", name=name, line=dict(color=colour, width=2, dash=dash, shape="hv"),
                                      hovertemplate="Spend %{x:$,.0f}<br>Alignment %{y:.1f}<extra>" + name + "</extra>"))
    for result, name, colour in ((naive, "Benchmark at budget", FAINT), (smart, "Resource plan at budget", PRUSSIAN)):
        frontier.add_trace(go.Scatter(
            x=[result.spent], y=[result.alignment_after], mode="markers", showlegend=False, name=name,
            marker=dict(color=colour, size=10, line=dict(color=INK, width=1)),
            hovertemplate="Spend %{x:$,.0f}<br>Alignment %{y:.1f}<extra>%{fullData.name}</extra>",
        ))
    frontier.add_vline(x=budget, line=dict(color=INK, width=1, dash="dot"),
                       annotation_text="budget", annotation_position="top left", annotation_font=dict(family=MONO, size=10, color=INK2))
    frontier.update_xaxes(title="Cumulative spend (US$)", tickprefix="$", rangemode="tozero")
    frontier.update_yaxes(title="Alignment score (0 to 100)")
    frontier.update_layout(hovermode="closest")
    style_figure(frontier, 440)

    # ---- country bars
    plan = smart.countries.merge(hubs[["new_site_capacity", "capacity_basis"]], left_on="country_iso3", right_index=True, how="left")
    plan = plan.merge(scale[["cost_scale", "cost_basis"]], left_on="country_iso3", right_index=True, how="left")
    plan["country_name"] = plan["country_iso3"].map(resources["country_name"]).fillna(plan["country_iso3"])
    recipients = plan[plan["placements"] > 0].sort_values("placements", ascending=False)
    top = recipients.head(15).iloc[::-1]
    bars = _base_figure()
    hover = ("<b>%{customdata[0]}</b><br>%{x} placements %{meta}<br>Equity ratio %{customdata[1]:.2f} → %{customdata[2]:.2f}"
             "<br>New sites %{customdata[3]}<br>Cost %{customdata[4]:$,.0f}<extra></extra>")
    custom = top[["country_name", "equity_ratio_before", "equity_ratio_after", "new_sites", "cost"]].to_numpy()
    bars.add_trace(go.Bar(y=top["country_name"], x=top["placements_existing"], orientation="h", name="Against historical headroom",
                          marker=dict(color=PRUSSIAN, line=dict(color=PAPER, width=2)), customdata=custom,
                          meta="against historical headroom", hovertemplate=hover))
    bars.add_trace(go.Bar(y=top["country_name"], x=top["placements_new_sites"], orientation="h", name="At new sites",
                          marker=dict(color=VERMILION, line=dict(color=PAPER, width=2)), customdata=custom,
                          meta="at new sites", hovertemplate=hover,
                          text=[f"{n} new" if n else "" for n in top["new_sites"]], textposition="outside",
                          textfont=dict(family=MONO, color=INK2, size=10), cliponaxis=False))
    bars.update_layout(barmode="stack", bargap=0.35, legend_traceorder="normal")
    bars.update_xaxes(title="Additional study placements").update_yaxes(title=None, showgrid=False)
    style_figure(bars, 440)

    # ---- map of sites
    cities = _cities(token, start, end)
    best_city = cities.groupby("country_iso3").head(3).groupby("country_iso3").agg(
        candidate_cities=("city", lambda c: ", ".join(c)), lat=("lat", "first"), lon=("lon", "first"))
    opened = plan[plan["new_sites"] > 0].set_index("country_iso3")
    opened = opened.join(best_city, how="left")
    no_city = opened["lat"].isna()
    opened.loc[no_city, "lat"] = resources["capital_lat"].reindex(opened.index[no_city])
    opened.loc[no_city, "lon"] = resources["capital_lon"].reindex(opened.index[no_city])
    opened["location_note"] = np.where(no_city, "No recorded research facility; capital shown for reference",
                                       "Most research-active city: " + opened["candidate_cities"].fillna(""))
    site_map = go.Figure()
    if n_facilities:
        site_map.add_trace(go.Scattergeo(
            lon=facilities_used["lon"], lat=facilities_used["lat"], mode="markers", name="Facility with historical activity headroom",
            marker=dict(color=PRUSSIAN, size=np.clip(6 + 2.5 * facilities_used["assigned"], 8, 26), opacity=0.75, line=dict(color=PAPER, width=1)),
            customdata=facilities_used[["facility", "city", "assigned", "capacity", "used"]].to_numpy(),
            hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>+%{customdata[2]} studies"
                          f"<br>Historical peak %{{customdata[3]}} listings in {span} years, %{{customdata[4]}} in {_years_label(start, end)}<extra></extra>"))
    if len(opened):
        site_map.add_trace(go.Scattergeo(
            lon=opened["lon"], lat=opened["lat"], mode="markers", name="New sites (country total)",
            marker=dict(color=VERMILION, symbol="diamond", size=np.clip(8 + 2 * opened["new_sites"], 10, 30), line=dict(color=PAPER, width=1)),
            customdata=np.column_stack([opened["country_name"], opened["new_sites"], opened["new_site_capacity"], opened["location_note"]]),
            hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]} new sites, up to %{customdata[2]} studies each"
                          "<br>%{customdata[3]}<extra></extra>"))
    style_geo(site_map, 460).update_geos(showcountries=True, countrycolor=PAPER, countrywidth=0.6)
    site_map.update_layout(legend=dict(y=1.02))

    # ---- sensitivity to the new-site cost
    rows = [html.Div([html.B("New-site cost"), html.B("Alignment"), html.B("New sites"), html.B("Historical headroom")], className="sens-row sens-head")]
    for factor, result in sensitivity:
        rows.append(html.Div([
            html.Span(f"{factor:g}× ({_money(site_cost * factor)})"), html.Span(f"{result.alignment_after:.1f}"),
            html.Span(f"{result.new_sites:,}"), html.Span(f"{result.from_existing:,} of {result.placements:,}"),
        ], className="sens-row" + (" sens-current" if factor == 1 else "")))
    rows.append(html.Small("Same budget and study cost. If the plan barely changes across rows, it does not depend much on the new-site estimate."))

    # ---- table
    plan = plan.join(best_city["candidate_cities"], on="country_iso3")
    for column in ("physicians_per_1000", "hospital_beds_per_1000", "electricity_access_pct",
                   "health_spend_per_capita_usd", "logistics_performance_index", "researchers_per_million"):
        plan[column] = plan["country_iso3"].map(resources[column])
    table = recipients[["country_iso3"]].merge(plan, on="country_iso3", how="left")
    table["candidate_cities"] = np.where(table["new_sites"] > 0, table["candidate_cities"].fillna("No recorded research facility"), "")
    out = pd.DataFrame({label: table[column] for label, column in PLAN_TABLE_COLUMNS})
    out["Burden share"] = out["Burden share"].map(lambda v: f"{v:.2%}")
    for label in ("Equity ratio now", "Equity ratio after", "Cost index vs reference"):
        out[label] = out[label].map(lambda v: f"{v:.2f}" if pd.notna(v) else "Not available")
    out["Cost (US$)"] = out["Cost (US$)"].round(0)
    money_columns = {"Cost (US$)", "Health spend per capita (US$)"}
    for label in ("Physicians per 1,000", "Hospital beds per 1,000", "Electricity access %",
                  "Health spend per capita (US$)", "Logistics index (1 to 5)", "Researchers per million"):
        out[label] = out[label].map(lambda v: round(float(v), 2) if pd.notna(v) else "Not reported")
    columns = [{"name": column, "id": column, "type": "numeric", "format": Format(group=Group.yes)}
               if column in money_columns else {"name": column, "id": column} for column in out.columns]

    excluded_share = portfolio.set_index("country_iso3").loc[smart.excluded, "burden_share"].sum() if smart.excluded else 0.0
    excluded_names = ", ".join(str(resources["country_name"].get(iso3, iso3)) for iso3 in smart.excluded)
    excluded = (html.Small(f"Countries missing an ICP 2021 price level: {excluded_names}. "
                           f"They hold {excluded_share:.1%} of burden and are excluded from the cost-scaled allocation.")
                if smart.excluded else None)
    listings = _facilities(token)
    listings = listings[listings["cause_code"] == cause_code]
    named_share = 1 - listings["anonymised"].mean() if len(listings) else np.nan
    pricing = (f"Costs use ICP 2021 health price levels relative to {reference}. " if is_scaled
               else "The entered costs apply equally to all countries. ")
    method = [html.B("Method and limits. "), html.Span(
        f" Historical activity proxy: {int((capacity['headroom'] > 0).sum()):,} named facilities are below their prior activity ceiling for this disease "
        f"(their peak studies in any {span}-year window up to {end}, minus studies already in {_years_label(start, end)}). "
        f"{named_share:.0%} of this disease's site listings name a facility; anonymised sponsor listings cannot be tracked and are excluded. "
        f"The new-site throughput assumption is the {capacity_choice.lower()} of comparable facilities' historical listing activity. "
        f"{pricing}"
        f"The deterministic heuristic greedily selects the available action with the largest alignment gain per dollar; "
        f"it stops at the budget ({smart.stopped_by.lower()}) and does not guarantee a global optimum. "
        "It does not model recruitment rates, eligible participants, regulatory timelines, competing trials or sponsor strategy. "
        "Use protocol-specific, finance-approved costs before operational decisions.")]

    return (
        f"{smart.alignment_after:.1f}", f"From {smart.alignment_before:.1f} now (+{gain:.1f}); one site per placement reaches {naive.alignment_after:.1f} (+{naive_gain:.1f})",
        f"{n_facilities + smart.new_sites:,}", f"{n_facilities:,} existing facilities + {smart.new_sites:,} new sites, versus {naive.new_sites:,} new sites if each placement opened one",
        _money(smart.spent), f"{smart.placements:,} placements; {smart.from_existing:,} use historical activity headroom",
        saving_text, saving_detail,
        frontier, bars, site_map, rows, out.to_dict("records"), columns, excluded, method,
    )


@callback(
    Output("plan-stress-test", "figure"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("plan-budget", "value"), Input("plan-study-cost", "value"), Input("plan-site-cost", "value"),
    Input("plan-reference", "value"), Input("plan-scaled", "value"), Input("plan-capacity", "value"),
    Input("snapshot-token", "data"),
)
def render_plan_stress(tab, cause_code, years, budget, study_cost, site_cost, reference, scaled, capacity_choice, token):
    if tab != "planner":
        return no_update
    budget, study_cost, site_cost = (max(float(value or 0), 0.0) for value in (budget, study_cost, site_cost))
    if study_cost <= 0:
        return no_update
    start, end = (int(year) for year in years)
    percentile = CAPACITY_PERCENTILES.get(capacity_choice, 0.5)
    portfolio, _, headroom, hubs, scale = _plan_inputs(
        token, cause_code, start, end, reference, percentile, "scaled" in (scaled or []),
    )
    cost_factors = (0.75, 1, 1.5)
    headroom_shares = (0, 0.5, 1)
    gains, details = [], []
    for cost_factor in cost_factors:
        row_gains, row_details = [], []
        for share in headroom_shares:
            result = optimise_plan(portfolio, np.floor(headroom * share), hubs["new_site_capacity"],
                                   scale["cost_scale"], study_cost * cost_factor, site_cost * cost_factor, budget)
            row_gains.append(result.alignment_after - result.alignment_before)
            row_details.append([result.alignment_after, result.spent, result.placements, result.new_sites, result.from_existing])
        gains.append(row_gains)
        details.append(row_details)
    chart = _base_figure()
    chart.add_trace(go.Heatmap(
        x=list(range(len(headroom_shares))), y=list(range(len(cost_factors))), z=gains, customdata=details,
        texttemplate="%{z:+.1f} pts", textfont=dict(family=MONO, color=INK, size=13),
        colorscale=[[0, WASH], [1, "#88aeca"]], zmin=0, zmax=max(max(map(max, gains)), 0.1), showscale=False,
        xgap=3, ygap=3,
        hovertemplate=("Alignment %{customdata[0]:.1f} (%{z:+.1f} pts)<br>Spend %{customdata[1]:$,.0f}"
                       "<br>%{customdata[2]:,} placements · %{customdata[3]:,} new sites"
                       "<br>%{customdata[4]:,} placements use historical headroom<extra></extra>"),
    ))
    chart.add_shape(type="rect", x0=1.51, x1=2.49, y0=0.51, y1=1.49, line=dict(color=INK, width=2))
    style_figure(chart, 285).update_xaxes(
        title="Historical headroom assumed usable", tickvals=[0, 1, 2], ticktext=["0%", "50%", "100%"], showgrid=False,
    ).update_yaxes(
        title="Cost multiplier", tickvals=[0, 1, 2], ticktext=["0.75×", "Entered costs", "1.5×"], showgrid=False,
    )
    return chart


def _fmt_share(value: float, math: bool = False) -> str:
    return f"{100 * value:.2f}" + ("\\%" if math else "%")


def _num(value: float, decimals: int = 0) -> str:
    """A number for use inside MathJax: braces keep the thousands comma tight."""
    return f"{value:,.{decimals}f}".replace(",", "{,}")


@callback(
    Output("methods-example", "children"),
    Input("cause", "value"), Input("years", "value"), Input("snapshot-token", "data"),
)
def render_methods_example(cause_code: str, years: list[int], token: str):
    start, end = int(years[0]), int(years[1])
    _, selected = _scope(token, cause_code, start, end)
    cause_name = DISEASE_PATTERNS[cause_code][0]
    n, total = len(selected), selected["trial_sites"].sum()
    p_share, b_share = selected["trial_share"].to_numpy(), selected["burden_share"].to_numpy()
    tvd = 0.5 * np.abs(p_share - b_share).sum()
    theil = theil_index(p_share, b_share)
    under = selected.loc[selected["equity_ratio"].fillna(0) < 0.8, "burden_share"].sum()
    selected = selected.assign(parity=sites_to_parity(selected["trial_sites"], selected["burden_share"]))
    top = selected.sort_values("burden_share", ascending=False).head(6)
    rows = "\n".join(
        f"| {row.country_iso3} | {row.trial_sites:,.0f} | {_fmt_share(row.trial_share)} | {_fmt_share(row.burden_share)} "
        f"| {row.equity_ratio:.2f} | {row.parity:,.1f} |"
        for row in top.itertuples()
    )
    lead = top.iloc[0]

    text = [f"""
**Scope.** {cause_name}, {_years_label(start, end)}. The cohort has $N = {n}$ countries with measured burden and
$S = {_num(total)}$ study–country placements. Burden uses WHO estimate year(s) {selected['burden_years'].iloc[0]}.

**Largest burden countries.**

| Country | $s_c$ | $p_c$ | $b_c$ | $\\text{{ER}}_c$ | $x_c$ (parity need) |
| --- | ---: | ---: | ---: | ---: | ---: |
{rows}

For {lead.country_iso3}: $\\text{{ER}} = {lead.trial_share:.4f} / {lead.burden_share:.4f} = {lead.equity_ratio:.2f}$, and
$x = \\max\\big(({lead.burden_share:.4f} \\times {_num(total)} - {_num(lead.trial_sites)}) / (1 - {lead.burden_share:.4f}),\\, 0\\big) = {_num(lead.parity, 1)}$
additional placements for {lead.country_iso3} alone.

**Distribution measures.**

$$\\tfrac{{1}}{{2}}\\sum_c |p_c - b_c| = {tvd:.4f} \\quad\\Rightarrow\\quad A = 100\\,(1 - {tvd:.4f}) = {100 * (1 - tvd):.1f}$$

$$T = \\sum_c p_c \\ln(p_c / b_c) = {theil:.4f}, \\qquad U = {_fmt_share(under, math=True)} \\text{{ of burden in countries with ER}} < 0.8$$
"""]

    forecast = _activity_forecast(token, cause_code)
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

    portfolio, capacity, headroom, hubs, scale = _plan_inputs(
        token, cause_code, start, end, PLANNER.get("reference_country", "USA"), 0.5, True)
    with_room = int((capacity["headroom"] > 0).sum()) if len(capacity) else 0
    basis = hubs["capacity_basis"].str.split(" ").str[0].value_counts()
    uncosted = int(scale["cost_scale"].isna().sum())
    text.append(f"""
**Planner inputs** (median assumed new-site throughput, {PLANNER.get('reference_country', 'USA')} prices).
{len(capacity):,} named facilities have listed {cause_name} studies up to {end}; {with_room:,} are active below their historical activity ceiling,
totalling {int(headroom.sum()):,} placements of activity headroom ($\\sum_f H_f$). The new-site proxy is measured at country level for {int(basis.get('Country', 0))}
countries, income-group level for {int(basis.get('Income', 0))} and global level for {int(basis.get('All', 0))}.
{uncosted} cohort countries lack an ICP price level and cannot receive placements.
""")
    return display_math("\n".join(text))


if __name__ == "__main__":
    port = int(os.getenv("PORT", "8050"))
    app.run(host="0.0.0.0", port=port, debug=os.getenv("DASH_DEBUG", "0") == "1")
