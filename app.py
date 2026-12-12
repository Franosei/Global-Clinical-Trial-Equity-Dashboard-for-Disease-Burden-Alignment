"""Global Clinical Trial Equity Intelligence dashboard.

Run locally with ``python app.py``. The application reads atomic parquet
snapshots produced by the Python pipeline and can refresh one disease directly
from ClinicalTrials.gov.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import replace
from datetime import datetime, timezone
from decimal import Decimal
from functools import lru_cache
import os
from pathlib import Path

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
from py.approved_allocation import allocate_protocol, read_approved_plans, usd_cents
from py.cms_research_payments import PATH as PAYMENT_PATH, read_snapshot as read_payment_snapshot
from py.enrolment import read_snapshot as read_enrolment, snapshot_path as enrolment_path
from py.enrolment_model import analyse as analyse_enrolment
from py.enrolment_taxonomy import UNAVAILABLE, UNSPECIFIED, classifications, taxonomy, taxonomy_stamp
from py.forecasting import MODELS, project_activity, registry_predictors
from py.global_health_sources import DISEASE_GROUPS, DISEASE_PATTERNS
from py.indices import scope_for_years
from py.live import read_status, refresh
from py.methods import display_math, sections as methods_sections
from py.protocol_costs import (
    EVIDENCE_KINDS,
    UNITS,
    comparable_site_rates,
    estimate_rate,
    load_protocol_costs,
    scheduled_visit_scenario,
)
from py.trial_evidence import (
    DIMENSIONS, STOPPED, comparable_demographics, evidence_snapshot, reconciled_review_sites, reviewed_evidence,
    site_attainment,
)
from py.trial_planning import TrialAssumptions, allocate_trial, listed_site_counts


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


def figure_block(number: int | None, title: str | html.Span, caption: str, graph_id: str) -> html.Figure:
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
    Output("forecast-validation", "figure"), Output("forecast-disease-title", "children"),
    Input("cause", "value"), Input("snapshot-token", "data"),
)
def render_forecast(cause_code, token):
    forecast = _activity_forecast(token, cause_code)
    projection, validation = _base_figure(), _base_figure()
    title = f"Trial activity forecast for {DISEASE_PATTERNS[cause_code][0]}"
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
            html.Th(str(row.year), scope="row"), html.Td(f"{row.estimate:,.0f}"), html.Td(interval),
        ]))
    readout = [
        html.Div(f"{end['estimate']:,.0f}", className="readout-big"),
        html.P(f"study-country placements in {int(end['year'])}"),
        html.Table([
            html.Thead(html.Tr([html.Th(label, scope="col") for label in ("Year", "Forecast", "80% range")])),
            html.Tbody(rows),
        ], className="protocol-cost-table"),
        html.P(f"Through {last_year} the chart shows registered activity. Enter recruitment assumptions in Plan a trial.",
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


def _money(value: float) -> str:
    if not np.isfinite(value):
        return "Not available"
    if abs(value) >= 1e6:
        return f"US${value / 1e6:,.2f}M"
    return f"US${value:,.0f}"


TRIAL_FIELDS = (
    ("Enrolment target", "trial-target", 300, 1, 1, "Participants for this trial"),
    ("Recruitment window (months)", "trial-months", 12, 1, 1, "Time each site is assumed to recruit"),
    ("Participants per site per month", "trial-rate", 1, 0, 0.1, "Use a rate from comparable trials or site feasibility"),
    ("Site budget (US$)", "trial-budget", 2_500_000, 0, 1000, "Amount available for site costs"),
    ("Start-up cost per site (US$)", "trial-startup", PLANNER.get("study_startup_cost", 25_000), 0, 1000,
     "One-time cost for each site"),
    ("Cost per enrolled participant (US$)", "trial-participant-cost", 5_000, 0, 100,
     "Direct site costs across the participant’s time in the study"),
)


def trial_plan_content() -> list:
    return [
        html.H1(id="trial-plan-title", className="headline trial-plan-title"),
        html.P("Start with these illustrative inputs or enter your own assumptions for the selected disease. "
               "Reserve central trial costs separately. Costs entered here apply to all countries.",
               className="chapter-intro"),
        html.Div([
            html.Div([
                html.Label(label, htmlFor=input_id),
                dcc.Input(id=input_id, type="number", min=minimum, step=step, value=value,
                          debounce=True, className="money-input", persistence_type="session"),
                html.Small(note),
            ], className="planner-field")
            for label, input_id, value, minimum, step, note in TRIAL_FIELDS
        ], className="planner-controls trial-controls"),
        dcc.Loading(html.Div(id="trial-plan-result"), type="dot", color=VERMILION),
    ]


@callback([Output(input_id, "persistence") for _, input_id, *_ in TRIAL_FIELDS], Input("cause", "value"))
def trial_assumption_scope(cause_code):
    return [cause_code] * len(TRIAL_FIELDS)


@lru_cache(maxsize=1)
def _protocol_cost_studies():
    return load_protocol_costs()


def protocol_cost_panel() -> html.Section:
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
                dcc.Dropdown(id="protocol-cost-country", options=[], clearable=False),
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
    if not options:
        return [], None, coverage
    value = current if any(option["value"] == current for option in options) else options[0]["value"]
    return options, value, coverage


@callback(
    Output("protocol-cost-country", "options"), Output("protocol-cost-country", "value"),
    Input("protocol-cost-study", "value"), State("protocol-cost-country", "value"),
)
def select_cost_country(nct_id, current):
    countries = {line.country for study in _protocol_cost_studies() if study.nct_id == nct_id for line in study.costs}
    if nct_id in payment_evidence()["studies"]:
        countries.add("USA")
    names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
    options = [{"label": names.get(iso3, iso3), "value": iso3} for iso3 in sorted(countries)]
    return options, current if current in countries else next(iter(sorted(countries)), None)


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


CAUSAL_QUESTIONS = {
    "trial": {
        "label": "Initial site count → trial enrolment",
        "exposure": "Initial site plan",
        "mediator": "Early recruitment",
        "later": "Later site additions",
        "outcome": "Trial target by deadline",
        "time_zero": "Compare pre-specified site-count strategies at the point the initial plan is set.",
        "confounders": "Initial target, protocol burden, disease subtype, phase, sponsor resources and local patient access.",
        "gap": "Dated initial site commitments, original recruitment deadlines and comparable outcomes are required.",
    },
    "site": {
        "label": "Early activation → site enrolment",
        "exposure": "Early activation strategy",
        "mediator": "Time open to recruit",
        "later": "Later recruitment support",
        "outcome": "Site target by deadline",
        "time_zero": "Compare planned activation schedules from the same site authorisation date and follow-up horizon.",
        "confounders": "Site staffing and funding, eligibility, competing studies, the site target and the eligible patient pool.",
        "gap": "Site-level activation plans, local quotas and dated counts are required, including sites with zero enrolment.",
    },
    "representation": {
        "label": "Travel support → participant representation",
        "exposure": "Travel support offered",
        "mediator": "Invitation uptake",
        "later": "Later outreach changes",
        "outcome": "Enrolment by group",
        "time_zero": "Compare travel assistance with usual arrangements when eligible patients are invited.",
        "confounders": "Travel distance, transport access, socioeconomic barriers, eligibility and local patient mix.",
        "gap": "Dated offers, eligible invitee denominators and enrolment by demographic group are required.",
    },
}


def trial_evidence_content() -> list:
    return [
        html.H3(id="trial-evidence-title", className="headline trial-plan-title"),
        html.P(id="trial-evidence-summary", className="chapter-intro", role="status"),
        html.Div(id="trial-evidence-coverage"),
        html.Div([
            figure_block(None, "Recruitment status", "Registry status for the selected disease and start years.",
                         "trial-evidence-status"),
            html.Div([
                html.Div([
                    html.Label("Demographic measure", htmlFor="trial-evidence-dimension"),
                    dcc.Dropdown(id="trial-evidence-dimension", value="sex", clearable=False,
                                 options=[{"label": label, "value": key} for key, label in DIMENSIONS.items()]),
                ], className="instrument"),
                figure_block(None, "Who participated", "Participant counts from compatible reported baseline categories.",
                             "trial-evidence-demographics"),
                html.P(id="trial-evidence-demographic-note", className="chapter-note"),
            ]),
        ], className="spread spread-1-1"),
        html.Div([
            figure_block(None, "Where participants enrolled", "Top countries by reconciled registry results.",
                         "trial-evidence-geography"),
            html.Section([
                html.Div(html.H3("Study and site evidence"), className="fig-head"),
                html.Label("Study", htmlFor="trial-evidence-study"),
                dcc.Dropdown(id="trial-evidence-study", placeholder="Search by NCT ID", clearable=True),
                dcc.Loading(html.Div(id="trial-evidence-detail", className="narrative"), type="dot", color=VERMILION),
            ], className="aside"),
        ], className="spread spread-1-1"),
        html.Section([
            html.Div(html.H3("Causal questions for this disease"), className="fig-head"),
            html.Div([
                html.Label("Planning decision", htmlFor="trial-evidence-question"),
                dcc.Dropdown(id="trial-evidence-question", value="trial", clearable=False,
                             options=[{"label": q["label"], "value": key} for key, q in CAUSAL_QUESTIONS.items()]),
            ], className="instrument"),
            html.Div([
                figure_block(None, "Directed acyclic graph", "Arrows show assumptions about how decisions affect recruitment.",
                             "trial-evidence-dag"),
                html.Div(id="trial-evidence-causal", className="narrative"),
            ], className="spread spread-2-1"),
        ], className="table-block"),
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
        dcc.Tabs(id="workspace-tabs", value="planner", className="chapters", parent_className="chapters-parent", mobile_breakpoint=0, children=[
            chapter("Plan a trial", "planner", trial_plan_content()),
            chapter("Trial evidence", "trial-evidence", trial_evidence_content()),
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
                    figure_block(None, html.Span(id="forecast-disease-title"),
                                 "Annual interventional study-country placements. The shaded band shows the 80% target range.",
                                 "forecast-chart"),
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
                    figure_block(7, "Equity ratio before and after", "The twenty highest-burden countries. Grey: today. Blue: after the scenario. The dotted line is parity.", "scenario-comparison"),
                ], className="spread spread-1-1"),
            ]),
            chapter("Enrolment", "enrolment", enrolment_tab_content()),
            chapter("Methods", "methods", [methods_tab_content()]),
            chapter("Data & sources", "quality", [
                html.Div([
                    html.Section([html.Div("Coverage", className="aside-title"), html.Div(id="quality-summary", className="quality-grid")], className="aside"),
                    html.Section([html.Div("Provenance", className="aside-title"), html.Div(id="provenance", className="provenance")], className="aside"),
                ], className="spread spread-1-1"),
                evidence_roadmap_content(),
                html.Details([html.Summary("Published study costs and payments"), protocol_cost_panel()], className="aside"),
                html.Details([html.Summary("Allocation with approved inputs"), approved_allocation_panel()], className="aside"),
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


@lru_cache(maxsize=48)
def _trial_site_counts(token: str, cause_code: str, start: int, end: int) -> pd.Series:
    return listed_site_counts(_facilities(token), cause_code, start, end)


@callback(
    Output("trial-plan-title", "children"), Output("trial-plan-result", "children"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("trial-target", "value"), Input("trial-months", "value"), Input("trial-rate", "value"),
    Input("trial-budget", "value"), Input("trial-startup", "value"), Input("trial-participant-cost", "value"),
    Input("snapshot-token", "data"),
)
def render_trial_plan(tab, cause_code, years, target, months, rate, budget, startup, participant_cost, token):
    if tab != "planner":
        return no_update, no_update
    title = f"Plan a trial for {DISEASE_PATTERNS[cause_code][0]}"
    if any(value is None for value in (target, months, rate, budget, startup, participant_cost)):
        return title, html.P("Complete the planning assumptions to calculate the country plan.", role="status")
    try:
        if int(target) != target or int(months) != months or min(target, months) < 1 or rate < 0:
            raise ValueError("Use positive whole numbers for participants and months, and a non-negative recruitment rate.")
        assumptions = TrialAssumptions(int(target), int(months), Decimal(str(rate)),
                                       usd_cents(budget), usd_cents(startup), usd_cents(participant_cost))
        start, end = sorted(years)
        _, baseline = _scope(token, cause_code, start, end)
        sites = _trial_site_counts(token, cause_code, start, end)
    except (ValueError, RuntimeError) as exc:
        return title, html.P(str(exc), role="status")
    plan = allocate_trial(baseline, sites, assumptions)
    selected = plan[plan["participants"] > 0].copy()
    names = _resources(token).set_index("country_iso3")["country_name"].reindex(plan["country_iso3"])
    names = names.fillna(names.index.to_series())
    participants = int(selected["participants"].sum())
    spend = int(selected["cost_cents"].sum())
    listed = int(plan["listed_sites"].sum())
    active_sites = int(selected["sites"].sum())
    short = assumptions.target - participants
    metric = [
        ("Participants planned", f"{participants:,} / {assumptions.target:,}",
         f"{short:,} below target" if short else "Target reached under these assumptions"),
        ("Sites to assess", f"{active_sites:,}", f"In {len(selected):,} countries"),
        ("Estimated site spend", _money(spend / 100), f"{_money((assumptions.budget - spend) / 100)} of site budget left"),
        ("Assumed capacity per site", f"{assumptions.per_site:,}", f"Over {assumptions.months} recruiting months"),
    ]
    ledger = html.Section([
        html.Div([html.Div(label, className="ledger-label"), html.Div(value, className="ledger-value"),
                  html.Div(detail, className="ledger-detail")], className="ledger-item")
        for label, value, detail in metric
    ], className="ledger ledger-4")

    allocation = _base_figure()
    top = selected.nlargest(12, "participants").iloc[::-1]
    allocation.add_trace(go.Bar(
        x=top["participants"], y=top["country_iso3"].map(names), orientation="h", marker_color=PRUSSIAN,
        customdata=top[["sites", "listed_sites", "cost_cents"]].assign(cost_cents=lambda d: d["cost_cents"] / 100).to_numpy(),
        hovertemplate=("%{y}<br>%{x:,} planned participants<br>%{customdata[0]:,} sites to assess"
                       "<br>%{customdata[1]:,} named facilities in the registry"
                       "<br>Estimated site spend %{customdata[2]:$,.0f}<extra></extra>"),
    ))
    if top.empty:
        allocation.add_annotation(x=0.5, y=0.5, xref="paper", yref="paper", showarrow=False,
                                  text="No placements under these assumptions")
    style_figure(allocation, 330).update_xaxes(title="Planned participants", rangemode="tozero").update_yaxes(
        showgrid=False, automargin=True,
    )

    stress = _base_figure()
    factors = (Decimal("0.75"), Decimal("1"), Decimal("1.25"))
    stress_counts = [
        [replace(assumptions, per_site_month=assumptions.per_site_month * rate_factor,
                 startup=int(round(assumptions.startup * cost_factor)),
                 per_participant=int(round(assumptions.per_participant * cost_factor))).affordable(listed)
         for rate_factor in factors]
        for cost_factor in factors
    ]
    stress.add_trace(go.Heatmap(
        x=[0, 1, 2], y=[0, 1, 2], z=np.array(stress_counts) / assumptions.target, customdata=stress_counts,
        texttemplate="%{customdata:,}", textfont=dict(family=MONO, color=INK, size=13),
        colorscale=[[0, WASH], [1, "#88aeca"]], zmin=0, zmax=1, showscale=False, xgap=3, ygap=3,
        hovertemplate="%{customdata:,} participants affordable (%{z:.0%} of target)<extra></extra>",
    ))
    stress.add_shape(type="rect", x0=0.51, x1=1.49, y0=0.51, y1=1.49, line=dict(color=INK, width=2))
    style_figure(stress, 330).update_xaxes(
        title="Recruitment rate", tickvals=[0, 1, 2], ticktext=["75%", "Entered rate", "125%"],
    ).update_yaxes(
        title="Site costs", tickvals=[0, 1, 2], ticktext=["75%", "Entered costs", "125%"], showgrid=False,
    )
    charts = html.Div([
        html.Figure([
            html.Div(html.H3("Where to assess sites"), className="fig-head"),
            html.Figcaption("Up to 12 countries with the largest planned participant counts."),
            dcc.Graph(figure=allocation, config={"displayModeBar": False}),
        ], className="fig"),
        html.Figure([
            html.Div(html.H3("What if costs rise or recruitment slows?"), className="fig-head"),
            html.Figcaption("Participants affordable under each assumption at the same budget."),
            dcc.Graph(figure=stress, config={"displayModeBar": False}),
        ], className="fig"),
    ], className="spread spread-1-1")
    view = selected.sort_values("participants", ascending=False)
    table = pd.DataFrame({
        "Country": view["country_iso3"].map(names),
        "Planned participants": view["participants"],
        "Sites to assess": view["sites"],
        "Named registry facilities": view["listed_sites"],
        "Disease burden share (%)": view["burden_share"].mul(100).round(2),
        "Historic trial share (%)": view["trial_share"].fillna(0).mul(100).round(2),
        "Estimated site cost (US$)": view["cost_cents"] / 100,
    })
    table_section = html.Section([
        html.H3("Country allocation"),
        dash_table.DataTable(data=table.to_dict("records"), page_size=12, sort_action="native", export_format="csv",
                             columns=[dict(name=label, id=label, type="text" if label == "Country" else "numeric")
                                      for label in table.columns], **TABLE_STYLE),
    ], className="table-block") if participants else None

    gaps = plan[(plan["listed_sites"] == 0) & (plan["gap"] > 0)]
    note = [html.P(
        f"Evidence for {_years_label(start, end)}: {listed:,} distinct named facilities in countries with measured "
        "disease burden. The plan favours countries whose share of historical trial activity falls below their share "
        "of this disease’s burden. Confirm local patient eligibility, site availability, recruitment rates and quotes."
    )]
    if short and assumptions.per_site * listed >= assumptions.target:
        note.append(html.P(
            f"Even at full use of sites, the target would require at least {_money(assumptions.minimum_cost(assumptions.target) / 100)} "
            "in site costs at the entered rates. A more distributed plan may require more sites."
        ))
    elif assumptions.per_site * listed < assumptions.target:
        note.append(html.P("The named-site shortlist and entered recruitment rate and window leave a capacity shortfall."))
    if len(gaps):
        gap_names = ", ".join(gaps["country_iso3"].head(3).map(names))
        note.append(html.P(f"Consider feasibility outreach in {gap_names}. These countries have an equity gap and no "
                           "named registry facility in the selected years."))
    return title, [ledger, charts, table_section, html.Div(note, className="chapter-note")]


def _trial_evidence_scope(cause, years):
    try:
        stamp = enrolment_path(cause).stat().st_mtime_ns
    except (FileNotFoundError, ValueError):
        return [], {}, False
    cohort = _enrolment_source(cause, stamp, taxonomy_stamp())
    earlier, later = sorted(years)
    records = [row for row in cohort["records"] if row["interventional"] and earlier <= row["year"] <= later]
    evidence = evidence_snapshot()
    aligned = cohort["source_timestamp"] == evidence["source_timestamp"]
    return records, evidence["records"] if aligned else {}, aligned


def _evidence_bars(counts, empty, unit):
    figure = _base_figure()
    if counts:
        rows = sorted(counts.items(), key=lambda pair: pair[1])
        figure.add_trace(go.Bar(
            x=[count for _, count in rows], y=[label for label, _ in rows], orientation="h",
            marker_color=PRUSSIAN, hovertemplate=f"%{{y}}<br>%{{x:,}} {unit}<extra></extra>",
        ))
    else:
        figure.add_annotation(x=0.5, y=0.5, xref="paper", yref="paper", text=empty, showarrow=False)
    style_figure(figure, max(255, 100 + 23 * len(counts))).update_xaxes(rangemode="tozero", title=unit.capitalize())
    figure.update_yaxes(showgrid=False, automargin=True)
    return figure


@callback(
    Output("trial-evidence-title", "children"), Output("trial-evidence-summary", "children"),
    Output("trial-evidence-coverage", "children"), Output("trial-evidence-status", "figure"),
    Output("trial-evidence-demographics", "figure"), Output("trial-evidence-demographic-note", "children"),
    Output("trial-evidence-geography", "figure"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("trial-evidence-dimension", "value"), Input("snapshot-poll", "n_intervals"),
)
def render_trial_evidence(tab, cause, years, dimension, _ticks):
    if tab != "trial-evidence":
        return (no_update,) * 7
    rows, evidence, aligned = _trial_evidence_scope(cause, years)
    reviewed = reviewed_evidence()
    names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
    statuses, country_counts, typed_evidence = Counter(), Counter(), []
    actual = posted = country_trials = stop_text = sites = targets = 0
    for row in rows:
        nct_id = row["nct_id"]
        record = evidence.get(nct_id, {})
        statuses[row["status"] or "UNKNOWN"] += 1
        actual += row["actual"] is not None
        posted += bool(row["results_posted"])
        country_trials += bool(row["observed"])
        country_counts.update(row["observed"])
        stop_text += row["status"] in STOPPED and bool(record.get("reason"))
        sites += bool(reconciled_review_sites(reviewed, nct_id, row["actual"]))
        targets += nct_id in reviewed["trials"]
        if record:
            typed_evidence.append(record)
    stopped = sum(statuses[status] for status in STOPPED)
    counts, pooled, measured = comparable_demographics(typed_evidence, dimension)
    ledger = html.Section([
        html.Div([
            html.Div(label, className="ledger-label"),
            html.Div(str(value), className="ledger-value"),
            html.Div(detail, className="ledger-detail"),
        ], className="ledger-item")
        for label, value, detail in (
            ("Actual enrolment", f"{actual:,}", f"of {len(rows):,} studies in scope"),
            ("Stop reasons recorded", f"{stop_text:,}" if aligned else "Unavailable", f"{stopped:,} registered stops"),
            ("Reported country counts", f"{country_trials:,}", f"of {posted:,} studies with posted results"),
            ("Reviewed trial targets", f"{targets:,}", f"{sites:,} studies with reconciled site counts"),
        )
    ], className="ledger ledger-4")
    summary = f"Interventional studies starting in {_years_label(*sorted(years))}."
    if aligned:
        data_version = evidence_snapshot()["source_timestamp"].split("T")[0]
        summary += f" Registry evidence as of {data_version}."
    else:
        summary += " Stop reasons and demographics require an evidence snapshot matched to these registry records."
    if dimension == "age":
        age_summaries = sum(bool(record.get("age_summary")) for record in typed_evidence)
        summary_age = f" {age_summaries:,} trials report a continuous age summary."
    else:
        summary_age = ""
    detail = (f"{pooled:,} of {measured:,} trials reporting this measure share the categories shown. "
              f"Their reported baseline populations total {sum(counts.values()):,} participants.{summary_age}"
              if counts else f"Comparable category counts are unavailable in this selection.{summary_age}")
    status_counts = {key.replace("_", " ").title(): value for key, value in statuses.items()}
    mapped = {names.get(key, key): total for key, total in country_counts.most_common(12)}
    return (DISEASE_PATTERNS[cause][0] + " trial evidence", summary, ledger,
            _evidence_bars(status_counts, "No trials in this selection", "trials"),
            _evidence_bars(counts, "No comparable counts", "participants"), detail,
            _evidence_bars(mapped, "No reconciled country counts", "participants"))


@callback(
    Output("trial-evidence-study", "options"), Output("trial-evidence-study", "value"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("years", "value"),
    Input("snapshot-poll", "n_intervals"), State("trial-evidence-study", "value"),
)
def select_evidence_study(tab, cause, years, _ticks, current):
    if tab != "trial-evidence":
        return no_update, no_update
    cohort, evidence, _ = _trial_evidence_scope(cause, years)
    review = reviewed_evidence()
    candidates = []
    for row in cohort:
        key = row["nct_id"]
        record = evidence.get(key, {})
        priority = (3 if key in review["trials"] else 2 if key in review["sites"] else
                    1 if row["observed"] or record.get("reason") or record.get("demographics") else 0)
        if priority or row["actual"] is not None:
            candidates.append((-priority, -row["year"], key, review["trials"].get(key, {}).get("title")))
    options = [{"label": f"{key} · {title or -year}", "value": key}
               for _, year, key, title in sorted(candidates)]
    return options, (current if any(row["value"] == current for row in options)
                     else options[0]["value"] if options else None)


@callback(
    Output("trial-evidence-detail", "children"),
    Input("trial-evidence-study", "value"), Input("cause", "value"), Input("years", "value"),
    Input("snapshot-poll", "n_intervals"), Input("workspace-tabs", "value"),
)
def render_evidence_study(nct_id, cause, years, _ticks, tab):
    if tab != "trial-evidence":
        return no_update
    cohort, evidence, aligned = _trial_evidence_scope(cause, years)
    row = next((record for record in cohort if record["nct_id"] == nct_id), None)
    if row is None:
        return html.P("Select a study with evidence for this disease and period.")
    records = reviewed_evidence()
    observed, review = evidence.get(nct_id, {}), records["trials"].get(nct_id)
    sites = reconciled_review_sites(records, nct_id, row["actual"])
    registry = f"https://clinicaltrials.gov/study/{nct_id}"
    status = (row["status"] or "Unknown").replace("_", " ").lower()
    count = f"{row['actual']:,}" if row["actual"] is not None else "unavailable"
    detail = [
        html.P([html.A(nct_id, href=registry, target="_blank", rel="noopener"),
                f" · Registry status {status} · Actual enrolment {count}"]),
    ]
    if row["status"] in STOPPED and aligned:
        detail.append(html.P(f"Sponsor-reported reason for stopping. {observed.get('reason') or 'Unavailable.'}"))
    if observed.get("recruitment_details"):
        detail.append(html.Details([
            html.Summary("Reported recruitment details"),
            html.P(observed["recruitment_details"]),
        ]))
    if review:
        detail.append(html.P(
            f"{review['target_basis']} of {review['target']:,}. Published count "
            f"{review['published']:,} ({review['stage'].lower()}). {review['stop']}"
        ))
        if row["actual"] != review["published"]:
            detail.append(html.P("The registered and published counts differ. The figures are shown with their source and population."))
        if review.get("recruiting_until") and review.get("recruiting_from"):
            days = (review["recruiting_until"] - review["recruiting_from"]).days
            rate = review["published"] * 30.4375 / days
            detail.append(html.P(
                f"Reported recruitment from {review['recruiting_from']} to {review['recruiting_until']}. "
                f"About {rate:.1f} participants per calendar month across the trial."
            ))
        detail.append(html.P("Attainment by a recruitment deadline is unverified in the reviewed sources."))
        links = [html.A("Design", href=review["design"]), " · ", html.A("Primary results", href=review["results"])]
        if review.get("country_counts") and sum(review["country_counts"].values()) == review["published"]:
            countries = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
            counts = ", ".join(f"{countries.get(key, key)} {value}" for key, value in review["country_counts"].items())
            detail.append(html.P(f"Randomised population by reported country in the EU results. {counts}."))
            links.extend([" · ", html.A("EU results", href=review["country_source"])])
        detail.append(html.P(links))
        if review.get("site_note"):
            detail.append(html.P(review["site_note"]))
    else:
        detail.append(html.P("No source-checked trial target is available in this selection."))
    if sites:
        table = []
        for label, site in sorted(sites.items(), key=lambda row: -row[1]["count"]):
            entry = {"Site or code": label, "Participants": site["count"], "Deadline outcome": site_attainment(site)}
            if any("target" in candidate for candidate in sites.values()):
                entry.update({"Target": site.get("target"), "Deadline": str(site.get("deadline") or "")})
            table.append(entry)
        detail.append(dash_table.DataTable(
            data=table, columns=[{"name": label, "id": label} for label in table[0]],
            page_size=8, **TABLE_STYLE,
        ))
        detail.append(html.P("The site counts reconcile with the registry total. Coded sites retain their published identifiers."))
    else:
        detail.append(html.P("No reconciled site-level enrolment table is available for this study."))
    if row["observed"]:
        names = _resources(_snapshot_token()).set_index("country_iso3")["country_name"]
        detail.append(html.Details([
            html.Summary("Reconciled registry country counts"),
            html.Ul([html.Li(f"{names.get(country, country)} · {total:,}")
                     for country, total in row["observed"].items()]),
        ]))
    if observed.get("demographics"):
        detail.append(html.Details([
            html.Summary("Reported baseline demographics"),
            *[html.P(f"{DIMENSIONS[dimension]} · " + ", ".join(f"{label} {total:,}" for label, total in counts.items()))
              for dimension, counts in observed["demographics"].items()],
        ]))
    return detail


@callback(
    Output("trial-evidence-dag", "figure"), Output("trial-evidence-causal", "children"),
    Input("workspace-tabs", "value"), Input("cause", "value"), Input("trial-evidence-question", "value"),
)
def render_causal_question(tab, cause, question_key):
    if tab != "trial-evidence":
        return no_update, no_update
    q = CAUSAL_QUESTIONS[question_key]
    nodes = {
        "baseline": (0.24, 0.83, "Baseline confounders", WASH),
        "exposure": (0.23, 0.52, q["exposure"], "#d5e5f5"),
        "mediator": (0.52, 0.52, q["mediator"], WASH),
        "later": (0.52, 0.19, q["later"], WASH),
        "outcome": (0.81, 0.52, q["outcome"], "#f4dbce"),
    }
    figure = _base_figure()
    for parent, child in (("baseline", "exposure"), ("baseline", "outcome"), ("exposure", "mediator"),
                          ("mediator", "outcome"), ("mediator", "later"), ("later", "outcome")):
        x0, y0, _, _ = nodes[parent]
        x1, y1, _, _ = nodes[child]
        figure.add_annotation(
            x=x1, y=y1, ax=x0, ay=y0, xref="x", yref="y", axref="x", ayref="y",
            text="", arrowhead=2, arrowwidth=1.5, arrowsize=1.2, arrowcolor=INK2,
            standoff=23 if y0 != y1 else 42, startstandoff=24 if y0 != y1 else 42,
        )
    for x, y, label, color in nodes.values():
        words = label.split()
        wrapped = label if len(words) < 3 else " ".join(words[:2]) + "<br>" + " ".join(words[2:])
        figure.add_annotation(
            x=x, y=y, text=wrapped, showarrow=False, bgcolor=color, bordercolor=RULE, borderpad=7,
            font=dict(size=11, color=INK), align="center",
        )
    style_figure(figure, 310).update_xaxes(range=[0, 1], visible=False, fixedrange=True)
    figure.update_yaxes(range=[0, 1], visible=False, fixedrange=True)
    return figure, [
        html.H4(f"Causal effect unavailable for {DISEASE_PATTERNS[cause][0]}"),
        html.P(q["time_zero"]),
        html.P([html.B("Measure before the decision. "), q["confounders"]]),
        html.P("Early recruitment and later changes can be consequences of the initial decision. "
               "Keep their timing visible when estimating the total effect."),
        html.P(q["gap"]),
        html.P("Comparability and overlap between strategies cannot be assessed with the available records."),
        html.A("Target trial design", href="https://www.bmj.com/content/378/bmj-2022-071108"),
    ]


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

    sites = _trial_site_counts(token, cause_code, start, end)
    in_cohort = sites.reindex(selected["country_iso3"], fill_value=0)
    text.append(f"**Trial planning evidence.** {int(in_cohort.sum()):,} distinct named {cause_name} facilities across "
                f"{int((in_cohort > 0).sum()):,} countries with measured burden for {_years_label(start, end)}.")
    return display_math("\n".join(text))


if __name__ == "__main__":
    port = int(os.getenv("PORT", "8050"))
    app.run(host="0.0.0.0", port=port, debug=os.getenv("DASH_DEBUG", "0") == "1")
