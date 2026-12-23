"""Reusable metric cards for the GenomeLab dashboard."""

from dataclasses import dataclass
from html import escape
from numbers import Integral, Real
import math

import streamlit as st

from dashboard.theme import COLORS, FONT_FAMILY


# ============================================================
# METRIC COLOR PALETTE
# ============================================================

METRIC_COLORS = {
    "lavender": {
        "background": "#E8DFEA",
        "border": "#D8CBDF",
        "icon": "#806C91",
    },

    "pink": {
        "background": "#EEDFE5",
        "border": "#E1CDD7",
        "icon": "#A47891",
    },

    "blue": {
        "background": "#E4EAF0",
        "border": "#D2DCE7",
        "icon": "#708BA5",
    },

    "green": {
        "background": "#E2EBE5",
        "border": "#CFDFD4",
        "icon": "#708F7C",
    },

    "peach": {
        "background": "#F0E6DB",
        "border": "#E5D6C5",
        "icon": "#B08C69",
    },

    "neutral": {
        "background": "#EBE8EC",
        "border": "#DDD8E0",
        "icon": "#817786",
    },
}


# ============================================================
# STATUS COLORS
# ============================================================

STATUS_COLORS = {
    "success": COLORS["success"],
    "warning": COLORS["warning"],
    "error": COLORS["error"],
    "neutral": COLORS["muted"],
}


# ============================================================
# METRIC DATA MODEL
# ============================================================

@dataclass
class MetricItem:
    """Configuration for a single metric card."""

    label: str
    value: int | float | str | None

    description: str = ""
    icon: str = "analytics"

    color: str = "lavender"
    unit: str = ""

    precision: int = 2

    status: str | None = None
    status_text: str = ""


# ============================================================
# METRIC STYLESHEET
# ============================================================

METRIC_CSS = f"""
<style>

.genome-metric-card {{
    display: flex;
    flex-direction: column;
    justify-content: space-between;

    min-height: 144px;
    height: 100%;

    padding: 16px 18px;

    box-sizing: border-box;

    border: 1px solid var(--metric-border);
    border-radius: 12px;

    background-color: var(--metric-background);

    font-family: {FONT_FAMILY};

    box-shadow: 0 2px 6px rgba(73, 62, 80, 0.035);

    transition:
        box-shadow 0.2s ease,
        border-color 0.2s ease;
}}

.genome-metric-card:hover {{
    box-shadow: 0 4px 12px rgba(73, 62, 80, 0.08);
}}

.genome-metric-header {{
    display: flex;

    align-items: center;
    justify-content: space-between;

    gap: 8px;

    margin-bottom: 8px;
}}

.genome-metric-label {{
    font-size: 10px;
    font-weight: 600;

    letter-spacing: 0.7px;
    text-transform: uppercase;

    line-height: 1.4;

    color: {COLORS["muted"]};

    overflow-wrap: anywhere;
}}

.genome-metric-icon-box {{
    display: flex;

    align-items: center;
    justify-content: center;

    width: 34px;
    height: 34px;
    min-width: 34px;

    border-radius: 9px;

    background-color: rgba(255, 255, 255, 0.40);
}}

.genome-metric-icon {{
    font-family: "Material Symbols Rounded" !important;

    font-size: 21px;
    font-weight: 400;
    font-style: normal;

    line-height: 1;
    letter-spacing: normal;

    text-transform: none;
    white-space: nowrap;

    font-feature-settings: "liga";

    color: var(--metric-icon);
}}

.genome-metric-value-row {{
    display: flex;

    align-items: baseline;
    flex-wrap: wrap;

    gap: 6px;
}}

.genome-metric-value {{
    font-size: clamp(23px, 2.2vw, 32px);
    font-weight: 600;

    line-height: 1.2;
    letter-spacing: -0.8px;

    font-variant-numeric: tabular-nums;

    color: {COLORS["dark"]};

    overflow-wrap: anywhere;
    min-width: 0;
}}

.genome-metric-unit {{
    font-size: 12px;
    font-weight: 500;

    color: {COLORS["muted"]};
}}

.genome-metric-description {{
    margin-top: 8px;

    font-size: 11px;
    font-weight: 400;

    line-height: 1.5;

    color: {COLORS["muted"]};

    overflow-wrap: anywhere;
}}

.genome-metric-status {{
    display: flex;

    align-items: center;

    gap: 5px;

    margin-top: 8px;

    font-size: 10px;
    font-weight: 500;

    color: var(--metric-status);
}}

.genome-metric-status-dot {{
    width: 6px;
    height: 6px;

    flex-shrink: 0;

    border-radius: 50%;

    background-color: var(--metric-status);
}}

@media (max-width: 768px) {{

    .genome-metric-card {{
        min-height: 130px;
        padding: 12px 14px;
    }}

    .genome-metric-value {{
        font-size: 25px;
    }}

}}

</style>
"""


# ============================================================
# STYLE INITIALIZATION
# ============================================================

def apply_metric_styles() -> None:
    """Apply the metric card stylesheet."""

    st.html(METRIC_CSS)


# ============================================================
# VALUE FORMATTING
# ============================================================

def format_metric_value(
    value: int | float | str | None,
    precision: int = 2,
) -> str:
    """Format a metric value for display."""

    if precision < 0:
        raise ValueError(
            "Precision must be non-negative."
        )

    if value is None:
        return "N/A"

    if isinstance(value, bool):
        return str(value)

    if isinstance(value, Integral):
        return f"{value:,}"

    if isinstance(value, Real):

        if not math.isfinite(value):
            return "N/A"

        return f"{value:,.{precision}f}"

    return str(value)


# ============================================================
# COLOR VALIDATION
# ============================================================

def get_metric_colors(color: str) -> dict:
    """Return the selected metric color configuration."""

    return METRIC_COLORS.get(
        color.strip().lower(),
        METRIC_COLORS["lavender"],
    )


def get_status_color(status: str | None) -> str:
    """Return the color associated with a metric status."""

    if status is None:
        return STATUS_COLORS["neutral"]

    return STATUS_COLORS.get(
        status.strip().lower(),
        STATUS_COLORS["neutral"],
    )


# ============================================================
# METRIC HTML GENERATION
# ============================================================

def build_metric_html(item: MetricItem) -> str:
    """Build the HTML representation of a metric card."""

    colors = get_metric_colors(item.color)

    status_color = get_status_color(item.status)

    formatted_value = format_metric_value(
        item.value,
        item.precision,
    )

    unit_html = ""

    if item.unit:
        unit_html = f"""
        <span class="genome-metric-unit">
            {escape(item.unit)}
        </span>
        """

    description_html = ""

    if item.description:
        description_html = f"""
        <div class="genome-metric-description">
            {escape(item.description)}
        </div>
        """

    status_html = ""

    if item.status_text:
        status_html = f"""
        <div class="genome-metric-status">

            <span class="genome-metric-status-dot">
            </span>

            <span>
                {escape(item.status_text)}
            </span>

        </div>
        """

    return f"""
    <div
        class="genome-metric-card"
        style="
            --metric-background: {colors['background']};
            --metric-border: {colors['border']};
            --metric-icon: {colors['icon']};
            --metric-status: {status_color};
        "
    >

        <div class="genome-metric-header">

            <div class="genome-metric-label">
                {escape(item.label)}
            </div>

            <div class="genome-metric-icon-box">

                <span
                    class="genome-metric-icon"
                    aria-hidden="true"
                >
                    {escape(item.icon)}
                </span>

            </div>

        </div>

        <div class="genome-metric-value-row">

            <div class="genome-metric-value">
                {escape(formatted_value)}
            </div>

            {unit_html}

        </div>

        {description_html}

        {status_html}

    </div>
    """


# ============================================================
# SINGLE METRIC CARD
# ============================================================

def render_metric(
    item: MetricItem,
    apply_styles: bool = True,
) -> None:
    """Render a single metric card."""

    if apply_styles:
        apply_metric_styles()

    st.html(
        build_metric_html(item)
    )


# ============================================================
# METRIC GRID
# ============================================================

def render_metric_grid(
    items: list[MetricItem],
    columns: int = 4,
) -> None:
    """Render metric cards in a responsive column grid."""

    if columns < 1:
        raise ValueError(
            "The number of columns must be at least 1."
        )

    if not items:
        return

    apply_metric_styles()

    for start in range(0, len(items), columns):

        row_items = items[
            start:start + columns
        ]

        row_columns = st.columns(
            columns,
            gap="small",
        )

        for column, item in zip(
            row_columns,
            row_items,
        ):

            with column:

                render_metric(
                    item,
                    apply_styles=False,
                )