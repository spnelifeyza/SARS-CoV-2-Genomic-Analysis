"""Reusable interactive charts for the GenomeLab dashboard."""

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from dashboard.theme import (
    COLORS,
    VARIANT_COLORS,
    MUTATION_COLORS,
    CHART_COLORS,
    style_plotly,
)


# ============================================================
# CHART CONFIGURATION
# ============================================================

DEFAULT_CHART_HEIGHT = 420

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

MUTATION_ORDER = [
    "substitution",
    "insertion",
    "deletion",
]

CHART_CONFIG = {
    "displaylogo": False,
    "displayModeBar": "hover",
    "responsive": True,
    "scrollZoom": False,

    "modeBarButtonsToRemove": [
        "lasso2d",
        "select2d",
    ],

    "toImageButtonOptions": {
        "format": "png",
        "filename": "genomelab_chart",
        "scale": 3,
    },
}


# ============================================================
# HEATMAP COLOR SCALES
# ============================================================

HEATMAP_SCALES = {
    "lavender": [
        [0.00, "#FAF7F8"],
        [0.25, "#E8DFEA"],
        [0.50, "#C4B0D1"],
        [0.75, "#96849F"],
        [1.00, "#55465E"],
    ],

    "pink": [
        [0.00, "#FAF7F8"],
        [0.25, "#F0DFE7"],
        [0.50, "#D8AEC2"],
        [0.75, "#B47F9C"],
        [1.00, "#80516E"],
    ],

    "blue": [
        [0.00, "#F5F7FA"],
        [0.25, "#E4EAF0"],
        [0.50, "#B4C7D9"],
        [0.75, "#7796B3"],
        [1.00, "#405F7D"],
    ],

    "green": [
        [0.00, "#F5F8F6"],
        [0.25, "#E2EBE5"],
        [0.50, "#B3CCBC"],
        [0.75, "#779B86"],
        [1.00, "#416B54"],
    ],
}


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class ChartError(Exception):
    """Raised when a chart cannot be created."""


# ============================================================
# DATA VALIDATION
# ============================================================

def validate_dataframe(
    data: pd.DataFrame,
    required_columns: list[str] | None = None,
) -> None:
    """Validate a DataFrame before chart creation."""

    if not isinstance(data, pd.DataFrame):
        raise ChartError(
            "Chart data must be a pandas DataFrame."
        )

    if data.empty:
        raise ChartError(
            "No data is available for this chart."
        )

    if required_columns:

        missing = [
            column
            for column in required_columns
            if column not in data.columns
        ]

        if missing:
            raise ChartError(
                "Missing chart columns: "
                + ", ".join(missing)
            )


def prepare_numeric_data(
    data: pd.DataFrame,
    columns: list[str],
) -> pd.DataFrame:
    """Convert selected columns to finite numeric values."""

    validate_dataframe(data, columns)

    result = data.copy()

    for column in columns:

        result[column] = pd.to_numeric(
            result[column],
            errors="coerce",
        )

        result[column] = result[column].replace(
            [np.inf, -np.inf],
            np.nan,
        )

    result = result.dropna(subset=columns)

    if result.empty:
        raise ChartError(
            "No valid numeric data is available."
        )

    return result


# ============================================================
# CATEGORY NORMALIZATION
# ============================================================

def normalize_variant(value) -> str:
    """Normalize variant labels for consistent chart colors."""

    label = str(value).strip()

    if label.lower() in {
        "reference",
        "wuhan",
        "wuhan-hu-1",
        "nc_045512.2",
    }:
        return "Reference"

    return label.capitalize()


def normalize_mutation_type(value) -> str:
    """Normalize nucleotide mutation type labels."""

    return str(value).strip().lower()


# ============================================================
# COLOR HELPERS
# ============================================================

def get_variant_color(variant: str) -> str:
    """Return the configured color for a variant."""

    return VARIANT_COLORS.get(
        normalize_variant(variant),
        COLORS["muted"],
    )


def get_mutation_color(mutation_type: str) -> str:
    """Return the configured color for a mutation type."""

    return MUTATION_COLORS.get(
        normalize_mutation_type(mutation_type),
        COLORS["muted"],
    )


def prepare_color_data(
    data: pd.DataFrame,
    color: str | None,
    color_mode: str,
) -> tuple[pd.DataFrame, dict, dict]:
    """Prepare category labels and discrete color mappings."""

    result = data.copy()

    color_map = {}
    category_orders = {}

    if color is None:
        return result, color_map, category_orders

    validate_dataframe(result, [color])

    if color_mode == "variant":

        result[color] = result[color].map(
            normalize_variant,
        )

        color_map = VARIANT_COLORS

        category_orders[color] = VARIANT_ORDER

    elif color_mode == "mutation":

        result[color] = result[color].map(
            normalize_mutation_type,
        )

        color_map = MUTATION_COLORS

        category_orders[color] = MUTATION_ORDER

    elif color_mode != "default":

        raise ChartError(
            f"Unknown color mode: {color_mode}"
        )

    return result, color_map, category_orders


# ============================================================
# COMMON FIGURE STYLING
# ============================================================

def finalize_chart(
    fig: go.Figure,
    title: str = "",
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str | None = None,
    show_legend: bool = True,
) -> go.Figure:
    """Apply common styling to an interactive figure."""

    fig = style_plotly(
        fig,
        height=height,
    )

    fig.update_layout(
        title={
            "text": title,
            "x": 0.02,
            "xanchor": "left",
        },

        showlegend=show_legend,

        hovermode="closest",

        legend={
            "title_text": "",
            "orientation": "h",
            "yanchor": "top",
            "y": -0.18,
            "xanchor": "center",
            "x": 0.5,
        },

        margin={
            "l": 45,
            "r": 25,
            "t": 60 if title else 25,
            "b": 90 if show_legend else 45,
        },
    )

    if x_title is not None:
        fig.update_xaxes(title_text=x_title)

    if y_title is not None:
        fig.update_yaxes(title_text=y_title)

    return fig


# ============================================================
# BAR CHART
# ============================================================

def create_bar_chart(
    data: pd.DataFrame,
    x: str,
    y: str,
    title: str = "",
    color: str | None = None,
    color_mode: str = "default",
    horizontal: bool = False,
    show_values: bool = True,
    barmode: str = "group",
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str | None = None,
    show_legend: bool | None = None,
    hover_data: list[str] | None = None,
) -> go.Figure:
    """Create a vertical or horizontal bar chart."""

    validate_dataframe(data, [x, y])

    result = prepare_numeric_data(
        data,
        [y],
    )

    result, color_map, category_orders = (
        prepare_color_data(
            result,
            color,
            color_mode,
        )
    )

    if show_legend is None:
        show_legend = (
            color is not None and color != x
        )

    fig = px.bar(
        result,

        x=y if horizontal else x,
        y=x if horizontal else y,

        color=color,

        orientation="h" if horizontal else "v",

        text=y if show_values else None,

        barmode=barmode,

        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,

        category_orders=category_orders,

        hover_data=hover_data,
    )

    fig.update_traces(
        marker_line_width=0,
        textposition="auto",
        cliponaxis=False,
    )

    if horizontal:
        fig.update_yaxes(autorange="reversed")

    fig.update_layout(
        bargap=0.25,
        bargroupgap=0.10,
    )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=show_legend,
    )


# ============================================================
# PIE AND DONUT CHART
# ============================================================

def create_donut_chart(
    data: pd.DataFrame,
    names: str,
    values: str,
    title: str = "",
    color_mode: str = "default",
    hole: float = 0.55,
    height: int = DEFAULT_CHART_HEIGHT,
    show_total: bool = True,
    show_legend: bool = True,
) -> go.Figure:
    """Create a pie or donut chart."""

    validate_dataframe(
        data,
        [names, values],
    )

    if not 0 <= hole < 1:
        raise ChartError(
            "Hole size must be between 0 and 1."
        )

    result = prepare_numeric_data(
        data,
        [values],
    )

    if (result[values] < 0).any():
        raise ChartError(
            "Donut chart values cannot be negative."
        )

    result, color_map, _ = prepare_color_data(
        result,
        names,
        color_mode,
    )

    result = (
        result.groupby(
            names,
            as_index=False,
            sort=False,
        )[values]
        .sum()
    )

    total = result[values].sum()

    if total <= 0:
        raise ChartError(
            "Donut chart requires a positive total."
        )

    fig = px.pie(
        result,
        names=names,
        values=values,
        color=names,
        hole=hole,
        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,
    )

    fig.update_traces(
        textinfo="percent",
        textposition="inside",
        sort=False,

        marker={
            "line": {
                "color": COLORS["surface"],
                "width": 2,
            },
        },

        hovertemplate=(
            "%{label}<br>"
            "Count: %{value:,}<br>"
            "Percentage: %{percent}"
            "<extra></extra>"
        ),
    )

    if show_total and hole > 0:

        total_text = (
            f"{int(total):,}"
            if float(total).is_integer()
            else f"{total:,.2f}"
        )

        fig.add_annotation(
            text=f"<b>{total_text}</b><br>Total",
            x=0.5,
            y=0.5,
            showarrow=False,
            font={
                "size": 20,
                "color": COLORS["dark"],
            },
        )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        show_legend=show_legend,
    )


# ============================================================
# LINE CHART
# ============================================================

def create_line_chart(
    data: pd.DataFrame,
    x: str,
    y: str,
    title: str = "",
    color: str | None = None,
    color_mode: str = "default",
    markers: bool = False,
    sort_x: bool = True,
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str | None = None,
    hover_data: list[str] | None = None,
) -> go.Figure:
    """Create a line chart for sequential genomic data."""

    validate_dataframe(data, [x, y])

    result = prepare_numeric_data(
        data,
        [y],
    )

    result, color_map, category_orders = (
        prepare_color_data(
            result,
            color,
            color_mode,
        )
    )

    if sort_x:
        result = result.sort_values(x)

    fig = px.line(
        result,
        x=x,
        y=y,
        color=color,
        markers=markers,
        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,
        category_orders=category_orders,
        hover_data=hover_data,
    )

    fig.update_traces(
        line_width=2,
        marker_size=5,
    )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=color is not None,
    )


# ============================================================
# SCATTER PLOT
# ============================================================

def create_scatter_chart(
    data: pd.DataFrame,
    x: str,
    y: str,
    title: str = "",
    color: str | None = None,
    color_mode: str = "default",
    size: str | None = None,
    hover_name: str | None = None,
    hover_data: list[str] | None = None,
    opacity: float = 0.75,
    marker_size: int = 7,
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str | None = None,
) -> go.Figure:
    """Create an interactive scatter plot."""

    numeric_columns = [x, y]

    if size is not None:
        numeric_columns.append(size)

    result = prepare_numeric_data(
        data,
        numeric_columns,
    )

    if size is not None and (result[size] < 0).any():
        raise ChartError(
            "Scatter marker sizes cannot be negative."
        )

    result, color_map, category_orders = (
        prepare_color_data(
            result,
            color,
            color_mode,
        )
    )

    fig = px.scatter(
        result,
        x=x,
        y=y,
        color=color,
        size=size,
        hover_name=hover_name,
        hover_data=hover_data,
        opacity=opacity,
        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,
        category_orders=category_orders,
    )

    if size is None:
        fig.update_traces(
            marker_size=marker_size,
        )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=color is not None,
    )


# ============================================================
# HISTOGRAM
# ============================================================

def create_histogram(
    data: pd.DataFrame,
    x: str,
    title: str = "",
    color: str | None = None,
    color_mode: str = "default",
    bins: int = 20,
    barmode: str = "overlay",
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str = "Frequency",
) -> go.Figure:
    """Create a histogram for numeric distributions."""

    if bins < 1:
        raise ChartError(
            "The number of bins must be positive."
        )

    result = prepare_numeric_data(
        data,
        [x],
    )

    result, color_map, category_orders = (
        prepare_color_data(
            result,
            color,
            color_mode,
        )
    )

    fig = px.histogram(
        result,
        x=x,
        color=color,
        nbins=bins,
        barmode=barmode,
        opacity=0.75 if color else 1.0,
        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,
        category_orders=category_orders,
    )

    fig.update_layout(
        bargap=0.08,
    )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=color is not None,
    )


# ============================================================
# BOX PLOT
# ============================================================

def create_box_plot(
    data: pd.DataFrame,
    x: str,
    y: str,
    title: str = "",
    color: str | None = None,
    color_mode: str = "default",
    points: str | bool = "all",
    height: int = DEFAULT_CHART_HEIGHT,
    x_title: str | None = None,
    y_title: str | None = None,
) -> go.Figure:
    """Create a box plot for group distributions."""

    validate_dataframe(data, [x, y])

    result = prepare_numeric_data(
        data,
        [y],
    )

    result, color_map, category_orders = (
        prepare_color_data(
            result,
            color,
            color_mode,
        )
    )

    fig = px.box(
        result,
        x=x,
        y=y,
        color=color,
        points=points,
        color_discrete_map=color_map,
        color_discrete_sequence=CHART_COLORS,
        category_orders=category_orders,
    )

    return finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=(
            color is not None and color != x
        ),
    )


# ============================================================
# HEATMAP
# ============================================================

def create_heatmap(
    matrix: pd.DataFrame,
    title: str = "",
    color_scale: str = "lavender",
    show_values: bool = True,
    precision: int = 3,
    height: int = 550,
    colorbar_title: str = "Value",
    zmin: float | None = None,
    zmax: float | None = None,
) -> go.Figure:
    """Create a heatmap from a numeric matrix."""

    validate_dataframe(matrix)

    numeric_matrix = matrix.apply(
        pd.to_numeric,
        errors="coerce",
    )

    numeric_matrix = numeric_matrix.replace(
        [np.inf, -np.inf],
        np.nan,
    )

    if numeric_matrix.isna().all().all():
        raise ChartError(
            "The heatmap contains no valid numeric values."
        )

    colorscale = HEATMAP_SCALES.get(
        color_scale,
        color_scale,
    )

    text = None

    if show_values:

        text = [
            [
                f"{value:.{precision}f}"
                if pd.notna(value)
                else ""
                for value in row
            ]
            for row in numeric_matrix.to_numpy()
        ]

    fig = go.Figure(
        data=go.Heatmap(
            z=numeric_matrix.to_numpy(),

            x=numeric_matrix.columns.astype(str),
            y=numeric_matrix.index.astype(str),

            colorscale=colorscale,

            text=text,

            texttemplate=(
                "%{text}" if show_values else None
            ),

            textfont={
                "size": 10,
            },

            zmin=zmin,
            zmax=zmax,

            colorbar={
                "title": colorbar_title,
                "thickness": 14,
            },

            hovertemplate=(
                "Row: %{y}<br>"
                "Column: %{x}<br>"
                f"Value: %{{z:.{precision}f}}"
                "<extra></extra>"
            ),

            xgap=1,
            ygap=1,
        )
    )

    fig = finalize_chart(
        fig,
        title=title,
        height=height,
        show_legend=False,
    )

    fig.update_xaxes(
        side="bottom",
        tickangle=-45,
        showgrid=False,
    )

    fig.update_yaxes(
        autorange="reversed",
        showgrid=False,
    )

    return fig


# ============================================================
# DOT PLOT
# ============================================================

def create_dot_plot(
    data: pd.DataFrame,
    x: str,
    y: str,
    title: str = "Sequence Dot Plot",
    height: int = 550,
    marker_size: int = 3,
    x_title: str = "Reference Position",
    y_title: str = "Query Position",
) -> go.Figure:
    """Create an interactive sequence dot plot."""

    result = prepare_numeric_data(
        data,
        [x, y],
    )

    fig = go.Figure(
        data=go.Scattergl(
            x=result[x],
            y=result[y],

            mode="markers",

            marker={
                "size": marker_size,
                "color": COLORS["primary"],
                "opacity": 0.65,
            },

            hovertemplate=(
                "Reference: %{x}<br>"
                "Query: %{y}"
                "<extra></extra>"
            ),
        )
    )

    fig = finalize_chart(
        fig,
        title=title,
        height=height,
        x_title=x_title,
        y_title=y_title,
        show_legend=False,
    )

    fig.update_yaxes(
        scaleanchor="x",
        scaleratio=1,
    )

    return fig


# ============================================================
# CHART RENDERING
# ============================================================

def render_chart(
    fig: go.Figure,
    key: str | None = None,
    filename: str = "genomelab_chart",
) -> None:
    """Render a Plotly figure in Streamlit."""

    config = CHART_CONFIG.copy()

    config["toImageButtonOptions"] = (
        CHART_CONFIG["toImageButtonOptions"].copy()
    )

    config["toImageButtonOptions"]["filename"] = (
        Path(filename).stem
    )

    st.plotly_chart(
        fig,
        use_container_width=True,
        theme=None,
        config=config,
        key=key,
    )


# ============================================================
# EMPTY CHART MESSAGE
# ============================================================

def render_empty_chart(
    message: str = "No chart data is available.",
) -> None:
    """Display a message when chart data is unavailable."""

    st.info(message)