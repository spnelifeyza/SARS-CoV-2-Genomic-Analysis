"""Phylogenetic analysis page for the GenomeLab dashboard."""

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from dashboard.theme import (
    COLORS,
    VARIANT_COLORS,
    CHART_COLORS,
    style_plotly,
)

from dashboard.data_loader import (
    resolve_path,
    load_csv,
    load_json,
    load_text,
    load_bytes,
    load_log,
    list_trees,
    load_tree,
)

from dashboard.components.tables import (
    render_interactive_table,
    render_matrix_table,
)

from dashboard.components.trees import (
    create_tree_figure,
    get_terminal_table,
)


# ============================================================
# CONFIGURATION
# ============================================================

TABLE_ROOT = Path("results/tables/phylogenetic")

FIGURE_ROOT = Path("results/figures/phylogenetic")

REPORT_ROOT = Path("results/reports/phylogenetic")


VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]


TABLE_FILES = {
    "sites":
        "conservation/site_conservation.csv",

    "regions":
        "conservation/conserved_regions.csv",

    "windows":
        "conservation/window_conservation.csv",

    "pairwise_distances":
        "distance_matrix/pairwise_genetic_distances.csv",

    "p_distance":
        "distance_matrix/p_distance_matrix.csv",

    "jukes_cantor":
        "distance_matrix/jukes_cantor_matrix.csv",

    "callable_count":
        "distance_matrix/callable_count_matrix.csv",

    "callable_ratio":
        "distance_matrix/callable_ratio_matrix.csv",

    "bootstrap_replicates":
        "bootstrap/bootstrap_replicates.csv",

    "bootstrap_support":
        "bootstrap/bootstrap_support.csv",

    "tree_comparison":
        "comparison/pairwise_tree_comparison.csv",

    "rf":
        "comparison/robinson_foulds_matrix.csv",

    "normalized_rf":
        "comparison/normalized_rf_matrix.csv",

    "topology":
        "comparison/topology_similarity_matrix.csv",

    "distance_fit":
        "comparison/tree_distance_fit.csv",

    "variant_grouping":
        "comparison/variant_grouping.csv",

    "reference_distances":
        "statistics/reference_distances.csv",

    "reference_variants":
        "statistics/reference_variant_statistics.csv",

    "variant_distances":
        "statistics/variant_distance_statistics.csv",

    "model_summary":
        "statistics/distance_model_summary.csv",

    "tree_statistics":
        "statistics/tree_statistics.csv",
}


DISTANCE_MODELS = {
    "P-Distance": "p_distance",

    "Jukes–Cantor": "jukes_cantor",
}


TREE_NAMES = {
    "upgma_p_distance":
        "UPGMA / P-Distance",

    "upgma_jukes_cantor":
        "UPGMA / Jukes–Cantor",

    "neighbor_joining_p_distance":
        "NJ / P-Distance",

    "neighbor_joining_jukes_cantor":
        "NJ / Jukes–Cantor",
}


HEATMAP_COLORS = [
    [0.0, "#F7F2F7"],
    [0.25, "#E8D8EB"],
    [0.5, "#CFB6D7"],
    [0.75, "#AA85B9"],
    [1.0, "#765886"],
]


SITE_COLORS = {
    "Conserved": "#92B5A4",

    "Variable": "#D89AB5",

    "Low Callability": "#DFB28D",

    "Reference Gap": "#9CA3AF",
}


# ============================================================
# DATA LOADING
# ============================================================

def load_phylogenetic_table(
    filename: str,
) -> pd.DataFrame:
    """Load an exported phylogenetic result table."""

    return load_csv(
        TABLE_ROOT / filename
    )


def load_phylogenetic_tables() -> dict:
    """Load the core phylogenetic result tables."""

    return {
        key: load_phylogenetic_table(filename)

        for key, filename in TABLE_FILES.items()
    }


def load_phylogenetic_summary() -> dict:
    """Load the exported phylogenetic summary."""

    return load_json(
        TABLE_ROOT / "summary.json"
    )


# ============================================================
# DISPLAY FORMATTING
# ============================================================

def format_tree_name(tree_id: str) -> str:
    """Convert internal tree identifiers into display names."""

    tree_id = str(tree_id)

    bootstrap = tree_id.endswith(
        "_bootstrap"
    )

    base_id = (
        tree_id.removesuffix("_bootstrap")
    )

    name = TREE_NAMES.get(
        base_id,

        base_id.replace("_", " ").title(),
    )

    if bootstrap:

        name += " + Bootstrap"

    return name


def prepare_phylogenetic_data(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """Prepare an independent display copy."""

    result = data.copy()

    for column in [
        "variant",
        "variant_a",
        "variant_b",
        "closest_variant_to_reference",
        "farthest_variant_from_reference",
    ]:

        if column in result.columns:

            result[column] = result[column].map(
                lambda value: (
                    str(value).title()

                    if pd.notna(value)

                    else value
                )
            )

    return result


# ============================================================
# PAGE HEADER
# ============================================================

def render_phylogenetic_header() -> None:
    """Render the phylogenetic analysis page header."""

    st.html(
        """
        <div class="page-header">

            <h1>Phylogenetic Analysis</h1>

            <p>
                Explore conserved genomic regions, genetic
                distances, evolutionary trees, bootstrap support
                and phylogenetic topology comparisons.
            </p>

        </div>
        """
    )


# ============================================================
# SUMMARY METRICS
# ============================================================

def calculate_phylogenetic_metrics(
    summary: dict,

    bootstrap_replicates: pd.DataFrame,

    tree_paths: list,
) -> dict:
    """Calculate dashboard metrics from existing result summaries."""

    conservation = summary["conservation"]

    distance = summary["genetic_distance"]

    completed = (
        bootstrap_replicates["status"]
        .astype(str)
        .str.lower()
        .eq("completed")
        .sum()
    )

    return {
        "genomes":
            int(distance["sequence_count"]),

        "alignment_length":
            int(conservation["alignment_length"]),

        "reference_sites":
            int(conservation["reference_site_count"]),

        "conserved_sites":
            int(conservation["conserved_site_count"]),

        "variable_sites":
            int(conservation["variable_site_count"]),

        "low_callability":
            int(conservation["low_callability_site_count"]),

        "reference_gaps":
            int(conservation["reference_gap_count"]),

        "conserved_regions":
            int(conservation["conserved_region_count"]),

        "conserved_length":
            int(conservation["total_conserved_region_length"]),

        "longest_region":
            int(conservation["longest_conserved_region_length"]),

        "conserved_ratio":
            float(conservation["conserved_site_ratio"]),

        "mean_conservation":
            float(conservation["mean_conservation"]),

        "genetic_pairs":
            int(distance["unique_pair_count"]),

        "bootstrap_replicates":
            int(completed),

        "tree_count":
            len(tree_paths),
    }


def render_phylogenetic_metrics(
    metrics: dict,
) -> None:
    """Display the main phylogenetic metric cards."""

    c1, c2, c3, c4 = st.columns(4)

    c1.metric(
        "Genomes",

        metrics["genomes"],
    )

    c2.metric(
        "Genetic Distance Pairs",

        metrics["genetic_pairs"],
    )

    c3.metric(
        "Tree Files",

        metrics["tree_count"],
    )

    c4.metric(
        "Bootstrap Replicates",

        metrics["bootstrap_replicates"],
    )

    c5, c6, c7, c8 = st.columns(4)

    c5.metric(
        "Conserved Sites",

        f'{metrics["conserved_sites"]:,}',
    )

    c6.metric(
        "Variable Sites",

        metrics["variable_sites"],
    )

    c7.metric(
        "Conserved Regions",

        metrics["conserved_regions"],
    )

    c8.metric(
        "Longest Conserved Region",

        f'{metrics["longest_region"]:,} bp',
    )


# ============================================================
# CONSERVATION DISTRIBUTION
# ============================================================

def create_site_distribution_chart(metrics):
    """Create the alignment site classification donut chart."""

    import plotly.graph_objects as go

    # --------------------------------------------------------
    # SITE CLASSIFICATION DATA
    # --------------------------------------------------------

    labels = [
        "Conserved",
        "Low Callability",
        "Variable",
        "Reference Gap",
    ]

    values = [
        int(metrics["conserved_sites"]),
        int(metrics["low_callability"]),
        int(metrics["variable_sites"]),
        int(metrics["reference_gaps"]),
    ]

    colors = [
        "#94B6A6",
        "#DFB28D",
        "#D89AB5",
        "#9CA3AF",
    ]

    total = sum(values)

    percentages = [
        (value / total * 100) if total else 0
        for value in values
    ]

    legend_labels = [
        f"{label}: {percentage:.2f}%"
        for label, percentage in zip(
            labels,
            percentages,
        )
    ]

    # --------------------------------------------------------
    # DONUT CHART
    # --------------------------------------------------------

    fig = go.Figure(
        data=[
            go.Pie(
                labels=legend_labels,

                values=values,

                customdata=labels,

                hole=0.64,

                sort=False,

                direction="clockwise",

                rotation=0,

                textinfo="none",

                showlegend=True,

                marker=dict(
                    colors=colors,

                    line=dict(
                        color="#F8F6F8",
                        width=1,
                    ),
                ),

                hovertemplate=(
                    "<b>%{customdata}</b><br>"
                    "Sites: %{value:,}<br>"
                    "Percentage: %{percent:.2%}"
                    "<extra></extra>"
                ),
            )
        ]
    )

    # --------------------------------------------------------
    # CENTER LABEL
    # --------------------------------------------------------

    fig.add_annotation(
        text=(
            f"<b>{total:,}</b>"
            "<br>"
            "<span style='font-size:14px'>"
            "Columns"
            "</span>"
        ),

        x=0.5,
        y=0.5,

        xref="paper",
        yref="paper",

        showarrow=False,

        xanchor="center",
        yanchor="middle",

        align="center",

        font=dict(
            family="Poppins, sans-serif",
            size=23,
            color="#463E50",
        ),
    )

    # --------------------------------------------------------
    # CHART LAYOUT
    # --------------------------------------------------------

    fig.update_layout(

        title=dict(
            text="<b>Alignment Site Classification</b>",

            x=0.03,
            y=0.97,

            xanchor="left",
            yanchor="top",

            font=dict(
                size=17,
                color="#51465A",
            ),
        ),

        height=500,

        autosize=True,

        paper_bgcolor="rgba(0,0,0,0)",

        plot_bgcolor="rgba(0,0,0,0)",

        font=dict(
            family="Poppins, sans-serif",
            size=13,
            color="#51465A",
        ),

        margin=dict(
            l=20,
            r=20,
            t=65,
            b=105,
        ),

        legend=dict(

            orientation="h",

            x=0,
            y=-0.09,

            xanchor="left",
            yanchor="top",

            entrywidth=0.5,
            entrywidthmode="fraction",

            font=dict(
                family="Poppins, sans-serif",
                size=12,
                color="#51465A",
            ),

            bgcolor="rgba(0,0,0,0)",

            traceorder="normal",

        ),

        hoverlabel=dict(
            bgcolor="#F8F6F8",
            bordercolor="#D8CDD9",

            font=dict(
                family="Poppins, sans-serif",
                size=13,
                color="#463E50",
            ),
        ),

    )

    return fig

# ============================================================
# REFERENCE DISTANCE CHART
# ============================================================

def create_reference_distance_chart(
    data: pd.DataFrame,

    model: str,
):
    """Compare distances between each variant and the reference."""

    selected = data.loc[
        data["distance_model"] == model
    ].copy()

    selected = prepare_phylogenetic_data(
        selected
    )

    fig = px.box(
        selected,

        x="variant",

        y="genetic_distance",

        color="variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "variant": VARIANT_ORDER,
        },

        hover_name="sequence_id",

        points="all",

        title="Genetic Distance from Reference",
    )

    fig.update_layout(
        xaxis_title=None,

        yaxis_title="Genetic Distance",

        showlegend=False,
    )

    fig.update_yaxes(
        tickformat=".5f",
    )

    return style_plotly(
        fig,
        height=400,
    )


# ============================================================
# PHYLOGENETIC OVERVIEW TAB
# ============================================================

def render_phylogenetic_overview(
    tables: dict,

    metrics: dict,
) -> None:
    """Display general conservation and distance statistics."""

    st.subheader("Phylogenetic Overview")

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_site_distribution_chart(
                metrics
            ),

            width="stretch",

            key="phylogenetic_site_distribution",
        )

    with right:

        st.plotly_chart(
            create_reference_distance_chart(
                tables["reference_distances"],

                model="p_distance",
            ),

            width="stretch",

            key="phylogenetic_reference_overview",
        )

    left, right = st.columns(2)

    with left:

        st.metric(
            "Total Conserved Region Length",

            f'{metrics["conserved_length"]:,} bp',
        )

    with right:

        st.metric(
            "Mean Conservation Score",

            f'{metrics["mean_conservation"] * 100:.2f}%',
        )

    st.caption(
        "Conservation scores and site classifications are "
        "different statistics. Sites with insufficient callable "
        "observations are not counted as conserved sites."
    )

    render_interactive_table(
        prepare_phylogenetic_data(
            tables["model_summary"]
        ),

        key="phylogenetic_model_summary",

        title="Distance Model Summary",

        enable_pagination=False,

        precision=6,

        filename="distance_model_summary.csv",

        height=240,
    )

    render_interactive_table(
        tables["tree_statistics"],

        key="phylogenetic_tree_statistics_overview",

        title="Phylogenetic Tree Statistics",

        filter_columns=[
            "method",
            "distance_model",
        ],

        enable_pagination=False,

        precision=6,

        filename="tree_statistics.csv",
    )


# ============================================================
# CONSERVATION WINDOW CHART
# ============================================================

def create_conservation_window_chart(
    data: pd.DataFrame,
):
    """Display the exported reference-window conservation statistics."""

    data = data.sort_values(
        "reference_start"
    )

    fig = go.Figure()

    traces = [
        (
            "mean_conservation",

            "Mean Conservation",

            "#AC95C8",
        ),

        (
            "mean_callable_ratio",

            "Mean Callability",

            "#91ADC8",
        ),

        (
            "conserved_site_ratio",

            "Conserved Site Ratio",

            "#92B5A4",
        ),
    ]

    for column, label, color in traces:

        fig.add_trace(
            go.Scatter(
                x=data["reference_start"],

                y=data[column] * 100,

                mode="lines",

                name=label,

                line={
                    "color": color,

                    "width": 2,
                },
            )
        )

    fig.update_layout(
        title="Window-Based Conservation Profile",

        xaxis_title="Reference Window Start (bp)",

        yaxis_title="Percentage (%)",

        hovermode="x unified",
    )

    fig.update_yaxes(
        range=[0, 101],
    )

    return style_plotly(
        fig,
        height=420,
    )


# ============================================================
# CONSERVED REGION DISTRIBUTION
# ============================================================

def create_conserved_region_chart(
    data: pd.DataFrame,
):
    """Display conserved region length distribution."""

    fig = px.histogram(
        data,

        x="length",

        nbins=30,

        color_discrete_sequence=[
            "#AC95C8"
        ],

        title="Conserved Region Length Distribution",
    )

    fig.update_layout(
        xaxis_title="Region Length (bp)",

        yaxis_title="Region Count",
    )

    return style_plotly(
        fig,
        height=360,
    )


# ============================================================
# CONSERVATION TAB
# ============================================================

def render_conservation_tab(
    tables: dict,

    metrics: dict,
) -> None:
    """Display conserved sites, regions and genomic windows."""

    st.subheader("Sequence Conservation")

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Conserved Sites",

        f'{metrics["conserved_sites"]:,}',
    )

    c2.metric(
        "Low Callability Sites",

        metrics["low_callability"],
    )

    c3.metric(
        "Reference Gap Columns",

        metrics["reference_gaps"],
    )

    st.plotly_chart(
        create_conservation_window_chart(
            tables["windows"]
        ),

        width="stretch",

        key="phylogenetic_conservation_windows",
    )

    st.plotly_chart(
        create_conserved_region_chart(
            tables["regions"]
        ),

        width="stretch",

        key="phylogenetic_region_distribution",
    )

    selected = st.selectbox(
        "Select conservation table",

        options=[
            "Conserved Regions",

            "Window Conservation",

            "Site Conservation",
        ],

        key="phylogenetic_conservation_table",
    )

    mapping = {
        "Conserved Regions": "regions",

        "Window Conservation": "windows",

        "Site Conservation": "sites",
    }

    data = tables[
        mapping[selected]
    ]

    filters = [
        column

        for column in ["status"]

        if column in data.columns
    ]

    render_interactive_table(
        data,

        key=f"phylogenetic_conservation_{mapping[selected]}",

        title=selected,

        filter_columns=filters,

        precision=6,

        page_size=25,

        filename=Path(
            TABLE_FILES[mapping[selected]]
        ).name,

        height=420,
    )


# ============================================================
# MATRIX PREPARATION
# ============================================================

def prepare_distance_matrix(
    data: pd.DataFrame,

    index_column: str = "Sequence_ID",
) -> pd.DataFrame:
    """Prepare an exported square matrix with consistent labels."""

    if index_column not in data.columns:

        raise ValueError(
            f"Missing matrix identifier column: {index_column}"
        )

    matrix = data.set_index(
        index_column
    )

    if not matrix.index.is_unique:

        raise ValueError(
            "Matrix row identifiers must be unique."
        )

    if not matrix.columns.is_unique:

        raise ValueError(
            "Matrix column identifiers must be unique."
        )

    if set(matrix.index) != set(matrix.columns):

        raise ValueError(
            "Matrix row and column labels do not match."
        )

    matrix = matrix.loc[
        matrix.index,
        matrix.index,
    ]

    return matrix.apply(
        pd.to_numeric,

        errors="raise",
    )


# ============================================================
# INTERACTIVE MATRIX HEATMAP
# ============================================================

def create_phylogenetic_heatmap(
    matrix: pd.DataFrame,

    title: str,

    value_label: str = "Distance",

    zmin=None,

    zmax=None,

    show_values: bool = False,
):
    """Create a labeled heatmap from an exported matrix."""

    heatmap_options = {
        "z": matrix.to_numpy(),

        "x": matrix.columns.tolist(),

        "y": matrix.index.tolist(),

        "colorscale": HEATMAP_COLORS,

        "zmin": zmin,

        "zmax": zmax,

        "hoverongaps": False,

        "colorbar": {
            "title": value_label,
        },

        "hovertemplate": (
            "%{y}<br>%{x}<br>"
            f"{value_label}: "
            "%{z:.6g}"
            "<extra></extra>"
        ),
    }

    if show_values:

        heatmap_options.update({
            "texttemplate": "%{z:.3f}",
        })

    fig = go.Figure(
        data=go.Heatmap(
            **heatmap_options
        )
    )

    fig.update_layout(
        title=title,

        xaxis_title=None,

        yaxis_title=None,
    )

    fig.update_xaxes(
        tickangle=-60,

        tickfont={
            "size": 9,
        },

        automargin=True,
    )

    fig.update_yaxes(
        autorange="reversed",

        tickfont={
            "size": 9,
        },

        automargin=True,
    )

    return style_plotly(
        fig,
        height=650 if len(matrix) > 10 else 450,
    )


# ============================================================
# GENETIC DISTANCE DISTRIBUTION
# ============================================================

def create_genetic_distance_distribution(
    data: pd.DataFrame,

    model: str,
):
    """Display the distribution of exported pairwise distances."""

    fig = px.histogram(
        data,

        x=model,

        nbins=30,

        color_discrete_sequence=[
            "#D89AB5"
        ],

        title="Pairwise Genetic Distance Distribution",
    )

    fig.update_layout(
        xaxis_title="Genetic Distance",

        yaxis_title="Genome Pairs",
    )

    fig.update_xaxes(
        tickformat=".5f",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# GENETIC DISTANCES TAB
# ============================================================

def render_genetic_distances_tab(
    tables: dict,
) -> None:
    """Display genetic distance and callability matrices."""

    st.subheader("Genetic Distance Analysis")

    selected_model = st.selectbox(
        "Distance model",

        options=list(
            DISTANCE_MODELS.keys()
        ),

        key="phylogenetic_distance_model",
    )

    model = DISTANCE_MODELS[
        selected_model
    ]

    pairwise = tables["pairwise_distances"]

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Mean Distance",

        f'{pairwise[model].mean():.6f}',
    )

    c2.metric(
        "Minimum Distance",

        f'{pairwise[model].min():.6f}',
    )

    c3.metric(
        "Maximum Distance",

        f'{pairwise[model].max():.6f}',
    )

    matrix_options = {
        "Genetic Distance": model,

        "Callable Site Count": "callable_count",

        "Callable Site Ratio": "callable_ratio",
    }

    selected_matrix = st.selectbox(
        "Matrix type",

        options=list(
            matrix_options.keys()
        ),

        key="phylogenetic_matrix_type",
    )

    matrix = prepare_distance_matrix(
        tables[
            matrix_options[selected_matrix]
        ]
    )

    if selected_matrix == "Callable Site Ratio":

        display_matrix = matrix * 100

        value_label = "Callable Sites (%)"

    elif selected_matrix == "Callable Site Count":

        display_matrix = matrix

        value_label = "Callable Sites"

    else:

        display_matrix = matrix

        value_label = "Genetic Distance"

    st.plotly_chart(
        create_phylogenetic_heatmap(
            display_matrix,

            title=(
                f"{selected_model} — "
                f"{selected_matrix} Matrix"
            ),

            value_label=value_label,
        ),

        width="stretch",

        key="phylogenetic_distance_heatmap",
    )

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_reference_distance_chart(
                tables["reference_distances"],

                model,
            ),

            width="stretch",

            key="phylogenetic_reference_distances",
        )

    with right:

        st.plotly_chart(
            create_genetic_distance_distribution(
                pairwise,

                model,
            ),

            width="stretch",

            key="phylogenetic_distance_distribution",
        )

    reference_data = tables[
        "reference_variants"
    ]

    reference_data = reference_data.loc[
        reference_data["distance_model"] == model
    ]

    render_interactive_table(
        prepare_phylogenetic_data(
            reference_data
        ),

        key="phylogenetic_reference_variant_statistics",

        title="Reference Distance by Variant",

        filter_columns=["variant"],

        precision=6,

        enable_pagination=False,

        filename="reference_variant_statistics.csv",
    )

    with st.expander(
        "Distance Matrix Table",
        icon=":material/table_chart:",
    ):

        render_matrix_table(
            display_matrix,

            precision=6,

            height=400,
        )

    with st.expander(
        "Pairwise Genetic Distance Records",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            pairwise,

            key="phylogenetic_pairwise_distances",

            precision=6,

            filename="pairwise_genetic_distances.csv",
        )

    with st.expander(
        "Within and Between Variant Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            prepare_phylogenetic_data(
                tables["variant_distances"]
            ),

            key="phylogenetic_variant_distances",

            filter_columns=[
                "distance_model",
                "comparison_type",
                "variant_a",
                "variant_b",
            ],

            precision=6,

            filename="variant_distance_statistics.csv",
        )


# ============================================================
# PHYLOGENETIC TREE VIEWER
# ============================================================

def render_phylogenetic_trees_tab(
    tree_paths: list[Path],

    tables: dict,
) -> None:
    """Display interactive trees using existing tree components."""

    st.subheader("Phylogenetic Tree Explorer")

    if not tree_paths:

        st.warning(
            "No Newick tree files are available."
        )

        return

    default_index = next(
        (
            index

            for index, path in enumerate(tree_paths)

            if path.stem == "upgma_p_distance_bootstrap"
        ),

        0,
    )

    selected = st.selectbox(
        "Select phylogenetic tree",

        options=tree_paths,

        index=default_index,

        format_func=lambda path: format_tree_name(
            path.stem
        ),

        key="phylogenetic_selected_tree",
    )

    tree = load_tree(selected)

    tree_id = selected.stem.removesuffix(
        "_bootstrap"
    )

    bootstrap_tree = selected.stem.endswith(
        "_bootstrap"
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Leaves",

        len(tree.get_terminals()),
    )

    c2.metric(
        "Internal Nodes",

        len(tree.get_nonterminals()),
    )

    c3.metric(
        "Bootstrap Annotation",

        "Available"
        if bootstrap_tree
        else "Not Included",
    )

    if tree_id.startswith("neighbor_joining"):

        st.caption(
            "Neighbor-Joining produces an unrooted topology. "
            "The rectangular display uses the stored plotting "
            "orientation and does not imply an ancestral root."
        )

    else:

        st.caption(
            "UPGMA produces a rooted hierarchical tree."
        )

    c1, c2, c3, c4 = st.columns(4)

    with c1:

        use_branch_lengths = st.checkbox(
            "Use branch lengths",

            value=True,

            key="phylogenetic_branch_scale",
        )

    with c2:

        show_bootstrap = st.checkbox(
            "Show bootstrap",

            value=True,

            key="phylogenetic_tree_bootstrap_labels",
        )

    with c3:

        show_branch_lengths = st.checkbox(
            "Branch values",

            value=False,

            key="phylogenetic_branch_values",
        )

    with c4:

        show_leaf_labels = st.checkbox(
            "Genome names",

            value=True,

            key="phylogenetic_leaf_labels",
        )

    fig = create_tree_figure(
        tree,

        title=format_tree_name(
            selected.stem
        ),

        use_branch_lengths=use_branch_lengths,

        show_bootstrap=show_bootstrap,

        show_branch_lengths=show_branch_lengths,

        show_leaf_labels=show_leaf_labels,

        height=780,
    )

    st.plotly_chart(
        fig,

        width="stretch",

        key="phylogenetic_interactive_tree",
    )

    st.download_button(
        "Download Newick Tree",

        data=load_bytes(selected),

        file_name=selected.name,

        mime="text/plain",

        icon=":material/download:",

        key="phylogenetic_download_tree",
    )

    with st.expander(
        "Tree Statistics",
        icon=":material/table_chart:",
    ):

        statistics = tables[
            "tree_statistics"
        ]

        statistics = statistics.loc[
            statistics["tree_id"] == tree_id
        ]

        render_interactive_table(
            statistics,

            key="phylogenetic_selected_tree_statistics",

            enable_pagination=False,

            precision=6,

            filename=f"{tree_id}_statistics.csv",
        )

    with st.expander(
        "Terminal Nodes",
        icon=":material/account_tree:",
    ):

        render_interactive_table(
            get_terminal_table(tree),

            key="phylogenetic_terminal_nodes",

            filename=f"{tree_id}_terminals.csv",
        )

    with st.expander(
        "Tree Construction History",
        icon=":material/history:",
    ):

        table_path = (
            f"comparison/construction/"
            f"{tree_id}_construction_history.csv"
        )

        history = load_phylogenetic_table(
            table_path
        )

        render_interactive_table(
            history,

            key=f"phylogenetic_construction_{tree_id}",

            precision=8,

            filename=Path(table_path).name,

            height=420,
        )


# ============================================================
# BOOTSTRAP SUPPORT CHART
# ============================================================

def create_bootstrap_support_chart(
    data: pd.DataFrame,
):
    """Display the recorded distribution of bootstrap support."""

    fig = px.histogram(
        data,

        x="bootstrap_support",

        nbins=20,

        color_discrete_sequence=[
            "#AC95C8"
        ],

        title="Bootstrap Support Distribution",
    )

    fig.update_layout(
        xaxis_title="Bootstrap Support (%)",

        yaxis_title="Supported Splits",
    )

    fig.update_xaxes(
        range=[0, 101],
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# BOOTSTRAP REPLICATE CHART
# ============================================================

def create_bootstrap_replicate_chart(
    data: pd.DataFrame,
):
    """Display resampling statistics across bootstrap replicates."""

    fig = px.line(
        data,

        x="replicate",

        y="unique_column_count",

        markers=True,

        color_discrete_sequence=[
            "#91ADC8"
        ],

        title="Unique Sampled Columns per Bootstrap Replicate",
    )

    fig.update_layout(
        xaxis_title="Replicate",

        yaxis_title="Unique Sampled Columns",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# BOOTSTRAP TAB
# ============================================================

def render_bootstrap_tab(
    tables: dict,
) -> None:
    """Display bootstrap resampling and branch support statistics."""

    st.subheader("Bootstrap Analysis")

    replicates = tables[
        "bootstrap_replicates"
    ]

    support = tables[
        "bootstrap_support"
    ]

    completed = (
        replicates["status"]
        .astype(str)
        .str.lower()
        .eq("completed")
        .sum()
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Completed Replicates",

        int(completed),
    )

    c2.metric(
        "Constructed Replicate Trees",

        f'{replicates["constructed_tree_count"].sum():,}',
    )

    c3.metric(
        "Mean Unique Column Ratio",

        f'{replicates["unique_column_ratio"].mean() * 100:.2f}%',
    )

    st.plotly_chart(
        create_bootstrap_replicate_chart(
            replicates
        ),

        width="stretch",

        key="phylogenetic_bootstrap_replicates",
    )

    left, right = st.columns(2)

    with left:

        method = st.selectbox(
            "Tree construction method",

            options=sorted(
                support["method"]
                .unique()
                .tolist()
            ),

            key="phylogenetic_bootstrap_method",
        )

    method_data = support.loc[
        support["method"] == method
    ]

    with right:

        model = st.selectbox(
            "Distance model",

            options=sorted(
                method_data["distance_model"]
                .unique()
                .tolist()
            ),

            key="phylogenetic_bootstrap_model",
        )

    selected = method_data.loc[
        method_data["distance_model"] == model
    ]

    if selected.empty:

        st.info(
            "No support records for this selection."
        )

        return

    c1, c2, c3, c4 = st.columns(4)

    c1.metric(
        "Evaluated Splits",

        len(selected),
    )

    c2.metric(
        "Mean Support",

        f'{selected["bootstrap_support"].mean():.2f}%',
    )

    c3.metric(
        "Support ≥ 70%",

        int(
            selected["bootstrap_support"]
            .ge(70)
            .sum()
        ),
    )

    c4.metric(
        "Full Support",

        int(
            selected["bootstrap_support"]
            .eq(100)
            .sum()
        ),
    )

    st.plotly_chart(
        create_bootstrap_support_chart(
            selected
        ),

        width="stretch",

        key="phylogenetic_bootstrap_support_chart",
    )

    st.caption(
        "Bootstrap percentages describe the recurrence of "
        "a split across resampled alignments. They are not "
        "direct probabilities that an evolutionary tree is correct."
    )

    render_interactive_table(
        selected,

        key="phylogenetic_bootstrap_support_table",

        title="Bootstrap Support Records",

        precision=5,

        filename="selected_bootstrap_support.csv",

        height=400,
    )

    with st.expander(
        "Bootstrap Replicate Records",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            replicates,

            key="phylogenetic_bootstrap_replicate_table",

            filter_columns=["status"],

            filename="bootstrap_replicates.csv",
        )


# ============================================================
# TREE COMPARISON CHART
# ============================================================

def create_tree_fit_chart(
    data: pd.DataFrame,

    metric: str,
):
    """Compare the exported tree distance fitting statistics."""

    prepared = data.copy()

    prepared["Tree"] = prepared["tree_id"].map(
        format_tree_name
    )

    fig = px.bar(
        prepared,

        x="Tree",

        y=metric,

        color="Tree",

        color_discrete_sequence=CHART_COLORS,

        title=(
            "Distance Matrix Fit — RMSE"

            if metric == "rmse"

            else "Distance Matrix Fit — Correlation"
        ),
    )

    fig.update_layout(
        showlegend=False,

        xaxis_title=None,

        yaxis_title=metric.upper(),
    )

    fig.update_xaxes(
        tickangle=-20,
    )

    return style_plotly(
        fig,
        height=400,
    )


# ============================================================
# TREE COMPARISON TAB
# ============================================================

def render_tree_comparison_tab(
    tables: dict,
) -> None:
    """Compare tree topology and patristic distance statistics."""

    st.subheader("Phylogenetic Tree Comparison")

    pairwise = tables[
        "tree_comparison"
    ]

    identical = (
        pairwise["identical_topology"]
        .astype(str)
        .str.lower()
        .isin(["true", "1"])
        .sum()
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Tree Comparisons",

        len(pairwise),
    )

    c2.metric(
        "Identical Topology Pairs",

        int(identical),
    )

    c3.metric(
        "Maximum RF Distance",

        int(pairwise["rf_distance"].max()),
    )

    matrix_options = {
        "Robinson–Foulds Distance": "rf",

        "Normalized RF Distance": "normalized_rf",

        "Topology Similarity": "topology",
    }

    metric = st.selectbox(
        "Comparison metric",

        options=list(
            matrix_options.keys()
        ),

        key="phylogenetic_comparison_metric",
    )

    matrix = prepare_distance_matrix(
        tables[
            matrix_options[metric]
        ],

        index_column="Tree_ID",
    )

    display_matrix = matrix.rename(
        index=format_tree_name,

        columns=format_tree_name,
    )

    st.plotly_chart(
        create_phylogenetic_heatmap(
            display_matrix,

            title=metric,

            value_label=metric,

            zmin=0,

            zmax=(
                None
                if metric == "Robinson–Foulds Distance"
                else 1
            ),

            show_values=True,
        ),

        width="stretch",

        key="phylogenetic_tree_comparison_heatmap",
    )

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_tree_fit_chart(
                tables["distance_fit"],

                metric="rmse",
            ),

            width="stretch",

            key="phylogenetic_fit_rmse",
        )

    with right:

        st.plotly_chart(
            create_tree_fit_chart(
                tables["distance_fit"],

                metric="pearson_correlation",
            ),

            width="stretch",

            key="phylogenetic_fit_correlation",
        )

    render_interactive_table(
        pairwise,

        key="phylogenetic_tree_comparisons",

        title="Pairwise Tree Comparisons",

        filter_columns=[
            "tree_a",
            "tree_b",
            "identical_topology",
        ],

        precision=6,

        filename="pairwise_tree_comparison.csv",
    )

    with st.expander(
        "Patristic Distance Matrix",
        icon=":material/grid_on:",
    ):

        tree_id = st.selectbox(
            "Select tree",

            options=list(TREE_NAMES.keys()),

            format_func=format_tree_name,

            key="phylogenetic_patristic_tree",
        )

        data = load_phylogenetic_table(
            f"comparison/{tree_id}_patristic_matrix.csv"
        )

        patristic_matrix = prepare_distance_matrix(
            data
        )

        st.plotly_chart(
            create_phylogenetic_heatmap(
                patristic_matrix,

                title="Patristic Distance Matrix",
            ),

            width="stretch",

            key="phylogenetic_patristic_heatmap",
        )

        render_matrix_table(
            patristic_matrix,

            precision=6,

            height=400,
        )

    with st.expander(
        "Variant Grouping Results",
        icon=":material/account_tree:",
    ):

        render_interactive_table(
            prepare_phylogenetic_data(
                tables["variant_grouping"]
            ),

            key="phylogenetic_variant_grouping",

            filter_columns=[
                "variant",
                "method",
                "distance_model",
                "exclusive_group",
            ],

            filename="variant_grouping.csv",
        )


# ============================================================
# FIGURE DISCOVERY
# ============================================================

def discover_phylogenetic_figures() -> list[Path]:
    """Discover all exported image figures."""

    root = Path(
        resolve_path(FIGURE_ROOT)
    )

    return sorted([
        path

        for path in root.rglob("*")

        if path.is_file()

        and path.suffix.lower() in {
            ".png",
            ".jpg",
            ".jpeg",
            ".webp",
        }
    ])


# ============================================================
# FIGURES TAB
# ============================================================

def render_phylogenetic_figures() -> None:
    """Display the categorized phylogenetic figure gallery."""

    st.subheader("Phylogenetic Figure Gallery")

    root = Path(
        resolve_path(FIGURE_ROOT)
    )

    figures = discover_phylogenetic_figures()

    if not figures:

        st.info(
            "No phylogenetic figures found."
        )

        return

    st.caption(
        f"{len(figures)} exported image figures available."
    )

    def get_category(path):

        relative = path.parent.relative_to(root)

        if str(relative) == ".":

            return "General"

        return relative.as_posix()

    categories = sorted({
        get_category(path)
        for path in figures
    })

    category = st.selectbox(
        "Figure category",

        options=[
            "All categories",
            *categories,
        ],

        format_func=lambda value: (
            value.replace("_", " ").title()
        ),

        key="phylogenetic_figure_category",
    )

    if category != "All categories":

        figures = [
            path

            for path in figures

            if get_category(path) == category
        ]

    selected = st.selectbox(
        "Select figure",

        options=figures,

        format_func=lambda path: (
            path.relative_to(root)
            .as_posix()
            .replace("_", " ")
        ),

        key="phylogenetic_selected_figure",
    )

    data = load_bytes(selected)

    st.image(
        data,

        caption=selected.stem.replace(
            "_",
            " ",
        ).title(),

        width="stretch",
    )

    mime = {
        ".png": "image/png",

        ".jpg": "image/jpeg",

        ".jpeg": "image/jpeg",

        ".webp": "image/webp",
    }

    st.download_button(
        "Download Figure",

        data=data,

        file_name=selected.name,

        mime=mime[selected.suffix.lower()],

        icon=":material/download:",

        key="phylogenetic_download_figure",
    )


# ============================================================
# TABLE DISCOVERY
# ============================================================

def discover_phylogenetic_tables() -> list[Path]:
    """Discover all exported phylogenetic CSV tables."""

    root = Path(
        resolve_path(TABLE_ROOT)
    )

    return sorted(
        root.rglob("*.csv")
    )


# ============================================================
# REPORT DISCOVERY
# ============================================================

def discover_phylogenetic_reports() -> list[Path]:
    """Discover reports, summaries, test reports and logs."""

    root = Path(
        resolve_path(REPORT_ROOT)
    )

    reports = sorted([
        path

        for path in root.rglob("*")

        if path.is_file()

        and path.suffix.lower() in {
            ".txt",
            ".json",
            ".log",
        }
    ])

    additional = [
        "results/reports/tests/phylogenetic_unit_testing_report.txt",

        "results/logs/phylogenetic/phylogenetic_pipeline.log",

        "results/tables/phylogenetic/summary.json",

        "results/tables/phylogenetic/export_manifest.json",
    ]

    for path in additional:

        resolved = Path(
            resolve_path(path)
        )

        if resolved.is_file():

            reports.append(resolved)

    return reports


# ============================================================
# REPORTS AND RESULT TABLES TAB
# ============================================================

def render_phylogenetic_reports() -> None:
    """Display all exported reports and result tables."""

    st.subheader("Phylogenetic Reports & Data")

    resource_type = st.radio(
        "Resource type",

        options=[
            "Reports",
            "Result Tables",
        ],

        horizontal=True,

        key="phylogenetic_resource_type",
    )

    if resource_type == "Reports":

        reports = discover_phylogenetic_reports()

        if not reports:

            st.info(
                "No phylogenetic reports found."
            )

            return

        selected = st.selectbox(
            "Select report",

            options=reports,

            format_func=lambda path: (
                path.stem
                .replace("_", " ")
                .title()
            ),

            key="phylogenetic_selected_report",
        )

        if selected.suffix.lower() == ".log":

            content = load_log(
                selected,

                last_lines=300,
            )

        else:

            content = load_text(
                selected
            )

        with st.container(
            height=520,

            border=True,
        ):

            st.code(
                content,

                language=(
                    "json"

                    if selected.suffix.lower() == ".json"

                    else "text"
                ),
            )

        st.download_button(
            "Download Report",

            data=load_bytes(selected),

            file_name=selected.name,

            mime=(
                "application/json"

                if selected.suffix.lower() == ".json"

                else "text/plain"
            ),

            icon=":material/download:",

            key="phylogenetic_download_report",
        )

    else:

        paths = discover_phylogenetic_tables()

        root = Path(
            resolve_path(TABLE_ROOT)
        )

        if not paths:

            st.info(
                "No exported tables available."
            )

            return

        st.caption(
            f"{len(paths)} exported CSV tables available."
        )

        selected = st.selectbox(
            "Select result table",

            options=paths,

            format_func=lambda path: (
                path.relative_to(root).as_posix()
            ),

            key="phylogenetic_exported_table",
        )

        data = prepare_phylogenetic_data(
            load_csv(selected)
        )

        filters = [
            column

            for column in [
                "variant",
                "method",
                "distance_model",
                "status",
                "comparison_type",
            ]

            if column in data.columns
        ]

        render_interactive_table(
            data,

            key=f"phylogenetic_export_{selected.stem}",

            title=(
                selected.stem
                .replace("_", " ")
                .title()
            ),

            filter_columns=filters,

            filename=selected.name,

            height=450,

            precision=6,
        )

        st.download_button(
            "Download Original CSV",

            data=load_bytes(selected),

            file_name=selected.name,

            mime="text/csv",

            icon=":material/download:",

            key="phylogenetic_original_csv_download",
        )


# ============================================================
# MAIN PHYLOGENETIC PAGE
# ============================================================

def render_phylogenetic() -> None:
    """Render the complete phylogenetic analysis dashboard page."""

    render_phylogenetic_header()

    try:

        tables = load_phylogenetic_tables()

        summary = load_phylogenetic_summary()

        tree_paths = [
            Path(path)
            for path in list_trees()
        ]

        metrics = calculate_phylogenetic_metrics(
            summary,

            tables["bootstrap_replicates"],

            tree_paths,
        )

    except Exception as exc:

        st.error(
            f"Phylogenetic results could not be loaded: {exc}"
        )

        return

    render_phylogenetic_metrics(
        metrics
    )

    st.divider()

    (
        overview_tab,

        conservation_tab,

        distance_tab,

        trees_tab,

        bootstrap_tab,

        comparison_tab,

        figures_tab,

        reports_tab,
    ) = st.tabs([
        "Phylogenetic Overview",

        "Conserved Regions",

        "Genetic Distances",

        "Phylogenetic Trees",

        "Bootstrap Analysis",

        "Tree Comparison",

        "Figures",

        "Reports",
    ])

    with overview_tab:

        render_phylogenetic_overview(
            tables,

            metrics,
        )

    with conservation_tab:

        render_conservation_tab(
            tables,

            metrics,
        )

    with distance_tab:

        render_genetic_distances_tab(
            tables
        )

    with trees_tab:

        render_phylogenetic_trees_tab(
            tree_paths,

            tables,
        )

    with bootstrap_tab:

        render_bootstrap_tab(
            tables
        )

    with comparison_tab:

        render_tree_comparison_tab(
            tables
        )

    with figures_tab:

        render_phylogenetic_figures()

    with reports_tab:

        render_phylogenetic_reports()


# ============================================================
# ALTERNATIVE PAGE ENTRY POINT
# ============================================================

def render_phylogenetic_page() -> None:
    """Render the phylogenetic analysis page."""

    render_phylogenetic()