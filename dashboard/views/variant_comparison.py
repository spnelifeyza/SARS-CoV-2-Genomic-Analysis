"""Variant comparison page for the GenomeLab dashboard."""

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from dashboard.data_loader import load_csv
from dashboard.components.charts import get_variant_color
from dashboard.components.tables import render_interactive_table


# ============================================================
# CONSTANTS
# ============================================================

VARIANTS = [
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

LINEAGES = {
    "Alpha": "B.1.1.7",
    "Beta": "B.1.351",
    "Gamma": "P.1",
    "Delta": "B.1.617.2",
    "Omicron": "BA.1",
}

VARIANT_COLORS = {
    variant: get_variant_color(variant)
    for variant in VARIANTS
}

MUTATION_COLORS = {
    "Substitutions": "#AE9ACB",
    "Insertions": "#94B6A6",
    "Deletions": "#D89AB5",
}

PROFILE_SCOPES = {
    "Whole Genome - Nucleotide": "nucleotide",
    "Whole Genome - Amino Acid": "amino_acid",
    "Spike - Nucleotide": "spike_nucleotide",
    "Spike - Amino Acid": "spike_amino_acid",
    "RBD - Nucleotide": "rbd_nucleotide",
}

DISTANCE_MODELS = {
    "p-Distance": "p_distance",
    "Jukes-Cantor": "jukes_cantor",
}

TABLE_ROOT = Path("results/tables")

TABLE_FILES = {
    "preprocessing": (
        TABLE_ROOT
        / "preprocessing/variant_statistics.csv"
    ),

    "alignment": (
        TABLE_ROOT
        / "alignment/variant_alignment_statistics.csv"
    ),

    "mutation": (
        TABLE_ROOT
        / "mutation/statistics/variant_statistics.csv"
    ),

    "reference_distance": (
        TABLE_ROOT
        / "phylogenetic/statistics/reference_variant_statistics.csv"
    ),

    "variant_distance": (
        TABLE_ROOT
        / "phylogenetic/statistics/variant_distance_statistics.csv"
    ),
}


# ============================================================
# DATA LOADING
# ============================================================

def normalize_variant(value):
    """Normalize a variant name."""

    return str(value).strip().title()


def normalize_variant_column(
    data: pd.DataFrame,
    column: str,
) -> pd.DataFrame:
    """Normalize variant labels in a dataframe."""

    result = data.copy()

    result[column] = (
        result[column]
        .map(normalize_variant)
    )

    return result


def load_comparison_tables():
    """Load the main cross-stage comparison tables."""

    return {
        name: load_csv(path)
        for name, path in TABLE_FILES.items()
    }


def load_profile_tables(scope: str):
    """Load profile, summary and pairwise comparison tables."""

    if scope not in PROFILE_SCOPES.values():
        raise ValueError(
            f"Unsupported profile scope: {scope}"
        )

    directory = TABLE_ROOT / "mutation/comparison"

    return {
        "profiles": load_csv(
            directory / f"{scope}_profiles.csv"
        ),

        "summary": load_csv(
            directory / f"{scope}_variant_summary.csv"
        ),

        "pairwise": load_csv(
            directory / f"{scope}_pairwise.csv"
        ),
    }


# ============================================================
# COMPARISON DATA PREPARATION
# ============================================================

def prepare_variant_summary(
    tables: dict,
) -> pd.DataFrame:
    """Combine data from the main analysis stages."""

    preprocessing = tables["preprocessing"][
        [
            "variant",
            "genome_count",
            "length_mean",
            "gc_content_mean",
            "n_percentage_mean",
            "ambiguous_percentage_mean",
        ]
    ].copy()

    preprocessing = preprocessing.rename(
        columns={
            "variant": "Variant",
            "genome_count": "Genome Count",
            "length_mean": "Mean Genome Length",
            "gc_content_mean": "Mean GC Content",
            "n_percentage_mean": "Mean N Content",
            "ambiguous_percentage_mean": (
                "Mean Ambiguous Content"
            ),
        }
    )

    preprocessing = normalize_variant_column(
        preprocessing,
        "Variant",
    )

    preprocessing = preprocessing[
        preprocessing["Variant"].isin(VARIANTS)
    ]

    alignment = tables["alignment"][
        [
            "Variant",
            "NW_Mean_Score",
            "NW_Mean_Identity",
            "SW_Mean_Score",
            "SW_Mean_Identity",
            "DP_Mean_Rate",
            "NW_Mean_Mismatches",
        ]
    ].copy()

    alignment = normalize_variant_column(
        alignment,
        "Variant",
    )

    mutation = tables["mutation"][
        [
            "Variant",
            "Total_Mutations",
            "Unique_Mutations",
            "Mean_Mutations",
            "Substitution_Count",
            "Insertion_Count",
            "Deletion_Count",
            "Spike_Mutations",
            "RBD_Mutations",
            "Mutations_Per_Kb_Per_Genome",
        ]
    ].copy()

    mutation = normalize_variant_column(
        mutation,
        "Variant",
    )

    result = preprocessing.merge(
        alignment,
        on="Variant",
        how="inner",
        validate="one_to_one",
    )

    result = result.merge(
        mutation,
        on="Variant",
        how="inner",
        validate="one_to_one",
    )

    if set(result["Variant"]) != set(VARIANTS):
        raise ValueError(
            "Incomplete variant comparison data."
        )

    reference = tables["reference_distance"].copy()

    reference = normalize_variant_column(
        reference,
        "variant",
    )

    for model, column in [
        ("p_distance", "Mean p-Distance"),
        ("jukes_cantor", "Mean JC Distance"),
    ]:

        model_data = reference[
            reference["distance_model"] == model
        ][["variant", "mean"]]

        model_data = model_data.rename(
            columns={
                "variant": "Variant",
                "mean": column,
            }
        )

        result = result.merge(
            model_data,
            on="Variant",
            how="left",
            validate="one_to_one",
        )

    result["Lineage"] = result["Variant"].map(
        LINEAGES
    )

    result = result.set_index("Variant")

    result = result.reindex(VARIANTS)

    return result.reset_index()


def filter_variants(
    data: pd.DataFrame,
    selected: list,
    column: str = "Variant",
) -> pd.DataFrame:
    """Return records for the selected variants."""

    result = normalize_variant_column(
        data,
        column,
    )

    return result[
        result[column].isin(selected)
    ].copy()


def build_pairwise_matrix(
    data: pd.DataFrame,
    selected: list,
    column_a: str,
    column_b: str,
    value_column: str,
    diagonal=None,
) -> pd.DataFrame:
    """Build a symmetric matrix from pairwise records."""

    matrix = pd.DataFrame(
        np.nan,

        index=selected,

        columns=selected,

        dtype=float,
    )

    if diagonal is not None:

        for variant in selected:

            matrix.loc[
                variant,
                variant,
            ] = diagonal

    for _, row in data.iterrows():

        variant_a = normalize_variant(
            row[column_a]
        )

        variant_b = normalize_variant(
            row[column_b]
        )

        if (
            variant_a not in selected
            or variant_b not in selected
        ):
            continue

        value = row[value_column]

        if pd.isna(value):
            continue

        matrix.loc[
            variant_a,
            variant_b,
        ] = float(value)

        matrix.loc[
            variant_b,
            variant_a,
        ] = float(value)

    return matrix


# ============================================================
# CHART STYLES
# ============================================================

def style_chart(
    fig,
    height=380,
):
    """Apply the GenomeLab comparison chart style."""

    fig.update_layout(
        height=height,

        paper_bgcolor="rgba(0,0,0,0)",

        plot_bgcolor="rgba(0,0,0,0)",

        font=dict(
            family="Poppins, sans-serif",
            color="#51465A",
            size=12,
        ),

        title=dict(
            x=0.02,
            xanchor="left",
            font=dict(
                size=16,
                color="#463E50",
            ),
        ),

        margin=dict(
            l=45,
            r=25,
            t=65,
            b=65,
        ),

        legend=dict(
            orientation="h",
            x=0,
            y=-0.18,
        ),

        hoverlabel=dict(
            bgcolor="#F8F6F8",
            bordercolor="#D8CDD9",
        ),

        xaxis=dict(
            showgrid=False,
        ),

        yaxis=dict(
            gridcolor="#E3DDE5",
            zeroline=False,
        ),
    )

    return fig


def create_variant_bar(
    data: pd.DataFrame,
    column: str,
    title: str,
    axis_label: str,
    decimals: int = 2,
):
    """Create a variant-colored comparison bar chart."""

    fig = px.bar(
        data,

        x="Variant",

        y=column,

        color="Variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "Variant": VARIANTS,
        },

        title=title,

        labels={
            column: axis_label,
        },
    )

    fig.update_traces(
        marker_line_width=0.5,

        marker_line_color="#FFFFFF",

        texttemplate=(
            f"%{{y:,.{decimals}f}}"
        ),

        textposition="outside",

        cliponaxis=False,

        hovertemplate=(
            f"{axis_label}: "
            f"%{{y:,.{decimals}f}}"
            "<extra></extra>"
        ),
    )

    fig.update_layout(
        showlegend=False,
        bargap=0.35,
    )

    return style_chart(fig)


def create_grouped_bar(
    data: pd.DataFrame,
    columns: dict,
    title: str,
    axis_label: str,
    colors=None,
    stacked=False,
):
    """Create grouped or stacked comparison bars."""

    renamed = data.rename(
        columns=columns
    )

    chart_data = renamed.melt(
        id_vars=["Variant"],

        value_vars=list(
            columns.values()
        ),

        var_name="Measure",

        value_name="Value",
    )

    fig = px.bar(
        chart_data,

        x="Variant",

        y="Value",

        color="Measure",

        barmode=(
            "stack" if stacked
            else "group"
        ),

        color_discrete_map=(
            colors or {}
        ),

        color_discrete_sequence=[
            "#AE9ACB",
            "#D89AB5",
            "#94B6A6",
            "#DFB28D",
        ],

        category_orders={
            "Variant": VARIANTS,
        },

        title=title,

        labels={
            "Value": axis_label,
            "Measure": "",
        },
    )

    return style_chart(
        fig,
        height=420,
    )


def create_comparison_heatmap(
    matrix: pd.DataFrame,
    title: str,
    decimals=3,
    similarity=False,
):
    """Create a labeled pairwise comparison heatmap."""

    values = matrix.to_numpy(
        dtype=float
    )

    labels = [
        [
            (
                ""
                if np.isnan(value)
                else f"{value:.{decimals}f}"
            )

            for value in row
        ]

        for row in values
    ]

    fig = go.Figure(
        go.Heatmap(
            z=values,

            x=matrix.columns.tolist(),

            y=matrix.index.tolist(),

            text=labels,

            texttemplate="%{text}",

            textfont=dict(
                size=12,
            ),

            colorscale=[
                [0, "#F5F0F6"],
                [0.35, "#DDCDE7"],
                [0.7, "#B49ACB"],
                [1, "#806393"],
            ],

            zmin=0,

            zmax=(
                1 if similarity
                else None
            ),

            xgap=2,
            ygap=2,

            hoverongaps=False,

            hovertemplate=(
                "%{y} / %{x}<br>"
                f"Value: %{{z:.{decimals}f}}"
                "<extra></extra>"
            ),
        )
    )

    fig.update_layout(
        title=title,
    )

    fig = style_chart(
        fig,
        height=max(
            410,
            len(matrix) * 65 + 120,
        ),
    )

    fig.update_yaxes(
        autorange="reversed",
    )

    return fig


def show_chart(fig, key: str):
    """Render an interactive Plotly chart."""

    st.plotly_chart(
        fig,

        width="stretch",

        key=key,

        config={
            "displaylogo": False,
            "responsive": True,
        },
    )


# ============================================================
# PAGE HEADER
# ============================================================

def render_header():
    """Render the page header."""

    st.html(
        """
        <div class="page-header">

            <h1>Variant Comparison</h1>

            <p>
                Compare genomic characteristics, alignment
                results, mutation profiles and genetic
                relationships across SARS-CoV-2 variants.
            </p>

        </div>
        """
    )


# ============================================================
# GLOBAL VARIANT FILTER
# ============================================================

def render_variant_filter():
    """Render the shared variant selection controls."""

    st.subheader("Select Variants")

    selected = st.multiselect(
        "Variants included in the comparison",

        options=VARIANTS,

        default=VARIANTS,

        key="comparison_selected_variants",
    )

    return [
        variant

        for variant in VARIANTS

        if variant in selected
    ]


# ============================================================
# METRIC CARDS
# ============================================================

def render_summary_metrics(
    data: pd.DataFrame,
):
    """Render key comparative statistics."""

    columns = st.columns(4)

    columns[0].metric(
        "Selected Variants",
        len(data),
    )

    columns[1].metric(
        "Query Genomes",
        int(
            data["Genome Count"].sum()
        ),
    )

    columns[2].metric(
        "Mutation Events",
        f'{data["Total_Mutations"].sum():,.0f}',
    )

    columns[3].metric(
        "Mutations per Genome",

        (
            f'{data["Total_Mutations"].sum() / data["Genome Count"].sum():.2f}'
        ),
    )


# ============================================================
# TAB 1 - COMPARATIVE OVERVIEW
# ============================================================

def render_overview_tab(
    data: pd.DataFrame,
):
    """Render the cross-stage overview."""

    st.subheader(
        "Comparative Overview"
    )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "Total_Mutations",

                "Total Mutation Events",

                "Mutation Events",

                decimals=0,
            ),

            "comparison_overview_mutations",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "NW_Mean_Identity",

                "Mean Global RBD Identity",

                "Identity (%)",

                decimals=3,
            ),

            "comparison_overview_identity",
        )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "Mean Genome Length",

                "Mean Genome Length",

                "Length (bp)",

                decimals=1,
            ),

            "comparison_overview_length",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "Mean p-Distance",

                "Mean Genetic Distance from Reference",

                "p-Distance",

                decimals=6,
            ),

            "comparison_overview_distance",
        )

    display_columns = {
        "Variant": "Variant",
        "Lineage": "Lineage",
        "Genome Count": "Genome Count",
        "Mean Genome Length": "Mean Length (bp)",
        "Mean GC Content": "GC Content (%)",
        "NW_Mean_Identity": "NW Identity (%)",
        "SW_Mean_Identity": "SW Identity (%)",
        "Total_Mutations": "Mutation Events",
        "Unique_Mutations": "Unique Mutations",
        "Mean_Mutations": "Mean Mutations",
        "Mean p-Distance": "Mean p-Distance",
        "Mean JC Distance": "Mean JC Distance",
    }

    display = data[
        list(display_columns)
    ].rename(
        columns=display_columns
    )

    render_interactive_table(
        display,

        key="comparison_overview_table",

        title="Integrated Variant Statistics",

        filename="variant_comparison_overview.csv",

        precision=6,
    )

    st.info(
        "Alignment identity values describe the Spike RBD "
        "region, while mutation statistics and genetic "
        "distances describe whole-genome analysis."
    )


# ============================================================
# TAB 2 - GENOME CHARACTERISTICS
# ============================================================

def render_genome_tab(
    data: pd.DataFrame,
):
    """Compare preprocessing statistics."""

    st.subheader(
        "Genome Characteristics"
    )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "Mean Genome Length",

                "Average Genome Length",

                "Length (bp)",

                decimals=1,
            ),

            "comparison_genome_length",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "Mean GC Content",

                "Average GC Content",

                "GC Content (%)",

                decimals=3,
            ),

            "comparison_genome_gc",
        )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "Mean N Content",

                "Average N Content",

                "N Content (%)",

                decimals=4,
            ),

            "comparison_genome_n",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "Mean Ambiguous Content",

                "Average Ambiguous Nucleotide Content",

                "Ambiguous Content (%)",

                decimals=4,
            ),

            "comparison_genome_ambiguous",
        )

    render_interactive_table(
        data[
            [
                "Variant",
                "Lineage",
                "Genome Count",
                "Mean Genome Length",
                "Mean GC Content",
                "Mean N Content",
                "Mean Ambiguous Content",
            ]
        ],

        key="comparison_genome_table",

        title="Genome Characteristic Statistics",

        filename="variant_genome_characteristics.csv",

        precision=4,
    )


# ============================================================
# TAB 3 - ALIGNMENT COMPARISON
# ============================================================

def render_alignment_tab(
    data: pd.DataFrame,
):
    """Compare regional alignment results."""

    st.subheader(
        "Alignment Comparison"
    )

    st.caption(
        "Needleman-Wunsch, Smith-Waterman and Dot Plot "
        "results for the Spike receptor-binding domain."
    )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_grouped_bar(
                data,

                {
                    "NW_Mean_Identity": (
                        "Needleman-Wunsch"
                    ),

                    "SW_Mean_Identity": (
                        "Smith-Waterman"
                    ),
                },

                "Mean Alignment Identity",

                "Identity (%)",
            ),

            "comparison_alignment_identity",
        )

    with right:

        show_chart(
            create_grouped_bar(
                data,

                {
                    "NW_Mean_Score": (
                        "Needleman-Wunsch"
                    ),

                    "SW_Mean_Score": (
                        "Smith-Waterman"
                    ),
                },

                "Mean Alignment Score",

                "Alignment Score",
            ),

            "comparison_alignment_score",
        )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "DP_Mean_Rate",

                "Mean Dot Plot Match Rate",

                "Match Rate (%)",

                decimals=2,
            ),

            "comparison_alignment_dotplot",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "NW_Mean_Mismatches",

                "Mean Global Alignment Mismatches",

                "Mismatches",

                decimals=2,
            ),

            "comparison_alignment_mismatches",
        )

    render_interactive_table(
        data[
            [
                "Variant",
                "NW_Mean_Score",
                "NW_Mean_Identity",
                "SW_Mean_Score",
                "SW_Mean_Identity",
                "DP_Mean_Rate",
                "NW_Mean_Mismatches",
            ]
        ],

        key="comparison_alignment_table",

        title="Variant Alignment Statistics",

        filename="variant_alignment_comparison.csv",
    )


# ============================================================
# TAB 4 - MUTATION COMPARISON
# ============================================================

def render_mutation_tab(
    data: pd.DataFrame,
):
    """Compare mutation burden and mutation types."""

    st.subheader(
        "Mutation Comparison"
    )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_variant_bar(
                data,

                "Total_Mutations",

                "Total Mutation Events",

                "Mutation Events",

                decimals=0,
            ),

            "comparison_mutation_total",
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "Mean_Mutations",

                "Mean Mutation Events per Genome",

                "Mutation Events",

                decimals=1,
            ),

            "comparison_mutation_mean",
        )

    show_chart(
        create_grouped_bar(
            data,

            {
                "Substitution_Count": "Substitutions",
                "Insertion_Count": "Insertions",
                "Deletion_Count": "Deletions",
            },

            "Mutation Type Distribution",

            "Mutation Events",

            colors=MUTATION_COLORS,

            stacked=True,
        ),

        "comparison_mutation_types",
    )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_grouped_bar(
                data,

                {
                    "Spike_Mutations": "Spike",
                    "RBD_Mutations": "RBD",
                },

                "Spike and RBD Mutation Events",

                "Mutation Events",
            ),

            "comparison_mutation_regions",
        )

        st.caption(
            "RBD is a subregion of Spike. "
            "These counts are not additive."
        )

    with right:

        show_chart(
            create_variant_bar(
                data,

                "Mutations_Per_Kb_Per_Genome",

                "Mutation Density",

                "Events per kb per Genome",

                decimals=3,
            ),

            "comparison_mutation_density",
        )

    render_interactive_table(
        data[
            [
                "Variant",
                "Total_Mutations",
                "Unique_Mutations",
                "Mean_Mutations",
                "Substitution_Count",
                "Insertion_Count",
                "Deletion_Count",
                "Spike_Mutations",
                "RBD_Mutations",
                "Mutations_Per_Kb_Per_Genome",
            ]
        ],

        key="comparison_mutation_table",

        title="Variant Mutation Statistics",

        filename="variant_mutation_comparison.csv",
    )

    st.caption(
        "Unique mutation counts are calculated separately "
        "for each variant. The same mutation may occur in "
        "multiple variants."
    )


# ============================================================
# TAB 5 - MUTATION PROFILES
# ============================================================

def render_profiles_tab(
    selected: list,
):
    """Compare mutation sets and frequencies."""

    st.subheader(
        "Mutation Profiles"
    )

    scope_label = st.selectbox(
        "Analysis Scope",

        options=list(
            PROFILE_SCOPES
        ),

        key="comparison_profile_scope",
    )

    scope = PROFILE_SCOPES[
        scope_label
    ]

    tables = load_profile_tables(
        scope
    )

    summary = filter_variants(
        tables["summary"],
        selected,
    )

    show_chart(
        create_grouped_bar(
            summary,

            {
                "Observed_Mutations": "Observed",

                "Variant_Specific_Mutations": (
                    "Variant-Specific"
                ),

                "Characteristic_Mutations": (
                    "Characteristic"
                ),

                "Shared_Mutations": "Shared",
            },

            "Mutation Profile Summary",

            "Unique Mutations",
        ),

        "comparison_profile_summary",
    )

    st.caption(
        "Characteristic mutations can overlap with "
        "other classification categories. "
        "Profile categories are calculated using "
        "the original five-variant dataset."
    )

    profiles = tables["profiles"].copy()

    carrier_columns = [
        f"{variant.lower()}_Carrier_Count"

        for variant in selected
    ]

    profiles = profiles[
        profiles[carrier_columns]
        .gt(0)
        .any(axis=1)
    ].copy()

    left, right = st.columns(2)

    with left:

        profile_type = st.selectbox(
            "Profile Type",

            options=[
                "All",
                "universal",
                "variant_specific",
                "shared",
            ],

            key="comparison_profile_type",
        )

    with right:

        frequency_label = st.selectbox(
            "Frequency Measure",

            options=[
                "Callable Frequency",
                "Raw Frequency",
            ],

            key="comparison_profile_frequency",
        )

    if profile_type != "All":

        profiles = profiles[
            profiles["Profile_Type"]
            == profile_type
        ].copy()

    characteristic_only = st.checkbox(
        "Show characteristic mutations only",

        key="comparison_characteristic_only",
    )

    if characteristic_only:

        characteristic = (
            profiles["Is_Characteristic"]
            .astype(str)
            .str.lower()
            .isin(["true", "1"])
        )

        profiles = profiles[
            characteristic
        ].copy()

    frequency_suffix = (
        "Callable_Frequency"

        if frequency_label == "Callable Frequency"

        else "Raw_Frequency"
    )

    frequency_columns = [
        f"{variant.lower()}_{frequency_suffix}"

        for variant in selected
    ]

    if scope.endswith("amino_acid"):

        identifier_columns = [
            "Gene",
            "Amino_Acid_Change",
            "Mutation_Effect",
        ]

    else:

        identifier_columns = [
            "Mutation_ID",
            "Mutation_Type",
            "Reference_Start",
        ]

    display_columns = (
        identifier_columns

        + [
            "Profile_Type",
            "Specific_Variant",
            "Is_Characteristic",
            "Characteristic_Variant",
        ]

        + frequency_columns
    )

    display = profiles[
        display_columns
    ].copy()

    display = display.rename(
        columns={
            column: (
                f"{variant} Frequency (%)"
            )

            for variant, column in zip(
                selected,
                frequency_columns,
            )
        }
    )

    st.metric(
        "Matching Mutation Profiles",
        len(display),
    )

    if not display.empty:

        render_interactive_table(
            display,

            key="comparison_profile_table",

            title="Mutation Profile Explorer",

            filename=f"{scope}_comparison_profiles.csv",

            filter_columns=[
                "Profile_Type",
                "Specific_Variant",
            ],
        )

    else:

        st.info(
            "No mutation profiles match these filters."
        )

    pairwise = tables["pairwise"].copy()

    pairwise = normalize_variant_column(
        pairwise,
        "Variant_A",
    )

    pairwise = normalize_variant_column(
        pairwise,
        "Variant_B",
    )

    pairwise = pairwise[
        pairwise["Variant_A"].isin(selected)

        & pairwise["Variant_B"].isin(selected)
    ].copy()

    if len(selected) >= 2:

        matrix = build_pairwise_matrix(
            pairwise,

            selected,

            "Variant_A",

            "Variant_B",

            "Jaccard_Similarity",

            diagonal=1.0,
        )

        show_chart(
            create_comparison_heatmap(
                matrix,

                "Pairwise Jaccard Similarity",

                decimals=3,

                similarity=True,
            ),

            "comparison_profile_jaccard",
        )

        st.caption(
            "Jaccard similarity compares observed "
            "mutation sets. A value of 1 indicates "
            "identical sets; 0 indicates no shared "
            "mutations. Unknown observations are handled "
            "by the original comparison pipeline."
        )

        render_interactive_table(
            pairwise,

            key="comparison_profile_pairwise_table",

            title="Pairwise Mutation Comparison",

            filename=f"{scope}_pairwise_comparison.csv",
        )

    else:

        st.info(
            "Select at least two variants to view "
            "pairwise mutation comparisons."
        )


# ============================================================
# TAB 6 - GENETIC RELATIONSHIPS
# ============================================================

def render_genetic_tab(
    tables: dict,
    selected: list,
):
    """Compare whole-genome genetic distances."""

    st.subheader(
        "Genetic Relationships"
    )

    model_label = st.selectbox(
        "Genetic Distance Model",

        options=list(
            DISTANCE_MODELS
        ),

        key="comparison_distance_model",
    )

    model = DISTANCE_MODELS[
        model_label
    ]

    reference = tables[
        "reference_distance"
    ].copy()

    reference = reference[
        reference["distance_model"] == model
    ]

    reference = filter_variants(
        reference,

        selected,

        column="variant",
    )

    reference = reference.rename(
        columns={
            "variant": "Variant",
            "mean": "Mean Distance",
        }
    )

    show_chart(
        create_variant_bar(
            reference,

            "Mean Distance",

            "Mean Genetic Distance from Reference",

            "Genetic Distance",

            decimals=6,
        ),

        "comparison_genetic_reference",
    )

    distance = tables[
        "variant_distance"
    ].copy()

    distance = distance[
        distance["distance_model"] == model
    ]

    distance = normalize_variant_column(
        distance,

        "variant_a",
    )

    distance = normalize_variant_column(
        distance,

        "variant_b",
    )

    distance = distance[
        distance["variant_a"].isin(selected)

        & distance["variant_b"].isin(selected)
    ].copy()

    matrix = build_pairwise_matrix(
        distance,

        selected,

        "variant_a",

        "variant_b",

        "mean",
    )

    show_chart(
        create_comparison_heatmap(
            matrix,

            f"Mean Variant Genetic Distance - {model_label}",

            decimals=6,
        ),

        "comparison_genetic_matrix",
    )

    st.caption(
        "Off-diagonal cells represent mean distances "
        "between variants. Diagonal cells show within-"
        "variant mean distances when available."
    )

    render_interactive_table(
        reference,

        key="comparison_reference_distance_table",

        title="Reference Distance Statistics",

        filename=f"{model}_reference_comparison.csv",

        precision=6,
    )

    render_interactive_table(
        distance,

        key="comparison_genetic_distance_table",

        title="Within- and Between-Variant Distances",

        filename=f"{model}_variant_distances.csv",

        precision=6,
    )


# ============================================================
# MAIN PAGE RENDERER
# ============================================================

def render_variant_comparison():
    """Render the complete variant comparison dashboard."""

    render_header()

    try:

        tables = load_comparison_tables()

        summary = prepare_variant_summary(
            tables
        )

    except (
        FileNotFoundError,
        KeyError,
        ValueError,
        pd.errors.ParserError,
    ) as error:

        st.error(
            f"Unable to load variant comparison data: "
            f"{error}"
        )

        return

    selected = render_variant_filter()

    if not selected:

        st.warning(
            "Select at least one variant "
            "to continue."
        )

        return

    data = filter_variants(
        summary,

        selected,
    )

    render_summary_metrics(
        data
    )

    st.divider()

    tabs = st.tabs(
        [
            "Comparative Overview",

            "Genome Characteristics",

            "Alignment Comparison",

            "Mutation Comparison",

            "Mutation Profiles",

            "Genetic Relationships",
        ]
    )

    with tabs[0]:

        render_overview_tab(
            data
        )

    with tabs[1]:

        render_genome_tab(
            data
        )

    with tabs[2]:

        render_alignment_tab(
            data
        )

    with tabs[3]:

        render_mutation_tab(
            data
        )

    with tabs[4]:

        render_profiles_tab(
            selected
        )

    with tabs[5]:

        render_genetic_tab(
            tables,

            selected,
        )