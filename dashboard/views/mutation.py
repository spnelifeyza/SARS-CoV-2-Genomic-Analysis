"""Mutation analysis page for the GenomeLab dashboard."""

from pathlib import Path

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

from dashboard.data_loader import (
    resolve_path,
    load_csv,
    load_json,
    load_text,
    load_bytes,
    load_log,
)

from dashboard.components.tables import (
    render_interactive_table,
)


# ============================================================
# CONFIGURATION
# ============================================================

TABLE_ROOT = Path("results/tables/mutation")
FIGURE_ROOT = Path("results/figures/mutation")
REPORT_ROOT = Path("results/reports/mutation")

VARIANT_ORDER = [
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

GROUP_OPTIONS = [
    "all",
    "alpha",
    "beta",
    "gamma",
    "delta",
    "omicron",
]

TABLE_FILES = {
    "events": "mutation_events.csv",

    "annotated": "annotated_mutations.csv",

    "amino_acid": "amino_acid_effects.csv",

    "coordinates": "coordinate_mapping.csv",

    "sequence_columns": "sequence_column_statistics.csv",

    "nucleotide_frequency": "nucleotide_frequencies.csv",

    "amino_acid_frequency": "amino_acid_frequencies.csv",

    "genomes": "statistics/genome_statistics.csv",

    "variants": "statistics/variant_statistics.csv",

    "types": "statistics/mutation_type_statistics.csv",

    "regions": "statistics/region_statistics.csv",

    "proteins": "statistics/protein_statistics.csv",

    "effects": "statistics/amino_acid_effect_statistics.csv",

    "spectrum": "statistics/substitution_spectrum.csv",

    "titv": "statistics/titv_statistics.csv",

    "frequency_statistics": "statistics/frequency_statistics.csv",

    "comparison_statistics": "statistics/comparison_statistics.csv",
}

PROFILE_SCOPES = {
    "All Nucleotide Mutations": "nucleotide",

    "All Amino Acid Changes": "amino_acid",

    "Spike Nucleotide Mutations": "spike_nucleotide",

    "RBD Nucleotide Mutations": "rbd_nucleotide",

    "Spike Amino Acid Changes": "spike_amino_acid",
}

EFFECT_COLORS = {
    "synonymous": "#92B5A4",
    "missense": "#AC95C8",
    "stop_gain": "#C45B78",
    "stop_loss": "#B88636",
    "inframe_insertion": "#91ADC8",
    "inframe_deletion": "#DFB28D",
    "complex": "#D89AB5",
    "non_coding": "#9CA3AF",
}

PROFILE_COLORS = {
    "universal": "#92B5A4",
    "common": "#91ADC8",
    "shared": "#D89AB5",
    "variant_specific": "#AC95C8",
    "unobserved": "#9CA3AF",
}

HEATMAP_COLORS = [
    [0.0, "#F7F2F7"],
    [0.25, "#E8D8EB"],
    [0.50, "#CFB6D7"],
    [0.75, "#AA85B9"],
    [1.0, "#765886"],
]


# ============================================================
# DATA LOADING
# ============================================================

def load_mutation_table(filename: str) -> pd.DataFrame:
    """Load an exported mutation result table."""

    return load_csv(
        TABLE_ROOT / filename
    )


def load_mutation_tables() -> dict:
    """Load the core mutation analysis tables."""

    return {
        key: load_mutation_table(filename)
        for key, filename in TABLE_FILES.items()
    }


def load_mutation_dashboard_summary() -> dict:
    """Load the exported mutation analysis summary."""

    return load_json(
        TABLE_ROOT / "summary.json"
    )


def load_profile_tables(scope: str) -> dict:
    """Load profile, variant summary and pairwise comparison tables."""

    if scope not in PROFILE_SCOPES.values():

        raise ValueError(
            f"Unknown mutation profile scope: {scope}"
        )

    return {
        "profiles": load_mutation_table(
            f"comparison/{scope}_profiles.csv"
        ),

        "variants": load_mutation_table(
            f"comparison/{scope}_variant_summary.csv"
        ),

        "pairwise": load_mutation_table(
            f"comparison/{scope}_pairwise.csv"
        ),
    }


# ============================================================
# DISPLAY FORMATTING
# ============================================================

def prepare_mutation_data(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """Prepare a display copy without modifying the source data."""

    result = data.copy()

    variant_columns = [
        "Variant",
        "Variant_A",
        "Variant_B",
        "Specific_Variant",
        "Characteristic_Variant",
    ]

    for column in variant_columns:

        if column in result.columns:

            result[column] = result[column].map(
                lambda value: (
                    str(value).title()
                    if pd.notna(value)
                    else value
                )
            )

    return result


def format_group_name(group: str) -> str:
    """Return a readable analysis group name."""

    if group == "all":

        return "All Genomes"

    return group.title()


def select_analysis_group(
    data: pd.DataFrame,
    key: str,
) -> tuple[str, pd.DataFrame]:
    """Select an existing exported analysis group."""

    available = [
        group
        for group in GROUP_OPTIONS
        if group in data["Group"].dropna().unique()
    ]

    if not available:

        raise ValueError(
            "No analysis groups found."
        )

    group = st.selectbox(
        "Analysis group",

        options=available,

        format_func=format_group_name,

        key=key,
    )

    selected = data.loc[
        data["Group"] == group
    ].copy()

    return group, selected


# ============================================================
# PAGE HEADER
# ============================================================

def render_mutation_header() -> None:
    """Render the mutation analysis page header."""

    st.html(
        """
        <div class="page-header">
            <h1>Mutation Analysis</h1>
            <p>
                Explore nucleotide mutations, genomic regions,
                amino acid effects, frequencies and variant profiles.
            </p>
        </div>
        """
    )


# ============================================================
# SUMMARY METRICS
# ============================================================

def calculate_mutation_metrics(
    summary: dict,
) -> dict:
    """Read summary metrics from the exported JSON file."""

    dataset = summary["Dataset_Summary"]
    mutations = summary["Mutation_Summary"]
    descriptive = summary["Descriptive_Statistics"]
    amino_acid = summary["Amino_Acid_Summary"]

    return {
        "genomes": int(
            dataset["Query_Genomes"]
        ),

        "variants": int(
            dataset["Variant_Count"]
        ),

        "total_events": int(
            mutations["Total_Mutation_Events"]
        ),

        "unique_mutations": int(
            mutations["Unique_Mutations"]
        ),

        "substitutions": int(
            mutations["Substitution_Count"]
        ),

        "insertions": int(
            mutations["Insertion_Count"]
        ),

        "deletions": int(
            mutations["Deletion_Count"]
        ),

        "coding": int(
            mutations["Coding_Mutations"]
        ),

        "non_coding": int(
            mutations["Non_Coding_Mutations"]
        ),

        "mixed": int(
            mutations.get(
                "Mixed_Region_Mutations",
                0,
            )
        ),

        "mean_mutations": float(
            descriptive["Mean"]
        ),

        "effect_records": int(
            amino_acid["Total_Effect_Records"]
        ),

        "unique_aa_changes": int(
            amino_acid["Unique_AA_Changes"]
        ),
    }


def render_mutation_metrics(
    metrics: dict,
) -> None:
    """Render mutation summary metric cards."""

    c1, c2, c3, c4 = st.columns(4)

    c1.metric(
        "Mutation Events",
        f'{metrics["total_events"]:,}',
    )

    c2.metric(
        "Unique Mutations",
        metrics["unique_mutations"],
    )

    c3.metric(
        "Query Genomes",
        metrics["genomes"],
    )

    c4.metric(
        "Mean Mutations",
        f'{metrics["mean_mutations"]:.2f}',
    )

    c5, c6, c7, c8 = st.columns(4)

    c5.metric(
        "Substitutions",
        metrics["substitutions"],
    )

    c6.metric(
        "Insertions",
        metrics["insertions"],
    )

    c7.metric(
        "Deletions",
        metrics["deletions"],
    )

    c8.metric(
        "Unique AA Changes",
        metrics["unique_aa_changes"],
    )


# ============================================================
# MUTATION TYPE CHART
# ============================================================

def create_mutation_type_chart(
    data: pd.DataFrame,
):
    """Create a mutation type distribution donut chart."""

    fig = px.pie(
        data,

        names="Mutation_Type",
        values="Event_Count",

        hole=0.62,

        color="Mutation_Type",

        color_discrete_map=MUTATION_COLORS,

        title="Mutation Type Distribution",
    )

    fig.update_traces(
        textinfo="percent",

        textposition="inside",

        marker={
            "line": {
                "color": COLORS["surface"],
                "width": 2,
            }
        },
    )

    fig.update_layout(
        annotations=[
            {
                "text": (
                    f'<b>{data["Event_Count"].sum():,}</b>'
                    "<br>Events"
                ),

                "x": 0.5,
                "y": 0.5,

                "showarrow": False,

                "font": {
                    "size": 17,
                    "color": COLORS["heading"],
                },
            }
        ]
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# VARIANT MUTATION CHART
# ============================================================

def create_variant_mutation_chart(
    data: pd.DataFrame,
):
    """Display mutation event counts by variant."""

    data = prepare_mutation_data(data)

    fig = px.bar(
        data,

        x="Variant",
        y="Total_Mutations",

        color="Variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
        },

        text="Total_Mutations",

        title="Mutation Events by Variant",
    )

    fig.update_traces(
        textposition="outside",
    )

    fig.update_layout(
        showlegend=False,
        xaxis_title=None,
        yaxis_title="Mutation Events",
    )

    fig.update_yaxes(
        range=[
            0,
            data["Total_Mutations"].max() * 1.15,
        ]
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# MUTATION BREAKDOWN CHART
# ============================================================

def create_mutation_breakdown_chart(
    data: pd.DataFrame,
):
    """Compare mutation types across variants."""

    data = prepare_mutation_data(data)

    melted = data.melt(
        id_vars="Variant",

        value_vars=[
            "Substitution_Count",
            "Insertion_Count",
            "Deletion_Count",
        ],

        var_name="Mutation_Type",

        value_name="Count",
    )

    melted["Mutation_Type"] = (
        melted["Mutation_Type"]
        .str.replace("_Count", "", regex=False)
        .str.lower()
    )

    fig = px.bar(
        melted,

        x="Variant",
        y="Count",

        color="Mutation_Type",

        color_discrete_map=MUTATION_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
        },

        barmode="stack",

        title="Mutation Type Breakdown by Variant",
    )

    fig.update_layout(
        xaxis_title=None,

        yaxis_title="Mutation Events",

        legend_title_text="Mutation Type",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# GENOME DISTRIBUTION CHART
# ============================================================

def create_genome_distribution_chart(
    data: pd.DataFrame,
):
    """Compare per-genome mutation counts."""

    data = prepare_mutation_data(data)

    fig = px.box(
        data,

        x="Variant",
        y="Total_Mutations",

        color="Variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
        },

        points="all",

        hover_name="Sequence_ID",

        title="Mutation Count Distribution",
    )

    fig.update_layout(
        showlegend=False,

        xaxis_title=None,

        yaxis_title="Mutations per Genome",
    )

    fig.update_traces(
        marker={
            "size": 7,
            "opacity": 0.85,
        }
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# MUTATION OVERVIEW TAB
# ============================================================

def render_mutation_overview(
    tables: dict,
) -> None:
    """Display general mutation analysis statistics."""

    st.subheader("Mutation Distribution")

    c1, c2 = st.columns(2)

    with c1:

        st.plotly_chart(
            create_mutation_type_chart(
                tables["types"]
            ),

            width="stretch",

            key="mutation_type_chart",
        )

    with c2:

        st.plotly_chart(
            create_variant_mutation_chart(
                tables["variants"]
            ),

            width="stretch",

            key="mutation_variant_chart",
        )

    c3, c4 = st.columns(2)

    with c3:

        st.plotly_chart(
            create_mutation_breakdown_chart(
                tables["variants"]
            ),

            width="stretch",

            key="mutation_breakdown_chart",
        )

    with c4:

        st.plotly_chart(
            create_genome_distribution_chart(
                tables["genomes"]
            ),

            width="stretch",

            key="mutation_genome_distribution",
        )

    render_interactive_table(
        prepare_mutation_data(
            tables["variants"]
        ),

        key="mutation_variant_statistics",

        title="Variant Mutation Statistics",

        filter_columns=["Variant"],

        enable_pagination=False,

        filename="mutation_variant_statistics.csv",

        height=270,
    )

    with st.expander(
        "Genome-Level Mutation Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            prepare_mutation_data(
                tables["genomes"]
            ),

            key="mutation_genome_statistics",

            filter_columns=["Variant"],

            filename="mutation_genome_statistics.csv",
        )

    with st.expander(
        "Mutation Type Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            tables["types"],

            key="mutation_type_statistics",

            filter_columns=["Mutation_Type"],

            filename="mutation_type_statistics.csv",
        )


# ============================================================
# SUBSTITUTION SPECTRUM CHART
# ============================================================

def create_substitution_spectrum_chart(
    data: pd.DataFrame,
):
    """Display the exported substitution spectrum."""

    fig = px.bar(
        data,

        x="Substitution",

        y="Count",

        color="Category",

        color_discrete_map={
            "transition": "#AC95C8",
            "transversion": "#D89AB5",
        },

        title="Nucleotide Substitution Spectrum",

        text="Count",
    )

    fig.update_traces(
        textposition="outside",
    )

    fig.update_layout(
        xaxis_title="Substitution",

        yaxis_title="Event Count",

        legend_title_text="Category",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# TRANSITION / TRANSVERSION CHART
# ============================================================

def create_titv_chart(
    data: pd.DataFrame,
):
    """Display transition and transversion counts."""

    row = data.iloc[0]

    chart_data = pd.DataFrame({
        "Category": [
            "Transition",
            "Transversion",
        ],

        "Count": [
            row["Transition_Count"],
            row["Transversion_Count"],
        ],
    })

    fig = px.pie(
        chart_data,

        names="Category",

        values="Count",

        hole=0.6,

        color="Category",

        color_discrete_map={
            "Transition": "#AC95C8",
            "Transversion": "#D89AB5",
        },

        title="Transition / Transversion",
    )

    fig.update_traces(
        textinfo="percent",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# NUCLEOTIDE MUTATION TAB
# ============================================================

def render_nucleotide_tab(
    tables: dict,
) -> None:
    """Display nucleotide mutation records and substitution statistics."""

    st.subheader("Nucleotide Mutation Analysis")

    group, spectrum = select_analysis_group(
        tables["spectrum"],

        key="mutation_spectrum_group",
    )

    titv = tables["titv"].loc[
        tables["titv"]["Group"] == group
    ]

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_substitution_spectrum_chart(
                spectrum
            ),

            width="stretch",

            key="mutation_spectrum_chart",
        )

    with right:

        if not titv.empty:

            st.plotly_chart(
                create_titv_chart(titv),

                width="stretch",

                key="mutation_titv_chart",
            )

    if not titv.empty:

        row = titv.iloc[0]

        c1, c2, c3 = st.columns(3)

        c1.metric(
            "Transitions",

            int(row["Transition_Count"]),
        )

        c2.metric(
            "Transversions",

            int(row["Transversion_Count"]),
        )

        ratio = row["Ti_Tv_Ratio"]

        c3.metric(
            "Ti/Tv Ratio",

            f"{ratio:.4f}"
            if pd.notna(ratio)
            else "N/A",
        )

    st.divider()

    data = prepare_mutation_data(
        tables["annotated"]
    )

    render_interactive_table(
        data,

        key="mutation_nucleotide_records",

        title="Annotated Nucleotide Mutations",

        description=(
            "One row per recorded mutation event, including "
            "reference coordinates and genomic annotations."
        ),

        filter_columns=[
            "Variant",
            "Mutation_Type",
            "Region_Type",
        ],

        filename="annotated_mutations.csv",

        height=480,
    )

    with st.expander(
        "Original Mutation Events",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            prepare_mutation_data(
                tables["events"]
            ),

            key="mutation_original_events",

            filter_columns=[
                "Variant",
                "Mutation_Type",
            ],

            filename="mutation_events.csv",
        )


# ============================================================
# REGION DISTRIBUTION CHART
# ============================================================

def create_region_chart(
    data: pd.DataFrame,
    metric: str,
):
    """Display exported region-level descriptive statistics."""

    ordered = data.sort_values(
        metric,
        ascending=True,
    )

    fig = px.bar(
        ordered,

        x=metric,

        y="Region",

        orientation="h",

        color_discrete_sequence=[
            "#AC95C8"
        ],

        title=(
            "Mutation Events by Region"
            if metric == "Mutation_Events"
            else "Mutation Density by Region"
        ),

        hover_data=[
            "Region_Length",
            "Genome_Count",
        ],
    )

    fig.update_layout(
        yaxis_title=None,

        xaxis_title=(
            "Mutation Events"
            if metric == "Mutation_Events"
            else "Mutations per kb per Genome"
        ),
    )

    return style_plotly(
        fig,
        height=max(
            350,
            len(data) * 34 + 100,
        ),
    )


# ============================================================
# GENOMIC REGIONS TAB
# ============================================================

def render_regions_tab(
    tables: dict,
    metrics: dict,
) -> None:
    """Display genomic region annotations and mutation counts."""

    st.subheader("Genomic Region Analysis")

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Coding Events",
        metrics["coding"],
    )

    c2.metric(
        "Non-Coding Events",
        metrics["non_coding"],
    )

    c3.metric(
        "Mixed-Region Events",
        metrics["mixed"],
    )

    group, region_data = select_analysis_group(
        tables["regions"],

        key="mutation_region_group",
    )

    categories = sorted(
        region_data["Region_Category"]
        .dropna()
        .unique()
        .tolist()
    )

    left, right = st.columns(2)

    with left:

        category = st.selectbox(
            "Region category",

            options=categories,

            key="mutation_region_category",
        )

    with right:

        metric = st.selectbox(
            "Display metric",

            options=[
                "Mutation_Events",
                "Mutations_Per_Kb_Per_Genome",
            ],

            format_func=lambda value: (
                "Mutation Events"
                if value == "Mutation_Events"
                else "Mutations per kb per Genome"
            ),

            key="mutation_region_metric",
        )

    selected = region_data.loc[
        region_data["Region_Category"] == category
    ]

    if not selected.empty:

        st.plotly_chart(
            create_region_chart(
                selected,
                metric,
            ),

            width="stretch",

            key="mutation_region_chart",
        )

    st.caption(
        "Regions and subregions can overlap. Counts across "
        "overlapping annotations should not be summed as "
        "unique mutation events."
    )

    render_interactive_table(
        region_data,

        key="mutation_region_statistics",

        title="Genomic Region Statistics",

        filter_columns=[
            "Region",
            "Region_Category",
        ],

        filename=f"{group}_region_statistics.csv",
    )


# ============================================================
# AMINO ACID EFFECT CHART
# ============================================================

def create_amino_acid_effect_chart(
    data: pd.DataFrame,
):
    """Display the exported amino acid effect statistics."""

    ordered = data.sort_values(
        "Effect_Count",
        ascending=True,
    )

    fig = px.bar(
        ordered,

        x="Effect_Count",

        y="Mutation_Effect",

        color="Mutation_Effect",

        color_discrete_map=EFFECT_COLORS,

        orientation="h",

        text="Effect_Count",

        title="Annotated Mutation Effects",
    )

    fig.update_traces(
        textposition="outside",
    )

    fig.update_layout(
        showlegend=False,

        yaxis_title=None,

        xaxis_title="Effect Records",
    )

    return style_plotly(
        fig,
        height=max(
            420,
            len(data) * 34 + 100,
        ),
    )


# ============================================================
# PROTEIN STATISTICS CHART
# ============================================================

def create_protein_statistics_chart(
    data: pd.DataFrame,
):
    """Display descriptive protein-level annotation counts."""

    fig = px.bar(
        data,

        x="Gene",

        y="Effect_Records",

        color_discrete_sequence=[
            "#AC95C8"
        ],

        hover_data=[
            "Protein_ID",
            "Protein_Product",
        ],

        title="Effect Records by Gene",
    )

    fig.update_layout(
        xaxis_title="Gene",

        yaxis_title="Effect Records",
    )

    return style_plotly(
        fig,
        height=400,
    )


# ============================================================
# AMINO ACID TAB
# ============================================================

def render_amino_acid_tab(
    tables: dict,
    summary: dict,
) -> None:
    """Display amino acid annotation results."""

    st.subheader("Amino Acid Effects")

    amino_summary = summary["Amino_Acid_Summary"]

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Effect Records",

        f'{amino_summary["Total_Effect_Records"]:,}',
    )

    c2.metric(
        "Unique AA Changes",

        amino_summary["Unique_AA_Changes"],
    )

    c3.metric(
        "Unique AA Observations",

        amino_summary["Unique_AA_Observations"],
    )

    st.caption(
        "An individual nucleotide mutation may have more than "
        "one annotation record. Effect counts are not equivalent "
        "to unique nucleotide mutation counts."
    )

    _, effects = select_analysis_group(
        tables["effects"],

        key="mutation_effect_group",
    )

    st.plotly_chart(
        create_amino_acid_effect_chart(
            effects
        ),

        width="stretch",

        key="mutation_effect_chart",
    )

    st.plotly_chart(
        create_protein_statistics_chart(
            tables["proteins"]
        ),

        width="stretch",

        key="mutation_protein_chart",
    )

    data = prepare_mutation_data(
        tables["amino_acid"]
    )

    render_interactive_table(
        data,

        key="mutation_amino_acid_records",

        title="Amino Acid Effect Records",

        filter_columns=[
            "Variant",
            "Gene",
            "Mutation_Effect",
        ],

        filename="amino_acid_effects.csv",

        height=450,
    )

    with st.expander(
        "Protein Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            tables["proteins"],

            key="mutation_protein_statistics",

            filter_columns=["Gene"],

            filename="protein_statistics.csv",
        )


# ============================================================
# FREQUENCY DATA
# ============================================================

def calculate_frequency_overview(
    data: pd.DataFrame,
) -> dict:
    """Calculate observation counts without treating unknown as absent."""

    return {
        "possible": int(
            data["Total_Genomes"].sum()
        ),

        "callable": int(
            data["Callable_Genomes"].sum()
        ),

        "carriers": int(
            data["Carrier_Count"].sum()
        ),

        "absent": int(
            data["Absent_Count"].sum()
        ),

        "unknown": int(
            data["Unknown_Count"].sum()
        ),
    }


# ============================================================
# FREQUENCY OBSERVATION CHART
# ============================================================

def create_frequency_observation_chart(
    counts: dict,
):
    """Display carrier, absent and unknown observation totals."""

    chart_data = pd.DataFrame({
        "Observation": [
            "Carrier",
            "Absent",
            "Unknown",
        ],

        "Count": [
            counts["carriers"],
            counts["absent"],
            counts["unknown"],
        ],
    })

    fig = px.pie(
        chart_data,

        names="Observation",

        values="Count",

        hole=0.6,

        color="Observation",

        color_discrete_map={
            "Carrier": "#AC95C8",
            "Absent": "#92B5A4",
            "Unknown": "#9CA3AF",
        },

        title="Mutation Observation Status",
    )

    fig.update_traces(
        textinfo="percent+label",
    )

    return style_plotly(
        fig,
        height=360,
    )


# ============================================================
# FREQUENCY TAB
# ============================================================

def render_frequency_tab(
    tables: dict,
) -> None:
    """Display exported raw and callable frequency statistics."""

    st.subheader("Mutation Frequency Analysis")

    analysis = st.selectbox(
        "Analysis type",

        options=[
            "Nucleotide",
            "Amino Acid",
        ],

        key="mutation_frequency_analysis",
    )

    table_key = (
        "nucleotide_frequency"
        if analysis == "Nucleotide"
        else "amino_acid_frequency"
    )

    group, data = select_analysis_group(
        tables[table_key],

        key=f"mutation_frequency_group_{analysis}",
    )

    counts = calculate_frequency_overview(
        data
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Possible Observations",

        f'{counts["possible"]:,}',
    )

    c2.metric(
        "Callable Observations",

        f'{counts["callable"]:,}',
    )

    c3.metric(
        "Unknown Observations",

        f'{counts["unknown"]:,}',
    )

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_frequency_observation_chart(
                counts
            ),

            width="stretch",

            key="mutation_frequency_observations",
        )

    with right:

        chart_data = data[
            [
                "Raw_Frequency",
                "Callable_Frequency",
            ]
        ].melt(
            var_name="Frequency_Type",

            value_name="Frequency",
        )

        fig = px.histogram(
            chart_data,

            x="Frequency",

            color="Frequency_Type",

            barmode="overlay",

            nbins=20,

            opacity=0.65,

            color_discrete_sequence=[
                "#D89AB5",
                "#AC95C8",
            ],

            title="Raw and Callable Frequency Distribution",

            labels={
                "Frequency": "Frequency (%)",

                "Frequency_Type": "Frequency Type",
            },
        )

        st.plotly_chart(
            style_plotly(
                fig,
                height=360,
            ),

            width="stretch",

            key="mutation_frequency_distribution",
        )

    st.caption(
        "Raw frequency uses all genomes as the denominator. "
        "Callable frequency uses only genomes with an "
        "interpretable observation. Unknown observations "
        "are not classified as absent."
    )

    filters = [
        column

        for column in [
            "Mutation_Type",
            "Gene",
            "Mutation_Effect",
        ]

        if column in data.columns
    ]

    render_interactive_table(
        data,

        key=f"mutation_frequency_records_{analysis}",

        title=f"{analysis} Frequency Records",

        filter_columns=filters,

        filename=(
            f"{analysis.lower().replace(' ', '_')}"
            f"_{group}_frequencies.csv"
        ),

        precision=4,

        height=450,
    )

    with st.expander(
        "Complete Frequency Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            tables["frequency_statistics"],

            key="mutation_frequency_statistics",

            filter_columns=[
                "Analysis_Type",
                "Group",
            ],

            filename="frequency_statistics.csv",
        )


# ============================================================
# MUTATION PROFILE DISTRIBUTION
# ============================================================

def create_profile_distribution_chart(
    profiles: pd.DataFrame,
):
    """Display the exported mutation profile categories."""

    counts = (
        profiles["Profile_Type"]
        .value_counts()
        .rename_axis("Profile_Type")
        .reset_index(name="Count")
    )

    fig = px.pie(
        counts,

        names="Profile_Type",

        values="Count",

        hole=0.6,

        color="Profile_Type",

        color_discrete_map=PROFILE_COLORS,

        title="Mutation Profile Distribution",
    )

    fig.update_traces(
        textinfo="percent",
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# VARIANT PROFILE SUMMARY CHART
# ============================================================

def create_variant_profile_chart(
    data: pd.DataFrame,
):
    """Display exported variant profile summary statistics."""

    data = prepare_mutation_data(data)

    fig = px.bar(
        data,

        x="Variant",

        y=[
            "Observed_Mutations",
            "Variant_Specific_Mutations",
            "Characteristic_Mutations",
            "Shared_Mutations",
        ],

        barmode="group",

        color_discrete_sequence=CHART_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
        },

        title="Mutation Profile Summary by Variant",
    )

    fig.update_layout(
        xaxis_title=None,

        yaxis_title="Mutations",

        legend_title_text="Category",
    )

    return style_plotly(
        fig,
        height=420,
    )


# ============================================================
# JACCARD MATRIX
# ============================================================

def build_jaccard_matrix(
    pairwise: pd.DataFrame,
    metric: str = "Jaccard_Similarity",
) -> pd.DataFrame:
    """Construct a symmetric matrix from exported pairwise statistics."""

    allowed = {
        "Jaccard_Similarity",
        "Jaccard_Distance",
    }

    if metric not in allowed:

        raise ValueError(
            "Invalid Jaccard metric."
        )

    matrix = pd.DataFrame(
        float("nan"),

        index=VARIANT_ORDER,

        columns=VARIANT_ORDER,
    )

    diagonal = (
        1.0
        if metric == "Jaccard_Similarity"
        else 0.0
    )

    for variant in VARIANT_ORDER:

        matrix.loc[
            variant,
            variant,
        ] = diagonal

    for _, row in pairwise.iterrows():

        a = str(row["Variant_A"]).title()

        b = str(row["Variant_B"]).title()

        if a not in matrix.index or b not in matrix.index:

            continue

        value = row[metric]

        matrix.loc[a, b] = value
        matrix.loc[b, a] = value

    return matrix


# ============================================================
# JACCARD HEATMAP
# ============================================================

def create_jaccard_heatmap(
    matrix: pd.DataFrame,
    title: str,
):
    """Create a heatmap from existing Jaccard values."""

    fig = go.Figure(
        data=go.Heatmap(
            z=matrix.to_numpy(),

            x=matrix.columns.tolist(),

            y=matrix.index.tolist(),

            colorscale=HEATMAP_COLORS,

            zmin=0,

            zmax=1,

            text=matrix.round(3).to_numpy(),

            texttemplate="%{text:.3f}",

            hoverongaps=False,

            colorbar={
                "title": "Jaccard",
            },

            hovertemplate=(
                "%{y} / %{x}<br>"
                "Value: %{z:.4f}"
                "<extra></extra>"
            ),
        )
    )

    fig.update_layout(
        title=title,

        xaxis_title=None,

        yaxis_title=None,
    )

    fig.update_yaxes(
        autorange="reversed",
    )

    return style_plotly(
        fig,
        height=450,
    )


# ============================================================
# VARIANT PROFILES TAB
# ============================================================

def render_variant_profiles_tab(
    tables: dict,
) -> None:
    """Display mutation profile comparisons for all exported scopes."""

    st.subheader("Variant Mutation Profiles")

    selected_scope = st.selectbox(
        "Analysis scope",

        options=list(
            PROFILE_SCOPES.keys()
        ),

        key="mutation_profile_scope",
    )

    scope = PROFILE_SCOPES[
        selected_scope
    ]

    profile_tables = load_profile_tables(
        scope
    )

    profiles = profile_tables["profiles"]

    variants = profile_tables["variants"]

    pairwise = profile_tables["pairwise"]

    statistics = tables["comparison_statistics"]

    selected_stats = statistics.loc[
        statistics["Analysis_Scope"] == scope
    ]

    if not selected_stats.empty:

        row = selected_stats.iloc[0]

        c1, c2, c3, c4 = st.columns(4)

        c1.metric(
            "Unique Mutations",

            int(row["Unique_Mutations"]),
        )

        c2.metric(
            "Universal Mutations",

            int(row["Universal_Mutations"]),
        )

        c3.metric(
            "Variant-Specific",

            int(row["Variant_Specific_Mutations"]),
        )

        c4.metric(
            "Characteristic",

            int(row["Characteristic_Mutations"]),
        )

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            create_profile_distribution_chart(
                profiles
            ),

            width="stretch",

            key="mutation_profile_distribution",
        )

    with right:

        metric = st.selectbox(
            "Similarity metric",

            options=[
                "Jaccard_Similarity",
                "Jaccard_Distance",
            ],

            format_func=lambda value: (
                value.replace("_", " ")
            ),

            key="mutation_jaccard_metric",
        )

        matrix = build_jaccard_matrix(
            pairwise,
            metric=metric,
        )

        st.plotly_chart(
            create_jaccard_heatmap(
                matrix,

                title=metric.replace("_", " "),
            ),

            width="stretch",

            key="mutation_jaccard_heatmap",
        )

    st.plotly_chart(
        create_variant_profile_chart(
            variants
        ),

        width="stretch",

        key="mutation_profile_variant_chart",
    )

    st.caption(
        "Characteristic mutations may also belong to other "
        "profile categories. The displayed categories are "
        "not necessarily mutually exclusive."
    )

    display_profiles = prepare_mutation_data(
        profiles
    )

    filters = [
        column

        for column in [
            "Profile_Type",
            "Mutation_Type",
            "Mutation_Effect",
            "Specific_Variant",
            "Gene",
        ]

        if column in display_profiles.columns
    ]

    render_interactive_table(
        display_profiles,

        key=f"mutation_profiles_{scope}",

        title="Mutation Profiles",

        filter_columns=filters,

        filename=f"{scope}_profiles.csv",

        height=450,
    )

    with st.expander(
        "Pairwise Variant Comparisons",
        icon=":material/compare_arrows:",
    ):

        render_interactive_table(
            prepare_mutation_data(pairwise),

            key=f"mutation_pairwise_{scope}",

            filter_columns=[
                "Variant_A",
                "Variant_B",
            ],

            filename=f"{scope}_pairwise.csv",

            precision=4,
        )

    with st.expander(
        "Variant Profile Summary Table",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            prepare_mutation_data(variants),

            key=f"mutation_variant_profiles_{scope}",

            filter_columns=["Variant"],

            filename=f"{scope}_variant_summary.csv",
        )


# ============================================================
# FIGURE DISCOVERY
# ============================================================

def discover_mutation_figures() -> list[Path]:
    """Discover exported image figures."""

    directory = Path(
        resolve_path(FIGURE_ROOT)
    )

    extensions = {
        ".png",
        ".jpg",
        ".jpeg",
        ".webp",
    }

    return sorted([
        path

        for path in directory.rglob("*")

        if path.is_file()

        and path.suffix.lower() in extensions
    ])


def get_figure_category(
    path: Path,
    root: Path,
) -> str:
    """Return a figure's category based on its directory."""

    relative_parent = path.parent.relative_to(
        root
    )

    if str(relative_parent) == ".":

        return "General"

    return str(relative_parent).replace(
        "\\",
        "/",
    )


# ============================================================
# FIGURES TAB
# ============================================================

def render_mutation_figures() -> None:
    """Display the categorized mutation figure gallery."""

    st.subheader("Mutation Figure Gallery")

    root = Path(
        resolve_path(FIGURE_ROOT)
    )

    figures = discover_mutation_figures()

    if not figures:

        st.info(
            "No mutation figures found."
        )

        return

    st.caption(
        f"{len(figures)} exported image figures available."
    )

    categories = sorted({
        get_figure_category(path, root)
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

        key="mutation_figure_category",
    )

    if category != "All categories":

        figures = [
            path

            for path in figures

            if get_figure_category(
                path,
                root,
            ) == category
        ]

    selected = st.selectbox(
        "Select figure",

        options=figures,

        format_func=lambda path: (
            str(path.relative_to(root))
            .replace("\\", "/")
            .replace("_", " ")
        ),

        key="mutation_selected_figure",
    )

    data = load_bytes(
        selected
    )

    st.image(
        data,

        caption=selected.stem.replace(
            "_",
            " ",
        ).title(),

        width="stretch",
    )

    mime_types = {
        ".png": "image/png",
        ".jpg": "image/jpeg",
        ".jpeg": "image/jpeg",
        ".webp": "image/webp",
    }

    st.download_button(
        "Download Figure",

        data=data,

        file_name=selected.name,

        mime=mime_types[
            selected.suffix.lower()
        ],

        icon=":material/download:",

        key="mutation_download_figure",
    )


# ============================================================
# TABLE DISCOVERY
# ============================================================

def discover_mutation_tables() -> list[Path]:
    """Discover every exported mutation CSV table."""

    directory = Path(
        resolve_path(TABLE_ROOT)
    )

    return sorted(
        directory.rglob("*.csv")
    )


# ============================================================
# REPORT DISCOVERY
# ============================================================

def discover_mutation_reports() -> list[Path]:
    """Discover reports, JSON summaries and logs."""

    directory = Path(
        resolve_path(REPORT_ROOT)
    )

    reports = sorted([
        path

        for path in directory.rglob("*")

        if path.is_file()

        and path.suffix.lower() in {
            ".txt",
            ".json",
            ".log",
        }
    ])

    additional = [
        resolve_path(
            "results/reports/tests/"
            "mutation_unit_testing_report.txt"
        ),

        resolve_path(
            "results/logs/mutation/"
            "mutation_pipeline.log"
        ),

        resolve_path(
            TABLE_ROOT / "summary.json"
        ),

        resolve_path(
            TABLE_ROOT / "export_manifest.json"
        ),
    ]

    reports.extend(
        Path(path)

        for path in additional

        if Path(path).is_file()
    )

    return reports


# ============================================================
# REPORTS AND TABLE EXPLORER
# ============================================================

def render_mutation_reports() -> None:
    """Provide access to all mutation result exports."""

    st.subheader("Mutation Reports & Data")

    resource_type = st.radio(
        "Resource type",

        options=[
            "Reports",
            "Result Tables",
        ],

        horizontal=True,

        key="mutation_resource_type",
    )

    if resource_type == "Reports":

        reports = discover_mutation_reports()

        if not reports:

            st.info(
                "No mutation reports found."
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

            key="mutation_selected_report",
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

            key="mutation_download_report",
        )

    else:

        paths = discover_mutation_tables()

        if not paths:

            st.info(
                "No exported mutation tables found."
            )

            return

        root = Path(
            resolve_path(TABLE_ROOT)
        )

        st.caption(
            f"{len(paths)} exported CSV tables available."
        )

        selected = st.selectbox(
            "Select result table",

            options=paths,

            format_func=lambda path: (
                str(path.relative_to(root))
                .replace("\\", "/")
            ),

            key="mutation_exported_table",
        )

        data = prepare_mutation_data(
            load_csv(selected)
        )

        filters = [
            column

            for column in [
                "Variant",
                "Group",
                "Mutation_Type",
                "Mutation_Effect",
                "Profile_Type",
                "Region_Category",
            ]

            if column in data.columns
        ]

        render_interactive_table(
            data,

            key=f"mutation_export_table_{selected.stem}",

            title=selected.stem.replace(
                "_",
                " ",
            ).title(),

            filter_columns=filters,

            filename=selected.name,

            height=450,

            precision=4,
        )

        st.download_button(
            "Download Original CSV",

            data=load_bytes(selected),

            file_name=selected.name,

            mime="text/csv",

            icon=":material/download:",

            key="mutation_original_csv_download",
        )


# ============================================================
# MAIN MUTATION PAGE
# ============================================================

def render_mutation() -> None:
    """Render the complete mutation analysis dashboard page."""

    render_mutation_header()

    try:

        tables = load_mutation_tables()

        summary = load_mutation_dashboard_summary()

        metrics = calculate_mutation_metrics(
            summary
        )

    except Exception as exc:

        st.error(
            f"Mutation results could not be loaded: {exc}"
        )

        return

    render_mutation_metrics(
        metrics
    )

    st.divider()

    (
        overview_tab,
        nucleotide_tab,
        regions_tab,
        amino_acid_tab,
        frequency_tab,
        profiles_tab,
        figures_tab,
        reports_tab,
    ) = st.tabs([
        "Mutation Overview",
        "Nucleotide Mutations",
        "Genomic Regions",
        "Amino Acid Effects",
        "Mutation Frequency",
        "Variant Profiles",
        "Figures",
        "Reports",
    ])

    with overview_tab:

        render_mutation_overview(
            tables
        )

    with nucleotide_tab:

        render_nucleotide_tab(
            tables
        )

    with regions_tab:

        render_regions_tab(
            tables,
            metrics,
        )

    with amino_acid_tab:

        render_amino_acid_tab(
            tables,
            summary,
        )

    with frequency_tab:

        render_frequency_tab(
            tables
        )

    with profiles_tab:

        render_variant_profiles_tab(
            tables
        )

    with figures_tab:

        render_mutation_figures()

    with reports_tab:

        render_mutation_reports()


# ============================================================
# ALTERNATIVE PAGE ENTRY POINT
# ============================================================

def render_mutation_page() -> None:
    """Render the mutation analysis page."""

    render_mutation()