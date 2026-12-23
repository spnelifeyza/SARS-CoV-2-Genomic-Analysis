"""Project overview page for the GenomeLab dashboard."""

import pandas as pd
import streamlit as st

from dashboard.data_loader import (
    DataLoaderError,
    load_mutation_summary,
    load_phylogenetic_summary,
    load_pipeline_summary,
    load_metadata,
    load_csv,
    get_table_path,
    get_result_inventory,
)

from dashboard.components.metrics import (
    MetricItem,
    render_metric_grid,
)

from dashboard.components.charts import (
    create_bar_chart,
    create_donut_chart,
    render_chart,
    normalize_variant,
)

from dashboard.components.tables import (
    render_table,
)

from dashboard.theme import (
    COLORS,
    FONT_FAMILY,
)


# ============================================================
# PAGE CONFIGURATION
# ============================================================

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

OVERVIEW_CSS = f"""
<style>

.overview-introduction {{
    background: {COLORS["surface"]};
    border: 1px solid {COLORS["border"]};
    border-radius: 12px;
    padding: 18px 22px;
    margin-bottom: 8px;
}}

.overview-introduction-title {{
    font-family: {FONT_FAMILY};
    font-size: 18px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 8px;
}}

.overview-introduction-text {{
    font-size: 13px;
    color: {COLORS["muted"]};
    line-height: 1.8;
}}

.overview-section-title {{
    font-family: {FONT_FAMILY};
    font-size: 18px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-top: 16px;
    margin-bottom: 4px;
}}

.overview-section-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    margin-bottom: 12px;
}}

.overview-footer {{
    border-top: 1px solid {COLORS["border"]};
    padding-top: 14px;
    margin-top: 18px;
    font-size: 11px;
    text-align: center;
    color: {COLORS["muted"]};
    line-height: 1.8;
}}

</style>
"""


# ============================================================
# PAGE STYLES
# ============================================================

def apply_overview_styles() -> None:
    """Apply overview-specific styles."""

    st.html(OVERVIEW_CSS)


# ============================================================
# DATA LOADING
# ============================================================

def load_overview_data() -> dict:
    """Load all required overview data."""

    return {
        "mutation": load_mutation_summary(),
        "phylogenetic": load_phylogenetic_summary(),
        "pipeline": load_pipeline_summary(),
        "metadata": load_metadata(),
        "inventory": get_result_inventory(),
    }


# ============================================================
# SECTION HEADER
# ============================================================

def render_section_header(
    title: str,
    description: str = "",
) -> None:
    """Render an overview section heading."""

    st.html(
        f"""
        <div class="overview-section-title">
            {title}
        </div>

        <div class="overview-section-description">
            {description}
        </div>
        """
    )


# ============================================================
# PROJECT INTRODUCTION
# ============================================================

def render_introduction() -> None:
    """Display the purpose of the project."""

    st.html(
        """
        <div class="overview-introduction">

            <div class="overview-introduction-title">
                SARS-CoV-2 Genomic Analysis
            </div>

            <div class="overview-introduction-text">

                GenomeLab is an interactive bioinformatics
                platform designed to explore SARS-CoV-2
                genomic sequences, identify nucleotide
                and amino acid mutations, compare viral
                variants and investigate evolutionary
                relationships.

                <br><br>

                The analysis integrates genomic data
                preprocessing, sequence alignment,
                mutation detection, genetic distance
                estimation and phylogenetic tree
                construction within a unified workflow.

            </div>

        </div>
        """
    )


# ============================================================
# PRIMARY METRICS
# ============================================================

def build_primary_metrics(
    mutation_summary: dict,
    phylogenetic_summary: dict,
) -> list[MetricItem]:
    """Build primary genomic metric cards."""

    dataset = mutation_summary["Dataset_Summary"]

    mutations = mutation_summary["Mutation_Summary"]

    conservation = phylogenetic_summary["conservation"]

    phylo_stats = phylogenetic_summary["statistics"]

    return [

        MetricItem(
            label="Total Genomes",
            value=dataset["Total_Genomes"],
            description=(
                f'{dataset["Reference_Count"]} reference + '
                f'{dataset["Query_Genomes"]} query genomes'
            ),
            icon="genetics",
            color="lavender",
        ),

        MetricItem(
            label="Variant Groups",
            value=dataset["Variant_Count"],
            description="Analyzed SARS-CoV-2 variants",
            icon="category",
            color="pink",
        ),

        MetricItem(
            label="Reference Length",
            value=dataset["Reference_Length"],
            unit="bp",
            description=dataset["Reference_ID"],
            icon="straighten",
            color="blue",
        ),

        MetricItem(
            label="Alignment Length",
            value=dataset["Alignment_Length"],
            unit="columns",
            description="Multiple sequence alignment",
            icon="align_horizontal_left",
            color="green",
        ),

        MetricItem(
            label="Mutation Events",
            value=mutations["Total_Mutation_Events"],
            description="Detected nucleotide mutation events",
            icon="monitoring",
            color="peach",
        ),

        MetricItem(
            label="Unique Mutations",
            value=mutations["Unique_Mutations"],
            description="Distinct nucleotide mutations",
            icon="fingerprint",
            color="lavender",
        ),

        MetricItem(
            label="Conserved Sites",
            value=conservation["conserved_site_count"],
            description=(
                f'{conservation["conserved_site_ratio"] * 100:.2f}% '
                "of reference sites"
            ),
            icon="verified",
            color="green",
        ),

        MetricItem(
            label="Bootstrap Replicates",
            value=phylo_stats["bootstrap_replicates"],
            description="Phylogenetic support estimation",
            icon="account_tree",
            color="pink",
        ),

    ]


def render_primary_metrics(data: dict) -> None:
    """Display primary project metrics."""

    render_section_header(
        "Key Genomic Statistics",
        "Core statistics from the latest analysis results.",
    )

    metrics = build_primary_metrics(
        data["mutation"],
        data["phylogenetic"],
    )

    render_metric_grid(
        metrics,
        columns=4,
    )


# ============================================================
# GENOME DISTRIBUTION
# ============================================================

def build_genome_distribution(
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate analyzed genome counts by variant."""

    if "Variant" not in metadata.columns:

        raise ValueError(
            "Metadata requires a Variant column."
        )

    variants = (
        metadata["Variant"]
        .dropna()
        .map(normalize_variant)
    )

    counts = variants.value_counts()

    ordered_variants = [
        variant
        for variant in VARIANT_ORDER
        if variant in counts.index
    ]

    ordered_variants.extend(
        variant
        for variant in counts.index
        if variant not in ordered_variants
    )

    return pd.DataFrame({
        "Variant": ordered_variants,

        "Genome Count": [
            int(counts[variant])
            for variant in ordered_variants
        ],
    })


# ============================================================
# MUTATION TYPE DISTRIBUTION
# ============================================================

def build_mutation_distribution(
    summary: dict,
) -> pd.DataFrame:
    """Build mutation type distribution data."""

    mutations = summary["Mutation_Summary"]

    return pd.DataFrame({

        "Mutation Type": [
            "substitution",
            "insertion",
            "deletion",
        ],

        "Count": [
            mutations["Substitution_Count"],
            mutations["Insertion_Count"],
            mutations["Deletion_Count"],
        ],

    })


# ============================================================
# DATASET AND MUTATION CHARTS
# ============================================================

def render_distribution_charts(data: dict) -> None:
    """Render genome and mutation distribution charts."""

    render_section_header(
        "Dataset & Mutation Distribution",
        "Overview of analyzed genomes and mutation types.",
    )

    genome_distribution = build_genome_distribution(
        data["metadata"]
    )

    mutation_distribution = build_mutation_distribution(
        data["mutation"]
    )

    left, right = st.columns(
        2,
        gap="medium",
    )

    with left:

        genome_figure = create_bar_chart(
            data=genome_distribution,
            x="Variant",
            y="Genome Count",
            title="Genome Distribution",
            color="Variant",
            color_mode="variant",
            horizontal=True,
            show_legend=False,
            height=380,
        )

        render_chart(
            genome_figure,
            key="overview_genome_distribution",
            filename="genome_distribution",
        )

    with right:

        mutation_figure = create_donut_chart(
            data=mutation_distribution,
            names="Mutation Type",
            values="Count",
            title="Mutation Type Distribution",
            color_mode="mutation",
            height=380,
        )

        render_chart(
            mutation_figure,
            key="overview_mutation_distribution",
            filename="mutation_type_distribution",
        )


# ============================================================
# VARIANT MUTATION COUNTS
# ============================================================

def build_variant_mutation_counts(
    events: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate mutation event counts for each variant."""

    column_lookup = {
        str(column).strip().lower(): column
        for column in events.columns
    }

    if "variant" in column_lookup:

        variants = events[
            column_lookup["variant"]
        ]

    elif "sequence_id" in column_lookup:

        mapping = metadata.set_index(
            "Sequence_ID"
        )["Variant"]

        variants = events[
            column_lookup["sequence_id"]
        ].map(mapping)

    else:

        raise ValueError(
            "Mutation events require a Variant "
            "or Sequence_ID column."
        )

    if variants.isna().any():

        raise ValueError(
            "Some mutation events could not be "
            "associated with a variant."
        )

    variants = variants.map(
        normalize_variant
    )

    counts = variants.value_counts()

    ordered_variants = [
        variant
        for variant in VARIANT_ORDER
        if variant != "Reference"
        and variant in counts.index
    ]

    ordered_variants.extend(
        variant
        for variant in counts.index
        if variant not in ordered_variants
    )

    return pd.DataFrame({

        "Variant": ordered_variants,

        "Mutation Events": [
            int(counts[variant])
            for variant in ordered_variants
        ],

    })


def render_variant_mutation_chart(
    data: dict,
) -> None:
    """Display mutation event counts by variant."""

    render_section_header(
        "Mutation Events by Variant",
        "Total detected nucleotide mutation events "
        "within each variant group.",
    )

    try:

        events = load_csv(
            get_table_path(
                "mutation",
                "mutation_events.csv",
            )
        )

        counts = build_variant_mutation_counts(
            events,
            data["metadata"],
        )

        expected_total = data["mutation"][
            "Mutation_Summary"
        ]["Total_Mutation_Events"]

        if counts["Mutation Events"].sum() != expected_total:

            st.warning(
                "Mutation event counts differ from "
                "the saved mutation summary."
            )

        figure = create_bar_chart(
            data=counts,
            x="Variant",
            y="Mutation Events",
            title="Mutation Events by Variant",
            color="Variant",
            color_mode="variant",
            show_legend=False,
            height=380,
        )

        render_chart(
            figure,
            key="overview_variant_mutations",
            filename="variant_mutation_events",
        )

    except (DataLoaderError, ValueError) as exc:

        st.warning(
            f"Variant mutation chart unavailable: {exc}"
        )


# ============================================================
# CONSERVATION DISTRIBUTION
# ============================================================

def build_conservation_distribution(
    summary: dict,
) -> pd.DataFrame:
    """Build reference-site conservation categories."""

    conservation = summary["conservation"]

    return pd.DataFrame({

        "Category": [
            "Conserved",
            "Variable",
            "Low Callability",
        ],

        "Sites": [
            conservation["conserved_site_count"],
            conservation["variable_site_count"],
            conservation["low_callability_site_count"],
        ],

    })


# ============================================================
# PHYLOGENETIC METRICS
# ============================================================

def build_phylogenetic_metrics(
    summary: dict,
) -> list[MetricItem]:
    """Build evolutionary analysis metric cards."""

    conservation = summary["conservation"]

    statistics = summary["statistics"]

    return [

        MetricItem(
            label="Conserved Site Ratio",
            value=(
                conservation["conserved_site_ratio"]
                * 100
            ),
            unit="%",
            precision=2,
            description="Conserved reference positions",
            icon="verified",
            color="green",
        ),

        MetricItem(
            label="Variable Sites",
            value=conservation["variable_site_count"],
            description="Eligible non-conserved sites",
            icon="difference",
            color="pink",
        ),

        MetricItem(
            label="Conserved Regions",
            value=conservation["conserved_region_count"],
            description="Continuous conserved regions",
            icon="segment",
            color="lavender",
        ),

        MetricItem(
            label="Genetic Distance Pairs",
            value=statistics["unique_pair_count"],
            description="Unique genome pair comparisons",
            icon="compare_arrows",
            color="blue",
        ),

    ]


# ============================================================
# PHYLOGENETIC OVERVIEW
# ============================================================

def render_phylogenetic_overview(
    data: dict,
) -> None:
    """Display conservation and evolutionary statistics."""

    summary = data["phylogenetic"]

    render_section_header(
        "Genomic Conservation & Evolution",
        "Conserved genomic positions and "
        "phylogenetic analysis results.",
    )

    render_metric_grid(
        build_phylogenetic_metrics(summary),
        columns=4,
    )

    left, right = st.columns(
        2,
        gap="medium",
    )

    with left:

        distribution = build_conservation_distribution(
            summary
        )

        figure = create_donut_chart(
            data=distribution,
            names="Category",
            values="Sites",
            title="Reference Site Classification",
            height=400,
        )

        category_colors = {
            "Conserved": "#92B5A4",
            "Variable": "#D89AB5",
            "Low Callability": "#DFB28D",
        }

        for trace in figure.data:

            trace.marker.colors = [
                category_colors.get(
                    label,
                    COLORS["muted"],
                )
                for label in trace.labels
            ]

        render_chart(
            figure,
            key="overview_conservation",
            filename="reference_site_classification",
        )

    with right:

        records = []

        model_labels = {
            "p_distance": "p-distance",
            "jukes_cantor": "Jukes-Cantor",
        }

        for model in summary[
            "distance_model_summaries"
        ]:

            label = model_labels.get(
                model["distance_model"],
                model["distance_model"],
            )

            records.extend([

                {
                    "Model": label,
                    "Comparison": "Within Variant",
                    "Mean Distance": model[
                        "mean_within_variant_distance"
                    ],
                },

                {
                    "Model": label,
                    "Comparison": "Between Variants",
                    "Mean Distance": model[
                        "mean_between_variant_distance"
                    ],
                },

            ])

        distances = pd.DataFrame(records)

        figure = create_bar_chart(
            data=distances,
            x="Model",
            y="Mean Distance",
            title="Mean Genetic Distances",
            color="Comparison",
            show_values=False,
            barmode="group",
            height=400,
        )

        figure.update_yaxes(
            tickformat=".4f"
        )

        figure.update_traces(
            hovertemplate=(
                "%{x}<br>"
                "Mean distance: %{y:.6f}"
                "<extra>%{fullData.name}</extra>"
            )
        )

        render_chart(
            figure,
            key="overview_genetic_distances",
            filename="mean_genetic_distances",
        )


# ============================================================
# PIPELINE STATUS TABLE
# ============================================================

def build_pipeline_table(
    summary: dict,
) -> pd.DataFrame:
    """Build pipeline stage execution records."""

    records = []

    for stage in summary["stages"]:

        records.append({

            "Stage": stage["stage_name"],

            "Status": stage["status"],

            "Duration (s)": stage[
                "duration_seconds"
            ],

            "Exit Code": stage["exit_code"],

        })

    return pd.DataFrame(records)


# ============================================================
# PIPELINE METRICS
# ============================================================

def build_pipeline_metrics(
    summary: dict,
) -> list[MetricItem]:
    """Build pipeline execution metric cards."""

    status = summary["status"]

    success = status == "SUCCESS"

    return [

        MetricItem(
            label="Pipeline Status",
            value=status,
            description="Latest complete pipeline execution",
            icon="task_alt",
            color="green" if success else "pink",
            status="success" if success else "warning",
            status_text=(
                "Successful execution"
                if success
                else "Review execution reports"
            ),
        ),

        MetricItem(
            label="Completed Stages",
            value=(
                f'{summary["passed_stages"]}'
                f' / {summary["total_stages"]}'
            ),
            description="Successfully executed stages",
            icon="checklist",
            color="lavender",
        ),

        MetricItem(
            label="Failed Stages",
            value=summary["failed_stages"],
            description="Pipeline execution failures",
            icon="error",
            color="pink",
        ),

        MetricItem(
            label="Execution Time",
            value=summary["total_duration_seconds"],
            unit="s",
            precision=2,
            description="Total pipeline runtime",
            icon="timer",
            color="blue",
        ),

    ]


# ============================================================
# PIPELINE OVERVIEW
# ============================================================

def render_pipeline_overview(
    data: dict,
) -> None:
    """Display pipeline status and execution durations."""

    summary = data["pipeline"]

    render_section_header(
        "Analysis Pipeline",
        "Execution status and processing time "
        "of each analysis stage.",
    )

    render_metric_grid(
        build_pipeline_metrics(summary),
        columns=4,
    )

    pipeline_table = build_pipeline_table(
        summary
    )

    left, right = st.columns(
        2,
        gap="medium",
    )

    with left:

        render_table(
            data=pipeline_table,
            title="Pipeline Stage Status",
            height=240,
            precision=2,
        )

    with right:

        figure = create_bar_chart(
            data=pipeline_table.dropna(
                subset=["Duration (s)"]
            ),
            x="Stage",
            y="Duration (s)",
            title="Stage Execution Time",
            horizontal=True,
            show_values=False,
            height=300,
        )

        render_chart(
            figure,
            key="overview_pipeline_duration",
            filename="pipeline_execution_time",
        )

    completed_at = summary.get(
        "completed_at"
    )

    if completed_at:

        timestamp = pd.to_datetime(
            completed_at
        )

        st.caption(
            "Last pipeline completion: "
            + timestamp.strftime(
                "%d %B %Y, %H:%M:%S %z"
            )
        )


# ============================================================
# RESULT INVENTORY
# ============================================================

def build_inventory_metrics(
    inventory: pd.DataFrame,
) -> list[MetricItem]:
    """Build generated result inventory metric cards."""

    return [

        MetricItem(
            label="Generated Tables",
            value=int(inventory["Tables"].sum()),
            description="CSV analysis outputs",
            icon="table_chart",
            color="lavender",
        ),

        MetricItem(
            label="Generated Figures",
            value=int(inventory["Figures"].sum()),
            description="Charts and analysis diagrams",
            icon="image",
            color="pink",
        ),

        MetricItem(
            label="Analysis Reports",
            value=int(inventory["Reports"].sum()),
            description="Stage-level report files",
            icon="description",
            color="blue",
        ),

        MetricItem(
            label="Newick Tree Files",
            value=int(inventory["Trees"].sum()),
            description="Original and bootstrap trees",
            icon="account_tree",
            color="green",
        ),

    ]


def render_result_inventory(
    data: dict,
) -> None:
    """Display generated analysis outputs."""

    inventory = data["inventory"]

    render_section_header(
        "Generated Analysis Outputs",
        "Available tables, figures, reports, "
        "logs and phylogenetic tree files.",
    )

    render_metric_grid(
        build_inventory_metrics(inventory),
        columns=4,
    )

    render_table(
        data=inventory,
        title="Result Inventory by Analysis Stage",
        height=230,
    )

    total = int(
        inventory["Total"].sum()
    )

    st.caption(
        f"{total:,} generated stage-level output files. "
        "Main pipeline and software testing reports "
        "are not included in this inventory."
    )


# ============================================================
# PAGE FOOTER
# ============================================================

def render_overview_footer() -> None:
    """Display academic project information."""

    st.html(
        """
        <div class="overview-footer">

            <strong>GenomeLab</strong>
            — SARS-CoV-2 Genomic Analysis

            <br>

            Gazi University · Computer Engineering
            · Bioinformatics Course Project

            <br>

            Feyza SAPAN · Yiğit ÜNAL

        </div>
        """
    )


# ============================================================
# MAIN OVERVIEW PAGE
# ============================================================

def render_overview() -> None:
    """Render the complete project overview page."""

    apply_overview_styles()

    try:

        data = load_overview_data()

    except (DataLoaderError, KeyError, ValueError) as exc:

        st.error(
            f"Overview data could not be loaded: {exc}"
        )

        st.info(
            "Run the analysis pipeline and verify "
            "that the generated result files exist."
        )

        return

    render_introduction()

    render_primary_metrics(data)

    render_distribution_charts(data)

    render_variant_mutation_chart(data)

    render_phylogenetic_overview(data)

    render_pipeline_overview(data)

    render_result_inventory(data)

    render_overview_footer()