"""Preprocessing analysis page for the GenomeLab dashboard."""

from pathlib import Path
from html import escape

import pandas as pd
import plotly.express as px
import streamlit as st

from dashboard.theme import (
    COLORS,
    VARIANT_COLORS,
    style_plotly,
)

from dashboard.data_loader import (
    load_csv,
    load_text,
    load_bytes,
    load_log,
    get_table_path,
    get_figure_path,
    get_report_path,
)

from dashboard.components.tables import (
    render_interactive_table,
)


# ============================================================
# CONFIGURATION
# ============================================================

STAGE = "preprocessing"

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

TABLE_FILES = {
    "Genome statistics": "genome_statistics.csv",
    "Variant statistics": "variant_statistics.csv",
    "Data loading": "data_loading.csv",
    "Sequence validation": "sequence_validation.csv",
    "Metadata validation": "metadata_validation.csv",
    "Missing metadata": "missing_metadata.csv",
    "Duplicate sequences": "duplicate_sequences.csv",
    "Header mapping": "header_mapping.csv",
    "Data integration": "data_integration.csv",
    "Export validation": "data_export_validation.csv",
}

FIGURE_FILES = {
    "Genome Length Distribution":
        "genome_length_distribution.png",

    "GC Content Distribution":
        "gc_content_distribution.png",

    "Nucleotide Composition":
        "nucleotide_composition.png",

    "N Content Distribution":
        "n_content_distribution.png",

    "Ambiguous Nucleotide Distribution":
        "ambiguous_nucleotide_distribution.png",
}

REPORT_FILES = {
    "Preprocessing Summary":
        "preprocessing_summary.txt",

    "Data Loading":
        "data_loading_report.txt",

    "Sequence Validation":
        "sequence_validation_report.txt",

    "Metadata Validation":
        "metadata_validation_report.txt",

    "Data Cleaning":
        "data_cleaning_report.txt",

    "Header Standardization":
        "header_standardization_report.txt",

    "Data Integration":
        "data_integration_report.txt",

    "Descriptive Statistics":
        "descriptive_statistics_report.txt",

    "Data Export":
        "data_export_report.txt",
}

NUCLEOTIDE_COLORS = {
    "A": "#D89AB5",
    "T": "#91ADC8",
    "G": "#92B5A4",
    "C": "#DFB28D",
    "N": "#9CA3AF",
    "Other ambiguous": "#AC95C8",
}


# ============================================================
# DATA LOADING
# ============================================================

def load_preprocessing_table(filename: str) -> pd.DataFrame:
    """Load a preprocessing result table."""

    path = get_table_path(
        STAGE,
        filename,
    )

    return load_csv(path)


def load_preprocessing_tables() -> dict:
    """Load all exported preprocessing result tables."""

    return {
        name: load_preprocessing_table(filename)
        for name, filename in TABLE_FILES.items()
    }


# ============================================================
# VARIANT LABEL FORMATTING
# ============================================================

def format_variant_name(value) -> str:
    """Convert variant names into standardized display labels."""

    name = str(value).strip()

    if name.lower() in {
        "reference",
        "wuhan",
        "wuhan-hu-1",
        "wildtype",
    }:
        return "Reference"

    return name.title()


def prepare_display_data(data: pd.DataFrame) -> pd.DataFrame:
    """Prepare a display copy without modifying source data."""

    result = data.copy()

    if "variant" in result.columns:

        result["variant"] = result["variant"].map(
            format_variant_name
        )

    return result


# ============================================================
# PAGE HEADER
# ============================================================

def render_preprocessing_header() -> None:
    """Render the preprocessing page header."""

    st.html(
        """
        <div class="page-header">
            <h1>Preprocessing Analysis</h1>
            <p>
                Explore genome quality, nucleotide composition,
                data validation and preprocessing results.
            </p>
        </div>
        """
    )


# ============================================================
# METRIC CALCULATIONS
# ============================================================

def calculate_preprocessing_metrics(
    genomes: pd.DataFrame,
    duplicates: pd.DataFrame,
) -> dict:
    """Calculate preprocessing summary metrics."""

    variants = genomes["variant"].map(
        format_variant_name
    )

    reference_count = int(
        variants.eq("Reference").sum()
    )

    variant_count = int(
        variants[
            variants.ne("Reference")
        ].nunique()
    )

    return {
        "total_genomes": len(genomes),

        "reference_count": reference_count,

        "variant_count": variant_count,

        "duplicate_count": len(duplicates),

        "mean_length": float(
            genomes["length"].mean()
        ),

        "mean_gc": float(
            genomes["gc_content"].mean()
        ),

        "mean_n": float(
            genomes["n_percentage"].mean()
        ),

        "mean_ambiguous": float(
            genomes["ambiguous_percentage"].mean()
        ),
    }


# ============================================================
# METRIC CARDS
# ============================================================

def render_preprocessing_metrics(
    metrics: dict,
) -> None:
    """Render preprocessing summary metric cards."""

    c1, c2, c3, c4 = st.columns(4)

    with c1:
        st.metric(
            "Total Genomes",
            f'{metrics["total_genomes"]:,}',
        )

    with c2:
        st.metric(
            "Reference Genomes",
            metrics["reference_count"],
        )

    with c3:
        st.metric(
            "Variants",
            metrics["variant_count"],
        )

    with c4:
        st.metric(
            "Duplicate Records",
            metrics["duplicate_count"],
        )

    c5, c6, c7, c8 = st.columns(4)

    with c5:
        st.metric(
            "Mean Length",
            f'{metrics["mean_length"]:,.0f} bp',
        )

    with c6:
        st.metric(
            "Mean GC Content",
            f'{metrics["mean_gc"]:.2f}%',
        )

    with c7:
        st.metric(
            "Mean N Content",
            f'{metrics["mean_n"]:.3f}%',
        )

    with c8:
        st.metric(
            "Mean Ambiguity",
            f'{metrics["mean_ambiguous"]:.3f}%',
        )


# ============================================================
# DISTRIBUTION CHART
# ============================================================

def create_distribution_chart(
    data: pd.DataFrame,
    column: str,
    title: str,
    y_label: str,
):
    """Create a variant-based distribution chart."""

    fig = px.box(
        data,

        x="variant",
        y=column,

        color="variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "variant": VARIANT_ORDER,
        },

        points="all",

        hover_name="accession",

        labels={
            "variant": "Variant",
            column: y_label,
        },

        title=title,
    )

    fig.update_traces(
        marker={
            "size": 6,
            "opacity": 0.85,
        },
        line={
            "width": 1.5,
        },
    )

    fig.update_layout(
        showlegend=False,
        boxgap=0.4,
    )

    fig.update_xaxes(
        title=None,
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# NUCLEOTIDE COMPOSITION
# ============================================================

def calculate_nucleotide_composition(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate pooled nucleotide percentages per variant."""

    count_columns = {
        "a_count": "A",
        "t_count": "T",
        "g_count": "G",
        "c_count": "C",
        "n_count": "N",
        "other_ambiguous_count": "Other ambiguous",
    }

    rows = []

    for variant, group in data.groupby("variant"):

        total_length = group["length"].sum()

        if total_length == 0:
            continue

        for column, nucleotide in count_columns.items():

            count = group[column].sum()

            rows.append({
                "Variant": variant,

                "Nucleotide": nucleotide,

                "Count": int(count),

                "Percentage": float(
                    count / total_length * 100
                ),
            })

    return pd.DataFrame(
        rows,
        columns=[
            "Variant",
            "Nucleotide",
            "Count",
            "Percentage",
        ],
    )


def create_composition_chart(
    data: pd.DataFrame,
):
    """Create a stacked nucleotide composition chart."""

    composition = calculate_nucleotide_composition(
        data
    )

    fig = px.bar(
        composition,

        x="Variant",
        y="Percentage",

        color="Nucleotide",

        color_discrete_map=NUCLEOTIDE_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
            "Nucleotide": list(
                NUCLEOTIDE_COLORS.keys()
            ),
        },

        hover_data={
            "Count": ":,",
            "Percentage": ":.3f",
        },

        title="Nucleotide Composition by Variant",
    )

    fig.update_layout(
        barmode="stack",
        legend_title_text="Nucleotide",
    )

    fig.update_xaxes(
        title=None,
    )

    fig.update_yaxes(
        title="Percentage (%)",
        range=[0, 100],
    )

    return style_plotly(
        fig,
        height=420,
    )


# ============================================================
# VARIANT SUMMARY TABLE
# ============================================================

def render_variant_summary(
    data: pd.DataFrame,
) -> None:
    """Display selected variant statistics."""

    columns = [
        "variant",
        "genome_count",
        "length_min",
        "length_max",
        "length_mean",
        "gc_content_mean",
        "n_percentage_mean",
        "ambiguous_percentage_mean",
    ]

    summary = data.loc[:, columns].copy()

    labels = {
        "variant": "Variant",
        "genome_count": "Genomes",
        "length_min": "Min Length",
        "length_max": "Max Length",
        "length_mean": "Mean Length",
        "gc_content_mean": "Mean GC (%)",
        "n_percentage_mean": "Mean N (%)",
        "ambiguous_percentage_mean": "Mean Ambiguity (%)",
    }

    render_interactive_table(
        summary,

        key="preprocessing_variant_summary",

        title="Variant Statistics Summary",

        description=(
            "Descriptive genome length and sequence quality "
            "statistics for each variant."
        ),

        filter_columns=["variant"],

        column_labels=labels,

        precision=3,

        height=280,

        enable_pagination=False,

        filename="preprocessing_variant_summary.csv",
    )


# ============================================================
# QUALITY OVERVIEW TAB
# ============================================================

def render_quality_overview(
    genomes: pd.DataFrame,
    variants: pd.DataFrame,
) -> None:
    """Display genome length and quality statistics."""

    st.subheader("Genome Quality Overview")

    left, right = st.columns(2)

    with left:

        fig = create_distribution_chart(
            genomes,
            column="length",
            title="Genome Length Distribution",
            y_label="Genome Length (bp)",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_length_chart",
        )

    with right:

        fig = create_distribution_chart(
            genomes,
            column="gc_content",
            title="GC Content Distribution",
            y_label="GC Content (%)",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_gc_chart",
        )

    render_variant_summary(
        variants
    )

    with st.expander(
        "Complete Variant Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            variants,

            key="preprocessing_full_variant_stats",

            filter_columns=["variant"],

            filename="variant_statistics.csv",

            height=350,

            precision=4,
        )


# ============================================================
# NUCLEOTIDE COMPOSITION TAB
# ============================================================

def render_composition_tab(
    genomes: pd.DataFrame,
) -> None:
    """Display nucleotide composition and ambiguity statistics."""

    st.subheader("Nucleotide Composition")

    st.plotly_chart(
        create_composition_chart(genomes),

        width="stretch",

        key="preprocessing_composition_chart",
    )

    st.caption(
        "Percentages represent pooled nucleotide counts "
        "divided by the total sequence length within each variant."
    )

    left, right = st.columns(2)

    with left:

        fig = create_distribution_chart(
            genomes,

            column="n_percentage",

            title="N Content Distribution",

            y_label="N Content (%)",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_n_chart",
        )

    with right:

        fig = create_distribution_chart(
            genomes,

            column="ambiguous_percentage",

            title="Ambiguous Nucleotide Distribution",

            y_label="Ambiguous Content (%)",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_ambiguity_chart",
        )

    render_interactive_table(
        genomes,

        key="preprocessing_genome_statistics",

        title="Genome-Level Statistics",

        description=(
            "Nucleotide counts, percentages and sequence "
            "quality statistics for individual genomes."
        ),

        filter_columns=["variant"],

        filename="genome_statistics.csv",

        height=420,

        precision=4,
    )


# ============================================================
# PREPROCESSING PIPELINE
# ============================================================

PIPELINE_STEPS = [
    (
        "Data Loading",
        "Load reference and variant genome sequences.",
    ),
    (
        "Sequence Validation",
        "Check sequence lengths and nucleotide content.",
    ),
    (
        "Metadata Validation",
        "Verify sequence and metadata consistency.",
    ),
    (
        "Data Cleaning",
        "Identify duplicates and missing metadata.",
    ),
    (
        "Header Standardization",
        "Assign consistent sequence identifiers.",
    ),
    (
        "Data Integration",
        "Combine genome and metadata records.",
    ),
    (
        "Descriptive Statistics",
        "Calculate genome and variant-level statistics.",
    ),
    (
        "Data Export",
        "Export processed sequences and analysis results.",
    ),
]


def render_pipeline_steps() -> None:
    """Display the preprocessing workflow."""

    st.subheader("Preprocessing Workflow")

    for index, (title, description) in enumerate(
        PIPELINE_STEPS,
        start=1,
    ):

        st.html(
            f"""
            <div style="
                display: flex;
                align-items: center;
                gap: 14px;
                padding: 13px 16px;
                border: 1px solid {COLORS["border"]};
                border-radius: 9px;
                background: {COLORS["surface"]};
                margin-bottom: 6px;
            ">

                <div style="
                    display: flex;
                    align-items: center;
                    justify-content: center;
                    min-width: 34px;
                    height: 34px;
                    border-radius: 8px;
                    background: {COLORS["lavender"]};
                    color: {COLORS["heading"]};
                    font-size: 13px;
                    font-weight: 600;
                ">
                    {index:02d}
                </div>

                <div>
                    <div style="
                        font-size: 14px;
                        font-weight: 600;
                        color: {COLORS["heading"]};
                    ">
                        {escape(title)}
                    </div>

                    <div style="
                        font-size: 12px;
                        color: {COLORS["muted"]};
                    ">
                        {escape(description)}
                    </div>
                </div>

            </div>
            """
        )


# ============================================================
# VALIDATION STATUS CHART
# ============================================================

def create_validation_status_chart(
    data: pd.DataFrame,
    title: str,
):
    """Summarize the recorded validation status values."""

    summary = (
        data["status"]
        .fillna("Unknown")
        .astype(str)
        .value_counts()
        .rename_axis("Status")
        .reset_index(name="Count")
    )

    fig = px.bar(
        summary,

        x="Status",
        y="Count",

        color="Status",

        color_discrete_sequence=[
            "#92B5A4",
            "#DFB28D",
            "#D89AB5",
            "#AC95C8",
        ],

        title=title,

        text="Count",
    )

    fig.update_layout(
        showlegend=False,
    )

    fig.update_traces(
        textposition="outside",
    )

    fig.update_xaxes(
        title=None,
    )

    fig.update_yaxes(
        title="Records",
        rangemode="tozero",
    )

    return style_plotly(
        fig,
        height=300,
    )


# ============================================================
# VALIDATION TAB
# ============================================================

def render_validation_tab(
    tables: dict,
) -> None:
    """Display pipeline stages and exported validation results."""

    render_pipeline_steps()

    st.divider()

    st.subheader("Validation Results")

    left, right = st.columns(2)

    with left:

        fig = create_validation_status_chart(
            tables["Sequence validation"],
            "Sequence Validation Status",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_sequence_validation_chart",
        )

    with right:

        fig = create_validation_status_chart(
            tables["Metadata validation"],
            "Metadata Validation Status",
        )

        st.plotly_chart(
            fig,
            width="stretch",
            key="preprocessing_metadata_validation_chart",
        )

    validation_tables = [
        "Data loading",
        "Sequence validation",
        "Metadata validation",
        "Missing metadata",
        "Duplicate sequences",
        "Header mapping",
        "Data integration",
        "Export validation",
    ]

    selected = st.selectbox(
        "Select validation table",

        options=validation_tables,

        key="preprocessing_selected_validation",
    )

    data = tables[selected]

    if data.empty:

        if selected == "Duplicate sequences":

            st.success(
                "No duplicate sequence records were reported."
            )

        else:

            st.info(
                "No records were reported in this table."
            )

    else:

        filters = [
            column
            for column in ["variant", "status"]
            if column in data.columns
        ]

        render_interactive_table(
            data,

            key=f"preprocessing_validation_{selected}",

            title=selected.title(),

            filter_columns=filters,

            filename=TABLE_FILES[selected],

            height=420,
        )


# ============================================================
# FIGURE GALLERY TAB
# ============================================================

def render_figures_tab() -> None:
    """Display original exported preprocessing figures."""

    st.subheader("Preprocessing Figure Gallery")

    st.caption(
        "Original figures generated by the preprocessing pipeline."
    )

    selected_figure = st.selectbox(
        "Select figure",

        options=list(FIGURE_FILES.keys()),

        key="preprocessing_figure_selector",
    )

    filename = FIGURE_FILES[selected_figure]

    path = get_figure_path(
        STAGE,
        filename,
    )

    image_bytes = load_bytes(path)

    st.image(
        image_bytes,

        caption=selected_figure,

        width="stretch",
    )

    st.download_button(
        label="Download Figure",

        data=image_bytes,

        file_name=filename,

        mime="image/png",

        icon=":material/download:",

        key="preprocessing_download_figure",
    )


# ============================================================
# REPORTS TAB
# ============================================================

def render_reports_tab() -> None:
    """Display preprocessing reports and pipeline logs."""

    st.subheader("Preprocessing Reports")

    report_options = {
        **REPORT_FILES,

        "Unit Testing Report":
            "preprocessing_unit_testing_report.txt",

        "Pipeline Log":
            "preprocessing_pipeline.log",
    }

    selected = st.selectbox(
        "Select report",

        options=list(report_options.keys()),

        key="preprocessing_report_selector",
    )

    filename = report_options[selected]

    if selected == "Unit Testing Report":

        path = (
            Path("results")
            / "reports"
            / "tests"
            / filename
        )

        content = load_text(path)

    elif selected == "Pipeline Log":

        path = (
            Path("results")
            / "logs"
            / "preprocessing"
            / filename
        )

        content = load_log(
            path,
            last_lines=300,
        )

    else:

        path = get_report_path(
            STAGE,
            filename,
        )

        content = load_text(path)

    with st.container(
        height=520,
        border=True,
    ):

        st.code(
            content,
            language="text",
        )

    st.download_button(
        label="Download Report",

        data=load_bytes(path),

        file_name=filename,

        mime="text/plain",

        icon=":material/download:",

        key="preprocessing_download_report",
    )


# ============================================================
# MAIN PREPROCESSING PAGE
# ============================================================

def render_preprocessing() -> None:
    """Render the complete preprocessing dashboard page."""

    render_preprocessing_header()

    try:

        tables = load_preprocessing_tables()

    except Exception as exc:

        st.error(
            f"Preprocessing results could not be loaded: {exc}"
        )

        return

    tables = {
        name: prepare_display_data(data)
        for name, data in tables.items()
    }

    genomes = tables["Genome statistics"]
    variants = tables["Variant statistics"]
    duplicates = tables["Duplicate sequences"]

    if genomes.empty:

        st.warning(
            "No genome statistics are available."
        )

        return

    metrics = calculate_preprocessing_metrics(
        genomes,
        duplicates,
    )

    render_preprocessing_metrics(
        metrics
    )

    st.divider()

    (
        quality_tab,
        composition_tab,
        validation_tab,
        figures_tab,
        reports_tab,
    ) = st.tabs([
        "Quality Overview",
        "Composition",
        "Validation",
        "Figures",
        "Reports",
    ])

    with quality_tab:

        render_quality_overview(
            genomes,
            variants,
        )

    with composition_tab:

        render_composition_tab(
            genomes,
        )

    with validation_tab:

        render_validation_tab(
            tables,
        )

    with figures_tab:

        render_figures_tab()

    with reports_tab:

        render_reports_tab()


# Compatible alternative page entry point.

def render_preprocessing_page() -> None:
    """Render the preprocessing page."""

    render_preprocessing()