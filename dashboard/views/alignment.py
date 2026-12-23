"""Sequence alignment analysis page for the GenomeLab dashboard."""

from html import escape
from pathlib import Path

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from dashboard.theme import (
    COLORS,
    VARIANT_COLORS,
    style_plotly,
)

from dashboard.data_loader import (
    resolve_path,
    load_csv,
    load_fasta,
    load_alignment,
    load_bytes,
    load_text,
    load_log,
    get_table_path,
)

from dashboard.components.tables import (
    render_interactive_table,
)


# ============================================================
# CONFIGURATION
# ============================================================

STAGE = "alignment"

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

GLOBAL_FASTA = Path(
    "data/aligned/global_pairwise_alignments.fasta"
)

LOCAL_FASTA = Path(
    "data/aligned/local_pairwise_alignments.fasta"
)

TABLE_FILES = {
    "statistics": "alignment_statistics.csv",
    "global": "global_alignment_results.csv",
    "local": "local_alignment_results.csv",
    "dot_plot": "dot_plot_results.csv",
    "coordinates": "dot_plot_coordinates.csv",
    "overall": "overall_alignment_statistics.csv",
    "variants": "variant_alignment_statistics.csv",
}

NUCLEOTIDE_COLORS = {
    "A": "#F0D4E0",
    "T": "#D6E2EF",
    "G": "#D5E7DC",
    "C": "#F2DECA",
    "N": "#DDD4EA",
    "-": "#E1DCE4",
}

DEFAULT_WINDOW_SIZE = 80

MAX_WINDOW_SIZE = 200


# ============================================================
# DATA LOADING
# ============================================================

def load_alignment_tables() -> dict:
    """Load all exported sequence alignment tables."""

    return {
        name: load_csv(
            get_table_path(STAGE, filename)
        )
        for name, filename in TABLE_FILES.items()
    }


def get_sequence_variant(sequence_id: str) -> str:
    """Extract the variant name from a standardized identifier."""

    return str(sequence_id).split("_", 1)[0].title()


def prepare_alignment_table(
    data: pd.DataFrame,
) -> pd.DataFrame:
    """Prepare an independent display copy of a result table."""

    result = data.copy()

    if "Variant" in result.columns:

        result["Variant"] = (
            result["Variant"]
            .astype(str)
            .str.title()
        )

    elif "sequence_id" in result.columns:

        result.insert(
            0,
            "Variant",
            result["sequence_id"].map(
                get_sequence_variant
            ),
        )

    elif "Sequence_ID" in result.columns:

        result.insert(
            0,
            "Variant",
            result["Sequence_ID"].map(
                get_sequence_variant
            ),
        )

    return result


# ============================================================
# PAIRWISE FASTA PARSING
# ============================================================

def parse_pairwise_records(records) -> dict:
    """Group reference and query records by genome identifier."""

    pairs = {}

    for record in records:

        if "|" not in record.id:

            raise ValueError(
                f"Invalid pairwise record ID: {record.id}"
            )

        sequence_id, role = record.id.rsplit("|", 1)

        role = role.lower()

        if role not in {"reference", "query"}:

            raise ValueError(
                f"Unknown pairwise record role: {role}"
            )

        pair = pairs.setdefault(
            sequence_id,
            {},
        )

        if role in pair:

            raise ValueError(
                f"Duplicate {role} record: {sequence_id}"
            )

        pair[role] = str(record.seq).upper()

    for sequence_id, pair in pairs.items():

        if set(pair) != {"reference", "query"}:

            raise ValueError(
                f"Incomplete alignment pair: {sequence_id}"
            )

        if len(pair["reference"]) != len(pair["query"]):

            raise ValueError(
                f"Unequal alignment lengths: {sequence_id}"
            )

    return pairs


def load_pairwise_alignments(
    path: str | Path,
) -> dict:
    """Load and validate pairwise FASTA records."""

    records = load_fasta(path)

    return parse_pairwise_records(records)


# ============================================================
# ALIGNMENT METRICS
# ============================================================

def calculate_alignment_metrics(
    alignment,
    overall: pd.DataFrame,
) -> dict:
    """Calculate summary metrics from existing alignment results."""

    if overall.empty:

        raise ValueError(
            "Overall alignment statistics are unavailable."
        )

    row = overall.iloc[0]

    return {
        "genomes": len(alignment),

        "alignment_length":
            alignment.get_alignment_length(),

        "comparisons":
            int(row["total_comparisons"]),

        "variants":
            int(row["variant_count"]),

        "nw_score":
            float(row["mean_nw_score"]),

        "sw_score":
            float(row["mean_sw_score"]),

        "nw_identity":
            float(row["mean_nw_identity"]),

        "sw_identity":
            float(row["mean_sw_identity"]),

        "dot_plot_rate":
            float(row["mean_dot_plot_rate"]),

        "equal_scores":
            int(row["equal_score_count"]),
    }


def render_alignment_metrics(
    metrics: dict,
) -> None:
    """Render alignment summary metric cards."""

    c1, c2, c3, c4 = st.columns(4)

    c1.metric(
        "Aligned Genomes",
        metrics["genomes"],
    )

    c2.metric(
        "Alignment Length",
        f'{metrics["alignment_length"]:,}',
    )

    c3.metric(
        "Pairwise Comparisons",
        metrics["comparisons"],
    )

    c4.metric(
        "Variants",
        metrics["variants"],
    )

    c5, c6, c7, c8 = st.columns(4)

    c5.metric(
        "Mean NW Score",
        f'{metrics["nw_score"]:.2f}',
    )

    c6.metric(
        "Mean SW Score",
        f'{metrics["sw_score"]:.2f}',
    )

    c7.metric(
        "Mean NW Identity",
        f'{metrics["nw_identity"]:.2f}%',
    )

    c8.metric(
        "Mean Dot Plot Rate",
        f'{metrics["dot_plot_rate"]:.2f}%',
    )


# ============================================================
# PAGE HEADER
# ============================================================

def render_alignment_header() -> None:
    """Render the sequence alignment page header."""

    st.html(
        """
        <div class="page-header">
            <h1>Sequence Alignment</h1>
            <p>
                Explore multiple, global and local sequence
                alignments, similarity statistics and dot plots.
            </p>
        </div>
        """
    )


# ============================================================
# SEQUENCE VIEWER STYLES
# ============================================================

ALIGNMENT_VIEWER_CSS = """
<style>

.alignment-scroll {
    max-width: 100%;
    overflow-x: auto;

    background: #FAF7F8;

    border: 1px solid #DDD5E0;
    border-radius: 10px;

    padding: 14px;

    scrollbar-width: thin;
    scrollbar-color: #B9A8C3 transparent;
}

.alignment-row {
    display: flex;

    align-items: center;

    width: max-content;

    margin-bottom: 5px;
}

.alignment-label {
    min-width: 190px;
    width: 190px;

    padding-right: 10px;

    font-size: 11px;
    font-weight: 500;
    color: #55465E;

    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
}

.alignment-cell {
    display: inline-flex;

    align-items: center;
    justify-content: center;

    width: 24px;
    min-width: 24px;
    height: 27px;

    margin-right: 2px;

    border-radius: 4px;

    font-family: Consolas, monospace;
    font-weight: 600;
    font-size: 13px;

    color: #493E50;

    box-sizing: border-box;
}

.alignment-position {
    display: inline-flex;

    align-items: center;
    justify-content: center;

    min-width: 24px;
    width: 24px;
    height: 22px;

    margin-right: 2px;

    font-family: Consolas, monospace;
    font-size: 9px;
    font-weight: 400;

    color: #75697C;
}

.alignment-legend {
    display: flex;

    align-items: center;
    flex-wrap: wrap;

    gap: 12px;

    margin-bottom: 12px;
}

.alignment-legend-item {
    display: flex;
    align-items: center;

    gap: 5px;

    font-size: 11px;
    color: #55465E;
}

.alignment-legend-color {
    width: 14px;
    height: 14px;

    border-radius: 3px;
}

</style>
"""


# ============================================================
# ALIGNMENT HTML GENERATION
# ============================================================

def build_alignment_html(
    rows: list[tuple[str, str]],
    start: int,
    end: int,
    highlight_differences: bool = True,
) -> str:
    """Build a colored alignment window using 1-based positions."""

    if not rows:

        raise ValueError(
            "At least one aligned sequence is required."
        )

    alignment_length = len(rows[0][1])

    if not 1 <= start <= end <= alignment_length:

        raise ValueError(
            "Invalid alignment interval."
        )

    if end - start + 1 > MAX_WINDOW_SIZE:

        raise ValueError(
            "Requested alignment window is too large."
        )

    if any(
        len(sequence) != alignment_length
        for _, sequence in rows
    ):

        raise ValueError(
            "All displayed sequences must have equal length."
        )

    reference = rows[0][1].upper()

    parts = [
        ALIGNMENT_VIEWER_CSS,
        '<div class="alignment-scroll">',
    ]

    # Position ruler

    parts.append(
        '<div class="alignment-row">'
        '<div class="alignment-label">Alignment position</div>'
    )

    for position in range(start, end + 1):

        label = (
            str(position)
            if position == start or position % 10 == 0
            else ""
        )

        parts.append(
            f'<span class="alignment-position">'
            f'{label}</span>'
        )

    parts.append("</div>")

    # Sequence rows

    for row_index, (name, sequence) in enumerate(rows):

        sequence = sequence.upper()

        parts.append(
            '<div class="alignment-row">'
        )

        parts.append(
            f'<div class="alignment-label" '
            f'title="{escape(name)}">'
            f'{escape(name)}</div>'
        )

        for index in range(start - 1, end):

            base = sequence[index]

            color = NUCLEOTIDE_COLORS.get(
                base,
                "#DDD5E0",
            )

            different = (
                row_index > 0
                and base != reference[index]
            )

            border = (
                "2px solid #A35E79"
                if highlight_differences and different
                else "2px solid transparent"
            )

            tooltip = (
                f"Alignment position {index + 1}: "
                f"{base}"
            )

            parts.append(
                f'<span class="alignment-cell" '
                f'title="{escape(tooltip)}" '
                f'style="background:{color};'
                f'border-bottom:{border};">'
                f'{escape(base)}</span>'
            )

        parts.append("</div>")

    parts.append("</div>")

    return "".join(parts)


# ============================================================
# ALIGNMENT LEGEND
# ============================================================

def render_alignment_legend() -> None:
    """Display nucleotide color meanings."""

    parts = [
        ALIGNMENT_VIEWER_CSS,
        '<div class="alignment-legend">',
    ]

    for base, color in NUCLEOTIDE_COLORS.items():

        label = (
            "Gap"
            if base == "-"
            else base
        )

        parts.append(
            f"""
            <div class="alignment-legend-item">

                <span
                    class="alignment-legend-color"
                    style="background:{color};"
                ></span>

                {escape(label)}

            </div>
            """
        )

    parts.append(
        """
        <div class="alignment-legend-item">
            <span
                class="alignment-legend-color"
                style="
                    background:#FAF7F8;
                    border-bottom:2px solid #A35E79;
                "
            ></span>
            Difference from displayed reference
        </div>
        """
    )

    parts.append("</div>")

    st.html("".join(parts))


# ============================================================
# ALIGNMENT WINDOW CONTROLS
# ============================================================

def render_window_controls(
    alignment_length: int,
    key: str,
) -> tuple[int, int]:
    """Select a bounded alignment window."""

    c1, c2 = st.columns(2)

    with c1:

        start = st.number_input(
            "Start position",

            min_value=1,

            max_value=alignment_length,

            value=1,

            step=1,

            key=f"{key}_start",
        )

    with c2:

        window_size = st.selectbox(
            "Window size",

            options=[20, 40, 80, 120, 160, 200],

            index=2,

            key=f"{key}_window",
        )

    end = min(
        int(start) + int(window_size) - 1,
        alignment_length,
    )

    st.caption(
        f"Alignment columns {int(start):,}–{end:,} "
        f"of {alignment_length:,}"
    )

    return int(start), end


# ============================================================
# METHOD COMPARISON CHART
# ============================================================

def create_method_comparison_chart(
    variants: pd.DataFrame,
    metric: str,
):
    """Compare global and local alignment statistics."""

    mapping = {
        "Score": [
            "NW_Mean_Score",
            "SW_Mean_Score",
        ],

        "Identity (%)": [
            "NW_Mean_Identity",
            "SW_Mean_Identity",
        ],

        "Execution Time (s)": [
            "NW_Mean_Time",
            "SW_Mean_Time",
        ],
    }

    columns = mapping[metric]

    fig = go.Figure()

    colors = [
        "#AC95C8",
        "#D89AB5",
    ]

    methods = [
        "Needleman–Wunsch",
        "Smith–Waterman",
    ]

    for column, method, color in zip(
        columns,
        methods,
        colors,
    ):

        fig.add_trace(
            go.Bar(
                x=variants["Variant"],

                y=variants[column],

                name=method,

                marker_color=color,

                hovertemplate=(
                    "%{x}<br>"
                    "%{y:.4f}"
                    "<extra></extra>"
                ),
            )
        )

    fig.update_layout(
        title=f"Mean Alignment {metric}",

        barmode="group",

        yaxis_title=metric,

        xaxis_title=None,

        legend={
            "orientation": "h",
            "y": -0.2,
        },
    )

    fig.update_xaxes(
        categoryorder="array",
        categoryarray=VARIANT_ORDER,
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# VARIANT BAR CHART
# ============================================================

def create_variant_bar_chart(
    data: pd.DataFrame,
    column: str,
    title: str,
    y_label: str,
):
    """Create a variant-colored alignment statistic chart."""

    fig = px.bar(
        data,

        x="Variant",
        y=column,

        color="Variant",

        color_discrete_map=VARIANT_COLORS,

        category_orders={
            "Variant": VARIANT_ORDER,
        },

        title=title,

        labels={
            column: y_label,
        },
    )

    fig.update_layout(
        showlegend=False,
        xaxis_title=None,
    )

    return style_plotly(
        fig,
        height=380,
    )


# ============================================================
# OVERVIEW TAB
# ============================================================

def render_alignment_overview(
    tables: dict,
) -> None:
    """Display alignment overview and method comparisons."""

    st.subheader("Alignment Method Comparison")

    variants = prepare_alignment_table(
        tables["variants"]
    )

    st.info(
        "MAFFT aligns the complete genomes. "
        "Needleman–Wunsch, Smith–Waterman and Dot Plot "
        "results are based on the Spike RBD region."
    )

    c1, c2 = st.columns(2)

    with c1:

        st.plotly_chart(
            create_method_comparison_chart(
                variants,
                "Score",
            ),

            width="stretch",

            key="alignment_score_comparison",
        )

    with c2:

        st.plotly_chart(
            create_method_comparison_chart(
                variants,
                "Identity (%)",
            ),

            width="stretch",

            key="alignment_identity_comparison",
        )

    c3, c4 = st.columns(2)

    with c3:

        st.plotly_chart(
            create_method_comparison_chart(
                variants,
                "Execution Time (s)",
            ),

            width="stretch",

            key="alignment_time_comparison",
        )

    with c4:

        st.plotly_chart(
            create_variant_bar_chart(
                variants,

                column="DP_Mean_Rate",

                title="Mean Dot Plot Diagonal Rate",

                y_label="Diagonal Rate (%)",
            ),

            width="stretch",

            key="alignment_dot_rate_comparison",
        )

    summary_columns = [
        "Variant",
        "Genome_Count",
        "NW_Mean_Score",
        "SW_Mean_Score",
        "NW_Mean_Identity",
        "SW_Mean_Identity",
        "DP_Mean_Rate",
    ]

    render_interactive_table(
        variants[summary_columns],

        key="alignment_variant_summary",

        title="Variant Alignment Summary",

        filter_columns=["Variant"],

        enable_pagination=False,

        precision=3,

        height=260,

        filename="alignment_variant_summary.csv",
    )

    with st.expander(
        "Complete Variant Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            variants,

            key="alignment_full_variant_statistics",

            filter_columns=["Variant"],

            precision=4,

            filename="variant_alignment_statistics.csv",
        )

    with st.expander(
        "Genome-Level Alignment Statistics",
        icon=":material/table_chart:",
    ):

        data = prepare_alignment_table(
            tables["statistics"]
        )

        render_interactive_table(
            data,

            key="alignment_full_genome_statistics",

            filter_columns=["Variant"],

            filename="alignment_statistics.csv",
        )

    with st.expander(
        "Overall Alignment Statistics",
        icon=":material/table_chart:",
    ):

        render_interactive_table(
            tables["overall"],

            key="alignment_overall_statistics",

            enable_pagination=False,

            filename="overall_alignment_statistics.csv",
        )


# ============================================================
# MULTIPLE SEQUENCE ALIGNMENT TAB
# ============================================================

def render_msa_tab(alignment) -> None:
    """Display the MAFFT multiple sequence alignment."""

    st.subheader("Multiple Sequence Alignment – MAFFT")

    st.caption(
        "Positions displayed here refer to alignment columns, "
        "not ungapped reference-genome coordinates."
    )

    records = {
        record.id: str(record.seq).upper()
        for record in alignment
    }

    reference_ids = [
        sequence_id
        for sequence_id in records
        if get_sequence_variant(sequence_id) == "Reference"
    ]

    if not reference_ids:

        st.error(
            "Reference sequence was not found in the alignment."
        )

        return

    reference_id = reference_ids[0]

    alignment_length = (
        alignment.get_alignment_length()
    )

    left, right = st.columns(2)

    left.metric(
        "Alignment Columns",
        f"{alignment_length:,}",
    )

    right.metric(
        "Reference Gap Columns",
        records[reference_id].count("-"),
    )

    variant = st.selectbox(
        "Select variant",

        options=["All variants", *VARIANT_ORDER[1:]],

        key="msa_variant",
    )

    available_ids = [
        sequence_id
        for sequence_id in records
        if sequence_id != reference_id

        and (
            variant == "All variants"
            or get_sequence_variant(sequence_id) == variant
        )
    ]

    selected_ids = st.multiselect(
        "Select genomes",

        options=available_ids,

        default=available_ids[:5],

        key=f"msa_genomes_{variant}",
    )

    start, end = render_window_controls(
        alignment_length,
        key="msa_viewer",
    )

    highlight = st.checkbox(
        "Highlight differences from the reference",

        value=True,

        key="msa_highlight",
    )

    rows = [
        (
            reference_id,
            records[reference_id],
        )
    ]

    rows.extend(
        (sequence_id, records[sequence_id])
        for sequence_id in selected_ids
    )

    render_alignment_legend()

    st.html(
        build_alignment_html(
            rows,
            start,
            end,
            highlight_differences=highlight,
        )
    )

    gap_rows = []

    for sequence_id, sequence in records.items():

        gap_rows.append({
            "Sequence_ID": sequence_id,

            "Variant": get_sequence_variant(
                sequence_id
            ),

            "Alignment_Length": len(sequence),

            "Gap_Count": sequence.count("-"),

            "Gap_Percentage": (
                sequence.count("-")
                / len(sequence)
                * 100
            ),
        })

    gap_data = pd.DataFrame(gap_rows)

    st.plotly_chart(
        create_variant_bar_chart(
            gap_data.groupby(
                "Variant",
                as_index=False,
            )["Gap_Count"].mean(),

            column="Gap_Count",

            title="Mean Gap Count by Variant",

            y_label="Mean Gap Count",
        ),

        width="stretch",

        key="msa_gap_chart",
    )

    render_interactive_table(
        gap_data,

        key="msa_gap_statistics",

        title="Multiple Sequence Alignment Statistics",

        filter_columns=["Variant"],

        filename="msa_gap_statistics.csv",
    )

    st.download_button(
        "Download Multiple Sequence Alignment",

        data=load_bytes(
            "data/aligned/aligned_genomes.fasta"
        ),

        file_name="aligned_genomes.fasta",

        mime="text/plain",

        icon=":material/download:",

        key="msa_download_fasta",
    )


# ============================================================
# PAIRWISE DIFFERENCE STATISTICS
# ============================================================

def calculate_pairwise_column_counts(
    reference: str,
    query: str,
) -> dict:
    """Count visible character relations in a pairwise alignment."""

    if len(reference) != len(query):

        raise ValueError(
            "Pairwise sequences must have equal lengths."
        )

    counts = {
        "matches": 0,
        "mismatches": 0,
        "gap_columns": 0,
        "ambiguous_columns": 0,
    }

    standard = set("ACGT")

    for a, b in zip(
        reference.upper(),
        query.upper(),
    ):

        if a == "-" or b == "-":

            counts["gap_columns"] += 1

        elif a not in standard or b not in standard:

            counts["ambiguous_columns"] += 1

        elif a == b:

            counts["matches"] += 1

        else:

            counts["mismatches"] += 1

    return counts


# ============================================================
# PAIRWISE ALIGNMENT TAB
# ============================================================

def render_pairwise_tab(
    data: pd.DataFrame,
    pairs: dict,
    method: str,
    key: str,
    fasta_path: Path,
) -> None:
    """Display global or local pairwise alignment results."""

    data = prepare_alignment_table(data)

    st.subheader(method)

    st.caption(
        "Region: Spike RBD. "
        "Scores and identities are loaded from exported results."
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Comparisons",
        len(data),
    )

    c2.metric(
        "Mean Score",
        f'{data["alignment_score"].mean():.2f}',
    )

    c3.metric(
        "Mean Identity",
        f'{data["sequence_identity"].mean():.2f}%',
    )

    left, right = st.columns(2)

    variant_summary = (
        data.groupby(
            "Variant",
            as_index=False,
        )
        .agg(
            Mean_Score=(
                "alignment_score",
                "mean",
            ),

            Mean_Mismatches=(
                "mismatches",
                "mean",
            ),
        )
    )

    with left:

        st.plotly_chart(
            create_variant_bar_chart(
                variant_summary,

                column="Mean_Score",

                title="Mean Alignment Score",

                y_label="Score",
            ),

            width="stretch",

            key=f"{key}_score_chart",
        )

    with right:

        st.plotly_chart(
            create_variant_bar_chart(
                variant_summary,

                column="Mean_Mismatches",

                title="Mean Mismatch Count",

                y_label="Mismatches",
            ),

            width="stretch",

            key=f"{key}_mismatch_chart",
        )

    if "reference_coverage" in data.columns:

        coverage = (
            data.groupby(
                "Variant",
                as_index=False,
            )[
                [
                    "reference_coverage",
                    "query_coverage",
                ]
            ].mean()
        )

        fig = px.bar(
            coverage,

            x="Variant",

            y=[
                "reference_coverage",
                "query_coverage",
            ],

            barmode="group",

            color_discrete_sequence=[
                "#AC95C8",
                "#D89AB5",
            ],

            title="Local Alignment Coverage",

            labels={
                "value": "Coverage (%)",
                "variable": "Coverage type",
            },
        )

        st.plotly_chart(
            style_plotly(fig, height=350),

            width="stretch",

            key=f"{key}_coverage_chart",
        )

    st.divider()

    st.subheader("Pairwise Sequence Viewer")

    variant = st.selectbox(
        "Select variant",

        options=["All variants", *VARIANT_ORDER[1:]],

        key=f"{key}_variant",
    )

    available = [
        sequence_id
        for sequence_id in pairs

        if variant == "All variants"
        or get_sequence_variant(sequence_id) == variant
    ]

    if not available:

        st.warning(
            "No pairwise alignments are available."
        )

        return

    sequence_id = st.selectbox(
        "Select genome",

        options=available,

        key=f"{key}_genome",
    )

    pair = pairs[sequence_id]

    selected_result = data.loc[
        data["sequence_id"] == sequence_id
    ]

    if not selected_result.empty:

        result = selected_result.iloc[0]

        m1, m2, m3, m4 = st.columns(4)

        m1.metric(
            "Alignment Score",
            f'{result["alignment_score"]:g}',
        )

        m2.metric(
            "Identity",
            f'{result["sequence_identity"]:.2f}%',
        )

        m3.metric(
            "Mismatches",
            int(result["mismatches"]),
        )

        m4.metric(
            "Gaps",
            int(result["gaps"]),
        )

    if key == "sw":

        if not selected_result.empty:

            result = selected_result.iloc[0]

            st.caption(
                "Exported local alignment boundaries: "
                f'Reference [{result["start_a"]}, '
                f'{result["end_a"]}), '
                f'Query [{result["start_b"]}, '
                f'{result["end_b"]}).'
            )

    st.caption(
        "Viewer positions are relative to the displayed "
        "pairwise alignment."
    )

    alignment_length = len(pair["reference"])

    start, end = render_window_controls(
        alignment_length,

        key=f"{key}_window_{sequence_id}",
    )

    render_alignment_legend()

    rows = [
        ("Reference", pair["reference"]),
        (sequence_id, pair["query"]),
    ]

    st.html(
        build_alignment_html(
            rows,

            start,

            end,

            highlight_differences=True,
        )
    )

    window_counts = calculate_pairwise_column_counts(
        pair["reference"][start - 1:end],
        pair["query"][start - 1:end],
    )

    st.caption(
        "Displayed window: "
        f'{window_counts["matches"]} exact matches · '
        f'{window_counts["mismatches"]} mismatches · '
        f'{window_counts["gap_columns"]} gap columns · '
        f'{window_counts["ambiguous_columns"]} ambiguous columns'
    )

    st.download_button(
        "Download Pairwise Alignment FASTA",

        data=load_bytes(fasta_path),

        file_name=fasta_path.name,

        mime="text/plain",

        icon=":material/download:",

        key=f"{key}_download_fasta",
    )

    render_interactive_table(
        data,

        key=f"{key}_results_table",

        title=f"{method} Results",

        filter_columns=["Variant"],

        filename=f"{key}_alignment_results.csv",

        precision=4,
    )


# ============================================================
# INTERACTIVE DOT PLOT
# ============================================================

def create_dot_plot(
    coordinates: pd.DataFrame,
    sequence_id: str,
):
    """Create a dot plot from exported match coordinates."""

    selected = coordinates.loc[
        coordinates["Sequence_ID"] == sequence_id
    ].copy()

    if selected.empty:

        raise ValueError(
            f"No Dot Plot coordinates for {sequence_id}."
        )

    diagonal = (
        selected["Is_Diagonal"]
        .astype(str)
        .str.lower()
        .isin(["true", "1"])
    )

    selected["Match Type"] = diagonal.map({
        True: "Diagonal match",
        False: "Off-diagonal match",
    })

    fig = px.scatter(
        selected,

        x="Reference_Position",

        y="Query_Position",

        color="Match Type",

        color_discrete_map={
            "Diagonal match": "#765886",
            "Off-diagonal match": "#D89AB5",
        },

        title=f"Dot Plot – {sequence_id}",

        labels={
            "Reference_Position":
                "Reference Position",

            "Query_Position":
                "Query Position",
        },

        hover_data={
            "Kmer_Size": True,
        },
    )

    fig.update_traces(
        marker={
            "size": 5,
            "opacity": 0.8,
        }
    )

    fig.update_yaxes(
        scaleanchor="x",
        scaleratio=1,
    )

    fig.update_layout(
        dragmode="zoom",
    )

    return style_plotly(
        fig,
        height=580,
    )


# ============================================================
# DOT PLOT TAB
# ============================================================

def render_dot_plot_tab(
    results: pd.DataFrame,
    coordinates: pd.DataFrame,
) -> None:
    """Display interactive Dot Plot results."""

    data = prepare_alignment_table(
        results
    )

    st.subheader("Dot Plot Analysis")

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Total Matches",
        f'{data["total_matches"].sum():,}',
    )

    c2.metric(
        "Mean Diagonal Rate",
        f'{data["diagonal_match_percentage"].mean():.2f}%',
    )

    c3.metric(
        "K-mer Size",
        int(data["kmer_size"].iloc[0]),
    )

    variant_summary = (
        data.groupby(
            "Variant",
            as_index=False,
        )["diagonal_match_percentage"].mean()
    )

    st.plotly_chart(
        create_variant_bar_chart(
            variant_summary,

            column="diagonal_match_percentage",

            title="Mean Diagonal Match Rate by Variant",

            y_label="Diagonal Match Rate (%)",
        ),

        width="stretch",

        key="dot_plot_variant_summary",
    )

    left, right = st.columns(2)

    with left:

        variant = st.selectbox(
            "Select variant",

            options=VARIANT_ORDER[1:],

            key="dot_plot_variant",
        )

    available = data.loc[
        data["Variant"] == variant,

        "sequence_id",
    ].tolist()

    if not available:

        st.info(
            "No Dot Plot results for this variant."
        )

        return

    with right:

        sequence_id = st.selectbox(
            "Select genome",

            options=available,

            key="dot_plot_genome",
        )

    selected = data.loc[
        data["sequence_id"] == sequence_id
    ].iloc[0]

    m1, m2, m3 = st.columns(3)

    m1.metric(
        "Diagonal Matches",
        int(selected["diagonal_matches"]),
    )

    m2.metric(
        "Off-Diagonal Matches",
        int(selected["off_diagonal_matches"]),
    )

    m3.metric(
        "Diagonal Rate",
        f'{selected["diagonal_match_percentage"]:.2f}%',
    )

    st.plotly_chart(
        create_dot_plot(
            coordinates,
            sequence_id,
        ),

        width="stretch",

        key="interactive_dot_plot",
    )

    st.caption(
        "Each point represents a detected matching k-mer. "
        "Coordinates and diagonal classifications are taken "
        "from the exported Dot Plot results."
    )

    render_interactive_table(
        data,

        key="dot_plot_results_table",

        title="Dot Plot Results",

        filter_columns=["Variant"],

        filename="dot_plot_results.csv",
    )

    with st.expander(
        "Selected Genome Match Coordinates",
        icon=":material/table_chart:",
    ):

        selected_coordinates = coordinates.loc[
            coordinates["Sequence_ID"] == sequence_id
        ]

        render_interactive_table(
            selected_coordinates,

            key="dot_plot_coordinate_table",

            filename=f"{sequence_id}_coordinates.csv",

            height=350,

            precision=0,
        )


# ============================================================
# FIGURE DISCOVERY
# ============================================================

def discover_alignment_figures() -> list[Path]:
    """Discover all original exported alignment figures."""

    directory = resolve_path(
        "results/figures/alignment"
    )

    return sorted(
        Path(directory).rglob("*.png")
    )


# ============================================================
# FIGURES TAB
# ============================================================

def render_alignment_figures() -> None:
    """Display the exported sequence alignment figure gallery."""

    st.subheader("Alignment Figure Gallery")

    figures = discover_alignment_figures()

    if not figures:

        st.info(
            "No alignment figures are available."
        )

        return

    directory = Path(
        resolve_path(
            "results/figures/alignment"
        )
    )

    st.caption(
        f"{len(figures)} original alignment figures available."
    )

    category = st.selectbox(
        "Figure category",

        options=[
            "All figures",
            "General statistics",
            "Individual Dot Plots",
            "Combined Dot Plots",
        ],

        key="alignment_figure_category",
    )

    if category == "General statistics":

        figures = [
            path for path in figures
            if path.parent == directory
        ]

    elif category == "Individual Dot Plots":

        figures = [
            path for path in figures
            if path.parent.name == "dot_plots"
            and "combined" not in path.stem.lower()
        ]

    elif category == "Combined Dot Plots":

        figures = [
            path for path in figures
            if "combined" in path.stem.lower()
        ]

    if not figures:

        st.info(
            "No figures are available in this category."
        )

        return

    selected = st.selectbox(
        "Select figure",

        options=figures,

        format_func=lambda path: (
            path.stem.replace("_", " ").title()
        ),

        key="alignment_selected_figure",
    )

    data = load_bytes(selected)

    st.image(
        data,

        caption=selected.stem.replace("_", " ").title(),

        width="stretch",
    )

    st.download_button(
        "Download Figure",

        data=data,

        file_name=selected.name,

        mime="image/png",

        icon=":material/download:",

        key="alignment_download_figure",
    )


# ============================================================
# REPORT DISCOVERY
# ============================================================

def discover_alignment_reports() -> list[Path]:
    """Discover alignment reports, test report and pipeline log."""

    directory = Path(
        resolve_path(
            "results/reports/alignment"
        )
    )

    reports = sorted(
        directory.glob("*.txt")
    )

    additional = [
        resolve_path(
            "results/reports/tests/"
            "alignment_unit_testing_report.txt"
        ),

        resolve_path(
            "results/logs/alignment/"
            "alignment_pipeline.log"
        ),
    ]

    reports.extend(
        Path(path)
        for path in additional
        if Path(path).is_file()
    )

    return reports


# ============================================================
# REPORTS TAB
# ============================================================

def render_alignment_reports() -> None:
    """Display alignment reports and execution logs."""

    st.subheader("Alignment Reports")

    reports = discover_alignment_reports()

    if not reports:

        st.info(
            "No alignment reports are available."
        )

        return

    selected = st.selectbox(
        "Select report",

        options=reports,

        format_func=lambda path: (
            path.stem.replace("_", " ").title()
        ),

        key="alignment_selected_report",
    )

    if selected.suffix == ".log":

        content = load_log(
            selected,
            last_lines=300,
        )

    else:

        content = load_text(selected)

    with st.container(
        height=520,
        border=True,
    ):

        st.code(
            content,
            language="text",
        )

    st.download_button(
        "Download Report",

        data=load_bytes(selected),

        file_name=selected.name,

        mime="text/plain",

        icon=":material/download:",

        key="alignment_download_report",
    )


# ============================================================
# MAIN ALIGNMENT PAGE
# ============================================================

def render_alignment() -> None:
    """Render the complete sequence alignment analysis page."""

    render_alignment_header()

    try:

        tables = load_alignment_tables()

        alignment = load_alignment()

        global_pairs = load_pairwise_alignments(
            GLOBAL_FASTA
        )

        local_pairs = load_pairwise_alignments(
            LOCAL_FASTA
        )

        metrics = calculate_alignment_metrics(
            alignment,
            tables["overall"],
        )

    except Exception as exc:

        st.error(
            f"Alignment results could not be loaded: {exc}"
        )

        return

    render_alignment_metrics(metrics)

    st.divider()

    (
        overview_tab,
        msa_tab,
        global_tab,
        local_tab,
        dot_plot_tab,
        figures_tab,
        reports_tab,
    ) = st.tabs([
        "Alignment Overview",
        "Multiple Sequence Alignment",
        "Global Alignment",
        "Local Alignment",
        "Dot Plot",
        "Figures",
        "Reports",
    ])

    with overview_tab:

        render_alignment_overview(
            tables
        )

    with msa_tab:

        render_msa_tab(
            alignment
        )

    with global_tab:

        render_pairwise_tab(
            data=tables["global"],

            pairs=global_pairs,

            method="Needleman–Wunsch Global Alignment",

            key="nw",

            fasta_path=GLOBAL_FASTA,
        )

    with local_tab:

        render_pairwise_tab(
            data=tables["local"],

            pairs=local_pairs,

            method="Smith–Waterman Local Alignment",

            key="sw",

            fasta_path=LOCAL_FASTA,
        )

    with dot_plot_tab:

        render_dot_plot_tab(
            tables["dot_plot"],
            tables["coordinates"],
        )

    with figures_tab:

        render_alignment_figures()

    with reports_tab:

        render_alignment_reports()


# ============================================================
# ALTERNATIVE PAGE ENTRY POINT
# ============================================================

def render_alignment_page() -> None:
    """Render the sequence alignment page."""

    render_alignment()