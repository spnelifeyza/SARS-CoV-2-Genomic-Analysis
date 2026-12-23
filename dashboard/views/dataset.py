"""Dataset Explorer page for GenomeLab."""

from collections import Counter
from html import escape
from io import StringIO

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from Bio import SeqIO

from src import config

from dashboard.data_loader import (
    DataLoaderError,
    COMBINED_FASTA,
    COMBINED_METADATA,
    REFERENCE_FASTA,
    REFERENCE_GENBANK,
    load_metadata,
    load_combined_genomes,
    load_reference_genome,
    load_genbank,
    load_bytes,
    get_dataset_inventory,
)

from dashboard.components.metrics import (
    MetricItem,
    render_metric_grid,
)

from dashboard.components.charts import (
    create_bar_chart,
    create_donut_chart,
    create_box_plot,
    render_chart,
    normalize_variant,
)

from dashboard.components.tables import (
    render_table,
    render_interactive_table,
)

from dashboard.theme import (
    COLORS,
    FONT_FAMILY,
    style_plotly,
)


# ============================================================
# CONFIGURATION
# ============================================================

NUCLEOTIDES = ["A", "T", "G", "C", "N"]

NUCLEOTIDE_COLORS = {
    "A": "#92B5A4",
    "T": "#D89AB5",
    "G": "#AC95C8",
    "C": "#91ADC8",
    "N": "#DFB28D",
    "Other": "#9CA3AF",
}

REGION_COLORS = [
    "#AC95C8",
    "#D89AB5",
    "#91ADC8",
    "#92B5A4",
    "#DFB28D",
]

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
]

DATASET_CSS = f"""
<style>

.dataset-section-title {{
    font-family: {FONT_FAMILY};
    font-size: 18px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-top: 12px;
    margin-bottom: 6px;
}}

.dataset-section-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    margin-bottom: 12px;
}}

.dataset-sequence {{
    background: {COLORS["surface"]};
    border: 1px solid {COLORS["border"]};
    border-radius: 10px;
    padding: 16px;
    overflow-x: auto;
    font-family: Consolas, monospace;
    font-size: 13px;
    line-height: 1.9;
}}

.dataset-sequence-line {{
    white-space: nowrap;
}}

.dataset-sequence-position {{
    display: inline-block;
    width: 65px;
    color: {COLORS["muted"]};
    user-select: none;
}}

.dataset-information {{
    background: {COLORS["surface"]};
    border: 1px solid {COLORS["border"]};
    border-radius: 10px;
    padding: 14px 18px;
    font-size: 13px;
    line-height: 1.8;
    color: {COLORS["text"]};
}}

</style>
"""


# ============================================================
# STYLES AND HEADERS
# ============================================================

def apply_dataset_styles() -> None:
    """Apply Dataset Explorer styles."""

    st.html(DATASET_CSS)


def render_section_header(
    title: str,
    description: str = "",
) -> None:
    """Render a dataset section heading."""

    st.html(
        f"""
        <div class="dataset-section-title">
            {escape(title)}
        </div>

        <div class="dataset-section-description">
            {escape(description)}
        </div>
        """
    )


# ============================================================
# DATA LOADING
# ============================================================

def load_dataset_data() -> dict:
    """Load analyzed genomes and associated metadata."""

    return {
        "metadata": load_metadata(),
        "genomes": load_combined_genomes(),
        "reference": load_reference_genome(),
        "raw_inventory": get_dataset_inventory(),
    }


# ============================================================
# NUCLEOTIDE STATISTICS
# ============================================================

def calculate_sequence_statistics(
    sequence,
) -> dict:
    """Calculate nucleotide composition and sequence statistics."""

    sequence = str(sequence).upper()

    length = len(sequence)

    counts = Counter(sequence)

    canonical_count = sum(
        counts[base]
        for base in ["A", "T", "G", "C"]
    )

    n_count = counts["N"]

    other_count = (
        length - canonical_count - n_count
    )

    gc_count = counts["G"] + counts["C"]

    gc_content = (
        gc_count / canonical_count * 100
        if canonical_count
        else 0.0
    )

    return {
        "Length": length,
        "A": counts["A"],
        "T": counts["T"],
        "G": counts["G"],
        "C": counts["C"],
        "N": n_count,
        "Other": other_count,
        "GC Content (%)": gc_content,
        "N Content (%)": (
            n_count / length * 100
            if length
            else 0.0
        ),
        "Ambiguous Content (%)": (
            (n_count + other_count) / length * 100
            if length
            else 0.0
        ),
    }


def build_nucleotide_distribution(
    sequence,
) -> pd.DataFrame:
    """Build nucleotide composition chart data."""

    statistics = calculate_sequence_statistics(
        sequence
    )

    return pd.DataFrame({
        "Nucleotide": [
            *NUCLEOTIDES,
            "Other",
        ],
        "Count": [
            statistics[base]
            for base in [
                *NUCLEOTIDES,
                "Other",
            ]
        ],
    })


# ============================================================
# METADATA MAPPING
# ============================================================

def build_metadata_mapping(
    metadata: pd.DataFrame,
) -> dict:
    """Map sequence identifiers to metadata records."""

    required = [
        "Sequence_ID",
        "Variant",
    ]

    missing = [
        column
        for column in required
        if column not in metadata.columns
    ]

    if missing:
        raise ValueError(
            f"Missing metadata columns: {missing}"
        )

    if metadata["Sequence_ID"].isna().any():
        raise ValueError(
            "Metadata contains missing sequence IDs."
        )

    if metadata["Sequence_ID"].duplicated().any():
        raise ValueError(
            "Metadata contains duplicate sequence IDs."
        )

    return (
        metadata
        .set_index("Sequence_ID")
        .to_dict(orient="index")
    )


# ============================================================
# GENOME STATISTICS TABLE
# ============================================================

def build_genome_statistics(
    genomes,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate statistics for every analyzed genome."""

    metadata_mapping = build_metadata_mapping(
        metadata
    )

    records = []

    for genome in genomes:

        if genome.id not in metadata_mapping:
            raise ValueError(
                f"Metadata not found: {genome.id}"
            )

        information = metadata_mapping[
            genome.id
        ]

        statistics = calculate_sequence_statistics(
            genome.seq
        )

        records.append({
            "Sequence_ID": genome.id,
            "Variant": normalize_variant(
                information["Variant"]
            ),
            **statistics,
        })

    return pd.DataFrame(records)


# ============================================================
# VARIANT STATISTICS
# ============================================================

def build_variant_statistics(
    genome_statistics: pd.DataFrame,
) -> pd.DataFrame:
    """Aggregate genome statistics by variant."""

    result = (
        genome_statistics
        .groupby("Variant", as_index=False)
        .agg(
            Genome_Count=("Sequence_ID", "count"),
            Minimum_Length=("Length", "min"),
            Maximum_Length=("Length", "max"),
            Mean_Length=("Length", "mean"),
            Mean_GC_Content=("GC Content (%)", "mean"),
            Mean_N_Content=("N Content (%)", "mean"),
        )
    )

    order = {
        variant: index
        for index, variant in enumerate(
            VARIANT_ORDER
        )
    }

    result["_order"] = (
        result["Variant"]
        .map(order)
        .fillna(len(order))
    )

    return (
        result
        .sort_values("_order")
        .drop(columns="_order")
        .reset_index(drop=True)
    )


# ============================================================
# DATASET METRICS
# ============================================================

def build_dataset_metrics(
    statistics: pd.DataFrame,
) -> list[MetricItem]:
    """Build dataset summary metric cards."""

    reference_count = int(
        (
            statistics["Variant"] == "Reference"
        ).sum()
    )

    total_genomes = len(statistics)

    variant_count = (
        statistics.loc[
            statistics["Variant"] != "Reference",
            "Variant",
        ].nunique()
    )

    return [

        MetricItem(
            label="Total Genomes",
            value=total_genomes,
            description="Genomes included in analysis",
            icon="genetics",
            color="lavender",
        ),

        MetricItem(
            label="Reference Genome",
            value=reference_count,
            description="Wuhan reference sequence",
            icon="database",
            color="blue",
        ),

        MetricItem(
            label="Query Genomes",
            value=total_genomes - reference_count,
            description="Variant genome sequences",
            icon="layers",
            color="pink",
        ),

        MetricItem(
            label="Variant Groups",
            value=int(variant_count),
            description="Distinct analyzed variants",
            icon="category",
            color="green",
        ),

    ]


# ============================================================
# FASTA EXPORT
# ============================================================

def genomes_to_fasta(
    genomes,
) -> bytes:
    """Convert genome records to FASTA bytes."""

    buffer = StringIO()

    SeqIO.write(
        genomes,
        buffer,
        "fasta",
    )

    return buffer.getvalue().encode(
        "utf-8"
    )


# ============================================================
# SEQUENCE INTERVAL
# ============================================================

def extract_sequence_interval(
    sequence,
    start: int,
    end: int,
) -> str:
    """Extract a 1-based inclusive sequence interval."""

    sequence = str(sequence)

    if start < 1:
        raise ValueError(
            "Start position must be at least 1."
        )

    if end < start:
        raise ValueError(
            "End position must not precede start."
        )

    if end > len(sequence):
        raise ValueError(
            "End position exceeds sequence length."
        )

    return sequence[start - 1:end]


# ============================================================
# COLORED SEQUENCE VIEWER
# ============================================================

def build_sequence_html(
    sequence,
    start_position: int = 1,
    line_width: int = 60,
    colored: bool = True,
) -> str:
    """Build a formatted nucleotide sequence preview."""

    if line_width < 1:
        raise ValueError(
            "Line width must be positive."
        )

    if start_position < 1:
        raise ValueError(
            "Start position must be positive."
        )

    sequence = str(sequence).upper()

    text_colors = {
        "A": "#397B58",
        "T": "#AD5279",
        "G": "#8063A8",
        "C": "#447DA5",
        "N": "#AD783D",
    }

    lines = []

    for offset in range(
        0,
        len(sequence),
        line_width,
    ):

        chunk = sequence[
            offset:offset + line_width
        ]

        position = start_position + offset

        if colored:

            formatted = "".join(
                (
                    f'<span style="color:'
                    f'{text_colors.get(base, COLORS["muted"])}">'
                    f'{escape(base)}</span>'
                )
                for base in chunk
            )

        else:
            formatted = escape(chunk)

        lines.append(
            f"""
            <div class="dataset-sequence-line">
                <span class="dataset-sequence-position">
                    {position:,}
                </span>
                {formatted}
            </div>
            """
        )

    return (
        '<div class="dataset-sequence">'
        + "".join(lines)
        + "</div>"
    )


# ============================================================
# REFERENCE ANNOTATIONS
# ============================================================

def build_reference_annotations(
    genbank_record,
) -> pd.DataFrame:
    """Extract annotated GenBank features."""

    records = []

    for feature in genbank_record.features:

        if feature.location is None:
            continue

        qualifiers = feature.qualifiers

        records.append({

            "Feature": feature.type,

            "Gene": qualifiers.get(
                "gene", [""]
            )[0],

            "Start": int(
                feature.location.start
            ) + 1,

            "End": int(
                feature.location.end
            ),

            "Length": len(
                feature.location
            ),

            "Strand": feature.location.strand,

            "Product": qualifiers.get(
                "product", [""]
            )[0],

            "Protein_ID": qualifiers.get(
                "protein_id", [""]
            )[0],

            "Location": str(
                feature.location
            ),

        })

    return pd.DataFrame(records)


# ============================================================
# REFERENCE GENOME MAP
# ============================================================

def create_reference_genome_map(
    annotations: pd.DataFrame,
    reference_length: int,
) -> go.Figure:
    """Create an interactive genomic feature map."""

    figure = go.Figure()

    genes = annotations.loc[
        annotations["Feature"] == "gene"
    ].copy()

    if genes.empty:

        genes = annotations.loc[
            annotations["Feature"] == "CDS"
        ].copy()

    genes = (
        genes
        .drop_duplicates(
            subset=["Gene", "Start", "End"]
        )
        .sort_values("Start")
    )

    figure.add_trace(
        go.Scatter(
            x=[1, reference_length],
            y=[0, 0],
            mode="lines",
            line=dict(
                color=COLORS["muted"],
                width=2,
            ),
            hoverinfo="skip",
            showlegend=False,
        )
    )

    for index, (_, row) in enumerate(
        genes.iterrows()
    ):

        start = int(row["Start"])
        end = int(row["End"])

        name = (
            row["Gene"]
            or row["Feature"]
        )

        lane = index % 2

        figure.add_trace(
            go.Bar(
                x=[end - start + 1],
                y=[lane * 0.55],
                base=[start - 0.5],
                orientation="h",
                width=0.42,
                name=name,
                marker=dict(
                    color=REGION_COLORS[
                        index % len(REGION_COLORS)
                    ],
                    line=dict(
                        width=1,
                        color=COLORS["surface"],
                    ),
                ),
                text=[name],
                textposition="auto",
                customdata=[[
                    start,
                    end,
                    row["Length"],
                ]],
                hovertemplate=(
                    f"<b>{escape(name)}</b><br>"
                    "Start: %{customdata[0]:,}<br>"
                    "End: %{customdata[1]:,}<br>"
                    "Length: %{customdata[2]:,} bp"
                    "<extra></extra>"
                ),
                showlegend=False,
            )
        )

    # Spike receptor-binding domain.
    # Coordinates are defined in project config.

    rbd_start = config.ALIGNMENT_REGION_START
    rbd_end = config.ALIGNMENT_REGION_END

    figure.add_vrect(
        x0=rbd_start - 0.5,
        x1=rbd_end + 0.5,
        fillcolor=COLORS["accent"],
        opacity=0.25,
        line_width=1,
        line_color=COLORS["primary"],
        annotation_text="Spike RBD",
        annotation_position="top left",
    )

    figure = style_plotly(
        figure,
        height=320,
    )

    figure.update_layout(
        title="Reference Genome Organization",
        barmode="overlay",
        showlegend=False,
        margin=dict(
            l=30,
            r=30,
            t=65,
            b=45,
        ),
    )

    figure.update_xaxes(
        title="Reference Position (bp)",
        range=[0, reference_length + 200],
        tickformat=",d",
    )

    figure.update_yaxes(
        visible=False,
        range=[-0.45, 1.1],
    )

    return figure


# ============================================================
# METADATA TAB
# ============================================================

def render_metadata_tab(
    data: dict,
    statistics: pd.DataFrame,
) -> None:
    """Display searchable genome metadata."""

    metadata = data["metadata"]

    render_section_header(
        "Genome Metadata",
        "Search, filter and inspect the genomes "
        "included in the analysis.",
    )

    display_data = metadata.copy()

    display_data["Variant"] = (
        display_data["Variant"]
        .map(normalize_variant)
    )

    filter_columns = [
        column
        for column in [
            "Variant",
            "Pangolin",
            "Geo_Location",
            "Host",
        ]
        if column in display_data.columns
    ]

    render_interactive_table(
        data=display_data,
        key="dataset_metadata",
        title="Analyzed Genome Records",
        filter_columns=filter_columns,
        filename="genome_metadata.csv",
        height=450,
        page_size=25,
    )

    render_section_header(
        "Variant Distribution",
        "Number of analyzed genomes in each group.",
    )

    variant_statistics = build_variant_statistics(
        statistics
    )

    figure = create_bar_chart(
        data=variant_statistics,
        x="Variant",
        y="Genome_Count",
        title="Genomes by Variant",
        color="Variant",
        color_mode="variant",
        show_legend=False,
        barmode="overlay",
        height=350,
        y_title="Genome Count",
    )

    render_chart(
        figure,
        key="dataset_variant_distribution",
        filename="dataset_variant_distribution",
    )


# ============================================================
# NUCLEOTIDE COMPOSITION CHART
# ============================================================

def create_nucleotide_chart(
    sequence,
) -> go.Figure:
    """Create a nucleotide composition donut chart."""

    distribution = build_nucleotide_distribution(
        sequence
    )

    distribution = distribution.loc[
        distribution["Count"] > 0
    ]

    figure = create_donut_chart(
        data=distribution,
        names="Nucleotide",
        values="Count",
        title="Nucleotide Composition",
        height=380,
    )

    for trace in figure.data:

        trace.marker.colors = [
            NUCLEOTIDE_COLORS.get(
                label,
                COLORS["muted"],
            )
            for label in trace.labels
        ]

    return figure


# ============================================================
# SEQUENCE TAB
# ============================================================

def render_sequences_tab(
    data: dict,
    statistics: pd.DataFrame,
) -> None:
    """Display the interactive genome sequence viewer."""

    render_section_header(
        "Genome Sequence Viewer",
        "Select a genome and inspect its "
        "nucleotide sequence and composition.",
    )

    genome_mapping = {
        genome.id: genome
        for genome in data["genomes"]
    }

    variant_options = [
        "All Variants",
        *statistics["Variant"].unique().tolist(),
    ]

    left, right = st.columns(
        [1, 2]
    )

    with left:

        selected_variant = st.selectbox(
            "Variant",
            options=variant_options,
            key="dataset_sequence_variant",
        )

    available = statistics

    if selected_variant != "All Variants":

        available = statistics.loc[
            statistics["Variant"]
            == selected_variant
        ]

    with right:

        selected_id = st.selectbox(
            "Genome",
            options=available[
                "Sequence_ID"
            ].tolist(),
            key=(
                "dataset_sequence_id_"
                + selected_variant
            ),
        )

    genome = genome_mapping[
        selected_id
    ]

    sequence = str(genome.seq)

    stats = calculate_sequence_statistics(
        sequence
    )

    render_metric_grid(
        [

            MetricItem(
                label="Genome Length",
                value=stats["Length"],
                unit="bp",
                icon="straighten",
                color="lavender",
            ),

            MetricItem(
                label="GC Content",
                value=stats["GC Content (%)"],
                unit="%",
                icon="percent",
                color="green",
            ),

            MetricItem(
                label="N Content",
                value=stats["N Content (%)"],
                unit="%",
                icon="monitoring",
                color="pink",
            ),

            MetricItem(
                label="Ambiguous Content",
                value=stats["Ambiguous Content (%)"],
                unit="%",
                icon="difference",
                color="blue",
            ),

        ],
        columns=4,
    )

    left, right = st.columns(2)

    with left:

        render_chart(
            create_nucleotide_chart(sequence),
            key="dataset_nucleotide_composition",
            filename="nucleotide_composition",
        )

    with right:

        distribution = build_nucleotide_distribution(
            sequence
        )

        render_table(
            distribution,
            title="Nucleotide Counts",
            height=280,
        )

        st.caption(
            "GC content is calculated using "
            "canonical A, T, G and C bases."
        )

    render_section_header(
        "Sequence Preview",
        "Positions are 1-based and inclusive. "
        "These are unaligned genome coordinates.",
    )

    start_col, length_col, color_col = st.columns(
        [1, 1, 1]
    )

    with start_col:

        start = st.number_input(
            "Start position",
            min_value=1,
            max_value=len(sequence),
            value=1,
            step=1,
            key=f"dataset_start_{selected_id}",
        )

    with length_col:

        preview_length = st.selectbox(
            "Preview length",
            options=[
                120,
                300,
                600,
                1200,
                3000,
            ],
            index=2,
            key="dataset_preview_length",
        )

    with color_col:

        colored = st.checkbox(
            "Color nucleotides",
            value=True,
            key="dataset_color_nucleotides",
        )

    end = min(
        int(start) + preview_length - 1,
        len(sequence),
    )

    interval = extract_sequence_interval(
        sequence,
        int(start),
        end,
    )

    st.caption(
        f"Showing positions {start:,}–{end:,} "
        f"of {len(sequence):,} bp."
    )

    st.html(
        build_sequence_html(
            interval,
            start_position=int(start),
            colored=colored,
        )
    )

    left, right = st.columns(2)

    with left:

        st.download_button(
            label="Download Complete Genome",
            data=genomes_to_fasta([genome]),
            file_name=f"{genome.id}.fasta",
            mime="text/plain",
            icon=":material/download:",
            key="dataset_download_selected_genome",
        )

    with right:

        interval_fasta = (
            f">{genome.id}_{start}_{end}\n"
            + "\n".join(
                interval[i:i + 60]
                for i in range(
                    0,
                    len(interval),
                    60,
                )
            )
            + "\n"
        )

        st.download_button(
            label="Download Selected Interval",
            data=interval_fasta.encode("utf-8"),
            file_name=(
                f"{genome.id}_{start}_{end}.fasta"
            ),
            mime="text/plain",
            icon=":material/download:",
            key="dataset_download_interval",
        )


# ============================================================
# REFERENCE TAB
# ============================================================

def render_reference_tab(
    data: dict,
) -> None:
    """Display reference genome and GenBank annotations."""

    render_section_header(
        "Wuhan Reference Genome",
        "Reference sequence and annotated "
        "genomic features.",
    )

    reference = data["reference"]

    genbank = load_genbank()

    annotations = build_reference_annotations(
        genbank
    )

    statistics = calculate_sequence_statistics(
        reference.seq
    )

    if str(reference.seq).upper() != str(
        genbank.seq
    ).upper():

        st.warning(
            "Reference FASTA and GenBank "
            "sequences are not identical."
        )

    render_metric_grid(
        [

            MetricItem(
                label="Reference Length",
                value=len(reference.seq),
                unit="bp",
                icon="straighten",
                color="lavender",
            ),

            MetricItem(
                label="GC Content",
                value=statistics["GC Content (%)"],
                unit="%",
                icon="percent",
                color="green",
            ),

            MetricItem(
                label="Annotated Genes",
                value=int(
                    (
                        annotations["Feature"] == "gene"
                    ).sum()
                ),
                icon="genetics",
                color="pink",
            ),

            MetricItem(
                label="Coding Features",
                value=int(
                    (
                        annotations["Feature"] == "CDS"
                    ).sum()
                ),
                icon="code",
                color="blue",
            ),

        ],
        columns=4,
    )

    organism = genbank.annotations.get(
        "organism",
        "Not available",
    )

    topology = genbank.annotations.get(
        "topology",
        "Not available",
    )

    molecule = genbank.annotations.get(
        "molecule_type",
        "Not available",
    )

    st.html(
        f"""
        <div class="dataset-information">
            <strong>Accession:</strong>
            {escape(genbank.id)}<br>

            <strong>Organism:</strong>
            {escape(str(organism))}<br>

            <strong>Molecule Type:</strong>
            {escape(str(molecule))}<br>

            <strong>Topology:</strong>
            {escape(str(topology))}
        </div>
        """
    )

    render_chart(
        create_reference_genome_map(
            annotations,
            len(reference.seq),
        ),
        key="dataset_reference_map",
        filename="reference_genome_map",
    )

    render_section_header(
        "Spike Receptor-Binding Domain",
        "Reference coordinates used in the "
        "project's pairwise alignment analyses.",
    )

    rbd_start = config.ALIGNMENT_REGION_START
    rbd_end = config.ALIGNMENT_REGION_END

    rbd_sequence = extract_sequence_interval(
        reference.seq,
        rbd_start,
        rbd_end,
    )

    render_metric_grid(
        [

            MetricItem(
                label="RBD Start",
                value=rbd_start,
                unit="bp",
                icon="first_page",
                color="lavender",
            ),

            MetricItem(
                label="RBD End",
                value=rbd_end,
                unit="bp",
                icon="last_page",
                color="pink",
            ),

            MetricItem(
                label="RBD Length",
                value=len(rbd_sequence),
                unit="bp",
                icon="straighten",
                color="green",
            ),

        ],
        columns=3,
    )

    with st.expander(
        "View RBD Nucleotide Sequence"
    ):

        st.html(
            build_sequence_html(
                rbd_sequence,
                start_position=rbd_start,
            )
        )

    render_section_header(
        "GenBank Annotations",
        "Genomic features, coding sequences "
        "and reference coordinates.",
    )

    render_interactive_table(
        data=annotations,
        key="dataset_reference_annotations",
        filter_columns=["Feature", "Gene"],
        filename="reference_annotations.csv",
        height=400,
    )


# ============================================================
# STATISTICS TAB
# ============================================================

def render_statistics_tab(
    data: dict,
    statistics: pd.DataFrame,
) -> None:
    """Display comparative genome statistics."""

    render_section_header(
        "Genome Statistics",
        "Compare genome length, nucleotide "
        "composition and sequence quality.",
    )

    variants = build_variant_statistics(
        statistics
    )

    render_metric_grid(
        [

            MetricItem(
                label="Minimum Length",
                value=int(
                    statistics["Length"].min()
                ),
                unit="bp",
                icon="vertical_align_bottom",
                color="pink",
            ),

            MetricItem(
                label="Maximum Length",
                value=int(
                    statistics["Length"].max()
                ),
                unit="bp",
                icon="vertical_align_top",
                color="lavender",
            ),

            MetricItem(
                label="Mean Genome Length",
                value=float(
                    statistics["Length"].mean()
                ),
                unit="bp",
                precision=1,
                icon="analytics",
                color="blue",
            ),

            MetricItem(
                label="Mean GC Content",
                value=float(
                    statistics["GC Content (%)"].mean()
                ),
                unit="%",
                icon="percent",
                color="green",
            ),

        ],
        columns=4,
    )

    left, right = st.columns(2)

    with left:

        figure = create_box_plot(
            data=statistics,
            x="Variant",
            y="Length",
            title="Genome Length Distribution",
            color="Variant",
            color_mode="variant",
            height=400,
            y_title="Genome Length (bp)",
        )

        figure.update_layout(
            showlegend=False
        )

        render_chart(
            figure,
            key="dataset_length_distribution",
            filename="genome_length_distribution",
        )

    with right:

        figure = create_box_plot(
            data=statistics,
            x="Variant",
            y="GC Content (%)",
            title="GC Content Distribution",
            color="Variant",
            color_mode="variant",
            height=400,
        )

        figure.update_layout(
            showlegend=False
        )

        render_chart(
            figure,
            key="dataset_gc_distribution",
            filename="gc_content_distribution",
        )

    figure = create_bar_chart(
        data=variants,
        x="Variant",
        y="Mean_N_Content",
        title="Mean N Content by Variant",
        color="Variant",
        color_mode="variant",
        barmode="overlay",
        show_legend=False,
        show_values=False,
        height=350,
        y_title="Mean N Content (%)",
    )

    render_chart(
        figure,
        key="dataset_n_content",
        filename="variant_n_content",
    )

    render_table(
        data=variants,
        title="Analyzed Variant Statistics",
        precision=4,
        height=300,
    )

    render_interactive_table(
        data=statistics,
        key="dataset_genome_statistics",
        title="Individual Genome Statistics",
        filter_columns=["Variant"],
        filename="genome_statistics.csv",
        height=450,
        precision=4,
    )

    with st.expander(
        "Raw Dataset Inventory"
    ):

        render_table(
            data["raw_inventory"],
            title="Original Input Genomes",
            height=300,
        )

        st.caption(
            "Raw input counts may differ from "
            "analyzed genome counts after preprocessing."
        )


# ============================================================
# DOWNLOADS TAB
# ============================================================

def render_downloads_tab(
    data: dict,
    statistics: pd.DataFrame,
) -> None:
    """Display dataset file download controls."""

    render_section_header(
        "Dataset Downloads",
        "Download original reference files "
        "and processed genomic datasets.",
    )

    files = [

        (
            "Combined Genome Sequences",
            "Processed FASTA dataset",
            COMBINED_FASTA,
            "text/plain",
        ),

        (
            "Combined Genome Metadata",
            "Processed metadata table",
            COMBINED_METADATA,
            "text/csv",
        ),

        (
            "Reference Genome",
            "Original reference FASTA sequence",
            REFERENCE_FASTA,
            "text/plain",
        ),

        (
            "Reference GenBank",
            "Original annotated reference record",
            REFERENCE_GENBANK,
            "text/plain",
        ),

    ]

    for index, (
        title,
        description,
        path,
        mime,
    ) in enumerate(files):

        with st.container(border=True):

            left, right = st.columns(
                [3, 1]
            )

            with left:

                st.markdown(
                    f"**{title}**"
                )

                st.caption(
                    f"{description} · {path.name}"
                )

            with right:

                try:

                    st.download_button(
                        label="Download",
                        data=load_bytes(path),
                        file_name=path.name,
                        mime=mime,
                        icon=":material/download:",
                        key=f"dataset_file_{index}",
                    )

                except DataLoaderError as exc:

                    st.warning(str(exc))

    render_section_header(
        "Variant FASTA Export",
        "Download analyzed genome sequences "
        "for selected variants.",
    )

    selected_variants = st.multiselect(
        "Select variants",
        options=statistics[
            "Variant"
        ].unique().tolist(),
        default=statistics[
            "Variant"
        ].unique().tolist(),
        key="dataset_export_variants",
    )

    selected_ids = set(
        statistics.loc[
            statistics["Variant"].isin(
                selected_variants
            ),
            "Sequence_ID",
        ]
    )

    selected_genomes = [
        genome
        for genome in data["genomes"]
        if genome.id in selected_ids
    ]

    st.caption(
        f"{len(selected_genomes)} genome(s) selected."
    )

    st.download_button(
        label="Download Selected Genomes",
        data=genomes_to_fasta(
            selected_genomes
        ),
        file_name="selected_genomes.fasta",
        mime="text/plain",
        disabled=not selected_genomes,
        icon=":material/download:",
        key="dataset_export_selected",
    )


# ============================================================
# MAIN DATASET PAGE
# ============================================================

def render_dataset() -> None:
    """Render the complete Dataset Explorer page."""

    apply_dataset_styles()

    try:

        data = load_dataset_data()

        statistics = build_genome_statistics(
            data["genomes"],
            data["metadata"],
        )

    except (
        DataLoaderError,
        ValueError,
        KeyError,
    ) as exc:

        st.error(
            f"Dataset could not be loaded: {exc}"
        )

        return

    render_metric_grid(
        build_dataset_metrics(statistics),
        columns=4,
    )

    tabs = st.tabs([
        "Metadata",
        "Sequences",
        "Reference",
        "Statistics",
        "Downloads",
    ])

    with tabs[0]:

        render_metadata_tab(
            data,
            statistics,
        )

    with tabs[1]:

        render_sequences_tab(
            data,
            statistics,
        )

    with tabs[2]:

        try:

            render_reference_tab(data)

        except (
            DataLoaderError,
            ValueError,
            KeyError,
            AttributeError,
        ) as exc:

            st.error(
                f"Reference information "
                f"could not be loaded: {exc}"
            )

    with tabs[3]:

        render_statistics_tab(
            data,
            statistics,
        )

    with tabs[4]:

        render_downloads_tab(
            data,
            statistics,
        )