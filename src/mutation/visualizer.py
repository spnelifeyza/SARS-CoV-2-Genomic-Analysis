
"""Generate visualizations for SARS-CoV-2 mutation analysis."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import hashlib
import os
import tempfile
import textwrap

from collections import Counter
from datetime import datetime, timezone
from PIL import Image

from src.config import (
    VARIANTS,
    VARIANT_COLORS,
    MUTATION_TABLES_DIR,
    MUTATION_COMPARISON_DIR,
    MUTATION_STATISTICS_DIR,
    MUTATION_FIGURES_DIR,
    MUTATION_FIGURE_DPI,
    MUTATION_FIGURE_FORMAT,
    MUTATION_TOP_N,
    MUTATION_HEATMAP_TOP_N,
    MUTATION_TYPE_COLORS,
    MUTATION_PROFILE_COLORS,
    SUBSTITUTION_CATEGORY_COLORS,
    BASE_DIR,
    MUTATION_SUMMARY_FILE,
    MUTATION_FIGURE_MANIFEST,
    MUTATION_FIGURE_DPI_TOLERANCE,
    CHARACTERISTIC_FREQUENCY_THRESHOLD,
    MIN_CHARACTERISTIC_CALLABLE_RATIO,
)


# ============================================================
# VISUALIZATION UTILITIES
# ============================================================

def configure_plot_style():
    """Configure a consistent visualization style."""

    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.facecolor": "white"
    })


def load_table(directory, filename):
    """Load an exported mutation analysis table."""

    path = Path(directory) / filename

    if not path.is_file():
        raise FileNotFoundError(
            f"Required table not found: {path}"
        )

    return pd.read_csv(
        path,
        encoding="utf-8-sig"
    )


def save_figure(fig, category, filename):
    """Save and close a generated figure."""

    directory = MUTATION_FIGURES_DIR / category

    directory.mkdir(
        parents=True,
        exist_ok=True
    )

    path = directory / (
        f"{filename}.{MUTATION_FIGURE_FORMAT}"
    )

    try:
        fig.tight_layout()

        fig.savefig(
            path,
            dpi=MUTATION_FIGURE_DPI,
            bbox_inches="tight"
        )

    finally:
        plt.close(fig)

    if not path.is_file() or path.stat().st_size == 0:
        raise OSError(
            f"Figure could not be saved: {path}"
        )

    return path


def order_variants(data):
    """Order records using the configured variant order."""

    data = data.copy()

    data["Variant"] = pd.Categorical(
        data["Variant"],
        categories=VARIANTS,
        ordered=True
    )

    return data.sort_values("Variant")


def global_records(data):
    """Select global analysis records."""

    return data.loc[
        data["Group"] == "all"
    ].copy()


def variant_colors(variants):
    """Return configured colors for variant labels."""

    return [
        VARIANT_COLORS.get(str(variant), "#64748B")
        for variant in variants
    ]


def label_bars(ax, bars, fmt="%.0f"):
    """Display numerical values above bars."""

    ax.bar_label(
        bars,
        fmt=fmt,
        padding=4,
        fontsize=9
    )

    ax.margins(y=0.15)


def add_grid(ax):
    """Add a subtle horizontal grid."""

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        linestyle="--",
        alpha=0.25
    )


# ============================================================
# COORDINATE MAPPING
# ============================================================

def plot_reference_gaps(mapping):
    """Visualize reference gaps in alignment coordinates."""

    gaps = mapping.loc[
        mapping["Reference_Position"].isna()
    ]

    fig, ax = plt.subplots(figsize=(12, 3))

    ax.hlines(
        0,
        1,
        mapping["Alignment_Position"].max(),
        color="#94A3B8",
        linewidth=3
    )

    for anchor, group in gaps.groupby("Insertion_Anchor"):

        start = group["Alignment_Position"].min()
        end = group["Alignment_Position"].max()

        ax.plot(
            [start, end],
            [0, 0],
            color="#DC2626",
            linewidth=7
        )

        ax.annotate(
            f"{len(group)} gaps\nAnchor: {int(anchor)}",
            xy=((start + end) / 2, 0),
            xytext=(0, 30),
            textcoords="offset points",
            ha="center",
            arrowprops={"arrowstyle": "->"}
        )

    ax.set_ylim(-0.5, 0.8)
    ax.set_yticks([])
    ax.set_xlabel("Alignment position (1-based)")
    ax.set_title("Reference Gap Positions")

    return save_figure(
        fig,
        "coordinate_mapping",
        "reference_gap_positions"
    )


def plot_coordinate_offset(mapping):
    """Show the difference between alignment and reference positions."""

    valid = mapping.dropna(
        subset=["Reference_Position"]
    )

    offset = (
        valid["Alignment_Position"]
        - valid["Reference_Position"]
    )

    fig, ax = plt.subplots(figsize=(11, 4))

    ax.step(
        valid["Reference_Position"],
        offset,
        where="post",
        color="#2563EB",
        linewidth=2
    )

    ax.set_xlabel("Reference genome position")
    ax.set_ylabel("Alignment - reference position")
    ax.set_title("Coordinate Mapping Offset")

    add_grid(ax)

    return save_figure(
        fig,
        "coordinate_mapping",
        "coordinate_mapping_offset"
    )


# ============================================================
# MUTATION DETECTION
# ============================================================

def plot_mutation_type_distribution(data):
    """Plot the distribution of mutation event types."""

    fig, ax = plt.subplots(figsize=(8, 6))

    colors = [
        MUTATION_TYPE_COLORS.get(value, "#64748B")
        for value in data["Mutation_Type"]
    ]

    total = data["Event_Count"].sum()

    ax.pie(
        data["Event_Count"],
        labels=data["Mutation_Type"].str.title(),
        colors=colors,
        autopct="%1.2f%%",
        startangle=90,
        wedgeprops={
            "width": 0.4,
            "edgecolor": "white"
        }
    )

    ax.text(
        0,
        0,
        f"{total:,}\nEvents",
        ha="center",
        va="center",
        fontsize=16,
        fontweight="bold"
    )

    ax.set_title("Mutation Type Distribution")

    return save_figure(
        fig,
        "mutation_detection",
        "mutation_type_distribution"
    )


def plot_affected_bases(data):
    """Compare mutation events and affected bases."""

    fig, ax = plt.subplots(figsize=(9, 5))

    x = np.arange(len(data))
    width = 0.36

    events = ax.bar(
        x - width / 2,
        data["Event_Count"],
        width,
        label="Mutation events",
        color="#2563EB"
    )

    bases = ax.bar(
        x + width / 2,
        data["Affected_Bases"],
        width,
        label="Affected bases",
        color="#D97706"
    )

    label_bars(ax, events)
    label_bars(ax, bases)

    ax.set_xticks(
        x,
        data["Mutation_Type"].str.title()
    )

    ax.set_ylabel("Count")
    ax.set_title("Mutation Events vs Affected Bases")
    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "mutation_detection",
        "mutation_events_vs_affected_bases"
    )


def plot_genome_mutations(data):
    """Plot mutation counts for individual genomes."""

    data = order_variants(data)

    fig, ax = plt.subplots(figsize=(14, 6))

    bars = ax.bar(
        data["Accession"],
        data["Total_Mutations"],
        color=variant_colors(data["Variant"])
    )

    label_bars(ax, bars)

    ax.tick_params(
        axis="x",
        labelrotation=60
    )

    ax.set_ylabel("Mutation events")
    ax.set_title("Mutation Burden per Genome")

    add_grid(ax)

    return save_figure(
        fig,
        "mutation_detection",
        "mutation_burden_per_genome"
    )


def plot_variant_mutation_types(data):
    """Compare mutation types across variants."""

    data = order_variants(data)

    fig, ax = plt.subplots(figsize=(10, 6))

    bottom = np.zeros(len(data))

    for mutation_type in (
        "substitution",
        "insertion",
        "deletion"
    ):

        column = f"{mutation_type.title()}_Count"

        values = data[column].to_numpy()

        ax.bar(
            data["Variant"].astype(str).str.title(),
            values,
            bottom=bottom,
            label=mutation_type.title(),
            color=MUTATION_TYPE_COLORS[mutation_type]
        )

        bottom += values

    ax.set_ylabel("Mutation events")
    ax.set_title("Mutation Types by Variant")
    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "mutation_detection",
        "mutation_types_by_variant"
    )


# ============================================================
# REGION ANALYSIS
# ============================================================

def plot_genomic_map(events, regions):
    """Map mutation events to reference genome positions."""

    regions = global_records(regions)

    regions = regions.loc[
        (regions["Region_Category"] == "region")
        & regions["Reference_Start"].notna()
        & regions["Reference_End"].notna()
    ]

    fig, (ax, gene_ax) = plt.subplots(
        2,
        1,
        figsize=(16, 7),
        sharex=True,
        gridspec_kw={
            "height_ratios": [4, 1]
        }
    )

    for index, variant in enumerate(VARIANTS):

        subset = events.loc[
            events["Variant"] == variant
        ]

        for mutation_type, group in subset.groupby(
            "Mutation_Type"
        ):

            ax.scatter(
                group["Reference_Start"],
                np.full(len(group), index),
                s=18,
                alpha=0.65,
                color=MUTATION_TYPE_COLORS.get(
                    mutation_type,
                    "#64748B"
                )
            )

    ax.set_yticks(
        range(len(VARIANTS)),
        [variant.title() for variant in VARIANTS]
    )

    ax.set_title("Genome-wide Mutation Map")

    for index, row in enumerate(
        regions.itertuples(index=False)
    ):

        start = row.Reference_Start
        end = row.Reference_End

        gene_ax.barh(
            index % 2,
            end - start + 1,
            left=start,
            height=0.65,
            color="#2563EB" if index % 2 == 0 else "#64748B",
            alpha=0.75
        )

        gene_ax.text(
            (start + end) / 2,
            index % 2,
            row.Region,
            ha="center",
            va="center",
            fontsize=7,
            rotation=90 if end - start < 1000 else 0
        )

    gene_ax.set_yticks([])
    gene_ax.set_xlabel("Reference genome position (bp)")

    from matplotlib.lines import Line2D

    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            color=color,
            label=name.title()
        )
        for name, color in MUTATION_TYPE_COLORS.items()
    ]

    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.05),
        ncol=3
    )

    return save_figure(
        fig,
        "region_analysis",
        "genome_wide_mutation_map"
    )


def plot_region_distribution(data):
    """Compare total mutation events across genomic regions."""

    data = global_records(data)

    data = data.loc[
        data["Region_Category"] != "subregion"
    ].sort_values("Mutation_Events")

    fig, ax = plt.subplots(figsize=(10, 7))

    bars = ax.barh(
        data["Region"],
        data["Mutation_Events"],
        color="#2563EB"
    )

    ax.bar_label(bars, padding=4)
    ax.margins(x=0.15)

    ax.set_xlabel("Mutation events")
    ax.set_title("Mutation Distribution by Genomic Region")

    return save_figure(
        fig,
        "region_analysis",
        "mutation_distribution_by_region"
    )


def plot_region_density(data):
    """Plot length-normalized mutation density."""

    data = global_records(data)

    data = data.dropna(
        subset=["Mutations_Per_Kb_Per_Genome"]
    ).sort_values(
        "Mutations_Per_Kb_Per_Genome"
    )

    colors = [
        "#D97706" if region == "Spike_RBD" else "#2563EB"
        for region in data["Region"]
    ]

    fig, ax = plt.subplots(figsize=(10, 7))

    bars = ax.barh(
        data["Region"],
        data["Mutations_Per_Kb_Per_Genome"],
        color=colors
    )

    ax.bar_label(
        bars,
        fmt="%.2f",
        padding=4
    )

    ax.margins(x=0.15)

    ax.set_xlabel("Mutation events per kb per genome")
    ax.set_title("Normalized Regional Mutation Density")

    return save_figure(
        fig,
        "region_analysis",
        "normalized_region_mutation_density"
    )


# ============================================================
# DESCRIPTIVE STATISTICS
# ============================================================

def plot_mutation_boxplot(data):
    """Compare genome-level mutation distributions."""

    groups = [
        data.loc[
            data["Variant"] == variant,
            "Total_Mutations"
        ].to_numpy()
        for variant in VARIANTS
    ]

    fig, ax = plt.subplots(figsize=(10, 6))

    boxes = ax.boxplot(
        groups,
        patch_artist=True,
        showmeans=True
    )

    for patch, color in zip(
        boxes["boxes"],
        variant_colors(VARIANTS)
    ):

        patch.set_facecolor(color)
        patch.set_alpha(0.5)

    rng = np.random.default_rng(42)

    for index, values in enumerate(groups, start=1):

        jitter = rng.uniform(
            -0.07,
            0.07,
            len(values)
        )

        ax.scatter(
            index + jitter,
            values,
            color="#334155",
            s=22,
            alpha=0.8
        )

    ax.set_xticks(
        range(1, len(VARIANTS) + 1),
        [variant.title() for variant in VARIANTS]
    )

    ax.set_ylabel("Mutation events per genome")
    ax.set_title("Mutation Burden Distribution by Variant")

    add_grid(ax)

    return save_figure(
        fig,
        "statistics",
        "mutation_burden_boxplot"
    )


def plot_mean_mutation_burden(data):
    """Plot mean mutation counts with sample standard deviations."""

    data = order_variants(data)

    fig, ax = plt.subplots(figsize=(10, 6))

    bars = ax.bar(
        data["Variant"].astype(str).str.title(),
        data["Mean_Mutations"],
        yerr=data["Standard_Deviation"].fillna(0),
        capsize=5,
        color=variant_colors(data["Variant"]),
        alpha=0.85
    )

    label_bars(ax, bars, "%.1f")

    ax.set_ylabel("Mean mutation events per genome")
    ax.set_title("Mean Mutation Burden by Variant")

    ax.text(
        0.5,
        -0.13,
        "Error bars represent sample standard deviation.",
        transform=ax.transAxes,
        ha="center",
        fontsize=9
    )

    add_grid(ax)

    return save_figure(
        fig,
        "statistics",
        "mean_mutation_burden"
    )


def plot_substitution_spectrum(data):
    """Plot the twelve possible nucleotide substitutions."""

    data = global_records(data).sort_values("Count")

    colors = [
        SUBSTITUTION_CATEGORY_COLORS[category]
        for category in data["Category"]
    ]

    fig, ax = plt.subplots(figsize=(10, 7))

    bars = ax.barh(
        data["Substitution"],
        data["Count"],
        color=colors
    )

    labels = [
        f"{count} ({percentage:.2f}%)"
        for count, percentage in zip(
            data["Count"],
            data["Percentage"]
        )
    ]

    ax.bar_label(
        bars,
        labels=labels,
        padding=4
    )

    ax.margins(x=0.3)

    from matplotlib.patches import Patch

    ax.legend(
        handles=[
            Patch(color=color, label=name.title())
            for name, color in
            SUBSTITUTION_CATEGORY_COLORS.items()
        ]
    )

    ax.set_xlabel("Substitution events")
    ax.set_title("Nucleotide Substitution Spectrum")

    return save_figure(
        fig,
        "statistics",
        "substitution_spectrum"
    )


def plot_substitution_matrix(data):
    """Generate a nucleotide substitution count heatmap."""

    data = global_records(data)

    bases = ["A", "C", "G", "T"]

    matrix = data.pivot(
    index="Reference_Base",
    columns="Alternate_Base",
    values="Count"
    ).reindex(
        index=bases,
        columns=bases
    ).fillna(0).to_numpy(dtype=float, copy=True)

    np.fill_diagonal(matrix, np.nan)

    fig, ax = plt.subplots(figsize=(7, 6))

    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#E5E7EB")

    image = ax.imshow(
        matrix,
        cmap=cmap,
        vmin=0
    )

    maximum = np.nanmax(matrix)

    for i in range(4):
        for j in range(4):

            value = matrix[i, j]

            label = (
                "-"
                if np.isnan(value)
                else str(int(value))
            )

            color = (
                "white"
                if not np.isnan(value)
                and value > maximum * 0.6
                else "black"
            )

            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                color=color,
                fontweight="bold"
            )

    ax.set_xticks(range(4), bases)
    ax.set_yticks(range(4), bases)

    ax.set_xlabel("Alternate nucleotide")
    ax.set_ylabel("Reference nucleotide")
    ax.set_title("Nucleotide Substitution Matrix")

    fig.colorbar(
        image,
        ax=ax,
        label="Substitution count"
    )

    return save_figure(
        fig,
        "statistics",
        "substitution_matrix"
    )


def plot_global_titv(data):
    """Plot global transition and transversion proportions."""

    row = global_records(data).iloc[0]

    values = [
        row["Transition_Count"],
        row["Transversion_Count"]
    ]

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.pie(
        values,
        labels=["Transition", "Transversion"],
        colors=[
            SUBSTITUTION_CATEGORY_COLORS["transition"],
            SUBSTITUTION_CATEGORY_COLORS["transversion"]
        ],
        autopct="%1.2f%%",
        startangle=90,
        wedgeprops={
            "width": 0.4,
            "edgecolor": "white"
        }
    )

    ax.text(
        0,
        0,
        f"{sum(values):,}\nSubstitutions",
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold"
    )

    ax.set_title("Transition / Transversion Distribution")

    return save_figure(
        fig,
        "statistics",
        "global_transition_transversion"
    )


def plot_variant_titv(data):
    """Compare transition and transversion counts by variant."""

    data = data.loc[
        data["Group"] != "all"
    ].copy()

    data["Group"] = pd.Categorical(
        data["Group"],
        categories=VARIANTS,
        ordered=True
    )

    data = data.sort_values("Group")

    fig, ax = plt.subplots(figsize=(10, 6))

    x = np.arange(len(data))
    width = 0.36

    for offset, category, column in [
        (-width / 2, "transition", "Transition_Count"),
        (width / 2, "transversion", "Transversion_Count")
    ]:

        bars = ax.bar(
            x + offset,
            data[column],
            width,
            color=SUBSTITUTION_CATEGORY_COLORS[category],
            label=category.title()
        )

        label_bars(ax, bars)

    ax.set_xticks(
        x,
        data["Group"].astype(str).str.title()
    )

    ax.set_ylabel("Substitution events")
    ax.set_title("Transition and Transversion by Variant")
    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "statistics",
        "variant_transition_transversion"
    )


def plot_titv_ratio(data):
    """Compare transition-to-transversion ratios."""

    data = data.loc[
        data["Group"] != "all"
    ].copy()

    data["Group"] = pd.Categorical(
        data["Group"],
        categories=VARIANTS,
        ordered=True
    )

    data = data.sort_values("Group")

    fig, ax = plt.subplots(figsize=(10, 5))

    bars = ax.bar(
        data["Group"].astype(str).str.title(),
        data["Ti_Tv_Ratio"],
        color=variant_colors(data["Group"])
    )

    label_bars(ax, bars, "%.4f")

    ax.axhline(
        1,
        linestyle="--",
        color="#64748B",
        label="Equal Ti and Tv counts"
    )

    ax.set_ylabel("Ti/Tv ratio")
    ax.set_title("Transition / Transversion Ratio by Variant")
    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "statistics",
        "titv_ratio_by_variant"
    )


# ============================================================
# AMINO ACID ANALYSIS
# ============================================================

def plot_amino_acid_effects(effects):
    """Visualize the distribution of amino acid effects."""

    counts = effects["Mutation_Effect"].value_counts()
    counts = counts.sort_values()

    fig, ax = plt.subplots(figsize=(10, 6))

    bars = ax.barh(
        counts.index.str.replace("_", " ").str.title(),
        counts.values,
        color="#2563EB"
    )

    ax.bar_label(bars, padding=4)
    ax.margins(x=0.15)

    ax.set_xlabel("Effect records")
    ax.set_title("Amino Acid Effect Distribution")

    return save_figure(
        fig,
        "amino_acid",
        "amino_acid_effect_distribution"
    )


def plot_protein_distribution(effects):
    """Plot mutation effect records by protein product."""

    coding = effects.loc[
        effects["Protein_ID"].notna()
        & effects["Protein_Product"].notna()
    ]

    counts = coding.groupby(
        "Protein_Product"
    ).size().sort_values()

    fig, ax = plt.subplots(figsize=(12, 7))

    bars = ax.barh(
        counts.index,
        counts.values,
        color="#2563EB"
    )

    ax.bar_label(bars, padding=4)
    ax.margins(x=0.15)

    ax.set_xlabel("Effect records")
    ax.set_title("Mutation Effect Records by Protein")

    return save_figure(
        fig,
        "amino_acid",
        "protein_mutation_distribution"
    )


def plot_variant_amino_acid_effects(effects):
    """Compare amino acid effects across variants."""

    table = pd.crosstab(
        effects["Variant"],
        effects["Mutation_Effect"]
    ).reindex(
        VARIANTS,
        fill_value=0
    )

    fig, ax = plt.subplots(figsize=(12, 7))

    table.plot(
        kind="bar",
        stacked=True,
        ax=ax,
        colormap="tab20",
        width=0.7
    )

    ax.set_xticklabels(
        [variant.title() for variant in VARIANTS],
        rotation=0
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Effect records")
    ax.set_title("Amino Acid Effects by Variant")

    ax.legend(
        title="Mutation effect",
        bbox_to_anchor=(1.02, 1),
        loc="upper left"
    )

    add_grid(ax)

    return save_figure(
        fig,
        "amino_acid",
        "amino_acid_effects_by_variant"
    )


def plot_amino_acid_deduplication(effects):
    """Compare raw and deduplicated amino acid observations."""

    from src.config import AA_FREQUENCY_EFFECTS

    observations = effects.loc[
        effects["Mutation_Effect"].isin(
            AA_FREQUENCY_EFFECTS
        )
        & effects["Amino_Acid_Change"].notna()
        & effects["Protein_ID"].notna()
    ]

    unique_observations = observations.drop_duplicates(
        subset=[
            "Sequence_ID",
            "Protein_ID",
            "Amino_Acid_Change"
        ]
    )

    unique_changes = observations.drop_duplicates(
        subset=[
            "Protein_ID",
            "Amino_Acid_Change"
        ]
    )

    values = [
        len(observations),
        len(unique_observations),
        len(unique_changes)
    ]

    fig, ax = plt.subplots(figsize=(10, 6))

    bars = ax.bar(
        [
            "Raw AA\nobservations",
            "Deduplicated AA\nobservations",
            "Distinct AA\nchanges"
        ],
        values,
        color=[
            "#94A3B8",
            "#2563EB",
            "#16A34A"
        ]
    )

    label_bars(ax, bars)

    removed = values[0] - values[1]

    ax.set_ylabel("Count")
    ax.set_title("Amino Acid Observation Deduplication")

    ax.text(
        0.5,
        -0.15,
        f"Duplicate observations removed: {removed}",
        transform=ax.transAxes,
        ha="center"
    )

    add_grid(ax)

    return save_figure(
        fig,
        "amino_acid",
        "amino_acid_deduplication"
    )


def plot_spike_lollipop(frequencies):
    """Map observed amino acid changes onto Spike protein."""

    from src.config import (
        ALIGNMENT_REGION_START,
        ALIGNMENT_REGION_END,
        GENOMIC_REGIONS
    )

    data = global_records(frequencies)

    data = data.loc[
        (data["Gene"] == "S")
        & data["Amino_Acid_Position"].notna()
        & data["Callable_Frequency"].notna()
    ].copy()

    spike_start, spike_end = GENOMIC_REGIONS["S"]

    # Exclude the terminal stop codon.
    protein_length = (
        (spike_end - spike_start + 1) // 3
    ) - 1

    rbd_start = (
        (ALIGNMENT_REGION_START - spike_start) // 3
    ) + 1

    rbd_end = (
        (ALIGNMENT_REGION_END - spike_start) // 3
    ) + 1

    fig, ax = plt.subplots(figsize=(16, 7))

    ax.axvspan(
        rbd_start,
        rbd_end,
        color="#F59E0B",
        alpha=0.15,
        label="Receptor Binding Domain"
    )

    ax.hlines(
        0,
        1,
        protein_length,
        linewidth=8,
        color="#94A3B8"
    )

    positions = data["Amino_Acid_Position"]
    values = data["Callable_Frequency"]

    ax.vlines(
        positions,
        0,
        values,
        color="#2563EB",
        alpha=0.6,
        linewidth=1.3
    )

    ax.scatter(
        positions,
        values,
        color="#2563EB",
        s=35,
        alpha=0.8,
        edgecolor="white",
        linewidth=0.4
    )

    top = data.nlargest(
        MUTATION_TOP_N,
        "Callable_Frequency"
    )

    for index, row in enumerate(
        top.itertuples(index=False)
    ):

        ax.annotate(
            row.Amino_Acid_Change,
            xy=(
                row.Amino_Acid_Position,
                row.Callable_Frequency
            ),
            xytext=(
                -8 if index % 2 == 0 else 8,
                10 + (index % 3) * 9
            ),
            textcoords="offset points",
            rotation=45,
            fontsize=8
        )

    ax.set_xlim(0, protein_length + 10)
    ax.set_ylim(-5, 125)

    ax.set_xlabel("Spike amino acid position")
    ax.set_ylabel("Callable frequency (%)")
    ax.set_title("Spike Protein Amino Acid Mutation Landscape")

    ax.legend(loc="upper right")

    add_grid(ax)

    return save_figure(
        fig,
        "amino_acid",
        "spike_amino_acid_lollipop"
    )


def plot_spike_characteristic_mutations(profiles):
    """Visualize characteristic Spike amino acid changes."""

    data = profiles.loc[
        profiles["Characteristic_Variant"].isin(VARIANTS)
    ].copy()

    fig, ax = plt.subplots(figsize=(15, 6))

    for index, variant in enumerate(VARIANTS):

        subset = data.loc[
            data["Characteristic_Variant"] == variant
        ]

        ax.scatter(
            subset["Amino_Acid_Position"],
            np.full(len(subset), index),
            s=45,
            color=VARIANT_COLORS.get(
                variant,
                "#64748B"
            ),
            alpha=0.85
        )

    ax.set_yticks(
        range(len(VARIANTS)),
        [variant.title() for variant in VARIANTS]
    )

    ax.set_xlabel("Spike amino acid position")
    ax.set_title("Characteristic Spike Mutations by Variant")

    ax.grid(
        axis="x",
        linestyle="--",
        alpha=0.25
    )

    return save_figure(
        fig,
        "amino_acid",
        "characteristic_spike_mutation_map"
    )


# ============================================================
# FREQUENCY ANALYSIS
# ============================================================

def prepare_frequency_labels(data, analysis_type):
    """Create unique mutation labels for visualization."""

    data = data.copy()

    if analysis_type == "nucleotide":

        data["Display_Label"] = data["Mutation_ID"]

    elif analysis_type == "amino_acid":

        data["Display_Label"] = (
            data["Gene"].astype(str)
            + ":"
            + data["Amino_Acid_Change"].astype(str)
            + " ("
            + data["Protein_ID"].astype(str)
            + ")"
        )

    else:

        raise ValueError(
            f"Unsupported analysis type: {analysis_type}"
        )

    return data


def plot_top_mutation_frequencies(data, analysis_type):
    """Plot the most frequent observed mutations."""

    data = prepare_frequency_labels(
        data,
        analysis_type
    )

    data = global_records(data)

    data = data.dropna(
        subset=["Callable_Frequency"]
    )

    data = data.sort_values(
        ["Callable_Frequency", "Display_Label"],
        ascending=[False, True]
    ).head(
        MUTATION_TOP_N
    ).sort_values(
        "Callable_Frequency"
    )

    fig, ax = plt.subplots(figsize=(12, 7))

    bars = ax.barh(
        data["Display_Label"],
        data["Callable_Frequency"],
        color="#2563EB"
    )

    labels = [
        f"{frequency:.2f}% ({carriers}/{callable_count})"
        for frequency, carriers, callable_count in zip(
            data["Callable_Frequency"],
            data["Carrier_Count"],
            data["Callable_Genomes"]
        )
    ]

    ax.bar_label(
        bars,
        labels=labels,
        padding=4,
        fontsize=9
    )

    ax.set_xlim(0, 135)

    ax.set_xlabel("Callable frequency (%)")

    ax.set_title(
        f"Top {MUTATION_TOP_N} "
        f"{analysis_type.replace('_', ' ').title()} Mutations"
    )

    return save_figure(
        fig,
        "frequency",
        f"top_{analysis_type}_frequencies"
    )


def plot_frequency_heatmap(data, analysis_type):
    """Visualize frequent mutations across variant groups."""

    data = prepare_frequency_labels(
        data,
        analysis_type
    )

    top = global_records(data).sort_values(
        ["Callable_Frequency", "Display_Label"],
        ascending=[False, True]
    ).head(
        MUTATION_HEATMAP_TOP_N
    )

    labels = top["Display_Label"].tolist()

    subset = data.loc[
        data["Display_Label"].isin(labels)
        & data["Group"].isin(VARIANTS)
    ]

    table = subset.pivot(
        index="Display_Label",
        columns="Group",
        values="Callable_Frequency"
    ).reindex(
        index=labels,
        columns=VARIANTS
    )

    unknown_table = subset.pivot(
        index="Display_Label",
        columns="Group",
        values="Unknown_Count"
    ).reindex(
        index=labels,
        columns=VARIANTS
    )

    matrix = table.to_numpy(
        dtype=float,
        copy=True
    )

    unknown = unknown_table.to_numpy(
        dtype=float,
        copy=True
    )

    fig, ax = plt.subplots(
        figsize=(12, max(6, len(labels) * 0.38))
    )

    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#D1D5DB")

    image = ax.imshow(
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=100,
        aspect="auto"
    )

    for i in range(len(labels)):

        for j in range(len(VARIANTS)):

            value = matrix[i, j]

            if np.isnan(value):

                label = "NA"
                color = "black"

            else:

                label = f"{value:.0f}"

                if unknown[i, j] > 0:
                    label += "*"

                color = (
                    "white"
                    if value >= 60
                    else "black"
                )

            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                fontsize=8,
                color=color
            )

    ax.set_xticks(
        range(len(VARIANTS)),
        [variant.title() for variant in VARIANTS]
    )

    ax.set_yticks(
        range(len(labels)),
        labels,
        fontsize=8
    )

    ax.set_title(
        f"{analysis_type.replace('_', ' ').title()} "
        "Mutation Frequency Heatmap"
    )

    fig.colorbar(
        image,
        ax=ax,
        label="Callable frequency (%)"
    )

    ax.text(
        0.5,
        -0.04,
        "* Unknown observations present; NA: no callable estimate",
        transform=ax.transAxes,
        ha="center",
        fontsize=9
    )

    return save_figure(
        fig,
        "frequency",
        f"{analysis_type}_frequency_heatmap"
    )


def plot_raw_vs_callable_frequency(data, analysis_type):
    """Compare raw and callable frequencies."""

    data = prepare_frequency_labels(
        data,
        analysis_type
    )

    data = global_records(data)

    data = data.loc[
        (data["Unknown_Count"] > 0)
        & data["Callable_Frequency"].notna()
    ].copy()

    data["Frequency_Difference"] = (
        data["Callable_Frequency"]
        - data["Raw_Frequency"]
    )

    data = data.nlargest(
        MUTATION_TOP_N,
        "Frequency_Difference"
    )

    fig, ax = plt.subplots(figsize=(12, 7))

    if data.empty:

        ax.text(
            0.5,
            0.5,
            "No unknown observations",
            transform=ax.transAxes,
            ha="center"
        )

        ax.set_axis_off()

    else:

        y = np.arange(len(data))
        height = 0.36

        raw = ax.barh(
            y - height / 2,
            data["Raw_Frequency"],
            height,
            label="Raw frequency",
            color="#94A3B8"
        )

        callable_bars = ax.barh(
            y + height / 2,
            data["Callable_Frequency"],
            height,
            label="Callable frequency",
            color="#2563EB"
        )

        ax.bar_label(
            raw,
            fmt="%.2f%%",
            padding=3
        )

        ax.bar_label(
            callable_bars,
            fmt="%.2f%%",
            padding=3
        )

        ax.set_yticks(
            y,
            data["Display_Label"]
        )

        ax.invert_yaxis()

        ax.set_xlim(0, 120)
        ax.set_xlabel("Frequency (%)")
        ax.legend()

    ax.set_title(
        f"Raw vs Callable Frequency: "
        f"{analysis_type.replace('_', ' ').title()}"
    )

    return save_figure(
        fig,
        "frequency",
        f"{analysis_type}_raw_vs_callable"
    )


def plot_callability_distribution(
    nucleotide_frequencies,
    amino_acid_frequencies
):
    """Compare callable and unknown observations."""

    fig, ax = plt.subplots(figsize=(9, 5))

    datasets = [
        nucleotide_frequencies,
        amino_acid_frequencies
    ]

    callable_counts = []
    unknown_counts = []

    for data in datasets:

        data = global_records(data)

        callable_counts.append(
            data["Callable_Genomes"].sum()
        )

        unknown_counts.append(
            data["Unknown_Count"].sum()
        )

    totals = (
        np.array(callable_counts)
        + np.array(unknown_counts)
    )

    callable_percentages = np.divide(
        np.array(callable_counts) * 100,
        totals,
        out=np.zeros(2, dtype=float),
        where=totals != 0
    )

    unknown_percentages = np.divide(
        np.array(unknown_counts) * 100,
        totals,
        out=np.zeros(2, dtype=float),
        where=totals != 0
    )

    labels = [
        "Nucleotide",
        "Amino acid"
    ]

    ax.barh(
        labels,
        callable_percentages,
        color="#16A34A",
        label="Callable"
    )

    ax.barh(
        labels,
        unknown_percentages,
        left=callable_percentages,
        color="#D97706",
        label="Unknown"
    )

    for i in range(len(labels)):

        ax.text(
            callable_percentages[i] / 2,
            i,
            (
                f"{callable_percentages[i]:.2f}%\n"
                f"{callable_counts[i]:,}/{totals[i]:,}"
            ),
            ha="center",
            va="center",
            color="white",
            fontweight="bold"
        )

        ax.text(
            101,
            i,
            f"{unknown_counts[i]} unknown",
            va="center",
            fontsize=9
        )

    ax.set_xlim(0, 125)
    ax.set_xlabel("Observation percentage")
    ax.set_title("Mutation Observation Callability")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.3))

    return save_figure(
        fig,
        "frequency",
        "mutation_callability"
    )


# ============================================================
# VARIANT COMPARISON
# ============================================================

COMPARISON_SCOPES = (
    "nucleotide",
    "amino_acid",
    "spike_nucleotide",
    "rbd_nucleotide",
    "spike_amino_acid"
)


def format_scope_name(scope):
    """Convert an analysis scope into a readable label."""

    labels = {
        "nucleotide": "Nucleotide",
        "amino_acid": "Amino Acid",
        "spike_nucleotide": "Spike Nucleotide",
        "rbd_nucleotide": "RBD Nucleotide",
        "spike_amino_acid": "Spike Amino Acid"
    }

    return labels.get(
        scope,
        scope.replace("_", " ").title()
    )


def load_comparison_tables():
    """Load comparison tables for all analysis scopes."""

    comparisons = {}

    for scope in COMPARISON_SCOPES:

        comparisons[scope] = {
            "profiles": load_table(
                MUTATION_COMPARISON_DIR,
                f"{scope}_profiles.csv"
            ),

            "variant_summary": load_table(
                MUTATION_COMPARISON_DIR,
                f"{scope}_variant_summary.csv"
            ),

            "pairwise": load_table(
                MUTATION_COMPARISON_DIR,
                f"{scope}_pairwise.csv"
            )
        }

    return comparisons


def plot_mutation_profile_distribution(comparisons):
    """Compare mutation profile types across analysis scopes."""

    profile_types = [
        "universal",
        "common",
        "shared",
        "variant_specific",
        "unobserved"
    ]

    fig, ax = plt.subplots(figsize=(12, 6))

    labels = [
        format_scope_name(scope)
        for scope in COMPARISON_SCOPES
    ]

    left = np.zeros(len(COMPARISON_SCOPES))

    for profile_type in profile_types:

        values = np.array([
            (
                comparisons[scope]["profiles"]["Profile_Type"]
                == profile_type
            ).sum()
            for scope in COMPARISON_SCOPES
        ])

        bars = ax.barh(
            labels,
            values,
            left=left,
            color=MUTATION_PROFILE_COLORS[profile_type],
            label=profile_type.replace("_", " ").title()
        )

        for bar, value in zip(bars, values):

            if value >= 10:

                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_y() + bar.get_height() / 2,
                    str(value),
                    ha="center",
                    va="center",
                    color=(
                        "white"
                        if profile_type == "variant_specific"
                        else "#172033"
                    ),
                    fontweight="bold"
                )

        left += values

    for index, total in enumerate(left):

        ax.text(
            total + 4,
            index,
            str(int(total)),
            va="center"
        )

    ax.margins(x=0.15)
    ax.invert_yaxis()

    ax.set_xlabel("Unique mutations")
    ax.set_title("Mutation Profile Distribution")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.12),
        ncol=3
    )

    return save_figure(
        fig,
        "variant_comparison",
        "mutation_profile_distribution"
    )


def plot_profile_percentages(comparisons):
    """Compare relative mutation profile proportions."""

    profile_types = [
        "universal",
        "common",
        "shared",
        "variant_specific",
        "unobserved"
    ]

    fig, ax = plt.subplots(figsize=(12, 6))

    labels = [
        format_scope_name(scope)
        for scope in COMPARISON_SCOPES
    ]

    totals = np.array([
        len(comparisons[scope]["profiles"])
        for scope in COMPARISON_SCOPES
    ])

    left = np.zeros(len(COMPARISON_SCOPES))

    for profile_type in profile_types:

        counts = np.array([
            (
                comparisons[scope]["profiles"]["Profile_Type"]
                == profile_type
            ).sum()
            for scope in COMPARISON_SCOPES
        ])

        values = np.divide(
            counts * 100,
            totals,
            out=np.zeros(len(totals), dtype=float),
            where=totals != 0
        )

        bars = ax.barh(
            labels,
            values,
            left=left,
            color=MUTATION_PROFILE_COLORS[profile_type],
            label=profile_type.replace("_", " ").title()
        )

        for bar, value in zip(bars, values):

            if value >= 6:

                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    bar.get_y() + bar.get_height() / 2,
                    f"{value:.1f}%",
                    ha="center",
                    va="center",
                    color=(
                        "white"
                        if profile_type == "variant_specific"
                        else "#172033"
                    ),
                    fontsize=9
                )

        left += values

    ax.set_xlim(0, 100)
    ax.invert_yaxis()

    ax.set_xlabel("Percentage of unique mutations")
    ax.set_title("Relative Mutation Profile Distribution")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.12),
        ncol=3
    )

    return save_figure(
        fig,
        "variant_comparison",
        "mutation_profile_percentages"
    )


def plot_variant_specific_mutations(data, scope):
    """Compare shared and variant-specific mutations."""

    data = order_variants(data)

    labels = data["Variant"].astype(str).str.title()

    specific = data["Variant_Specific_Mutations"]
    shared = data["Shared_Mutations"]

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.bar(
        labels,
        specific,
        color="#2563EB",
        label="Variant-specific"
    )

    ax.bar(
        labels,
        shared,
        bottom=specific,
        color="#94A3B8",
        label="Observed in multiple variants"
    )

    for index, total in enumerate(specific + shared):

        ax.text(
            index,
            total + 1,
            str(int(total)),
            ha="center"
        )

    ax.margins(y=0.15)

    ax.set_ylabel("Unique observed mutations")

    ax.set_title(
        f"Shared and Specific Mutations: "
        f"{format_scope_name(scope)}"
    )

    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "variant_comparison",
        f"{scope}_shared_specific_mutations"
    )


def plot_characteristic_mutations(comparisons):
    """Compare characteristic mutations across analysis scopes."""

    fig, ax = plt.subplots(figsize=(13, 7))

    x = np.arange(len(VARIANTS))
    width = 0.15

    colors = [
        "#2563EB",
        "#16A34A",
        "#D97706",
        "#9333EA",
        "#DC2626"
    ]

    for index, scope in enumerate(COMPARISON_SCOPES):

        data = comparisons[scope][
            "variant_summary"
        ].set_index(
            "Variant"
        ).reindex(
            VARIANTS
        )

        offset = (
            index - (len(COMPARISON_SCOPES) - 1) / 2
        ) * width

        bars = ax.bar(
            x + offset,
            data["Characteristic_Mutations"],
            width,
            label=format_scope_name(scope),
            color=colors[index]
        )

        ax.bar_label(
            bars,
            padding=3,
            fontsize=8
        )

    ax.set_xticks(
        x,
        [variant.title() for variant in VARIANTS]
    )

    ax.margins(y=0.15)

    ax.set_ylabel("Characteristic mutations")
    ax.set_title("Characteristic Mutations by Variant")

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.12),
        ncol=3
    )

    add_grid(ax)

    return save_figure(
        fig,
        "variant_comparison",
        "characteristic_mutations_by_variant"
    )


def plot_spike_rbd_comparison(comparisons):
    """Compare whole-genome, Spike and RBD mutation sets."""

    fig, ax = plt.subplots(figsize=(11, 6))

    scopes = [
        "nucleotide",
        "spike_nucleotide",
        "rbd_nucleotide"
    ]

    colors = [
        "#94A3B8",
        "#2563EB",
        "#D97706"
    ]

    x = np.arange(len(VARIANTS))
    width = 0.25

    for index, scope in enumerate(scopes):

        data = comparisons[scope][
            "variant_summary"
        ].set_index(
            "Variant"
        ).reindex(
            VARIANTS
        )

        bars = ax.bar(
            x + (index - 1) * width,
            data["Observed_Mutations"],
            width,
            color=colors[index],
            label=format_scope_name(scope)
        )

        ax.bar_label(
            bars,
            padding=3,
            fontsize=9
        )

    ax.set_xticks(
        x,
        [variant.title() for variant in VARIANTS]
    )

    ax.margins(y=0.15)

    ax.set_ylabel("Unique observed mutations")
    ax.set_title("Whole Genome vs Spike vs RBD Mutations")
    ax.legend()

    add_grid(ax)

    return save_figure(
        fig,
        "variant_comparison",
        "whole_genome_spike_rbd_comparison"
    )


# ============================================================
# UPSET PLOTS
# ============================================================

def build_mutation_intersections(profiles):
    """Count exact observed variant combinations."""

    from collections import Counter

    intersections = Counter()

    for value in profiles["Present_Variants"].dropna():

        present = set(
            str(value).split(";")
        )

        combination = tuple(
            variant
            for variant in VARIANTS
            if variant in present
        )

        if combination:

            intersections[combination] += 1

    return sorted(
        intersections.items(),
        key=lambda item: (
            -item[1],
            -len(item[0]),
            item[0]
        )
    )


def plot_mutation_upset(profiles, scope):
    """Generate an UpSet-style mutation intersection plot."""

    intersections = build_mutation_intersections(
        profiles
    )

    if not intersections:

        fig, ax = plt.subplots(figsize=(8, 4))

        ax.text(
            0.5,
            0.5,
            "No observed mutation intersections",
            transform=ax.transAxes,
            ha="center"
        )

        ax.set_axis_off()

        return save_figure(
            fig,
            "variant_comparison",
            f"{scope}_upset"
        )

    combinations = [
        combination
        for combination, _ in intersections
    ]

    counts = [
        count
        for _, count in intersections
    ]

    x = np.arange(len(combinations))

    fig, (bar_ax, matrix_ax) = plt.subplots(
        2,
        1,
        figsize=(
            max(10, len(combinations) * 0.65),
            8
        ),
        sharex=True,
        gridspec_kw={
            "height_ratios": [3, 2]
        }
    )

    bars = bar_ax.bar(
        x,
        counts,
        color="#2563EB",
        width=0.65
    )

    label_bars(bar_ax, bars)

    bar_ax.set_ylabel("Intersection size")

    bar_ax.set_title(
        f"Mutation Intersections: "
        f"{format_scope_name(scope)}"
    )

    add_grid(bar_ax)

    for index, variant in enumerate(VARIANTS):

        if index % 2 == 0:

            matrix_ax.axhspan(
                index - 0.5,
                index + 0.5,
                color="#F1F5F9"
            )

    for column, combination in enumerate(combinations):

        active_rows = [
            index
            for index, variant in enumerate(VARIANTS)
            if variant in combination
        ]

        matrix_ax.scatter(
            np.full(len(VARIANTS), column),
            np.arange(len(VARIANTS)),
            s=40,
            color="#CBD5E1",
            zorder=2
        )

        if len(active_rows) > 1:

            matrix_ax.plot(
                [column, column],
                [min(active_rows), max(active_rows)],
                color="#2563EB",
                linewidth=2,
                zorder=3
            )

        matrix_ax.scatter(
            np.full(len(active_rows), column),
            active_rows,
            s=55,
            color="#2563EB",
            zorder=4
        )

    matrix_ax.set_yticks(
        range(len(VARIANTS)),
        [variant.title() for variant in VARIANTS]
    )

    matrix_ax.set_ylim(
        len(VARIANTS) - 0.5,
        -0.5
    )

    matrix_ax.set_xlim(
        -0.5,
        len(combinations) - 0.5
    )

    matrix_ax.set_xticks([])

    matrix_ax.set_xlabel(
        "Exact observed variant combinations"
    )

    matrix_ax.text(
        0.5,
        -0.13,
        "Unobserved mutations may include uncertain absences.",
        transform=matrix_ax.transAxes,
        ha="center",
        fontsize=9
    )

    return save_figure(
        fig,
        "variant_comparison",
        f"{scope}_upset"
    )


# ============================================================
# JACCARD SIMILARITY AND DISTANCE
# ============================================================

def build_jaccard_matrix(data, metric):
    """Build a symmetric pairwise Jaccard matrix."""

    columns = {
        "similarity": "Jaccard_Similarity",
        "distance": "Jaccard_Distance"
    }

    if metric not in columns:

        raise ValueError(
            f"Unsupported Jaccard metric: {metric}"
        )

    column = columns[metric]

    size = len(VARIANTS)

    matrix = np.full(
        (size, size),
        np.nan,
        dtype=float
    )

    np.fill_diagonal(
        matrix,
        1.0 if metric == "similarity" else 0.0
    )

    variant_index = {
        variant: index
        for index, variant in enumerate(VARIANTS)
    }

    seen_pairs = set()

    for row in data.itertuples(index=False):

        i = variant_index[row.Variant_A]
        j = variant_index[row.Variant_B]

        pair = tuple(sorted((i, j)))

        if i == j or pair in seen_pairs:

            raise ValueError(
                f"Invalid or duplicate pair: {pair}"
            )

        seen_pairs.add(pair)

        value = getattr(row, column)

        if pd.notna(value):

            value = float(value)

            if not 0 <= value <= 1:

                raise ValueError(
                    f"Invalid Jaccard value: {value}"
                )

            matrix[i, j] = value
            matrix[j, i] = value

    expected_pairs = size * (size - 1) // 2

    if len(seen_pairs) != expected_pairs:

        raise ValueError(
            "Incomplete pairwise comparison table."
        )

    return matrix


def plot_jaccard_heatmap(data, scope, metric):
    """Visualize pairwise Jaccard similarity or distance."""

    matrix = build_jaccard_matrix(
        data,
        metric
    )

    fig, ax = plt.subplots(figsize=(8, 7))

    cmap = plt.get_cmap(
        "Blues" if metric == "similarity" else "Reds"
    ).copy()

    cmap.set_bad("#D1D5DB")

    image = ax.imshow(
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=1
    )

    for i in range(len(VARIANTS)):

        for j in range(len(VARIANTS)):

            value = matrix[i, j]

            if np.isnan(value):

                label = "NA"
                color = "black"

            else:

                label = f"{value:.4f}"

                color = (
                    "white"
                    if value >= 0.6
                    else "black"
                )

            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                color=color,
                fontsize=10,
                fontweight="normal" 
            )

    labels = [
        variant.title()
        for variant in VARIANTS
    ]

    ax.set_xticks(
        range(len(VARIANTS)),
        labels
    )

    ax.set_yticks(
        range(len(VARIANTS)),
        labels
    )

    ax.set_title(
        f"Jaccard {metric.title()} Matrix\n"
        f"{format_scope_name(scope)}"
    )

    fig.colorbar(
        image,
        ax=ax,
        label=f"Jaccard {metric.title()}"
    )

    ax.text(
        0.5,
        -0.12,
        "Based on observed mutation profiles; not evolutionary distance.",
        transform=ax.transAxes,
        ha="center",
        fontsize=8
    )

    return save_figure(
        fig,
        "similarity",
        f"{scope}_jaccard_{metric}"
    )


def plot_mean_jaccard_similarity(comparisons):
    """Compare mean pairwise similarity across analysis scopes."""

    labels = []
    means = []
    minimums = []
    maximums = []

    for scope in COMPARISON_SCOPES:

        values = comparisons[scope][
            "pairwise"
        ]["Jaccard_Similarity"].dropna()

        labels.append(
            format_scope_name(scope)
        )

        means.append(values.mean())
        minimums.append(values.min())
        maximums.append(values.max())

    means = np.array(means)
    minimums = np.array(minimums)
    maximums = np.array(maximums)

    errors = np.vstack([
        means - minimums,
        maximums - means
    ])

    fig, ax = plt.subplots(figsize=(12, 6))

    bars = ax.bar(
        labels,
        means,
        yerr=errors,
        capsize=5,
        color="#2563EB",
        alpha=0.8
    )

    ax.bar_label(
        bars,
        fmt="%.4f",
        padding=5,
        fontsize=9
    )

    ax.tick_params(
        axis="x",
        labelrotation=15
    )

    ax.margins(y=0.2)

    ax.set_ylabel("Mean Jaccard similarity")

    ax.set_title(
        "Mean Pairwise Jaccard Similarity by Analysis Scope"
    )

    ax.text(
        0.5,
        -0.2,
        "Error bars show the minimum and maximum pairwise values.",
        transform=ax.transAxes,
        ha="center",
        fontsize=9
    )

    add_grid(ax)

    return save_figure(
        fig,
        "similarity",
        "mean_jaccard_similarity"
    )


def plot_pairwise_shared_mutations(data, scope):
    """Visualize shared mutation counts for variant pairs."""

    size = len(VARIANTS)

    matrix = np.full(
        (size, size),
        np.nan,
        dtype=float
    )

    variant_index = {
        variant: index
        for index, variant in enumerate(VARIANTS)
    }

    for row in data.itertuples(index=False):

        i = variant_index[row.Variant_A]
        j = variant_index[row.Variant_B]

        matrix[i, j] = row.Shared_Mutations
        matrix[j, i] = row.Shared_Mutations

    fig, ax = plt.subplots(figsize=(8, 7))

    cmap = plt.get_cmap("Greens").copy()
    cmap.set_bad("#E5E7EB")

    maximum = (
        np.nanmax(matrix)
        if np.isfinite(matrix).any()
        else 1
    )

    maximum = max(maximum, 1)

    image = ax.imshow(
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=maximum
    )

    for i in range(size):

        for j in range(size):

            value = matrix[i, j]

            ax.text(
                j,
                i,
                "-" if np.isnan(value) else str(int(value)),
                ha="center",
                va="center",
                color=(
                    "white"
                    if pd.notna(value)
                    and value > maximum * 0.6
                    else "black"
                )
            )

    labels = [
        variant.title()
        for variant in VARIANTS
    ]

    ax.set_xticks(range(size), labels)
    ax.set_yticks(range(size), labels)

    ax.set_title(
        f"Pairwise Shared Mutations\n"
        f"{format_scope_name(scope)}"
    )

    fig.colorbar(
        image,
        ax=ax,
        label="Shared mutation count"
    )

    return save_figure(
        fig,
        "similarity",
        f"{scope}_pairwise_shared_mutations"
    )


# ============================================================
# VISUAL TABLES
# ============================================================

def format_table_value(value):
    """Format values for readable visual tables."""

    if pd.isna(value):
        return "N/A"

    if isinstance(value, (bool, np.bool_)):
        return "Yes" if value else "No"

    if isinstance(value, (int, np.integer)):
        return f"{value:,}"

    if isinstance(value, (float, np.floating)):

        if float(value).is_integer():
            return f"{int(value):,}"

        return f"{value:.4f}".rstrip("0").rstrip(".")

    return str(value)


def format_column_name(column):
    """Convert column names into readable headers."""

    return str(column).replace("_", " ")


def render_visual_table(
    data,
    title,
    filename,
    column_widths=None,
    note=None
):
    """Render a DataFrame as a publication-ready PNG table."""

    data = data.copy()

    headers = [
        textwrap.fill(
            format_column_name(column),
            width=20
        )
        for column in data.columns
    ]

    rows = [
        [
            textwrap.fill(
                format_table_value(value),
                width=65
            )
            for value in row
        ]
        for row in data.itertuples(
            index=False,
            name=None
        )
    ]

    if not rows:

        rows = [
            ["No records"] + [""] * (len(headers) - 1)
        ]

    row_lines = [
        max(value.count("\n") + 1 for value in row)
        for row in rows
    ]

    header_lines = max(
        header.count("\n") + 1
        for header in headers
    )

    total_lines = sum(row_lines) + header_lines

    figure_width = max(
        9,
        min(24, len(headers) * 2.1)
    )

    figure_height = max(
        3,
        total_lines * 0.38 + 1.6
    )

    fig, ax = plt.subplots(
        figsize=(figure_width, figure_height)
    )

    ax.set_axis_off()

    ax.set_title(
        title,
        fontsize=16,
        fontweight="bold",
        pad=20
    )

    table = ax.table(
        cellText=rows,
        colLabels=headers,
        cellLoc="center",
        colLoc="center",
        colWidths=column_widths,
        bbox=[0, 0.06, 1, 0.88]
    )

    table.auto_set_font_size(False)
    table.set_fontsize(9)

    for (row_index, column_index), cell in (
        table.get_celld().items()
    ):

        cell.set_edgecolor("#CBD5E1")
        cell.set_linewidth(0.6)

        if row_index == 0:

            cell.set_facecolor("#1E3A5F")

            cell.set_text_props(
                color="white",
                weight="bold"
            )

            cell.set_height(
                0.88 * header_lines / total_lines
            )

        else:

            cell.set_facecolor(
                "#F1F5F9"
                if row_index % 2 == 0
                else "white"
            )

            cell.set_text_props(
                color="#172033"
            )

            cell.set_height(
                0.88
                * row_lines[row_index - 1]
                / total_lines
            )

    if note:

        ax.text(
            0.5,
            0.01,
            textwrap.fill(note, width=140),
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9,
            color="#475569"
        )

    return save_figure(
        fig,
        "tables",
        filename
    )


def dictionary_to_table(data):
    """Convert a summary dictionary into a two-column table."""

    return pd.DataFrame([
        {
            "Metric": format_column_name(key),
            "Value": value
        }
        for key, value in data.items()
    ])


def load_mutation_summary():
    """Load the exported JSON analysis summary."""

    with open(
        MUTATION_SUMMARY_FILE,
        "r",
        encoding="utf-8"
    ) as file:

        return json.load(file)


def create_frequency_visual_table(
    data,
    analysis_type,
    filename,
    title
):
    """Create a ranked mutation frequency table."""

    data = global_records(data)

    data = data.dropna(
        subset=["Callable_Frequency"]
    )

    data = data.sort_values(
        "Callable_Frequency",
        ascending=False
    ).head(MUTATION_TOP_N)

    if analysis_type == "nucleotide":

        columns = [
            "Mutation_ID",
            "Genomic_Regions",
            "Carrier_Count",
            "Callable_Genomes",
            "Unknown_Count",
            "Raw_Frequency",
            "Callable_Frequency"
        ]

    else:

        columns = [
            "Gene",
            "Protein_ID",
            "Amino_Acid_Change",
            "Carrier_Count",
            "Callable_Genomes",
            "Unknown_Count",
            "Raw_Frequency",
            "Callable_Frequency"
        ]

    data = data[columns].copy()

    data = data.rename(columns={
        "Raw_Frequency": "Raw Frequency (%)",
        "Callable_Frequency": "Callable Frequency (%)"
    })

    return render_visual_table(
        data,
        title,
        filename,
        note=(
            "Frequency values are percentages. "
            "Unknown observations are excluded "
            "from callable frequency denominators."
        )
    )


def create_characteristic_spike_table(profiles):
    """List all characteristic Spike mutations by variant."""

    records = []

    for variant in VARIANTS:

        subset = profiles.loc[
            profiles["Characteristic_Variant"] == variant
        ].sort_values(
            "Amino_Acid_Position"
        )

        changes = subset[
            "Amino_Acid_Change"
        ].dropna().tolist()

        records.append({
            "Variant": variant.title(),
            "Count": len(changes),
            "Characteristic Spike Mutations": (
                ", ".join(changes)
                if changes else "None"
            )
        })

    return render_visual_table(
        pd.DataFrame(records),
        "Characteristic Spike Amino Acid Mutations",
        "characteristic_spike_mutations",
        column_widths=[0.15, 0.10, 0.75],
        note=(
            "Dataset-specific characteristic candidates. "
            f"Minimum callable frequency: "
            f"{CHARACTERISTIC_FREQUENCY_THRESHOLD}%."
        )
    )


def create_mutation_profile_table(comparisons):
    """Summarize mutation profiles across analysis scopes."""

    records = []

    for scope in COMPARISON_SCOPES:

        profiles = comparisons[scope]["profiles"]

        counts = profiles[
            "Profile_Type"
        ].value_counts()

        records.append({
            "Analysis Scope": format_scope_name(scope),
            "Universal": counts.get("universal", 0),
            "Common": counts.get("common", 0),
            "Shared": counts.get("shared", 0),
            "Variant Specific": counts.get(
                "variant_specific", 0
            ),
            "Unobserved": counts.get("unobserved", 0),
            "Total": len(profiles),
            "Characteristic": profiles[
                "Characteristic_Variant"
            ].isin(VARIANTS).sum()
        })

    return render_visual_table(
        pd.DataFrame(records),
        "Mutation Profile Summary",
        "mutation_profile_summary"
    )


def generate_visual_tables(
    nucleotide_frequencies,
    amino_acid_frequencies,
    comparisons
):
    """Generate all mutation analysis visual tables."""

    summary = load_mutation_summary()

    figures = []

    # 01. Dataset summary

    figures.append(
        render_visual_table(
            dictionary_to_table(
                summary["Dataset_Summary"]
            ),
            "Dataset Summary",
            "dataset_summary"
        )
    )

    # 02. Mutation summary

    figures.append(
        render_visual_table(
            dictionary_to_table(
                summary["Mutation_Summary"]
            ),
            "Mutation Analysis Summary",
            "mutation_summary"
        )
    )

    # 03. Variant statistics

    variant_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "variant_statistics.csv"
    )

    variant_stats = order_variants(variant_stats)

    figures.append(
        render_visual_table(
            variant_stats[[
                "Variant",
                "Genome_Count",
                "Total_Mutations",
                "Unique_Mutations",
                "Mean_Mutations",
                "Median_Mutations",
                "Minimum_Mutations",
                "Maximum_Mutations",
                "Standard_Deviation"
            ]],
            "Descriptive Statistics by Variant",
            "variant_statistics"
        )
    )

    # 04. Region statistics

    region_stats = global_records(
        load_table(
            MUTATION_STATISTICS_DIR,
            "region_statistics.csv"
        )
    )

    figures.append(
        render_visual_table(
            region_stats[[
                "Region",
                "Region_Length",
                "Mutation_Events",
                "Unique_Mutations",
                "Substitution_Count",
                "Insertion_Count",
                "Deletion_Count",
                "Mutations_Per_Kb_Per_Genome"
            ]],
            "Genomic Region Statistics",
            "region_statistics",
            note=(
                "Spike RBD is a subregion of Spike. "
                "Overlapping regions must not be summed "
                "as independent mutation totals."
            )
        )
    )

    # 05. Mutation type statistics

    mutation_types = load_table(
        MUTATION_STATISTICS_DIR,
        "mutation_type_statistics.csv"
    )

    figures.append(
        render_visual_table(
            mutation_types,
            "Mutation Type Statistics",
            "mutation_type_statistics"
        )
    )

    # 06. Amino acid summary

    figures.append(
        render_visual_table(
            dictionary_to_table(
                summary["Amino_Acid_Summary"]
            ),
            "Amino Acid Analysis Summary",
            "amino_acid_statistics"
        )
    )

    # 07. Protein statistics

    protein_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "protein_statistics.csv"
    )

    figures.append(
        render_visual_table(
            protein_stats[[
                "Gene",
                "Protein_ID",
                "Protein_Product",
                "Effect_Records",
                "Raw_AA_Observations",
                "Unique_AA_Observations",
                "Unique_AA_Changes"
            ]],
            "Protein Mutation Statistics",
            "protein_statistics",
            note=(
                "Overlapping CDS models may produce "
                "multiple effects for one nucleotide event."
            )
        )
    )

    # 08. Top nucleotide mutations

    figures.append(
        create_frequency_visual_table(
            nucleotide_frequencies,
            "nucleotide",
            "top_nucleotide_mutations",
            "Most Frequent Nucleotide Mutations"
        )
    )

    # 09. Top amino acid mutations

    figures.append(
        create_frequency_visual_table(
            amino_acid_frequencies,
            "amino_acid",
            "top_amino_acid_mutations",
            "Most Frequent Amino Acid Mutations"
        )
    )

    # 10. Top Spike mutations

    spike_frequencies = amino_acid_frequencies.loc[
        amino_acid_frequencies["Gene"] == "S"
    ]

    figures.append(
        create_frequency_visual_table(
            spike_frequencies,
            "amino_acid",
            "top_spike_mutations",
            "Most Frequent Spike Amino Acid Mutations"
        )
    )

    # 11. Characteristic Spike mutations

    figures.append(
        create_characteristic_spike_table(
            comparisons["spike_amino_acid"]["profiles"]
        )
    )

    # 12. Mutation profiles

    figures.append(
        create_mutation_profile_table(comparisons)
    )

    # 13. Transition / transversion statistics

    titv_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "titv_statistics.csv"
    )

    figures.append(
        render_visual_table(
            titv_stats,
            "Transition / Transversion Statistics",
            "titv_statistics"
        )
    )

    # 14. Callability statistics

    frequency_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "frequency_statistics.csv"
    )

    figures.append(
        render_visual_table(
            frequency_stats[[
                "Analysis_Type",
                "Group",
                "Possible_Observations",
                "Callable_Observations",
                "Carrier_Observations",
                "Absent_Observations",
                "Unknown_Observations",
                "Callability_Percentage"
            ]],
            "Mutation Observation Callability",
            "callability_statistics"
        )
    )

    # 15. Jaccard comparison statistics

    comparison_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "comparison_statistics.csv"
    )

    figures.append(
        render_visual_table(
            comparison_stats[[
                "Analysis_Scope",
                "Unique_Mutations",
                "Characteristic_Mutations",
                "Pairwise_Comparisons",
                "Mean_Jaccard_Similarity",
                "Minimum_Jaccard_Similarity",
                "Maximum_Jaccard_Similarity"
            ]],
            "Pairwise Mutation Comparison Statistics",
            "comparison_statistics"
        )
    )

    return figures


# ============================================================
# ALGORITHM DIAGRAM UTILITIES
# ============================================================

def render_flow_diagram(
    title,
    filename,
    steps,
    note=None
):
    """Render a vertical algorithm workflow diagram."""

    from matplotlib.patches import FancyBboxPatch

    count = len(steps)

    fig, ax = plt.subplots(
        figsize=(12, max(5, count * 1.45))
    )

    ax.set_xlim(0, 12)
    ax.set_ylim(0, count * 1.45 + 1)
    ax.set_axis_off()

    ax.set_title(
        title,
        fontsize=17,
        fontweight="bold",
        pad=18
    )

    positions = []

    for index, step in enumerate(steps):

        heading, description = step

        y = (
            count * 1.45
            - index * 1.45
        )

        positions.append(y)

        background = (
            "#DBEAFE"
            if index == 0
            else "#DCFCE7"
            if index == count - 1
            else "#F8FAFC"
        )

        box = FancyBboxPatch(
            (0.8, y - 0.48),
            10.4,
            0.96,
            boxstyle="round,pad=0.05",
            facecolor=background,
            edgecolor="#64748B",
            linewidth=1.2
        )

        ax.add_patch(box)

        ax.text(
            6,
            y + 0.20,
            heading,
            ha="center",
            va="center",
            fontsize=12,
            fontweight="bold",
            color="#172033"
        )

        ax.text(
            6,
            y - 0.16,
            textwrap.fill(
                description,
                width=100
            ),
            ha="center",
            va="center",
            fontsize=9,
            color="#334155"
        )

    for first, second in zip(
        positions,
        positions[1:]
    ):

        ax.annotate(
            "",
            xy=(6, second + 0.50),
            xytext=(6, first - 0.50),
            arrowprops={
                "arrowstyle": "-|>",
                "color": "#475569",
                "linewidth": 1.4
            }
        )

    if note:

        ax.text(
            6,
            0.18,
            textwrap.fill(note, width=110),
            ha="center",
            va="center",
            fontsize=9,
            color="#64748B"
        )

    return save_figure(
        fig,
        "diagrams",
        filename
    )


def render_sequence_diagram(
    title,
    filename,
    rows,
    column_labels=None,
    column_colors=None,
    note=None
):
    """Render aligned sequence examples as colored cells."""

    from matplotlib.patches import Rectangle

    column_count = len(rows[0][1])

    if any(
        len(values) != column_count
        for _, values in rows
    ):

        raise ValueError(
            "Sequence diagram rows must have equal lengths."
        )

    fig, ax = plt.subplots(
        figsize=(
            max(10, column_count * 1.15),
            max(4, len(rows) * 0.85 + 2)
        )
    )

    ax.set_xlim(-3.2, column_count + 0.3)
    ax.set_ylim(-1.5, len(rows) + 0.7)
    ax.set_axis_off()

    ax.set_title(
        title,
        fontsize=16,
        fontweight="bold",
        pad=20
    )

    for row_index, (label, values) in enumerate(rows):

        y = len(rows) - row_index - 1

        ax.text(
            -0.25,
            y + 0.4,
            label,
            ha="right",
            va="center",
            fontsize=10,
            fontweight="bold"
        )

        for column_index, value in enumerate(values):

            color = (
                column_colors[column_index]
                if column_colors
                else "#E2E8F0"
            )

            rectangle = Rectangle(
                (column_index + 0.05, y),
                0.9,
                0.8,
                facecolor=color,
                edgecolor="#94A3B8",
                linewidth=0.8
            )

            ax.add_patch(rectangle)

            ax.text(
                column_index + 0.5,
                y + 0.4,
                str(value),
                ha="center",
                va="center",
                fontsize=10,
                color="#172033"
            )

    if column_labels:

        for index, label in enumerate(column_labels):

            ax.text(
                index + 0.5,
                -0.25,
                str(label),
                ha="center",
                va="top",
                fontsize=8,
                rotation=35
            )

    if note:

        ax.text(
            (column_count - 1) / 2,
            -1.25,
            textwrap.fill(note, width=120),
            ha="center",
            va="center",
            fontsize=9,
            color="#64748B"
        )

    return save_figure(
        fig,
        "diagrams",
        filename
    )


# ============================================================
# ALGORITHM DIAGRAMS
# ============================================================

def generate_algorithm_diagrams(
    amino_acid_frequencies,
    comparisons
):
    """Generate explanatory mutation analysis diagrams."""

    figures = []

    # 01. Coordinate mapping

    figures.append(
        render_sequence_diagram(
            "Reference Coordinate Mapping",
            "coordinate_mapping_algorithm",
            rows=[
                (
                    "Alignment position",
                    ["1", "2", "3", "4", "5", "6", "7"]
                ),
                (
                    "Reference",
                    list("ATG--CA")
                ),
                (
                    "Reference position",
                    ["1", "2", "3", "None", "None", "4", "5"]
                ),
                (
                    "Insertion anchor",
                    ["-", "-", "-", "3", "3", "-", "-"]
                )
            ],
            column_colors=[
                "#DBEAFE",
                "#DBEAFE",
                "#DBEAFE",
                "#FDE68A",
                "#FDE68A",
                "#DBEAFE",
                "#DBEAFE"
            ],
            note=(
                "Illustrative example. Reference coordinates "
                "advance only at non-gap reference positions."
            )
        )
    )

    # 02. Mutation classification

    figures.append(
        render_sequence_diagram(
            "Alignment Column Classification",
            "mutation_classification_algorithm",
            rows=[
                ("Reference", list("ATG-CAGN-")),
                ("Query", list("ACGT-AGT-"))
            ],
            column_labels=[
                "Match",
                "Substitution",
                "Match",
                "Insertion",
                "Deletion",
                "Match",
                "Match",
                "Ambiguous",
                "Shared gap"
            ],
            column_colors=[
                "#DCFCE7",
                "#DBEAFE",
                "#DCFCE7",
                "#BBF7D0",
                "#FEE2E2",
                "#DCFCE7",
                "#DCFCE7",
                "#E2E8F0",
                "#E2E8F0"
            ],
            note=(
                "Illustrative example. Ambiguous nucleotides "
                "and shared gaps are not mutation events."
            )
        )
    )

    # 03. Indel grouping

    figures.append(
        render_sequence_diagram(
            "Consecutive Indel Grouping",
            "indel_grouping_algorithm",
            rows=[
                ("Reference", list("A--CTGA")),
                ("Query", list("AGTC--A")),
                (
                    "Event",
                    ["-", "INS 1", "INS 1", "-", "DEL 1", "DEL 1", "-"]
                )
            ],
            column_colors=[
                "#E2E8F0",
                "#DCFCE7",
                "#DCFCE7",
                "#E2E8F0",
                "#FEE2E2",
                "#FEE2E2",
                "#E2E8F0"
            ],
            note=(
                "Illustrative example. Two inserted bases "
                "form one insertion event; two deleted "
                "bases form one deletion event."
            )
        )
    )

    # 04. Terminal gap handling

    figures.append(
        render_sequence_diagram(
            "Terminal Gap Handling",
            "terminal_gap_handling",
            rows=[
                ("Reference", list("ATGCCGTA")),
                ("Query", list("--GC-GT-"))
            ],
            column_labels=[
                "Terminal gap",
                "Terminal gap",
                "Match",
                "Match",
                "Deletion",
                "Match",
                "Match",
                "Terminal gap"
            ],
            column_colors=[
                "#E2E8F0",
                "#E2E8F0",
                "#DCFCE7",
                "#DCFCE7",
                "#FEE2E2",
                "#DCFCE7",
                "#DCFCE7",
                "#E2E8F0"
            ],
            note=(
                "Illustrative example. Gaps outside the "
                "first and last covered query positions "
                "are excluded from deletion calls."
            )
        )
    )

    # 05. Region annotation

    figures.append(
        render_flow_diagram(
            "Genomic Region Annotation",
            "region_annotation_algorithm",
            steps=[
                (
                    "Mutation record",
                    "Reference start, reference end, "
                    "mutation type and insertion anchor"
                ),
                (
                    "Load region definitions",
                    "GENOMIC_REGIONS and GENOMIC_SUBREGIONS"
                ),
                (
                    "Check coordinate overlap",
                    "Mutation start <= region end AND "
                    "region start <= mutation end"
                ),
                (
                    "Handle insertions",
                    "Check genomic regions on both "
                    "sides of the insertion anchor"
                ),
                (
                    "Assign annotations",
                    "Genomic regions, subregions, "
                    "coding status and boundary information"
                )
            ],
            note=(
                "Overlapping regions may produce "
                "multiple annotations for one event."
            )
        )
    )

    # 06. Codon translation

    figures.append(
        render_sequence_diagram(
            "Codon Translation and Amino Acid Change",
            "codon_translation_algorithm",
            rows=[
                ("Reference codon", list("AAT")),
                ("Query codon", list("TAT")),
                ("Reference AA", ["", "N", ""]),
                ("Alternate AA", ["", "Y", ""])
            ],
            column_colors=[
                "#DBEAFE",
                "#E2E8F0",
                "#E2E8F0"
            ],
            note=(
                "Illustrative codon example: AAT encodes "
                "asparagine (N); TAT encodes tyrosine (Y). "
                "The result is a missense change."
            )
        )
    )

    # 07. Amino acid classification

    figures.append(
        render_flow_diagram(
            "Amino Acid Effect Classification",
            "amino_acid_classification_algorithm",
            steps=[
                (
                    "Annotated nucleotide mutation",
                    "Identify overlapping CDS models"
                ),
                (
                    "Map to CDS coordinates",
                    "Use GenBank feature locations, "
                    "codon positions and translation tables"
                ),
                (
                    "Evaluate indels",
                    "In-frame insertion, in-frame deletion, "
                    "frameshift or complex effect"
                ),
                (
                    "Evaluate substitutions",
                    "Reconstruct the complete query codon "
                    "using alignment coordinates"
                ),
                (
                    "Translate and classify",
                    "Synonymous, missense, stop gain, "
                    "stop loss, start loss or ambiguous"
                ),
                (
                    "Export effect records",
                    "Protein identity, codon change, "
                    "amino acid position and effect"
                )
            ],
            note=(
                "Uncertain codons and disrupted reading "
                "frames are handled conservatively."
            )
        )
    )

    # 08. Amino acid deduplication

    summary = load_mutation_summary()

    aa_summary = summary["Amino_Acid_Summary"]

    figures.append(
        render_flow_diagram(
            "Amino Acid Observation Deduplication",
            "amino_acid_deduplication_algorithm",
            steps=[
                (
                    "Raw amino acid observations",
                    f"{aa_summary['Raw_AA_Observations']:,} "
                    "observations"
                ),
                (
                    "Build observation key",
                    "Sequence_ID + Protein_ID + "
                    "Amino_Acid_Change"
                ),
                (
                    "Remove duplicate observations",
                    f"{aa_summary['Duplicate_AA_Observations']:,} "
                    "duplicates removed"
                ),
                (
                    "Unique amino acid observations",
                    f"{aa_summary['Unique_AA_Observations']:,} "
                    "genome-level observations"
                ),
                (
                    "Build distinct mutation key",
                    "Protein_ID + Amino_Acid_Change"
                ),
                (
                    "Distinct amino acid changes",
                    f"{aa_summary['Unique_AA_Changes']:,} "
                    "protein-specific changes"
                )
            ],
            note="Values are loaded from the current analysis summary."
        )
    )

    # 09. Frequency calculation

    global_aa = global_records(
        amino_acid_frequencies
    )

    candidates = global_aa.loc[
        (global_aa["Unknown_Count"] > 0)
        & global_aa["Callable_Frequency"].notna()
        & (global_aa["Carrier_Count"] > 0)
    ].sort_values(
        "Carrier_Count",
        ascending=False
    )

    if candidates.empty:

        frequency_steps = [
            (
                "Query genomes",
                "Exclude the reference genome"
            ),
            (
                "Classify observations",
                "Carrier, absent or unknown"
            ),
            (
                "Raw frequency",
                "Carrier count / total genomes x 100"
            ),
            (
                "Callable frequency",
                "Carrier count / callable genomes x 100"
            )
        ]

    else:

        row = candidates.iloc[0]

        frequency_steps = [
            (
                "Observed mutation",
                f"{row['Gene']}:"
                f"{row['Amino_Acid_Change']}"
            ),
            (
                "Total query genomes",
                f"{int(row['Total_Genomes'])} genomes"
            ),
            (
                "Observation classification",
                f"Carrier: {int(row['Carrier_Count'])} | "
                f"Absent: {int(row['Absent_Count'])} | "
                f"Unknown: {int(row['Unknown_Count'])}"
            ),
            (
                "Raw frequency",
                f"{int(row['Carrier_Count'])} / "
                f"{int(row['Total_Genomes'])} x 100 = "
                f"{row['Raw_Frequency']:.2f}%"
            ),
            (
                "Callable frequency",
                f"{int(row['Carrier_Count'])} / "
                f"{int(row['Callable_Genomes'])} x 100 = "
                f"{row['Callable_Frequency']:.2f}%"
            )
        ]

    figures.append(
        render_flow_diagram(
            "Raw and Callable Frequency Calculation",
            "frequency_calculation_algorithm",
            steps=frequency_steps,
            note=(
                "Unknown observations are excluded "
                "from callable frequency denominators."
            )
        )
    )

    # 10. Mutation profile classification

    figures.append(
        render_flow_diagram(
            "Mutation Profile Classification",
            "mutation_profile_algorithm",
            steps=[
                (
                    "Mutation frequency records",
                    "Carrier counts for all variant groups"
                ),
                (
                    "Universal",
                    "Present in every query genome"
                ),
                (
                    "Common",
                    "Present in every variant group, "
                    "but not every query genome"
                ),
                (
                    "Shared",
                    "Present in multiple variant groups, "
                    "but not all groups"
                ),
                (
                    "Variant-specific",
                    "Observed in exactly one variant group"
                ),
                (
                    "Unobserved",
                    "No carriers in any variant group"
                )
            ],
            note=(
                "Classification rules are evaluated in order. "
                "Unknown observations do not prove absence."
            )
        )
    )

    # 11. Characteristic mutation classification

    figures.append(
        render_flow_diagram(
            "Characteristic Mutation Decision Rules",
            "characteristic_mutation_algorithm",
            steps=[
                (
                    "Mutation frequency profile",
                    "Evaluate all configured variant groups"
                ),
                (
                    "Candidate variant",
                    "Mutation observed in one variant group"
                ),
                (
                    "Frequency requirement",
                    f"Callable frequency >= "
                    f"{CHARACTERISTIC_FREQUENCY_THRESHOLD}%"
                ),
                (
                    "Callability requirement",
                    f"Minimum callable ratio >= "
                    f"{MIN_CHARACTERISTIC_CALLABLE_RATIO}"
                ),
                (
                    "Other variant groups",
                    "No observed carriers in other groups"
                ),
                (
                    "Characteristic candidate",
                    "Accept only if all requirements pass"
                )
            ],
            note=(
                "Failure of any requirement rejects "
                "the characteristic candidate. "
                "Results are dataset-specific."
            )
        )
    )

    # 12. Jaccard calculation

    pairwise = comparisons["nucleotide"]["pairwise"]

    valid_pairs = pairwise.dropna(
        subset=["Jaccard_Similarity"]
    )

    if valid_pairs.empty:

        jaccard_steps = [
            (
                "Variant mutation sets",
                "A and B"
            ),
            (
                "Comparable mutation universe",
                "Exclude uncertain absence observations"
            ),
            (
                "Intersection and union",
                "Count shared and combined mutations"
            ),
            (
                "Jaccard similarity",
                "Intersection size / union size"
            ),
            (
                "Jaccard distance",
                "1 - Jaccard similarity"
            )
        ]

    else:

        pair = valid_pairs.iloc[0]

        jaccard_steps = [
            (
                "Variant mutation sets",
                f"{pair['Variant_A'].title()} and "
                f"{pair['Variant_B'].title()}"
            ),
            (
                "Comparable mutation universe",
                f"{int(pair['Excluded_Unknown_Mutations'])} "
                "uncertain mutations excluded"
            ),
            (
                "Intersection",
                f"{int(pair['Shared_Mutations'])} "
                "shared mutations"
            ),
            (
                "Union",
                f"{int(pair['Union_Mutations'])} "
                "combined mutations"
            ),
            (
                "Jaccard similarity",
                f"{int(pair['Shared_Mutations'])} / "
                f"{int(pair['Union_Mutations'])} = "
                f"{pair['Jaccard_Similarity']:.4f}"
            ),
            (
                "Jaccard distance",
                f"1 - {pair['Jaccard_Similarity']:.4f} = "
                f"{pair['Jaccard_Distance']:.4f}"
            )
        ]

    figures.append(
        render_flow_diagram(
            "Jaccard Similarity and Distance Calculation",
            "jaccard_calculation_algorithm",
            steps=jaccard_steps,
            note=(
                "Mutation profile similarity is not "
                "equivalent to evolutionary distance."
            )
        )
    )

    # 13. Mutation density

    regions = global_records(
        load_table(
            MUTATION_STATISTICS_DIR,
            "region_statistics.csv"
        )
    )

    rbd = regions.loc[
        regions["Region"] == "Spike_RBD"
    ]

    density_steps = [
        (
            "Mutation events",
            "M = number of observed mutation events"
        ),
        (
            "Region length",
            "L = reference region length in base pairs"
        ),
        (
            "Genome count",
            "N = number of query genomes"
        ),
        (
            "Normalize mutation density",
            "Density = M / ((L / 1000) x N)"
        )
    ]

    if not rbd.empty:

        row = rbd.iloc[0]

        density_steps.append(
            (
                "Spike RBD result",
                f"{int(row['Mutation_Events'])} / "
                f"(({int(row['Region_Length'])} / 1000) x "
                f"{int(row['Genome_Count'])}) = "
                f"{row['Mutations_Per_Kb_Per_Genome']:.4f}"
            )
        )

    figures.append(
        render_flow_diagram(
            "Normalized Mutation Density Calculation",
            "mutation_density_algorithm",
            steps=density_steps,
            note=(
                "Density uses reference region length, "
                "not genome-specific callable coverage."
            )
        )
    )

    # 14. Atomic export

    figures.append(
        render_flow_diagram(
            "Atomic File Export Workflow",
            "atomic_export_algorithm",
            steps=[
                (
                    "Analysis records",
                    "Validated mutation analysis results"
                ),
                (
                    "Create temporary file",
                    "Temporary file in destination directory"
                ),
                (
                    "Write content",
                    "CSV or JSON serialization"
                ),
                (
                    "Flush and synchronize",
                    "flush() and os.fsync()"
                ),
                (
                    "Atomic replacement",
                    "os.replace(temporary_path, output_path)"
                ),
                (
                    "Verify exported files",
                    "File existence, size, SHA-256, "
                    "CSV record count and JSON parsing"
                ),
                (
                    "Export manifest",
                    "Record successfully verified output files"
                )
            ],
            note=(
                "Atomicity applies to individual files, "
                "not the complete export directory."
            )
        )
    )

    # 15. Mutation pipeline

    figures.append(
        render_flow_diagram(
            "SARS-CoV-2 Mutation Analysis Pipeline",
            "mutation_analysis_pipeline",
            steps=[
                (
                    "Input data",
                    "aligned_genomes.fasta | "
                    "combined_metadata.csv | reference.gb"
                ),
                (
                    "Loader",
                    "loader.py -> sequences, reference, "
                    "query genomes and metadata"
                ),
                (
                    "Validator",
                    "validator.py -> validated alignment "
                    "and metadata"
                ),
                (
                    "Coordinate Mapper",
                    "coordinate_mapper.py -> "
                    "alignment/reference coordinate maps"
                ),
                (
                    "Mutation Detector",
                    "mutation_detector.py -> "
                    "substitutions, insertions and deletions"
                ),
                (
                    "Region Annotator",
                    "region_annotator.py -> "
                    "genomic region annotations"
                ),
                (
                    "Amino Acid Analyzer",
                    "amino_acid_analyzer.py -> "
                    "CDS models and protein effects"
                ),
                (
                    "Frequency Analyzer",
                    "frequency_analyzer.py -> "
                    "raw and callable frequencies"
                ),
                (
                    "Variant Comparator",
                    "variant_comparator.py -> "
                    "profiles and pairwise comparisons"
                ),
                (
                    "Statistics",
                    "statistics.py -> "
                    "descriptive and regional statistics"
                ),
                (
                    "Exporter",
                    "exporter.py -> "
                    "CSV tables, JSON summary and manifest"
                ),
                (
                    "Visualizer",
                    "visualizer.py -> "
                    "PNG figures, tables and diagrams"
                ),
                (
                    "Reporter (planned)",
                    "reporter.py -> "
                    "readable mutation analysis reports"
                ),
                (
                    "Final results",
                    "results/tables/mutation | "
                    "results/figures/mutation | planned reports"
                )
            ],
            note=(
                "Planned orchestration: pipeline.py. "
                "Independent verification: test_mutation.py."
            )
        )
    )

    return figures


# ============================================================
# FIGURE VALIDATION AND MANIFEST
# ============================================================

def calculate_figure_hash(path):
    """Calculate the SHA-256 checksum of a figure."""

    digest = hashlib.sha256()

    with open(path, "rb") as file:

        for chunk in iter(
            lambda: file.read(65536),
            b""
        ):

            digest.update(chunk)

    return digest.hexdigest()


def validate_figure(path):
    """Validate a generated PNG and collect its metadata."""

    path = Path(path)

    if not path.is_file():

        raise FileNotFoundError(
            f"Figure not found: {path}"
        )

    file_size = path.stat().st_size

    if file_size <= 0:

        raise ValueError(
            f"Empty figure file: {path}"
        )

    if path.suffix.lower() != ".png":

        raise ValueError(
            f"Unexpected figure extension: {path}"
        )

    # Verify the internal image structure.

    with Image.open(path) as image:

        if image.format != "PNG":

            raise ValueError(
                f"Invalid PNG format: {path}"
            )

        image.verify()

    # Reopen the image after verify() and decode pixels.

    with Image.open(path) as image:

        image.load()

        width, height = image.size

        dpi = image.info.get("dpi")

        image_mode = image.mode

    if width <= 0 or height <= 0:

        raise ValueError(
            f"Invalid image dimensions: {path}"
        )

    if dpi is None or len(dpi) != 2:

        raise ValueError(
            f"Missing DPI information: {path}"
        )

    dpi_x, dpi_y = dpi

    if (
        abs(dpi_x - MUTATION_FIGURE_DPI)
        > MUTATION_FIGURE_DPI_TOLERANCE
        or
        abs(dpi_y - MUTATION_FIGURE_DPI)
        > MUTATION_FIGURE_DPI_TOLERANCE
    ):

        raise ValueError(
            f"Unexpected figure DPI: {path} "
            f"({dpi_x}, {dpi_y})"
        )

    return {
        "File_Name": path.name,

        "Relative_Path": path.resolve().relative_to(
            BASE_DIR.resolve()
        ).as_posix(),

        "Category": path.parent.name,

        "Format": "PNG",

        "Width_Pixels": width,

        "Height_Pixels": height,

        "DPI_X": round(dpi_x, 4),

        "DPI_Y": round(dpi_y, 4),

        "Image_Mode": image_mode,

        "File_Size_Bytes": file_size,

        "SHA256": calculate_figure_hash(path),

        "Validation_Status": "passed"
    }


def validate_generated_figures(figures):
    """Validate all generated figures."""

    if not figures:

        raise ValueError(
            "No generated figures to validate."
        )

    records = []

    seen_paths = set()

    for path in figures:

        resolved_path = Path(path).resolve()

        if resolved_path in seen_paths:

            raise ValueError(
                f"Duplicate figure path: {path}"
            )

        seen_paths.add(resolved_path)

        records.append(
            validate_figure(path)
        )

    return records


def write_figure_manifest(manifest):
    """Write the figure manifest using atomic replacement."""

    path = MUTATION_FIGURE_MANIFEST

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            suffix=".tmp",
            delete=False
        ) as file:

            temporary_path = Path(file.name)

            json.dump(
                manifest,
                file,
                indent=4,
                ensure_ascii=False,
                allow_nan=False
            )

            file.write("\n")

            file.flush()

            os.fsync(file.fileno())

        os.replace(
            temporary_path,
            path
        )

    finally:

        if (
            temporary_path is not None
            and temporary_path.exists()
        ):

            temporary_path.unlink()

    with open(
        path,
        "r",
        encoding="utf-8"
    ) as file:

        saved_manifest = json.load(file)

    if saved_manifest != manifest:

        raise ValueError(
            "Figure manifest verification failed."
        )

    return path


def create_figure_manifest(figures):
    """Validate figures and export their inventory."""

    records = validate_generated_figures(
        figures
    )

    category_counts = Counter(
        record["Category"]
        for record in records
    )

    total_size = sum(
        record["File_Size_Bytes"]
        for record in records
    )

    manifest = {
        "Analysis": "SARS-CoV-2 Mutation Visualization",

        "Generated_At_UTC": datetime.now(
            timezone.utc
        ).isoformat(),

        "Status": "success",

        "Figure_Format": "PNG",

        "Expected_DPI": MUTATION_FIGURE_DPI,

        "Total_Figures": len(records),

        "Total_Categories": len(category_counts),

        "Total_File_Size_Bytes": total_size,

        "Category_Counts": dict(
            sorted(category_counts.items())
        ),

        "Validation": {
            "File_Existence": "passed",
            "File_Size": "passed",
            "PNG_Format": "passed",
            "Image_Integrity": "passed",
            "Image_Decoding": "passed",
            "Image_Dimensions": "passed",
            "DPI": "passed",
            "Duplicate_Paths": "passed",
            "SHA256_Calculation": "passed"
        },

        "Figures": records
    }

    write_figure_manifest(manifest)

    return manifest




# ============================================================
# INITIAL VISUALIZATION WORKFLOW
# ============================================================

def generate_mutation_figures():
    """Generate mutation analysis figures."""

    configure_plot_style()
    
    # Remove the previous success manifest before regeneration.

    MUTATION_FIGURE_MANIFEST.unlink(
        missing_ok=True
    )

    mapping = load_table(
        MUTATION_TABLES_DIR,
        "coordinate_mapping.csv"
    )

    events = load_table(
        MUTATION_TABLES_DIR,
        "mutation_events.csv"
    )

    genome_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "genome_statistics.csv"
    )

    variant_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "variant_statistics.csv"
    )

    mutation_types = load_table(
        MUTATION_STATISTICS_DIR,
        "mutation_type_statistics.csv"
    )

    region_stats = load_table(
        MUTATION_STATISTICS_DIR,
        "region_statistics.csv"
    )

    spectrum = load_table(
        MUTATION_STATISTICS_DIR,
        "substitution_spectrum.csv"
    )

    titv = load_table(
        MUTATION_STATISTICS_DIR,
        "titv_statistics.csv"
    )

    figures = [
        plot_reference_gaps(mapping),
        plot_coordinate_offset(mapping),
        plot_mutation_type_distribution(mutation_types),
        plot_affected_bases(mutation_types),
        plot_genome_mutations(genome_stats),
        plot_variant_mutation_types(variant_stats),
        plot_genomic_map(events, region_stats),
        plot_region_distribution(region_stats),
        plot_region_density(region_stats),
        plot_mutation_boxplot(genome_stats),
        plot_mean_mutation_burden(variant_stats),
        plot_substitution_spectrum(spectrum),
        plot_substitution_matrix(spectrum),
        plot_global_titv(titv),
        plot_variant_titv(titv),
        plot_titv_ratio(titv)
    ]


    # --------------------------------------------------------
    # Amino acid and frequency visualizations
    # --------------------------------------------------------

    effects = load_table(
        MUTATION_TABLES_DIR,
        "amino_acid_effects.csv"
    )

    nucleotide_frequencies = load_table(
        MUTATION_TABLES_DIR,
        "nucleotide_frequencies.csv"
    )

    amino_acid_frequencies = load_table(
        MUTATION_TABLES_DIR,
        "amino_acid_frequencies.csv"
    )

    spike_profiles = load_table(
        MUTATION_COMPARISON_DIR,
        "spike_amino_acid_profiles.csv"
    )

    figures.extend([
        plot_amino_acid_effects(effects),

        plot_protein_distribution(effects),

        plot_variant_amino_acid_effects(effects),

        plot_amino_acid_deduplication(effects),

        plot_spike_lollipop(amino_acid_frequencies),

        plot_spike_characteristic_mutations(spike_profiles),

        plot_top_mutation_frequencies(
            nucleotide_frequencies,
            "nucleotide"
        ),

        plot_top_mutation_frequencies(
            amino_acid_frequencies,
            "amino_acid"
        ),

        plot_frequency_heatmap(
            nucleotide_frequencies,
            "nucleotide"
        ),

        plot_frequency_heatmap(
            amino_acid_frequencies,
            "amino_acid"
        ),

        plot_raw_vs_callable_frequency(
            nucleotide_frequencies,
            "nucleotide"
        ),

        plot_raw_vs_callable_frequency(
            amino_acid_frequencies,
            "amino_acid"
        ),

        plot_callability_distribution(
            nucleotide_frequencies,
            amino_acid_frequencies
        )
    ])


    # --------------------------------------------------------
    # Variant comparison visualizations
    # --------------------------------------------------------

    comparisons = load_comparison_tables()

    figures.extend([
        plot_mutation_profile_distribution(
            comparisons
        ),

        plot_profile_percentages(
            comparisons
        ),

        plot_characteristic_mutations(
            comparisons
        ),

        plot_spike_rbd_comparison(
            comparisons
        )
    ])

    for scope in COMPARISON_SCOPES:

        result = comparisons[scope]

        figures.append(
            plot_variant_specific_mutations(
                result["variant_summary"],
                scope
            )
        )

        figures.append(
            plot_mutation_upset(
                result["profiles"],
                scope
            )
        )

        figures.append(
            plot_jaccard_heatmap(
                result["pairwise"],
                scope,
                "similarity"
            )
        )

        figures.append(
            plot_jaccard_heatmap(
                result["pairwise"],
                scope,
                "distance"
            )
        )

        figures.append(
            plot_pairwise_shared_mutations(
                result["pairwise"],
                scope
            )
        )

    figures.append(
        plot_mean_jaccard_similarity(
            comparisons
        )
    )


    # --------------------------------------------------------
    # Visual tables
    # --------------------------------------------------------

    figures.extend(
        generate_visual_tables(
            nucleotide_frequencies,
            amino_acid_frequencies,
            comparisons
        )
    )

    # --------------------------------------------------------
    # Algorithm diagrams
    # --------------------------------------------------------

    figures.extend(
        generate_algorithm_diagrams(
            amino_acid_frequencies,
            comparisons
        )
    )

    # --------------------------------------------------------
    # Figure validation and manifest
    # --------------------------------------------------------

    manifest = create_figure_manifest(
        figures
    )

    return {
        "figures": figures,
        "manifest": manifest,
        "total_figures": len(figures),
        "validation_passed": True
    }



def print_visualization_report(results):
    """Print the final mutation visualization report."""

    figures = results["figures"]

    manifest = results["manifest"]

    print("\nMUTATION VISUALIZATION REPORT")
    print("=" * 85)

    print(
        "Output directory:",
        MUTATION_FIGURES_DIR.relative_to(BASE_DIR)
    )

    print("\nGENERATED FIGURES")
    print("-" * 85)

    for index, path in enumerate(
        figures,
        start=1
    ):

        print(
            f"{index:02d}. "
            f"{path.relative_to(MUTATION_FIGURES_DIR)}"
        )

    print("\nCATEGORY SUMMARY")
    print("-" * 85)

    for category, count in (
        manifest["Category_Counts"].items()
    ):

        print(
            f"{category:<35}"
            f"{count:>5}"
        )

    print("\nVISUALIZATION SUMMARY")
    print("-" * 85)

    print(
        "Generated figures:",
        results["total_figures"]
    )

    print(
        "Figure categories:",
        manifest["Total_Categories"]
    )

    print(
        "Figure format:",
        manifest["Figure_Format"]
    )

    print(
        "Figure resolution:",
        f"{manifest['Expected_DPI']} DPI"
    )

    print(
        "Total file size:",
        f"{manifest['Total_File_Size_Bytes'] / 1024**2:.2f} MB"
    )

    print(
        "Manifest:",
        MUTATION_FIGURE_MANIFEST.relative_to(
            BASE_DIR
        )
    )

    print("\nFIGURE VALIDATION")
    print("-" * 85)

    for name, status in (
        manifest["Validation"].items()
    ):

        print(
            f"{name.replace('_', ' '):<40}"
            f"{status.upper()}"
        )

    print("=" * 85)

    print("Mutation visualization: SUCCESS")



if __name__ == "__main__":

    try:

        results = generate_mutation_figures()

        print_visualization_report(
            results
        )

    except (
        OSError,
        ValueError,
        KeyError
    ) as error:

        print(
            f"\nMutation visualization failed: {error}"
        )

        raise SystemExit(1)
