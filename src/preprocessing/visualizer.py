
"""Generate dynamically sized genomic descriptive statistics figures."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from src.config import (
    BASE_DIR,
    PREPROCESSING_FIGURES_DIR,
    VARIANT_ORDER,
    VARIANT_COLORS
)


def configure_plot_style():
    """Configure consistent scientific figure styling."""

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 13,
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white"
    })


def get_active_variants(genome_statistics):
    """Return configured groups present in the dataset."""

    available = set(genome_statistics["variant"])

    return [
        variant
        for variant in VARIANT_ORDER
        if variant in available
    ]


def save_figure(fig, filename):
    """Save a figure and return its output path."""

    PREPROCESSING_FIGURES_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    output_path = PREPROCESSING_FIGURES_DIR / filename

    fig.tight_layout()

    fig.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(
        f"  Saved: "
        f"{output_path.relative_to(BASE_DIR).as_posix()}"
    )

    return output_path


def plot_variant_distribution(
    genome_statistics,
    metric,
    title,
    ylabel,
    filename
):
    """Plot metric distributions for all available genomic groups."""

    variants = get_active_variants(
        genome_statistics
    )

    values = [
        genome_statistics.loc[
            genome_statistics["variant"] == variant,
            metric
        ].dropna().to_numpy()

        for variant in variants
    ]

    figure_width = max(
        9,
        len(variants) * 1.4
    )

    fig, ax = plt.subplots(
        figsize=(figure_width, 6)
    )

    positions = np.arange(
        1,
        len(variants) + 1
    )

    boxplot = ax.boxplot(
        values,
        positions=positions,
        patch_artist=True,
        widths=0.55,
        showfliers=False
    )

    for index, variant in enumerate(variants):

        color = VARIANT_COLORS[variant]

        boxplot["boxes"][index].set_facecolor(
            color
        )

        boxplot["boxes"][index].set_alpha(
            0.35
        )

        group_values = values[index]

        offsets = (
            np.linspace(
                -0.15,
                0.15,
                len(group_values)
            )
            if len(group_values) > 1
            else np.zeros(len(group_values))
        )

        ax.scatter(
            positions[index] + offsets,
            group_values,
            color=color,
            alpha=0.8,
            s=25,
            zorder=3
        )

    ax.set_xticks(positions)

    ax.set_xticklabels(
        [
            f"{variant.capitalize()}\n(n={len(group)})"
            for variant, group in zip(
                variants,
                values
            )
        ],
        rotation=30 if len(variants) > 7 else 0,
        ha="right" if len(variants) > 7 else "center"
    )

    ax.set_title(title)
    ax.set_xlabel("Genomic Group")
    ax.set_ylabel(ylabel)

    ax.grid(
        axis="y",
        alpha=0.2
    )

    return save_figure(fig, filename)


def plot_genome_length(genome_statistics):
    """Plot genome length distributions."""

    return plot_variant_distribution(
        genome_statistics,
        "length",
        "Genome Length Distribution",
        "Genome Length (bp)",
        "genome_length_distribution.png"
    )


def plot_gc_content(genome_statistics):
    """Plot GC content distributions."""

    return plot_variant_distribution(
        genome_statistics,
        "gc_content",
        "GC Content Distribution",
        "GC Content (%)",
        "gc_content_distribution.png"
    )


def plot_nucleotide_composition(genome_statistics):
    """Plot mean nucleotide composition by genomic group."""

    variants = get_active_variants(
        genome_statistics
    )

    nucleotide_columns = {
        "A": "a_percentage",
        "T": "t_percentage",
        "G": "g_percentage",
        "C": "c_percentage"
    }

    nucleotide_colors = {
        "A": "#2563EB",
        "T": "#DC2626",
        "G": "#16A34A",
        "C": "#D97706"
    }

    group_means = (
        genome_statistics
        .groupby("variant")[
            list(nucleotide_columns.values())
        ]
        .mean()
        .reindex(variants)
    )

    fig, ax = plt.subplots(
        figsize=(
            max(9, len(variants) * 1.4),
            6
        )
    )

    positions = np.arange(len(variants))

    bottom = np.zeros(len(variants))

    for nucleotide, column in nucleotide_columns.items():

        values = group_means[column].to_numpy()

        ax.bar(
            positions,
            values,
            bottom=bottom,
            label=nucleotide,
            color=nucleotide_colors[nucleotide],
            width=0.65
        )

        bottom += values

    ax.set_xticks(positions)

    ax.set_xticklabels(
        [variant.capitalize() for variant in variants],
        rotation=30 if len(variants) > 7 else 0,
        ha="right" if len(variants) > 7 else "center"
    )

    ax.set_title("Mean Nucleotide Composition")
    ax.set_xlabel("Genomic Group")
    ax.set_ylabel("Nucleotide Percentage (%)")
    ax.set_ylim(0, 100)

    ax.legend(
        title="Nucleotide",
        loc="upper left",
        bbox_to_anchor=(1.02, 1)
    )

    return save_figure(
        fig,
        "nucleotide_composition.png"
    )


def plot_genome_metric(
    genome_statistics,
    metric,
    title,
    xlabel,
    filename
):
    """Plot an individual metric for each genomic sequence."""

    variants = get_active_variants(
        genome_statistics
    )

    order = {
        variant: index
        for index, variant in enumerate(variants)
    }

    data = genome_statistics.copy()

    data["_group_order"] = (
        data["variant"].map(order)
    )

    data = data.sort_values(
        ["_group_order", "sequence_id"]
    )

    figure_height = max(
        6,
        len(data) * 0.28
    )

    fig, ax = plt.subplots(
        figsize=(11, figure_height)
    )

    colors = [
        VARIANT_COLORS[variant]
        for variant in data["variant"]
    ]

    positions = np.arange(len(data))

    ax.barh(
        positions,
        data[metric],
        color=colors,
        alpha=0.85
    )

    ax.set_yticks(positions)

    ax.set_yticklabels(
        data["sequence_id"],
        fontsize=8
    )

    ax.invert_yaxis()

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Genome")

    ax.grid(
        axis="x",
        alpha=0.2
    )

    return save_figure(fig, filename)


def plot_n_content(genome_statistics):
    """Plot N percentages for individual genomes."""

    return plot_genome_metric(
        genome_statistics,
        "n_percentage",
        "N Nucleotide Distribution",
        "N Percentage (%)",
        "n_content_distribution.png"
    )


def plot_ambiguous_content(genome_statistics):
    """Plot ambiguous nucleotide percentages."""

    return plot_genome_metric(
        genome_statistics,
        "ambiguous_percentage",
        "Ambiguous Nucleotide Distribution",
        "Ambiguous Nucleotide Percentage (%)",
        "ambiguous_nucleotide_distribution.png"
    )


def generate_statistics_figures(genome_statistics):
    """Generate all descriptive statistics figures."""

    configure_plot_style()

    return [
        plot_genome_length(genome_statistics),
        plot_gc_content(genome_statistics),
        plot_nucleotide_composition(genome_statistics),
        plot_n_content(genome_statistics),
        plot_ambiguous_content(genome_statistics)
    ]
