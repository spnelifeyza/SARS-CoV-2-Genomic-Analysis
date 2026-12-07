
"""Generate publication-ready figures for genomic descriptive statistics."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from src.config import (
    BASE_DIR,
    FIGURES_DIR,
    VARIANTS
)


VARIANT_ORDER = ["reference", *VARIANTS]

VARIANT_COLORS = {
    "reference": "#64748B",
    "alpha": "#2563EB",
    "beta": "#16A34A",
    "gamma": "#D97706",
    "delta": "#DC2626",
    "omicron": "#9333EA"
}

NUCLEOTIDE_COLORS = {
    "A": "#16A34A",
    "T": "#DC2626",
    "G": "#D97706",
    "C": "#2563EB"
}


def configure_plot_style():
    """Configure consistent figure appearance."""

    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.size": 11,
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "savefig.facecolor": "white"
    })


def save_figure(fig, filename):
    """Save a figure and release its resources."""

    output_path = FIGURES_DIR / filename

    fig.tight_layout()

    fig.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight"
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
    """Generate a box plot with individual genome observations."""

    fig, ax = plt.subplots(figsize=(10, 6))

    groups = [
        genome_statistics[
            genome_statistics["variant"] == variant
        ][metric].to_numpy()
        for variant in VARIANT_ORDER
    ]

    positions = np.arange(1, len(VARIANT_ORDER) + 1)

    boxplot = ax.boxplot(
        groups,
        positions=positions,
        patch_artist=True,
        widths=0.5,
        showfliers=False,
        medianprops={
            "color": "#1F2937",
            "linewidth": 1.5
        }
    )

    for patch, variant in zip(
        boxplot["boxes"],
        VARIANT_ORDER
    ):

        patch.set_facecolor(VARIANT_COLORS[variant])
        patch.set_alpha(0.35)

    for position, variant, values in zip(
        positions,
        VARIANT_ORDER,
        groups
    ):

        offsets = (
            np.linspace(-0.12, 0.12, len(values))
            if len(values) > 1
            else np.zeros(len(values))
        )

        ax.scatter(
            position + offsets,
            values,
            color=VARIANT_COLORS[variant],
            edgecolor="white",
            linewidth=0.7,
            s=45,
            zorder=3
        )

    ax.set_xticks(positions)

    ax.set_xticklabels([
        variant.capitalize()
        for variant in VARIANT_ORDER
    ])

    ax.set_title(title)
    ax.set_xlabel("Genomic Group")
    ax.set_ylabel(ylabel)

    ax.grid(
        axis="y",
        linestyle="--",
        alpha=0.3
    )

    return save_figure(fig, filename)


def plot_genome_length(genome_statistics):
    """Plot genome length distributions."""

    return plot_variant_distribution(
        genome_statistics,
        "length",
        "Genome Length Distribution by Variant",
        "Genome Length (bp)",
        "genome_length_distribution.png"
    )


def plot_gc_content(genome_statistics):
    """Plot GC content distributions."""

    return plot_variant_distribution(
        genome_statistics,
        "gc_content",
        "GC Content Distribution by Variant",
        "GC Content (%)",
        "gc_content_distribution.png"
    )


def plot_nucleotide_composition(genome_statistics):
    """Plot mean nucleotide composition for each genomic group."""

    columns = [
        "a_percentage",
        "t_percentage",
        "g_percentage",
        "c_percentage"
    ]

    composition = (
        genome_statistics
        .groupby("variant")[columns]
        .mean()
        .reindex(VARIANT_ORDER)
    )

    fig, ax = plt.subplots(figsize=(10, 6))

    positions = np.arange(len(VARIANT_ORDER))

    bottom = np.zeros(len(VARIANT_ORDER))

    for nucleotide in ["A", "T", "G", "C"]:

        values = composition[
            f"{nucleotide.lower()}_percentage"
        ].to_numpy()

        ax.bar(
            positions,
            values,
            bottom=bottom,
            color=NUCLEOTIDE_COLORS[nucleotide],
            label=nucleotide,
            width=0.65
        )

        for position, value, base in zip(
            positions,
            values,
            bottom
        ):

            ax.text(
                position,
                base + value / 2,
                f"{value:.1f}%",
                ha="center",
                va="center",
                color="white",
                fontsize=9
            )

        bottom += values

    ax.set_xticks(positions)

    ax.set_xticklabels([
        variant.capitalize()
        for variant in VARIANT_ORDER
    ])

    ax.set_title("Mean Nucleotide Composition by Variant")
    ax.set_xlabel("Genomic Group")
    ax.set_ylabel("Nucleotide Composition (%)")
    ax.set_ylim(0, 100)

    ax.legend(
        title="Nucleotide",
        bbox_to_anchor=(1.02, 1),
        loc="upper left"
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
    """Generate a horizontal bar chart for individual genomes."""

    data = genome_statistics.copy()

    colors = [
        VARIANT_COLORS[variant]
        for variant in data["variant"]
    ]

    fig, ax = plt.subplots(figsize=(11, 10))

    ax.barh(
        data["sequence_id"],
        data[metric],
        color=colors,
        height=0.65
    )

    ax.invert_yaxis()

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Genome Identifier")

    ax.grid(
        axis="x",
        linestyle="--",
        alpha=0.3
    )

    return save_figure(fig, filename)


def plot_n_content(genome_statistics):
    """Plot unknown nucleotide percentages for all genomes."""

    return plot_genome_metric(
        genome_statistics,
        "n_percentage",
        "Unknown Nucleotide Content Across Genomes",
        "N Content (%)",
        "n_content_distribution.png"
    )


def plot_ambiguous_content(genome_statistics):
    """Plot ambiguous nucleotide percentages for all genomes."""

    return plot_genome_metric(
        genome_statistics,
        "ambiguous_percentage",
        "Ambiguous Nucleotide Content Across Genomes",
        "Ambiguous Nucleotides (%)",
        "ambiguous_nucleotide_distribution.png"
    )


def generate_statistics_figures(genome_statistics):
    """Generate all descriptive statistics figures."""

    FIGURES_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    configure_plot_style()

    generated_files = [
        plot_genome_length(genome_statistics),
        plot_gc_content(genome_statistics),
        plot_nucleotide_composition(genome_statistics),
        plot_n_content(genome_statistics),
        plot_ambiguous_content(genome_statistics)
    ]

    return generated_files
