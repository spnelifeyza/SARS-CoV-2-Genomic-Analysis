
"""Generate visualizations for genomic alignment analyses."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import seaborn as sns

from matplotlib.ticker import MaxNLocator

from src.config import (
    ALIGNMENT_TABLES_DIR,
    ALIGNMENT_FIGURES_DIR,
    VARIANTS,
    VARIANT_COLORS
)

DPI = 300


def configure_plot_style():
    """Configure consistent visualization settings."""

    sns.set_theme(
        style="whitegrid",
        context="notebook"
    )

    plt.rcParams.update({
        "figure.figsize": (10, 6),
        "axes.titlesize": 14,
        "axes.labelsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 10,
        "savefig.dpi": DPI
    })


def load_visualization_data():
    """Load previously exported alignment results."""

    required_files = {
        "sequence_statistics": "alignment_statistics.csv",
        "variant_statistics": "variant_alignment_statistics.csv",
        "dot_plot_results": "dot_plot_results.csv",
        "dot_plot_coordinates": "dot_plot_coordinates.csv"
    }

    data = {}

    for key, filename in required_files.items():

        path = ALIGNMENT_TABLES_DIR / filename

        if not path.is_file():
            raise FileNotFoundError(
                f"Required file not found: {path}"
            )

        data[key] = pd.read_csv(
            path,
            encoding="utf-8-sig"
        )

    return data


def validate_visualization_data(data):
    """Validate consistency of visualization inputs."""

    sequences = data["sequence_statistics"]
    variants = data["variant_statistics"]
    dot_results = data["dot_plot_results"]
    coordinates = data["dot_plot_coordinates"]

    if sequences.empty or variants.empty:
        raise ValueError(
            "Alignment statistics are empty."
        )

    if sequences["Sequence_ID"].duplicated().any():
        raise ValueError(
            "Duplicate sequence identifiers."
        )

    if dot_results["sequence_id"].duplicated().any():
        raise ValueError(
            "Duplicate dot plot sequence identifiers."
        )

    if variants["Variant"].duplicated().any():
        raise ValueError(
            "Duplicate variant identifiers."
        )

    if set(sequences["Sequence_ID"]) != set(
        dot_results["sequence_id"]
    ):
        raise ValueError(
            "Dot plot sequence IDs do not match."
        )

    if not set(coordinates["Sequence_ID"]).issubset(
        set(sequences["Sequence_ID"])
    ):
        raise ValueError(
            "Unknown dot plot coordinate identifiers."
        )

    if variants["Genome_Count"].sum() != len(sequences):
        raise ValueError(
            "Variant genome count mismatch."
        )

    if set(variants["Variant"]) != set(
        sequences["Variant"]
    ):
        raise ValueError(
            "Variant group mismatch."
        )

    expected_counts = dot_results.set_index(
        "sequence_id"
    )["total_matches"]

    actual_counts = coordinates.groupby(
        "Sequence_ID"
    ).size()

    actual_counts = actual_counts.reindex(
        expected_counts.index,
        fill_value=0
    )

    if not (
        expected_counts == actual_counts
    ).all():
        raise ValueError(
            "Dot plot coordinate count mismatch."
        )

    return True


def save_figure(fig, output_path):
    """Save and validate a generated PNG figure."""

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    try:

        fig.tight_layout()

        fig.savefig(
            output_path,
            dpi=DPI,
            bbox_inches="tight",
            facecolor="white"
        )

    finally:

        plt.close(fig)

    if not output_path.is_file():
        raise ValueError(
            f"Figure was not created: {output_path.name}"
        )

    if output_path.stat().st_size == 0:
        raise ValueError(
            f"Empty figure: {output_path.name}"
        )

    # Verify that the PNG can be decoded
    image = plt.imread(output_path)

    if image.size == 0:
        raise ValueError(
            f"Invalid image: {output_path.name}"
        )

    return {
        "file_name": output_path.name,
        "file_path": output_path,
        "size_bytes": output_path.stat().st_size,
        "passed": True
    }


def order_variants(dataframe):
    """Sort variant statistics using the configured order."""

    dataframe = dataframe.copy()

    dataframe["Variant"] = pd.Categorical(
        dataframe["Variant"],
        categories=VARIANTS,
        ordered=True
    )

    return dataframe.sort_values("Variant")


def get_variant_colors(variants):
    """Return configured colors for variant groups."""

    return [
        VARIANT_COLORS.get(
            str(variant).lower(),
            "#808080"
        )
        for variant in variants
    ]


def add_bar_labels(ax, bars, decimals=2, suffix=""):
    """Display numeric values above bars."""

    ax.bar_label(
        bars,
        labels=[
            f"{bar.get_height():.{decimals}f}{suffix}"
            if np.isfinite(bar.get_height())
            else "N/A"
            for bar in bars
        ],
        padding=3,
        fontsize=9
    )


def plot_alignment_scores(variant_statistics):
    """Compare mean global and local alignment scores."""

    data = order_variants(variant_statistics)

    x = np.arange(len(data))
    width = 0.35

    fig, ax = plt.subplots()

    nw_bars = ax.bar(
        x - width / 2,
        data["NW_Mean_Score"],
        width,
        label="Needleman-Wunsch",
        color="#2563EB"
    )

    sw_bars = ax.bar(
        x + width / 2,
        data["SW_Mean_Score"],
        width,
        label="Smith-Waterman",
        color="#F59E0B"
    )

    add_bar_labels(ax, nw_bars, decimals=1)
    add_bar_labels(ax, sw_bars, decimals=1)

    ax.set_xticks(x)
    ax.set_xticklabels(
        data["Variant"].astype(str).str.title()
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mean Alignment Score")

    ax.set_title(
        "Global and Local Alignment Score Comparison"
    )

    ax.legend()

    ax.margins(y=0.15)

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "alignment_scores.png"
    )


def plot_sequence_identity(variant_statistics):
    """Compare mean sequence identity across variants."""

    data = order_variants(variant_statistics)

    x = np.arange(len(data))
    width = 0.35

    fig, ax = plt.subplots()

    nw_bars = ax.bar(
        x - width / 2,
        data["NW_Mean_Identity"],
        width,
        label="Global Identity",
        color="#2563EB"
    )

    sw_bars = ax.bar(
        x + width / 2,
        data["SW_Mean_Identity"],
        width,
        label="Local Identity",
        color="#F59E0B"
    )

    add_bar_labels(ax, nw_bars, suffix="%")
    add_bar_labels(ax, sw_bars, suffix="%")

    ax.set_xticks(x)
    ax.set_xticklabels(
        data["Variant"].astype(str).str.title()
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mean Sequence Identity (%)")
    ax.set_title("Sequence Identity by Variant")

    ax.set_ylim(0, 112)
    ax.legend()

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "sequence_identity.png"
    )


def plot_dot_plot_match_rates(variant_statistics):
    """Visualize mean diagonal k-mer match rates."""

    data = order_variants(variant_statistics)

    fig, ax = plt.subplots()

    bars = ax.bar(
        data["Variant"].astype(str).str.title(),
        data["DP_Mean_Rate"],
        color=get_variant_colors(data["Variant"])
    )

    add_bar_labels(ax, bars, suffix="%")

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mean Diagonal Match Rate (%)")
    ax.set_title("Dot Plot Match Rate by Variant")
    ax.set_ylim(0, 110)

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "dot_plot_match_rates.png"
    )


def plot_alignment_heatmap(sequence_statistics):
    """Visualize reference-based similarity for every genome."""

    data = sequence_statistics.set_index(
        "Sequence_ID"
    )[
        [
            "NW_Identity",
            "SW_Identity",
            "DP_Diagonal_Rate"
        ]
    ]

    data.columns = [
        "Global Identity (%)",
        "Local Identity (%)",
        "Dot Plot Rate (%)"
    ]

    figure_height = max(
        7,
        len(data) * 0.32
    )

    fig, ax = plt.subplots(
        figsize=(10, figure_height)
    )

    sns.heatmap(
        data,
        annot=True,
        fmt=".2f",
        cmap="YlGnBu",
        vmin=0,
        vmax=100,
        linewidths=0.5,
        cbar_kws={"label": "Percentage (%)"},
        ax=ax
    )

    ax.set_title(
        "Reference-Based Alignment Similarity Heatmap"
    )

    ax.set_xlabel("Alignment Metric")
    ax.set_ylabel("Genome")

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "alignment_similarity_heatmap.png"
    )


def plot_mismatch_distribution(sequence_statistics):
    """Visualize global mismatch distributions by variant."""

    fig, ax = plt.subplots()

    sns.boxplot(
        data=sequence_statistics,
        x="Variant",
        y="NW_Mismatches",
        hue="Variant",
        order=VARIANTS,
        hue_order=VARIANTS,
        palette=get_variant_colors(VARIANTS),
        legend=False,
        ax=ax
    )

    sns.stripplot(
        data=sequence_statistics,
        x="Variant",
        y="NW_Mismatches",
        order=VARIANTS,
        color="black",
        size=5,
        jitter=False,
        alpha=0.65,
        ax=ax
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mismatch Count")

    ax.set_title(
        "Global Alignment Mismatch Distribution"
    )

    ax.yaxis.set_major_locator(
        MaxNLocator(integer=True)
    )

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "mismatch_distribution.png"
    )


def plot_local_alignment_coverage(variant_statistics):
    """Compare reference and query coverage."""

    data = order_variants(variant_statistics)

    x = np.arange(len(data))
    width = 0.35

    fig, ax = plt.subplots()

    reference_bars = ax.bar(
        x - width / 2,
        data["SW_Mean_Reference_Coverage"],
        width,
        label="Reference Coverage",
        color="#2563EB"
    )

    query_bars = ax.bar(
        x + width / 2,
        data["SW_Mean_Query_Coverage"],
        width,
        label="Query Coverage",
        color="#16A34A"
    )

    add_bar_labels(
        ax,
        reference_bars,
        decimals=1,
        suffix="%"
    )

    add_bar_labels(
        ax,
        query_bars,
        decimals=1,
        suffix="%"
    )

    ax.set_xticks(x)

    ax.set_xticklabels(
        data["Variant"].astype(str).str.title()
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mean Coverage (%)")
    ax.set_title("Local Alignment Coverage")
    ax.set_ylim(0, 112)
    ax.legend()

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "local_alignment_coverage.png"
    )


def plot_execution_times(variant_statistics):
    """Compare mean algorithm execution times."""

    data = order_variants(variant_statistics)

    x = np.arange(len(data))
    width = 0.25

    fig, ax = plt.subplots()

    ax.bar(
        x - width,
        data["NW_Mean_Time"],
        width,
        label="Needleman-Wunsch",
        color="#2563EB"
    )

    ax.bar(
        x,
        data["SW_Mean_Time"],
        width,
        label="Smith-Waterman",
        color="#F59E0B"
    )

    ax.bar(
        x + width,
        data["DP_Mean_Time"],
        width,
        label="Dot Plot",
        color="#16A34A"
    )

    ax.set_xticks(x)

    ax.set_xticklabels(
        data["Variant"].astype(str).str.title()
    )

    ax.set_xlabel("Variant")
    ax.set_ylabel("Mean Execution Time (seconds)")

    ax.set_title(
        "Algorithm Execution Time Comparison"
    )

    ax.legend()

    return save_figure(
        fig,
        ALIGNMENT_FIGURES_DIR / "execution_time_comparison.png"
    )


def draw_dot_plot(ax, coordinates, result):
    """Draw a single reference-query dot plot."""

    diagonal = coordinates[
        coordinates["Reference_Position"]
        == coordinates["Query_Position"]
    ]

    off_diagonal = coordinates[
        coordinates["Reference_Position"]
        != coordinates["Query_Position"]
    ]

    ax.scatter(
        diagonal["Reference_Position"],
        diagonal["Query_Position"],
        s=5,
        color="#2563EB",
        alpha=0.8,
        label="Diagonal matches"
    )

    ax.scatter(
        off_diagonal["Reference_Position"],
        off_diagonal["Query_Position"],
        s=8,
        color="#DC2626",
        alpha=0.8,
        label="Off-diagonal matches"
    )

    ax.set_xlim(
        0,
        result["sequence_a_length"] + 1
    )

    ax.set_ylim(
        0,
        result["sequence_b_length"] + 1
    )

    ax.set_aspect(
        "equal",
        adjustable="box"
    )

    ax.set_xlabel("Reference Position (bp)")
    ax.set_ylabel("Query Position (bp)")

    rate = result["diagonal_match_percentage"]

    rate_text = (
        f"{rate:.2f}%"
        if pd.notna(rate)
        else "N/A"
    )

    ax.set_title(
        f"{result['sequence_id']}\n"
        f"k={result['kmer_size']} | "
        f"Diagonal rate: {rate_text}",
        fontsize=10
    )


def plot_individual_dot_plots(
    dot_plot_results,
    dot_plot_coordinates
):
    """Generate a separate dot plot for each query genome."""

    exported_figures = []

    output_directory = (
        ALIGNMENT_FIGURES_DIR / "dot_plots"
    )

    for _, result in dot_plot_results.iterrows():

        sequence_id = result["sequence_id"]

        coordinates = dot_plot_coordinates[
            dot_plot_coordinates["Sequence_ID"]
            == sequence_id
        ]

        fig, ax = plt.subplots(
            figsize=(7, 7)
        )

        draw_dot_plot(
            ax,
            coordinates,
            result
        )

        ax.legend(
            loc="upper left",
            fontsize=8
        )

        output_path = (
            output_directory
            / f"{sequence_id}_dot_plot.png"
        )

        exported_figures.append(
            save_figure(fig, output_path)
        )

    return exported_figures


def plot_combined_dot_plots(
    dot_plot_results,
    dot_plot_coordinates
):
    """Generate a combined dot plot for each variant group."""

    exported_figures = []

    data = dot_plot_results.copy()

    data["Variant"] = (
        data["sequence_id"]
        .str.split("_", n=1)
        .str[0]
        .str.lower()
    )

    for variant in VARIANTS:

        group = data[
            data["Variant"] == variant.lower()
        ]

        if group.empty:
            continue

        genome_count = len(group)

        columns = min(3, genome_count)

        rows = int(
            np.ceil(genome_count / columns)
        )

        fig, axes = plt.subplots(
            rows,
            columns,
            figsize=(columns * 4.5, rows * 4.5),
            squeeze=False
        )

        axes = axes.flatten()

        for index, (_, result) in enumerate(
            group.iterrows()
        ):

            coordinates = dot_plot_coordinates[
                dot_plot_coordinates["Sequence_ID"]
                == result["sequence_id"]
            ]

            draw_dot_plot(
                axes[index],
                coordinates,
                result
            )

        for index in range(
            genome_count,
            len(axes)
        ):
            axes[index].set_visible(False)

        fig.suptitle(
            f"{variant.title()} Variant - "
            f"Reference-Based Dot Plots",
            fontsize=15
        )

        output_path = (
            ALIGNMENT_FIGURES_DIR
            / "dot_plots"
            / f"{variant}_combined_dot_plots.png"
        )

        exported_figures.append(
            save_figure(fig, output_path)
        )

    return exported_figures


def run_alignment_visualization(data=None):
    """Generate and validate all alignment figures."""

    configure_plot_style()

    if data is None:
        data = load_visualization_data()

    validate_visualization_data(data)

    sequences = data["sequence_statistics"]
    variants = data["variant_statistics"]

    dot_results = data["dot_plot_results"]
    coordinates = data["dot_plot_coordinates"]

    exported_figures = []

    print("\nALIGNMENT VISUALIZATION")
    print("=" * 85)

    print("Generating summary figures...")

    exported_figures.extend([
        plot_alignment_scores(variants),
        plot_sequence_identity(variants),
        plot_dot_plot_match_rates(variants),
        plot_alignment_heatmap(sequences),
        plot_mismatch_distribution(sequences),
        plot_local_alignment_coverage(variants),
        plot_execution_times(variants)
    ])

    print("Generating individual dot plots...")

    individual_figures = plot_individual_dot_plots(
        dot_results,
        coordinates
    )

    exported_figures.extend(
        individual_figures
    )

    print("Generating variant-level dot plots...")

    combined_figures = plot_combined_dot_plots(
        dot_results,
        coordinates
    )

    exported_figures.extend(
        combined_figures
    )

    expected_count = (
        7
        + len(sequences)
        + len(variants)
    )

    if len(exported_figures) != expected_count:
        raise ValueError(
            "Generated figure count mismatch."
        )

    return {
        "exported_figures": exported_figures,
        "figure_count": len(exported_figures),
        "summary_figure_count": 7,

        "individual_dot_plot_count": (
            len(individual_figures)
        ),

        "combined_dot_plot_count": (
            len(combined_figures)
        ),

        "total_size_bytes": sum(
            figure["size_bytes"]
            for figure in exported_figures
        ),

        "passed": all(
            figure["passed"]
            for figure in exported_figures
        )
    }


def print_visualization_report(analysis):
    """Print generated figure information."""

    print("\nVISUALIZATION REPORT")
    print("=" * 100)

    print(
        f"{'Figure Name':<60}"
        f"{'Size (KB)':>15}"
        f"{'Validation':>15}"
    )

    print("-" * 100)

    for figure in analysis["exported_figures"]:

        status = (
            "PASS"
            if figure["passed"]
            else "FAIL"
        )

        print(
            f"{figure['file_name']:<60}"
            f"{figure['size_bytes'] / 1024:>15.2f}"
            f"{status:>15}"
        )

    print("\nVISUALIZATION SUMMARY")
    print("-" * 100)

    print(
        f"Summary figures      : "
        f"{analysis['summary_figure_count']}"
    )

    print(
        f"Individual dot plots : "
        f"{analysis['individual_dot_plot_count']}"
    )

    print(
        f"Combined dot plots   : "
        f"{analysis['combined_dot_plot_count']}"
    )

    print(
        f"Total figures        : "
        f"{analysis['figure_count']}"
    )

    print(
        f"Total size           : "
        f"{analysis['total_size_bytes'] / 1024:.2f} KB"
    )

    print(f"Output directory     : {ALIGNMENT_FIGURES_DIR}")

    print("=" * 100)

    print(
        "Alignment visualization: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_alignment_visualization()

        if not analysis["passed"]:
            raise ValueError(
                "Alignment visualization failed."
            )

        print_visualization_report(analysis)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nVisualization failed: {error}")

        raise SystemExit(1)
