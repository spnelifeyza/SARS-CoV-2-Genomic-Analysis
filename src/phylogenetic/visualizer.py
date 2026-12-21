"""
Phylogenetic analysis visualization.

Generates scientific figures, phylogenetic trees,
statistical tables and explanatory algorithm diagrams
from exported analysis results.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from Bio import Phylo
from matplotlib.patches import Patch

from src.config import (
    BASE_DIR,
    VARIANT_ORDER,
    VARIANT_COLORS,
    PHYLOGENETIC_INPUT_METADATA,
    PHYLOGENETIC_TABLE_SUBDIRS,
    PHYLOGENETIC_FIGURE_SUBDIRS,
    PHYLOGENETIC_TREES_DIR,
    PHYLOGENETIC_SUMMARY_FILE,
    PHYLOGENETIC_EXPORT_MANIFEST,
    PHYLOGENETIC_FIGURE_MANIFEST,
    PHYLOGENETIC_FIGURE_DPI,
    PHYLOGENETIC_FIGURE_FORMAT,
    PHYLOGENETIC_CSV_ENCODING,
    initialize_phylogenetic_directories,
)


MODELS = ("p_distance", "jukes_cantor")

TREE_IDS = (
    "upgma_p_distance",
    "upgma_jukes_cantor",
    "neighbor_joining_p_distance",
    "neighbor_joining_jukes_cantor",
)

MODEL_LABELS = {
    "p_distance": "P-distance",
    "jukes_cantor": "Jukes-Cantor",
}

TREE_LABELS = {
    "upgma_p_distance": "UPGMA / P-distance",
    "upgma_jukes_cantor": "UPGMA / JC",
    "neighbor_joining_p_distance": "NJ / P-distance",
    "neighbor_joining_jukes_cantor": "NJ / JC",
}

PRIMARY_COLOR = "#2563EB"
SECONDARY_COLOR = "#0F766E"
ACCENT_COLOR = "#D97706"


def configure_plot_style():
    """Configure consistent scientific visualization styling."""

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "grid.alpha": 0.20,
        "legend.frameon": False,
    })


def read_table(category, filename, matrix=False):
    """Read an exported phylogenetic CSV file."""

    path = PHYLOGENETIC_TABLE_SUBDIRS[category] / filename

    return pd.read_csv(
        path,
        encoding=PHYLOGENETIC_CSV_ENCODING,
        index_col=0 if matrix else None,
    )


def read_json(path):
    """Read an exported JSON file."""

    with Path(path).open("r", encoding="utf-8") as file:
        return json.load(file)


def load_variant_mapping():
    """Load sequence-to-variant relationships."""

    metadata = pd.read_csv(
        PHYLOGENETIC_INPUT_METADATA,
        encoding=PHYLOGENETIC_CSV_ENCODING,
    )

    return {
        str(row["Sequence_ID"]):
        str(row["Variant"]).strip().lower()
        for _, row in metadata.iterrows()
    }


def get_variant_color(variant):
    """Return a predefined variant color."""

    return VARIANT_COLORS.get(variant, "#64748B")


def add_variant_legend(ax):
    """Add the standard variant legend."""

    handles = [
        Patch(
            facecolor=get_variant_color(variant),
            label=variant.title(),
        )
        for variant in VARIANT_ORDER
    ]

    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.10),
        ncol=3,
    )


class FigureExporter:
    """Save figures and maintain a visualization manifest."""

    def __init__(self):
        self.records = []

    def save(self, fig, category, filename, title):

        directory = PHYLOGENETIC_FIGURE_SUBDIRS[category]

        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        extension = PHYLOGENETIC_FIGURE_FORMAT.lstrip(".")

        path = directory / f"{filename}.{extension}"

        try:

            fig.savefig(
                path,
                dpi=PHYLOGENETIC_FIGURE_DPI,
                bbox_inches="tight",
                facecolor="white",
            )

        finally:
            plt.close(fig)

        record = {
            "filename": path.name,
            "path": path.resolve().relative_to(
                Path(BASE_DIR).resolve()
            ).as_posix(),
            "category": category,
            "title": title,
            "dpi": PHYLOGENETIC_FIGURE_DPI,
            "size_bytes": path.stat().st_size,
        }

        self.records.append(record)

        print(f"[FIGURE] {record['path']}")

    def create_manifest(self):

        category_counts = {}

        for record in self.records:

            category = record["category"]

            category_counts[category] = (
                category_counts.get(category, 0) + 1
            )

        manifest = {
            "summary": {
                "total_figures": len(self.records),
                "category_counts": category_counts,
                "figure_dpi": PHYLOGENETIC_FIGURE_DPI,
                "figure_format": PHYLOGENETIC_FIGURE_FORMAT,
            },
            "figures": self.records,
        }

        with PHYLOGENETIC_FIGURE_MANIFEST.open(
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                manifest,
                file,
                indent=4,
                ensure_ascii=False,
            )

        return manifest


# ============================================================
# GENERAL VISUALIZATION FUNCTIONS
# ============================================================


def create_bar_chart(
    labels,
    values,
    title,
    ylabel,
    colors=None,
    rotation=0,
    value_format=".2f",
    ylim=None,
):
    """Create an annotated bar chart."""

    fig, ax = plt.subplots(figsize=(10, 6))

    bars = ax.bar(
        labels,
        values,
        color=colors if colors is not None else PRIMARY_COLOR,
        edgecolor="white",
    )

    ax.set_title(title, pad=15)
    ax.set_ylabel(ylabel)

    ax.tick_params(
        axis="x",
        labelrotation=rotation,
    )

    ax.grid(axis="y")

    ax.bar_label(
        bars,
        labels=[
            format(value, value_format)
            for value in values
        ],
        padding=4,
        fontsize=9,
    )

    ax.margins(y=0.15)

    if ylim is not None:
        ax.set_ylim(*ylim)

    fig.tight_layout()

    return fig


def create_heatmap(
    matrix,
    row_labels,
    column_labels,
    title,
    colorbar_label,
    cmap="viridis",
    annotate=False,
    number_format=".3f",
    vmin=None,
    vmax=None,
):
    """Create a labelled numerical heatmap."""

    values = np.asarray(matrix, dtype=float)

    fig, ax = plt.subplots(
        figsize=(
            max(8, len(column_labels) * 0.45),
            max(6, len(row_labels) * 0.42),
        )
    )

    color_map = plt.get_cmap(cmap).with_extremes(
        bad="#E5E7EB"
    )

    image = ax.imshow(
        np.ma.masked_invalid(values),
        cmap=color_map,
        aspect="auto",
        vmin=vmin,
        vmax=vmax,
    )

    ax.set_xticks(range(len(column_labels)))
    ax.set_yticks(range(len(row_labels)))

    ax.set_xticklabels(
        column_labels,
        rotation=60,
        ha="right",
        fontsize=8,
    )

    ax.set_yticklabels(
        row_labels,
        fontsize=8,
    )

    ax.set_title(title, pad=15)

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.04,
        pad=0.03,
    )

    colorbar.set_label(colorbar_label)

    if annotate:

        for i in range(values.shape[0]):

            for j in range(values.shape[1]):

                value = values[i, j]

                if not np.isfinite(value):
                    label = "N/A"
                    text_color = "#374151"

                else:

                    label = format(value, number_format)

                    red, green, blue, _ = image.cmap(
                        image.norm(value)
                    )

                    luminance = (
                        0.299 * red
                        + 0.587 * green
                        + 0.114 * blue
                    )

                    text_color = (
                        "black" if luminance > 0.55
                        else "white"
                    )

                ax.text(
                    j,
                    i,
                    label,
                    ha="center",
                    va="center",
                    color=text_color,
                    fontsize=9,
                )

    fig.tight_layout()

    return fig


def create_visual_table(
    dataframe,
    title,
    figure_size=(12, 5),
    font_size=10,
):
    """Render a dataframe as a presentation-ready visual table."""

    fig, ax = plt.subplots(figsize=figure_size)

    ax.axis("off")

    ax.set_title(
        title,
        fontsize=15,
        fontweight="bold",
        pad=20,
    )

    table = ax.table(
        cellText=dataframe.fillna("N/A").astype(str).values,
        colLabels=dataframe.columns,
        cellLoc="center",
        colLoc="center",
        loc="center",
    )

    table.auto_set_font_size(False)
    table.set_fontsize(font_size)
    table.scale(1, 1.8)

    for (row, column), cell in table.get_celld().items():

        cell.set_edgecolor("#D1D5DB")

        if row == 0:

            cell.set_facecolor("#1E3A5F")
            cell.set_text_props(
                color="white",
                weight="bold",
            )

        elif row % 2 == 0:

            cell.set_facecolor("#F1F5F9")

        else:

            cell.set_facecolor("white")

    fig.tight_layout()

    return fig


def create_flow_diagram(title, steps):
    """Create an explanatory algorithm flow diagram."""

    fig, ax = plt.subplots(
        figsize=(10, max(6, len(steps) * 1.35))
    )

    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(steps) + 1)

    ax.axis("off")
    ax.set_title(title, fontsize=16, pad=20)

    for index, step in enumerate(steps):

        y = len(steps) - index - 0.1

        ax.text(
            0.5,
            y,
            step,
            ha="center",
            va="center",
            fontsize=11,
            bbox={
                "boxstyle": "round,pad=0.7",
                "facecolor": "#EFF6FF",
                "edgecolor": PRIMARY_COLOR,
                "linewidth": 1.4,
            },
        )

        if index < len(steps) - 1:

            ax.annotate(
                "",
                xy=(0.5, y - 0.72),
                xytext=(0.5, y - 0.28),
                arrowprops={
                    "arrowstyle": "->",
                    "color": "#64748B",
                    "linewidth": 1.5,
                },
            )

    fig.tight_layout()

    return fig


def upper_triangle_values(matrix):
    """Return unique pairwise values without the diagonal."""

    values = np.asarray(matrix, dtype=float)

    indices = np.triu_indices(
        values.shape[0],
        k=1,
    )

    return values[indices]


# ============================================================
# CONSERVATION VISUALIZATIONS
# ============================================================


def visualize_conservation(exporter):
    """Generate conservation analysis figures."""

    sites = read_table(
        "conservation",
        "site_conservation.csv",
    )

    regions = read_table(
        "conservation",
        "conserved_regions.csv",
    )

    windows = read_table(
        "conservation",
        "window_conservation.csv",
    )

    status_order = [
        "conserved",
        "variable",
        "low_callability",
        "reference_gap",
    ]

    counts = (
        sites["status"]
        .value_counts()
        .reindex(status_order, fill_value=0)
    )

    fig = create_bar_chart(
        [
            "Conserved",
            "Variable",
            "Low callability",
            "Reference gap",
        ],
        counts.values,
        "Conservation Status of Alignment Sites",
        "Number of sites",
        colors=[
            SECONDARY_COLOR,
            ACCENT_COLOR,
            "#94A3B8",
            "#64748B",
        ],
        value_format=".0f",
    )

    exporter.save(
        fig,
        "conservation",
        "site_conservation_status",
        "Conservation status of alignment sites",
    )

    positions = (
        windows["reference_start"]
        + windows["reference_end"]
    ) / 2

    for column, title, filename, color in [
        (
            "mean_conservation",
            "Window-Based Conservation",
            "window_conservation",
            SECONDARY_COLOR,
        ),
        (
            "mean_callable_ratio",
            "Window-Based Nucleotide Callability",
            "window_callability",
            PRIMARY_COLOR,
        ),
    ]:

        fig, ax = plt.subplots(figsize=(13, 5))

        ax.plot(
            positions,
            windows[column] * 100,
            color=color,
            linewidth=1.1,
        )

        ax.set_title(title)
        ax.set_xlabel("Reference genome position (bp)")
        ax.set_ylabel("Percentage (%)")
        ax.set_ylim(0, 101)
        ax.grid(True)

        fig.tight_layout()

        exporter.save(
            fig,
            "conservation",
            filename,
            title,
        )

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.hist(
        regions["length"],
        bins=20,
        color=SECONDARY_COLOR,
        edgecolor="white",
    )

    ax.set_title("Conserved Region Length Distribution")
    ax.set_xlabel("Region length (bp)")
    ax.set_ylabel("Number of regions")
    ax.grid(axis="y")

    fig.tight_layout()

    exporter.save(
        fig,
        "conservation",
        "conserved_region_length_distribution",
        "Conserved region length distribution",
    )

    longest = regions.nlargest(
        15, "length"
    ).sort_values("length")

    fig, ax = plt.subplots(figsize=(10, 7))

    ax.barh(
        longest["region_id"].astype(str),
        longest["length"],
        color=SECONDARY_COLOR,
    )

    ax.set_title("Fifteen Longest Conserved Regions")
    ax.set_xlabel("Region length (bp)")
    ax.set_ylabel("Region identifier")
    ax.grid(axis="x")

    fig.tight_layout()

    exporter.save(
        fig,
        "conservation",
        "longest_conserved_regions",
        "Longest conserved regions",
    )


# ============================================================
# GENETIC DISTANCE VISUALIZATIONS
# ============================================================


def visualize_distances(exporter):
    """Generate genetic distance and callability figures."""

    matrices = {}

    for model in MODELS:

        matrix = read_table(
            "distance_matrix",
            f"{model}_matrix.csv",
            matrix=True,
        )

        matrices[model] = matrix

        fig = create_heatmap(
            matrix.values,
            matrix.index,
            matrix.columns,
            f"{MODEL_LABELS[model]} Genetic Distance Matrix",
            "Genetic distance",
            cmap="viridis",
        )

        exporter.save(
            fig,
            "distance_matrix",
            f"{model}_heatmap",
            f"{MODEL_LABELS[model]} distance heatmap",
        )

        distances = upper_triangle_values(
            matrix.values
        )

        fig, ax = plt.subplots(figsize=(10, 6))

        ax.hist(
            distances,
            bins=20,
            color=PRIMARY_COLOR,
            edgecolor="white",
        )

        ax.axvline(
            distances.mean(),
            color="#DC2626",
            linestyle="--",
            label=f"Mean: {distances.mean():.8f}",
        )

        ax.set_title(
            f"{MODEL_LABELS[model]} Distance Distribution"
        )

        ax.set_xlabel("Genetic distance")
        ax.set_ylabel("Number of genome pairs")
        ax.legend()
        ax.grid(axis="y")

        fig.tight_layout()

        exporter.save(
            fig,
            "distance_matrix",
            f"{model}_distribution",
            f"{MODEL_LABELS[model]} distance distribution",
        )

    for name, label in [
        ("callable_count", "Callable positions"),
        ("callable_ratio", "Callable ratio (%)"),
    ]:

        matrix = read_table(
            "distance_matrix",
            f"{name}_matrix.csv",
            matrix=True,
        )

        values = matrix.values.copy()

        # Exclude diagonal self-comparisons from the heatmap.
        values = values.astype(float)
        np.fill_diagonal(values, np.nan)

        if name == "callable_ratio":
            values *= 100

        fig = create_heatmap(
            values,
            matrix.index,
            matrix.columns,
            name.replace("_", " ").title() + " Matrix",
            label,
            cmap="cividis",
        )

        exporter.save(
            fig,
            "distance_matrix",
            f"{name}_heatmap",
            name.replace("_", " ").title(),
        )

    p_distance = upper_triangle_values(
        matrices["p_distance"].values
    )

    jukes_cantor = upper_triangle_values(
        matrices["jukes_cantor"].values
    )

    maximum = max(
        p_distance.max(),
        jukes_cantor.max(),
    )

    fig, ax = plt.subplots(figsize=(7, 7))

    ax.scatter(
        p_distance,
        jukes_cantor,
        color=PRIMARY_COLOR,
        alpha=0.55,
    )

    ax.plot(
        [0, maximum],
        [0, maximum],
        linestyle="--",
        color="#DC2626",
        label="Equal distances",
    )

    ax.set_title("P-distance vs Jukes-Cantor")
    ax.set_xlabel("P-distance")
    ax.set_ylabel("Jukes-Cantor distance")
    ax.legend()
    ax.grid(True)

    fig.tight_layout()

    exporter.save(
        fig,
        "distance_matrix",
        "distance_model_comparison",
        "Genetic distance model comparison",
    )


# ============================================================
# PHYLOGENETIC TREE VISUALIZATIONS
# ============================================================


def visualize_radial_tree(
    tree,
    tree_id,
    variant_mapping,
    exporter,
):
    """Draw an unrooted tree as a radial cladogram."""

    terminals = tree.get_terminals()

    terminal_angles = {
        terminal: 2 * np.pi * index / len(terminals)
        for index, terminal in enumerate(terminals)
    }

    positions = {
        tree.root: (0.0, 0.0)
    }

    fig, ax = plt.subplots(figsize=(13, 13))

    def draw_clade(clade):

        parent_x, parent_y = positions[clade]

        for child in clade.clades:

            angles = [
                terminal_angles[terminal]
                for terminal in child.get_terminals()
            ]

            angle = float(np.mean(angles))

            child_x = parent_x + np.cos(angle)
            child_y = parent_y + np.sin(angle)

            positions[child] = (
                child_x,
                child_y,
            )

            ax.plot(
                [parent_x, child_x],
                [parent_y, child_y],
                color="#475569",
                linewidth=1.2,
            )

            draw_clade(child)

    draw_clade(tree.root)

    for terminal in terminals:

        x, y = positions[terminal]

        variant = variant_mapping.get(
            terminal.name,
            "reference",
        )

        color = get_variant_color(variant)

        angle = terminal_angles[terminal]

        ax.scatter(
            x,
            y,
            color=color,
            s=28,
            zorder=3,
        )

        ax.text(
            x + 0.18 * np.cos(angle),
            y + 0.18 * np.sin(angle),
            terminal.name,
            color=color,
            fontsize=8,
            ha="left" if np.cos(angle) >= 0 else "right",
            va="center",
        )

    ax.set_aspect("equal")
    ax.axis("off")

    ax.set_title(
        f"{TREE_LABELS[tree_id]}\n"
        "Unrooted Radial Cladogram\n"
        "Branch lengths not to scale",
        pad=20,
    )

    add_variant_legend(ax)

    ax.margins(0.15)

    exporter.save(
        fig,
        "trees",
        f"{tree_id}_radial",
        f"{TREE_LABELS[tree_id]} radial cladogram",
    )


def visualize_trees(exporter, variant_mapping):
    """Generate original and bootstrap-supported tree figures."""

    manifest = read_json(
        PHYLOGENETIC_EXPORT_MANIFEST
    )

    tree_records = [
        record
        for record in manifest["files"]
        if record["file_type"] == "newick"
    ]

    for record in tree_records:

        tree_id = record["tree_id"]

        tree = Phylo.read(
            str(
                PHYLOGENETIC_TREES_DIR
                / record["filename"]
            ),
            "newick",
        )

        tree.rooted = record["rooted"]

        bootstrap_supported = record[
            "bootstrap_supported"
        ]

        label_colors = {
            terminal.name: get_variant_color(
                variant_mapping.get(
                    terminal.name,
                    "reference",
                )
            )
            for terminal in tree.get_terminals()
        }

        fig, ax = plt.subplots(
            figsize=(15, 11)
        )

        Phylo.draw(
            tree,
            axes=ax,
            do_show=False,
            show_confidence=bootstrap_supported,
            label_func=lambda clade: (
                clade.name
                if clade.is_terminal()
                else None
            ),
            label_colors=label_colors,
        )

        title = TREE_LABELS[tree_id]

        if bootstrap_supported:

            title += " — Bootstrap Support"

        else:

            title += " — Phylogenetic Tree"

        if not tree.rooted:

            title += "\nUnrooted topology; arbitrary drawing origin"

        ax.set_title(title, pad=20)

        ax.set_xlabel(
            "Genetic distance"
        )

        ax.set_ylabel("")

        ax.set_yticks([])

        add_variant_legend(ax)

        filename = (
            Path(record["filename"]).stem
        )

        exporter.save(
            fig,
            "trees",
            filename,
            title,
        )

        if not tree.rooted and not bootstrap_supported:

            visualize_radial_tree(
                tree,
                tree_id,
                variant_mapping,
                exporter,
            )


# ============================================================
# BOOTSTRAP VISUALIZATIONS
# ============================================================


def visualize_bootstrap(exporter):
    """Generate bootstrap support and replicate figures."""

    support = read_table(
        "bootstrap",
        "bootstrap_support.csv",
    )

    replicates = read_table(
        "bootstrap",
        "bootstrap_replicates.csv",
    )

    support_groups = []

    for tree_id in TREE_IDS:

        values = support[
            (
                support["method"]
                + "_"
                + support["distance_model"]
            ) == tree_id
        ]["bootstrap_support"].to_numpy()

        support_groups.append(values)

    labels = [
        TREE_LABELS[tree_id]
        for tree_id in TREE_IDS
    ]

    fig, ax = plt.subplots(figsize=(11, 6))

    boxplot = ax.boxplot(
        support_groups,
        patch_artist=True,
        showmeans=True,
    )

    for box in boxplot["boxes"]:

        box.set_facecolor("#BFDBFE")

    ax.set_xticks(
        range(1, len(labels) + 1)
    )

    ax.set_xticklabels(labels)

    ax.axhline(
        70,
        color=ACCENT_COLOR,
        linestyle="--",
        label="70% support",
    )

    ax.set_title("Bootstrap Support by Tree")
    ax.set_ylabel("Bootstrap support (%)")
    ax.set_ylim(0, 105)
    ax.legend()
    ax.grid(axis="y")

    fig.tight_layout()

    exporter.save(
        fig,
        "bootstrap",
        "bootstrap_support_boxplot",
        "Bootstrap support distribution by tree",
    )

    intervals = [
        (0, 50, "Below 50%", "#DC2626"),
        (50, 70, "50–69%", "#F59E0B"),
        (70, 95, "70–94%", "#3B82F6"),
        (95, 101, "95–100%", "#16A34A"),
    ]

    fig, ax = plt.subplots(figsize=(11, 6))

    bottom = np.zeros(len(TREE_IDS))

    for lower, upper, label, color in intervals:

        counts = np.array([
            np.sum(
                (values >= lower)
                & (values < upper)
            )
            for values in support_groups
        ])

        ax.bar(
            labels,
            counts,
            bottom=bottom,
            label=label,
            color=color,
        )

        bottom += counts

    ax.set_title("Bootstrap Support Categories")
    ax.set_ylabel("Number of informative splits")
    ax.legend()
    ax.grid(axis="y")

    fig.tight_layout()

    exporter.save(
        fig,
        "bootstrap",
        "bootstrap_support_categories",
        "Bootstrap support categories",
    )

    fig, ax = plt.subplots(figsize=(11, 5))

    ax.plot(
        replicates["replicate"],
        replicates["unique_column_ratio"] * 100,
        color=PRIMARY_COLOR,
        linewidth=1.2,
    )

    ax.set_title("Unique Alignment Columns per Bootstrap Replicate")
    ax.set_xlabel("Replicate")
    ax.set_ylabel("Unique sampled columns (%)")
    ax.grid(True)

    fig.tight_layout()

    exporter.save(
        fig,
        "bootstrap",
        "bootstrap_unique_column_ratio",
        "Unique sampled alignment columns",
    )

    fig, axes = plt.subplots(
        2, 2,
        figsize=(12, 8),
        sharex=True,
    )

    for ax, label, values in zip(
        axes.flat,
        labels,
        support_groups,
    ):

        ax.hist(
            values,
            bins=np.arange(0, 111, 10),
            color=PRIMARY_COLOR,
            edgecolor="white",
        )

        ax.set_title(label)
        ax.set_xlabel("Support (%)")
        ax.set_ylabel("Split count")
        ax.set_xlim(0, 105)
        ax.grid(axis="y")

    fig.suptitle(
        "Bootstrap Support Histograms",
        fontsize=15,
        fontweight="bold",
    )

    fig.tight_layout()

    exporter.save(
        fig,
        "bootstrap",
        "bootstrap_support_histograms",
        "Bootstrap support histograms",
    )


# ============================================================
# TREE COMPARISON VISUALIZATIONS
# ============================================================


def visualize_tree_comparison(exporter):
    """Generate topology and tree distance comparison figures."""

    matrix_definitions = [
        (
            "robinson_foulds_matrix.csv",
            "Robinson-Foulds Distance",
            "robinson_foulds_heatmap",
            ".0f",
        ),
        (
            "normalized_rf_matrix.csv",
            "Normalized Robinson-Foulds Distance",
            "normalized_rf_heatmap",
            ".3f",
        ),
        (
            "topology_similarity_matrix.csv",
            "Topology Jaccard Similarity",
            "topology_similarity_heatmap",
            ".3f",
        ),
    ]

    for filename, title, output_name, number_format in (
        matrix_definitions
    ):

        matrix = read_table(
            "comparison",
            filename,
            matrix=True,
        )

        fig = create_heatmap(
            matrix.values,
            [
                TREE_LABELS.get(name, name)
                for name in matrix.index
            ],
            [
                TREE_LABELS.get(name, name)
                for name in matrix.columns
            ],
            title,
            title,
            cmap="Blues",
            annotate=True,
            number_format=number_format,
        )

        exporter.save(
            fig,
            "tree_comparison",
            output_name,
            title,
        )

    for tree_id in TREE_IDS:

        matrix = read_table(
            "comparison",
            f"{tree_id}_patristic_matrix.csv",
            matrix=True,
        )

        fig = create_heatmap(
            matrix.values,
            matrix.index,
            matrix.columns,
            f"{TREE_LABELS[tree_id]} Patristic Distances",
            "Patristic distance",
        )

        exporter.save(
            fig,
            "tree_comparison",
            f"{tree_id}_patristic_heatmap",
            f"{TREE_LABELS[tree_id]} patristic heatmap",
        )

        model = (
            "jukes_cantor"
            if tree_id.endswith("jukes_cantor")
            else "p_distance"
        )

        genetic_matrix = read_table(
            "distance_matrix",
            f"{model}_matrix.csv",
            matrix=True,
        )

        matrix = matrix.loc[
            genetic_matrix.index,
            genetic_matrix.columns,
        ]

        genetic_distances = upper_triangle_values(
            genetic_matrix.values
        )

        tree_distances = upper_triangle_values(
            matrix.values
        )

        maximum = max(
            genetic_distances.max(),
            tree_distances.max(),
        )

        fig, ax = plt.subplots(figsize=(7, 7))

        ax.scatter(
            genetic_distances,
            tree_distances,
            color=PRIMARY_COLOR,
            alpha=0.55,
            s=23,
        )

        ax.plot(
            [0, maximum],
            [0, maximum],
            "--",
            color="#DC2626",
            label="Perfect distance fit",
        )

        ax.set_title(
            f"{TREE_LABELS[tree_id]}\nDistance Fit"
        )

        ax.set_xlabel("Observed genetic distance")
        ax.set_ylabel("Tree patristic distance")
        ax.legend()
        ax.grid(True)

        fig.tight_layout()

        exporter.save(
            fig,
            "tree_comparison",
            f"{tree_id}_distance_fit",
            f"{TREE_LABELS[tree_id]} distance fit",
        )

    fit = read_table(
        "comparison",
        "tree_distance_fit.csv",
    )

    labels = [
        TREE_LABELS.get(tree_id, tree_id)
        for tree_id in fit["tree_id"]
    ]

    for column, title, number_format in [
        (
            "pearson_correlation",
            "Tree Distance Fit: Pearson Correlation",
            ".6f",
        ),
        (
            "rmse",
            "Tree Distance Fit: RMSE",
            ".8f",
        ),
    ]:

        fig = create_bar_chart(
            labels,
            fit[column].values,
            title,
            column.replace("_", " ").title(),
            colors=[
                PRIMARY_COLOR,
                PRIMARY_COLOR,
                SECONDARY_COLOR,
                SECONDARY_COLOR,
            ],
            rotation=15,
            value_format=number_format,
        )

        exporter.save(
            fig,
            "tree_comparison",
            f"tree_{column}_comparison",
            title,
        )

    grouping = read_table(
        "comparison",
        "variant_grouping.csv",
    )

    grouping["grouped"] = grouping[
        "exclusive_group"
    ].map(
        lambda value: (
            np.nan if pd.isna(value)
            else int(str(value).lower() == "true")
        )
    )

    matrix = grouping.pivot(
        index="tree_id",
        columns="variant",
        values="grouped",
    ).reindex(
        index=TREE_IDS,
        columns=[
            variant
            for variant in VARIANT_ORDER
            if variant != "reference"
        ],
    )

    fig = create_heatmap(
        matrix.values,
        [
            TREE_LABELS[tree_id]
            for tree_id in matrix.index
        ],
        [
            variant.title()
            for variant in matrix.columns
        ],
        "Exclusive Variant Grouping",
        "0 = Not grouped, 1 = Grouped",
        cmap="Greens",
        annotate=True,
        number_format=".0f",
        vmin=0,
        vmax=1,
    )

    exporter.save(
        fig,
        "tree_comparison",
        "variant_grouping_heatmap",
        "Exclusive variant grouping",
    )


# ============================================================
# STATISTICAL VISUALIZATIONS
# ============================================================


def visualize_statistics(exporter):
    """Generate statistical comparison figures."""

    variants = read_table(
        "statistics",
        "variant_distance_statistics.csv",
    )

    reference = read_table(
        "statistics",
        "reference_distances.csv",
    )

    model_summary = read_table(
        "statistics",
        "distance_model_summary.csv",
    )

    query_variants = [
        variant
        for variant in VARIANT_ORDER
        if variant != "reference"
    ]

    for model in MODELS:

        selected = variants[
            variants["distance_model"] == model
        ]

        matrix = pd.DataFrame(
            np.nan,
            index=VARIANT_ORDER,
            columns=VARIANT_ORDER,
        )

        for _, row in selected.iterrows():

            variant_a = row["variant_a"]
            variant_b = row["variant_b"]

            matrix.loc[
                variant_a,
                variant_b
            ] = row["mean"]

            matrix.loc[
                variant_b,
                variant_a
            ] = row["mean"]

        fig = create_heatmap(
            matrix.values,
            [
                variant.title()
                for variant in VARIANT_ORDER
            ],
            [
                variant.title()
                for variant in VARIANT_ORDER
            ],
            f"{MODEL_LABELS[model]} Variant Distance Statistics",
            "Mean genetic distance",
            cmap="viridis",
            annotate=True,
            number_format=".6f",
        )

        exporter.save(
            fig,
            "statistics",
            f"{model}_variant_distance_heatmap",
            f"{MODEL_LABELS[model]} variant distances",
        )

        selected_reference = reference[
            reference["distance_model"] == model
        ]

        fig, ax = plt.subplots(figsize=(10, 6))

        for index, variant in enumerate(query_variants):

            values = selected_reference[
                selected_reference["variant"] == variant
            ]["genetic_distance"].to_numpy()

            if not len(values):
                continue

            offsets = np.linspace(
                -0.10,
                0.10,
                len(values),
            )

            color = get_variant_color(variant)

            ax.scatter(
                index + offsets,
                values,
                color=color,
                s=45,
                alpha=0.8,
            )

            ax.hlines(
                values.mean(),
                index - 0.23,
                index + 0.23,
                color="black",
                linewidth=2,
            )

        ax.set_xticks(range(len(query_variants)))

        ax.set_xticklabels([
            variant.title()
            for variant in query_variants
        ])

        ax.set_title(
            f"{MODEL_LABELS[model]} Reference Genome Distances"
        )

        ax.set_xlabel("Variant")
        ax.set_ylabel("Genetic distance to reference")
        ax.grid(axis="y")

        ax.plot(
            [],
            [],
            color="black",
            label="Variant mean",
        )

        ax.legend()

        fig.tight_layout()

        exporter.save(
            fig,
            "statistics",
            f"{model}_reference_distances",
            f"{MODEL_LABELS[model]} reference distances",
        )

    fig, ax = plt.subplots(figsize=(9, 6))

    x = np.arange(len(model_summary))

    width = 0.35

    within_bars = ax.bar(
        x - width / 2,
        model_summary["mean_within_variant_distance"],
        width,
        label="Within variant",
        color=SECONDARY_COLOR,
    )

    between_bars = ax.bar(
        x + width / 2,
        model_summary["mean_between_variant_distance"],
        width,
        label="Between groups (reference included)",
        color=PRIMARY_COLOR,
    )

    ax.bar_label(
        within_bars,
        fmt="%.6f",
        padding=3,
        fontsize=9,
    )

    ax.bar_label(
        between_bars,
        fmt="%.6f",
        padding=3,
        fontsize=9,
    )

    ax.set_xticks(x)

    ax.set_xticklabels([
        MODEL_LABELS[model]
        for model in model_summary["distance_model"]
    ])

    ax.set_title("Within-Variant vs Between-Group Distances")
    ax.set_ylabel("Mean genetic distance")
    ax.legend()
    ax.grid(axis="y")
    ax.margins(y=0.20)

    fig.tight_layout()

    exporter.save(
        fig,
        "statistics",
        "within_between_variant_distances",
        "Within-variant and between-group distances",
    )


# ============================================================
# VISUAL STATISTICAL TABLES
# ============================================================


def visualize_tables(exporter):
    """Create PNG versions of major statistical tables."""

    summary = read_json(
        PHYLOGENETIC_SUMMARY_FILE
    )["statistics"]

    dataset = pd.DataFrame({
        "Metric": [
            "Total genomes",
            "Reference genomes",
            "Query genomes",
            "Alignment length",
            "Unique genome pairs",
            "Conserved sites",
            "Variable sites",
            "Conserved regions",
            "Phylogenetic trees",
            "Bootstrap replicates",
        ],
        "Value": [
            summary["sequence_count"],
            summary["reference_count"],
            summary["query_count"],
            summary["alignment_length"],
            summary["unique_pair_count"],
            summary["conserved_site_count"],
            summary["variable_site_count"],
            summary["conserved_region_count"],
            summary["tree_count"],
            summary["bootstrap_replicates"],
        ],
    })

    fig = create_visual_table(
        dataset,
        "Phylogenetic Dataset Summary",
        figure_size=(9, 6),
    )

    exporter.save(
        fig,
        "tables",
        "phylogenetic_dataset_summary",
        "Phylogenetic dataset summary",
    )

    reference = read_table(
        "statistics",
        "reference_variant_statistics.csv",
    )

    reference = reference.pivot(
        index="variant",
        columns="distance_model",
        values="mean",
    )

    reference = reference.reindex(
        columns=MODELS
    )

    reference.columns = [
        MODEL_LABELS[model]
        for model in reference.columns
    ]

    reference = reference.map(
        lambda value: f"{value:.8f}"
    )

    reference = reference.reset_index()

    reference["variant"] = (
        reference["variant"].str.title()
    )

    reference = reference.rename(
        columns={"variant": "Variant"}
    )

    fig = create_visual_table(
        reference,
        "Mean Genetic Distance to Reference",
        figure_size=(10, 4),
    )

    exporter.save(
        fig,
        "tables",
        "reference_distance_summary",
        "Reference distance summary",
    )

    trees = read_table(
        "statistics",
        "tree_statistics.csv",
    )

    tree_table = pd.DataFrame({
        "Tree": trees["tree_id"].map(TREE_LABELS),
        "Pearson": trees[
            "pearson_correlation"
        ].map("{:.6f}".format),
        "RMSE": trees["rmse"].map(
            "{:.8f}".format
        ),
        "MAE": trees["mae"].map(
            "{:.8f}".format
        ),
        "Mean support": trees[
            "mean_bootstrap_support"
        ].map("{:.2f}%".format),
        "Grouped variants": (
            trees["grouped_variant_count"].astype(str)
            + "/"
            + trees["evaluated_variant_count"].astype(str)
        ),
    })

    fig = create_visual_table(
        tree_table,
        "Phylogenetic Tree Performance",
        figure_size=(15, 4),
        font_size=9,
    )

    exporter.save(
        fig,
        "tables",
        "tree_performance_summary",
        "Phylogenetic tree performance summary",
    )

    model = read_table(
        "statistics",
        "distance_model_summary.csv",
    )

    model_table = pd.DataFrame({
        "Model": model[
            "distance_model"
        ].map(MODEL_LABELS),
        "Within mean": model[
            "mean_within_variant_distance"
        ].map("{:.8f}".format),
        "Between mean": model[
            "mean_between_variant_distance"
        ].map("{:.8f}".format),
        "Closest variant": model[
            "closest_variant_to_reference"
        ].str.title(),
        "Farthest variant": model[
            "farthest_variant_from_reference"
        ].str.title(),
        "Best-fit tree": model[
            "best_distance_fit_tree"
        ].map(TREE_LABELS),
    })

    fig = create_visual_table(
        model_table,
        "Genetic Distance Model Summary",
        figure_size=(15, 4),
        font_size=9,
    )

    exporter.save(
        fig,
        "tables",
        "genetic_distance_model_summary",
        "Genetic distance model summary",
    )


# ============================================================
# EXPLANATORY ALGORITHM DIAGRAMS
# ============================================================


def visualize_algorithm_diagrams(exporter):
    """Generate explanatory diagrams independent of data plots."""

    diagrams = [
        (
            "conservation_algorithm",
            "Conserved Region Analysis Workflow",
            [
                "Multiple sequence alignment",
                "Map columns to reference coordinates",
                "Calculate nucleotide callability",
                "Calculate site conservation",
                "Classify eligible alignment sites",
                "Combine consecutive conserved sites",
                "Summarize regions and windows",
            ],
        ),
        (
            "genetic_distance_algorithm",
            "Genetic Distance Calculation",
            [
                "Select a pair of aligned sequences",
                "Identify comparable nucleotide positions",
                "Count matches and mismatches",
                "Calculate P-distance",
                "Apply Jukes-Cantor correction",
                "Populate symmetrical distance matrices",
            ],
        ),
        (
            "upgma_algorithm",
            "UPGMA Algorithm",
            [
                "Initialize each sequence as a cluster",
                "Find the closest cluster pair",
                "Merge the selected clusters",
                "Calculate node height and branch lengths",
                "Update cluster distances using weighted means",
                "Repeat until one rooted tree remains",
            ],
        ),
        (
            "neighbor_joining_algorithm",
            "Neighbor-Joining Algorithm",
            [
                "Initialize genetic distance matrix",
                "Calculate the Q-matrix",
                "Select the minimum Q-value pair",
                "Join the selected nodes",
                "Calculate branch lengths",
                "Update distances and repeat",
                "Connect final three nodes",
            ],
        ),
        (
            "bootstrap_algorithm",
            "Phylogenetic Bootstrap Workflow",
            [
                "Original multiple sequence alignment",
                "Sample alignment columns with replacement",
                "Calculate replicate distance matrices",
                "Construct replicate phylogenetic trees",
                "Compare replicate clades or splits",
                "Calculate bootstrap support percentages",
                "Annotate original phylogenetic trees",
            ],
        ),
        (
            "phylogenetic_pipeline",
            "Phylogenetic Analysis Pipeline",
            [
                "Load aligned sequences and metadata",
                "Validate phylogenetic inputs",
                "Analyze conservation and genetic distances",
                "Construct UPGMA and Neighbor-Joining trees",
                "Perform bootstrap analysis",
                "Compare trees and calculate statistics",
                "Export numerical results and trees",
                "Generate visualizations and reports",
            ],
        ),
    ]

    for filename, title, steps in diagrams:

        fig = create_flow_diagram(
            title,
            steps,
        )

        exporter.save(
            fig,
            "diagrams",
            filename,
            title,
        )


# ============================================================
# MAIN VISUALIZATION WORKFLOW
# ============================================================


def generate_phylogenetic_figures():
    """Execute the complete phylogenetic visualization workflow."""

    initialize_phylogenetic_directories()

    if not PHYLOGENETIC_EXPORT_MANIFEST.exists():

        raise FileNotFoundError(
            "Phylogenetic export manifest was not found. "
            "Run src.phylogenetic.exporter first."
        )

    configure_plot_style()

    exporter = FigureExporter()

    variant_mapping = load_variant_mapping()

    visualize_conservation(exporter)

    visualize_distances(exporter)

    visualize_trees(
        exporter,
        variant_mapping,
    )

    visualize_bootstrap(exporter)

    visualize_tree_comparison(exporter)

    visualize_statistics(exporter)

    visualize_tables(exporter)

    visualize_algorithm_diagrams(exporter)

    manifest = exporter.create_manifest()

    return manifest


def print_visualization_report(results):
    """Print a summary of generated phylogenetic figures."""

    summary = results["summary"]

    print("\nPHYLOGENETIC VISUALIZATION REPORT")
    print("=" * 65)

    print("\nFIGURE SUMMARY")
    print("-" * 65)

    print(
        f"Total figures          : "
        f"{summary['total_figures']}"
    )

    print(
        f"Figure format          : "
        f"{summary['figure_format'].upper()}"
    )

    print(
        f"Figure resolution      : "
        f"{summary['figure_dpi']} DPI"
    )

    print("\nCATEGORY SUMMARY")
    print("-" * 65)

    for category, count in (
        summary["category_counts"].items()
    ):

        print(f"{category:23s}: {count}")

    print("\nFIGURE MANIFEST")
    print("-" * 65)

    print(PHYLOGENETIC_FIGURE_MANIFEST)

    print("=" * 65)

    print(
        "Phylogenetic visualization: SUCCESS"
    )


def main():
    """Run the standalone visualization workflow."""

    results = generate_phylogenetic_figures()

    print_visualization_report(results)


if __name__ == "__main__":
    main()