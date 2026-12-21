"""
Phylogenetic analysis reporter.

Generates human-readable scientific reports from
exported phylogenetic analysis results.
"""

import json
from pathlib import Path

import pandas as pd

from src.config import (
    BASE_DIR,
    PHYLOGENETIC_INPUT_METADATA,
    PHYLOGENETIC_REPORTS_DIR,
    PHYLOGENETIC_TABLE_SUBDIRS,
    PHYLOGENETIC_SUMMARY_FILE,
    PHYLOGENETIC_EXPORT_MANIFEST,
    PHYLOGENETIC_FIGURE_MANIFEST,
    PHYLOGENETIC_REPORT_MANIFEST,
    PHYLOGENETIC_REPORT_ENCODING,
    PHYLOGENETIC_REPORT_WIDTH,
    PHYLOGENETIC_CSV_ENCODING,
    initialize_phylogenetic_directories,
)


WIDTH = PHYLOGENETIC_REPORT_WIDTH

SEPARATOR = "=" * WIDTH
SUBSEPARATOR = "-" * WIDTH


# ============================================================
# GENERAL REPORT UTILITIES
# ============================================================


def read_json(path):
    """Read a JSON analysis output."""

    with Path(path).open(
        "r",
        encoding="utf-8",
    ) as file:

        return json.load(file)


def read_table(category, filename):
    """Read an exported statistical table."""

    path = (
        PHYLOGENETIC_TABLE_SUBDIRS[category]
        / filename
    )

    return pd.read_csv(
        path,
        encoding=PHYLOGENETIC_CSV_ENCODING,
    )


def format_value(value):
    """Format general report values."""

    if value is None:
        return "N/A"

    if isinstance(value, float):
        return f"{value:.8f}"

    if isinstance(value, bool):
        return "YES" if value else "NO"

    return str(value)


def format_metrics(metrics):
    """Format key-value statistics."""

    return "\n".join(
        f"{label:35s}: {format_value(value)}"
        for label, value in metrics.items()
    )


def format_table(dataframe, columns=None):
    """Convert a dataframe into a readable text table."""

    if columns is not None:
        dataframe = dataframe[columns]

    return dataframe.to_string(
        index=False,
        na_rep="N/A",
        float_format=lambda value: f"{value:.8f}",
    )


def create_section(title, content):
    """Create a formatted report section."""

    return (
        f"\n{title}\n"
        f"{SUBSEPARATOR}\n"
        f"{content}\n"
    )


def create_report(title, sections):
    """Combine sections into a complete report."""

    return (
        f"{SEPARATOR}\n"
        f"{title.center(WIDTH)}\n"
        f"{SEPARATOR}\n"
        + "".join(sections)
        + f"\n{SEPARATOR}\n"
    )


def write_report(filename, content, category):
    """Save a report and return its manifest record."""

    output_path = (
        PHYLOGENETIC_REPORTS_DIR / filename
    )

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    output_path.write_text(
        content,
        encoding=PHYLOGENETIC_REPORT_ENCODING,
    )

    return {
        "filename": filename,
        "path": output_path.resolve().relative_to(
            Path(BASE_DIR).resolve()
        ).as_posix(),
        "category": category,
        "size_bytes": output_path.stat().st_size,
        "line_count": len(content.splitlines()),
    }


# ============================================================
# DATASET REPORT
# ============================================================


def generate_dataset_report(summary):
    """Generate the phylogenetic dataset report."""

    statistics = summary["statistics"]

    metadata = pd.read_csv(
        PHYLOGENETIC_INPUT_METADATA,
        encoding=PHYLOGENETIC_CSV_ENCODING,
    )

    variant_counts = (
        metadata["Variant"]
        .str.lower()
        .value_counts()
        .rename_axis("Variant")
        .reset_index(name="Genome count")
    )

    sections = [
        create_section(
            "DATASET INFORMATION",
            format_metrics({
                "Total sequences": statistics["sequence_count"],
                "Reference sequences": statistics["reference_count"],
                "Query sequences": statistics["query_count"],
                "Alignment length": statistics["alignment_length"],
                "Unique genome pairs": statistics["unique_pair_count"],
                "Distance models": statistics["distance_model_count"],
            }),
        ),

        create_section(
            "VARIANT DISTRIBUTION",
            format_table(variant_counts),
        ),

        create_section(
            "ANALYSIS SCOPE",
            (
                "Aligned SARS-CoV-2 genomes are analyzed using "
                "conservation statistics, genetic distance models, "
                "distance-based phylogenetic reconstruction, "
                "bootstrap resampling and tree comparison."
            ),
        ),
    ]

    content = create_report(
        "PHYLOGENETIC DATASET REPORT",
        sections,
    )

    return write_report(
        "dataset_report.txt",
        content,
        "dataset",
    )


# ============================================================
# CONSERVATION REPORT
# ============================================================


def generate_conservation_report(summary):
    """Generate the conserved region analysis report."""

    conservation = summary["conservation"]

    regions = read_table(
        "conservation",
        "conserved_regions.csv",
    )

    metrics = {
        "Alignment positions":
            conservation["alignment_length"],

        "Reference positions":
            conservation["reference_site_count"],

        "Reference gap sites":
            conservation["reference_gap_count"],

        "Conserved sites":
            conservation["conserved_site_count"],

        "Variable sites":
            conservation["variable_site_count"],

        "Low callability sites":
            conservation["low_callability_site_count"],

        "Eligible sites":
            conservation["eligible_site_count"],

        "Mean conservation":
            f"{conservation['mean_conservation']:.4%}",

        "Conserved site ratio":
            f"{conservation['conserved_site_ratio']:.4%}",

        "Conserved regions":
            conservation["conserved_region_count"],

        "Total conserved region length":
            conservation["total_conserved_region_length"],

        "Mean conserved region length":
            conservation["mean_conserved_region_length"],

        "Longest conserved region":
            conservation["longest_conserved_region_length"],

        "Analyzed windows":
            conservation["window_count"],
    }

    longest_regions = regions.nlargest(
        min(10, len(regions)),
        "length",
    )

    sections = [
        create_section(
            "CONSERVATION STATISTICS",
            format_metrics(metrics),
        ),

        create_section(
            "LONGEST CONSERVED REGIONS",
            format_table(
                longest_regions,
                [
                    "region_id",
                    "reference_start",
                    "reference_end",
                    "length",
                    "mean_conservation",
                ],
            ),
        ),

        create_section(
            "INTERPRETATION",
            (
                "Conservation scores describe nucleotide agreement "
                "among callable positions in the analyzed alignment. "
                "Reference gaps and sites with insufficient "
                "callability are handled separately. "
                "Conservation is relative to the sampled genomes "
                "and does not independently establish "
                "functional importance."
            ),
        ),
    ]

    return write_report(
        "conservation_report.txt",
        create_report(
            "CONSERVED REGION ANALYSIS REPORT",
            sections,
        ),
        "conservation",
    )


# ============================================================
# GENETIC DISTANCE REPORT
# ============================================================


def generate_genetic_distance_report(summary):
    """Generate the genetic distance analysis report."""

    distance = summary["genetic_distance"]

    pairs = read_table(
        "distance_matrix",
        "pairwise_genetic_distances.csv",
    )

    sections = [
        create_section(
            "DISTANCE ANALYSIS SUMMARY",
            format_metrics({
                "Total sequences": distance["sequence_count"],
                "Alignment length": distance["alignment_length"],
                "Unique genome pairs": distance["unique_pair_count"],
                "Matrix shape": distance["matrix_shape"],
            }),
        ),

        create_section(
            "CALLABILITY STATISTICS",
            format_metrics({
                "Minimum callable count":
                    distance["minimum_callable_count"],

                "Maximum callable count":
                    distance["maximum_callable_count"],

                "Mean callable count":
                    distance["mean_callable_count"],

                "Minimum callable ratio":
                    f"{distance['minimum_callable_ratio']:.4%}",

                "Maximum callable ratio":
                    f"{distance['maximum_callable_ratio']:.4%}",

                "Mean callable ratio":
                    f"{distance['mean_callable_ratio']:.4%}",
            }),
        ),
    ]

    for model, statistics in (
        distance["model_statistics"].items()
    ):

        sections.append(
            create_section(
                model.upper(),
                format_metrics({
                    key.replace("_", " ").title(): value
                    for key, value in statistics.items()
                }),
            )
        )

        closest = pairs.nsmallest(5, model)

        farthest = pairs.nlargest(5, model)

        columns = [
            "sequence_a",
            "sequence_b",
            model,
        ]

        sections.append(
            create_section(
                f"CLOSEST GENOME PAIRS — {model.upper()}",
                format_table(closest, columns),
            )
        )

        sections.append(
            create_section(
                f"FARTHEST GENOME PAIRS — {model.upper()}",
                format_table(farthest, columns),
            )
        )

    sections.append(
        create_section(
            "DISTANCE MODEL INTERPRETATION",
            (
                "P-distance represents the proportion of "
                "mismatches among comparable nucleotide positions.\n"
                "Jukes-Cantor applies a substitution-model correction "
                "under simplifying evolutionary assumptions.\n"
                "Pairwise deletion excludes positions that are "
                "not comparable for a given sequence pair."
            ),
        )
    )

    return write_report(
        "genetic_distance_report.txt",
        create_report(
            "GENETIC DISTANCE ANALYSIS REPORT",
            sections,
        ),
        "distance_matrix",
    )


# ============================================================
# TREE CONSTRUCTION REPORT
# ============================================================


def generate_tree_construction_report(summary):
    """Generate UPGMA and Neighbor-Joining tree reports."""

    sections = []

    for method in ("upgma", "neighbor_joining"):

        for model, statistics in summary[method].items():

            sections.append(
                create_section(
                    f"{method.upper()} — {model.upper()}",
                    format_metrics({
                        key.replace("_", " ").title(): value
                        for key, value in statistics.items()
                    }),
                )
            )

    sections.append(
        create_section(
            "METHODS AND ASSUMPTIONS",
            (
                "UPGMA constructs a rooted ultrametric tree "
                "through hierarchical clustering and assumes "
                "an approximately constant evolutionary rate.\n\n"
                "Neighbor-Joining reconstructs an unrooted "
                "distance-based tree without requiring an "
                "ultrametric distance matrix.\n\n"
                "The drawing origin of an unrooted tree does not "
                "represent an inferred common ancestor. "
                "Tree rooting must be interpreted separately."
            ),
        )
    )

    return write_report(
        "tree_construction_report.txt",
        create_report(
            "PHYLOGENETIC TREE CONSTRUCTION REPORT",
            sections,
        ),
        "tree_construction",
    )


# ============================================================
# BOOTSTRAP REPORT
# ============================================================


def generate_bootstrap_report(summary):
    """Generate the bootstrap analysis report."""

    bootstrap = summary["bootstrap"]

    replicates = read_table(
        "bootstrap",
        "bootstrap_replicates.csv",
    )

    sections = [
        create_section(
            "BOOTSTRAP REPLICATES",
            format_metrics({
                "Recorded replicates": len(replicates),

                "Mean unique sampled columns":
                    float(
                        replicates["unique_column_count"].mean()
                    ),

                "Mean unique column ratio":
                    f"{replicates['unique_column_ratio'].mean():.4%}",
            }),
        )
    ]

    for method, models in bootstrap.items():

        for model, statistics in models.items():

            sections.append(
                create_section(
                    f"{method.upper()} — {model.upper()}",
                    format_metrics({
                        key.replace("_", " ").title(): value
                        for key, value in statistics.items()
                    }),
                )
            )

    sections.append(
        create_section(
            "BOOTSTRAP INTERPRETATION",
            (
                "Bootstrap support measures the frequency with "
                "which a clade or split is recovered in trees "
                "constructed from resampled alignment columns.\n\n"
                "Higher support indicates greater stability "
                "under the selected resampling procedure. "
                "Bootstrap support is not the probability "
                "that a clade or tree is biologically correct.\n\n"
                "Support must be interpreted with the selected "
                "distance model, reconstruction method and "
                "the limitations of the sampled dataset."
            ),
        )
    )

    return write_report(
        "bootstrap_report.txt",
        create_report(
            "PHYLOGENETIC BOOTSTRAP ANALYSIS REPORT",
            sections,
        ),
        "bootstrap",
    )


# ============================================================
# TREE COMPARISON REPORT
# ============================================================


def generate_tree_comparison_report(summary):
    """Generate the tree topology comparison report."""

    comparison = summary["tree_comparison"]

    pairwise = read_table(
        "comparison",
        "pairwise_tree_comparison.csv",
    )

    sections = [
        create_section(
            "COMPARISON SUMMARY",
            format_metrics({
                key.replace("_", " ").title(): value
                for key, value in comparison.items()
            }),
        )
    ]

    for index, row in pairwise.iterrows():

        sections.append(
            create_section(
                f"TREE COMPARISON {index + 1}",
                format_metrics({
                    "Tree A": row["tree_a"],
                    "Tree B": row["tree_b"],
                    "Shared splits": row["shared_split_count"],
                    "RF distance": row["rf_distance"],
                    "Normalized RF": row["normalized_rf"],
                    "Jaccard similarity": row["jaccard_similarity"],
                    "Patristic correlation": row["pearson_correlation"],
                    "RMSE": row["rmse"],
                    "MAE": row["mae"],
                    "Identical topology": row["identical_topology"],
                }),
            )
        )

    fit = read_table(
        "comparison",
        "tree_distance_fit.csv",
    )

    for _, row in fit.iterrows():

        sections.append(
            create_section(
                f"DISTANCE FIT — {row['tree_id']}",
                format_metrics({
                    "Pearson correlation": row["pearson_correlation"],
                    "RMSE": row["rmse"],
                    "MAE": row["mae"],
                    "Negative distance pairs":
                        row["negative_patristic_pairs"],
                }),
            )
        )

    grouping = read_table(
        "comparison",
        "variant_grouping.csv",
    )

    sections.append(
        create_section(
            "VARIANT GROUPING",
            format_table(
                grouping,
                [
                    "tree_id",
                    "variant",
                    "genome_count",
                    "exclusive_group",
                ],
            ),
        )
    )

    sections.append(
        create_section(
            "COMPARISON INTERPRETATION",
            (
                "Robinson-Foulds distance describes topological "
                "differences between trees.\n"
                "Jaccard similarity quantifies the overlap of "
                "their informative split sets.\n"
                "Patristic distance is the sum of branch lengths "
                "along the path connecting two terminal nodes.\n"
                "Lower RMSE indicates better agreement with the "
                "observed distance matrix, but does not independently "
                "establish biological superiority."
            ),
        )
    )

    return write_report(
        "tree_comparison_report.txt",
        create_report(
            "PHYLOGENETIC TREE COMPARISON REPORT",
            sections,
        ),
        "comparison",
    )


# ============================================================
# STATISTICS REPORT
# ============================================================


def generate_statistics_report(summary):
    """Generate the consolidated phylogenetic statistics report."""

    reference = read_table(
        "statistics",
        "reference_variant_statistics.csv",
    )

    variants = read_table(
        "statistics",
        "variant_distance_statistics.csv",
    )

    trees = read_table(
        "statistics",
        "tree_statistics.csv",
    )

    sections = []

    for model_summary in (
        summary["distance_model_summaries"]
    ):

        model = model_summary["distance_model"]

        sections.append(
            create_section(
                model.upper(),
                format_metrics({
                    key.replace("_", " ").title(): value
                    for key, value in model_summary.items()
                    if key != "distance_model"
                }),
            )
        )

        selected_reference = reference[
            reference["distance_model"] == model
        ]

        sections.append(
            create_section(
                f"REFERENCE DISTANCES — {model.upper()}",
                format_table(
                    selected_reference,
                    [
                        "variant",
                        "count",
                        "minimum",
                        "maximum",
                        "mean",
                        "standard_deviation",
                    ],
                ),
            )
        )

        selected_variants = variants[
            variants["distance_model"] == model
        ]

        sections.append(
            create_section(
                f"VARIANT DISTANCES — {model.upper()}",
                format_table(
                    selected_variants,
                    [
                        "variant_a",
                        "variant_b",
                        "comparison_type",
                        "count",
                        "mean",
                    ],
                ),
            )
        )

    for _, tree in trees.iterrows():

        sections.append(
            create_section(
                f"TREE STATISTICS — {tree['tree_id']}",
                format_metrics({
                    "Pearson correlation":
                        tree["pearson_correlation"],

                    "RMSE": tree["rmse"],

                    "MAE": tree["mae"],

                    "Mean bootstrap support":
                        f"{tree['mean_bootstrap_support']:.2f}%",

                    "Grouped variants":
                        f"{tree['grouped_variant_count']}/"
                        f"{tree['evaluated_variant_count']}",
                }),
            )
        )

    sections.append(
        create_section(
            "STATISTICAL NOTES",
            (
                "Within-variant statistics exclude "
                "self-comparisons.\n"
                "Between-group statistics include comparisons "
                "involving the reference genome.\n"
                "Mean distances are calculated from the "
                "available unique genome pairs.\n"
                "Results are descriptive and limited to "
                "the selected genome samples."
            ),
        )
    )

    return write_report(
        "statistics_report.txt",
        create_report(
            "PHYLOGENETIC STATISTICS REPORT",
            sections,
        ),
        "statistics",
    )


# ============================================================
# EXPORT AND VISUALIZATION REPORT
# ============================================================


def generate_export_visualization_report(
    export_manifest,
    figure_manifest,
):
    """Generate an inventory of analysis outputs."""

    export_summary = export_manifest["summary"]

    figure_summary = figure_manifest["summary"]

    export_files = "\n".join(
        record["path"]
        for record in export_manifest["files"]
    )

    export_files += (
        "\n" + export_manifest["manifest_path"]
    )

    figure_files = "\n".join(
        record["path"]
        for record in figure_manifest["figures"]
    )

    sections = [
        create_section(
            "EXPORT SUMMARY",
            format_metrics({
                "CSV files": export_summary["csv_file_count"],
                "Newick files": export_summary["newick_file_count"],
                "JSON files": export_summary["json_file_count"],
                "Total exported files":
                    export_summary["exported_file_count"],
            }),
        ),

        create_section(
            "VISUALIZATION SUMMARY",
            format_metrics({
                "Total figures": figure_summary["total_figures"],
                "Figure format": figure_summary["figure_format"],
                "Figure resolution":
                    f"{figure_summary['figure_dpi']} DPI",
            }),
        ),

        create_section(
            "FIGURE CATEGORIES",
            format_metrics(
                figure_summary["category_counts"]
            ),
        ),

        create_section(
            "EXPORTED ANALYSIS FILES",
            export_files,
        ),

        create_section(
            "GENERATED FIGURES",
            figure_files,
        ),
    ]

    return write_report(
        "export_visualization_report.txt",
        create_report(
            "PHYLOGENETIC OUTPUT INVENTORY REPORT",
            sections,
        ),
        "outputs",
    )


# ============================================================
# GENERAL SUMMARY REPORT
# ============================================================


def generate_summary_report(
    summary,
    export_manifest,
    figure_manifest,
):
    """Generate the final scientific analysis summary."""

    statistics = summary["statistics"]

    sections = [
        create_section(
            "GENERAL RESULTS",
            format_metrics({
                key.replace("_", " ").title(): value
                for key, value in statistics.items()
            }),
        )
    ]

    for model in summary["distance_model_summaries"]:

        sections.append(
            create_section(
                model["distance_model"].upper(),
                format_metrics({
                    key.replace("_", " ").title(): value
                    for key, value in model.items()
                    if key != "distance_model"
                }),
            )
        )

    sections.append(
        create_section(
            "GENERATED OUTPUTS",
            format_metrics({
                "Exported files":
                    export_manifest["summary"]["exported_file_count"],

                "Generated figures":
                    figure_manifest["summary"]["total_figures"],
            }),
        )
    )

    sections.append(
        create_section(
            "LIMITATIONS",
            (
                "1. Findings are restricted to the selected "
                "genome dataset.\n\n"

                "2. Pairwise deletion may result in different "
                "numbers of callable positions among genome pairs.\n\n"

                "3. The analyzed distance models simplify "
                "the biological substitution process.\n\n"

                "4. UPGMA assumes approximately constant "
                "evolutionary rates, whereas Neighbor-Joining "
                "does not require ultrametric distances.\n\n"

                "5. Bootstrap estimates are conditional on the "
                "alignment, resampling scheme and selected methods.\n\n"

                "6. Tree topology, genetic distance and bootstrap "
                "support do not independently establish direct "
                "transmission relationships, divergence dates "
                "or functional effects."
            ),
        )
    )

    sections.append(
        create_section(
            "CONCLUSION",
            (
                "The phylogenetic analysis integrates conservation "
                "statistics, genetic distance estimation, "
                "distance-based tree reconstruction, bootstrap "
                "support and comparative statistical analysis.\n\n"

                "The resulting trees and statistical measurements "
                "provide complementary descriptions of genomic "
                "relationships within the analyzed dataset."
            ),
        )
    )

    return write_report(
        "phylogenetic_summary_report.txt",
        create_report(
            "GENERAL PHYLOGENETIC ANALYSIS REPORT",
            sections,
        ),
        "summary",
    )


# ============================================================
# MAIN REPORT GENERATION WORKFLOW
# ============================================================


def generate_phylogenetic_reports():
    """Generate all phylogenetic analysis reports."""

    initialize_phylogenetic_directories()

    required_files = [
        PHYLOGENETIC_SUMMARY_FILE,
        PHYLOGENETIC_EXPORT_MANIFEST,
        PHYLOGENETIC_FIGURE_MANIFEST,
    ]

    for path in required_files:

        if not path.exists():

            raise FileNotFoundError(
                f"Required analysis output not found: {path}"
            )

    summary = read_json(
        PHYLOGENETIC_SUMMARY_FILE
    )

    export_manifest = read_json(
        PHYLOGENETIC_EXPORT_MANIFEST
    )

    figure_manifest = read_json(
        PHYLOGENETIC_FIGURE_MANIFEST
    )

    reports = [
        generate_dataset_report(summary),

        generate_conservation_report(summary),

        generate_genetic_distance_report(summary),

        generate_tree_construction_report(summary),

        generate_bootstrap_report(summary),

        generate_tree_comparison_report(summary),

        generate_statistics_report(summary),

        generate_export_visualization_report(
            export_manifest,
            figure_manifest,
        ),

        generate_summary_report(
            summary,
            export_manifest,
            figure_manifest,
        ),
    ]

    manifest = {
        "summary": {
            "text_report_count": len(reports),
            "json_manifest_count": 1,
            "total_report_files": len(reports) + 1,
        },
        "reports": reports,
    }

    with PHYLOGENETIC_REPORT_MANIFEST.open(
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


def print_report_generation_summary(results):
    """Print the report generation summary."""

    summary = results["summary"]

    print("\nPHYLOGENETIC REPORT GENERATION")
    print("=" * 65)

    print("\nREPORT SUMMARY")
    print("-" * 65)

    print(
        f"Text reports           : "
        f"{summary['text_report_count']}"
    )

    print(
        f"JSON manifests         : "
        f"{summary['json_manifest_count']}"
    )

    print(
        f"Total report files     : "
        f"{summary['total_report_files']}"
    )

    print("\nGENERATED REPORTS")
    print("-" * 65)

    for report in results["reports"]:

        print(f"[REPORT] {report['path']}")

        print(
            f"    Lines: {report['line_count']} | "
            f"Size: {report['size_bytes']} bytes"
        )

    print("\nREPORT MANIFEST")
    print("-" * 65)

    print(PHYLOGENETIC_REPORT_MANIFEST)

    print("=" * 65)

    print(
        "Phylogenetic report generation: SUCCESS"
    )


def main():
    """Run the standalone report generation workflow."""

    results = generate_phylogenetic_reports()

    print_report_generation_summary(results)


if __name__ == "__main__":
    main()