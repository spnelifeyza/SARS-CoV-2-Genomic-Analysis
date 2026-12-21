"""
Phylogenetic analysis exporter.

Exports statistical tables, genetic distance matrices,
phylogenetic trees, bootstrap results and analysis summaries.
"""

import json
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

from src.config import (
    BASE_DIR,
    PHYLOGENETIC_TABLE_SUBDIRS,
    PHYLOGENETIC_TREES_DIR,
    PHYLOGENETIC_CSV_ENCODING,
    PHYLOGENETIC_JSON_ENCODING,
    PHYLOGENETIC_JSON_INDENT,
    PHYLOGENETIC_NEWICK_EXTENSION,
    PHYLOGENETIC_SUMMARY_FILE,
    PHYLOGENETIC_EXPORT_MANIFEST,
    initialize_phylogenetic_directories,
)


def make_json_serializable(value):
    """Convert numerical and collection objects to JSON-safe values."""

    if isinstance(value, np.ndarray):
        return make_json_serializable(value.tolist())

    if isinstance(value, np.generic):
        return make_json_serializable(value.item())

    if isinstance(value, Path):
        return str(value)

    if isinstance(value, dict):
        return {
            str(key): make_json_serializable(item)
            for key, item in value.items()
        }

    if isinstance(value, (set, frozenset)):
        return [
            make_json_serializable(item)
            for item in sorted(value, key=str)
        ]

    if isinstance(value, (list, tuple)):
        return [
            make_json_serializable(item)
            for item in value
        ]

    if isinstance(value, float) and not np.isfinite(value):
        return None

    return value


def get_relative_path(path):
    """Return a project-relative output path."""

    return Path(path).resolve().relative_to(
        Path(BASE_DIR).resolve()
    ).as_posix()


def serialize_csv_value(value):
    """Convert nested record values to CSV-compatible values."""

    value = make_json_serializable(value)

    if isinstance(value, (dict, list)):
        return json.dumps(value, ensure_ascii=False)

    return value


def export_records(records, output_path, category):
    """Export a collection of records to a CSV file."""

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    normalized_records = [
        {
            key: serialize_csv_value(value)
            for key, value in record.items()
        }
        for record in records
    ]

    dataframe = pd.DataFrame(normalized_records)

    dataframe.to_csv(
        output_path,
        index=False,
        encoding=PHYLOGENETIC_CSV_ENCODING,
    )

    return {
        "filename": output_path.name,
        "path": get_relative_path(output_path),
        "category": category,
        "file_type": "csv",
        "row_count": len(dataframe),
        "column_count": len(dataframe.columns),
        "size_bytes": output_path.stat().st_size,
    }


def export_matrix(
    matrix,
    labels,
    output_path,
    category,
    index_label="Sequence_ID",
):
    """Export a labelled numerical matrix to CSV."""

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    matrix = np.asarray(matrix)

    expected_shape = (len(labels), len(labels))

    if matrix.shape != expected_shape:
        raise ValueError(
            f"Invalid matrix shape for {output_path.name}: "
            f"{matrix.shape}, expected {expected_shape}"
        )

    dataframe = pd.DataFrame(
        matrix,
        index=labels,
        columns=labels,
    )

    dataframe.to_csv(
        output_path,
        index=True,
        index_label=index_label,
        encoding=PHYLOGENETIC_CSV_ENCODING,
    )

    return {
        "filename": output_path.name,
        "path": get_relative_path(output_path),
        "category": category,
        "file_type": "csv",
        "row_count": matrix.shape[0],
        "column_count": matrix.shape[1],
        "size_bytes": output_path.stat().st_size,
    }


def export_json(data, output_path, category):
    """Export structured analysis results to JSON."""

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open(
        "w",
        encoding=PHYLOGENETIC_JSON_ENCODING,
    ) as file:

        json.dump(
            make_json_serializable(data),
            file,
            ensure_ascii=False,
            indent=PHYLOGENETIC_JSON_INDENT,
            allow_nan=False,
        )

    return {
        "filename": output_path.name,
        "path": get_relative_path(output_path),
        "category": category,
        "file_type": "json",
        "size_bytes": output_path.stat().st_size,
    }


def export_newick_tree(
    tree,
    tree_id,
    method,
    distance_model,
    bootstrap_supported=False,
):
    """Export a phylogenetic tree to Newick format."""

    suffix = "_bootstrap" if bootstrap_supported else ""

    filename = (
        f"{tree_id}{suffix}"
        f"{PHYLOGENETIC_NEWICK_EXTENSION}"
    )

    output_path = PHYLOGENETIC_TREES_DIR / filename

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    export_tree = deepcopy(tree)

    # Prevent internal node names from interfering with
    # numerical bootstrap confidence labels in Newick format.
    if bootstrap_supported:

        for clade in export_tree.get_nonterminals():

            if clade.confidence is not None:
                clade.name = None

    Phylo.write(
        export_tree,
        str(output_path),
        "newick",
        format_branch_length="%.12f",
        format_confidence="%.6f",
    )

    exported_tree = Phylo.read(
        str(output_path),
        "newick",
    )

    original_terminals = {
        terminal.name
        for terminal in tree.get_terminals()
    }

    exported_terminals = {
        terminal.name
        for terminal in exported_tree.get_terminals()
    }

    if original_terminals != exported_terminals:
        raise ValueError(
            f"Exported tree terminal mismatch: {filename}"
        )

    original_support_count = sum(
        clade.confidence is not None
        for clade in export_tree.get_nonterminals()
    )

    exported_support_count = sum(
        clade.confidence is not None
        for clade in exported_tree.get_nonterminals()
    )

    if bootstrap_supported:

        if original_support_count != exported_support_count:
            raise ValueError(
                f"Bootstrap support export mismatch: {filename}"
            )

        original_supports = sorted(
            float(clade.confidence)
            for clade in export_tree.get_nonterminals()
            if clade.confidence is not None
        )

        exported_supports = sorted(
            float(clade.confidence)
            for clade in exported_tree.get_nonterminals()
            if clade.confidence is not None
        )

        if not np.allclose(
            original_supports,
            exported_supports,
            rtol=0,
            atol=0.000001,
        ):
            raise ValueError(
                f"Bootstrap support value mismatch: {filename}"
            )

    return {
        "filename": filename,
        "path": get_relative_path(output_path),
        "category": "trees",
        "file_type": "newick",
        "tree_id": tree_id,
        "method": method,
        "distance_model": distance_model,
        "rooted": bool(tree.rooted),
        "bootstrap_supported": bootstrap_supported,
        "terminal_count": len(tree.get_terminals()),
        "internal_node_count": len(tree.get_nonterminals()),
        "support_count": original_support_count,
        "size_bytes": output_path.stat().st_size,
    }


def export_conservation_results(results):
    """Export conserved region analysis tables."""

    directory = PHYLOGENETIC_TABLE_SUBDIRS["conservation"]

    table_mapping = {
        "site_conservation": "site_conservation.csv",
        "conserved_regions": "conserved_regions.csv",
        "window_conservation": "window_conservation.csv",
    }

    return [
        export_records(
            results[key],
            directory / filename,
            "conservation",
        )
        for key, filename in table_mapping.items()
    ]


def export_distance_results(results):
    """Export genetic distance and callability matrices."""

    directory = PHYLOGENETIC_TABLE_SUBDIRS["distance_matrix"]

    sequence_ids = results["sequence_ids"]

    exports = [
        export_records(
            results["pairwise_records"],
            directory / "pairwise_genetic_distances.csv",
            "distance_matrix",
        )
    ]

    for model, matrix in results["distance_matrices"].items():

        exports.append(
            export_matrix(
                matrix,
                sequence_ids,
                directory / f"{model}_matrix.csv",
                "distance_matrix",
            )
        )

    exports.append(
        export_matrix(
            results["callable_count_matrix"],
            sequence_ids,
            directory / "callable_count_matrix.csv",
            "distance_matrix",
        )
    )

    exports.append(
        export_matrix(
            results["callable_ratio_matrix"],
            sequence_ids,
            directory / "callable_ratio_matrix.csv",
            "distance_matrix",
        )
    )

    return exports


def export_tree_results(upgma_results, nj_results):
    """Export original trees and tree construction histories."""

    exports = []

    history_directory = (
        PHYLOGENETIC_TABLE_SUBDIRS["comparison"]
        / "construction"
    )

    methods = {
        "upgma": upgma_results,
        "neighbor_joining": nj_results,
    }

    for method, results in methods.items():

        for model, tree in results["trees"].items():

            tree_id = f"{method}_{model}"

            exports.append(
                export_newick_tree(
                    tree,
                    tree_id,
                    method,
                    model,
                )
            )

            exports.append(
                export_records(
                    results["merge_history"][model],
                    history_directory
                    / f"{tree_id}_construction_history.csv",
                    "construction",
                )
            )

    return exports


def export_bootstrap_results(results):
    """Export bootstrap statistics and supported trees."""

    directory = PHYLOGENETIC_TABLE_SUBDIRS["bootstrap"]

    exports = [
        export_records(
            results["replicate_records"],
            directory / "bootstrap_replicates.csv",
            "bootstrap",
        ),
        export_records(
            results["support_records"],
            directory / "bootstrap_support.csv",
            "bootstrap",
        ),
    ]

    for method, model_trees in results["trees"].items():

        for model, tree in model_trees.items():

            tree_id = f"{method}_{model}"

            exports.append(
                export_newick_tree(
                    tree,
                    tree_id,
                    method,
                    model,
                    bootstrap_supported=True,
                )
            )

    return exports


def export_comparison_results(results):
    """Export tree comparison tables and matrices."""

    directory = PHYLOGENETIC_TABLE_SUBDIRS["comparison"]

    exports = []

    table_mapping = {
        "comparison_records": "pairwise_tree_comparison.csv",
        "tree_fit_records": "tree_distance_fit.csv",
        "variant_group_records": "variant_grouping.csv",
    }

    for key, filename in table_mapping.items():

        exports.append(
            export_records(
                results[key],
                directory / filename,
                "comparison",
            )
        )

    for tree_id, matrix in results["patristic_matrices"].items():

        exports.append(
            export_matrix(
                matrix,
                results["sequence_ids"],
                directory / f"{tree_id}_patristic_matrix.csv",
                "comparison",
            )
        )

    matrix_mapping = {
        "rf_matrix": "robinson_foulds_matrix.csv",
        "normalized_rf_matrix": "normalized_rf_matrix.csv",
        "topology_similarity_matrix": "topology_similarity_matrix.csv",
    }

    for key, filename in matrix_mapping.items():

        exports.append(
            export_matrix(
                results[key],
                results["tree_ids"],
                directory / filename,
                "comparison",
                index_label="Tree_ID",
            )
        )

    return exports


def export_statistics_results(results):
    """Export consolidated statistical analysis tables."""

    directory = PHYLOGENETIC_TABLE_SUBDIRS["statistics"]

    table_mapping = {
        "variant_distance_records": "variant_distance_statistics.csv",
        "reference_distance_records": "reference_distances.csv",
        "reference_variant_records": "reference_variant_statistics.csv",
        "tree_statistics_records": "tree_statistics.csv",
        "model_summaries": "distance_model_summary.csv",
    }

    return [
        export_records(
            results[key],
            directory / filename,
            "statistics",
        )
        for key, filename in table_mapping.items()
    ]


def export_phylogenetic_results(
    conservation_results,
    distance_results,
    upgma_results,
    nj_results,
    bootstrap_results,
    comparison_results,
    statistics_results,
):
    """Export all phylogenetic analysis outputs."""

    initialize_phylogenetic_directories()

    exports = []

    exports.extend(
        export_conservation_results(conservation_results)
    )

    exports.extend(
        export_distance_results(distance_results)
    )

    exports.extend(
        export_tree_results(upgma_results, nj_results)
    )

    exports.extend(
        export_bootstrap_results(bootstrap_results)
    )

    exports.extend(
        export_comparison_results(comparison_results)
    )

    exports.extend(
        export_statistics_results(statistics_results)
    )

    analysis_summary = {
        "conservation": conservation_results["summary"],
        "genetic_distance": distance_results["summary"],
        "upgma": upgma_results["summary"],
        "neighbor_joining": nj_results["summary"],
        "bootstrap": bootstrap_results["summary"],
        "tree_comparison": comparison_results["summary"],
        "statistics": statistics_results["summary"],
        "distance_model_summaries": (
            statistics_results["model_summaries"]
        ),
    }

    exports.append(
        export_json(
            analysis_summary,
            PHYLOGENETIC_SUMMARY_FILE,
            "summary",
        )
    )

    csv_count = sum(
        record["file_type"] == "csv"
        for record in exports
    )

    tree_count = sum(
        record["file_type"] == "newick"
        for record in exports
    )

    category_counts = {}

    for record in exports:

        category = record["category"]

        category_counts[category] = (
            category_counts.get(category, 0) + 1
        )

    export_summary = {
        "csv_file_count": csv_count,
        "newick_file_count": tree_count,
        "json_file_count": 2,
        "exported_file_count": len(exports) + 1,
        "category_counts": {
            **category_counts,
            "manifest": 1,
        },
    }

    manifest = {
        "summary": export_summary,
        "manifest_path": get_relative_path(
            PHYLOGENETIC_EXPORT_MANIFEST
        ),
        "files": exports,
    }

    manifest_record = export_json(
        manifest,
        PHYLOGENETIC_EXPORT_MANIFEST,
        "manifest",
    )

    return {
        "files": exports + [manifest_record],
        "summary": export_summary,
        "manifest_path": str(PHYLOGENETIC_EXPORT_MANIFEST),
    }


def print_export_report(results):
    """Print a summary of exported analysis files."""

    summary = results["summary"]

    print("\nPHYLOGENETIC EXPORT REPORT")
    print("=" * 65)

    print("\nEXPORT SUMMARY")
    print("-" * 65)

    print(
        f"CSV files              : "
        f"{summary['csv_file_count']}"
    )

    print(
        f"Newick tree files      : "
        f"{summary['newick_file_count']}"
    )

    print(
        f"JSON files             : "
        f"{summary['json_file_count']}"
    )

    print(
        f"Total exported files   : "
        f"{summary['exported_file_count']}"
    )

    print("\nCATEGORY SUMMARY")
    print("-" * 65)

    for category, count in summary["category_counts"].items():

        print(f"{category:23s}: {count}")

    print("\nEXPORTED FILES")
    print("-" * 65)

    for record in results["files"]:

        print(f"[{record['file_type'].upper()}] {record['path']}")

        if record["file_type"] == "csv":

            print(
                f"    Rows: {record['row_count']} | "
                f"Columns: {record['column_count']}"
            )

        elif record["file_type"] == "newick":

            print(
                f"    Terminals: {record['terminal_count']} | "
                f"Bootstrap: {record['bootstrap_supported']}"
            )

    print("\nMANIFEST")
    print("-" * 65)

    print(results["manifest_path"])

    print("=" * 65)
    print("Phylogenetic result export: SUCCESS")


def main():
    """Run the standalone phylogenetic export workflow."""

    from src.phylogenetic.loader import load_phylogenetic_data
    from src.phylogenetic.validator import validate_phylogenetic_input
    from src.phylogenetic.conserved_regions import analyze_conserved_regions
    from src.phylogenetic.distance_matrix import analyze_genetic_distances
    from src.phylogenetic.upgma import analyze_upgma
    from src.phylogenetic.neighbor_joining import analyze_neighbor_joining

    from src.phylogenetic.bootstrap import (
        analyze_bootstrap,
        print_bootstrap_progress,
    )

    from src.phylogenetic.tree_comparator import (
        analyze_tree_comparison,
    )

    from src.phylogenetic.statistics import (
        analyze_phylogenetic_statistics,
    )

    data = load_phylogenetic_data()

    is_valid, errors = validate_phylogenetic_input(data)

    if not is_valid:
        raise ValueError(
            f"Phylogenetic validation failed: {errors}"
        )

    conservation_results = analyze_conserved_regions(data)

    distance_results = analyze_genetic_distances(data)

    upgma_results = analyze_upgma(distance_results)

    nj_results = analyze_neighbor_joining(distance_results)

    print("\nStarting bootstrap analysis...\n")

    bootstrap_results = analyze_bootstrap(
        data,
        upgma_results,
        nj_results,
        progress_callback=print_bootstrap_progress,
    )

    comparison_results = analyze_tree_comparison(
        data,
        distance_results,
        upgma_results,
        nj_results,
    )

    statistics_results = analyze_phylogenetic_statistics(
        data,
        conservation_results,
        distance_results,
        upgma_results,
        nj_results,
        bootstrap_results,
        comparison_results,
    )

    export_results = export_phylogenetic_results(
        conservation_results,
        distance_results,
        upgma_results,
        nj_results,
        bootstrap_results,
        comparison_results,
        statistics_results,
    )

    print_export_report(export_results)


if __name__ == "__main__":
    main()