
"""
Statistical analysis of phylogenetic results.

Summarizes genetic distances, variant relationships,
conservation, tree performance and bootstrap support.
"""

from itertools import combinations_with_replacement

import numpy as np

from src.config import VARIANT_ORDER


def calculate_descriptive_statistics(values):
    """Calculate descriptive statistics for numerical values."""

    values = np.asarray(values, dtype=float)

    if values.size == 0:
        return {
            "count": 0,
            "minimum": None,
            "maximum": None,
            "mean": None,
            "median": None,
            "standard_deviation": None,
        }

    if not np.isfinite(values).all():
        raise ValueError("Non-finite statistical values detected.")

    return {
        "count": int(values.size),
        "minimum": float(np.min(values)),
        "maximum": float(np.max(values)),
        "mean": float(np.mean(values)),
        "median": float(np.median(values)),
        "standard_deviation": float(np.std(values)),
    }


def build_variant_mapping(data):
    """Map sequence identifiers to normalized variant names."""

    metadata = data["metadata"]

    return {
        str(row["Sequence_ID"]): str(row["Variant"]).strip().lower()
        for _, row in metadata.iterrows()
    }


def calculate_variant_distance_statistics(data, distance_results):
    """Calculate within-group and between-group distances."""

    sequence_ids = distance_results["sequence_ids"]
    matrices = distance_results["distance_matrices"]

    variant_mapping = build_variant_mapping(data)

    variant_groups = {
        variant: [
            index
            for index, sequence_id in enumerate(sequence_ids)
            if variant_mapping[sequence_id] == variant
        ]
        for variant in VARIANT_ORDER
    }

    records = []

    for model, matrix in matrices.items():

        matrix = np.asarray(matrix, dtype=float)

        for variant_a, variant_b in combinations_with_replacement(
            VARIANT_ORDER, 2
        ):

            indices_a = variant_groups[variant_a]
            indices_b = variant_groups[variant_b]

            if variant_a == variant_b:

                distances = [
                    matrix[i, j]
                    for position, i in enumerate(indices_a)
                    for j in indices_a[position + 1:]
                ]

                comparison_type = "within_variant"

            else:

                distances = [
                    matrix[i, j]
                    for i in indices_a
                    for j in indices_b
                ]

                comparison_type = "between_variants"

            if not distances:
                continue

            statistics = calculate_descriptive_statistics(distances)

            records.append({
                "distance_model": model,
                "variant_a": variant_a,
                "variant_b": variant_b,
                "comparison_type": comparison_type,
                "genome_count_a": len(indices_a),
                "genome_count_b": len(indices_b),
                **statistics,
            })

    return records


def calculate_reference_distance_statistics(data, distance_results):
    """Calculate genetic distance between each query and reference."""

    sequence_ids = distance_results["sequence_ids"]
    matrices = distance_results["distance_matrices"]

    variant_mapping = build_variant_mapping(data)

    reference_id = data["reference"].id
    reference_index = sequence_ids.index(reference_id)

    records = []

    for model, matrix in matrices.items():

        for index, sequence_id in enumerate(sequence_ids):

            if sequence_id == reference_id:
                continue

            records.append({
                "sequence_id": sequence_id,
                "variant": variant_mapping[sequence_id],
                "reference_id": reference_id,
                "distance_model": model,
                "genetic_distance": float(
                    matrix[reference_index, index]
                ),
            })

    return records


def summarize_reference_distances(reference_records):
    """Summarize reference distances for each variant and model."""

    models = list(dict.fromkeys(
        record["distance_model"]
        for record in reference_records
    ))

    records = []

    for model in models:

        for variant in VARIANT_ORDER:

            if variant == "reference":
                continue

            distances = [
                record["genetic_distance"]
                for record in reference_records
                if record["distance_model"] == model
                and record["variant"] == variant
            ]

            if not distances:
                continue

            statistics = calculate_descriptive_statistics(distances)

            records.append({
                "distance_model": model,
                "variant": variant,
                **statistics,
            })

    return records


def calculate_tree_statistics(
    upgma_results,
    nj_results,
    bootstrap_results,
    comparison_results,
):
    """Combine tree structure, distance fit and bootstrap statistics."""

    tree_methods = {
        "upgma": upgma_results,
        "neighbor_joining": nj_results,
    }

    records = []

    for fit in comparison_results["tree_fit_records"]:

        tree_id = fit["tree_id"]
        method = fit["method"]
        model = fit["distance_model"]

        structure = tree_methods[method]["summary"][model]
        support = bootstrap_results["summary"][method][model]

        grouping_records = [
            record
            for record in comparison_results["variant_group_records"]
            if record["tree_id"] == tree_id
            and record["informative"]
        ]

        grouped_variants = sum(
            bool(record["exclusive_group"])
            for record in grouping_records
        )

        records.append({
            "tree_id": tree_id,
            "method": method,
            "distance_model": model,
            "rooted": structure["rooted"],
            "terminal_count": structure["terminal_count"],
            "internal_node_count": structure["internal_node_count"],
            "total_node_count": structure["total_node_count"],
            "branch_count": structure["branch_count"],
            "total_branch_length": structure["total_branch_length"],
            "minimum_branch_length": structure["minimum_branch_length"],
            "maximum_branch_length": structure["maximum_branch_length"],
            "mean_branch_length": structure["mean_branch_length"],
            "zero_length_branches": structure["zero_length_branches"],
            "negative_length_branches": structure.get(
                "negative_length_branches", 0
            ),
            "pearson_correlation": fit["pearson_correlation"],
            "rmse": fit["rmse"],
            "mae": fit["mae"],
            "negative_patristic_pairs": fit["negative_patristic_pairs"],
            "informative_split_count": support["informative_split_count"],
            "minimum_bootstrap_support": support["minimum_support"],
            "maximum_bootstrap_support": support["maximum_support"],
            "mean_bootstrap_support": support["mean_support"],
            "median_bootstrap_support": support["median_support"],
            "full_support_count": support["full_support_count"],
            "support_below_50": support["support_below_50"],
            "support_at_least_70": support["support_at_least_70"],
            "support_at_least_95": support["support_at_least_95"],
            "evaluated_variant_count": len(grouping_records),
            "grouped_variant_count": grouped_variants,
        })

    return records


def build_model_summary(
    distance_results,
    variant_distance_records,
    reference_variant_records,
    tree_records,
):
    """Build a comparative statistical summary for each distance model."""

    summaries = []

    for model in distance_results["distance_matrices"]:

        model_groups = [
            record
            for record in variant_distance_records
            if record["distance_model"] == model
        ]

        within_groups = [
            record for record in model_groups
            if record["comparison_type"] == "within_variant"
        ]

        between_groups = [
            record for record in model_groups
            if record["comparison_type"] == "between_variants"
        ]

        reference_groups = [
            record
            for record in reference_variant_records
            if record["distance_model"] == model
        ]

        model_trees = [
            record for record in tree_records
            if record["distance_model"] == model
        ]

        within_count = sum(
            record["count"] for record in within_groups
        )

        between_count = sum(
            record["count"] for record in between_groups
        )

        within_mean = (
            sum(
                record["mean"] * record["count"]
                for record in within_groups
            ) / within_count
            if within_count else None
        )

        between_mean = (
            sum(
                record["mean"] * record["count"]
                for record in between_groups
            ) / between_count
            if between_count else None
        )

        closest_variant = min(
            reference_groups,
            key=lambda record: record["mean"],
        )

        farthest_variant = max(
            reference_groups,
            key=lambda record: record["mean"],
        )

        best_fit_tree = min(
            model_trees,
            key=lambda record: record["rmse"],
        )

        highest_support_tree = max(
            model_trees,
            key=lambda record: record["mean_bootstrap_support"],
        )

        summaries.append({
            "distance_model": model,
            "within_variant_pair_count": within_count,
            "between_variant_pair_count": between_count,
            "mean_within_variant_distance": within_mean,
            "mean_between_variant_distance": between_mean,
            "closest_variant_to_reference": closest_variant["variant"],
            "closest_mean_reference_distance": closest_variant["mean"],
            "farthest_variant_from_reference": farthest_variant["variant"],
            "farthest_mean_reference_distance": farthest_variant["mean"],
            "best_distance_fit_tree": best_fit_tree["tree_id"],
            "best_distance_fit_rmse": best_fit_tree["rmse"],
            "highest_mean_support_tree": highest_support_tree["tree_id"],
            "highest_mean_bootstrap_support": (
                highest_support_tree["mean_bootstrap_support"]
            ),
        })

    return summaries


def analyze_phylogenetic_statistics(
    data,
    conservation_results,
    distance_results,
    upgma_results,
    nj_results,
    bootstrap_results,
    comparison_results,
):
    """Execute the complete phylogenetic statistical analysis."""

    variant_distance_records = calculate_variant_distance_statistics(
        data, distance_results
    )

    reference_distance_records = calculate_reference_distance_statistics(
        data, distance_results
    )

    reference_variant_records = summarize_reference_distances(
        reference_distance_records
    )

    tree_records = calculate_tree_statistics(
        upgma_results,
        nj_results,
        bootstrap_results,
        comparison_results,
    )

    model_summaries = build_model_summary(
        distance_results,
        variant_distance_records,
        reference_variant_records,
        tree_records,
    )

    sequence_count = len(data["sequences"])
    expected_pair_count = sequence_count * (sequence_count - 1) // 2

    for model_summary in model_summaries:

        observed_pair_count = (
            model_summary["within_variant_pair_count"]
            + model_summary["between_variant_pair_count"]
        )

        if observed_pair_count != expected_pair_count:
            raise ValueError(
                "Variant distance pair count is inconsistent."
            )

    conservation_summary = conservation_results["summary"]

    summary = {
        "sequence_count": sequence_count,
        "reference_count": 1,
        "query_count": len(data["query_sequences"]),
        "alignment_length": distance_results["alignment_length"],
        "distance_model_count": len(
            distance_results["distance_matrices"]
        ),
        "unique_pair_count": expected_pair_count,
        "conserved_site_count": (
            conservation_summary["conserved_site_count"]
        ),
        "variable_site_count": (
            conservation_summary["variable_site_count"]
        ),
        "conserved_region_count": (
            conservation_summary["conserved_region_count"]
        ),
        "mean_conservation": (
            conservation_summary["mean_conservation"]
        ),
        "tree_count": len(tree_records),
        "bootstrap_replicates": (
            bootstrap_results["completed_replicates"]
        ),
        "tree_comparison_count": len(
            comparison_results["comparison_records"]
        ),
        "variant_distance_record_count": len(variant_distance_records),
        "reference_distance_record_count": len(reference_distance_records),
        "reference_variant_record_count": len(reference_variant_records),
        "tree_statistics_record_count": len(tree_records),
    }

    return {
        "variant_distance_records": variant_distance_records,
        "reference_distance_records": reference_distance_records,
        "reference_variant_records": reference_variant_records,
        "tree_statistics_records": tree_records,
        "model_summaries": model_summaries,
        "summary": summary,
    }


def print_statistics_report(results):
    """Print the phylogenetic statistical analysis report."""

    summary = results["summary"]

    print("\nPHYLOGENETIC STATISTICS REPORT")
    print("=" * 65)

    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(f"Total sequences        : {summary['sequence_count']}")
    print(f"Reference sequences    : {summary['reference_count']}")
    print(f"Query sequences        : {summary['query_count']}")
    print(f"Alignment length       : {summary['alignment_length']}")
    print(f"Distance models        : {summary['distance_model_count']}")
    print(f"Unique genome pairs    : {summary['unique_pair_count']}")

    print("\nCONSERVATION SUMMARY")
    print("-" * 65)

    print(f"Conserved sites        : {summary['conserved_site_count']}")
    print(f"Variable sites         : {summary['variable_site_count']}")
    print(f"Conserved regions      : {summary['conserved_region_count']}")
    print(f"Mean conservation      : {summary['mean_conservation']:.4%}")

    for model in results["model_summaries"]:

        print(f"\n{model['distance_model'].upper()}")
        print("-" * 65)

        print(
            f"Within-variant pairs   : "
            f"{model['within_variant_pair_count']}"
        )

        print(
            f"Between-variant pairs  : "
            f"{model['between_variant_pair_count']}"
        )

        print(
            f"Mean within distance   : "
            f"{model['mean_within_variant_distance']:.8f}"
        )

        print(
            f"Mean between distance  : "
            f"{model['mean_between_variant_distance']:.8f}"
        )

        print(
            f"Closest to reference   : "
            f"{model['closest_variant_to_reference'].title()}"
        )

        print(
            f"Closest mean distance  : "
            f"{model['closest_mean_reference_distance']:.8f}"
        )

        print(
            f"Farthest from reference: "
            f"{model['farthest_variant_from_reference'].title()}"
        )

        print(
            f"Farthest mean distance : "
            f"{model['farthest_mean_reference_distance']:.8f}"
        )

        print(
            f"Best distance fit      : "
            f"{model['best_distance_fit_tree']}"
        )

        print(
            f"Best RMSE              : "
            f"{model['best_distance_fit_rmse']:.8f}"
        )

        print(
            f"Highest mean support   : "
            f"{model['highest_mean_support_tree']}"
        )

    print("\nREFERENCE DISTANCE STATISTICS")
    print("-" * 65)

    for record in results["reference_variant_records"]:

        print(
            f"{record['distance_model']:15s} | "
            f"{record['variant'].title():8s} | "
            f"Mean: {record['mean']:.8f}"
        )

    print("\nTREE PERFORMANCE SUMMARY")
    print("-" * 65)

    for tree in results["tree_statistics_records"]:

        print(f"\n{tree['tree_id']}")

        print(
            f"Pearson correlation    : "
            f"{tree['pearson_correlation']:.6f}"
        )

        print(f"RMSE                   : {tree['rmse']:.8f}")
        print(f"MAE                    : {tree['mae']:.8f}")

        print(
            f"Mean bootstrap support : "
            f"{tree['mean_bootstrap_support']:.2f}%"
        )

        print(
            f"Grouped variants       : "
            f"{tree['grouped_variant_count']}/"
            f"{tree['evaluated_variant_count']}"
        )

    print("\nSTATISTICAL RECORD SUMMARY")
    print("-" * 65)

    print(
        f"Variant distance records  : "
        f"{summary['variant_distance_record_count']}"
    )

    print(
        f"Reference distance records: "
        f"{summary['reference_distance_record_count']}"
    )

    print(
        f"Reference variant records : "
        f"{summary['reference_variant_record_count']}"
    )

    print(
        f"Tree statistics records   : "
        f"{summary['tree_statistics_record_count']}"
    )

    print(f"Bootstrap replicates      : {summary['bootstrap_replicates']}")
    print(f"Tree comparisons          : {summary['tree_comparison_count']}")

    print("=" * 65)
    print("Phylogenetic statistical analysis: SUCCESS")


def main():
    """Run the standalone statistical analysis."""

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
    from src.phylogenetic.tree_comparator import analyze_tree_comparison

    data = load_phylogenetic_data()

    is_valid, errors = validate_phylogenetic_input(data)

    if not is_valid:
        raise ValueError(f"Phylogenetic validation failed: {errors}")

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

    results = analyze_phylogenetic_statistics(
        data,
        conservation_results,
        distance_results,
        upgma_results,
        nj_results,
        bootstrap_results,
        comparison_results,
    )

    print_statistics_report(results)


if __name__ == "__main__":
    main()
