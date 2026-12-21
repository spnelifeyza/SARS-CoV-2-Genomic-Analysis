"""Compare phylogenetic tree topologies and evolutionary distances."""

from itertools import combinations

import numpy as np

from src.config import (
    VARIANTS,
    PHYLOGENETIC_DISTANCE_PRECISION
)

from src.phylogenetic.loader import load_phylogenetic_data

from src.phylogenetic.validator import (
    validate_phylogenetic_input
)

from src.phylogenetic.distance_matrix import (
    analyze_genetic_distances,
    validate_distance_matrix
)

from src.phylogenetic.upgma import analyze_upgma

from src.phylogenetic.neighbor_joining import (
    analyze_neighbor_joining
)


# ============================================================
# CANONICAL BIPARTITION
# ============================================================

def canonical_split(members, all_members):
    """Return a canonical representation of a tree split."""

    members = set(members)

    all_members = set(all_members)

    if not members.issubset(all_members):
        raise ValueError(
            "Invalid split members."
        )

    complement = (
        all_members - members
    )

    left = tuple(sorted(members))

    right = tuple(sorted(complement))

    return min(
        (left, right),
        key=lambda group: (
            len(group),
            group
        )
    )


# ============================================================
# UNROOTED TREE SPLITS
# ============================================================

def extract_unrooted_splits(tree):
    """Extract unique informative unrooted bipartitions."""

    terminal_names = [
        terminal.name
        for terminal in tree.get_terminals()
    ]

    if len(terminal_names) != len(set(terminal_names)):

        raise ValueError(
            "Duplicate tree terminal identifiers."
        )

    all_members = set(terminal_names)

    splits = set()

    for clade in tree.get_nonterminals():

        if clade is tree.root:
            continue

        members = {
            terminal.name
            for terminal in clade.get_terminals()
        }

        complement = (
            all_members - members
        )

        # Exclude trivial splits
        if (
            len(members) < 2
            or len(complement) < 2
        ):
            continue

        split = canonical_split(
            members,
            all_members
        )

        # A set removes duplicate root-edge splits
        splits.add(split)

    return splits


# ============================================================
# TREE TOPOLOGY COMPARISON
# ============================================================

def compare_tree_topologies(tree_a, tree_b):
    """Compare trees using RF distance and split similarity."""

    taxa_a = {
        terminal.name
        for terminal in tree_a.get_terminals()
    }

    taxa_b = {
        terminal.name
        for terminal in tree_b.get_terminals()
    }

    if taxa_a != taxa_b:

        raise ValueError(
            "Trees contain different terminal identifiers."
        )

    splits_a = extract_unrooted_splits(
        tree_a
    )

    splits_b = extract_unrooted_splits(
        tree_b
    )

    shared_splits = (
        splits_a & splits_b
    )

    unique_a = (
        splits_a - splits_b
    )

    unique_b = (
        splits_b - splits_a
    )

    union_splits = (
        splits_a | splits_b
    )

    rf_distance = (
        len(unique_a)
        + len(unique_b)
    )

    maximum_rf = (
        len(splits_a)
        + len(splits_b)
    )

    normalized_rf = (
        rf_distance / maximum_rf
        if maximum_rf else 0.0
    )

    jaccard_similarity = (
        len(shared_splits) / len(union_splits)
        if union_splits else 1.0
    )

    return {
        "split_count_a": len(splits_a),

        "split_count_b": len(splits_b),

        "shared_split_count":
            len(shared_splits),

        "unique_split_count_a":
            len(unique_a),

        "unique_split_count_b":
            len(unique_b),

        "rf_distance": rf_distance,

        "maximum_rf": maximum_rf,

        "normalized_rf": normalized_rf,

        "jaccard_similarity":
            jaccard_similarity,

        "jaccard_distance":
            1.0 - jaccard_similarity,

        "identical_topology":
            rf_distance == 0,

        "shared_splits":
            sorted(shared_splits),

        "unique_splits_a":
            sorted(unique_a),

        "unique_splits_b":
            sorted(unique_b)
    }


# ============================================================
# PATRISTIC DISTANCE MATRIX
# ============================================================

def calculate_patristic_matrix(
    tree,
    sequence_ids
):
    """Calculate pairwise path lengths between tree terminals."""

    sequence_ids = list(sequence_ids)

    terminals = tree.get_terminals()

    terminal_map = {
        terminal.name: terminal
        for terminal in terminals
    }

    if (
        len(terminal_map) != len(terminals)
        or len(set(sequence_ids)) != len(sequence_ids)
        or set(terminal_map) != set(sequence_ids)
    ):

        raise ValueError(
            "Tree terminals and sequence identifiers "
            "do not match."
        )

    sequence_count = len(sequence_ids)

    matrix = np.zeros(
        (sequence_count, sequence_count),
        dtype=np.float64
    )

    for i, j in combinations(
        range(sequence_count),
        2
    ):

        terminal_a = terminal_map[
            sequence_ids[i]
        ]

        terminal_b = terminal_map[
            sequence_ids[j]
        ]

        distance = float(
            tree.distance(
                terminal_a,
                terminal_b
            )
        )

        if not np.isfinite(distance):

            raise ValueError(
                "Non-finite patristic distance."
            )

        matrix[i, j] = distance

        matrix[j, i] = distance

    return matrix


# ============================================================
# DISTANCE MATRIX COMPARISON
# ============================================================

def compare_distance_matrices(
    matrix_a,
    matrix_b
):
    """Compare the upper triangles of two distance matrices."""

    matrix_a = np.asarray(
        matrix_a,
        dtype=np.float64
    )

    matrix_b = np.asarray(
        matrix_b,
        dtype=np.float64
    )

    if (
        matrix_a.ndim != 2
        or matrix_a.shape[0] != matrix_a.shape[1]
        or matrix_a.shape[0] < 2
        or matrix_a.shape != matrix_b.shape
    ):

        raise ValueError(
            "Invalid distance matrix dimensions."
        )

    for matrix in (
        matrix_a,
        matrix_b
    ):

        if not np.all(np.isfinite(matrix)):

            raise ValueError(
                "Non-finite matrix values."
            )

        if not np.allclose(
            matrix,
            matrix.T,
            rtol=0,
            atol=1e-12
        ):

            raise ValueError(
                "Distance matrix is not symmetric."
            )

        if not np.allclose(
            np.diag(matrix),
            0.0,
            rtol=0,
            atol=1e-12
        ):

            raise ValueError(
                "Distance matrix diagonal must be zero."
            )

    upper_indices = np.triu_indices(
        matrix_a.shape[0],
        k=1
    )

    values_a = matrix_a[
        upper_indices
    ]

    values_b = matrix_b[
        upper_indices
    ]

    differences = (
        values_a - values_b
    )

    absolute_differences = (
        np.abs(differences)
    )

    rmse = float(
        np.sqrt(
            np.mean(differences ** 2)
        )
    )

    mae = float(
        np.mean(absolute_differences)
    )

    # Correlation is undefined for constant data
    if (
        len(values_a) < 2
        or np.ptp(values_a) == 0
        or np.ptp(values_b) == 0
    ):

        correlation = None

    else:

        correlation = float(
            np.corrcoef(
                values_a,
                values_b
            )[0, 1]
        )

        if not np.isfinite(correlation):
            correlation = None

        else:
            correlation = float(
                np.clip(
                    correlation,
                    -1.0,
                    1.0
                )
            )

    return {
        "pair_count": len(values_a),

        "pearson_correlation":
            correlation,

        "rmse": rmse,

        "mae": mae,

        "maximum_absolute_difference": float(
            np.max(absolute_differences)
        ),

        "mean_signed_difference": float(
            np.mean(differences)
        ),

        "mean_distance_a": float(
            np.mean(values_a)
        ),

        "mean_distance_b": float(
            np.mean(values_b)
        )
    }


# ============================================================
# VARIANT GROUPING ANALYSIS
# ============================================================

def analyze_variant_grouping(
    tree,
    metadata
):
    """Determine whether variants form exclusive tree splits."""

    required_columns = {
        "Sequence_ID",
        "Variant"
    }

    if not required_columns.issubset(
        metadata.columns
    ):

        raise ValueError(
            "Required metadata columns are missing."
        )

    if metadata["Sequence_ID"].duplicated().any():

        raise ValueError(
            "Duplicate metadata sequence identifiers."
        )

    all_members = {
        terminal.name
        for terminal in tree.get_terminals()
    }

    metadata_ids = set(
        metadata["Sequence_ID"]
    )

    if metadata_ids != all_members:

        raise ValueError(
            "Metadata and tree terminal identifiers "
            "do not match."
        )

    splits = extract_unrooted_splits(
        tree
    )

    variant_records = []

    normalized_variants = (
        metadata["Variant"]
        .str.strip()
        .str.lower()
    )

    for variant in VARIANTS:

        members = set(
            metadata.loc[
                normalized_variants == variant,
                "Sequence_ID"
            ]
        )

        member_count = len(members)

        complement = (
            all_members - members
        )

        informative = (
            member_count >= 2
            and len(complement) >= 2
        )

        if informative:

            key = canonical_split(
                members,
                all_members
            )

            exclusive_group = key in splits

        else:

            exclusive_group = None

        variant_records.append({
            "variant": variant,

            "genome_count": member_count,

            "informative": informative,

            "exclusive_group":
                exclusive_group,

            "members": sorted(members)
        })

    return variant_records


# ============================================================
# REFERENCE TREE COLLECTION
# ============================================================

def collect_comparison_trees(
    upgma_results,
    nj_results
):
    """Collect trees using unique method-model identifiers."""

    trees = {}

    for method, results in (
        ("upgma", upgma_results),
        ("neighbor_joining", nj_results)
    ):

        for model, tree in (
            results["trees"].items()
        ):

            tree_id = f"{method}_{model}"

            trees[tree_id] = {
                "method": method,

                "distance_model": model,

                "tree": tree
            }

    return trees


# ============================================================
# MAIN TREE COMPARISON
# ============================================================

def analyze_tree_comparison(
    data,
    distance_results,
    upgma_results,
    nj_results
):
    """Compare all phylogenetic trees and their distance fit."""

    sequence_ids = list(
        distance_results["sequence_ids"]
    )

    if (
        list(upgma_results["sequence_ids"])
        != sequence_ids
        or list(nj_results["sequence_ids"])
        != sequence_ids
    ):

        raise ValueError(
            "Tree sequence order mismatch."
        )

    trees = collect_comparison_trees(
        upgma_results,
        nj_results
    )

    tree_ids = list(trees)

    tree_count = len(tree_ids)

    if tree_count < 2:

        raise ValueError(
            "At least two trees are required."
        )

    patristic_matrices = {}

    tree_fit_records = []

    variant_group_records = []

    comparison_records = []

    # ========================================================
    # Calculate patristic distances and tree fit
    # ========================================================

    for tree_id, tree_info in trees.items():

        tree = tree_info["tree"]

        model = tree_info["distance_model"]

        patristic_matrix = (
            calculate_patristic_matrix(
                tree,
                sequence_ids
            )
        )

        patristic_matrices[tree_id] = (
            patristic_matrix
        )

        original_matrix = (
            distance_results["distance_matrices"][model]
        )

        passed, errors = validate_distance_matrix(
            original_matrix
        )

        if not passed:

            raise ValueError(
                "Invalid original distance matrix:\n"
                + "\n".join(errors)
            )

        fit = compare_distance_matrices(
            patristic_matrix,
            original_matrix
        )

        fit.update({
            "tree_id": tree_id,

            "method": tree_info["method"],

            "distance_model": model,

            "negative_patristic_pairs": int(
                np.count_nonzero(
                    patristic_matrix[
                        np.triu_indices(
                            len(sequence_ids),
                            k=1
                        )
                    ] < 0
                )
            )
        })

        tree_fit_records.append(fit)

        # Variant group analysis
        group_records = (
            analyze_variant_grouping(
                tree,
                data["metadata"]
            )
        )

        for record in group_records:

            record.update({
                "tree_id": tree_id,

                "method":
                    tree_info["method"],

                "distance_model":
                    model
            })

        variant_group_records.extend(
            group_records
        )

    # ========================================================
    # Initialize comparison matrices
    # ========================================================

    rf_matrix = np.zeros(
        (tree_count, tree_count),
        dtype=np.int64
    )

    normalized_rf_matrix = np.zeros(
        (tree_count, tree_count),
        dtype=np.float64
    )

    topology_similarity_matrix = np.eye(
        tree_count,
        dtype=np.float64
    )

    # ========================================================
    # Compare unique tree pairs
    # ========================================================

    for i, j in combinations(
        range(tree_count),
        2
    ):

        tree_id_a = tree_ids[i]

        tree_id_b = tree_ids[j]

        tree_a = trees[tree_id_a]["tree"]

        tree_b = trees[tree_id_b]["tree"]

        # Topological comparison
        topology = compare_tree_topologies(
            tree_a,
            tree_b
        )

        # Branch distance comparison
        distance_comparison = (
            compare_distance_matrices(
                patristic_matrices[tree_id_a],
                patristic_matrices[tree_id_b]
            )
        )

        comparison = {
            "tree_a": tree_id_a,

            "tree_b": tree_id_b,

            **topology,

            **distance_comparison
        }

        comparison_records.append(
            comparison
        )

        rf_matrix[i, j] = (
            topology["rf_distance"]
        )

        rf_matrix[j, i] = rf_matrix[i, j]

        normalized_rf_matrix[i, j] = (
            topology["normalized_rf"]
        )

        normalized_rf_matrix[j, i] = (
            normalized_rf_matrix[i, j]
        )

        topology_similarity_matrix[i, j] = (
            topology["jaccard_similarity"]
        )

        topology_similarity_matrix[j, i] = (
            topology_similarity_matrix[i, j]
        )

    # ========================================================
    # Overall comparison summary
    # ========================================================

    summary = {
        "tree_count": tree_count,

        "sequence_count": len(sequence_ids),

        "comparison_count":
            len(comparison_records),

        "tree_fit_count":
            len(tree_fit_records),

        "variant_group_record_count":
            len(variant_group_records),

        "identical_topology_pairs": sum(
            record["identical_topology"]
            for record in comparison_records
        ),

        "minimum_rf_distance": min(
            record["rf_distance"]
            for record in comparison_records
        ),

        "maximum_rf_distance": max(
            record["rf_distance"]
            for record in comparison_records
        )
    }

    return {
        "sequence_ids": sequence_ids,

        "tree_ids": tree_ids,

        "comparison_records":
            comparison_records,

        "tree_fit_records":
            tree_fit_records,

        "variant_group_records":
            variant_group_records,

        "patristic_matrices":
            patristic_matrices,

        "rf_matrix": rf_matrix,

        "normalized_rf_matrix":
            normalized_rf_matrix,

        "topology_similarity_matrix":
            topology_similarity_matrix,

        "summary": summary
    }


# ============================================================
# TREE COMPARISON REPORT
# ============================================================

def print_tree_comparison_report(results):
    """Print phylogenetic tree comparison results."""

    summary = results["summary"]

    precision = PHYLOGENETIC_DISTANCE_PRECISION

    print("\nPHYLOGENETIC TREE COMPARISON REPORT")
    print("=" * 65)

    print("\nCOMPARISON SUMMARY")
    print("-" * 65)

    print(
        f"Total trees             : "
        f"{summary['tree_count']}"
    )

    print(
        f"Total sequences         : "
        f"{summary['sequence_count']}"
    )

    print(
        f"Tree comparisons        : "
        f"{summary['comparison_count']}"
    )

    print(
        f"Tree fit records        : "
        f"{summary['tree_fit_count']}"
    )

    print(
        f"Variant group records   : "
        f"{summary['variant_group_record_count']}"
    )

    print(
        f"Identical topology pairs: "
        f"{summary['identical_topology_pairs']}"
    )

    print(
        f"Minimum RF distance     : "
        f"{summary['minimum_rf_distance']}"
    )

    print(
        f"Maximum RF distance     : "
        f"{summary['maximum_rf_distance']}"
    )

    # Topology comparisons
    print("\nPAIRWISE TREE COMPARISON")
    print("-" * 65)

    for index, record in enumerate(
        results["comparison_records"],
        start=1
    ):

        print(f"\nComparison {index}")

        print(f"Tree A: {record['tree_a']}")

        print(f"Tree B: {record['tree_b']}")

        print(
            f"Shared splits           : "
            f"{record['shared_split_count']}"
        )

        print(
            f"RF distance             : "
            f"{record['rf_distance']}"
        )

        print(
            f"Normalized RF           : "
            f"{record['normalized_rf']:.6f}"
        )

        print(
            f"Jaccard similarity      : "
            f"{record['jaccard_similarity']:.6f}"
        )

        correlation = record["pearson_correlation"]

        correlation_text = (
            f"{correlation:.6f}"
            if correlation is not None
            else "N/A"
        )

        print(
            f"Patristic correlation   : "
            f"{correlation_text}"
        )

        print(
            f"RMSE                    : "
            f"{record['rmse']:.{precision}f}"
        )

        print(
            f"Identical topology      : "
            f"{record['identical_topology']}"
        )

    # Tree fit against genetic distance matrices
    print("\nTREE DISTANCE FIT")
    print("-" * 65)

    for record in results["tree_fit_records"]:

        print(f"\n{record['tree_id']}")

        correlation = record["pearson_correlation"]

        correlation_text = (
            f"{correlation:.6f}"
            if correlation is not None
            else "N/A"
        )

        print(
            f"Pearson correlation     : "
            f"{correlation_text}"
        )

        print(
            f"RMSE                    : "
            f"{record['rmse']:.{precision}f}"
        )

        print(
            f"MAE                     : "
            f"{record['mae']:.{precision}f}"
        )

        print(
            f"Negative distance pairs : "
            f"{record['negative_patristic_pairs']}"
        )

    # Variant grouping
    print("\nVARIANT GROUPING")
    print("-" * 65)

    for tree_id in results["tree_ids"]:

        print(f"\n{tree_id}")

        for record in (
            results["variant_group_records"]
        ):

            if record["tree_id"] != tree_id:

                continue

            if record["exclusive_group"] is None:

                status = "NOT INFORMATIVE"

            elif record["exclusive_group"]:

                status = "GROUPED"

            else:

                status = "NOT GROUPED"

            print(
                f"{record['variant'].capitalize():<15}: "
                f"{status} "
                f"({record['genome_count']} genomes)"
            )

    print("=" * 65)
    print("Tree comparison analysis: SUCCESS")


# ============================================================
# STANDALONE EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        data = load_phylogenetic_data()

        passed, errors = (
            validate_phylogenetic_input(data)
        )

        if not passed:

            raise ValueError(
                "Input validation failed:\n"
                + "\n".join(errors)
            )

        distance_results = (
            analyze_genetic_distances(data)
        )

        upgma_results = (
            analyze_upgma(
                distance_results
            )
        )

        nj_results = (
            analyze_neighbor_joining(
                distance_results
            )
        )

        results = analyze_tree_comparison(
            data,
            distance_results,
            upgma_results,
            nj_results
        )

        print_tree_comparison_report(
            results
        )

    except (OSError, ValueError) as error:

        print(
            f"\nTree comparison analysis failed: {error}"
        )

        raise SystemExit(1)