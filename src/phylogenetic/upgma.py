"""Construct rooted phylogenetic trees using the UPGMA algorithm."""

from collections import Counter
from math import isfinite

import numpy as np

from Bio.Phylo.BaseTree import Clade, Tree

from src.config import (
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


# ============================================================
# DISTANCE KEY
# ============================================================

def distance_key(cluster_a, cluster_b):
    """Return a symmetric cluster distance key."""

    return tuple(
        sorted((cluster_a, cluster_b))
    )


# ============================================================
# UPGMA TREE CONSTRUCTION
# ============================================================

def build_upgma_tree(sequence_ids, distance_matrix):
    """Construct a rooted phylogenetic tree using UPGMA."""

    distance_matrix = np.asarray(
        distance_matrix,
        dtype=np.float64
    )

    sequence_ids = list(sequence_ids)

    sequence_count = len(sequence_ids)

    passed, errors = validate_distance_matrix(
        distance_matrix
    )

    if not passed:
        raise ValueError(
            "Invalid distance matrix:\n"
            + "\n".join(errors)
        )

    if distance_matrix.shape != (
        sequence_count,
        sequence_count
    ):
        raise ValueError(
            "Sequence count and matrix shape do not match."
        )

    if len(set(sequence_ids)) != sequence_count:
        raise ValueError(
            "Duplicate sequence identifiers detected."
        )

    # Initialize individual clusters
    clusters = {
        i: {
            "clade": Clade(
                name=sequence_id,
                branch_length=0.0
            ),

            "size": 1,

            "height": 0.0,

            "members": [sequence_id]
        }

        for i, sequence_id in enumerate(sequence_ids)
    }

    # Initialize pairwise cluster distances
    distances = {}

    for i in range(sequence_count):

        for j in range(i + 1, sequence_count):

            distances[distance_key(i, j)] = float(
                distance_matrix[i, j]
            )

    merge_history = []

    next_cluster_id = sequence_count

    # Hierarchical clustering
    while len(clusters) > 1:

        # Find the closest pair of clusters
        cluster_a, cluster_b = min(
            distances,
            key=lambda pair: (
                distances[pair],
                pair
            )
        )

        minimum_distance = distances[
            distance_key(cluster_a, cluster_b)
        ]

        left = clusters[cluster_a]
        right = clusters[cluster_b]

        left_size = left["size"]
        right_size = right["size"]

        new_size = left_size + right_size

        # UPGMA parent node height
        new_height = minimum_distance / 2.0

        # Calculate child branch lengths
        left_branch_length = (
            new_height - left["height"]
        )

        right_branch_length = (
            new_height - right["height"]
        )

        if (
            left_branch_length < -1e-12
            or right_branch_length < -1e-12
        ):
            raise ValueError(
                "Negative UPGMA branch length detected."
            )

        # Correct negligible floating-point errors
        left["clade"].branch_length = max(
            left_branch_length,
            0.0
        )

        right["clade"].branch_length = max(
            right_branch_length,
            0.0
        )

        merge_step = len(merge_history) + 1

        new_name = f"UPGMA_{merge_step:03d}"

        # Construct the new internal node
        new_clade = Clade(
            name=new_name,
            branch_length=0.0,
            clades=[
                left["clade"],
                right["clade"]
            ]
        )

        # Calculate distances from the new cluster
        updated_distances = {}

        for cluster_id in clusters:

            if cluster_id in (
                cluster_a,
                cluster_b
            ):
                continue

            distance_a = distances[
                distance_key(cluster_a, cluster_id)
            ]

            distance_b = distances[
                distance_key(cluster_b, cluster_id)
            ]

            new_distance = (
                left_size * distance_a
                + right_size * distance_b
            ) / new_size

            updated_distances[
                distance_key(
                    next_cluster_id,
                    cluster_id
                )
            ] = new_distance

        # Record the clustering operation
        merge_history.append({
            "step": merge_step,

            "left_cluster": left["clade"].name,

            "right_cluster": right["clade"].name,

            "new_cluster": new_name,

            "merge_distance": minimum_distance,

            "node_height": new_height,

            "left_branch_length":
                left["clade"].branch_length,

            "right_branch_length":
                right["clade"].branch_length,

            "left_size": left_size,

            "right_size": right_size,

            "new_cluster_size": new_size,

            "left_members": list(left["members"]),

            "right_members": list(right["members"]),

            "members": (
                left["members"] + right["members"]
            )
        })

        # Remove distances belonging to merged clusters
        distances = {
            key: value
            for key, value in distances.items()
            if cluster_a not in key
            and cluster_b not in key
        }

        distances.update(
            updated_distances
        )

        # Remove old clusters
        del clusters[cluster_a]
        del clusters[cluster_b]

        # Register the newly created cluster
        clusters[next_cluster_id] = {
            "clade": new_clade,

            "size": new_size,

            "height": new_height,

            "members": (
                left["members"] + right["members"]
            )
        }

        next_cluster_id += 1

    # The final cluster becomes the tree root
    root_cluster = next(
        iter(clusters.values())
    )

    root = root_cluster["clade"]

    root.name = "Root"
    root.branch_length = 0.0

    tree = Tree(
        root=root,
        rooted=True,
        name="UPGMA"
    )

    return tree, merge_history


# ============================================================
# UPGMA TREE VALIDATION
# ============================================================

def validate_upgma_tree(tree, sequence_ids):
    """Verify UPGMA topology and branch length properties."""

    errors = []

    terminals = tree.get_terminals()

    terminal_names = [
        terminal.name
        for terminal in terminals
    ]

    # Verify rooted tree
    if not tree.rooted:
        errors.append(
            "UPGMA tree must be rooted."
        )

    # Verify terminal names
    if Counter(terminal_names) != Counter(sequence_ids):
        errors.append(
            "Tree terminals do not match sequence identifiers."
        )

    # Verify binary tree structure
    for clade in tree.get_nonterminals():

        if len(clade.clades) != 2:
            errors.append(
                f"Non-binary internal node: {clade.name}"
            )

    # Verify internal node count
    if len(tree.get_nonterminals()) != len(sequence_ids) - 1:
        errors.append(
            "Unexpected internal node count."
        )

    # Verify branch lengths
    for clade in tree.find_clades():

        length = clade.branch_length

        if length is None:
            errors.append(
                f"Missing branch length: {clade.name}"
            )

        elif not isfinite(length) or length < 0:
            errors.append(
                f"Invalid branch length: {clade.name}"
            )

    if tree.root.branch_length != 0.0:
        errors.append(
            "Root branch length must be zero."
        )

    # Verify ultrametric tree property
    if not errors:

        root_to_tip_distances = [
            tree.distance(tree.root, terminal)
            for terminal in terminals
        ]

        if not np.allclose(
            root_to_tip_distances,
            root_to_tip_distances[0],
            rtol=0,
            atol=1e-12
        ):
            errors.append(
                "Tree is not ultrametric."
            )

    return not errors, errors


# ============================================================
# UPGMA TREE STATISTICS
# ============================================================

def summarize_upgma_tree(tree, merge_history):
    """Calculate structural statistics for a UPGMA tree."""

    terminals = tree.get_terminals()

    internal_nodes = tree.get_nonterminals()

    branch_lengths = [
        clade.branch_length
        for clade in tree.find_clades()
        if clade is not tree.root
    ]

    root_to_tip_distances = [
        tree.distance(tree.root, terminal)
        for terminal in terminals
    ]

    return {
        "rooted": bool(tree.rooted),

        "terminal_count": len(terminals),

        "internal_node_count": len(internal_nodes),

        "total_node_count": (
            len(terminals) + len(internal_nodes)
        ),

        "branch_count": len(branch_lengths),

        "merge_count": len(merge_history),

        "tree_height": float(
            max(root_to_tip_distances)
        ),

        "total_branch_length": float(
            tree.total_branch_length()
        ),

        "minimum_branch_length": float(
            min(branch_lengths)
        ),

        "maximum_branch_length": float(
            max(branch_lengths)
        ),

        "mean_branch_length": float(
            np.mean(branch_lengths)
        ),

        "zero_length_branches": sum(
            length == 0.0
            for length in branch_lengths
        ),

        "minimum_root_to_tip_distance": float(
            min(root_to_tip_distances)
        ),

        "maximum_root_to_tip_distance": float(
            max(root_to_tip_distances)
        ),

        "ultrametric": bool(
            np.allclose(
                root_to_tip_distances,
                root_to_tip_distances[0],
                rtol=0,
                atol=1e-12
            )
        )
    }


# ============================================================
# MAIN UPGMA ANALYSIS
# ============================================================

def analyze_upgma(distance_results):
    """Construct UPGMA trees for configured distance models."""

    sequence_ids = distance_results["sequence_ids"]

    trees = {}

    merge_histories = {}

    summaries = {}

    for model, matrix in (
        distance_results["distance_matrices"].items()
    ):

        tree, merge_history = build_upgma_tree(
            sequence_ids,
            matrix
        )

        passed, errors = validate_upgma_tree(
            tree,
            sequence_ids
        )

        if not passed:
            raise ValueError(
                f"UPGMA tree validation failed for {model}:\n"
                + "\n".join(errors)
            )

        tree.name = f"UPGMA_{model}"

        trees[model] = tree

        merge_histories[model] = merge_history

        summaries[model] = summarize_upgma_tree(
            tree,
            merge_history
        )

    return {
        "method": "upgma",

        "sequence_ids": sequence_ids,

        "default_model":
            distance_results["default_model"],

        "trees": trees,

        "merge_history": merge_histories,

        "summary": summaries
    }


# ============================================================
# UPGMA REPORT
# ============================================================

def print_upgma_report(results):
    """Print UPGMA tree construction results."""

    precision = PHYLOGENETIC_DISTANCE_PRECISION

    print("\nUPGMA PHYLOGENETIC TREE REPORT")
    print("=" * 65)

    print(
        f"Total sequences        : "
        f"{len(results['sequence_ids'])}"
    )

    print(
        f"Constructed trees      : "
        f"{len(results['trees'])}"
    )

    print(
        f"Default distance model : "
        f"{results['default_model']}"
    )

    for model, summary in results["summary"].items():

        print(f"\nUPGMA - {model.upper()}")
        print("-" * 65)

        print(
            f"Rooted tree            : "
            f"{summary['rooted']}"
        )

        print(
            f"Terminal nodes         : "
            f"{summary['terminal_count']}"
        )

        print(
            f"Internal nodes         : "
            f"{summary['internal_node_count']}"
        )

        print(
            f"Total nodes            : "
            f"{summary['total_node_count']}"
        )

        print(
            f"Branches               : "
            f"{summary['branch_count']}"
        )

        print(
            f"Merge operations       : "
            f"{summary['merge_count']}"
        )

        print(
            f"Tree height            : "
            f"{summary['tree_height']:.{precision}f}"
        )

        print(
            f"Total branch length    : "
            f"{summary['total_branch_length']:.{precision}f}"
        )

        print(
            f"Minimum branch length  : "
            f"{summary['minimum_branch_length']:.{precision}f}"
        )

        print(
            f"Maximum branch length  : "
            f"{summary['maximum_branch_length']:.{precision}f}"
        )

        print(
            f"Mean branch length     : "
            f"{summary['mean_branch_length']:.{precision}f}"
        )

        print(
            f"Zero-length branches   : "
            f"{summary['zero_length_branches']}"
        )

        print(
            f"Ultrametric tree       : "
            f"{summary['ultrametric']}"
        )

        print("Tree validation        : PASSED")

    print("=" * 65)
    print("UPGMA tree construction: SUCCESS")


# ============================================================
# STANDALONE EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        data = load_phylogenetic_data()

        passed, errors = validate_phylogenetic_input(
            data
        )

        if not passed:
            raise ValueError(
                "Input validation failed:\n"
                + "\n".join(errors)
            )

        distance_results = analyze_genetic_distances(
            data
        )

        results = analyze_upgma(
            distance_results
        )

        print_upgma_report(results)

    except (OSError, ValueError) as error:

        print(
            f"\nUPGMA tree construction failed: {error}"
        )

        raise SystemExit(1)