"""Construct phylogenetic trees using the Neighbor-Joining algorithm."""

from collections import Counter
from itertools import combinations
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

def distance_key(node_a, node_b):
    """Return a symmetric distance key."""

    return tuple(
        sorted((node_a, node_b))
    )


# ============================================================
# BRANCH LENGTH HANDLING
# ============================================================

def normalize_branch_length(length):
    """Remove negligible floating-point errors."""

    if abs(length) < 1e-12:
        return 0.0

    return float(length)


# ============================================================
# Q-MATRIX CALCULATION
# ============================================================

def calculate_q_matrix(active_nodes, distances):
    """Calculate Neighbor-Joining Q-matrix values."""

    active_nodes = sorted(active_nodes)

    node_count = len(active_nodes)

    if node_count < 3:
        raise ValueError(
            "At least three nodes are required."
        )

    row_sums = {}

    for node_a in active_nodes:

        row_sums[node_a] = sum(
            distances[distance_key(node_a, node_b)]
            for node_b in active_nodes
            if node_a != node_b
        )

    q_matrix = {}

    for node_a, node_b in combinations(
        active_nodes,
        2
    ):

        pair = distance_key(node_a, node_b)

        q_matrix[pair] = (
            (node_count - 2) * distances[pair]
            - row_sums[node_a]
            - row_sums[node_b]
        )

    return q_matrix, row_sums


# ============================================================
# NEIGHBOR-JOINING TREE CONSTRUCTION
# ============================================================

def build_neighbor_joining_tree(
    sequence_ids,
    distance_matrix
):
    """Construct an unrooted Neighbor-Joining tree."""

    sequence_ids = list(sequence_ids)

    distance_matrix = np.asarray(
        distance_matrix,
        dtype=np.float64
    )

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

    # Initialize individual nodes
    nodes = {
        i: {
            "clade": Clade(
                name=sequence_id,
                branch_length=0.0
            ),

            "members": [sequence_id]
        }

        for i, sequence_id in enumerate(sequence_ids)
    }

    # Initialize pairwise distances
    distances = {}

    for i, j in combinations(
        range(sequence_count),
        2
    ):

        distances[distance_key(i, j)] = float(
            distance_matrix[i, j]
        )

    merge_history = []

    next_node_id = sequence_count

    # Continue until three active nodes remain
    while len(nodes) > 3:

        node_count = len(nodes)

        q_matrix, row_sums = calculate_q_matrix(
            nodes.keys(),
            distances
        )

        # Select the pair with the minimum Q value
        node_a, node_b = min(
            q_matrix,
            key=lambda pair: (
                q_matrix[pair],
                pair
            )
        )

        pair = distance_key(node_a, node_b)

        pair_distance = distances[pair]

        q_value = q_matrix[pair]

        left = nodes[node_a]
        right = nodes[node_b]

        # Calculate branch lengths
        left_length = (
            pair_distance / 2.0
            +
            (
                row_sums[node_a]
                - row_sums[node_b]
            )
            / (2.0 * (node_count - 2))
        )

        right_length = (
            pair_distance - left_length
        )

        left["clade"].branch_length = (
            normalize_branch_length(left_length)
        )

        right["clade"].branch_length = (
            normalize_branch_length(right_length)
        )

        # Create new internal node
        merge_step = len(merge_history) + 1

        new_name = f"NJ_{merge_step:03d}"

        new_members = (
            left["members"] + right["members"]
        )

        new_clade = Clade(
            name=new_name,
            branch_length=0.0,
            clades=[
                left["clade"],
                right["clade"]
            ]
        )

        # Calculate distances to the new node
        updated_distances = {}

        for node_id in nodes:

            if node_id in (
                node_a,
                node_b
            ):
                continue

            distance_a = distances[
                distance_key(node_a, node_id)
            ]

            distance_b = distances[
                distance_key(node_b, node_id)
            ]

            new_distance = (
                distance_a
                + distance_b
                - pair_distance
            ) / 2.0

            updated_distances[
                distance_key(
                    next_node_id,
                    node_id
                )
            ] = new_distance

        # Record the joining operation
        merge_history.append({
            "step": merge_step,

            "active_node_count": node_count,

            "left_cluster": left["clade"].name,

            "right_cluster": right["clade"].name,

            "new_cluster": new_name,

            "q_value": float(q_value),

            "merge_distance": float(pair_distance),

            "left_row_sum": float(
                row_sums[node_a]
            ),

            "right_row_sum": float(
                row_sums[node_b]
            ),

            "left_branch_length":
                left["clade"].branch_length,

            "right_branch_length":
                right["clade"].branch_length,

            "left_members": list(left["members"]),

            "right_members": list(right["members"]),

            "members": list(new_members),

            "new_cluster_size": len(new_members)
        })

        # Remove distances belonging to joined nodes
        distances = {
            key: value
            for key, value in distances.items()
            if node_a not in key
            and node_b not in key
        }

        distances.update(
            updated_distances
        )

        # Remove joined nodes
        del nodes[node_a]
        del nodes[node_b]

        # Register the new node
        nodes[next_node_id] = {
            "clade": new_clade,
            "members": new_members
        }

        next_node_id += 1

    # ========================================================
    # FINAL TREE CONSTRUCTION
    # ========================================================

    active_nodes = sorted(nodes)

    if len(active_nodes) == 3:

        node_a, node_b, node_c = active_nodes

        distance_ab = distances[
            distance_key(node_a, node_b)
        ]

        distance_ac = distances[
            distance_key(node_a, node_c)
        ]

        distance_bc = distances[
            distance_key(node_b, node_c)
        ]

        branch_a = (
            distance_ab
            + distance_ac
            - distance_bc
        ) / 2.0

        branch_b = (
            distance_ab
            + distance_bc
            - distance_ac
        ) / 2.0

        branch_c = (
            distance_ac
            + distance_bc
            - distance_ab
        ) / 2.0

        final_lengths = [
            branch_a,
            branch_b,
            branch_c
        ]

    elif len(active_nodes) == 2:

        node_a, node_b = active_nodes

        final_distance = distances[
            distance_key(node_a, node_b)
        ]

        final_lengths = [
            final_distance / 2.0,
            final_distance / 2.0
        ]

    else:

        raise ValueError(
            "Invalid number of final nodes."
        )

    final_clades = []

    for node_id, length in zip(
        active_nodes,
        final_lengths
    ):

        clade = nodes[node_id]["clade"]

        clade.branch_length = (
            normalize_branch_length(length)
        )

        final_clades.append(clade)

    # The central node is a representational root
    root = Clade(
        name="Central_Node",
        branch_length=0.0,
        clades=final_clades
    )

    tree = Tree(
        root=root,
        rooted=False,
        name="Neighbor_Joining"
    )

    return tree, merge_history


# ============================================================
# TREE VALIDATION
# ============================================================

def validate_neighbor_joining_tree(
    tree,
    sequence_ids
):
    """Validate Neighbor-Joining tree structure."""

    errors = []

    sequence_ids = list(sequence_ids)

    sequence_count = len(sequence_ids)

    terminals = tree.get_terminals()

    terminal_names = [
        terminal.name
        for terminal in terminals
    ]

    # Verify unrooted status
    if tree.rooted:

        errors.append(
            "Neighbor-Joining tree must be unrooted."
        )

    # Verify terminal names
    if Counter(terminal_names) != Counter(sequence_ids):

        errors.append(
            "Tree terminals do not match sequence identifiers."
        )

    # Verify central node degree
    expected_root_degree = (
        3 if sequence_count >= 3 else 2
    )

    if len(tree.root.clades) != expected_root_degree:

        errors.append(
            "Invalid central node degree."
        )

    # Verify internal node count
    expected_internal_count = (
        sequence_count - 2
        if sequence_count >= 3
        else 1
    )

    if (
        len(tree.get_nonterminals())
        != expected_internal_count
    ):

        errors.append(
            "Unexpected internal node count."
        )

    # Verify internal node structure
    for clade in tree.get_nonterminals():

        if clade is tree.root:
            continue

        if len(clade.clades) != 2:

            errors.append(
                f"Invalid internal node: {clade.name}"
            )

    # Verify branch lengths
    for clade in tree.find_clades():

        length = clade.branch_length

        if length is None:

            errors.append(
                f"Missing branch length: {clade.name}"
            )

        elif not isfinite(length):

            errors.append(
                f"Non-finite branch length: {clade.name}"
            )

    if tree.root.branch_length != 0.0:

        errors.append(
            "Central node branch length must be zero."
        )

    return not errors, errors


# ============================================================
# TREE STATISTICS
# ============================================================

def summarize_neighbor_joining_tree(
    tree,
    merge_history
):
    """Calculate Neighbor-Joining tree statistics."""

    terminals = tree.get_terminals()

    internal_nodes = tree.get_nonterminals()

    branch_lengths = [
        clade.branch_length
        for clade in tree.find_clades()
        if clade is not tree.root
    ]

    negative_lengths = [
        length
        for length in branch_lengths
        if length < 0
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

        "central_node_degree":
            len(tree.root.clades),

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

        "negative_length_branches":
            len(negative_lengths),

        "total_negative_branch_length": float(
            sum(negative_lengths)
        )
    }


# ============================================================
# MAIN NEIGHBOR-JOINING ANALYSIS
# ============================================================

def analyze_neighbor_joining(distance_results):
    """Construct NJ trees for configured distance models."""

    sequence_ids = distance_results["sequence_ids"]

    trees = {}

    merge_histories = {}

    summaries = {}

    for model, matrix in (
        distance_results["distance_matrices"].items()
    ):

        tree, merge_history = (
            build_neighbor_joining_tree(
                sequence_ids,
                matrix
            )
        )

        passed, errors = (
            validate_neighbor_joining_tree(
                tree,
                sequence_ids
            )
        )

        if not passed:

            raise ValueError(
                f"NJ tree validation failed for {model}:\n"
                + "\n".join(errors)
            )

        tree.name = f"Neighbor_Joining_{model}"

        trees[model] = tree

        merge_histories[model] = merge_history

        summaries[model] = (
            summarize_neighbor_joining_tree(
                tree,
                merge_history
            )
        )

    return {
        "method": "neighbor_joining",

        "sequence_ids": sequence_ids,

        "default_model":
            distance_results["default_model"],

        "trees": trees,

        "merge_history": merge_histories,

        "summary": summaries
    }


# ============================================================
# NEIGHBOR-JOINING REPORT
# ============================================================

def print_neighbor_joining_report(results):
    """Print Neighbor-Joining analysis results."""

    precision = PHYLOGENETIC_DISTANCE_PRECISION

    print("\nNEIGHBOR-JOINING PHYLOGENETIC TREE REPORT")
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

    for model, summary in (
        results["summary"].items()
    ):

        print(f"\nNEIGHBOR-JOINING - {model.upper()}")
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
            f"Joining operations     : "
            f"{summary['merge_count']}"
        )

        print(
            f"Central node degree    : "
            f"{summary['central_node_degree']}"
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
            f"Negative branches      : "
            f"{summary['negative_length_branches']}"
        )

        if summary["negative_length_branches"]:

            print(
                "WARNING: Negative branch estimates retained."
            )

        print("Tree validation        : PASSED")

    print("=" * 65)
    print("Neighbor-Joining tree construction: SUCCESS")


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

        results = analyze_neighbor_joining(
            distance_results
        )

        print_neighbor_joining_report(results)

    except (OSError, ValueError) as error:

        print(
            f"\nNeighbor-Joining tree construction failed: "
            f"{error}"
        )

        raise SystemExit(1)