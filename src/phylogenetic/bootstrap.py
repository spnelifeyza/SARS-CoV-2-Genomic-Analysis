"""Evaluate phylogenetic tree stability using bootstrap resampling."""

from collections import Counter
from copy import deepcopy

import numpy as np

from src.config import (
    PHYLOGENETIC_BOOTSTRAP_REPLICATES,
    PHYLOGENETIC_RANDOM_SEED
)

from src.phylogenetic.loader import load_phylogenetic_data

from src.phylogenetic.validator import (
    validate_phylogenetic_input
)

from src.phylogenetic.distance_matrix import (
    prepare_alignment_matrix,
    build_distance_matrices,
    analyze_genetic_distances
)

from src.phylogenetic.upgma import (
    build_upgma_tree,
    validate_upgma_tree,
    analyze_upgma
)

from src.phylogenetic.neighbor_joining import (
    build_neighbor_joining_tree,
    validate_neighbor_joining_tree,
    analyze_neighbor_joining
)


# ============================================================
# BOOTSTRAP RESAMPLING
# ============================================================

def resample_alignment(alignment_matrix, rng):
    """Resample alignment columns with replacement."""

    if (
        alignment_matrix.ndim != 2
        or alignment_matrix.shape[0] < 2
        or alignment_matrix.shape[1] == 0
    ):
        raise ValueError(
            "Invalid alignment matrix."
        )

    alignment_length = (
        alignment_matrix.shape[1]
    )

    sampled_indices = rng.integers(
        low=0,
        high=alignment_length,
        size=alignment_length
    )

    sampled_alignment = alignment_matrix[
        :,
        sampled_indices
    ]

    return sampled_alignment, sampled_indices


# ============================================================
# TREE SPLIT IDENTIFICATION
# ============================================================

def extract_tree_splits(tree):
    """Extract informative rooted clades or unrooted splits."""

    terminal_names = [
        terminal.name
        for terminal in tree.get_terminals()
    ]

    if (
        len(terminal_names)
        != len(set(terminal_names))
    ):
        raise ValueError(
            "Duplicate terminal names detected."
        )

    all_members = set(terminal_names)

    splits = {}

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

        # Rooted trees: compare descendant clades
        if tree.rooted:

            if (
                len(members) < 2
                or not complement
            ):
                continue

            key = tuple(
                sorted(members)
            )

        # Unrooted trees: compare canonical bipartitions
        else:

            if (
                len(members) < 2
                or len(complement) < 2
            ):
                continue

            left = tuple(
                sorted(members)
            )

            right = tuple(
                sorted(complement)
            )

            # Choose a consistent representation
            key = min(
                (left, right),
                key=lambda group: (
                    len(group),
                    group
                )
            )

        if key in splits:

            raise ValueError(
                "Duplicate informative tree split detected."
            )

        splits[key] = clade

    return splits


# ============================================================
# REFERENCE TREE PREPARATION
# ============================================================

def prepare_reference_trees(
    sequence_ids,
    upgma_results,
    nj_results
):
    """Prepare original trees without modifying them."""

    reference_trees = {}

    methods = {
        "upgma": upgma_results,
        "neighbor_joining": nj_results
    }

    for method, results in methods.items():

        if list(results["sequence_ids"]) != list(sequence_ids):

            raise ValueError(
                f"Sequence order mismatch for {method}."
            )

        reference_trees[method] = {}

        for model, original_tree in (
            results["trees"].items()
        ):

            tree = deepcopy(original_tree)

            if method == "upgma":

                passed, errors = validate_upgma_tree(
                    tree,
                    sequence_ids
                )

            else:

                passed, errors = (
                    validate_neighbor_joining_tree(
                        tree,
                        sequence_ids
                    )
                )

            if not passed:

                raise ValueError(
                    f"Invalid reference tree: "
                    f"{method}/{model}\n"
                    + "\n".join(errors)
                )

            reference_trees[method][model] = tree

    return reference_trees


# ============================================================
# REPLICATE TREE CONSTRUCTION
# ============================================================

def build_bootstrap_trees(
    sequence_ids,
    distance_matrices
):
    """Construct UPGMA and NJ trees for a bootstrap replicate."""

    trees = {
        "upgma": {},
        "neighbor_joining": {}
    }

    for model, matrix in (
        distance_matrices.items()
    ):

        # UPGMA tree
        upgma_tree, _ = build_upgma_tree(
            sequence_ids,
            matrix
        )

        passed, errors = validate_upgma_tree(
            upgma_tree,
            sequence_ids
        )

        if not passed:

            raise ValueError(
                f"Invalid bootstrap UPGMA tree:\n"
                + "\n".join(errors)
            )

        trees["upgma"][model] = upgma_tree

        # Neighbor-Joining tree
        nj_tree, _ = build_neighbor_joining_tree(
            sequence_ids,
            matrix
        )

        passed, errors = (
            validate_neighbor_joining_tree(
                nj_tree,
                sequence_ids
            )
        )

        if not passed:

            raise ValueError(
                f"Invalid bootstrap NJ tree:\n"
                + "\n".join(errors)
            )

        trees["neighbor_joining"][model] = nj_tree

    return trees


# ============================================================
# BOOTSTRAP SUPPORT CALCULATION
# ============================================================

def calculate_bootstrap_support(
    observed_count,
    replicate_count
):
    """Calculate bootstrap support percentage."""

    if replicate_count <= 0:

        raise ValueError(
            "Bootstrap replicate count must be positive."
        )

    if not 0 <= observed_count <= replicate_count:

        raise ValueError(
            "Invalid observed split count."
        )

    return (
        observed_count
        / replicate_count
    ) * 100.0


# ============================================================
# TREE SUPPORT ANNOTATION
# ============================================================

def annotate_bootstrap_support(
    reference_trees,
    split_counts,
    replicate_count
):
    """Attach bootstrap support values to reference trees."""

    support_records = []

    summaries = {}

    for method, model_trees in (
        reference_trees.items()
    ):

        summaries[method] = {}

        for model, tree in model_trees.items():

            splits = extract_tree_splits(tree)

            all_members = {
                terminal.name
                for terminal in tree.get_terminals()
            }

            supports = []

            for split_id, (key, clade) in enumerate(
                splits.items(),
                start=1
            ):

                observed_count = (
                    split_counts[method][model][key]
                )

                support = calculate_bootstrap_support(
                    observed_count,
                    replicate_count
                )

                # Biopython confidence attribute
                clade.confidence = float(support)

                supports.append(support)

                members = list(key)

                complement = sorted(
                    all_members - set(members)
                )

                support_records.append({
                    "method": method,

                    "distance_model": model,

                    "split_id": split_id,

                    "node_name": clade.name,

                    "rooted": bool(tree.rooted),

                    "members": members,

                    "complement_members": complement,

                    "member_count": len(members),

                    "observed_count": observed_count,

                    "replicate_count": replicate_count,

                    "bootstrap_support": support,

                    "branch_length":
                        clade.branch_length
                })

            summaries[method][model] = (
                summarize_bootstrap_support(supports)
            )

    return support_records, summaries


# ============================================================
# BOOTSTRAP STATISTICS
# ============================================================

def summarize_bootstrap_support(supports):
    """Calculate descriptive bootstrap support statistics."""

    supports = list(supports)

    split_count = len(supports)

    return {
        "informative_split_count": split_count,

        "minimum_support": (
            float(min(supports))
            if supports else None
        ),

        "maximum_support": (
            float(max(supports))
            if supports else None
        ),

        "mean_support": (
            float(np.mean(supports))
            if supports else None
        ),

        "median_support": (
            float(np.median(supports))
            if supports else None
        ),

        "standard_deviation": (
            float(np.std(supports, ddof=0))
            if supports else None
        ),

        "zero_support_count": sum(
            support == 0
            for support in supports
        ),

        "full_support_count": sum(
            support == 100
            for support in supports
        ),

        "support_below_50": sum(
            support < 50
            for support in supports
        ),

        "support_at_least_50": sum(
            support >= 50
            for support in supports
        ),

        "support_at_least_70": sum(
            support >= 70
            for support in supports
        ),

        "support_at_least_95": sum(
            support >= 95
            for support in supports
        )
    }


# ============================================================
# MAIN BOOTSTRAP ANALYSIS
# ============================================================

def analyze_bootstrap(
    data,
    upgma_results,
    nj_results,
    replicate_count=None,
    seed=None,
    progress_callback=None
):
    """Perform bootstrap analysis for both tree methods."""

    if replicate_count is None:

        replicate_count = (
            PHYLOGENETIC_BOOTSTRAP_REPLICATES
        )

    if seed is None:

        seed = PHYLOGENETIC_RANDOM_SEED

    if (
        not isinstance(replicate_count, int)
        or replicate_count <= 0
    ):

        raise ValueError(
            "Bootstrap replicate count must be a positive integer."
        )

    if (
        not isinstance(seed, int)
        or seed < 0
    ):

        raise ValueError(
            "Random seed must be a non-negative integer."
        )

    sequence_ids, alignment_matrix = (
        prepare_alignment_matrix(data)
    )

    reference_trees = prepare_reference_trees(
        sequence_ids,
        upgma_results,
        nj_results
    )

    rng = np.random.default_rng(seed)

    # Initialize split occurrence counters
    split_counts = {
        method: {
            model: Counter()
            for model in model_trees
        }

        for method, model_trees
        in reference_trees.items()
    }

    completed_replicates = 0

    constructed_tree_count = 0

    distance_matrix_count = 0

    replicate_records = []

    # Bootstrap iterations
    for replicate in range(
        1,
        replicate_count + 1
    ):

        # 1. Resample alignment columns
        sampled_alignment, sampled_indices = (
            resample_alignment(
                alignment_matrix,
                rng
            )
        )

        # 2. Recalculate distance matrices
        try:

            distance_results = (
                build_distance_matrices(
                    sequence_ids,
                    sampled_alignment
                )
            )

            distance_matrices = (
                distance_results["distance_matrices"]
            )

            # 3. Construct replicate trees
            replicate_trees = (
                build_bootstrap_trees(
                    sequence_ids,
                    distance_matrices
                )
            )

        except ValueError as error:

            raise ValueError(
                f"Bootstrap replicate "
                f"{replicate} failed: {error}"
            ) from error

        # 4. Count observed clades and splits
        for method, model_trees in (
            replicate_trees.items()
        ):

            if (
                set(model_trees)
                != set(reference_trees[method])
            ):

                raise ValueError(
                    f"Distance model mismatch for {method}."
                )

            for model, tree in model_trees.items():

                splits = extract_tree_splits(tree)

                split_counts[method][model].update(
                    splits.keys()
                )

                constructed_tree_count += 1

        # 5. Record replicate information
        unique_columns = int(
            np.unique(sampled_indices).size
        )

        replicate_records.append({
            "replicate": replicate,

            "sampled_column_count":
                len(sampled_indices),

            "unique_column_count":
                unique_columns,

            "unique_column_ratio": (
                unique_columns
                / len(sampled_indices)
            ),

            "duplicate_draw_count": (
                len(sampled_indices)
                - unique_columns
            ),

            "distance_matrix_count":
                len(distance_matrices),

            "constructed_tree_count": sum(
                len(model_trees)
                for model_trees
                in replicate_trees.values()
            ),

            "status": "completed"
        })

        distance_matrix_count += len(
            distance_matrices
        )

        completed_replicates += 1

        if progress_callback is not None:

            progress_callback(
                completed_replicates,
                replicate_count
            )

    # 6. Calculate and annotate support values
    support_records, summaries = (
        annotate_bootstrap_support(
            reference_trees,
            split_counts,
            completed_replicates
        )
    )

    return {
        "sequence_ids": sequence_ids,

        "replicate_count": replicate_count,

        "completed_replicates":
            completed_replicates,

        "random_seed": seed,

        "alignment_length":
            alignment_matrix.shape[1],

        "constructed_tree_count":
            constructed_tree_count,

        "distance_matrix_count":
            distance_matrix_count,

        "replicate_records":
            replicate_records,

        "support_records":
            support_records,

        "trees": reference_trees,

        "summary": summaries
    }


# ============================================================
# PROGRESS REPORTING
# ============================================================

def print_bootstrap_progress(
    completed,
    total
):
    """Display bootstrap progress in the terminal."""

    if (
        completed == 1
        or completed % 10 == 0
        or completed == total
    ):

        percentage = (
            completed / total
        ) * 100

        print(
            f"Bootstrap progress: "
            f"{completed:>3}/{total} "
            f"({percentage:.1f}%)",
            flush=True
        )


# ============================================================
# BOOTSTRAP ANALYSIS REPORT
# ============================================================

def print_bootstrap_report(results):
    """Print bootstrap analysis results."""

    print("\nBOOTSTRAP ANALYSIS REPORT")
    print("=" * 65)

    print("\nANALYSIS PARAMETERS")
    print("-" * 65)

    print(
        f"Requested replicates    : "
        f"{results['replicate_count']}"
    )

    print(
        f"Completed replicates    : "
        f"{results['completed_replicates']}"
    )

    print(
        f"Random seed             : "
        f"{results['random_seed']}"
    )

    print(
        f"Total sequences         : "
        f"{len(results['sequence_ids'])}"
    )

    print(
        f"Alignment length        : "
        f"{results['alignment_length']}"
    )

    print(
        f"Distance matrices       : "
        f"{results['distance_matrix_count']}"
    )

    print(
        f"Constructed trees       : "
        f"{results['constructed_tree_count']}"
    )

    print(
        f"Support records         : "
        f"{len(results['support_records'])}"
    )

    for method, model_summaries in (
        results["summary"].items()
    ):

        for model, summary in (
            model_summaries.items()
        ):

            print(
                f"\n{method.upper()} - "
                f"{model.upper()}"
            )

            print("-" * 65)

            print(
                f"Informative splits      : "
                f"{summary['informative_split_count']}"
            )

            for label, key in (
                ("Minimum support", "minimum_support"),
                ("Maximum support", "maximum_support"),
                ("Mean support", "mean_support"),
                ("Median support", "median_support")
            ):

                value = summary[key]

                formatted = (
                    f"{value:.2f}%"
                    if value is not None
                    else "N/A"
                )

                print(
                    f"{label:<24}: "
                    f"{formatted}"
                )

            deviation = summary["standard_deviation"]

            deviation_text = (
                f"{deviation:.2f}"
                if deviation is not None
                else "N/A"
            )

            print(
                f"Standard deviation      : "
                f"{deviation_text}"
            )

            print(
                f"Zero-support splits     : "
                f"{summary['zero_support_count']}"
            )

            print(
                f"Full-support splits     : "
                f"{summary['full_support_count']}"
            )

            print(
                f"Support below 50%       : "
                f"{summary['support_below_50']}"
            )

            print(
                f"Support >= 50%          : "
                f"{summary['support_at_least_50']}"
            )

            print(
                f"Support >= 70%          : "
                f"{summary['support_at_least_70']}"
            )

            print(
                f"Support >= 95%          : "
                f"{summary['support_at_least_95']}"
            )

    print("=" * 65)
    print("Bootstrap analysis: SUCCESS")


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
            analyze_upgma(distance_results)
        )

        nj_results = (
            analyze_neighbor_joining(
                distance_results
            )
        )

        print("\nStarting bootstrap analysis...\n")

        results = analyze_bootstrap(
            data,
            upgma_results,
            nj_results,
            progress_callback=print_bootstrap_progress
        )

        print_bootstrap_report(results)

    except (OSError, ValueError) as error:

        print(
            f"\nBootstrap analysis failed: {error}"
        )

        raise SystemExit(1)