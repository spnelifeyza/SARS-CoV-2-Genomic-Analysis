"""Calculate genetic distance matrices for phylogenetic analysis."""

from math import log1p

import numpy as np

from src.config import (
    STANDARD_NUCLEOTIDES,
    PHYLOGENETIC_DISTANCE_MODELS,
    PHYLOGENETIC_DEFAULT_DISTANCE_MODEL,
    PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO,
    PHYLOGENETIC_DISTANCE_PRECISION
)

from src.phylogenetic.loader import load_phylogenetic_data
from src.phylogenetic.validator import validate_phylogenetic_input


# ============================================================
# ALIGNMENT PREPARATION
# ============================================================

def prepare_alignment_matrix(data):
    """Convert aligned sequences into a NumPy matrix."""

    sequences = data["sequences"]

    if len(sequences) < 2:
        raise ValueError(
            "At least two sequences are required."
        )

    sequence_ids = [
        record.id
        for record in sequences
    ]

    if len(sequence_ids) != len(set(sequence_ids)):
        raise ValueError(
            "Duplicate sequence identifiers detected."
        )

    aligned_sequences = [
        str(record.seq).upper()
        for record in sequences
    ]

    lengths = {
        len(sequence)
        for sequence in aligned_sequences
    }

    if len(lengths) != 1 or 0 in lengths:
        raise ValueError(
            "Invalid aligned sequence lengths."
        )

    alignment_matrix = np.array(
        [list(sequence) for sequence in aligned_sequences],
        dtype="U1"
    )

    return sequence_ids, alignment_matrix


# ============================================================
# GENETIC DISTANCE MODELS
# ============================================================

def calculate_p_distance(
    mismatch_count,
    callable_count
):
    """Calculate the proportion of mismatched callable sites."""

    if callable_count <= 0:
        raise ValueError(
            "No callable positions available."
        )

    if not 0 <= mismatch_count <= callable_count:
        raise ValueError(
            "Invalid mismatch count."
        )

    return mismatch_count / callable_count


def calculate_jukes_cantor(p_distance):
    """Calculate Jukes-Cantor corrected genetic distance."""

    if not 0 <= p_distance < 0.75:
        raise ValueError(
            "Jukes-Cantor distance is undefined "
            "for p-distance outside [0, 0.75)."
        )

    if p_distance == 0:
        return 0.0

    return -0.75 * log1p(
        -4.0 * p_distance / 3.0
    )


# ============================================================
# PAIRWISE COMPARISON
# ============================================================

def calculate_pairwise_counts(
    sequence_a,
    sequence_b,
    callable_a,
    callable_b
):
    """Count matches and mismatches using pairwise deletion."""

    if not (
        len(sequence_a)
        == len(sequence_b)
        == len(callable_a)
        == len(callable_b)
    ):
        raise ValueError(
            "Pairwise input lengths do not match."
        )

    if len(sequence_a) == 0:
        raise ValueError(
            "Empty sequence comparison."
        )

    # Both sequences must contain a standard nucleotide
    valid_positions = callable_a & callable_b

    callable_count = int(
        np.count_nonzero(valid_positions)
    )

    mismatch_count = int(
        np.count_nonzero(
            (sequence_a != sequence_b)
            & valid_positions
        )
    )

    match_count = (
        callable_count - mismatch_count
    )

    excluded_count = (
        len(sequence_a) - callable_count
    )

    callable_ratio = (
        callable_count / len(sequence_a)
    )

    return {
        "alignment_length": len(sequence_a),
        "callable_count": callable_count,
        "excluded_count": excluded_count,
        "match_count": match_count,
        "mismatch_count": mismatch_count,
        "callable_ratio": callable_ratio
    }


# ============================================================
# DISTANCE MATRIX CONSTRUCTION
# ============================================================

def build_distance_matrices(
    sequence_ids,
    alignment_matrix
):
    """Construct symmetric genetic distance matrices."""

    alignment_matrix = np.asarray(
        alignment_matrix
    )

    if (
        alignment_matrix.ndim != 2
        or alignment_matrix.shape[0] < 2
        or alignment_matrix.shape[1] == 0
    ):
        raise ValueError(
            "Invalid alignment matrix."
        )

    sequence_count, alignment_length = (
        alignment_matrix.shape
    )

    if len(sequence_ids) != sequence_count:
        raise ValueError(
            "Sequence identifier count does not match."
        )

    if len(set(sequence_ids)) != sequence_count:
        raise ValueError(
            "Duplicate sequence identifiers detected."
        )

    supported_models = {
        "p_distance",
        "jukes_cantor"
    }

    if (
        not PHYLOGENETIC_DISTANCE_MODELS
        or not set(PHYLOGENETIC_DISTANCE_MODELS)
        .issubset(supported_models)
    ):
        raise ValueError(
            "Unsupported genetic distance model."
        )

    if (
        PHYLOGENETIC_DEFAULT_DISTANCE_MODEL
        not in PHYLOGENETIC_DISTANCE_MODELS
    ):
        raise ValueError(
            "Invalid default genetic distance model."
        )

    distance_matrices = {
        model: np.zeros(
            (sequence_count, sequence_count),
            dtype=np.float64
        )
        for model in PHYLOGENETIC_DISTANCE_MODELS
    }

    callable_count_matrix = np.zeros(
        (sequence_count, sequence_count),
        dtype=np.int64
    )

    callable_ratio_matrix = np.zeros(
        (sequence_count, sequence_count),
        dtype=np.float64
    )

    # Calculate callable positions once
    callable_mask = np.isin(
        alignment_matrix,
        sorted(STANDARD_NUCLEOTIDES)
    )

    # Populate diagonal callability values
    for i in range(sequence_count):

        callable_count = int(
            np.count_nonzero(callable_mask[i])
        )

        callable_count_matrix[i, i] = callable_count

        callable_ratio_matrix[i, i] = (
            callable_count / alignment_length
        )

    pairwise_records = []

    # Compute unique genome pairs
    for i in range(sequence_count):

        for j in range(i + 1, sequence_count):

            pair = calculate_pairwise_counts(
                alignment_matrix[i],
                alignment_matrix[j],
                callable_mask[i],
                callable_mask[j]
            )

            pair["sequence_a"] = sequence_ids[i]
            pair["sequence_b"] = sequence_ids[j]

            if (
                pair["callable_ratio"]
                < PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO
            ):
                raise ValueError(
                    f"Insufficient callable positions for "
                    f"{sequence_ids[i]} and {sequence_ids[j]}: "
                    f"{pair['callable_ratio']:.4%}"
                )

            p_distance = calculate_p_distance(
                pair["mismatch_count"],
                pair["callable_count"]
            )

            pair["p_distance"] = p_distance

            # Calculate configured distance models
            for model in PHYLOGENETIC_DISTANCE_MODELS:

                if model == "p_distance":

                    distance = p_distance

                elif model == "jukes_cantor":

                    distance = calculate_jukes_cantor(
                        p_distance
                    )

                # Populate symmetric matrix entries
                distance_matrices[model][i, j] = distance
                distance_matrices[model][j, i] = distance

                pair[model] = distance

            callable_count_matrix[i, j] = (
                pair["callable_count"]
            )

            callable_count_matrix[j, i] = (
                pair["callable_count"]
            )

            callable_ratio_matrix[i, j] = (
                pair["callable_ratio"]
            )

            callable_ratio_matrix[j, i] = (
                pair["callable_ratio"]
            )

            pairwise_records.append(pair)

    return {
        "sequence_ids": list(sequence_ids),

        "distance_matrices": distance_matrices,

        "callable_count_matrix":
            callable_count_matrix,

        "callable_ratio_matrix":
            callable_ratio_matrix,

        "pairwise_records":
            pairwise_records,

        "default_model":
            PHYLOGENETIC_DEFAULT_DISTANCE_MODEL,

        "alignment_length":
            alignment_length
    }


# ============================================================
# DISTANCE MATRIX VALIDATION
# ============================================================

def validate_distance_matrix(matrix):
    """Verify structural properties of a distance matrix."""

    errors = []

    matrix = np.asarray(matrix)

    if (
        matrix.ndim != 2
        or matrix.shape[0] != matrix.shape[1]
        or matrix.shape[0] < 2
    ):
        errors.append(
            "Distance matrix must be square."
        )

        return False, errors

    if not np.all(np.isfinite(matrix)):
        errors.append(
            "Non-finite distances detected."
        )

    if np.any(matrix < 0):
        errors.append(
            "Negative distances detected."
        )

    if not np.allclose(
        matrix,
        matrix.T,
        rtol=0,
        atol=1e-12
    ):
        errors.append(
            "Distance matrix is not symmetric."
        )

    if not np.allclose(
        np.diag(matrix),
        0,
        rtol=0,
        atol=1e-12
    ):
        errors.append(
            "Distance matrix diagonal is not zero."
        )

    return not errors, errors


# ============================================================
# DISTANCE STATISTICS
# ============================================================

def summarize_distance_matrices(results):
    """Generate distance and callable position statistics."""

    sequence_count = len(
        results["sequence_ids"]
    )

    upper_indices = np.triu_indices(
        sequence_count,
        k=1
    )

    callable_counts = (
        results["callable_count_matrix"][upper_indices]
    )

    callable_ratios = (
        results["callable_ratio_matrix"][upper_indices]
    )

    model_statistics = {}

    for model, matrix in (
        results["distance_matrices"].items()
    ):

        distances = matrix[upper_indices]

        passed, errors = validate_distance_matrix(
            matrix
        )

        model_statistics[model] = {
            "minimum_distance": float(
                np.min(distances)
            ),

            "maximum_distance": float(
                np.max(distances)
            ),

            "mean_distance": float(
                np.mean(distances)
            ),

            "median_distance": float(
                np.median(distances)
            ),

            "standard_deviation": float(
                np.std(distances, ddof=0)
            ),

            "zero_distance_pairs": int(
                np.count_nonzero(distances == 0)
            ),

            "validation_passed": passed,

            "validation_errors": errors
        }

    return {
        "sequence_count": sequence_count,

        "alignment_length":
            results["alignment_length"],

        "matrix_shape": (
            sequence_count,
            sequence_count
        ),

        "unique_pair_count":
            len(results["pairwise_records"]),

        "minimum_callable_count": int(
            np.min(callable_counts)
        ),

        "maximum_callable_count": int(
            np.max(callable_counts)
        ),

        "mean_callable_count": float(
            np.mean(callable_counts)
        ),

        "minimum_callable_ratio": float(
            np.min(callable_ratios)
        ),

        "maximum_callable_ratio": float(
            np.max(callable_ratios)
        ),

        "mean_callable_ratio": float(
            np.mean(callable_ratios)
        ),

        "model_statistics": model_statistics
    }


# ============================================================
# MAIN DISTANCE ANALYSIS
# ============================================================

def analyze_genetic_distances(data):
    """Perform complete genetic distance analysis."""

    sequence_ids, alignment_matrix = (
        prepare_alignment_matrix(data)
    )

    results = build_distance_matrices(
        sequence_ids,
        alignment_matrix
    )

    for model, matrix in (
        results["distance_matrices"].items()
    ):

        passed, errors = validate_distance_matrix(
            matrix
        )

        if not passed:
            raise ValueError(
                f"Invalid {model} distance matrix:\n"
                + "\n".join(errors)
            )

    results["summary"] = summarize_distance_matrices(
        results
    )

    return results


# ============================================================
# DISTANCE MATRIX REPORT
# ============================================================

def print_distance_matrix_report(results):
    """Print genetic distance analysis results."""

    summary = results["summary"]

    precision = PHYLOGENETIC_DISTANCE_PRECISION

    print("\nGENETIC DISTANCE MATRIX REPORT")
    print("=" * 65)

    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(
        f"Total sequences        : "
        f"{summary['sequence_count']}"
    )

    print(
        f"Alignment length       : "
        f"{summary['alignment_length']}"
    )

    print(
        f"Matrix shape           : "
        f"{summary['matrix_shape']}"
    )

    print(
        f"Unique genome pairs    : "
        f"{summary['unique_pair_count']}"
    )

    print(
        f"Default distance model : "
        f"{results['default_model']}"
    )

    print("\nCALLABLE POSITION SUMMARY")
    print("-" * 65)

    print(
        f"Minimum callable count : "
        f"{summary['minimum_callable_count']}"
    )

    print(
        f"Maximum callable count : "
        f"{summary['maximum_callable_count']}"
    )

    print(
        f"Mean callable count    : "
        f"{summary['mean_callable_count']:.2f}"
    )

    print(
        f"Minimum callable ratio : "
        f"{summary['minimum_callable_ratio']:.4%}"
    )

    print(
        f"Maximum callable ratio : "
        f"{summary['maximum_callable_ratio']:.4%}"
    )

    print(
        f"Mean callable ratio    : "
        f"{summary['mean_callable_ratio']:.4%}"
    )

    for model, stats in (
        summary["model_statistics"].items()
    ):

        print(f"\n{model.upper()} SUMMARY")
        print("-" * 65)

        print(
            f"Minimum distance       : "
            f"{stats['minimum_distance']:.{precision}f}"
        )

        print(
            f"Maximum distance       : "
            f"{stats['maximum_distance']:.{precision}f}"
        )

        print(
            f"Mean distance          : "
            f"{stats['mean_distance']:.{precision}f}"
        )

        print(
            f"Median distance        : "
            f"{stats['median_distance']:.{precision}f}"
        )

        print(
            f"Standard deviation     : "
            f"{stats['standard_deviation']:.{precision}f}"
        )

        print(
            f"Zero-distance pairs    : "
            f"{stats['zero_distance_pairs']}"
        )

        status = (
            "PASSED"
            if stats["validation_passed"]
            else "FAILED"
        )

        print(f"Matrix validation      : {status}")

    print("=" * 65)
    print("Genetic distance analysis: SUCCESS")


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

        results = analyze_genetic_distances(data)

        print_distance_matrix_report(results)

    except (OSError, ValueError) as error:

        print(
            f"\nGenetic distance analysis failed: {error}"
        )

        raise SystemExit(1)