
"""Implement the Smith-Waterman local alignment algorithm."""

import numpy as np

from src.config import (
    MATCH_SCORE,
    MISMATCH_SCORE,
    GAP_SCORE
)


def smith_waterman(
    sequence_a,
    sequence_b,
    match_score=MATCH_SCORE,
    mismatch_score=MISMATCH_SCORE,
    gap_score=GAP_SCORE
):
    """Perform local alignment using dynamic programming."""

    sequence_a = str(sequence_a).upper()
    sequence_b = str(sequence_b).upper()

    m = len(sequence_a)
    n = len(sequence_b)

    # Initialize scoring matrix
    score_matrix = np.zeros(
        (m + 1, n + 1),
        dtype=np.int32
    )

    max_score = 0
    max_position = (0, 0)

    # Fill dynamic programming matrix
    for i in range(1, m + 1):

        for j in range(1, n + 1):

            substitution_score = (
                match_score
                if sequence_a[i - 1] == sequence_b[j - 1]
                else mismatch_score
            )

            diagonal = (
                score_matrix[i - 1, j - 1]
                + substitution_score
            )

            up = (
                score_matrix[i - 1, j]
                + gap_score
            )

            left = (
                score_matrix[i, j - 1]
                + gap_score
            )

            score_matrix[i, j] = max(
                0,
                diagonal,
                up,
                left
            )

            # Track the highest-scoring cell
            if score_matrix[i, j] > max_score:

                max_score = int(score_matrix[i, j])
                max_position = (i, j)

    # Start traceback from the highest-scoring cell
    i, j = max_position

    end_a = i
    end_b = j

    aligned_a = []
    aligned_b = []

    # Stop traceback when a zero-scoring cell is reached
    while i > 0 and j > 0 and score_matrix[i, j] > 0:

        substitution_score = (
            match_score
            if sequence_a[i - 1] == sequence_b[j - 1]
            else mismatch_score
        )

        if score_matrix[i, j] == (
            score_matrix[i - 1, j - 1]
            + substitution_score
        ):

            aligned_a.append(sequence_a[i - 1])
            aligned_b.append(sequence_b[j - 1])

            i -= 1
            j -= 1

        elif score_matrix[i, j] == (
            score_matrix[i - 1, j]
            + gap_score
        ):

            aligned_a.append(sequence_a[i - 1])
            aligned_b.append("-")

            i -= 1

        else:

            aligned_a.append("-")
            aligned_b.append(sequence_b[j - 1])

            j -= 1

    aligned_a = "".join(reversed(aligned_a))
    aligned_b = "".join(reversed(aligned_b))

    return {
        "aligned_sequence_a": aligned_a,
        "aligned_sequence_b": aligned_b,
        "alignment_score": max_score,
        "alignment_length": len(aligned_a),
        "start_a": i,
        "end_a": end_a,
        "start_b": j,
        "end_b": end_b,
        "matrix_shape": score_matrix.shape
    }

