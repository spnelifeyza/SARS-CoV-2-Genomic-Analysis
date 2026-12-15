
"""Implement the Needleman-Wunsch global alignment algorithm."""

import numpy as np

from src.config import (
    MATCH_SCORE,
    MISMATCH_SCORE,
    GAP_SCORE
)


def needleman_wunsch(
    sequence_a,
    sequence_b,
    match_score=MATCH_SCORE,
    mismatch_score=MISMATCH_SCORE,
    gap_score=GAP_SCORE
):
    """Perform global alignment using dynamic programming."""

    sequence_a = str(sequence_a).upper()
    sequence_b = str(sequence_b).upper()

    m = len(sequence_a)
    n = len(sequence_b)

    # Initialize scoring matrix
    score_matrix = np.zeros(
        (m + 1, n + 1),
        dtype=np.int32
    )

    # Initialize first column
    for i in range(1, m + 1):

        score_matrix[i, 0] = i * gap_score

    # Initialize first row
    for j in range(1, n + 1):

        score_matrix[0, j] = j * gap_score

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
                diagonal,
                up,
                left
            )

    # Traceback
    aligned_a = []
    aligned_b = []

    i = m
    j = n

    while i > 0 or j > 0:

        if i > 0 and j > 0:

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

                continue

        if i > 0 and score_matrix[i, j] == (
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
        "alignment_score": int(score_matrix[m, n]),
        "alignment_length": len(aligned_a),
        "matrix_shape": score_matrix.shape
    }

