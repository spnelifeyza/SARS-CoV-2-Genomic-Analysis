
"""Implement k-mer-based dot plot analysis for nucleotide sequences."""

from collections import defaultdict

import numpy as np

from src.config import (
    DOT_PLOT_KMER_SIZE,
    STANDARD_NUCLEOTIDES
)


def build_kmer_index(sequence, kmer_size):
    """Build an index of valid k-mers and their starting positions."""

    sequence = str(sequence).upper()

    if kmer_size < 1:
        raise ValueError(
            "K-mer size must be greater than zero."
        )

    if kmer_size > len(sequence):
        raise ValueError(
            "K-mer size exceeds sequence length."
        )

    kmer_index = defaultdict(list)

    for position in range(
        len(sequence) - kmer_size + 1
    ):

        kmer = sequence[
            position:position + kmer_size
        ]

        # Exclude ambiguous nucleotides
        if not set(kmer).issubset(
            STANDARD_NUCLEOTIDES
        ):
            continue

        kmer_index[kmer].append(position)

    return dict(kmer_index)


def generate_dot_plot(
    sequence_a,
    sequence_b,
    kmer_size=DOT_PLOT_KMER_SIZE
):
    """Generate matching k-mer coordinates for a dot plot."""

    sequence_a = str(sequence_a).upper()
    sequence_b = str(sequence_b).upper()

    index_a = build_kmer_index(
        sequence_a,
        kmer_size
    )

    index_b = build_kmer_index(
        sequence_b,
        kmer_size
    )

    x_coordinates = []
    y_coordinates = []

    # Identify shared k-mers
    shared_kmers = (
        index_a.keys() & index_b.keys()
    )

    # Generate all matching coordinate pairs
    for kmer in sorted(shared_kmers):

        for position_a in index_a[kmer]:

            for position_b in index_b[kmer]:

                x_coordinates.append(position_a)
                y_coordinates.append(position_b)

    x_coordinates = np.array(
        x_coordinates,
        dtype=np.int32
    )

    y_coordinates = np.array(
        y_coordinates,
        dtype=np.int32
    )

    # Calculate valid k-mer counts
    valid_kmers_a = sum(
        len(positions)
        for positions in index_a.values()
    )

    valid_kmers_b = sum(
        len(positions)
        for positions in index_b.values()
    )

    # Count matches at identical sequence positions
    diagonal_matches = int(
        np.count_nonzero(
            x_coordinates == y_coordinates
        )
    )

    total_matches = len(x_coordinates)

    off_diagonal_matches = (
        total_matches - diagonal_matches
    )

    # Calculate comparable same-position windows
    comparable_windows = 0

    for position in range(
        min(len(sequence_a), len(sequence_b))
        - kmer_size + 1
    ):

        kmer_a = sequence_a[
            position:position + kmer_size
        ]

        kmer_b = sequence_b[
            position:position + kmer_size
        ]

        if (
            set(kmer_a).issubset(
                STANDARD_NUCLEOTIDES
            )
            and set(kmer_b).issubset(
                STANDARD_NUCLEOTIDES
            )
        ):

            comparable_windows += 1

    diagonal_match_percentage = (
        diagonal_matches / comparable_windows * 100
        if comparable_windows > 0
        else None
    )

    return {
        "sequence_a_length": len(sequence_a),
        "sequence_b_length": len(sequence_b),
        "kmer_size": kmer_size,
        "valid_kmers_a": valid_kmers_a,
        "valid_kmers_b": valid_kmers_b,
        "unique_shared_kmers": len(shared_kmers),
        "total_matches": total_matches,
        "diagonal_matches": diagonal_matches,
        "off_diagonal_matches": off_diagonal_matches,
        "comparable_windows": comparable_windows,
        "diagonal_match_percentage": (
            diagonal_match_percentage
        ),
        "x_coordinates": x_coordinates,
        "y_coordinates": y_coordinates
    }


def validate_dot_plot(
    sequence_a,
    sequence_b,
    results
):
    """Validate dot plot coordinates and matching k-mers."""

    sequence_a = str(sequence_a).upper()
    sequence_b = str(sequence_b).upper()

    kmer_size = results["kmer_size"]

    x_coordinates = results["x_coordinates"]
    y_coordinates = results["y_coordinates"]

    if len(x_coordinates) != len(y_coordinates):

        raise ValueError(
            "Dot plot coordinate count mismatch."
        )

    if len(x_coordinates) != results["total_matches"]:

        raise ValueError(
            "Dot plot match count mismatch."
        )

    for x, y in zip(
        x_coordinates,
        y_coordinates
    ):

        if not (
            0 <= x <= len(sequence_a) - kmer_size
            and
            0 <= y <= len(sequence_b) - kmer_size
        ):

            raise ValueError(
                "Dot plot coordinate out of bounds."
            )

        kmer_a = sequence_a[x:x + kmer_size]
        kmer_b = sequence_b[y:y + kmer_size]

        if kmer_a != kmer_b:

            raise ValueError(
                "Invalid k-mer match."
            )

        if not set(kmer_a).issubset(
            STANDARD_NUCLEOTIDES
        ):

            raise ValueError(
                "Ambiguous k-mer detected."
            )

    if (
        results["diagonal_matches"]
        + results["off_diagonal_matches"]
        != results["total_matches"]
    ):

        raise ValueError(
            "Dot plot match accounting mismatch."
        )

    if (
        results["diagonal_matches"]
        > results["comparable_windows"]
    ):

        raise ValueError(
            "Invalid diagonal match count."
        )

    return True

