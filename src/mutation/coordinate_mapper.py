
"""Map alignment positions to reference genome coordinates."""

from src.config import (
    GAP_CHARACTER,
    REFERENCE_GENOME_LENGTH
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input


def build_coordinate_map(reference_sequence):
    """Build bidirectional reference coordinate mappings."""

    reference_sequence = str(reference_sequence)

    if not reference_sequence:
        raise ValueError(
            "Reference sequence cannot be empty."
        )

    alignment_to_reference = {}
    reference_to_alignment = {}
    insertion_anchors = {}

    reference_position = 0

    for alignment_position, nucleotide in enumerate(
        reference_sequence, start=1
    ):

        # Handle reference gap positions
        if nucleotide == GAP_CHARACTER:

            alignment_to_reference[
                alignment_position
            ] = None

            insertion_anchors[
                alignment_position
            ] = reference_position

        else:

            # Advance the reference coordinate
            reference_position += 1

            alignment_to_reference[
                alignment_position
            ] = reference_position

            reference_to_alignment[
                reference_position
            ] = alignment_position

    if reference_position == 0:
        raise ValueError(
            "Reference sequence contains only gaps."
        )

    return {
        "alignment_to_reference": alignment_to_reference,
        "reference_to_alignment": reference_to_alignment,
        "insertion_anchors": insertion_anchors,
        "alignment_length": len(reference_sequence),
        "reference_length": reference_position,
        "gap_count": len(insertion_anchors)
    }


def print_coordinate_mapping_report(coordinate_map):
    """Print reference coordinate mapping results."""

    alignment_to_reference = (
        coordinate_map["alignment_to_reference"]
    )

    reference_to_alignment = (
        coordinate_map["reference_to_alignment"]
    )

    insertion_anchors = (
        coordinate_map["insertion_anchors"]
    )

    print("\nCOORDINATE MAPPING REPORT")
    print("=" * 65)

    print("\nMAPPING SUMMARY")
    print("-" * 65)

    print(
        f"Alignment length       : "
        f"{coordinate_map['alignment_length']}"
    )

    print(
        f"Reference length       : "
        f"{coordinate_map['reference_length']} bp"
    )

    print(
        f"Reference gap count    : "
        f"{coordinate_map['gap_count']}"
    )

    print(
        f"Alignment mappings     : "
        f"{len(alignment_to_reference)}"
    )

    print(
        f"Reference mappings     : "
        f"{len(reference_to_alignment)}"
    )

    print(
        f"Insertion anchors      : "
        f"{len(insertion_anchors)}"
    )

    print("\nREFERENCE GAP POSITIONS")
    print("-" * 65)

    print(
        f"{'Alignment Position':<24}"
        f"{'Reference Position':<24}"
        f"{'Anchor Position'}"
    )

    for alignment_position, anchor in insertion_anchors.items():

        print(
            f"{alignment_position:<24}"
            f"{'None':<24}"
            f"{anchor}"
        )

    print("\nCOORDINATE MAPPING EXAMPLES")
    print("-" * 65)

    example_positions = [
        1,
        1000,
        10000,
        22517,
        23185,
        REFERENCE_GENOME_LENGTH
    ]

    for reference_position in example_positions:

        if reference_position in reference_to_alignment:

            alignment_position = reference_to_alignment[
                reference_position
            ]

            print(
                f"Reference {reference_position:>5} "
                f"-> Alignment {alignment_position:>5}"
            )

    print("=" * 65)
    print("Coordinate mapping: SUCCESS")


if __name__ == "__main__":

    try:

        data = load_mutation_data()

        passed, errors = validate_mutation_input(data)

        if not passed:
            raise ValueError(
                "Input validation failed:\n"
                + "\n".join(errors)
            )

        coordinate_map = build_coordinate_map(
            data["reference"].seq
        )

        print_coordinate_mapping_report(
            coordinate_map
        )

    except (OSError, ValueError) as error:

        print(f"\nCoordinate mapping failed: {error}")

        raise SystemExit(1)
