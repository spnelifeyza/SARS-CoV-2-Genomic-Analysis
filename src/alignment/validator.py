
"""Validate multiple sequence alignment output and sequence integrity."""

from Bio import SeqIO

from src.config import (
    BASE_DIR,
    ALIGNMENT_INPUT_FASTA,
    ALIGNMENT_OUTPUT_FASTA,
    VALID_NUCLEOTIDES
)


def load_aligned_sequences():
    """Load aligned genomic sequences from the MAFFT output."""

    if not ALIGNMENT_OUTPUT_FASTA.is_file():
        raise FileNotFoundError(
            f"Aligned FASTA file not found: "
            f"{ALIGNMENT_OUTPUT_FASTA}"
        )

    return list(
        SeqIO.parse(
            ALIGNMENT_OUTPUT_FASTA,
            "fasta"
        )
    )


def validate_alignment():
    """Verify alignment structure and original sequence integrity."""

    original_sequences = list(
        SeqIO.parse(
            ALIGNMENT_INPUT_FASTA,
            "fasta"
        )
    )

    aligned_sequences = load_aligned_sequences()

    errors = []

    original_ids = [
        record.id
        for record in original_sequences
    ]

    aligned_ids = [
        record.id
        for record in aligned_sequences
    ]

    aligned_lengths = [
        len(record.seq)
        for record in aligned_sequences
    ]

    original_map = {
        record.id: str(record.seq).upper()
        for record in original_sequences
    }

    valid_characters = VALID_NUCLEOTIDES | {"-"}

    # Verify sequence count
    sequence_count_valid = (
        len(original_sequences) >= 2
        and len(original_sequences)
        == len(aligned_sequences)
    )

    if not sequence_count_valid:
        errors.append(
            "Original and aligned sequence counts do not match "
            "or insufficient sequences are available."
        )

    # Verify unique identifiers
    unique_ids_valid = (
        len(original_ids) == len(set(original_ids))
        and len(aligned_ids) == len(set(aligned_ids))
        and all(identifier.strip() for identifier in aligned_ids)
    )

    if not unique_ids_valid:
        errors.append(
            "Invalid or duplicate sequence identifiers detected."
        )

    # Verify sequence identifiers
    sequence_ids_valid = (
        set(original_ids) == set(aligned_ids)
    )

    if not sequence_ids_valid:
        errors.append(
            "Original and aligned sequence identifiers do not match."
        )

    # Verify sequence order
    sequence_order_valid = (
        original_ids == aligned_ids
    )

    if not sequence_order_valid:
        errors.append(
            "Original sequence order was not preserved."
        )

    # Verify alignment length
    alignment_length_valid = (
        bool(aligned_lengths)
        and len(set(aligned_lengths)) == 1
        and aligned_lengths[0] > 0
    )

    if not alignment_length_valid:
        errors.append(
            "Aligned sequences have invalid or unequal lengths."
        )

    # Verify nucleotide content and sequence integrity
    invalid_character_records = []
    integrity_errors = []

    for record in aligned_sequences:

        aligned_sequence = str(record.seq).upper()

        invalid_characters = (
            set(aligned_sequence) - valid_characters
        )

        if invalid_characters:

            invalid_character_records.append(
                record.id
            )

            errors.append(
                f"Invalid characters in {record.id}: "
                f"{sorted(invalid_characters)}"
            )

        ungapped_sequence = aligned_sequence.replace(
            "-", ""
        )

        if (
            record.id not in original_map
            or ungapped_sequence != original_map[record.id]
        ):

            integrity_errors.append(record.id)

            errors.append(
                f"Sequence integrity mismatch: {record.id}"
            )

    characters_valid = (
        bool(aligned_sequences)
        and not invalid_character_records
    )

    sequence_integrity_valid = (
        sequence_count_valid
        and unique_ids_valid
        and sequence_ids_valid
        and not integrity_errors
    )

    # Verify alignment columns
    all_gap_columns = []

    if alignment_length_valid:

        aligned_strings = [
            str(record.seq)
            for record in aligned_sequences
        ]

        for position, column in enumerate(
            zip(*aligned_strings),
            start=1
        ):

            if all(base == "-" for base in column):

                all_gap_columns.append(position)

    alignment_columns_valid = (
        alignment_length_valid
        and not all_gap_columns
    )

    if all_gap_columns:

        errors.append(
            f"All-gap alignment columns detected: "
            f"{len(all_gap_columns)}"
        )

    validation_results = {
        "sequence_count": sequence_count_valid,
        "unique_identifiers": unique_ids_valid,
        "sequence_identifiers": sequence_ids_valid,
        "sequence_order": sequence_order_valid,
        "alignment_length": alignment_length_valid,
        "valid_characters": characters_valid,
        "sequence_integrity": sequence_integrity_valid,
        "alignment_columns": alignment_columns_valid
    }

    return {
        "original_sequence_count": len(original_sequences),
        "aligned_sequence_count": len(aligned_sequences),
        "alignment_length": (
            aligned_lengths[0]
            if alignment_length_valid
            else None
        ),
        "all_gap_column_count": len(all_gap_columns),
        "validation_results": validation_results,
        "errors": errors,
        "passed": (
            all(validation_results.values())
            and not errors
        )
    }


def print_alignment_validation_report(results):
    """Print alignment validation results."""

    print("\nALIGNMENT VALIDATION REPORT")
    print("=" * 65)

    print("\nALIGNMENT FILES")
    print("-" * 65)

    print(
        "Original FASTA: "
        + ALIGNMENT_INPUT_FASTA
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        "Aligned FASTA: "
        + ALIGNMENT_OUTPUT_FASTA
        .relative_to(BASE_DIR).as_posix()
    )

    print("\nALIGNMENT SUMMARY")
    print("-" * 65)

    print(
        f"Original sequences : "
        f"{results['original_sequence_count']}"
    )

    print(
        f"Aligned sequences  : "
        f"{results['aligned_sequence_count']}"
    )

    alignment_length = results["alignment_length"]

    print(
        f"Alignment length   : "
        + (
            f"{alignment_length} columns"
            if alignment_length is not None
            else "Invalid"
        )
    )

    print(
        f"All-gap columns    : "
        f"{results['all_gap_column_count']}"
    )

    print("\nVALIDATION RESULTS")
    print("-" * 65)

    for check, passed in (
        results["validation_results"].items()
    ):

        check_name = (
            check.replace("_", " ").capitalize()
        )

        status = "PASS" if passed else "FAIL"

        print(f"{check_name:<45}{status}")

    if results["errors"]:

        print("\nVALIDATION ERRORS")
        print("-" * 65)

        for error in results["errors"]:

            print(f"- {error}")

    passed_checks = sum(
        results["validation_results"].values()
    )

    total_checks = len(
        results["validation_results"]
    )

    print("\nVALIDATION SUMMARY")
    print("-" * 65)

    print(
        f"Passed checks: "
        f"{passed_checks}/{total_checks}"
    )

    print("=" * 65)

    print(
        "Alignment validation: "
        + (
            "PASSED"
            if results["passed"]
            else "FAILED"
        )
    )


if __name__ == "__main__":

    try:

        results = validate_alignment()

        print_alignment_validation_report(
            results
        )

        if not results["passed"]:
            raise SystemExit(1)

    except (OSError, ValueError) as error:

        print(f"\nAlignment validation failed: {error}")

        raise SystemExit(1)
