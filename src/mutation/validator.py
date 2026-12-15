
"""Validate aligned genomic data before mutation analysis."""

from collections import Counter

from src.config import (
    REFERENCE_SEQUENCE_ID,
    REFERENCE_GENOME_LENGTH,
    EXPECTED_REFERENCE_COUNT,
    MIN_GENOMES_PER_VARIANT,
    VARIANTS,
    VALID_ALIGNED_NUCLEOTIDES,
    GAP_CHARACTER
)

from src.mutation.loader import load_mutation_data


def validate_mutation_input(data):
    """Validate sequences, reference genome and metadata."""

    sequences = data["sequences"]
    reference = data["reference"]
    query_sequences = data["query_sequences"]
    metadata = data["metadata"]

    errors = []

    sequence_ids = [
        record.id
        for record in sequences
    ]

    # Verify sufficient genomic sequences
    if len(sequences) < 2:
        errors.append(
            "At least two sequences are required."
        )

    # Verify unique sequence identifiers
    if len(sequence_ids) != len(set(sequence_ids)):
        errors.append(
            "Duplicate FASTA sequence identifiers detected."
        )

    # Verify reference genome count
    reference_count = sequence_ids.count(
        REFERENCE_SEQUENCE_ID
    )

    if reference_count != EXPECTED_REFERENCE_COUNT:
        errors.append(
            f"Invalid reference genome count: "
            f"{reference_count}"
        )

    # Verify reference genome identifier
    if reference.id != REFERENCE_SEQUENCE_ID:
        errors.append(
            f"Invalid reference identifier: {reference.id}"
        )

    # Verify reference genome length
    reference_sequence = str(reference.seq)

    ungapped_reference = reference_sequence.replace(
        GAP_CHARACTER, ""
    )

    if len(ungapped_reference) != REFERENCE_GENOME_LENGTH:
        errors.append(
            f"Invalid reference genome length: "
            f"{len(ungapped_reference)} bp"
        )

    # Verify aligned sequence lengths
    alignment_lengths = {
        len(record.seq)
        for record in sequences
    }

    if len(alignment_lengths) != 1:
        errors.append(
            "Aligned sequences have different lengths."
        )

    # Verify sequence content
    for record in sequences:

        sequence = str(record.seq)

        if not record.id.strip():
            errors.append(
                "Empty sequence identifier detected."
            )

        if not sequence:
            errors.append(
                f"Empty sequence detected: {record.id}"
            )

        elif not sequence.replace(GAP_CHARACTER, ""):
            errors.append(
                f"All-gap sequence detected: {record.id}"
            )

        invalid_characters = (
            set(sequence) - VALID_ALIGNED_NUCLEOTIDES
        )

        if invalid_characters:
            errors.append(
                f"Invalid characters in {record.id}: "
                f"{sorted(invalid_characters)}"
            )

    # Verify sequence and metadata counts
    if len(sequences) != len(metadata):
        errors.append(
            "Sequence and metadata counts do not match."
        )

    # Verify metadata identifiers
    if "Sequence_ID" not in metadata.columns:

        errors.append(
            "Sequence_ID column is missing from metadata."
        )

    else:

        metadata_ids = metadata["Sequence_ID"].tolist()

        if metadata["Sequence_ID"].duplicated().any():
            errors.append(
                "Duplicate metadata identifiers detected."
            )

        missing_metadata = (
            set(sequence_ids) - set(metadata_ids)
        )

        missing_sequences = (
            set(metadata_ids) - set(sequence_ids)
        )

        if missing_metadata:
            errors.append(
                f"Missing metadata records: "
                f"{sorted(missing_metadata)}"
            )

        if missing_sequences:
            errors.append(
                f"Missing FASTA sequences: "
                f"{sorted(missing_sequences)}"
            )

    # Verify variant identifiers and distribution
    variant_counts = Counter()

    for record in query_sequences:

        variant, separator, accession = (
            record.id.partition("_")
        )

        variant = variant.lower()

        if not separator or not accession.strip():
            errors.append(
                f"Invalid sequence identifier: {record.id}"
            )

            continue

        if variant not in VARIANTS:
            errors.append(
                f"Unknown variant in {record.id}: "
                f"{variant}"
            )

            continue

        variant_counts[variant] += 1

    # Verify minimum genome count per variant
    for variant in VARIANTS:

        if variant_counts[variant] < MIN_GENOMES_PER_VARIANT:
            errors.append(
                f"Insufficient genomes for {variant}: "
                f"{variant_counts[variant]}"
            )

    # Detect all-gap alignment columns
    if sequences and len(alignment_lengths) == 1:

        aligned_sequences = [
            str(record.seq)
            for record in sequences
        ]

        all_gap_columns = [
            index
            for index, column in enumerate(
                zip(*aligned_sequences), start=1
            )
            if all(
                nucleotide == GAP_CHARACTER
                for nucleotide in column
            )
        ]

        if all_gap_columns:
            errors.append(
                f"All-gap alignment columns detected: "
                f"{all_gap_columns}"
            )

    return not errors, errors


def print_mutation_validation_report(
    data,
    passed,
    errors
):
    """Print mutation input validation results."""

    sequences = data["sequences"]
    reference = data["reference"]
    metadata = data["metadata"]

    print("\nMUTATION VALIDATION REPORT")
    print("=" * 65)

    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(f"Total sequences        : {len(sequences)}")
    print(f"Metadata records       : {len(metadata)}")
    print(f"Reference ID           : {reference.id}")
    print(f"Alignment length       : {len(reference.seq)}")

    print("\nVALIDATION RESULTS")
    print("-" * 65)

    if errors:

        for error in errors:
            print(f"- {error}")

    else:

        print("All mutation input checks passed.")

    print(f"\nTotal validation errors: {len(errors)}")

    print("=" * 65)

    print(
        "Mutation input validation: "
        + ("PASSED" if passed else "FAILED")
    )


if __name__ == "__main__":

    try:

        data = load_mutation_data()

        passed, errors = validate_mutation_input(data)

        print_mutation_validation_report(
            data,
            passed,
            errors
        )

        if not passed:
            raise SystemExit(1)

    except (OSError, ValueError) as error:

        print(f"\nMutation validation failed: {error}")

        raise SystemExit(1)
