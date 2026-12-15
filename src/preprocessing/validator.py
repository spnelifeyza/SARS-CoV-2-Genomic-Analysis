
"""Validate genomic sequences and dynamic dataset requirements."""

from src.config import (
    VARIANTS,
    REFERENCE_ACCESSION,
    EXPECTED_REFERENCE_COUNT,
    MIN_GENOMES_PER_VARIANT,
    MIN_SEQUENCE_LENGTH,
    MAX_SEQUENCE_LENGTH,
    MAX_N_PERCENTAGE,
    VALID_NUCLEOTIDES,
    STANDARD_NUCLEOTIDES
)


def validate_sequence(record):
    """Validate sequence length and nucleotide quality."""

    sequence = str(record.seq).upper()
    length = len(sequence)

    n_count = sequence.count("N")

    ambiguous_count = sum(
        nucleotide not in STANDARD_NUCLEOTIDES
        for nucleotide in sequence
    )

    n_percentage = (
        n_count / length * 100
        if length else 0.0
    )

    ambiguous_percentage = (
        ambiguous_count / length * 100
        if length else 0.0
    )

    errors = []

    if not MIN_SEQUENCE_LENGTH <= length <= MAX_SEQUENCE_LENGTH:

        errors.append(
            f"Invalid sequence length: {length}"
        )

    invalid_nucleotides = (
        set(sequence) - VALID_NUCLEOTIDES
    )

    if invalid_nucleotides:

        errors.append(
            "Invalid nucleotides: "
            + ", ".join(sorted(invalid_nucleotides))
        )

    if n_percentage > MAX_N_PERCENTAGE:

        errors.append(
            f"N percentage exceeds {MAX_N_PERCENTAGE}%."
        )

    return {
        "accession": record.id,
        "length": length,
        "n_count": n_count,
        "n_percentage": n_percentage,
        "ambiguous_count": ambiguous_count,
        "ambiguous_percentage": ambiguous_percentage,
        "valid": not errors,
        "errors": errors
    }


def validate_dataset(datasets):
    """Validate all configured genomic groups."""

    results = []
    dataset_errors = []
    seen_accessions = set()

    expected_groups = {"reference", *VARIANTS}
    actual_groups = set(datasets)

    for variant in sorted(expected_groups - actual_groups):

        dataset_errors.append(
            f"Missing genomic group: {variant}"
        )

    for variant in sorted(actual_groups - expected_groups):

        dataset_errors.append(
            f"Unexpected genomic group: {variant}"
        )

    for variant, data in datasets.items():

        records = data["sequences"]

        if variant == "reference":

            if len(records) != EXPECTED_REFERENCE_COUNT:

                dataset_errors.append(
                    f"Expected {EXPECTED_REFERENCE_COUNT} "
                    "reference genome."
                )

        elif len(records) < MIN_GENOMES_PER_VARIANT:

            dataset_errors.append(
                f"{variant}: insufficient genomic sequences."
            )

        for record in records:

            result = validate_sequence(record)

            result["variant"] = variant

            if record.id in seen_accessions:

                result["errors"].append(
                    "Duplicate accession."
                )

            seen_accessions.add(record.id)

            if (
                variant == "reference"
                and record.id != REFERENCE_ACCESSION
            ):

                result["errors"].append(
                    "Incorrect reference accession."
                )

            result["valid"] = not result["errors"]

            results.append(result)

    return results, dataset_errors


def print_validation_report(results, dataset_errors):
    """Generate a sequence validation report."""

    print("\nSEQUENCE VALIDATION REPORT")
    print("=" * 100)

    print(
        f"{'Variant':<18}"
        f"{'Accession':<20}"
        f"{'Length':>10}"
        f"{'N (%)':>12}"
        f"{'Ambiguous (%)':>18}"
        f"{'Status':>10}"
    )

    print("-" * 100)

    for result in results:

        status = (
            "PASS" if result["valid"] else "FAIL"
        )

        print(
            f"{result['variant']:<18}"
            f"{result['accession']:<20}"
            f"{result['length']:>10}"
            f"{result['n_percentage']:>12.4f}"
            f"{result['ambiguous_percentage']:>18.4f}"
            f"{status:>10}"
        )

        for error in result["errors"]:

            print(f"  Error: {error}")

    valid_count = sum(
        result["valid"]
        for result in results
    )

    print("-" * 100)

    print(f"Total sequences: {len(results)}")
    print(f"Valid sequences: {valid_count}")
    print(f"Invalid sequences: {len(results) - valid_count}")

    if dataset_errors:

        print("\nDATASET ERRORS")

        for error in dataset_errors:

            print(f"- {error}")

    passed = (
        bool(results)
        and not dataset_errors
        and all(result["valid"] for result in results)
    )

    print("=" * 100)

    print(
        "Sequence validation: "
        + ("PASSED" if passed else "FAILED")
    )
