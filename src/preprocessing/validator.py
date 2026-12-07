
"""Validate genomic sequence quality and dataset integrity."""

from src.config import (
    MIN_SEQUENCE_LENGTH,
    MAX_SEQUENCE_LENGTH,
    MAX_N_PERCENTAGE,
    REFERENCE_ACCESSION,
    VALID_NUCLEOTIDES,
    STANDARD_NUCLEOTIDES
)


def validate_sequence(record):
    """Validate an individual genomic sequence."""

    sequence = str(record.seq).upper()
    length = len(sequence)

    # Calculate nucleotide quality metrics
    n_count = sequence.count("N")

    ambiguous_count = sum(
        nucleotide not in STANDARD_NUCLEOTIDES
        for nucleotide in sequence
    )

    n_percentage = (
        n_count / length * 100 if length else 0.0
    )

    ambiguous_percentage = (
        ambiguous_count / length * 100 if length else 0.0
    )

    invalid_characters = set(sequence) - VALID_NUCLEOTIDES

    errors = []

    # Validate sequence length
    if not MIN_SEQUENCE_LENGTH <= length <= MAX_SEQUENCE_LENGTH:
        errors.append("Invalid sequence length")

    # Validate N percentage
    if n_percentage > MAX_N_PERCENTAGE:
        errors.append("N percentage exceeds threshold")

    # Validate nucleotide characters
    if invalid_characters:
        errors.append(
            f"Invalid characters: {sorted(invalid_characters)}"
        )

    return {
        "accession": record.id,
        "length": length,
        "n_count": n_count,
        "n_percentage": n_percentage,
        "ambiguous_count": ambiguous_count,
        "ambiguous_percentage": ambiguous_percentage,
        "valid": len(errors) == 0,
        "errors": errors
    }


def validate_dataset(datasets):
    """Validate all reference and variant genomes."""

    results = []
    seen_accessions = set()
    dataset_errors = []

    for name, data in datasets.items():

        sequences = data["sequences"]
        expected_count = 1 if name == "reference" else 5

        # Check expected sequence count
        if len(sequences) != expected_count:
            dataset_errors.append(
                f"{name}: Expected {expected_count} sequences, "
                f"found {len(sequences)}"
            )

        for record in sequences:

            result = validate_sequence(record)
            result["variant"] = name

            # Check duplicate accession
            if record.id in seen_accessions:
                result["errors"].append("Duplicate accession")

            seen_accessions.add(record.id)

            # Validate reference accession
            if name == "reference":
                if record.id != REFERENCE_ACCESSION:
                    result["errors"].append(
                        "Incorrect reference accession"
                    )

            result["valid"] = len(result["errors"]) == 0

            results.append(result)

    return results, dataset_errors


def print_validation_report(results, dataset_errors):
    """Display sequence validation results."""

    print("\nSEQUENCE VALIDATION REPORT")
    print("-" * 85)

    print(
        f"{'Variant':<12}"
        f"{'Accession':<16}"
        f"{'Length':<10}"
        f"{'N (%)':<12}"
        f"{'Ambiguous (%)':<18}"
        f"{'Status':<10}"
    )

    print("-" * 85)

    for result in results:

        status = "PASS" if result["valid"] else "FAIL"

        print(
            f"{result['variant']:<12}"
            f"{result['accession']:<16}"
            f"{result['length']:<10}"
            f"{result['n_percentage']:<12.4f}"
            f"{result['ambiguous_percentage']:<18.4f}"
            f"{status:<10}"
        )

        for error in result["errors"]:
            print(f"  Error: {error}")

    passed = sum(result["valid"] for result in results)
    failed = len(results) - passed

    print("-" * 85)
    print(f"Total sequences: {len(results)}")
    print(f"Passed: {passed}")
    print(f"Failed: {failed}")

    for error in dataset_errors:
        print(f"Dataset error: {error}")

    if failed == 0 and not dataset_errors and len(results) == 26:
        print("Dataset validation: PASSED")
    else:
        print("Dataset validation: FAILED")
