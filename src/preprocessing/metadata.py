
"""Validate metadata consistency for dynamically configured genomic datasets."""

import pandas as pd

from src.config import (
    VARIANTS,
    EXPECTED_LINEAGES,
    REQUIRED_METADATA_COLUMNS,
    EXPECTED_ORGANISM,
    EXPECTED_HOST,
    EXPECTED_COMPLETENESS
)


def normalize_value(value):
    """Normalize metadata values for validation."""

    if pd.isna(value):
        return ""

    return str(value).strip()


def validate_metadata(datasets):
    """Validate metadata records against genomic sequences."""

    results = []
    dataset_errors = []

    for variant in VARIANTS:

        if variant not in datasets:

            dataset_errors.append(
                f"Missing dataset: {variant}"
            )

            continue

        sequences = datasets[variant]["sequences"]
        metadata = datasets[variant]["metadata"]

        if metadata is None:

            dataset_errors.append(
                f"Missing metadata: {variant}"
            )

            continue

        missing_columns = (
            set(REQUIRED_METADATA_COLUMNS)
            - set(metadata.columns)
        )

        if missing_columns:

            dataset_errors.append(
                f"{variant}: missing columns: "
                + ", ".join(sorted(missing_columns))
            )

            continue

        if len(metadata) != len(sequences):

            dataset_errors.append(
                f"{variant}: expected {len(sequences)} "
                f"metadata records, found {len(metadata)}."
            )

        sequence_lookup = {
            record.id: record
            for record in sequences
        }

        metadata_accessions = (
            metadata["Accession"].map(normalize_value)
        )

        if metadata_accessions.eq("").any():

            dataset_errors.append(
                f"{variant}: missing accession values."
            )

        if metadata_accessions.duplicated().any():

            dataset_errors.append(
                f"{variant}: duplicate metadata accessions."
            )

        sequence_ids = set(sequence_lookup)
        metadata_ids = set(metadata_accessions)

        for accession in sorted(sequence_ids - metadata_ids):

            dataset_errors.append(
                f"{variant}: missing metadata for {accession}."
            )

        for accession in sorted(metadata_ids - sequence_ids):

            dataset_errors.append(
                f"{variant}: unexpected metadata accession "
                f"{accession}."
            )

        for _, row in metadata.iterrows():

            accession = normalize_value(row["Accession"])

            errors = []

            if accession not in sequence_lookup:

                errors.append(
                    "Accession not found in FASTA."
                )

            else:

                expected_length = len(
                    sequence_lookup[accession].seq
                )

                metadata_length = pd.to_numeric(
                    row["Length"],
                    errors="coerce"
                )

                if (
                    pd.isna(metadata_length)
                    or metadata_length != expected_length
                ):

                    errors.append(
                        "Genome length mismatch."
                    )

            if (
                normalize_value(row["Pangolin"])
                != EXPECTED_LINEAGES[variant]
            ):

                errors.append("Lineage mismatch.")

            if (
                normalize_value(row["Organism_Name"])
                != EXPECTED_ORGANISM
            ):

                errors.append("Organism mismatch.")

            if (
                normalize_value(row["Host"])
                != EXPECTED_HOST
            ):

                errors.append("Host mismatch.")

            completeness = normalize_value(
                row["Nuc_Completeness"]
            ).lower()

            if completeness != EXPECTED_COMPLETENESS:

                errors.append(
                    "Invalid nucleotide completeness."
                )

            results.append({
                "variant": variant,
                "accession": accession,
                "valid": not errors,
                "errors": errors
            })

    return results, dataset_errors


def print_metadata_report(results, dataset_errors):
    """Generate a dynamic metadata validation report."""

    print("\nMETADATA VALIDATION REPORT")
    print("=" * 75)

    print(
        f"{'Variant':<20}"
        f"{'Accession':<25}"
        f"{'Status':>10}"
    )

    print("-" * 75)

    for result in results:

        status = (
            "PASS" if result["valid"] else "FAIL"
        )

        print(
            f"{result['variant']:<20}"
            f"{result['accession']:<25}"
            f"{status:>10}"
        )

        for error in result["errors"]:

            print(f"  Error: {error}")

    valid_count = sum(
        result["valid"]
        for result in results
    )

    print("-" * 75)

    print(f"Total metadata records: {len(results)}")
    print(f"Valid metadata records: {valid_count}")
    print(f"Invalid metadata records: {len(results) - valid_count}")

    if dataset_errors:

        print("\nDATASET ERRORS")

        for error in dataset_errors:

            print(f"- {error}")

    passed = (
        bool(results)
        and not dataset_errors
        and all(result["valid"] for result in results)
    )

    print("=" * 75)

    print(
        "Metadata validation: "
        + ("PASSED" if passed else "FAILED")
    )
