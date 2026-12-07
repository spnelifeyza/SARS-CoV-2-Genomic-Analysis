
"""Validate metadata records and match them with genomic sequences."""

import pandas as pd

from src.config import (
    VARIANTS,
    EXPECTED_LINEAGES,
    REQUIRED_METADATA_COLUMNS,
    EXPECTED_ORGANISM,
    EXPECTED_HOST,
    EXPECTED_COMPLETENESS
)


def validate_metadata(datasets):
    """Validate metadata and match records with genomic sequences."""

    results = []
    dataset_errors = []

    for variant in VARIANTS:

        sequences = datasets[variant]["sequences"]
        metadata = datasets[variant]["metadata"]

        # Check required columns
        missing_columns = (
            set(REQUIRED_METADATA_COLUMNS) - set(metadata.columns)
        )

        if missing_columns:
            dataset_errors.append(
                f"{variant}: Missing columns "
                f"{sorted(missing_columns)}"
            )
            continue

        # Check metadata count
        if len(metadata) != 5:
            dataset_errors.append(
                f"{variant}: Expected 5 metadata records, "
                f"found {len(metadata)}"
            )

        # Check missing accession values
        if metadata["Accession"].isna().any():
            dataset_errors.append(
                f"{variant}: Missing accession values"
            )

        # Check duplicate accessions
        if metadata["Accession"].duplicated().any():
            dataset_errors.append(
                f"{variant}: Duplicate metadata accessions"
            )

        # Compare FASTA and metadata accessions
        fasta_accessions = {
            record.id for record in sequences
        }

        metadata_accessions = set(
            metadata["Accession"].dropna()
        )

        missing_accessions = (
            fasta_accessions - metadata_accessions
        )

        extra_accessions = (
            metadata_accessions - fasta_accessions
        )

        if missing_accessions:
            dataset_errors.append(
                f"{variant}: Missing metadata for "
                f"{sorted(missing_accessions)}"
            )

        if extra_accessions:
            dataset_errors.append(
                f"{variant}: Unexpected metadata records "
                f"{sorted(extra_accessions)}"
            )

        # Validate individual metadata records
        for record in sequences:

            errors = []

            matched_rows = metadata[
                metadata["Accession"] == record.id
            ]

            if len(matched_rows) != 1:
                errors.append(
                    "Expected exactly one metadata record"
                )

            else:
                row = matched_rows.iloc[0]

                # Validate Pango lineage
                if row["Pangolin"] != EXPECTED_LINEAGES[variant]:
                    errors.append("Incorrect Pango lineage")

                # Validate sequence length
                metadata_length = pd.to_numeric(
                    row["Length"], errors="coerce"
                )

                if metadata_length != len(record.seq):
                    errors.append("Sequence length mismatch")

                # Validate organism
                if row["Organism_Name"] != EXPECTED_ORGANISM:
                    errors.append("Incorrect organism")

                # Validate host
                if row["Host"] != EXPECTED_HOST:
                    errors.append("Incorrect host")

                # Validate genome completeness
                completeness = str(
                    row["Nuc_Completeness"]
                ).strip().lower()

                if completeness != EXPECTED_COMPLETENESS:
                    errors.append("Incomplete genome")

            results.append({
                "variant": variant,
                "accession": record.id,
                "valid": len(errors) == 0,
                "errors": errors
            })

    return results, dataset_errors


def print_metadata_report(results, dataset_errors):
    """Display metadata validation results."""

    print("\nMETADATA VALIDATION REPORT")
    print("-" * 50)

    print(
        f"{'Variant':<12}"
        f"{'Accession':<18}"
        f"{'Status':<10}"
    )

    print("-" * 50)

    for result in results:

        status = "PASS" if result["valid"] else "FAIL"

        print(
            f"{result['variant']:<12}"
            f"{result['accession']:<18}"
            f"{status:<10}"
        )

        for error in result["errors"]:
            print(f"  Error: {error}")

    passed = sum(result["valid"] for result in results)
    failed = len(results) - passed

    print("-" * 50)
    print(f"Total metadata records checked: {len(results)}")
    print(f"Passed: {passed}")
    print(f"Failed: {failed}")

    for error in dataset_errors:
        print(f"Dataset error: {error}")

    if failed == 0 and not dataset_errors and len(results) == 25:
        print("Metadata validation: PASSED")
    else:
        print("Metadata validation: FAILED")
