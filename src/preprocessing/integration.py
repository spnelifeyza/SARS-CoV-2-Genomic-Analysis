
"""Integrate standardized genomic sequences and metadata into a unified dataset."""

import pandas as pd

from src.config import (
    REQUIRED_METADATA_COLUMNS,
    EXPECTED_ORGANISM
)


def create_reference_metadata(record, accession):
    """Create a metadata record using available reference genome information."""

    metadata = {
        column: pd.NA
        for column in REQUIRED_METADATA_COLUMNS
    }

    metadata.update({
        "Accession": accession,
        "Organism_Name": EXPECTED_ORGANISM,
        "Length": len(record.seq)
    })

    return metadata


def integrate_datasets(
    standardized_datasets,
    header_mapping
):
    """Combine genomic sequences and their corresponding metadata."""

    combined_sequences = []
    combined_metadata_rows = []

    mapping = {
        item["standardized_id"]: item
        for item in header_mapping
    }

    if len(mapping) != len(header_mapping):
        raise ValueError(
            "Duplicate identifiers in header mapping."
        )

    for variant, data in standardized_datasets.items():

        metadata = data["metadata"]

        if metadata is not None:

            indexed_metadata = metadata.set_index(
                "Accession"
            )

            if not indexed_metadata.index.is_unique:
                raise ValueError(
                    f"Duplicate accessions detected: {variant}"
                )

            metadata_lookup = indexed_metadata.to_dict(
                orient="index"
            )

        else:

            metadata_lookup = {}

        for record in data["sequences"]:

            if record.id not in mapping:
                raise ValueError(
                    f"Missing header mapping: {record.id}"
                )

            header = mapping[record.id]

            accession = header["original_accession"]

            if header["variant"] != variant:
                raise ValueError(
                    f"Variant mismatch: {record.id}"
                )

            combined_sequences.append(record)

            if variant == "reference":

                metadata_row = create_reference_metadata(
                    record,
                    accession
                )

            else:

                if accession not in metadata_lookup:
                    raise ValueError(
                        f"Missing metadata: {accession}"
                    )

                metadata_row = metadata_lookup[
                    accession
                ].copy()

                metadata_row["Accession"] = accession

            metadata_row["Sequence_ID"] = record.id
            metadata_row["Variant"] = variant

            combined_metadata_rows.append(metadata_row)

    combined_metadata = pd.DataFrame(
        combined_metadata_rows
    )

    ordered_columns = [
        "Sequence_ID",
        "Variant",
        *REQUIRED_METADATA_COLUMNS
    ]

    extra_columns = [
        column
        for column in combined_metadata.columns
        if column not in ordered_columns
    ]

    combined_metadata = combined_metadata[
        ordered_columns + extra_columns
    ]

    return combined_sequences, combined_metadata


def validate_integration(
    combined_sequences,
    combined_metadata
):
    """Verify consistency between integrated sequences and metadata."""

    errors = []

    sequence_ids = [
        record.id
        for record in combined_sequences
    ]

    metadata_ids = (
        combined_metadata["Sequence_ID"].tolist()
    )

    if len(combined_sequences) != len(combined_metadata):
        errors.append(
            "Sequence and metadata counts do not match."
        )

    if len(sequence_ids) != len(set(sequence_ids)):
        errors.append(
            "Duplicate sequence identifiers detected."
        )

    if combined_metadata["Sequence_ID"].duplicated().any():
        errors.append(
            "Duplicate metadata identifiers detected."
        )

    if combined_metadata["Accession"].duplicated().any():
        errors.append(
            "Duplicate accessions detected."
        )

    if sequence_ids != metadata_ids:
        errors.append(
            "Sequence and metadata identifiers do not match."
        )

    metadata_lengths = dict(
        zip(
            combined_metadata["Sequence_ID"],
            combined_metadata["Length"]
        )
    )

    for record in combined_sequences:

        metadata_length = metadata_lengths.get(
            record.id
        )

        if (
            pd.isna(metadata_length)
            or len(record.seq) != metadata_length
        ):

            errors.append(
                f"Sequence length mismatch: {record.id}"
            )

    return not errors, errors


def get_integration_statistics(
    combined_sequences,
    combined_metadata
):
    """Calculate integrated dataset counts for each genomic group."""

    rows = []

    for variant in combined_metadata["Variant"].unique():

        variant_metadata = combined_metadata[
            combined_metadata["Variant"] == variant
        ]

        variant_ids = set(
            variant_metadata["Sequence_ID"]
        )

        sequence_count = sum(
            record.id in variant_ids
            for record in combined_sequences
        )

        rows.append({
            "variant": variant,
            "sequence_count": sequence_count,
            "metadata_count": len(variant_metadata),
            "status": (
                "PASS"
                if sequence_count == len(variant_metadata)
                else "FAIL"
            )
        })

    return rows


def print_integration_report(
    combined_sequences,
    combined_metadata,
    integration_passed,
    integration_errors
):
    """Generate a detailed data integration report."""

    statistics = get_integration_statistics(
        combined_sequences,
        combined_metadata
    )

    print("\nDATA INTEGRATION REPORT")
    print("-" * 65)

    print(
        f"{'Variant':<15}"
        f"{'Sequences':<15}"
        f"{'Metadata':<15}"
        f"{'Status':<10}"
    )

    print("-" * 65)

    for row in statistics:

        print(
            f"{row['variant']:<15}"
            f"{row['sequence_count']:<15}"
            f"{row['metadata_count']:<15}"
            f"{row['status']:<10}"
        )

    print("-" * 65)

    print(
        f"Combined sequences: "
        f"{len(combined_sequences)}"
    )

    print(
        f"Combined metadata records: "
        f"{len(combined_metadata)}"
    )

    print(
        f"Unique sequence identifiers: "
        f"{combined_metadata['Sequence_ID'].nunique()}"
    )

    print(
        f"Unique accessions: "
        f"{combined_metadata['Accession'].nunique()}"
    )

    print("Reference metadata: GENERATED FROM AVAILABLE DATA")
    print("Unavailable reference fields: LEFT EMPTY")
    print("Original accessions: PRESERVED")

    if integration_errors:

        print("\nIntegration errors:")

        for error in integration_errors:
            print(f"- {error}")

    print("-" * 65)

    print(
        "Data integration: "
        + ("PASSED" if integration_passed else "FAILED")
    )
