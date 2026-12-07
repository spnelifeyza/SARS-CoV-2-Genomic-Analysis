
"""Export processed genomic datasets and verify exported file integrity."""

import pandas as pd

from Bio import SeqIO

from src.config import (
    BASE_DIR,
    PROCESSED_DIR
)


def export_combined_sequences(combined_sequences):
    """Export standardized genomic sequences to a FASTA file."""

    PROCESSED_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    output_path = (
        PROCESSED_DIR / "combined_genomes.fasta"
    )

    written_count = SeqIO.write(
        combined_sequences,
        output_path,
        "fasta"
    )

    if written_count != len(combined_sequences):
        raise ValueError(
            "Unexpected number of exported sequences."
        )

    print(
        f"  Saved: "
        f"{output_path.relative_to(BASE_DIR).as_posix()}"
    )

    return output_path


def export_combined_metadata(combined_metadata):
    """Export integrated metadata to a CSV file."""

    PROCESSED_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    output_path = (
        PROCESSED_DIR / "combined_metadata.csv"
    )

    combined_metadata.to_csv(
        output_path,
        index=False,
        encoding="utf-8-sig"
    )

    print(
        f"  Saved: "
        f"{output_path.relative_to(BASE_DIR).as_posix()}"
    )

    return output_path


def normalize_metadata_for_comparison(metadata):
    """Normalize metadata values for round-trip comparison."""

    return (
        metadata
        .astype("string")
        .fillna("")
        .reset_index(drop=True)
    )


def validate_exported_data(
    combined_sequences,
    combined_metadata,
    fasta_path,
    metadata_path
):
    """Verify exported sequences and metadata against in-memory data."""

    errors = []

    exported_sequences = list(
        SeqIO.parse(
            fasta_path,
            "fasta"
        )
    )

    exported_metadata = pd.read_csv(
        metadata_path,
        dtype="string",
        keep_default_na=False,
        encoding="utf-8-sig"
    )

    # Verify exported record counts
    sequence_count_valid = (
        len(exported_sequences)
        == len(combined_sequences)
    )

    metadata_count_valid = (
        len(exported_metadata)
        == len(combined_metadata)
    )

    if not sequence_count_valid:
        errors.append(
            "Exported sequence count mismatch."
        )

    if not metadata_count_valid:
        errors.append(
            "Exported metadata count mismatch."
        )

    # Verify sequence identifiers and order
    original_ids = [
        record.id
        for record in combined_sequences
    ]

    exported_ids = [
        record.id
        for record in exported_sequences
    ]

    sequence_ids_valid = (
        original_ids == exported_ids
    )

    if not sequence_ids_valid:
        errors.append(
            "Exported sequence identifier mismatch."
        )

    # Verify complete FASTA headers
    headers_valid = (
        sequence_count_valid
        and all(
            exported.description == original.id
            for original, exported in zip(
                combined_sequences,
                exported_sequences
            )
        )
    )

    if not headers_valid:
        errors.append(
            "Exported FASTA header mismatch."
        )

    # Verify genomic sequence content
    sequence_content_valid = (
        sequence_count_valid
        and all(
            str(original.seq) == str(exported.seq)
            for original, exported in zip(
                combined_sequences,
                exported_sequences
            )
        )
    )

    if not sequence_content_valid:
        errors.append(
            "Exported genomic sequence content mismatch."
        )

    # Verify metadata column structure
    metadata_columns_valid = (
        combined_metadata.columns.tolist()
        == exported_metadata.columns.tolist()
    )

    if not metadata_columns_valid:
        errors.append(
            "Exported metadata column mismatch."
        )

    # Verify all metadata values
    original_metadata_normalized = (
        normalize_metadata_for_comparison(
            combined_metadata
        )
    )

    exported_metadata_normalized = (
        normalize_metadata_for_comparison(
            exported_metadata
        )
    )

    metadata_content_valid = (
        original_metadata_normalized.equals(
            exported_metadata_normalized
        )
    )

    if not metadata_content_valid:
        errors.append(
            "Exported metadata content mismatch."
        )

    # Verify unique identifiers
    unique_ids_valid = (
        len(exported_ids) == len(set(exported_ids))
        and "Sequence_ID" in exported_metadata.columns
        and not exported_metadata[
            "Sequence_ID"
        ].duplicated().any()
    )

    if not unique_ids_valid:
        errors.append(
            "Invalid or duplicate exported identifiers."
        )

    # Verify FASTA and CSV correspondence
    correspondence_valid = (
        "Sequence_ID" in exported_metadata.columns
        and exported_ids
        == exported_metadata["Sequence_ID"].tolist()
    )

    if not correspondence_valid:
        errors.append(
            "Exported FASTA and CSV identifiers do not match."
        )

    validation_results = {
        "sequence_count": sequence_count_valid,
        "metadata_count": metadata_count_valid,
        "sequence_identifiers": sequence_ids_valid,
        "fasta_headers": headers_valid,
        "sequence_content": sequence_content_valid,
        "metadata_columns": metadata_columns_valid,
        "metadata_content": metadata_content_valid,
        "unique_identifiers": unique_ids_valid,
        "fasta_csv_correspondence": correspondence_valid
    }

    export_results = {
        "fasta_path": fasta_path,
        "metadata_path": metadata_path,
        "sequence_count": len(exported_sequences),
        "metadata_count": len(exported_metadata),
        "fasta_size_bytes": fasta_path.stat().st_size,
        "metadata_size_bytes": metadata_path.stat().st_size,
        "validation_results": validation_results,
        "errors": errors,
        "passed": not errors
    }

    return export_results


def print_export_report(export_results):
    """Generate a detailed processed data export report."""

    print("\nDATA EXPORT REPORT")
    print("=" * 75)

    print("\nEXPORTED FILES")
    print("-" * 75)

    print(
        "FASTA file: "
        + export_results["fasta_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        "Metadata file: "
        + export_results["metadata_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        f"Exported sequences: "
        f"{export_results['sequence_count']}"
    )

    print(
        f"Exported metadata records: "
        f"{export_results['metadata_count']}"
    )

    print(
        f"FASTA file size: "
        f"{export_results['fasta_size_bytes']} bytes"
    )

    print(
        f"Metadata file size: "
        f"{export_results['metadata_size_bytes']} bytes"
    )

    print("\nEXPORT VALIDATION")
    print("-" * 75)

    for check, passed in (
        export_results["validation_results"].items()
    ):

        check_name = (
            check.replace("_", " ").capitalize()
        )

        status = "PASS" if passed else "FAIL"

        print(f"{check_name:<45}{status}")

    if export_results["errors"]:

        print("\nVALIDATION ERRORS")

        for error in export_results["errors"]:
            print(f"- {error}")

    print("\nEXPORT NOTES")
    print("-" * 75)

    print("Processed files were reloaded for verification.")
    print("Original accessions were retained in metadata.")
    print("Ambiguous nucleotides were preserved.")
    print("Missing metadata values were exported as empty fields.")
    print("Raw input files were not written by the exporter.")

    print("=" * 75)

    print(
        "Data export: "
        + (
            "PASSED"
            if export_results["passed"]
            else "FAILED"
        )
    )
