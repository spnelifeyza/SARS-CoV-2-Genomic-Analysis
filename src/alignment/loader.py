
"""Load and validate processed genomic data for sequence alignment."""

import pandas as pd

from Bio import SeqIO

from src.config import (
    BASE_DIR,
    PROCESSED_DIR
)


def load_alignment_data():
    """Load processed genomic sequences and metadata."""

    fasta_path = (
        PROCESSED_DIR / "combined_genomes.fasta"
    )

    metadata_path = (
        PROCESSED_DIR / "combined_metadata.csv"
    )

    if not fasta_path.is_file():
        raise FileNotFoundError(
            f"Processed FASTA file not found: {fasta_path}"
        )

    if not metadata_path.is_file():
        raise FileNotFoundError(
            f"Processed metadata file not found: {metadata_path}"
        )

    sequences = list(
        SeqIO.parse(fasta_path, "fasta")
    )

    metadata = pd.read_csv(
        metadata_path,
        dtype="string",
        keep_default_na=False,
        encoding="utf-8-sig"
    )

    return {
        "sequences": sequences,
        "metadata": metadata,
        "fasta_path": fasta_path,
        "metadata_path": metadata_path
    }


def validate_alignment_input(data):
    """Verify processed data before sequence alignment."""

    sequences = data["sequences"]
    metadata = data["metadata"]

    errors = []

    sequence_ids = [
        record.id
        for record in sequences
    ]

    # Verify sufficient genomic sequences
    if len(sequences) < 2:
        errors.append(
            "At least two sequences are required for alignment."
        )

    # Verify sequence and metadata counts
    if len(sequences) != len(metadata):
        errors.append(
            "Sequence and metadata counts do not match."
        )

    # Verify unique sequence identifiers
    if len(sequence_ids) != len(set(sequence_ids)):
        errors.append(
            "Duplicate FASTA sequence identifiers detected."
        )

    # Verify FASTA and metadata correspondence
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

        if sequence_ids != metadata_ids:
            errors.append(
                "FASTA and metadata identifiers do not match."
            )

    # Verify alignment input sequences
    for record in sequences:

        if not record.id.strip():
            errors.append(
                "Empty sequence identifier detected."
            )

        if len(record.seq) == 0:
            errors.append(
                f"Empty sequence detected: {record.id}"
            )

        if "-" in record.seq or "." in record.seq:
            errors.append(
                f"Pre-aligned sequence detected: {record.id}"
            )

    return not errors, errors


def print_alignment_loading_report(
    data,
    passed,
    errors
):
    """Print alignment input loading and validation results."""

    sequences = data["sequences"]
    metadata = data["metadata"]

    print("\nALIGNMENT INPUT REPORT")
    print("=" * 65)

    print("\nINPUT FILES")
    print("-" * 65)

    print(
        "FASTA file: "
        + data["fasta_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        "Metadata file: "
        + data["metadata_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(f"Loaded sequences       : {len(sequences)}")
    print(f"Loaded metadata records: {len(metadata)}")

    if sequences:

        lengths = [
            len(record.seq)
            for record in sequences
        ]

        print(f"Minimum sequence length: {min(lengths)} bp")
        print(f"Maximum sequence length: {max(lengths)} bp")
        print(
            f"Average sequence length: "
            f"{sum(lengths) / len(lengths):.2f} bp"
        )

    print("\nINPUT VALIDATION")
    print("-" * 65)

    if errors:

        for error in errors:
            print(f"- {error}")

    else:

        print("All alignment input checks passed.")

    print("=" * 65)

    print(
        "Alignment input: "
        + ("PASSED" if passed else "FAILED")
    )


if __name__ == "__main__":

    try:

        data = load_alignment_data()

        passed, errors = validate_alignment_input(data)

        print_alignment_loading_report(
            data,
            passed,
            errors
        )

        if not passed:
            raise SystemExit(1)

    except (OSError, ValueError) as error:

        print(f"\nAlignment input loading failed: {error}")

        raise SystemExit(1)
