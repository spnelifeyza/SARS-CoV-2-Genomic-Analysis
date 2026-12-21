
"""Load aligned genomic sequences and metadata for mutation analysis."""

import pandas as pd

from Bio import SeqIO

from src.config import (
    BASE_DIR,
    MUTATION_INPUT_FASTA,
    MUTATION_INPUT_METADATA,
    REFERENCE_SEQUENCE_ID
)


def load_mutation_data(fasta_path=None, metadata_path=None):
    """Load aligned genomes and separate the reference sequence."""

    if fasta_path is None:
        fasta_path = MUTATION_INPUT_FASTA

    if metadata_path is None:
        metadata_path = MUTATION_INPUT_METADATA

    # Verify input file availability
    if not fasta_path.is_file():
        raise FileNotFoundError(
            f"Aligned FASTA file not found: {fasta_path}"
        )

    if not metadata_path.is_file():
        raise FileNotFoundError(
            f"Processed metadata file not found: {metadata_path}"
        )

    # Load and normalize aligned genomic sequences
    sequences = list(
        SeqIO.parse(fasta_path, "fasta")
    )

    # Normalize nucleotide characters to uppercase
    for record in sequences:
        record.seq = record.seq.upper()

    if not sequences:
        raise ValueError(
            "No sequences found in the aligned FASTA file."
        )

    # Load genomic metadata
    metadata = pd.read_csv(
        metadata_path,
        dtype="string",
        keep_default_na=False,
        encoding="utf-8-sig"
    )

    # Identify the reference genome
    reference_records = [
        record
        for record in sequences
        if record.id == REFERENCE_SEQUENCE_ID
    ]

    if len(reference_records) != 1:
        raise ValueError(
            f"Expected exactly one reference sequence "
            f"({REFERENCE_SEQUENCE_ID}), "
            f"found {len(reference_records)}."
        )

    reference = reference_records[0]

    # Separate non-reference genomes
    query_sequences = [
        record
        for record in sequences
        if record.id != REFERENCE_SEQUENCE_ID
    ]

    return {
        "sequences": sequences,
        "reference": reference,
        "query_sequences": query_sequences,
        "metadata": metadata,
        "fasta_path": fasta_path,
        "metadata_path": metadata_path
    }


def print_mutation_loading_report(data):
    """Print mutation analysis input loading results."""

    sequences = data["sequences"]
    reference = data["reference"]
    query_sequences = data["query_sequences"]
    metadata = data["metadata"]

    print("\nMUTATION INPUT REPORT")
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
    print(f"Reference sequences    : 1")
    print(f"Query sequences        : {len(query_sequences)}")

    print("\nREFERENCE GENOME")
    print("-" * 65)

    print(f"Reference ID           : {reference.id}")
    print(f"Aligned length         : {len(reference.seq)}")
    print(f"Reference gap count    : {reference.seq.count('-')}")

    print(
        f"Ungapped length        : "
        f"{len(reference.seq) - reference.seq.count('-')} bp"
    )

    print("\nQUERY GENOME DISTRIBUTION")
    print("-" * 65)

    variant_counts = {}

    for record in query_sequences:

        variant = record.id.split("_", 1)[0]

        variant_counts[variant] = (
            variant_counts.get(variant, 0) + 1
        )

    for variant, count in variant_counts.items():
        print(f"{variant:<23}: {count}")

    print("=" * 65)
    print("Mutation input loading: SUCCESS")


if __name__ == "__main__":

    try:

        data = load_mutation_data()

        print_mutation_loading_report(data)

    except (OSError, ValueError) as error:

        print(f"\nMutation input loading failed: {error}")

        raise SystemExit(1)
