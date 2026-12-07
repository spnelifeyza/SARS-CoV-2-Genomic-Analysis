
"""Load SARS-CoV-2 genomic sequences and metadata from raw data files."""

import pandas as pd
from Bio import SeqIO

from src.config import RAW_DIR, VARIANTS


def load_fasta(file_path):
    """Load genomic sequences from a FASTA file."""
    return list(SeqIO.parse(file_path, "fasta"))


def load_metadata(file_path):
    """Load metadata from a CSV file."""
    return pd.read_csv(file_path)


def load_all_data():
    """Load the reference genome and all variant datasets."""

    datasets = {}

    # Load reference genome
    datasets["reference"] = {
        "sequences": load_fasta(RAW_DIR / "reference.fasta"),
        "metadata": None
    }

    # Load variant genomes and metadata
    for variant in VARIANTS:
        datasets[variant] = {
            "sequences": load_fasta(
                RAW_DIR / f"{variant}.fasta"
            ),
            "metadata": load_metadata(
                RAW_DIR / f"{variant}_metadata.csv"
            )
        }

    return datasets


def print_loading_report(datasets):
    """Display the number of loaded sequences and metadata records."""

    total_sequences = 0
    total_metadata = 0

    print("\nDATA LOADING REPORT")
    print("-" * 45)

    for name, data in datasets.items():

        sequence_count = len(data["sequences"])

        metadata_count = (
            len(data["metadata"])
            if data["metadata"] is not None
            else "N/A"
        )

        total_sequences += sequence_count

        if data["metadata"] is not None:
            total_metadata += len(data["metadata"])

        print(f"{name.capitalize()}:")
        print(f"  Sequences: {sequence_count}")
        print(f"  Metadata records: {metadata_count}")

    print("-" * 45)
    print(f"Total sequences: {total_sequences}")
    print(f"Total metadata records: {total_metadata}")
