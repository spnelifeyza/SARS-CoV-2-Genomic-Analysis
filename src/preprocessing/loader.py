
"""Load reference and variant genomic datasets from configured input files."""

import pandas as pd

from Bio import SeqIO

from src.config import (
    RAW_DIR,
    REFERENCE_FASTA,
    VARIANT_CONFIG
)


def load_fasta(file_path):
    """Load genomic sequences from a FASTA file."""

    return list(SeqIO.parse(file_path, "fasta"))


def load_metadata(file_path):
    """Load genomic metadata from a CSV file."""

    return pd.read_csv(file_path)


def load_all_data():
    """Load all configured reference and variant datasets."""

    datasets = {
        "reference": {
            "sequences": load_fasta(
                RAW_DIR / REFERENCE_FASTA
            ),
            "metadata": None
        }
    }

    for variant, settings in VARIANT_CONFIG.items():

        fasta_path = RAW_DIR / settings["fasta"]
        metadata_path = RAW_DIR / settings["metadata"]

        datasets[variant] = {
            "sequences": load_fasta(fasta_path),
            "metadata": load_metadata(metadata_path)
        }

    return datasets


def print_loading_report(datasets):
    """Generate a dynamic dataset loading report."""

    print("\nDATA LOADING REPORT")
    print("=" * 65)

    print(
        f"{'Variant':<20}"
        f"{'Sequences':>15}"
        f"{'Metadata':>15}"
    )

    print("-" * 65)

    total_sequences = 0
    total_metadata = 0

    for variant, data in datasets.items():

        sequence_count = len(data["sequences"])

        metadata_count = (
            len(data["metadata"])
            if data["metadata"] is not None
            else 0
        )

        total_sequences += sequence_count
        total_metadata += metadata_count

        print(
            f"{variant:<20}"
            f"{sequence_count:>15}"
            f"{metadata_count:>15}"
        )

    print("-" * 65)

    print(
        f"{'TOTAL':<20}"
        f"{total_sequences:>15}"
        f"{total_metadata:>15}"
    )

    print(f"\nVariant groups: {len(datasets) - 1}")
    print(f"Total sequences: {total_sequences}")
    print(f"Total metadata records: {total_metadata}")

    print("=" * 65)
