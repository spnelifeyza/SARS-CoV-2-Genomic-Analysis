
"""Detect duplicate sequences, identify missing metadata, and normalize genomic data."""

from collections import defaultdict
from copy import deepcopy

import pandas as pd
from Bio.Seq import Seq

from src.config import VARIANTS


def detect_duplicate_sequences(datasets):
    """Identify identical genomic sequences with different accessions."""

    sequence_groups = defaultdict(list)

    for variant, data in datasets.items():

        for record in data["sequences"]:

            sequence = str(record.seq).upper()

            sequence_groups[sequence].append({
                "variant": variant,
                "accession": record.id
            })

    duplicate_groups = [
        records
        for records in sequence_groups.values()
        if len(records) > 1
    ]

    return duplicate_groups


def detect_missing_metadata(datasets):
    """Identify missing values in metadata records."""

    missing_values = []

    for variant in VARIANTS:

        metadata = datasets[variant]["metadata"]

        for _, row in metadata.iterrows():

            for column in metadata.columns:

                value = row[column]

                if pd.isna(value) or str(value).strip() == "":
                    missing_values.append({
                        "variant": variant,
                        "accession": row["Accession"],
                        "column": column
                    })

    return missing_values


def clean_datasets(datasets):
    """Normalize sequences and metadata without modifying raw data."""

    cleaned_datasets = deepcopy(datasets)

    for variant, data in cleaned_datasets.items():

        # Normalize genomic sequences
        for record in data["sequences"]:
            record.seq = Seq(str(record.seq).upper())

        # Normalize metadata values
        metadata = data["metadata"]

        if metadata is not None:

            for column in metadata.columns:

                metadata[column] = metadata[column].map(
                    lambda value: value.strip()
                    if isinstance(value, str)
                    else value
                )

            # Normalize genome completeness
            metadata["Nuc_Completeness"] = (
                metadata["Nuc_Completeness"].str.lower()
            )

    return cleaned_datasets


def print_cleaning_report(
    cleaned_datasets,
    duplicate_groups,
    missing_values
):
    """Display data cleaning and quality inspection results."""

    print("\nDATA CLEANING REPORT")
    print("-" * 65)

    # Duplicate sequence report
    print("\nDuplicate Sequence Detection")
    print(f"Duplicate groups: {len(duplicate_groups)}")

    for index, group in enumerate(duplicate_groups, start=1):

        print(f"\nDuplicate group {index}:")

        for record in group:
            print(
                f"  {record['variant']}: "
                f"{record['accession']}"
            )

    # Missing metadata report
    print("\nMissing Metadata Detection")
    print(f"Missing values: {len(missing_values)}")

    for item in missing_values:
        print(
            f"  {item['variant']} | "
            f"{item['accession']} | "
            f"{item['column']}"
        )

    # Cleaning summary
    total_sequences = sum(
        len(data["sequences"])
        for data in cleaned_datasets.values()
    )

    total_metadata = sum(
        len(data["metadata"])
        for data in cleaned_datasets.values()
        if data["metadata"] is not None
    )

    print("\nCleaning Summary")
    print("-" * 65)
    print(f"Retained sequences: {total_sequences}")
    print(f"Retained metadata records: {total_metadata}")
    print("Sequence normalization: COMPLETED")
    print("Metadata normalization: COMPLETED")
    print("Ambiguous nucleotides: PRESERVED")
    print("Raw data: UNCHANGED")
    print("Data cleaning: COMPLETED")
