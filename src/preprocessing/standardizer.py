
"""Standardize FASTA headers while preserving genomic sequences and original accessions."""

from copy import deepcopy


def generate_standardized_id(variant, accession):
    """Generate a unique identifier using variant and accession."""

    return f"{variant.capitalize()}_{accession}"


def standardize_headers(datasets):
    """Standardize FASTA headers and create an identifier mapping."""

    standardized_datasets = deepcopy(datasets)

    header_mapping = []
    seen_ids = set()

    for variant, data in standardized_datasets.items():

        for record in data["sequences"]:

            # Preserve original sequence information
            original_accession = record.id
            original_description = record.description

            # Generate standardized identifier
            standardized_id = generate_standardized_id(
                variant,
                original_accession
            )

            # Ensure identifier uniqueness
            if standardized_id in seen_ids:
                raise ValueError(
                    f"Duplicate standardized ID: {standardized_id}"
                )

            seen_ids.add(standardized_id)

            # Update FASTA header fields
            record.id = standardized_id
            record.name = standardized_id
            record.description = ""

            # Preserve mapping to the original record
            header_mapping.append({
                "variant": variant,
                "original_accession": original_accession,
                "original_description": original_description,
                "standardized_id": standardized_id
            })

    return standardized_datasets, header_mapping


def print_standardization_report(header_mapping):
    """Generate a detailed FASTA header standardization report."""

    print("\nHEADER STANDARDIZATION REPORT")
    print("-" * 85)

    print(
        f"{'Variant':<12}"
        f"{'Original Accession':<24}"
        f"{'Standardized ID':<35}"
        f"{'Status':<10}"
    )

    print("-" * 85)

    for item in header_mapping:

        print(
            f"{item['variant']:<12}"
            f"{item['original_accession']:<24}"
            f"{item['standardized_id']:<35}"
            f"{'PASS':<10}"
        )

    print("-" * 85)

    print(f"Standardized headers: {len(header_mapping)}")

    print(
        f"Unique identifiers: "
        f"{len(set(item['standardized_id'] for item in header_mapping))}"
    )

    print("Original accessions: PRESERVED")
    print("Genomic sequences: UNCHANGED")
    print("Raw data: UNCHANGED")
    print("Header standardization: COMPLETED")
