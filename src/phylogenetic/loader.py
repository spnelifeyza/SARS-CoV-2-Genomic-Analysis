"""Load aligned genomic sequences and metadata for phylogenetic analysis."""

from src.config import (
    BASE_DIR,
    PHYLOGENETIC_INPUT_FASTA,
    PHYLOGENETIC_INPUT_METADATA,
    GAP_CHARACTER,
    VARIANT_ORDER
)

from src.mutation.loader import load_mutation_data


# ============================================================
# PHYLOGENETIC DATA LOADING
# ============================================================

def load_phylogenetic_data():
    """Load aligned genomes and metadata for phylogenetic analysis."""

    return load_mutation_data(
        fasta_path=PHYLOGENETIC_INPUT_FASTA,
        metadata_path=PHYLOGENETIC_INPUT_METADATA
    )


# ============================================================
# LOADING REPORT
# ============================================================

def print_phylogenetic_loading_report(data):
    """Print phylogenetic analysis input loading results."""

    sequences = data["sequences"]
    reference = data["reference"]
    query_sequences = data["query_sequences"]
    metadata = data["metadata"]

    print("\nPHYLOGENETIC INPUT REPORT")
    print("=" * 65)

    # Input files
    print("\nINPUT FILES")
    print("-" * 65)

    for label, path in (
        ("FASTA file", data["fasta_path"]),
        ("Metadata file", data["metadata_path"])
    ):
        if path.is_relative_to(BASE_DIR):
            path = path.relative_to(BASE_DIR)

        print(f"{label}: {path.as_posix()}")

    # Dataset summary
    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(f"Loaded sequences        : {len(sequences)}")
    print(f"Loaded metadata records : {len(metadata)}")
    print(f"Reference sequences     : 1")
    print(f"Query sequences         : {len(query_sequences)}")

    # Alignment information
    print("\nALIGNMENT INFORMATION")
    print("-" * 65)

    lengths = [
        len(record.seq)
        for record in sequences
    ]

    print(f"Minimum aligned length  : {min(lengths)}")
    print(f"Maximum aligned length  : {max(lengths)}")
    print(f"Equal sequence lengths  : {len(set(lengths)) == 1}")

    # Reference genome information
    print("\nREFERENCE GENOME")
    print("-" * 65)

    reference_length = len(reference.seq)
    gap_count = reference.seq.count(GAP_CHARACTER)

    print(f"Reference ID            : {reference.id}")
    print(f"Aligned length          : {reference_length}")
    print(f"Reference gap count     : {gap_count}")
    print(f"Ungapped length         : {reference_length - gap_count} bp")

    # Variant distribution
    print("\nMETADATA VARIANT DISTRIBUTION")
    print("-" * 65)

    if "Variant" in metadata.columns:

        variant_counts = (
            metadata["Variant"]
            .str.strip()
            .str.lower()
            .value_counts()
        )

        for variant in VARIANT_ORDER:

            count = variant_counts.get(variant, 0)

            print(f"{variant.capitalize():<24}: {count}")

        for variant, count in variant_counts.items():

            if variant not in VARIANT_ORDER:
                print(f"{variant or '(empty)':<24}: {count}")

    else:
        print("Variant column is missing from metadata.")

    print("=" * 65)
    print("Phylogenetic input loading: SUCCESS")


# ============================================================
# STANDALONE EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        data = load_phylogenetic_data()

        print_phylogenetic_loading_report(data)

    except (OSError, ValueError) as error:

        print(f"\nPhylogenetic input loading failed: {error}")

        raise SystemExit(1)