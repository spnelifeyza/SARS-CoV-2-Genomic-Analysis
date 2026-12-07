
"""Calculate genome-level and variant-level descriptive statistics."""

import pandas as pd

from src.config import VARIANTS


def calculate_percentage(count, total):
    """Calculate a percentage using a valid denominator."""

    return (count / total) * 100 if total > 0 else float("nan")


def calculate_genome_statistics(record, variant, accession):
    """Calculate descriptive statistics for an individual genome."""

    sequence = str(record.seq).upper()

    length = len(sequence)

    a_count = sequence.count("A")
    t_count = sequence.count("T")
    g_count = sequence.count("G")
    c_count = sequence.count("C")
    n_count = sequence.count("N")

    standard_count = a_count + t_count + g_count + c_count

    ambiguous_count = length - standard_count

    return {
        "sequence_id": record.id,
        "variant": variant,
        "accession": accession,
        "length": length,
        "a_count": a_count,
        "t_count": t_count,
        "g_count": g_count,
        "c_count": c_count,
        "n_count": n_count,
        "standard_count": standard_count,
        "ambiguous_count": ambiguous_count,
        "other_ambiguous_count": ambiguous_count - n_count,

        "a_percentage": calculate_percentage(
            a_count, standard_count
        ),

        "t_percentage": calculate_percentage(
            t_count, standard_count
        ),

        "g_percentage": calculate_percentage(
            g_count, standard_count
        ),

        "c_percentage": calculate_percentage(
            c_count, standard_count
        ),

        "gc_content": calculate_percentage(
            g_count + c_count, standard_count
        ),

        "at_content": calculate_percentage(
            a_count + t_count, standard_count
        ),

        "n_percentage": calculate_percentage(
            n_count, length
        ),

        "ambiguous_percentage": calculate_percentage(
            ambiguous_count, length
        )
    }


def calculate_dataset_statistics(
    combined_sequences,
    combined_metadata
):
    """Calculate descriptive statistics for all genomic sequences."""

    indexed_metadata = combined_metadata.set_index(
        "Sequence_ID"
    )

    if not indexed_metadata.index.is_unique:
        raise ValueError(
            "Duplicate sequence identifiers in metadata."
        )

    metadata_lookup = indexed_metadata.to_dict(
        orient="index"
    )

    rows = []

    for record in combined_sequences:

        metadata = metadata_lookup[record.id]

        rows.append(
            calculate_genome_statistics(
                record,
                metadata["Variant"],
                metadata["Accession"]
            )
        )

    return pd.DataFrame(rows)


def calculate_variant_statistics(genome_statistics):
    """Calculate descriptive statistics for each genomic group."""

    metrics = [
        "length",
        "a_count",
        "t_count",
        "g_count",
        "c_count",
        "n_count",
        "ambiguous_count",
        "a_percentage",
        "t_percentage",
        "g_percentage",
        "c_percentage",
        "gc_content",
        "at_content",
        "n_percentage",
        "ambiguous_percentage"
    ]

    rows = []

    for variant in ["reference", *VARIANTS]:

        group = genome_statistics[
            genome_statistics["variant"] == variant
        ]

        if group.empty:
            continue

        row = {
            "variant": variant,
            "genome_count": len(group)
        }

        for metric in metrics:

            values = group[metric]

            row[f"{metric}_min"] = values.min()
            row[f"{metric}_max"] = values.max()
            row[f"{metric}_mean"] = values.mean()
            row[f"{metric}_std"] = values.std(ddof=1)

        rows.append(row)

    return pd.DataFrame(rows)


def validate_statistics(
    genome_statistics,
    variant_statistics,
    combined_sequences
):
    """Validate descriptive statistics and nucleotide calculations."""

    errors = []

    if len(genome_statistics) != len(combined_sequences):
        errors.append(
            "Unexpected number of genome statistics."
        )

    if genome_statistics["sequence_id"].duplicated().any():
        errors.append(
            "Duplicate sequence identifiers."
        )

    if genome_statistics["sequence_id"].tolist() != [
        record.id for record in combined_sequences
    ]:

        errors.append(
            "Sequence identifier mismatch."
        )

    expected_variants = {"reference", *VARIANTS}

    if set(variant_statistics["variant"]) != expected_variants:
        errors.append(
            "Missing or unexpected genomic groups."
        )

    if variant_statistics["genome_count"].sum() != len(
        combined_sequences
    ):

        errors.append(
            "Variant genome counts do not match."
        )

    for _, row in genome_statistics.iterrows():

        sequence_id = row["sequence_id"]

        total_count = (
            row["a_count"]
            + row["t_count"]
            + row["g_count"]
            + row["c_count"]
            + row["ambiguous_count"]
        )

        if total_count != row["length"]:
            errors.append(
                f"Nucleotide count mismatch: {sequence_id}"
            )

        if row["standard_count"] <= 0:
            errors.append(
                f"No standard nucleotides: {sequence_id}"
            )

        if abs(
            row["gc_content"] + row["at_content"] - 100
        ) > 1e-8:

            errors.append(
                f"GC/AT percentage mismatch: {sequence_id}"
            )

        if row["n_count"] > row["ambiguous_count"]:
            errors.append(
                f"Invalid ambiguous count: {sequence_id}"
            )

        percentage_columns = [
            "a_percentage",
            "t_percentage",
            "g_percentage",
            "c_percentage",
            "gc_content",
            "at_content",
            "n_percentage",
            "ambiguous_percentage"
        ]

        for column in percentage_columns:

            value = row[column]

            if pd.isna(value) or not 0 <= value <= 100:
                errors.append(
                    f"Invalid {column}: {sequence_id}"
                )

    return not errors, errors


def print_statistics_report(
    genome_statistics,
    variant_statistics,
    statistics_passed,
    statistics_errors
):
    """Generate a detailed descriptive statistics report."""

    print("\nDESCRIPTIVE STATISTICS REPORT")
    print("=" * 85)

    print("\nDATASET OVERVIEW")
    print("-" * 85)

    print(f"Total genomes: {len(genome_statistics)}")

    print(
        f"Minimum genome length: "
        f"{genome_statistics['length'].min()} bp"
    )

    print(
        f"Maximum genome length: "
        f"{genome_statistics['length'].max()} bp"
    )

    print(
        f"Mean genome length: "
        f"{genome_statistics['length'].mean():.2f} bp"
    )

    print(
        f"Mean GC content: "
        f"{genome_statistics['gc_content'].mean():.4f}%"
    )

    print(
        f"Mean AT content: "
        f"{genome_statistics['at_content'].mean():.4f}%"
    )

    print(
        f"Mean N percentage: "
        f"{genome_statistics['n_percentage'].mean():.4f}%"
    )

    print(
        f"Mean ambiguous percentage: "
        f"{genome_statistics['ambiguous_percentage'].mean():.4f}%"
    )

    print("\nGENOME-LEVEL STATISTICS")
    print("-" * 85)

    genome_columns = [
        "sequence_id",
        "length",
        "gc_content",
        "at_content",
        "n_percentage",
        "ambiguous_percentage"
    ]

    print(
        genome_statistics[genome_columns]
        .round(4)
        .to_string(index=False)
    )

    print("\nVARIANT-LEVEL STATISTICS")
    print("-" * 85)

    variant_columns = [
        "variant",
        "genome_count",
        "length_mean",
        "gc_content_mean",
        "at_content_mean",
        "n_percentage_mean",
        "ambiguous_percentage_mean"
    ]

    print(
        variant_statistics[variant_columns]
        .round(4)
        .to_string(index=False)
    )

    print("\nCALCULATION NOTES")
    print("-" * 85)

    print("GC and AT percentages exclude ambiguous nucleotides.")
    print("N and ambiguous percentages use total sequence length.")
    print("Ambiguous nucleotide counts include N.")
    print("Group means are unweighted genome-level averages.")
    print("Standard deviation uses the sample definition (ddof=1).")
    print("Reference standard deviation is undefined (n=1).")

    if statistics_errors:

        print("\nVALIDATION ERRORS")

        for error in statistics_errors:
            print(f"- {error}")

    print("=" * 85)

    print(
        "Descriptive statistics: "
        + ("PASSED" if statistics_passed else "FAILED")
    )
