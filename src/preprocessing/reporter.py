
"""Generate dynamic text reports and structured preprocessing tables."""

from contextlib import redirect_stdout
from io import StringIO

import pandas as pd

from src.config import (
    BASE_DIR,
    PREPROCESSING_REPORTS_DIR,
    PREPROCESSING_TABLES_DIR,
    PREPROCESSING_FIGURES_DIR
)

from src.preprocessing.integration import (
    get_integration_statistics
)


def create_output_directories():
    """Create required result directories."""

    for directory in [
        PREPROCESSING_REPORTS_DIR,
        PREPROCESSING_TABLES_DIR,
        PREPROCESSING_FIGURES_DIR
    ]:

        directory.mkdir(
            parents=True,
            exist_ok=True
        )

def save_text_report(filename, report_function, *args):
    """Save a generated text report."""

    PREPROCESSING_REPORTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    buffer = StringIO()

    with redirect_stdout(buffer):

        report_function(*args)

    output_path = PREPROCESSING_REPORTS_DIR / filename

    output_path.write_text(
        buffer.getvalue(),
        encoding="utf-8"
    )

    print(
        f"  Saved: "
        f"{output_path.relative_to(BASE_DIR).as_posix()}"
    )

    return output_path


def save_csv_table(filename, rows, columns=None):
    """Save structured data as a CSV table."""

    PREPROCESSING_TABLES_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    dataframe = pd.DataFrame(
        rows,
        columns=columns
    )

    output_path = PREPROCESSING_TABLES_DIR / filename

    dataframe.to_csv(
        output_path,
        index=False,
        encoding="utf-8-sig"
    )

    print(
        f"  Saved: "
        f"{output_path.relative_to(BASE_DIR).as_posix()}"
    )

    return output_path

def export_loading_table(datasets):
    """Export dataset loading statistics."""

    rows = []

    for variant, data in datasets.items():

        rows.append({
            "variant": variant,
            "sequence_count": len(data["sequences"]),
            "metadata_count": (
                len(data["metadata"])
                if data["metadata"] is not None
                else 0
            )
        })

    return save_csv_table(
        "data_loading.csv",
        rows
    )


def export_sequence_validation_table(results):
    """Export sequence validation results."""

    rows = []

    for result in results:

        rows.append({
            "variant": result["variant"],
            "accession": result["accession"],
            "length": result["length"],
            "n_count": result["n_count"],
            "n_percentage": round(
                result["n_percentage"], 4
            ),
            "ambiguous_count": result["ambiguous_count"],
            "ambiguous_percentage": round(
                result["ambiguous_percentage"], 4
            ),
            "status": (
                "PASS" if result["valid"] else "FAIL"
            ),
            "errors": "; ".join(result["errors"])
        })

    return save_csv_table(
        "sequence_validation.csv",
        rows,
        columns=[
            "variant",
            "accession",
            "length",
            "n_count",
            "n_percentage",
            "ambiguous_count",
            "ambiguous_percentage",
            "status",
            "errors"
        ]
    )


def export_metadata_validation_table(results):
    """Export metadata validation results."""

    rows = []

    for result in results:

        rows.append({
            "variant": result["variant"],
            "accession": result["accession"],
            "status": (
                "PASS" if result["valid"] else "FAIL"
            ),
            "errors": "; ".join(result["errors"])
        })

    return save_csv_table(
        "metadata_validation.csv",
        rows,
        columns=[
            "variant",
            "accession",
            "status",
            "errors"
        ]
    )


def export_duplicate_sequences_table(duplicate_groups):
    """Export detected duplicate sequence groups."""

    rows = []

    for group_id, group in enumerate(
        duplicate_groups,
        start=1
    ):

        for record in group:

            rows.append({
                "group_id": group_id,
                "variant": record["variant"],
                "accession": record["accession"]
            })

    return save_csv_table(
        "duplicate_sequences.csv",
        rows,
        columns=[
            "group_id",
            "variant",
            "accession"
        ]
    )


def export_missing_metadata_table(missing_values):
    """Export missing metadata information."""

    return save_csv_table(
        "missing_metadata.csv",
        missing_values,
        columns=[
            "variant",
            "accession",
            "column"
        ]
    )


def export_header_mapping_table(header_mapping):
    """Export original and standardized sequence identifiers."""

    return save_csv_table(
        "header_mapping.csv",
        header_mapping,
        columns=[
            "variant",
            "original_accession",
            "original_description",
            "standardized_id"
        ]
    )


def export_integration_table(
    combined_sequences,
    combined_metadata
):
    """Export genomic integration statistics."""

    rows = get_integration_statistics(
        combined_sequences,
        combined_metadata
    )

    return save_csv_table(
        "data_integration.csv",
        rows,
        columns=[
            "variant",
            "sequence_count",
            "metadata_count",
            "status"
        ]
    )


def export_genome_statistics_table(genome_statistics):
    """Export individual genome statistics."""

    return save_csv_table(
        "genome_statistics.csv",
        genome_statistics.round(4)
    )


def export_variant_statistics_table(variant_statistics):
    """Export genomic group statistics."""

    return save_csv_table(
        "variant_statistics.csv",
        variant_statistics.round(4)
    )


def export_data_validation_table(export_results):
    """Export processed data integrity checks."""

    rows = [
        {
            "validation_check": check,
            "status": "PASS" if passed else "FAIL"
        }
        for check, passed
        in export_results["validation_results"].items()
    ]

    return save_csv_table(
        "data_export_validation.csv",
        rows,
        columns=[
            "validation_check",
            "status"
        ]
    )


def print_preprocessing_summary(
    datasets,
    sequence_results,
    metadata_results,
    duplicate_groups,
    missing_values,
    cleaned_datasets,
    header_mapping,
    combined_sequences,
    combined_metadata,
    genome_statistics,
    variant_statistics,
    figure_files,
    export_results
):
    """Generate a dataset-independent preprocessing summary."""

    total_sequences = sum(
        len(data["sequences"])
        for data in datasets.values()
    )

    total_metadata = sum(
        len(data["metadata"])
        for data in datasets.values()
        if data["metadata"] is not None
    )

    valid_sequences = sum(
        result["valid"]
        for result in sequence_results
    )

    valid_metadata = sum(
        result["valid"]
        for result in metadata_results
    )

    cleaned_sequence_count = sum(
        len(data["sequences"])
        for data in cleaned_datasets.values()
    )

    validation_results = (
        export_results["validation_results"]
    )

    passed_checks = sum(
        validation_results.values()
    )

    print("\nPREPROCESSING SUMMARY")
    print("=" * 75)

    print("\nDATASET OVERVIEW")
    print("-" * 75)

    print(f"Variant groups: {len(datasets) - 1}")
    print(f"Total genomic groups: {len(datasets)}")
    print(f"Total sequences: {total_sequences}")
    print(f"Total raw metadata: {total_metadata}")

    print("\nGROUP DISTRIBUTION")
    print("-" * 75)

    for variant, data in datasets.items():

        print(
            f"{variant:<25}"
            f"{len(data['sequences']):>8} genomes"
        )

    print("\nDATA QUALITY")
    print("-" * 75)

    print(
        f"Valid sequences: "
        f"{valid_sequences}/{total_sequences}"
    )

    print(
        f"Valid metadata: "
        f"{valid_metadata}/{total_metadata}"
    )

    print(f"Duplicate groups: {len(duplicate_groups)}")
    print(f"Missing metadata values: {len(missing_values)}")
    print(f"Retained sequences: {cleaned_sequence_count}")
    print(f"Standardized headers: {len(header_mapping)}")

    print("\nDATA INTEGRATION")
    print("-" * 75)

    print(f"Combined sequences: {len(combined_sequences)}")
    print(f"Combined metadata: {len(combined_metadata)}")

    print("\nDESCRIPTIVE STATISTICS")
    print("-" * 75)

    print(f"Analyzed genomes: {len(genome_statistics)}")
    print(f"Analyzed groups: {len(variant_statistics)}")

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

    print(f"Generated figures: {len(figure_files)}")

    print("\nDATA EXPORT")
    print("-" * 75)

    print(
        f"Exported sequences: "
        f"{export_results['sequence_count']}"
    )

    print(
        f"Exported metadata: "
        f"{export_results['metadata_count']}"
    )

    print(
        f"Export validation: "
        f"{passed_checks}/{len(validation_results)}"
    )

    print(
        "Export integrity: "
        + (
            "PASSED"
            if export_results["passed"]
            else "FAILED"
        )
    )

    print("\nPROCESSED FILES")
    print("-" * 75)

    print(
        export_results["fasta_path"]
        .relative_to(BASE_DIR)
        .as_posix()
    )

    print(
        export_results["metadata_path"]
        .relative_to(BASE_DIR)
        .as_posix()
    )

    print("=" * 75)

    print(
        "Preprocessing status: "
        + (
            "COMPLETED"
            if export_results["passed"]
            else "FAILED"
        )
    )
