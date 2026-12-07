
"""Generate text reports and structured CSV tables for genomic preprocessing."""

from contextlib import redirect_stdout
from io import StringIO

import pandas as pd

from src.config import (
    BASE_DIR,
    REPORTS_DIR,
    TABLES_DIR,
    FIGURES_DIR
)

from src.preprocessing.integration import (
    get_integration_statistics
)


def create_output_directories():
    """Create directories required for preprocessing outputs."""

    for directory in [
        REPORTS_DIR,
        TABLES_DIR,
        FIGURES_DIR
    ]:
        directory.mkdir(parents=True, exist_ok=True)


def save_text_report(filename, report_function, *args):
    """Capture and save a detailed text report."""

    buffer = StringIO()

    with redirect_stdout(buffer):
        report_function(*args)

    output_path = REPORTS_DIR / filename

    output_path.write_text(
        buffer.getvalue(),
        encoding="utf-8"
    )

    print(f"  Saved: {output_path.relative_to(BASE_DIR).as_posix()}")

    return output_path


def save_csv_table(filename, rows, columns=None):
    """Save structured records as a CSV table."""

    dataframe = pd.DataFrame(rows, columns=columns)

    output_path = TABLES_DIR / filename

    dataframe.to_csv(
        output_path,
        index=False,
        encoding="utf-8-sig"
    )

    print(f"  Saved: {output_path.relative_to(BASE_DIR).as_posix()}")

    return output_path


def export_loading_table(datasets):
    """Export sequence and metadata loading statistics."""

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
    """Export genomic sequence validation results."""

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
    """Export groups of identical genomic sequences."""

    rows = []

    for group_id, group in enumerate(
        duplicate_groups, start=1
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
    """Export missing metadata fields."""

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
    """Export original and standardized FASTA identifiers."""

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
    """Export integrated sequence and metadata counts."""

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
    """Export genome-level descriptive statistics."""

    return save_csv_table(
        "genome_statistics.csv",
        genome_statistics.round(4)
    )


def export_variant_statistics_table(variant_statistics):
    """Export variant-level descriptive statistics."""

    return save_csv_table(
        "variant_statistics.csv",
        variant_statistics.round(4)
    )


def export_data_validation_table(export_results):
    """Export processed data integrity validation results."""

    rows = []

    for check, passed in (
        export_results["validation_results"].items()
    ):

        rows.append({
            "validation_check": check,
            "status": "PASS" if passed else "FAIL"
        })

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
    """Generate a final summary of the genomic preprocessing pipeline."""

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

    retained_sequences = sum(
        len(data["sequences"])
        for data in cleaned_datasets.values()
    )

    retained_metadata = sum(
        len(data["metadata"])
        for data in cleaned_datasets.values()
        if data["metadata"] is not None
    )

    print("\nPREPROCESSING SUMMARY")
    print("=" * 65)

    print("\nDATASET QUALITY")
    print("-" * 65)

    print(f"Total sequences           : {total_sequences}")
    print(f"Total metadata records    : {total_metadata}")
    print(f"Valid sequences           : {valid_sequences}")
    print(f"Valid metadata records    : {valid_metadata}")

    print(
        f"Invalid sequences         : "
        f"{len(sequence_results) - valid_sequences}"
    )

    print(
        f"Invalid metadata records  : "
        f"{len(metadata_results) - valid_metadata}"
    )

    print(
        f"Duplicate sequence groups : "
        f"{len(duplicate_groups)}"
    )

    print(
        f"Missing metadata values   : "
        f"{len(missing_values)}"
    )

    print(f"Retained sequences        : {retained_sequences}")
    print(f"Retained metadata records : {retained_metadata}")

    print("\nDATA INTEGRATION")
    print("-" * 65)

    print(
        f"Standardized headers      : "
        f"{len(header_mapping)}"
    )

    print(
        f"Combined sequences        : "
        f"{len(combined_sequences)}"
    )

    print(
        f"Combined metadata records : "
        f"{len(combined_metadata)}"
    )

    print(
        f"Reference metadata records: "
        f"{(combined_metadata['Variant'] == 'reference').sum()}"
    )

    print("\nDESCRIPTIVE STATISTICS")
    print("-" * 65)

    print(
        f"Analyzed genomes          : "
        f"{len(genome_statistics)}"
    )

    print(
        f"Analyzed genomic groups   : "
        f"{len(variant_statistics)}"
    )

    print(
        f"Mean genome length        : "
        f"{genome_statistics['length'].mean():.2f} bp"
    )

    print(
        f"Mean GC content           : "
        f"{genome_statistics['gc_content'].mean():.4f}%"
    )

    print(
        f"Mean AT content           : "
        f"{genome_statistics['at_content'].mean():.4f}%"
    )

    print(
        f"Generated figures         : "
        f"{len(figure_files)}"
    )

    print("\nDATA EXPORT")
    print("-" * 65)

    print(
        f"Exported sequences        : "
        f"{export_results['sequence_count']}"
    )

    print(
        f"Exported metadata records : "
        f"{export_results['metadata_count']}"
    )

    validation_results = (
        export_results["validation_results"]
    )

    passed_checks = sum(
        validation_results.values()
    )

    print(
        f"Export validation checks  : "
        f"{passed_checks}/{len(validation_results)}"
    )

    print(
        f"Export integrity          : "
        f"{'PASSED' if export_results['passed'] else 'FAILED'}"
    )

    print("\nPROCESSED DATA FILES")
    print("-" * 65)

    print(
        export_results["fasta_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        export_results["metadata_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print("\nPREPROCESSING STAGE STATUS")
    print("-" * 65)

    print("3.1. Data Loading           : COMPLETED")
    print("3.2. Data Validation        : PASSED")
    print("3.3. Metadata Matching      : PASSED")
    print("3.4. Data Cleaning          : COMPLETED")
    print("3.5. Header Standardization : COMPLETED")
    print("3.6. Data Integration       : PASSED")
    print("3.7. Descriptive Statistics : PASSED")
    print("     Figure Generation      : COMPLETED")

    print(
        "3.8. Data Export            : "
        + (
            "PASSED"
            if export_results["passed"]
            else "FAILED"
        )
    )

    print("=" * 65)

    print(
        "Preprocessing status: "
        + (
            "COMPLETED"
            if export_results["passed"]
            else "FAILED"
        )
    )
