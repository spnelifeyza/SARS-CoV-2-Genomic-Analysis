
"""Coordinate dynamic genomic preprocessing and processed data export."""

import sys

from contextlib import redirect_stdout, redirect_stderr

from src.config import PREPROCESSING_PIPELINE_LOG

from src.preprocessing.loader import (
    load_all_data,
    print_loading_report
)

from src.preprocessing.validator import (
    validate_dataset,
    print_validation_report
)

from src.preprocessing.metadata import (
    validate_metadata,
    print_metadata_report
)

from src.preprocessing.cleaner import (
    detect_duplicate_sequences,
    detect_missing_metadata,
    clean_datasets,
    print_cleaning_report
)

from src.preprocessing.standardizer import (
    standardize_headers,
    print_standardization_report
)

from src.preprocessing.integration import (
    integrate_datasets,
    validate_integration,
    print_integration_report
)

from src.preprocessing.statistics import (
    calculate_dataset_statistics,
    calculate_variant_statistics,
    validate_statistics,
    print_statistics_report
)

from src.preprocessing.visualizer import (
    generate_statistics_figures
)

from src.preprocessing.exporter import (
    export_combined_sequences,
    export_combined_metadata,
    validate_exported_data,
    print_export_report
)

from src.preprocessing.reporter import (
    create_output_directories,
    save_text_report,
    export_loading_table,
    export_sequence_validation_table,
    export_metadata_validation_table,
    export_duplicate_sequences_table,
    export_missing_metadata_table,
    export_header_mapping_table,
    export_integration_table,
    export_genome_statistics_table,
    export_variant_statistics_table,
    export_data_validation_table,
    print_preprocessing_summary
)

class Tee:
    """Write pipeline output to both terminal and log file."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, message):
        for stream in self.streams:
            stream.write(message)
        return len(message)

    def flush(self):
        for stream in self.streams:
            stream.flush()

def get_dataset_counts(datasets):
    """Calculate expected record counts from loaded genomic data."""

    sequence_count = sum(
        len(data["sequences"])
        for data in datasets.values()
    )

    metadata_count = sum(
        len(data["sequences"])
        for variant, data in datasets.items()
        if variant != "reference"
    )

    return sequence_count, metadata_count


def stop_pipeline(message):
    """Terminate preprocessing after a failed stage."""

    print(f"\n{message}")
    print("Pipeline status: FAILED")

    raise SystemExit(1)


def main():
    """Execute the genomic preprocessing pipeline."""

    create_output_directories()

    generated_files = []

    print("\nGENOMIC DATA PREPROCESSING")
    print("=" * 65)

    # ========================================================
    # 3.1. DATA LOADING
    # ========================================================

    try:

        datasets = load_all_data()

    except (OSError, ValueError) as error:

        stop_pipeline(
            f"[3.1] Data Loading: FAILED\nError: {error}"
        )

    expected_sequences, expected_metadata = (
        get_dataset_counts(datasets)
    )

    print("\n[3.1] Data Loading: COMPLETED")

    print(f"  Variant groups: {len(datasets) - 1}")
    print(f"  Loaded sequences: {expected_sequences}")

    generated_files.append(
        save_text_report(
            "data_loading_report.txt",
            print_loading_report,
            datasets
        )
    )

    generated_files.append(
        export_loading_table(datasets)
    )

    # ========================================================
    # 3.2. DATA VALIDATION
    # ========================================================

    sequence_results, sequence_errors = (
        validate_dataset(datasets)
    )

    sequence_passed = (
        expected_sequences > 0
        and not sequence_errors
        and len(sequence_results) == expected_sequences
        and all(
            result["valid"]
            for result in sequence_results
        )
    )

    sequence_status = (
        "PASSED" if sequence_passed else "FAILED"
    )

    print(
        f"\n[3.2] Data Validation: {sequence_status}"
    )

    generated_files.append(
        save_text_report(
            "sequence_validation_report.txt",
            print_validation_report,
            sequence_results,
            sequence_errors
        )
    )

    generated_files.append(
        export_sequence_validation_table(
            sequence_results
        )
    )

    # ========================================================
    # 3.3. METADATA MATCHING
    # ========================================================

    metadata_results, metadata_errors = (
        validate_metadata(datasets)
    )

    metadata_passed = (
        expected_metadata > 0
        and not metadata_errors
        and len(metadata_results) == expected_metadata
        and all(
            result["valid"]
            for result in metadata_results
        )
    )

    metadata_status = (
        "PASSED" if metadata_passed else "FAILED"
    )

    print(
        f"\n[3.3] Metadata Matching: {metadata_status}"
    )

    generated_files.append(
        save_text_report(
            "metadata_validation_report.txt",
            print_metadata_report,
            metadata_results,
            metadata_errors
        )
    )

    generated_files.append(
        export_metadata_validation_table(
            metadata_results
        )
    )

    if not sequence_passed or not metadata_passed:

        stop_pipeline(
            "Check validation reports in results/reports/preprocessing/."
        )

    # ========================================================
    # 3.4. DATA CLEANING
    # ========================================================

    duplicate_groups = detect_duplicate_sequences(
        datasets
    )

    missing_values = detect_missing_metadata(
        datasets
    )

    cleaned_datasets = clean_datasets(
        datasets
    )

    print("\n[3.4] Data Cleaning: COMPLETED")

    generated_files.append(
        save_text_report(
            "data_cleaning_report.txt",
            print_cleaning_report,
            cleaned_datasets,
            duplicate_groups,
            missing_values
        )
    )

    generated_files.append(
        export_duplicate_sequences_table(
            duplicate_groups
        )
    )

    generated_files.append(
        export_missing_metadata_table(
            missing_values
        )
    )

    # ========================================================
    # 3.5. HEADER STANDARDIZATION
    # ========================================================

    try:

        standardized_datasets, header_mapping = (
            standardize_headers(cleaned_datasets)
        )

    except ValueError as error:

        stop_pipeline(
            f"[3.5] Header Standardization: FAILED\n"
            f"Error: {error}"
        )

    original_sequences = {
        record.id: str(record.seq)
        for data in cleaned_datasets.values()
        for record in data["sequences"]
    }

    standardized_sequences = {
        record.id: str(record.seq)
        for data in standardized_datasets.values()
        for record in data["sequences"]
    }

    standardization_passed = (
        len(header_mapping) == expected_sequences
        and len(original_sequences) == expected_sequences
        and len(standardized_sequences) == expected_sequences
        and len({
            item["original_accession"]
            for item in header_mapping
        }) == expected_sequences
        and len({
            item["standardized_id"]
            for item in header_mapping
        }) == expected_sequences
        and all(
            item["original_accession"] in original_sequences
            and item["standardized_id"] in standardized_sequences
            and original_sequences[
                item["original_accession"]
            ] == standardized_sequences[
                item["standardized_id"]
            ]
            for item in header_mapping
        )
    )

    if not standardization_passed:

        stop_pipeline(
            "[3.5] Header Standardization: FAILED"
        )

    print("\n[3.5] Header Standardization: COMPLETED")

    generated_files.append(
        save_text_report(
            "header_standardization_report.txt",
            print_standardization_report,
            header_mapping
        )
    )

    generated_files.append(
        export_header_mapping_table(
            header_mapping
        )
    )

    # ========================================================
    # 3.6. DATA INTEGRATION
    # ========================================================

    try:

        combined_sequences, combined_metadata = (
            integrate_datasets(
                standardized_datasets,
                header_mapping
            )
        )

    except ValueError as error:

        stop_pipeline(
            f"[3.6] Data Integration: FAILED\n"
            f"Error: {error}"
        )

    integration_passed, integration_errors = (
        validate_integration(
            combined_sequences,
            combined_metadata
        )
    )

    if len(combined_sequences) != expected_sequences:

        integration_errors.append(
            "Unexpected number of integrated sequences."
        )

    if len(combined_metadata) != expected_sequences:

        integration_errors.append(
            "Unexpected number of integrated metadata records."
        )

    integration_passed = (
        integration_passed
        and not integration_errors
    )

    integration_status = (
        "PASSED" if integration_passed else "FAILED"
    )

    print(
        f"\n[3.6] Data Integration: {integration_status}"
    )

    generated_files.append(
        save_text_report(
            "data_integration_report.txt",
            print_integration_report,
            combined_sequences,
            combined_metadata,
            integration_passed,
            integration_errors
        )
    )

    generated_files.append(
        export_integration_table(
            combined_sequences,
            combined_metadata
        )
    )

    if not integration_passed:

        stop_pipeline(
            "Check data_integration_report.txt."
        )

    # ========================================================
    # 3.7. DESCRIPTIVE STATISTICS
    # ========================================================

    genome_statistics = calculate_dataset_statistics(
        combined_sequences,
        combined_metadata
    )

    variant_statistics = calculate_variant_statistics(
        genome_statistics
    )

    statistics_passed, statistics_errors = (
        validate_statistics(
            genome_statistics,
            variant_statistics,
            combined_sequences
        )
    )

    statistics_status = (
        "PASSED" if statistics_passed else "FAILED"
    )

    print(
        f"\n[3.7] Descriptive Statistics: {statistics_status}"
    )

    generated_files.append(
        save_text_report(
            "descriptive_statistics_report.txt",
            print_statistics_report,
            genome_statistics,
            variant_statistics,
            statistics_passed,
            statistics_errors
        )
    )

    generated_files.append(
        export_genome_statistics_table(
            genome_statistics
        )
    )

    generated_files.append(
        export_variant_statistics_table(
            variant_statistics
        )
    )

    if not statistics_passed:

        stop_pipeline(
            "Check descriptive_statistics_report.txt."
        )

    print("\n[3.7] Figure Generation: STARTED")

    figure_files = generate_statistics_figures(
        genome_statistics
    )

    generated_files.extend(figure_files)

    print("[3.7] Figure Generation: COMPLETED")

    # ========================================================
    # 3.8. DATA EXPORT
    # ========================================================

    print("\n[3.8] Data Export: STARTED")

    try:

        fasta_path = export_combined_sequences(
            combined_sequences
        )

        metadata_path = export_combined_metadata(
            combined_metadata
        )

        generated_files.extend([
            fasta_path,
            metadata_path
        ])

        export_results = validate_exported_data(
            combined_sequences,
            combined_metadata,
            fasta_path,
            metadata_path
        )

    except (OSError, ValueError) as error:

        stop_pipeline(
            f"[3.8] Data Export: FAILED\nError: {error}"
        )

    generated_files.append(
        save_text_report(
            "data_export_report.txt",
            print_export_report,
            export_results
        )
    )

    generated_files.append(
        export_data_validation_table(
            export_results
        )
    )

    if not export_results["passed"]:

        stop_pipeline(
            "Data export failed. Do not use exported files."
        )

    print("[3.8] Data Export: PASSED")

    # ========================================================
    # PREPROCESSING SUMMARY
    # ========================================================

    generated_files.append(
        save_text_report(
            "preprocessing_summary.txt",
            print_preprocessing_summary,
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
        )
    )

    valid_sequences = sum(
        result["valid"]
        for result in sequence_results
    )

    valid_metadata = sum(
        result["valid"]
        for result in metadata_results
    )

    validation_results = (
        export_results["validation_results"]
    )

    print("\nPREPROCESSING SUMMARY")
    print("=" * 65)

    print(f"Variant groups        : {len(datasets) - 1}")
    print(f"Total genomic groups  : {len(datasets)}")

    print(
        f"Valid sequences       : "
        f"{valid_sequences}/{expected_sequences}"
    )

    print(
        f"Valid metadata        : "
        f"{valid_metadata}/{expected_metadata}"
    )

    print(f"Duplicate groups      : {len(duplicate_groups)}")
    print(f"Missing metadata      : {len(missing_values)}")
    print(f"Standardized headers  : {len(header_mapping)}")
    print(f"Combined sequences    : {len(combined_sequences)}")
    print(f"Combined metadata     : {len(combined_metadata)}")
    print(f"Analyzed genomes      : {len(genome_statistics)}")
    print(f"Analyzed groups       : {len(variant_statistics)}")
    print(f"Generated figures     : {len(figure_files)}")

    print(
        f"Exported sequences    : "
        f"{export_results['sequence_count']}"
    )

    print(
        f"Exported metadata     : "
        f"{export_results['metadata_count']}"
    )

    print(
        f"Export validation     : "
        f"{sum(validation_results.values())}"
        f"/{len(validation_results)}"
    )

    print(f"Generated files       : {len(generated_files)}")

    print("=" * 65)
    print("Pipeline status: COMPLETED")


if __name__ == "__main__":

    PREPROCESSING_PIPELINE_LOG.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with PREPROCESSING_PIPELINE_LOG.open(
        "w",
        encoding="utf-8"
    ) as log_file:

        with (
            redirect_stdout(Tee(sys.stdout, log_file)),
            redirect_stderr(Tee(sys.stderr, log_file))
        ):
            main()