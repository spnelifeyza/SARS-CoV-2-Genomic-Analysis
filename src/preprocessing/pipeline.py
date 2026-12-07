
"""Coordinate the execution of the genomic data preprocessing pipeline."""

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


def main():
    """Execute the genomic data preprocessing pipeline."""

    # 3.1. Data Loading
    datasets = load_all_data()
    print_loading_report(datasets)

    # 3.2. Data Validation
    sequence_results, sequence_errors = validate_dataset(datasets)

    print_validation_report(
        sequence_results,
        sequence_errors
    )

    # 3.3. Metadata Matching
    metadata_results, metadata_errors = validate_metadata(datasets)

    print_metadata_report(
        metadata_results,
        metadata_errors
    )

    # Stop preprocessing if validation fails
    if (
        sequence_errors
        or metadata_errors
        or len(sequence_results) != 26
        or len(metadata_results) != 25
        or not all(result["valid"] for result in sequence_results)
        or not all(result["valid"] for result in metadata_results)
    ):
        raise SystemExit(
            "Preprocessing stopped: validation failed."
        )


if __name__ == "__main__":
    main()
