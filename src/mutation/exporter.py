
"""Export mutation analysis results to CSV and JSON files."""

import csv
import hashlib
import json
import os
import tempfile

from datetime import datetime, timezone
from pathlib import Path

from src.config import (
    BASE_DIR,
    MUTATION_TABLES_DIR,
    MUTATION_COMPARISON_DIR,
    MUTATION_STATISTICS_DIR,
    MUTATION_SUMMARY_FILE,
    MUTATION_EXPORT_MANIFEST,
    MUTATION_CSV_ENCODING,
    MUTATION_JSON_ENCODING,
    MUTATION_JSON_INDENT
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input
from src.mutation.coordinate_mapper import build_coordinate_map
from src.mutation.mutation_detector import detect_all_mutations
from src.mutation.region_annotator import annotate_all_mutations

from src.mutation.amino_acid_analyzer import (
    load_reference_annotation,
    build_cds_models,
    analyze_amino_acid_mutations
)

from src.mutation.frequency_analyzer import (
    analyze_mutation_frequencies
)

from src.mutation.variant_comparator import compare_variants

from src.mutation.statistics import (
    calculate_mutation_statistics,
    validate_statistics
)


def create_export_directories():
    """Create mutation export directories."""

    directories = [
        MUTATION_TABLES_DIR,
        MUTATION_COMPARISON_DIR,
        MUTATION_STATISTICS_DIR
    ]

    for directory in directories:

        directory.mkdir(
            parents=True,
            exist_ok=True
        )


def get_relative_path(path):
    """Return a project-relative path when possible."""

    path = Path(path).resolve()

    try:

        return path.relative_to(
            BASE_DIR.resolve()
        ).as_posix()

    except ValueError:

        return path.as_posix()


def calculate_file_hash(path):
    """Calculate the SHA-256 hash of a file."""

    digest = hashlib.sha256()

    with open(path, "rb") as file:

        for chunk in iter(
            lambda: file.read(65536),
            b""
        ):

            digest.update(chunk)

    return digest.hexdigest()


def create_file_record(path, record_count, file_format):
    """Create metadata for an exported file."""

    path = Path(path)

    return {
        "File_Name": path.name,
        "Relative_Path": get_relative_path(path),
        "Format": file_format,
        "Record_Count": record_count,
        "File_Size_Bytes": path.stat().st_size,
        "SHA256": calculate_file_hash(path)
    }


def collect_fieldnames(records, fieldnames=None):
    """Collect CSV field names while preserving order."""

    fields = list(fieldnames or [])

    seen = set(fields)

    for record in records:

        for key in record:

            if key not in seen:

                fields.append(key)

                seen.add(key)

    return fields


def atomic_write(path, encoding, writer):
    """Write a file through a temporary file."""

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding=encoding,
            newline="",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False
        ) as temporary_file:

            temporary_path = Path(
                temporary_file.name
            )

            writer(temporary_file)

            temporary_file.flush()

            os.fsync(
                temporary_file.fileno()
            )

        os.replace(
            temporary_path,
            path
        )

    finally:

        if (
            temporary_path is not None
            and temporary_path.exists()
        ):

            temporary_path.unlink()


def export_csv(records, path, fieldnames=None):
    """Export records to a CSV file."""

    records = list(records)

    fields = collect_fieldnames(
        records,
        fieldnames
    )

    def write_csv(file):

        if not fields:
            return

        writer = csv.DictWriter(
            file,
            fieldnames=fields,
            extrasaction="raise"
        )

        writer.writeheader()

        writer.writerows(records)

    atomic_write(
        path,
        MUTATION_CSV_ENCODING,
        write_csv
    )

    return create_file_record(
        path,
        len(records),
        "csv"
    )


def export_json(data, path):
    """Export structured data to a JSON file."""

    def write_json(file):

        json.dump(
            data,
            file,
            indent=MUTATION_JSON_INDENT,
            ensure_ascii=False,
            allow_nan=False
        )

        file.write("\n")

    atomic_write(
        path,
        MUTATION_JSON_ENCODING,
        write_json
    )

    return create_file_record(
        path,
        None,
        "json"
    )


def build_coordinate_records(coordinate_map):
    """Convert coordinate mappings into tabular records."""

    records = []

    for column, position in coordinate_map[
        "alignment_to_reference"
    ].items():

        records.append({
            "Alignment_Position": column,
            "Reference_Position": position,
            "Is_Reference_Gap": position is None,
            "Insertion_Anchor": coordinate_map[
                "insertion_anchors"
            ].get(column)
        })

    return records


def build_sequence_column_records(mutation_results):
    """Convert alignment column statistics into records."""

    records = []

    categories = [
        "match",
        "substitution",
        "insertion",
        "deletion",
        "shared_gap",
        "ambiguous",
        "terminal_gap"
    ]

    for result in mutation_results["sequence_results"]:

        sequence_id = result["sequence_id"]

        variant, _, accession = sequence_id.partition("_")

        counts = result["column_counts"]

        record = {
            "Sequence_ID": sequence_id,
            "Variant": variant.lower(),
            "Accession": accession
        }

        for category in categories:

            record[category] = counts.get(
                category,
                0
            )

        record["Total_Alignment_Columns"] = sum(
            counts.values()
        )

        record["Mutation_Events"] = len(
            result["mutations"]
        )

        records.append(record)

    return records


def export_core_results(
    coordinate_map,
    mutation_results,
    annotation_results,
    amino_acid_results
):
    """Export coordinate, mutation and annotation records."""

    tables = {
        "coordinate_mapping.csv": (
            build_coordinate_records(coordinate_map)
        ),
        "mutation_events.csv": (
            mutation_results["mutations"]
        ),
        "annotated_mutations.csv": (
            annotation_results["mutations"]
        ),
        "amino_acid_effects.csv": (
            amino_acid_results["effects"]
        ),
        "sequence_column_statistics.csv": (
            build_sequence_column_records(
                mutation_results
            )
        )
    }

    exported = []

    for filename, records in tables.items():

        exported.append(
            export_csv(
                records,
                MUTATION_TABLES_DIR / filename
            )
        )

    return exported


def export_frequency_results(frequency_results):
    """Export nucleotide and amino acid frequencies."""

    tables = {
        "nucleotide_frequencies.csv": (
            frequency_results["nucleotide_frequencies"]
        ),
        "amino_acid_frequencies.csv": (
            frequency_results["amino_acid_frequencies"]
        )
    }

    exported = []

    for filename, records in tables.items():

        exported.append(
            export_csv(
                records,
                MUTATION_TABLES_DIR / filename
            )
        )

    return exported


def export_comparison_results(comparison_results):
    """Export profiles and pairwise variant comparisons."""

    exported = []

    for scope, result in comparison_results.items():

        tables = {
            f"{scope}_profiles.csv": (
                result["profiles"]
            ),
            f"{scope}_variant_summary.csv": (
                result["variant_summaries"]
            ),
            f"{scope}_pairwise.csv": (
                result["pairwise_comparisons"]
            )
        }

        for filename, records in tables.items():

            exported.append(
                export_csv(
                    records,
                    MUTATION_COMPARISON_DIR / filename
                )
            )

    return exported


def export_statistics_results(statistics_results):
    """Export descriptive mutation statistics."""

    aa_statistics = statistics_results[
        "amino_acid_statistics"
    ]

    tables = {
        "genome_statistics.csv": (
            statistics_results["genome_statistics"]
        ),
        "variant_statistics.csv": (
            statistics_results["variant_statistics"]
        ),
        "mutation_type_statistics.csv": (
            statistics_results["mutation_type_statistics"]
        ),
        "region_statistics.csv": (
            statistics_results["region_statistics"]
        ),
        "substitution_spectrum.csv": (
            statistics_results["substitution_spectrum"]
        ),
        "titv_statistics.csv": (
            statistics_results["titv_statistics"]
        ),
        "amino_acid_effect_statistics.csv": (
            aa_statistics["effect_statistics"]
        ),
        "protein_statistics.csv": (
            aa_statistics["protein_statistics"]
        ),
        "frequency_statistics.csv": (
            statistics_results["frequency_statistics"]
        ),
        "comparison_statistics.csv": (
            statistics_results["comparison_statistics"]
        )
    }

    exported = []

    for filename, records in tables.items():

        exported.append(
            export_csv(
                records,
                MUTATION_STATISTICS_DIR / filename
            )
        )

    return exported


def build_summary(
    data,
    statistics_results,
    frequency_results,
    comparison_results
):
    """Build a structured mutation analysis summary."""

    return {
        "Analysis": "SARS-CoV-2 Mutation Analysis",
        "Generated_At_UTC": datetime.now(
            timezone.utc
        ).isoformat(),

        "Input_Files": {
            "Aligned_FASTA": get_relative_path(
                data["fasta_path"]
            ),
            "Metadata": get_relative_path(
                data["metadata_path"]
            )
        },

        "Dataset_Summary": statistics_results[
            "dataset_summary"
        ],

        "Mutation_Summary": statistics_results[
            "mutation_summary"
        ],

        "Descriptive_Statistics": statistics_results[
            "global_descriptive_statistics"
        ],

        "Amino_Acid_Summary": statistics_results[
            "amino_acid_statistics"
        ]["summary"],

        "Frequency_Group_Sizes": frequency_results[
            "group_sizes"
        ],

        "Frequency_Record_Counts": {
            "Nucleotide": len(
                frequency_results["nucleotide_frequencies"]
            ),
            "Amino_Acid": len(
                frequency_results["amino_acid_frequencies"]
            )
        },

        "Comparison_Summary": {
            scope: {
                "Unique_Mutations": result[
                    "total_unique_mutations"
                ],
                "Profile_Counts": result[
                    "profile_counts"
                ],
                "Characteristic_Mutations": result[
                    "total_characteristic_mutations"
                ],
                "Pairwise_Comparisons": len(
                    result["pairwise_comparisons"]
                )
            }
            for scope, result in comparison_results.items()
        }
    }


def validate_exported_files(exported_files):
    """Verify exported file sizes, hashes and CSV row counts."""

    errors = []

    paths = set()

    for record in exported_files:

        path = BASE_DIR / record["Relative_Path"]

        if path in paths:

            errors.append(
                f"Duplicate exported path: {path}"
            )

        paths.add(path)

        if not path.is_file():

            errors.append(
                f"Missing exported file: {path}"
            )

            continue

        if path.stat().st_size != record["File_Size_Bytes"]:

            errors.append(
                f"File size mismatch: {path}"
            )

        if calculate_file_hash(path) != record["SHA256"]:

            errors.append(
                f"File hash mismatch: {path}"
            )

        if record["Format"] == "csv":

            with open(
                path,
                encoding=MUTATION_CSV_ENCODING,
                newline=""
            ) as file:

                reader = csv.reader(file)

                header = next(reader, None)

                actual_count = sum(
                    1 for _ in reader
                )

            if (
                actual_count != record["Record_Count"]
                or (
                    header is None
                    and record["Record_Count"] > 0
                )
            ):

                errors.append(
                    f"CSV row count mismatch: {path}"
                )

        elif record["Format"] == "json":

            try:

                with open(
                    path,
                    encoding=MUTATION_JSON_ENCODING
                ) as file:

                    json.load(file)

            except (OSError, ValueError):

                errors.append(
                    f"Invalid JSON file: {path}"
                )

    return not errors, errors


def export_mutation_results(
    data,
    coordinate_map,
    mutation_results,
    annotation_results,
    amino_acid_results,
    frequency_results,
    comparison_results,
    statistics_results
):
    """Export and validate all mutation analysis results."""

    passed, errors = validate_statistics(
        statistics_results
    )

    if not passed:

        raise ValueError(
            "Invalid mutation statistics:\n"
            + "\n".join(errors)
        )

    create_export_directories()

    # Remove the previous manifest before starting a new export.
    # A failed run must not retain an old success manifest.
    MUTATION_EXPORT_MANIFEST.unlink(
        missing_ok=True
    )

    exported_files = []

    exported_files.extend(
        export_core_results(
            coordinate_map,
            mutation_results,
            annotation_results,
            amino_acid_results
        )
    )

    exported_files.extend(
        export_frequency_results(
            frequency_results
        )
    )

    exported_files.extend(
        export_comparison_results(
            comparison_results
        )
    )

    exported_files.extend(
        export_statistics_results(
            statistics_results
        )
    )

    summary = build_summary(
        data,
        statistics_results,
        frequency_results,
        comparison_results
    )

    exported_files.append(
        export_json(
            summary,
            MUTATION_SUMMARY_FILE
        )
    )

    passed, errors = validate_exported_files(
        exported_files
    )

    if not passed:

        raise ValueError(
            "Export validation failed:\n"
            + "\n".join(errors)
        )

    manifest = {
        "Generated_At_UTC": datetime.now(
            timezone.utc
        ).isoformat(),

        "Status": "success",

        "Exported_File_Count": len(exported_files),

        "CSV_File_Count": sum(
            record["Format"] == "csv"
            for record in exported_files
        ),

        "JSON_File_Count": sum(
            record["Format"] == "json"
            for record in exported_files
        ),

        "Total_CSV_Records": sum(
            record["Record_Count"]
            for record in exported_files
            if record["Record_Count"] is not None
        ),

        "Files": exported_files
    }

    manifest_record = export_json(
        manifest,
        MUTATION_EXPORT_MANIFEST
    )

    return {
        "exported_files": exported_files + [
            manifest_record
        ],
        "manifest": manifest,
        "total_files": len(exported_files) + 1,
        "validation_passed": True
    }


def print_export_report(results):
    """Print a mutation export summary."""

    print("\nMUTATION EXPORT REPORT")
    print("=" * 85)

    print(
        "Output directory:",
        get_relative_path(MUTATION_TABLES_DIR)
    )

    print("\nEXPORTED FILES")
    print("-" * 85)

    print(
        f"{'File':<52}"
        f"{'Format':>8}"
        f"{'Records':>12}"
        f"{'Bytes':>12}"
    )

    for record in results["exported_files"]:

        count = record["Record_Count"]

        count_text = (
            str(count)
            if count is not None
            else "-"
        )

        print(
            f"{record['File_Name']:<52}"
            f"{record['Format']:>8}"
            f"{count_text:>12}"
            f"{record['File_Size_Bytes']:>12}"
        )

    print("\nEXPORT SUMMARY")
    print("-" * 85)

    print(
        "CSV files:",
        results["manifest"]["CSV_File_Count"]
    )

    print(
        "JSON files:",
        results["manifest"]["JSON_File_Count"] + 1
    )

    print(
        "Total exported files:",
        results["total_files"]
    )

    print(
        "Total CSV records:",
        results["manifest"]["Total_CSV_Records"]
    )

    print(
        "Manifest:",
        get_relative_path(
            MUTATION_EXPORT_MANIFEST
        )
    )

    print("\nEXPORT VALIDATION")
    print("-" * 85)

    print("File existence: PASSED")
    print("File size verification: PASSED")
    print("SHA-256 verification: PASSED")
    print("CSV row count verification: PASSED")
    print("JSON validation: PASSED")

    print("=" * 85)
    print("Mutation export: SUCCESS")


if __name__ == "__main__":

    try:

        data = load_mutation_data()

        passed, errors = validate_mutation_input(data)

        if not passed:

            raise ValueError(
                "Input validation failed:\n"
                + "\n".join(errors)
            )

        coordinate_map = build_coordinate_map(
            data["reference"].seq
        )

        mutation_results = detect_all_mutations(
            data,
            coordinate_map
        )

        annotation_results = annotate_all_mutations(
            mutation_results
        )

        genbank = load_reference_annotation(
            data["reference"]
        )

        cds_models = build_cds_models(genbank)

        amino_acid_results = analyze_amino_acid_mutations(
            data,
            annotation_results,
            coordinate_map,
            cds_models
        )

        frequency_results = analyze_mutation_frequencies(
            data,
            annotation_results,
            amino_acid_results,
            coordinate_map,
            cds_models
        )

        comparison_results = compare_variants(
            frequency_results
        )

        statistics_results = calculate_mutation_statistics(
            data,
            coordinate_map,
            annotation_results,
            amino_acid_results,
            frequency_results,
            comparison_results
        )

        results = export_mutation_results(
            data,
            coordinate_map,
            mutation_results,
            annotation_results,
            amino_acid_results,
            frequency_results,
            comparison_results,
            statistics_results
        )

        print_export_report(results)

    except (OSError, ValueError) as error:

        print(f"\nMutation export failed: {error}")

        raise SystemExit(1)
