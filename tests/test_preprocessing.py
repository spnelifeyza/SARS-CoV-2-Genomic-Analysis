
"""Test genomic preprocessing functions and automatically generate a test report."""

import math
import sys
import subprocess

from pathlib import Path

# Ensure project modules are accessible during direct execution.
PROJECT_ROOT = Path(__file__).resolve().parent.parent

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import pandas as pd
import pytest

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.config import (
    REPORTS_DIR,
    REQUIRED_METADATA_COLUMNS,
    EXPECTED_ORGANISM,
    EXPECTED_HOST,
    EXPECTED_LINEAGES,
    VARIANTS
)

from src.preprocessing.loader import (
    load_fasta,
    load_metadata
)

from src.preprocessing.validator import (
    validate_sequence
)

from src.preprocessing.metadata import (
    validate_metadata
)

from src.preprocessing.cleaner import (
    detect_duplicate_sequences,
    detect_missing_metadata,
    clean_datasets
)

from src.preprocessing.standardizer import (
    generate_standardized_id,
    standardize_headers
)

from src.preprocessing.integration import (
    integrate_datasets,
    validate_integration
)

from src.preprocessing.statistics import (
    calculate_genome_statistics,
    calculate_dataset_statistics,
    calculate_variant_statistics,
    validate_statistics
)

from src.preprocessing.exporter import (
    export_combined_sequences,
    export_combined_metadata,
    validate_exported_data
)

from src.preprocessing import exporter


# ============================================================
# TEST DATA
# ============================================================

def create_record(sequence, accession):
    """Create a controlled genomic sequence record."""

    return SeqRecord(
        Seq(sequence),
        id=accession,
        description=""
    )


@pytest.fixture
def sample_datasets():
    """Create a controlled dataset with six genomic groups."""

    datasets = {
        "reference": {
            "sequences": [
                create_record("ATGCGCNN", "NC_TEST.1")
            ],
            "metadata": None
        }
    }

    for variant in VARIANTS:

        records = []
        metadata_rows = []

        for index in range(1, 6):

            accession = f"{variant.upper()}_{index}.1"
            sequence = "ATGC" * 7500

            record = create_record(sequence, accession)

            records.append(record)

            metadata_rows.append({
                "Accession": accession,
                "Organism_Name": EXPECTED_ORGANISM,
                "Pangolin": EXPECTED_LINEAGES[variant],
                "PangoVersions": "test",
                "Isolate_Strain": "test_isolate",
                "Length": len(sequence),
                "Nuc_Completeness": "complete",
                "Geo_Location": "Test Location",
                "Host": EXPECTED_HOST,
                "Collection_Date": "2021-01-01",
                "Release_Date": "2021-02-01"
            })

        datasets[variant] = {
            "sequences": records,
            "metadata": pd.DataFrame(
                metadata_rows,
                columns=REQUIRED_METADATA_COLUMNS
            )
        }

    return datasets


@pytest.fixture
def integrated_data(sample_datasets):
    """Create standardized and integrated test data."""

    standardized, mapping = standardize_headers(
        sample_datasets
    )

    return integrate_datasets(
        standardized,
        mapping
    )


# ============================================================
# 3.1. DATA LOADING TESTS
# ============================================================

def test_load_fasta(tmp_path):
    """Verify FASTA sequence loading."""

    fasta_path = tmp_path / "test.fasta"

    fasta_path.write_text(
        ">TEST_1\nATGC\n>TEST_2\nATGCAA\n",
        encoding="utf-8"
    )

    records = load_fasta(fasta_path)

    assert len(records) == 2
    assert records[0].id == "TEST_1"
    assert str(records[0].seq) == "ATGC"
    assert str(records[1].seq) == "ATGCAA"


def test_load_metadata(tmp_path):
    """Verify CSV metadata loading."""

    csv_path = tmp_path / "test.csv"

    csv_path.write_text(
        "Accession,Length\nTEST_1,4\nTEST_2,6\n",
        encoding="utf-8"
    )

    metadata = load_metadata(csv_path)

    assert len(metadata) == 2
    assert metadata.iloc[0]["Accession"] == "TEST_1"
    assert metadata.iloc[1]["Length"] == 6


# ============================================================
# 3.2. DATA VALIDATION TESTS
# ============================================================

def test_valid_sequence():
    """Accept a valid genomic sequence."""

    record = create_record(
        "ATGC" * 7500,
        "VALID"
    )

    result = validate_sequence(record)

    assert result["valid"]
    assert result["length"] == 30000
    assert result["n_count"] == 0
    assert result["ambiguous_count"] == 0


@pytest.mark.parametrize("length", [28999, 30001])
def test_invalid_sequence_length(length):
    """Reject sequences outside the allowed length range."""

    record = create_record(
        "A" * length,
        "INVALID_LENGTH"
    )

    result = validate_sequence(record)

    assert not result["valid"]


@pytest.mark.parametrize("length", [29000, 30000])
def test_valid_length_boundaries(length):
    """Accept sequences at the allowed length boundaries."""

    record = create_record(
        "A" * length,
        "BOUNDARY_LENGTH"
    )

    result = validate_sequence(record)

    assert result["valid"]


def test_invalid_nucleotide():
    """Reject unsupported nucleotide characters."""

    record = create_record(
        "A" * 29999 + "X",
        "INVALID_CHARACTER"
    )

    result = validate_sequence(record)

    assert not result["valid"]


def test_high_n_percentage():
    """Reject sequences exceeding the N percentage threshold."""

    record = create_record(
        "A" * 29699 + "N" * 301,
        "HIGH_N"
    )

    result = validate_sequence(record)

    assert result["n_percentage"] > 1.0
    assert not result["valid"]


def test_n_percentage_boundary():
    """Accept sequences containing exactly one percent N."""

    record = create_record(
        "A" * 29700 + "N" * 300,
        "BOUNDARY_N"
    )

    result = validate_sequence(record)

    assert result["n_percentage"] == pytest.approx(1.0)
    assert result["valid"]


def test_valid_ambiguous_nucleotides():
    """Accept supported IUPAC ambiguous nucleotides."""

    record = create_record(
        "A" * 29997 + "RYN",
        "AMBIGUOUS"
    )

    result = validate_sequence(record)

    assert result["valid"]
    assert result["n_count"] == 1
    assert result["ambiguous_count"] == 3


# ============================================================
# 3.3. METADATA MATCHING TESTS
# ============================================================

def test_valid_metadata(sample_datasets):
    """Accept correctly matched variant metadata."""

    results, errors = validate_metadata(
        sample_datasets
    )

    assert len(results) == 25
    assert not errors
    assert all(
        result["valid"]
        for result in results
    )


def test_metadata_lineage_mismatch(sample_datasets):
    """Detect incorrect variant lineage information."""

    sample_datasets["alpha"]["metadata"].loc[
        0, "Pangolin"
    ] = "INVALID_LINEAGE"

    results, errors = validate_metadata(
        sample_datasets
    )

    assert errors or any(
        not result["valid"]
        for result in results
    )


def test_metadata_length_mismatch(sample_datasets):
    """Detect inconsistent genome length information."""

    sample_datasets["alpha"]["metadata"].loc[
        0, "Length"
    ] = 29999

    results, errors = validate_metadata(
        sample_datasets
    )

    assert errors or any(
        not result["valid"]
        for result in results
    )


def test_metadata_accession_mismatch(sample_datasets):
    """Detect inconsistent FASTA and metadata accessions."""

    sample_datasets["alpha"]["metadata"].loc[
        0, "Accession"
    ] = "UNKNOWN_ACCESSION"

    results, errors = validate_metadata(
        sample_datasets
    )

    assert errors or any(
        not result["valid"]
        for result in results
    )


# ============================================================
# 3.4. DATA CLEANING TESTS
# ============================================================

def test_duplicate_sequence_detection():
    """Detect identical sequences with different identifiers."""

    datasets = {
        "alpha": {
            "sequences": [
                create_record("ATGC", "SEQ_1"),
                create_record("ATGC", "SEQ_2"),
                create_record("AAAA", "SEQ_3")
            ],
            "metadata": None
        }
    }

    duplicate_groups = detect_duplicate_sequences(
        datasets
    )

    assert len(duplicate_groups) == 1
    assert len(duplicate_groups[0]) == 2

    assert {
        item["accession"]
        for item in duplicate_groups[0]
    } == {"SEQ_1", "SEQ_2"}


def test_missing_metadata_detection(sample_datasets):
    """Detect missing metadata values."""

    sample_datasets["alpha"]["metadata"].loc[
        0, "Isolate_Strain"
    ] = None

    missing_values = detect_missing_metadata(
        sample_datasets
    )

    assert any(
        item["variant"] == "alpha"
        and item["column"] == "Isolate_Strain"
        for item in missing_values
    )


def test_data_cleaning(sample_datasets):
    """Normalize data without modifying original records."""

    original_record = (
        sample_datasets["alpha"]["sequences"][0]
    )

    original_record.seq = Seq("atgcn")

    sample_datasets["alpha"]["metadata"].loc[
        0, "Nuc_Completeness"
    ] = " Complete "

    cleaned = clean_datasets(sample_datasets)

    cleaned_record = (
        cleaned["alpha"]["sequences"][0]
    )

    assert str(cleaned_record.seq) == "ATGCN"
    assert str(original_record.seq) == "atgcn"

    assert (
        cleaned["alpha"]["metadata"]
        .loc[0, "Nuc_Completeness"]
        == "complete"
    )

    assert (
        sample_datasets["alpha"]["metadata"]
        .loc[0, "Nuc_Completeness"]
        == " Complete "
    )


# ============================================================
# 3.5. HEADER STANDARDIZATION TESTS
# ============================================================

def test_standardized_id():
    """Verify the standardized identifier format."""

    result = generate_standardized_id(
        "alpha",
        "TEST.1"
    )

    assert result == "Alpha_TEST.1"


def test_header_standardization(sample_datasets):
    """Verify unique headers and preserved sequence content."""

    standardized, mapping = standardize_headers(
        sample_datasets
    )

    assert len(mapping) == 26

    identifiers = [
        item["standardized_id"]
        for item in mapping
    ]

    assert len(set(identifiers)) == 26

    original = (
        sample_datasets["alpha"]["sequences"][0]
    )

    updated = (
        standardized["alpha"]["sequences"][0]
    )

    assert updated.id == f"Alpha_{original.id}"
    assert updated.description == ""
    assert str(updated.seq) == str(original.seq)

    assert original.id == "ALPHA_1.1"


def test_duplicate_standardized_id():
    """Reject duplicate standardized identifiers."""

    datasets = {
        "alpha": {
            "sequences": [
                create_record("ATGC", "TEST"),
                create_record("AAAA", "TEST")
            ],
            "metadata": None
        }
    }

    with pytest.raises(ValueError):
        standardize_headers(datasets)


# ============================================================
# 3.6. DATA INTEGRATION TESTS
# ============================================================

def test_data_integration(integrated_data):
    """Verify integrated sequence and metadata records."""

    sequences, metadata = integrated_data

    assert len(sequences) == 26
    assert len(metadata) == 26

    assert metadata["Sequence_ID"].is_unique
    assert metadata["Accession"].is_unique

    assert [
        record.id for record in sequences
    ] == metadata["Sequence_ID"].tolist()

    reference = metadata[
        metadata["Variant"] == "reference"
    ]

    assert len(reference) == 1
    assert pd.isna(reference.iloc[0]["Pangolin"])
    assert reference.iloc[0]["Length"] == 8


def test_integration_validation(integrated_data):
    """Accept correctly integrated genomic data."""

    sequences, metadata = integrated_data

    passed, errors = validate_integration(
        sequences,
        metadata
    )

    assert passed
    assert not errors


def test_integration_length_mismatch(integrated_data):
    """Detect incorrect integrated sequence lengths."""

    sequences, metadata = integrated_data

    metadata = metadata.copy()

    metadata.loc[0, "Length"] = 999

    passed, errors = validate_integration(
        sequences,
        metadata
    )

    assert not passed
    assert errors


# ============================================================
# 3.7. DESCRIPTIVE STATISTICS TESTS
# ============================================================

def test_nucleotide_counts():
    """Verify nucleotide composition calculations."""

    record = create_record(
        "ATGCGCNN",
        "TEST"
    )

    result = calculate_genome_statistics(
        record,
        "alpha",
        "TEST"
    )

    assert result["length"] == 8
    assert result["a_count"] == 1
    assert result["t_count"] == 1
    assert result["g_count"] == 2
    assert result["c_count"] == 2
    assert result["n_count"] == 2
    assert result["standard_count"] == 6
    assert result["ambiguous_count"] == 2


def test_gc_at_content():
    """Verify GC and AT percentages."""

    record = create_record(
        "ATGCGCNN",
        "TEST"
    )

    result = calculate_genome_statistics(
        record,
        "alpha",
        "TEST"
    )

    assert result["gc_content"] == pytest.approx(
        66.6666667
    )

    assert result["at_content"] == pytest.approx(
        33.3333333
    )

    assert (
        result["gc_content"]
        + result["at_content"]
    ) == pytest.approx(100.0)


def test_ambiguous_percentage():
    """Verify N and other ambiguous nucleotide percentages."""

    record = create_record(
        "ATGCNRYN",
        "TEST"
    )

    result = calculate_genome_statistics(
        record,
        "alpha",
        "TEST"
    )

    assert result["n_count"] == 2
    assert result["ambiguous_count"] == 4
    assert result["other_ambiguous_count"] == 2

    assert result["n_percentage"] == pytest.approx(25.0)

    assert result["ambiguous_percentage"] == (
        pytest.approx(50.0)
    )


def test_no_standard_nucleotides():
    """Handle undefined GC content without division by zero."""

    record = create_record(
        "NNNN",
        "TEST"
    )

    result = calculate_genome_statistics(
        record,
        "alpha",
        "TEST"
    )

    assert math.isnan(result["gc_content"])
    assert math.isnan(result["at_content"])
    assert result["n_percentage"] == 100.0


def test_variant_statistics():
    """Verify group mean and sample standard deviation."""

    records = [
        create_record("AAAA", "TEST_1"),
        create_record("GGGG", "TEST_2")
    ]

    rows = [
        calculate_genome_statistics(
            record,
            "alpha",
            record.id
        )
        for record in records
    ]

    statistics = pd.DataFrame(rows)

    variant_statistics = (
        calculate_variant_statistics(statistics)
    )

    alpha = variant_statistics.iloc[0]

    assert alpha["genome_count"] == 2
    assert alpha["gc_content_min"] == 0.0
    assert alpha["gc_content_max"] == 100.0
    assert alpha["gc_content_mean"] == 50.0

    assert alpha["gc_content_std"] == pytest.approx(
        70.7106781
    )


def test_dataset_statistics(integrated_data):
    """Verify complete genome and variant statistics."""

    sequences, metadata = integrated_data

    genome_statistics = calculate_dataset_statistics(
        sequences,
        metadata
    )

    variant_statistics = calculate_variant_statistics(
        genome_statistics
    )

    passed, errors = validate_statistics(
        genome_statistics,
        variant_statistics,
        sequences
    )

    assert len(genome_statistics) == 26
    assert len(variant_statistics) == 6

    assert passed
    assert not errors


# ============================================================
# 3.8. DATA EXPORT TESTS
# ============================================================

def test_data_export(
    integrated_data,
    tmp_path,
    monkeypatch
):
    """Verify FASTA and CSV round-trip integrity."""

    sequences, metadata = integrated_data

    monkeypatch.setattr(
        exporter,
        "BASE_DIR",
        tmp_path
    )

    monkeypatch.setattr(
        exporter,
        "PROCESSED_DIR",
        tmp_path / "processed"
    )

    fasta_path = export_combined_sequences(
        sequences
    )

    metadata_path = export_combined_metadata(
        metadata
    )

    results = validate_exported_data(
        sequences,
        metadata,
        fasta_path,
        metadata_path
    )

    assert fasta_path.exists()
    assert metadata_path.exists()

    assert results["sequence_count"] == 26
    assert results["metadata_count"] == 26

    assert results["passed"]

    assert all(
        results["validation_results"].values()
    )


def test_corrupted_export(
    integrated_data,
    tmp_path,
    monkeypatch
):
    """Detect modified genomic sequences after export."""

    sequences, metadata = integrated_data

    monkeypatch.setattr(
        exporter,
        "BASE_DIR",
        tmp_path
    )

    monkeypatch.setattr(
        exporter,
        "PROCESSED_DIR",
        tmp_path / "processed"
    )

    fasta_path = export_combined_sequences(
        sequences
    )

    metadata_path = export_combined_metadata(
        metadata
    )

    fasta_path.write_text(
        ">CORRUPTED_SEQUENCE\nAAAA\n",
        encoding="utf-8"
    )

    results = validate_exported_data(
        sequences,
        metadata,
        fasta_path,
        metadata_path
    )

    assert not results["passed"]

    assert not results["validation_results"][
        "sequence_content"
    ]

    assert results["errors"]


# ============================================================
# 3.9. AUTOMATIC TEST EXECUTION AND REPORTING
# ============================================================

def main():
    """Execute preprocessing tests and automatically save the report."""

    REPORTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    report_path = (
        REPORTS_DIR / "unit_testing_report.txt"
    )

    test_file = Path(__file__).resolve()

    command = [
        sys.executable,
        "-m",
        "pytest",
        str(test_file),
        "-v",
        "--color=no"
    ]

    print("\nPREPROCESSING UNIT TESTING")
    print("=" * 75)

    with report_path.open(
        "w",
        encoding="utf-8"
    ) as report_file:

        report_file.write(
            "PREPROCESSING UNIT TESTING REPORT\n"
        )

        report_file.write("=" * 75 + "\n\n")

        with subprocess.Popen(
            command,
            cwd=PROJECT_ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1
        ) as process:

            for line in process.stdout:

                print(line, end="", flush=True)

                report_file.write(line)
                report_file.flush()

            exit_code = process.wait()

        status = (
            "PASSED"
            if exit_code == 0
            else "FAILED"
        )

        report_file.write("\n" + "=" * 75 + "\n")

        report_file.write(
            f"Pytest exit code: {exit_code}\n"
        )

        report_file.write(
            f"Unit testing status: {status}\n"
        )

    print("\n" + "=" * 75)

    print(
        f"Unit testing status: {status}"
    )

    print(
        f"Report saved: "
        f"{report_path.relative_to(PROJECT_ROOT).as_posix()}"
    )

    return exit_code


if __name__ == "__main__":
    sys.exit(main())
