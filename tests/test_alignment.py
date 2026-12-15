
"""Test genomic alignment algorithms, validation and reporting."""

import os
import sys
import subprocess

from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


import numpy as np
import pandas as pd
import pytest

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.config import TEST_REPORTS_DIR

from src.alignment.loader import validate_alignment_input

from src.alignment.region_extractor import find_reference_columns

from src.alignment.needleman_wunsch import needleman_wunsch

from src.alignment.smith_waterman import smith_waterman

from src.alignment.global_alignment import (
    calculate_alignment_metrics,
    validate_global_alignment
)

from src.alignment.local_alignment import (
    calculate_coverage,
    validate_local_alignment
)

from src.alignment.dot_plot import (
    build_kmer_index,
    generate_dot_plot,
    validate_dot_plot
)

from src.alignment.dot_plot_analysis import (
    calculate_dot_plot_summary
)

from src.alignment.statistics import (
    calculate_variant_statistics,
    calculate_overall_statistics,
    get_variant_name
)

from src.alignment.exporter import export_dataframe

from src.alignment.reporter import (
    capture_report,
    save_report
)


# ============================================================
# TEST CONFIGURATION
# ============================================================

TEST_MATCH_SCORE = 1
TEST_MISMATCH_SCORE = -1
TEST_GAP_SCORE = -2

TEST_SCORING = {
    "match_score": TEST_MATCH_SCORE,
    "mismatch_score": TEST_MISMATCH_SCORE,
    "gap_score": TEST_GAP_SCORE
}


# ============================================================
# TEST DATA
# ============================================================

def create_record(sequence, sequence_id):
    """Create a controlled sequence record."""

    return SeqRecord(
        Seq(sequence),
        id=sequence_id,
        description=""
    )


@pytest.fixture
def sample_alignment_data():
    """Create controlled alignment input data."""

    sequences = [
        create_record("ATGCTAGC", "Reference_TEST.1"),
        create_record("ATGTTAGC", "Alpha_TEST.1"),
        create_record("ATGCTAGT", "Beta_TEST.1")
    ]

    metadata = pd.DataFrame({
        "Sequence_ID": [
            "Reference_TEST.1",
            "Alpha_TEST.1",
            "Beta_TEST.1"
        ],
        "Variant": [
            "reference",
            "alpha",
            "beta"
        ]
    })

    return {
        "sequences": sequences,
        "metadata": metadata
    }


@pytest.fixture
def sample_sequence_statistics():
    """Create controlled alignment statistics."""

    rows = []

    samples = [
        ("Alpha_TEST.1", "alpha", 8, 100.0, 0, 100.0),
        ("Alpha_TEST.2", "alpha", 6, 87.5, 1, 50.0),
        ("Beta_TEST.1", "beta", 4, 75.0, 2, 25.0)
    ]

    for sequence_id, variant, score, identity, mismatches, rate in samples:

        rows.append({
            "Sequence_ID": sequence_id,
            "Variant": variant,
            "Reference_ID": "Reference_TEST.1",
            "Region": "TEST_REGION",
            "Reference_Length": 8,
            "Query_Length": 8,

            "NW_Score": score,
            "NW_Alignment_Length": 8,
            "NW_Matches": 8 - mismatches,
            "NW_Mismatches": mismatches,
            "NW_Insertions": 0,
            "NW_Deletions": 0,
            "NW_Gaps": 0,
            "NW_Ambiguous": 0,
            "NW_Identity": identity,
            "NW_Execution_Time": 0.01,

            "SW_Score": score,
            "SW_Alignment_Length": 8,
            "SW_Matches": 8 - mismatches,
            "SW_Mismatches": mismatches,
            "SW_Insertions": 0,
            "SW_Deletions": 0,
            "SW_Gaps": 0,
            "SW_Ambiguous": 0,
            "SW_Identity": identity,
            "SW_Reference_Coverage": 100.0,
            "SW_Query_Coverage": 100.0,
            "SW_Execution_Time": 0.02,

            "DP_Kmer_Size": 5,
            "DP_Valid_Reference_Kmers": 4,
            "DP_Valid_Query_Kmers": 4,
            "DP_Unique_Shared_Kmers": int(rate / 25),
            "DP_Total_Matches": int(rate / 25),
            "DP_Diagonal_Matches": int(rate / 25),
            "DP_Off_Diagonal_Matches": 0,
            "DP_Comparable_Windows": 4,
            "DP_Diagonal_Rate": rate,
            "DP_Execution_Time": 0.001,

            "Score_Difference": 0
        })

    return pd.DataFrame(rows)


# ============================================================
# ALIGNMENT INPUT VALIDATION TESTS
# ============================================================

def test_valid_alignment_input(sample_alignment_data):
    """Accept consistent sequence and metadata records."""

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert passed
    assert not errors


def test_alignment_input_count_mismatch(sample_alignment_data):
    """Reject inconsistent sequence and metadata counts."""

    sample_alignment_data["metadata"] = (
        sample_alignment_data["metadata"].iloc[:-1]
    )

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_duplicate_sequence_ids(sample_alignment_data):
    """Reject duplicate sequence identifiers."""

    sequences = sample_alignment_data["sequences"]

    sequences[1].id = sequences[0].id

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_duplicate_metadata_ids(sample_alignment_data):
    """Reject duplicate metadata identifiers."""

    metadata = sample_alignment_data["metadata"]

    metadata.loc[1, "Sequence_ID"] = metadata.loc[
        0, "Sequence_ID"
    ]

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_metadata_id_mismatch(sample_alignment_data):
    """Reject unmatched sequence identifiers."""

    sample_alignment_data["metadata"].loc[
        1, "Sequence_ID"
    ] = "UNKNOWN_TEST.1"

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_metadata_order_mismatch(sample_alignment_data):
    """Reject inconsistent sequence and metadata ordering."""

    sample_alignment_data["metadata"] = (
        sample_alignment_data["metadata"]
        .iloc[::-1]
        .reset_index(drop=True)
    )

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_missing_sequence_id_column(sample_alignment_data):
    """Reject metadata without sequence identifiers."""

    sample_alignment_data["metadata"] = (
        sample_alignment_data["metadata"]
        .drop(columns=["Sequence_ID"])
    )

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_empty_sequence(sample_alignment_data):
    """Reject empty genomic sequences."""

    sample_alignment_data["sequences"][1].seq = Seq("")

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


@pytest.mark.parametrize("gap_character", ["-", "."])
def test_preexisting_alignment_gaps(
    sample_alignment_data,
    gap_character
):
    """Reject previously aligned input sequences."""

    sample_alignment_data["sequences"][1].seq = Seq(
        f"ATGC{gap_character}TAGC"
    )

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


def test_insufficient_sequences(sample_alignment_data):
    """Reject datasets containing only one sequence."""

    sample_alignment_data["sequences"] = (
        sample_alignment_data["sequences"][:1]
    )

    sample_alignment_data["metadata"] = (
        sample_alignment_data["metadata"].iloc[:1]
    )

    passed, errors = validate_alignment_input(
        sample_alignment_data
    )

    assert not passed
    assert errors


# ============================================================
# GENOMIC REGION EXTRACTION TESTS
# ============================================================

def test_reference_columns_without_gaps():
    """Map reference positions without alignment gaps."""

    start, end = find_reference_columns(
        "ATGCTAGC",
        2,
        5
    )

    assert start == 1
    assert end == 4


def test_reference_columns_with_gaps():
    """Map reference positions across internal gaps."""

    start, end = find_reference_columns(
        "AT--GCTA",
        2,
        5
    )

    assert start == 1
    assert end == 6


def test_reference_columns_with_leading_gaps():
    """Handle gaps preceding the reference sequence."""

    start, end = find_reference_columns(
        "--ATGC",
        1,
        4
    )

    assert start == 2
    assert end == 5


def test_complete_reference_interval():
    """Extract the complete reference interval."""

    start, end = find_reference_columns(
        "ATGC",
        1,
        4
    )

    assert start == 0
    assert end == 3


def test_single_reference_position():
    """Extract a single reference nucleotide."""

    start, end = find_reference_columns(
        "ATGC",
        3,
        3
    )

    assert start == 2
    assert end == 2


@pytest.mark.parametrize(
    "start,end",
    [
        (0, 3),
        (3, 2),
        (1, 10)
    ]
)
def test_invalid_reference_interval(start, end):
    """Reject invalid genomic coordinate intervals."""

    with pytest.raises(ValueError):

        find_reference_columns(
            "ATGC",
            start,
            end
        )


# ============================================================
# NEEDLEMAN-WUNSCH TESTS
# ============================================================

@pytest.mark.parametrize(
    "sequence_a,sequence_b,expected_score",
    [
        ("ATGC", "ATGC", 4),
        ("ATGC", "ATGT", 2),
        ("ATGCTAGC", "ATGTAGC", 5),
        ("AAAA", "TTTT", -4),
        ("ATGC", "", -8),
        ("", "ATGC", -8),
        ("", "", 0),
        ("atgc", "ATGC", 4)
    ]
)
def test_needleman_wunsch_score(
    sequence_a,
    sequence_b,
    expected_score
):
    """Verify global alignment scores."""

    result = needleman_wunsch(
        sequence_a,
        sequence_b,
        **TEST_SCORING
    )

    assert result["alignment_score"] == expected_score


def test_needleman_wunsch_gap():
    """Verify gap placement in global alignment."""

    result = needleman_wunsch(
        "ATGCTAGC",
        "ATGTAGC",
        **TEST_SCORING
    )

    assert result["aligned_sequence_a"] == "ATGCTAGC"
    assert result["aligned_sequence_b"] == "ATG-TAGC"
    assert result["alignment_length"] == 8


def test_needleman_wunsch_matrix_shape():
    """Verify dynamic programming matrix dimensions."""

    result = needleman_wunsch(
        "ATGCTAGC",
        "ATGTAGC",
        **TEST_SCORING
    )

    assert result["matrix_shape"] == (9, 8)


def test_global_sequence_preservation():
    """Verify preservation of original sequence content."""

    sequence_a = "ATGCTAGC"
    sequence_b = "ATGTAGC"

    result = needleman_wunsch(
        sequence_a,
        sequence_b,
        **TEST_SCORING
    )

    assert (
        result["aligned_sequence_a"].replace("-", "")
        == sequence_a
    )

    assert (
        result["aligned_sequence_b"].replace("-", "")
        == sequence_b
    )


# ============================================================
# SMITH-WATERMAN TESTS
# ============================================================

@pytest.mark.parametrize(
    "sequence_a,sequence_b,expected_score",
    [
        ("ATGC", "ATGC", 4),
        ("TTACGTAA", "GGACGTCC", 4),
        ("AAAA", "TTTT", 0),
        ("ATGC", "", 0),
        ("", "ATGC", 0),
        ("", "", 0),
        ("atgc", "ATGC", 4)
    ]
)
def test_smith_waterman_score(
    sequence_a,
    sequence_b,
    expected_score
):
    """Verify local alignment scores."""

    result = smith_waterman(
        sequence_a,
        sequence_b,
        **TEST_SCORING
    )

    assert result["alignment_score"] == expected_score


def test_local_matching_region():
    """Identify the highest-scoring local region."""

    result = smith_waterman(
        "TTACGTAA",
        "GGACGTCC",
        **TEST_SCORING
    )

    assert result["aligned_sequence_a"] == "ACGT"
    assert result["aligned_sequence_b"] == "ACGT"
    assert result["alignment_length"] == 4


def test_local_alignment_coordinates():
    """Verify zero-based local alignment coordinates."""

    result = smith_waterman(
        "TTACGTAA",
        "GGACGTCC",
        **TEST_SCORING
    )

    assert result["start_a"] == 2
    assert result["end_a"] == 6
    assert result["start_b"] == 2
    assert result["end_b"] == 6


def test_local_alignment_matrix_shape():
    """Verify local alignment matrix dimensions."""

    result = smith_waterman(
        "TTACGTAA",
        "GGACGTCC",
        **TEST_SCORING
    )

    assert result["matrix_shape"] == (9, 9)


def test_local_sequence_preservation():
    """Verify preservation of selected subsequences."""

    sequence_a = "TTACGTAA"
    sequence_b = "GGACGTCC"

    result = smith_waterman(
        sequence_a,
        sequence_b,
        **TEST_SCORING
    )

    assert result["aligned_sequence_a"].replace("-", "") == (
        sequence_a[result["start_a"]:result["end_a"]]
    )

    assert result["aligned_sequence_b"].replace("-", "") == (
        sequence_b[result["start_b"]:result["end_b"]]
    )


def test_zero_score_alignment():
    """Return an empty alignment when no positive score exists."""

    result = smith_waterman(
        "AAAA",
        "TTTT",
        **TEST_SCORING
    )

    assert result["alignment_score"] == 0
    assert result["alignment_length"] == 0
    assert result["aligned_sequence_a"] == ""
    assert result["aligned_sequence_b"] == ""


# ============================================================
# ALIGNMENT METRICS TESTS
# ============================================================

def test_identical_sequence_metrics():
    """Verify metrics for identical sequences."""

    result = calculate_alignment_metrics(
        "ATGC",
        "ATGC"
    )

    assert result["matches"] == 4
    assert result["mismatches"] == 0
    assert result["gaps"] == 0
    assert result["sequence_identity"] == 100.0


def test_mismatch_metrics():
    """Verify mismatch counts and sequence identity."""

    result = calculate_alignment_metrics(
        "ATGC",
        "ATGT"
    )

    assert result["matches"] == 3
    assert result["mismatches"] == 1
    assert result["sequence_identity"] == 75.0


def test_insertion_metrics():
    """Identify insertions relative to the reference."""

    result = calculate_alignment_metrics(
        "AT-GC",
        "ATTGC"
    )

    assert result["insertions"] == 1
    assert result["deletions"] == 0
    assert result["gaps"] == 1
    assert result["sequence_identity"] == 80.0


def test_deletion_metrics():
    """Identify deletions relative to the reference."""

    result = calculate_alignment_metrics(
        "ATTGC",
        "AT-GC"
    )

    assert result["insertions"] == 0
    assert result["deletions"] == 1
    assert result["gaps"] == 1


def test_ambiguous_alignment_metrics():
    """Exclude ambiguous positions from sequence identity."""

    result = calculate_alignment_metrics(
        "ATGC",
        "ATNC"
    )

    assert result["matches"] == 3
    assert result["mismatches"] == 0
    assert result["ambiguous_positions"] == 1
    assert result["comparable_positions"] == 3
    assert result["sequence_identity"] == 100.0


def test_no_comparable_positions():
    """Handle undefined sequence identity."""

    result = calculate_alignment_metrics(
        "NNNN",
        "NNNN"
    )

    assert result["comparable_positions"] == 0
    assert result["sequence_identity"] is None


def test_double_gap_rejection():
    """Reject columns containing gaps in both sequences."""

    with pytest.raises(ValueError):

        calculate_alignment_metrics(
            "AT-GC",
            "AT-GC"
        )


def test_unequal_alignment_lengths():
    """Reject aligned sequences with different lengths."""

    with pytest.raises(ValueError):

        calculate_alignment_metrics(
            "ATGC",
            "ATG"
        )


def test_local_alignment_coverage():
    """Verify local alignment coverage percentages."""

    alignment = smith_waterman(
        "TTACGTAA",
        "GGACGTCC",
        **TEST_SCORING
    )

    result = calculate_coverage(
        alignment,
        8,
        8
    )

    assert result["reference_coverage"] == 50.0
    assert result["query_coverage"] == 50.0


def test_global_alignment_validation():
    """Validate a correct global alignment result."""

    reference = "ATGCTAGC"
    query = "ATGTAGC"

    alignment = needleman_wunsch(reference, query)

    metrics = calculate_alignment_metrics(
        alignment["aligned_sequence_a"],
        alignment["aligned_sequence_b"]
    )

    assert validate_global_alignment(
        reference,
        query,
        alignment,
        metrics
    )


def test_local_alignment_validation():
    """Validate a correct local alignment result."""

    reference = "TTACGTAA"
    query = "GGACGTCC"

    alignment = smith_waterman(reference, query)

    metrics = calculate_alignment_metrics(
        alignment["aligned_sequence_a"],
        alignment["aligned_sequence_b"]
    )

    assert validate_local_alignment(
        reference,
        query,
        alignment,
        metrics
    )


# ============================================================
# DOT PLOT TESTS
# ============================================================

def test_kmer_index():
    """Verify k-mer indexing."""

    result = build_kmer_index("ATGC", 2)

    assert result == {
        "AT": [0],
        "TG": [1],
        "GC": [2]
    }


def test_identical_dot_plot_sequences():
    """Verify exact diagonal matches."""

    result = generate_dot_plot(
        "ATGC",
        "ATGC",
        kmer_size=2
    )

    assert result["total_matches"] == 3
    assert result["diagonal_matches"] == 3
    assert result["off_diagonal_matches"] == 0
    assert result["diagonal_match_percentage"] == 100.0


def test_dot_plot_single_mismatch():
    """Verify the effect of a nucleotide mismatch."""

    result = generate_dot_plot(
        "ATGCTAGC",
        "ATGTTAGC",
        kmer_size=3
    )

    assert result["total_matches"] == 3
    assert result["diagonal_matches"] == 3
    assert result["off_diagonal_matches"] == 0
    assert result["comparable_windows"] == 6
    assert result["diagonal_match_percentage"] == 50.0


def test_no_matching_kmers():
    """Handle sequences without shared k-mers."""

    result = generate_dot_plot(
        "AAAA",
        "TTTT",
        kmer_size=2
    )

    assert result["total_matches"] == 0
    assert result["diagonal_matches"] == 0
    assert result["diagonal_match_percentage"] == 0.0


def test_repeated_kmers():
    """Verify off-diagonal matches from repeated k-mers."""

    result = generate_dot_plot(
        "AAAA",
        "AAAA",
        kmer_size=2
    )

    assert result["total_matches"] == 9
    assert result["diagonal_matches"] == 3
    assert result["off_diagonal_matches"] == 6


def test_ambiguous_kmers():
    """Exclude k-mers containing ambiguous nucleotides."""

    result = build_kmer_index("ATNGC", 2)

    assert result == {
        "AT": [0],
        "GC": [3]
    }


def test_no_comparable_windows():
    """Handle undefined diagonal match percentages."""

    result = generate_dot_plot(
        "NNNN",
        "ATGC",
        kmer_size=2
    )

    assert result["comparable_windows"] == 0
    assert result["diagonal_match_percentage"] is None


@pytest.mark.parametrize("kmer_size", [-1, 0, 5])
def test_invalid_kmer_size(kmer_size):
    """Reject unsupported k-mer sizes."""

    with pytest.raises(ValueError):

        build_kmer_index(
            "ATGC",
            kmer_size
        )


def test_dot_plot_coordinates():
    """Verify exact matching k-mer coordinates."""

    result = generate_dot_plot(
        "ATGCTAGC",
        "ATGTTAGC",
        kmer_size=3
    )

    coordinates = set(zip(
        result["x_coordinates"],
        result["y_coordinates"]
    ))

    assert coordinates == {
        (0, 0),
        (4, 4),
        (5, 5)
    }


def test_dot_plot_validation():
    """Validate correct dot plot coordinates."""

    sequence_a = "ATGCTAGC"
    sequence_b = "ATGTTAGC"

    result = generate_dot_plot(
        sequence_a,
        sequence_b,
        kmer_size=3
    )

    assert validate_dot_plot(
        sequence_a,
        sequence_b,
        result
    )


def test_dot_plot_coordinate_type():
    """Verify the coordinate array representation."""

    result = generate_dot_plot(
        "ATGC",
        "ATGC",
        kmer_size=2
    )

    assert isinstance(result["x_coordinates"], np.ndarray)
    assert isinstance(result["y_coordinates"], np.ndarray)


def test_dot_plot_summary():
    """Verify aggregation of multiple dot plot comparisons."""

    first = generate_dot_plot(
        "ATGC",
        "ATGC",
        kmer_size=2
    )

    second = generate_dot_plot(
        "AAAA",
        "TTTT",
        kmer_size=2
    )

    first["passed"] = True
    second["passed"] = True

    summary = calculate_dot_plot_summary(
        [first, second]
    )

    assert summary["total_comparisons"] == 2
    assert summary["passed_comparisons"] == 2
    assert summary["total_matches"] == 3
    assert summary["total_diagonal_matches"] == 3
    assert summary["total_off_diagonal_matches"] == 0
    assert summary["total_comparable_windows"] == 6
    assert summary["mean_diagonal_rate"] == 50.0


def test_empty_dot_plot_summary():
    """Reject an empty dot plot result collection."""

    with pytest.raises(ValueError):

        calculate_dot_plot_summary([])


# ============================================================
# ALIGNMENT STATISTICS TESTS
# ============================================================

@pytest.mark.parametrize(
    "sequence_id,expected_variant",
    [
        ("Alpha_TEST.1", "alpha"),
        ("Beta_TEST.1", "beta"),
        ("Gamma_TEST.1", "gamma"),
        ("Delta_TEST.1", "delta"),
        ("Omicron_TEST.1", "omicron")
    ]
)
def test_variant_identification(
    sequence_id,
    expected_variant
):
    """Verify variant identification."""

    assert get_variant_name(sequence_id) == expected_variant


def test_variant_statistics(sample_sequence_statistics):
    """Verify variant-level alignment statistics."""

    result = calculate_variant_statistics(
        sample_sequence_statistics
    )

    alpha = result[
        result["Variant"] == "alpha"
    ].iloc[0]

    assert alpha["Genome_Count"] == 2
    assert alpha["NW_Mean_Score"] == 7.0
    assert alpha["NW_Min_Score"] == 6
    assert alpha["NW_Max_Score"] == 8

    assert alpha["NW_Mean_Identity"] == pytest.approx(
        93.75
    )

    assert alpha["NW_Total_Mismatches"] == 1

    assert alpha["SW_Mean_Score"] == 7.0
    assert alpha["SW_Mean_Reference_Coverage"] == 100.0

    assert alpha["DP_Mean_Rate"] == 75.0


def test_single_genome_variant_statistics(
    sample_sequence_statistics
):
    """Handle a variant containing only one genome."""

    result = calculate_variant_statistics(
        sample_sequence_statistics
    )

    beta = result[
        result["Variant"] == "beta"
    ].iloc[0]

    assert beta["Genome_Count"] == 1
    assert beta["NW_Mean_Score"] == 4.0
    assert beta["NW_Mean_Identity"] == 75.0
    assert pd.isna(beta["NW_Std_Score"])


def test_overall_alignment_statistics(
    sample_sequence_statistics
):
    """Verify dataset-level alignment statistics."""

    result = calculate_overall_statistics(
        sample_sequence_statistics
    )

    assert result["total_comparisons"] == 3
    assert result["variant_count"] == 2

    assert result["mean_nw_score"] == pytest.approx(
        6.0
    )

    assert result["mean_sw_score"] == pytest.approx(
        6.0
    )

    assert result["mean_nw_identity"] == pytest.approx(
        87.5
    )

    assert result["mean_dot_plot_rate"] == pytest.approx(
        175 / 3
    )

    assert result["total_nw_mismatches"] == 3
    assert result["total_sw_mismatches"] == 3

    assert result["equal_score_count"] == 3
    assert result["higher_local_score_count"] == 0


def test_alignment_statistics_execution_times(
    sample_sequence_statistics
):
    """Verify accumulated algorithm execution times."""

    result = calculate_overall_statistics(
        sample_sequence_statistics
    )

    assert result["total_nw_time"] == pytest.approx(
        0.03
    )

    assert result["total_sw_time"] == pytest.approx(
        0.06
    )

    assert result["total_dot_plot_time"] == pytest.approx(
        0.003
    )


# ============================================================
# ALIGNMENT EXPORT TESTS
# ============================================================

def test_alignment_csv_export(
    sample_sequence_statistics,
    tmp_path
):
    """Verify CSV export and round-trip integrity."""

    output_path = (
        tmp_path / "alignment_statistics.csv"
    )

    result = export_dataframe(
        sample_sequence_statistics,
        output_path
    )

    assert result["passed"]
    assert output_path.exists()

    assert result["record_count"] == len(
        sample_sequence_statistics
    )

    assert result["size_bytes"] > 0

    exported = pd.read_csv(
        output_path,
        encoding="utf-8-sig"
    )

    pd.testing.assert_frame_equal(
        sample_sequence_statistics.reset_index(drop=True),
        exported,
        check_dtype=False
    )


def test_alignment_export_directory_creation(tmp_path):
    """Create missing output directories automatically."""

    output_path = (
        tmp_path / "tables" / "test_alignment.csv"
    )

    dataframe = pd.DataFrame({
        "Sequence_ID": ["Alpha_TEST.1"],
        "Score": [8]
    })

    result = export_dataframe(
        dataframe,
        output_path
    )

    assert result["passed"]
    assert output_path.is_file()


# ============================================================
# ALIGNMENT REPORTING TESTS
# ============================================================

def test_capture_alignment_report():
    """Capture printed report content."""

    def sample_report():

        print("ALIGNMENT REPORT")
        print("Status: PASSED")

    result = capture_report(sample_report)

    assert "ALIGNMENT REPORT" in result
    assert "Status: PASSED" in result
    assert result.endswith("\n")


def test_empty_report_capture():
    """Reject empty report content."""

    def empty_report():
        pass

    with pytest.raises(ValueError):

        capture_report(empty_report)


def test_save_alignment_report(tmp_path):
    """Verify report creation and content integrity."""

    output_path = (
        tmp_path / "reports" / "alignment_test.txt"
    )

    report_text = (
        "ALIGNMENT REPORT\n"
        "Status: PASSED\n"
    )

    result = save_report(
        report_text,
        output_path
    )

    assert result["passed"]
    assert result["line_count"] == 2
    assert result["size_bytes"] > 0

    assert output_path.read_text(
        encoding="utf-8"
    ) == report_text


def test_empty_report_rejection(tmp_path):
    """Reject an empty report."""

    output_path = (
        tmp_path / "empty_report.txt"
    )

    with pytest.raises(ValueError):

        save_report(
            "",
            output_path
        )


# ============================================================
# DATASET SCALABILITY TESTS
# ============================================================

@pytest.mark.parametrize(
    "query_count",
    [1, 5, 10, 25, 50]
)
def test_dynamic_alignment_input_size(query_count):
    """Accept different genomic dataset sizes."""

    sequences = [
        create_record(
            "ATGCTAGC",
            "Reference_TEST.1"
        )
    ]

    for index in range(query_count):

        sequences.append(
            create_record(
                "ATGCTAGC",
                f"Alpha_TEST_{index}.1"
            )
        )

    metadata = pd.DataFrame({
        "Sequence_ID": [
            record.id
            for record in sequences
        ]
    })

    data = {
        "sequences": sequences,
        "metadata": metadata
    }

    passed, errors = validate_alignment_input(data)

    assert passed
    assert not errors
    assert len(sequences) == query_count + 1


def test_unequal_variant_sizes(
    sample_sequence_statistics
):
    """Handle variants with unequal sample sizes."""

    result = calculate_variant_statistics(
        sample_sequence_statistics
    )

    counts = dict(zip(
        result["Variant"],
        result["Genome_Count"]
    ))

    assert counts == {
        "alpha": 2,
        "beta": 1
    }

    assert result["Genome_Count"].sum() == 3


def test_additional_variant_statistics(
    sample_sequence_statistics
):
    """Aggregate statistics for an additional variant."""

    extended = sample_sequence_statistics.copy()

    new_row = extended.iloc[0].copy()

    new_row["Sequence_ID"] = "Omicron_BA2_TEST.1"
    new_row["Variant"] = "omicron_ba2"

    extended = pd.concat(
        [
            extended,
            pd.DataFrame([new_row])
        ],
        ignore_index=True
    )

    result = calculate_variant_statistics(extended)

    assert len(result) == 3
    assert result["Genome_Count"].sum() == 4

    assert "omicron_ba2" in result["Variant"].values


# ============================================================
# AUTOMATIC TEST EXECUTION AND REPORTING
# ============================================================

def main():
    """Execute alignment tests and automatically save the report."""

    TEST_REPORTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    report_path = (
        TEST_REPORTS_DIR / "alignment_unit_testing_report.txt"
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

    environment = os.environ.copy()

    environment["PYTHONIOENCODING"] = "utf-8"
    environment["PYTHONUNBUFFERED"] = "1"

    print("\nALIGNMENT UNIT TESTING")
    print("=" * 75)

    with report_path.open(
        "w",
        encoding="utf-8"
    ) as report_file:

        report_file.write(
            "ALIGNMENT UNIT TESTING REPORT\n"
        )

        report_file.write(
            "=" * 75 + "\n\n"
        )

        with subprocess.Popen(
            command,
            cwd=PROJECT_ROOT,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1
        ) as process:

            for line in process.stdout:

                print(
                    line,
                    end="",
                    flush=True
                )

                report_file.write(line)
                report_file.flush()

            exit_code = process.wait()

        status = (
            "PASSED"
            if exit_code == 0
            else "FAILED"
        )

        report_file.write(
            "\n" + "=" * 75 + "\n"
        )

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
