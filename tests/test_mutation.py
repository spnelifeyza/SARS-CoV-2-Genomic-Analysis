
"""Unit, integration and regression tests for mutation analysis."""

import hashlib
import json
import sys

from pathlib import Path
from statistics import stdev
from unittest.mock import Mock

import pandas as pd
import pytest

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from PIL import Image

from contextlib import redirect_stdout, redirect_stderr
from datetime import datetime

from src.config import (
    BASE_DIR,
    VARIANTS,
    REFERENCE_SEQUENCE_ID,
    REFERENCE_GENOME_LENGTH,
    GENOMIC_REGIONS,
    GENOMIC_SUBREGIONS,
    MUTATION_TYPES,
    MUTATION_INPUT_FASTA,
    MUTATION_INPUT_METADATA,
    REFERENCE_GENBANK_PATH,
    MUTATION_TABLES_DIR,
    MUTATION_STATISTICS_DIR,
    MUTATION_COMPARISON_DIR,
    MUTATION_SUMMARY_FILE,
    MUTATION_EXPORT_MANIFEST,
    MUTATION_FIGURE_MANIFEST,
    MUTATION_REPORT_MANIFEST,
    MUTATION_PIPELINE_SUMMARY,
    MUTATION_PIPELINE_LOG,
    MUTATION_TEST_REPORT,
    CHARACTERISTIC_FREQUENCY_THRESHOLD
)

from src.mutation.loader import load_mutation_data

from src.mutation.validator import validate_mutation_input

from src.mutation.coordinate_mapper import build_coordinate_map

from src.mutation.mutation_detector import (
    classify_alignment_column,
    detect_sequence_mutations,
    detect_all_mutations
)

from src.mutation.region_annotator import (
    intervals_overlap,
    find_overlapping_regions,
    annotate_mutation,
    annotate_all_mutations
)

from src.mutation.amino_acid_analyzer import (
    load_reference_annotation,
    build_cds_models,
    classify_codon_effect,
    analyze_amino_acid_mutations
)

from src.mutation.frequency_analyzer import (
    build_genome_groups,
    build_sequence_lookup,
    calculate_frequency,
    create_frequency_record,
    build_amino_acid_index,
    analyze_mutation_frequencies
)

from src.mutation.variant_comparator import (
    calculate_jaccard_similarity,
    classify_mutation_profile,
    identify_characteristic_variant,
    compare_variants
)

from src.mutation.statistics import (
    safe_divide,
    calculate_percentage,
    calculate_descriptive_statistics,
    classify_substitution,
    calculate_mutation_statistics,
    validate_statistics
)

from src.mutation.exporter import (
    calculate_file_hash,
    build_coordinate_records,
    validate_exported_files
)

from src.mutation.visualizer import (
    build_jaccard_matrix
)

from src.mutation.reporter import (
    format_value,
    format_dictionary,
    format_table,
    assemble_report,
    atomic_write_text,
    validate_report,
    validate_manifest_files,
    load_reporting_data,
    validate_reporting_data,
    build_main_analysis_report
)

from src.mutation.pipeline import (
    execute_stage,
    run_validator,
    collect_input_fingerprints,
    collect_output_fingerprints
)


# ============================================================
# TEST CONSTANTS
# ============================================================

COMPARISON_SCOPES = (
    "nucleotide",
    "amino_acid",
    "spike_nucleotide",
    "rbd_nucleotide",
    "spike_amino_acid"
)


# ============================================================
# TEST UTILITIES
# ============================================================

def create_sequence(sequence, sequence_id):
    """Create a synthetic sequence record."""

    return SeqRecord(
        Seq(sequence),
        id=sequence_id,
        description=""
    )


def create_mutation(
    mutation_type,
    start,
    end,
    reference_allele,
    alternate_allele
):
    """Create a synthetic mutation record."""

    length = (
        len(alternate_allele)
        if mutation_type == "insertion"
        else len(reference_allele)
    )

    return {
        "Sequence_ID": "Alpha_TEST.1",
        "Variant": "alpha",
        "Accession": "TEST.1",
        "Mutation_ID": (
            f"{mutation_type}_{start}_{end}"
        ),
        "Mutation_Type": mutation_type,
        "Alignment_Start": start,
        "Alignment_End": end,
        "Reference_Start": start,
        "Reference_End": end,
        "Reference_Allele": reference_allele,
        "Alternate_Allele": alternate_allele,
        "Mutation_Length": length
    }


def read_json(path):
    """Read a JSON test input."""

    with open(path, "r", encoding="utf-8") as file:

        return json.load(file)


def read_csv(path):
    """Read an exported CSV table."""

    return pd.read_csv(
        path,
        encoding="utf-8-sig"
    )


def detect_synthetic_mutations(reference, query):
    """Run mutation detection on synthetic aligned sequences."""

    reference_record = create_sequence(
        reference,
        REFERENCE_SEQUENCE_ID
    )

    query_record = create_sequence(
        query,
        "Alpha_TEST.1"
    )

    coordinate_map = build_coordinate_map(reference)

    return detect_sequence_mutations(
        reference_record,
        query_record,
        coordinate_map
    )


def create_group_records(carrier_counts):
    """Create synthetic variant frequency records."""

    records = {}

    for variant, count in zip(
        VARIANTS,
        carrier_counts
    ):

        records[variant] = create_frequency_record(
            variant,
            {f"{variant}_{i}" for i in range(5)},
            {f"{variant}_{i}" for i in range(count)},
            set()
        )

    total_genomes = {
        f"{variant}_{i}"
        for variant in VARIANTS
        for i in range(5)
    }

    carriers = {
        f"{variant}_{i}"
        for variant, count in zip(
            VARIANTS,
            carrier_counts
        )
        for i in range(count)
    }

    records["all"] = create_frequency_record(
        "all",
        total_genomes,
        carriers,
        set()
    )

    return records


# ============================================================
# SHARED FIXTURES
# ============================================================

@pytest.fixture(scope="session")
def mutation_data():
    """Load the real mutation analysis dataset once."""

    return load_mutation_data()


@pytest.fixture(scope="session")
def coordinate_map(mutation_data):
    """Build the real reference coordinate map."""

    return build_coordinate_map(
        str(mutation_data["reference"].seq)
    )


@pytest.fixture(scope="session")
def mutation_results(
    mutation_data,
    coordinate_map
):
    """Detect real nucleotide mutation events."""

    return detect_all_mutations(
        mutation_data,
        coordinate_map
    )


@pytest.fixture(scope="session")
def annotation_results(mutation_results):
    """Annotate detected mutation events."""

    return annotate_all_mutations(
        mutation_results
    )


@pytest.fixture(scope="session")
def genbank_record(mutation_data):
    """Load the validated reference annotation."""

    return load_reference_annotation(
        mutation_data["reference"]
    )


@pytest.fixture(scope="session")
def cds_models(genbank_record):
    """Build reference CDS models."""

    return build_cds_models(genbank_record)


@pytest.fixture(scope="session")
def amino_acid_results(
    mutation_data,
    annotation_results,
    coordinate_map,
    cds_models
):
    """Calculate amino acid mutation effects."""

    return analyze_amino_acid_mutations(
        mutation_data,
        annotation_results,
        coordinate_map,
        cds_models
    )


@pytest.fixture(scope="session")
def frequency_results(
    mutation_data,
    annotation_results,
    amino_acid_results,
    coordinate_map,
    cds_models
):
    """Calculate nucleotide and amino acid frequencies."""

    return analyze_mutation_frequencies(
        mutation_data,
        annotation_results,
        amino_acid_results,
        coordinate_map,
        cds_models
    )


@pytest.fixture(scope="session")
def comparison_results(frequency_results):
    """Compare mutation profiles across variants."""

    return compare_variants(frequency_results)


@pytest.fixture(scope="session")
def statistics_results(
    mutation_data,
    coordinate_map,
    annotation_results,
    amino_acid_results,
    frequency_results,
    comparison_results
):
    """Calculate mutation analysis statistics."""

    return calculate_mutation_statistics(
        mutation_data,
        coordinate_map,
        annotation_results,
        amino_acid_results,
        frequency_results,
        comparison_results
    )


@pytest.fixture(scope="session")
def export_manifest():
    """Load the existing export manifest."""

    return read_json(MUTATION_EXPORT_MANIFEST)


@pytest.fixture(scope="session")
def figure_manifest():
    """Load the existing figure manifest."""

    return read_json(MUTATION_FIGURE_MANIFEST)


@pytest.fixture(scope="session")
def report_manifest():
    """Load the existing report manifest."""

    return read_json(MUTATION_REPORT_MANIFEST)


@pytest.fixture(scope="session")
def pipeline_summary():
    """Load the existing pipeline execution summary."""

    return read_json(MUTATION_PIPELINE_SUMMARY)


# ============================================================
# 01. LOADER TESTS
# ============================================================

class TestMutationLoader:

    def test_input_fasta_exists(self):

        assert MUTATION_INPUT_FASTA.is_file()

    def test_input_metadata_exists(self):

        assert MUTATION_INPUT_METADATA.is_file()

    def test_reference_genbank_exists(self):

        assert REFERENCE_GENBANK_PATH.is_file()

    def test_loader_required_keys(self, mutation_data):

        expected_keys = {
            "sequences",
            "reference",
            "query_sequences",
            "metadata",
            "fasta_path",
            "metadata_path"
        }

        assert expected_keys.issubset(mutation_data)

    def test_reference_identifier(self, mutation_data):

        assert (
            mutation_data["reference"].id
            == REFERENCE_SEQUENCE_ID
        )

    def test_reference_excluded_from_queries(
        self,
        mutation_data
    ):

        query_ids = {
            record.id
            for record in mutation_data["query_sequences"]
        }

        assert REFERENCE_SEQUENCE_ID not in query_ids

    def test_sequence_count_consistency(
        self,
        mutation_data
    ):

        assert len(mutation_data["sequences"]) == (
            len(mutation_data["query_sequences"]) + 1
        )

    def test_metadata_count_consistency(
        self,
        mutation_data
    ):

        assert len(mutation_data["metadata"]) == (
            len(mutation_data["sequences"])
        )

    def test_uppercase_sequence_normalization(
        self,
        mutation_data
    ):

        for record in mutation_data["sequences"]:

            sequence = str(record.seq)

            assert sequence == sequence.upper()

    def test_missing_fasta_rejected(
        self,
        monkeypatch,
        tmp_path
    ):

        monkeypatch.setattr(
            "src.mutation.loader.MUTATION_INPUT_FASTA",
            tmp_path / "missing.fasta"
        )

        with pytest.raises(OSError):

            load_mutation_data()

    def test_missing_metadata_rejected(
        self,
        monkeypatch,
        tmp_path
    ):

        monkeypatch.setattr(
            "src.mutation.loader.MUTATION_INPUT_METADATA",
            tmp_path / "missing.csv"
        )

        with pytest.raises(OSError):

            load_mutation_data()


# ============================================================
# 02. VALIDATOR TESTS
# ============================================================

class TestMutationValidator:

    def test_real_dataset_validation(self, mutation_data):

        passed, errors = validate_mutation_input(
            mutation_data
        )

        assert passed, errors

    def test_unique_sequence_identifiers(
        self,
        mutation_data
    ):

        identifiers = [
            record.id
            for record in mutation_data["sequences"]
        ]

        assert len(identifiers) == len(set(identifiers))

    def test_equal_alignment_lengths(
        self,
        mutation_data
    ):

        lengths = {
            len(record.seq)
            for record in mutation_data["sequences"]
        }

        assert len(lengths) == 1

    def test_reference_genome_length(
        self,
        mutation_data
    ):

        reference = str(
            mutation_data["reference"].seq
        ).replace("-", "")

        assert len(reference) == REFERENCE_GENOME_LENGTH

    def test_duplicate_sequence_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        invalid_data["sequences"] = (
            list(mutation_data["sequences"])
            + [mutation_data["sequences"][0]]
        )

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors

    def test_invalid_character_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        sequences = list(
            mutation_data["sequences"]
        )

        original = sequences[1]

        sequences[1] = create_sequence(
            "Z" + str(original.seq)[1:],
            original.id
        )

        invalid_data["sequences"] = sequences

        invalid_data["query_sequences"] = [
            record
            for record in sequences
            if record.id != REFERENCE_SEQUENCE_ID
        ]

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors

    def test_unequal_sequence_length_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        sequences = list(
            mutation_data["sequences"]
        )

        original = sequences[1]

        sequences[1] = create_sequence(
            str(original.seq)[:-1],
            original.id
        )

        invalid_data["sequences"] = sequences

        invalid_data["query_sequences"] = [
            record
            for record in sequences
            if record.id != REFERENCE_SEQUENCE_ID
        ]

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors

    def test_missing_metadata_column_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        invalid_data["metadata"] = (
            mutation_data["metadata"].drop(
                columns=["Sequence_ID"]
            )
        )

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors

    def test_missing_metadata_record_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        invalid_data["metadata"] = (
            mutation_data["metadata"].iloc[:-1].copy()
        )

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors

    def test_duplicate_metadata_rejected(
        self,
        mutation_data
    ):

        invalid_data = mutation_data.copy()

        invalid_data["metadata"] = pd.concat(
            [
                mutation_data["metadata"],
                mutation_data["metadata"].iloc[[0]]
            ],
            ignore_index=True
        )

        passed, errors = validate_mutation_input(
            invalid_data
        )

        assert not passed
        assert errors


# ============================================================
# 03. COORDINATE MAPPING TESTS
# ============================================================

class TestCoordinateMapper:

    def test_mapping_without_gaps(self):

        result = build_coordinate_map("ACGT")

        assert result["alignment_to_reference"] == {
            1: 1,
            2: 2,
            3: 3,
            4: 4
        }

    def test_mapping_with_internal_gap(self):

        result = build_coordinate_map("A-CG")

        assert result["alignment_to_reference"] == {
            1: 1,
            2: None,
            3: 2,
            4: 3
        }

    def test_reverse_coordinate_mapping(self):

        result = build_coordinate_map("A-CG")

        assert result["reference_to_alignment"] == {
            1: 1,
            2: 3,
            3: 4
        }

    def test_internal_insertion_anchor(self):

        result = build_coordinate_map("A--CG")

        assert result["insertion_anchors"] == {
            2: 1,
            3: 1
        }

    def test_leading_gap_anchor(self):

        result = build_coordinate_map("--ACG")

        assert result["insertion_anchors"][1] == 0
        assert result["insertion_anchors"][2] == 0

    def test_trailing_gap_anchor(self):

        result = build_coordinate_map("ACG--")

        assert result["insertion_anchors"][4] == 3
        assert result["insertion_anchors"][5] == 3

    def test_alignment_length(self):

        result = build_coordinate_map("A--CG")

        assert result["alignment_length"] == 5

    def test_reference_length(self):

        result = build_coordinate_map("A--CG")

        assert result["reference_length"] == 3

    def test_gap_count(self):

        result = build_coordinate_map("A--CG")

        assert result["gap_count"] == 2

    @pytest.mark.parametrize(
        "sequence",
        ["", "-", "---"]
    )
    def test_invalid_reference_rejected(self, sequence):

        with pytest.raises(ValueError):

            build_coordinate_map(sequence)

    def test_real_mapping_bijection(
        self,
        coordinate_map
    ):

        for reference, alignment in (
            coordinate_map[
                "reference_to_alignment"
            ].items()
        ):

            assert (
                coordinate_map[
                    "alignment_to_reference"
                ][alignment]
                == reference
            )

    def test_real_reference_length(
        self,
        coordinate_map
    ):

        assert (
            coordinate_map["reference_length"]
            == REFERENCE_GENOME_LENGTH
        )

    def test_real_alignment_length_consistency(
        self,
        coordinate_map
    ):

        assert coordinate_map["alignment_length"] == (
            coordinate_map["reference_length"]
            + coordinate_map["gap_count"]
        )


# ============================================================
# 04. MUTATION DETECTION TESTS
# ============================================================

class TestMutationDetector:

    @pytest.mark.parametrize(
        "reference,query,expected",
        [
            ("A", "A", "match"),
            ("C", "C", "match"),
            ("A", "G", "substitution"),
            ("C", "T", "substitution"),
            ("-", "A", "insertion"),
            ("G", "-", "deletion"),
            ("-", "-", "shared_gap"),
            ("A", "N", "ambiguous"),
            ("N", "A", "ambiguous"),
            ("R", "A", "ambiguous"),
            ("A", "Y", "ambiguous")
        ]
    )
    def test_column_classification(
        self,
        reference,
        query,
        expected
    ):

        assert classify_alignment_column(
            reference,
            query
        ) == expected

    def test_identical_sequences(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "ACGT"
        )

        assert len(result["mutations"]) == 0
        assert result["column_counts"]["match"] == 4

    def test_single_substitution(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "ATGT"
        )

        assert len(result["mutations"]) == 1

        mutation = result["mutations"][0]

        assert mutation["Mutation_Type"] == "substitution"
        assert mutation["Reference_Start"] == 2
        assert mutation["Reference_Allele"] == "C"
        assert mutation["Alternate_Allele"] == "T"
        assert mutation["Mutation_ID"] == "C2T"

    def test_multiple_substitutions(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "ATAT"
        )

        assert len(result["mutations"]) == 2

        assert all(
            mutation["Mutation_Type"] == "substitution"
            for mutation in result["mutations"]
        )

    def test_single_insertion(self):

        result = detect_synthetic_mutations(
            "A-CG",
            "ATCG"
        )

        mutation = result["mutations"][0]

        assert mutation["Mutation_Type"] == "insertion"
        assert mutation["Reference_Start"] == 1
        assert mutation["Alternate_Allele"] == "T"
        assert mutation["Mutation_Length"] == 1

    def test_grouped_insertion(self):

        result = detect_synthetic_mutations(
            "A---CG",
            "ATGACG"
        )

        assert len(result["mutations"]) == 1

        mutation = result["mutations"][0]

        assert mutation["Mutation_Type"] == "insertion"
        assert mutation["Alternate_Allele"] == "TGA"
        assert mutation["Mutation_Length"] == 3

    def test_single_deletion(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "A-GT"
        )

        mutation = result["mutations"][0]

        assert mutation["Mutation_Type"] == "deletion"
        assert mutation["Reference_Start"] == 2
        assert mutation["Reference_Allele"] == "C"

    def test_grouped_deletion(self):

        result = detect_synthetic_mutations(
            "ACGTA",
            "A---A"
        )

        assert len(result["mutations"]) == 1

        mutation = result["mutations"][0]

        assert mutation["Mutation_Type"] == "deletion"
        assert mutation["Reference_Start"] == 2
        assert mutation["Reference_End"] == 4
        assert mutation["Mutation_Length"] == 3
        assert mutation["Reference_Allele"] == "CGT"

    def test_separated_deletions(self):

        result = detect_synthetic_mutations(
            "ACGTAC",
            "A-G-AC"
        )

        assert len(result["mutations"]) == 2

    def test_shared_gap_excluded(self):

        result = detect_synthetic_mutations(
            "A-CG",
            "A-CG"
        )

        assert len(result["mutations"]) == 0

        assert (
            result["column_counts"]["shared_gap"]
            == 1
        )

    def test_ambiguous_nucleotide_excluded(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "ANGT"
        )

        assert len(result["mutations"]) == 0

        assert (
            result["column_counts"]["ambiguous"]
            == 1
        )

    def test_leading_terminal_gap_excluded(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "--GT"
        )

        assert len(result["mutations"]) == 0

        assert (
            result["column_counts"]["terminal_gap"]
            == 2
        )

    def test_trailing_terminal_gap_excluded(self):

        result = detect_synthetic_mutations(
            "ACGT",
            "AC--"
        )

        assert len(result["mutations"]) == 0

        assert (
            result["column_counts"]["terminal_gap"]
            == 2
        )

    def test_internal_gap_is_deletion(self):

        result = detect_synthetic_mutations(
            "ACGTA",
            "A-GTA"
        )

        assert len(result["mutations"]) == 1

        assert (
            result["mutations"][0]["Mutation_Type"]
            == "deletion"
        )

    def test_reference_coordinates_after_gap(self):

        result = detect_synthetic_mutations(
            "A-CG",
            "A-TG"
        )

        mutation = result["mutations"][0]

        assert mutation["Alignment_Start"] == 3
        assert mutation["Reference_Start"] == 2
        assert mutation["Mutation_ID"] == "C2T"

    def test_column_count_consistency(self):

        reference = "AC-GTAC"
        query = "ATAG-AC"

        result = detect_synthetic_mutations(
            reference,
            query
        )

        assert sum(
            result["column_counts"].values()
        ) == len(reference)

    def test_real_mutation_types(
        self,
        mutation_results
    ):

        assert all(
            mutation["Mutation_Type"] in MUTATION_TYPES
            for mutation in mutation_results["mutations"]
        )

    def test_real_reference_exclusion(
        self,
        mutation_results
    ):

        assert all(
            mutation["Sequence_ID"]
            != REFERENCE_SEQUENCE_ID
            for mutation in mutation_results["mutations"]
        )


# ============================================================
# 05. REGION ANNOTATION TESTS
# ============================================================

class TestRegionAnnotator:

    @pytest.mark.parametrize(
        "first_start,first_end,second_start,second_end,expected",
        [
            (1, 5, 3, 8, True),
            (1, 5, 5, 8, True),
            (1, 5, 6, 8, False),
            (3, 5, 1, 10, True),
            (1, 10, 3, 5, True),
            (5, 5, 5, 5, True)
        ]
    )
    def test_interval_overlap(
        self,
        first_start,
        first_end,
        second_start,
        second_end,
        expected
    ):

        assert intervals_overlap(
            first_start,
            first_end,
            second_start,
            second_end
        ) == expected

    def test_spike_region_mapping(self):

        regions = find_overlapping_regions(
            23063,
            23063,
            GENOMIC_REGIONS
        )

        assert "S" in regions

    def test_rbd_region_mapping(self):

        regions = find_overlapping_regions(
            23063,
            23063,
            GENOMIC_SUBREGIONS
        )

        assert "Spike_RBD" in regions

    def test_five_prime_utr_mapping(self):

        mutation = create_mutation(
            "substitution",
            241,
            241,
            "C",
            "T"
        )

        result = annotate_mutation(mutation)

        assert "5_UTR" in result["Genomic_Regions"]

        assert result["Region_Type"] == "non_coding"

    def test_coding_mutation_annotation(self):

        mutation = create_mutation(
            "substitution",
            23063,
            23063,
            "A",
            "T"
        )

        result = annotate_mutation(mutation)

        assert "S" in result["Genomic_Regions"]

        assert (
            "Spike_RBD"
            in result["Genomic_Subregions"]
        )

        assert result["Region_Type"] == "coding"

    def test_overlapping_gene_annotation(self):

        mutation = create_mutation(
            "substitution",
            27757,
            27757,
            "A",
            "G"
        )

        result = annotate_mutation(mutation)

        assert "ORF7a" in result["Genomic_Regions"]
        assert "ORF7b" in result["Genomic_Regions"]

        assert result["Region_Count"] >= 2

    def test_intergenic_annotation(self):

        mutation = create_mutation(
            "substitution",
            21559,
            21559,
            "A",
            "G"
        )

        result = annotate_mutation(mutation)

        assert result["Genomic_Regions"] == "Intergenic"

    def test_invalid_reference_position(self):

        mutation = create_mutation(
            "substitution",
            0,
            0,
            "A",
            "G"
        )

        with pytest.raises(ValueError):

            annotate_mutation(mutation)

    def test_annotation_preserves_event_count(
        self,
        mutation_results,
        annotation_results
    ):

        assert len(annotation_results["mutations"]) == (
            len(mutation_results["mutations"])
        )

    def test_all_mutations_have_region(
        self,
        annotation_results
    ):

        assert all(
            mutation["Genomic_Regions"]
            for mutation in annotation_results["mutations"]
        )


# ============================================================
# 06. AMINO ACID ANALYSIS TESTS
# ============================================================

class TestAminoAcidAnalyzer:

    def test_genbank_accession(self, genbank_record):

        assert genbank_record.id == "NC_045512.2"

    def test_genbank_sequence_length(
        self,
        genbank_record
    ):

        assert len(genbank_record.seq) == (
            REFERENCE_GENOME_LENGTH
        )

    def test_reference_sequence_consistency(
        self,
        genbank_record,
        mutation_data
    ):

        reference = str(
            mutation_data["reference"].seq
        ).replace("-", "")

        assert str(genbank_record.seq).upper() == reference

    def test_cds_models_available(self, cds_models):

        assert len(cds_models) > 0

    def test_unique_protein_identifiers(
        self,
        cds_models
    ):

        protein_ids = [
            model["protein_id"]
            for model in cds_models
        ]

        assert len(protein_ids) == len(set(protein_ids))

    def test_cds_sequence_divisible_by_three(
        self,
        cds_models
    ):

        for model in cds_models:

            assert len(model["sequence"]) % 3 == 0

    def test_cds_coordinate_consistency(
        self,
        cds_models
    ):

        for model in cds_models:

            assert len(model["positions"]) == (
                len(model["sequence"])
            )

    def test_spike_cds_available(self, cds_models):

        assert any(
            model["gene"] == "S"
            for model in cds_models
        )

    def test_spike_protein_length(self, cds_models):

        spike = next(
            model
            for model in cds_models
            if model["gene"] == "S"
        )

        assert len(
            str(spike["translation"]).rstrip("*")
        ) == 1273

    def test_orf1ab_overlapping_cds_models(
        self,
        cds_models
    ):

        models = [
            model
            for model in cds_models
            if model["gene"] == "ORF1ab"
        ]

        assert len(models) >= 2

    @pytest.mark.parametrize(
        "reference,query,expected",
        [
            ("GCT", "GCC", "synonymous"),
            ("AAT", "TAT", "missense"),
            ("GAA", "GAC", "missense"),
            ("TGG", "TGA", "stop_gain"),
            ("TAA", "CAA", "stop_loss"),
            ("AAT", "NAT", "ambiguous")
        ]
    )
    def test_codon_effect_classification(
        self,
        reference,
        query,
        expected
    ):

        result = classify_codon_effect(
            reference,
            query,
            10,
            1
        )

        if isinstance(result, str):

            assert result == expected

        elif isinstance(result, dict):

            assert expected in result.values()

        else:

            assert expected in result

    def test_start_loss_classification(self):

        result = classify_codon_effect(
            "ATG",
            "ACG",
            1,
            1
        )

        if isinstance(result, str):

            assert result == "start_loss"

        elif isinstance(result, dict):

            assert "start_loss" in result.values()

        else:

            assert "start_loss" in result

    def test_known_spike_d614g(
        self,
        amino_acid_results
    ):

        assert any(
            effect["Gene"] == "S"
            and effect["Amino_Acid_Change"] == "D614G"
            for effect in amino_acid_results["effects"]
        )

    def test_known_spike_n501y(
        self,
        amino_acid_results
    ):

        assert any(
            effect["Gene"] == "S"
            and effect["Amino_Acid_Change"] == "N501Y"
            for effect in amino_acid_results["effects"]
        )

    def test_effect_count_consistency(
        self,
        amino_acid_results
    ):

        assert sum(
            amino_acid_results["effect_counts"].values()
        ) == len(amino_acid_results["effects"])

    def test_effect_record_count(
        self,
        amino_acid_results
    ):

        assert amino_acid_results[
            "total_effect_records"
        ] == len(amino_acid_results["effects"])

    def test_input_mutation_count(
        self,
        amino_acid_results,
        annotation_results
    ):

        assert amino_acid_results[
            "total_input_mutations"
        ] == len(annotation_results["mutations"])


# ============================================================
# 07. FREQUENCY ANALYSIS TESTS
# ============================================================

class TestFrequencyAnalyzer:

    @pytest.mark.parametrize(
        "count,denominator,expected",
        [
            (0, 5, 0.0),
            (1, 5, 20.0),
            (2, 5, 40.0),
            (4, 5, 80.0),
            (5, 5, 100.0),
            (1, 3, 33.3333)
        ]
    )
    def test_frequency_calculation(
        self,
        count,
        denominator,
        expected
    ):

        assert calculate_frequency(
            count,
            denominator
        ) == pytest.approx(expected)

    def test_zero_denominator(self):

        assert calculate_frequency(0, 0) is None

    def test_frequency_record_counts(self):

        record = create_frequency_record(
            "alpha",
            {"g1", "g2", "g3", "g4", "g5"},
            {"g1", "g2"},
            {"g5"}
        )

        assert record["Total_Genomes"] == 5
        assert record["Carrier_Count"] == 2
        assert record["Callable_Genomes"] == 4
        assert record["Absent_Count"] == 2
        assert record["Unknown_Count"] == 1

    def test_raw_and_callable_frequency(self):

        record = create_frequency_record(
            "alpha",
            {"g1", "g2", "g3", "g4", "g5"},
            {"g1", "g2"},
            {"g5"}
        )

        assert record["Raw_Frequency"] == 40.0

        assert record["Callable_Frequency"] == 50.0

    def test_all_unknown_observations(self):

        record = create_frequency_record(
            "alpha",
            {"g1", "g2"},
            set(),
            {"g1", "g2"}
        )

        assert record["Callable_Genomes"] == 0

        assert record["Callable_Frequency"] is None

    def test_carrier_not_counted_as_unknown(self):

        record = create_frequency_record(
            "alpha",
            {"g1", "g2"},
            {"g1"},
            {"g1"}
        )

        assert record["Carrier_Count"] == 1
        assert record["Unknown_Count"] == 0

    def test_group_membership_filtering(self):

        record = create_frequency_record(
            "alpha",
            {"g1", "g2"},
            {"g1", "external"},
            {"external"}
        )

        assert record["Carrier_Count"] == 1
        assert record["Unknown_Count"] == 0

    def test_genome_group_count(self, mutation_data):

        groups = build_genome_groups(mutation_data)

        assert len(groups) == len(VARIANTS) + 1

    def test_reference_excluded_from_groups(
        self,
        mutation_data
    ):

        groups = build_genome_groups(mutation_data)

        assert REFERENCE_SEQUENCE_ID not in groups["all"]

    def test_group_size_consistency(
        self,
        mutation_data
    ):

        groups = build_genome_groups(mutation_data)

        assert len(groups["all"]) == sum(
            len(groups[variant])
            for variant in VARIANTS
        )

    def test_sequence_lookup_count(
        self,
        mutation_data
    ):

        lookup = build_sequence_lookup(
            mutation_data
        )

        for record in mutation_data["query_sequences"]:

            assert record.id in lookup

    def test_amino_acid_index_available(
        self,
        amino_acid_results
    ):

        index = build_amino_acid_index(
            amino_acid_results
        )

        assert index

    @pytest.mark.parametrize(
        "frequency_type",
        [
            "nucleotide_frequencies",
            "amino_acid_frequencies"
        ]
    )
    def test_frequency_count_consistency(
        self,
        frequency_results,
        frequency_type
    ):

        for record in frequency_results[frequency_type]:

            assert record["Total_Genomes"] == (
                record["Carrier_Count"]
                + record["Absent_Count"]
                + record["Unknown_Count"]
            )

    @pytest.mark.parametrize(
        "frequency_type",
        [
            "nucleotide_frequencies",
            "amino_acid_frequencies"
        ]
    )
    def test_callable_count_consistency(
        self,
        frequency_results,
        frequency_type
    ):

        for record in frequency_results[frequency_type]:

            assert record["Callable_Genomes"] == (
                record["Carrier_Count"]
                + record["Absent_Count"]
            )

    @pytest.mark.parametrize(
        "frequency_type",
        [
            "nucleotide_frequencies",
            "amino_acid_frequencies"
        ]
    )
    def test_frequency_range(
        self,
        frequency_results,
        frequency_type
    ):

        for record in frequency_results[frequency_type]:

            assert 0 <= record["Raw_Frequency"] <= 100

            value = record["Callable_Frequency"]

            if value is not None:

                assert 0 <= value <= 100


# ============================================================
# 08. VARIANT COMPARISON TESTS
# ============================================================

class TestVariantComparator:

    def test_identical_mutation_sets(self):

        assert calculate_jaccard_similarity(
            {"A", "B"},
            {"A", "B"}
        ) == 1.0

    def test_disjoint_mutation_sets(self):

        assert calculate_jaccard_similarity(
            {"A", "B"},
            {"C", "D"}
        ) == 0.0

    def test_partial_mutation_overlap(self):

        assert calculate_jaccard_similarity(
            {"A", "B"},
            {"B", "C"}
        ) == pytest.approx(
            0.3333,
            abs=0.0001
        )

    def test_empty_mutation_sets(self):

        assert calculate_jaccard_similarity(
            set(),
            set()
        ) is None

    def test_one_empty_mutation_set(self):

        assert calculate_jaccard_similarity(
            {"A"},
            set()
        ) == 0.0

    def test_jaccard_symmetry(self):

        first = {"A", "B", "C"}
        second = {"B", "D"}

        assert calculate_jaccard_similarity(
            first,
            second
        ) == calculate_jaccard_similarity(
            second,
            first
        )

    @pytest.mark.parametrize(
        "counts,expected",
        [
            ([5, 5, 5, 5, 5], "universal"),
            ([1, 1, 1, 1, 1], "common"),
            ([2, 2, 0, 0, 0], "shared"),
            ([5, 0, 0, 0, 0], "variant_specific"),
            ([0, 0, 0, 0, 0], "unobserved")
        ]
    )
    def test_mutation_profile_classification(
        self,
        counts,
        expected
    ):

        records = create_group_records(counts)

        profile, present_variants = (
            classify_mutation_profile(records)
        )

        assert profile == expected

        assert len(present_variants) == sum(
            count > 0
            for count in counts
        )

    def test_characteristic_mutation(self):

        records = create_group_records(
            [5, 0, 0, 0, 0]
        )

        assert identify_characteristic_variant(
            records
        ) == VARIANTS[0]

    def test_characteristic_threshold(self):

        records = create_group_records(
            [4, 0, 0, 0, 0]
        )

        if CHARACTERISTIC_FREQUENCY_THRESHOLD <= 80:

            assert identify_characteristic_variant(
                records
            ) == VARIANTS[0]

    def test_shared_mutation_not_characteristic(self):

        records = create_group_records(
            [5, 5, 0, 0, 0]
        )

        result = identify_characteristic_variant(
            records
        )

        assert not result

    def test_unknown_absence_not_characteristic(self):

        records = create_group_records(
            [5, 0, 0, 0, 0]
        )

        variant = VARIANTS[1]

        records[variant] = create_frequency_record(
            variant,
            {f"{variant}_{i}" for i in range(5)},
            set(),
            {f"{variant}_0"}
        )

        result = identify_characteristic_variant(
            records
        )

        assert not result

    def test_all_comparison_scopes(
        self,
        comparison_results
    ):

        assert set(COMPARISON_SCOPES).issubset(
            comparison_results
        )

    @pytest.mark.parametrize(
        "scope",
        COMPARISON_SCOPES
    )
    def test_pairwise_comparison_count(
        self,
        comparison_results,
        scope
    ):

        expected = (
            len(VARIANTS)
            * (len(VARIANTS) - 1)
            // 2
        )

        assert len(
            comparison_results[scope][
                "pairwise_comparisons"
            ]
        ) == expected

    @pytest.mark.parametrize(
        "scope",
        COMPARISON_SCOPES
    )
    def test_profile_count_consistency(
        self,
        comparison_results,
        scope
    ):

        result = comparison_results[scope]

        assert sum(
            result["profile_counts"].values()
        ) == result["total_unique_mutations"]

    @pytest.mark.parametrize(
        "scope",
        COMPARISON_SCOPES
    )
    def test_jaccard_distance_consistency(
        self,
        comparison_results,
        scope
    ):

        for record in comparison_results[scope][
            "pairwise_comparisons"
        ]:

            similarity = record["Jaccard_Similarity"]
            distance = record["Jaccard_Distance"]

            if similarity is not None:

                assert distance == pytest.approx(
                    1 - similarity,
                    abs=0.0001
                )


# ============================================================
# 09. STATISTICS TESTS
# ============================================================

class TestMutationStatistics:

    def test_safe_division(self):

        assert safe_divide(10, 2) == 5

    def test_zero_division(self):

        assert safe_divide(10, 0) is None

    def test_percentage_calculation(self):

        assert calculate_percentage(
            25,
            100
        ) == 25.0

    def test_descriptive_statistics(self):

        values = [10, 20, 30, 40, 50]

        result = calculate_descriptive_statistics(
            values
        )

        assert result["Count"] == 5
        assert result["Total"] == 150
        assert result["Mean"] == 30
        assert result["Median"] == 30
        assert result["Minimum"] == 10
        assert result["Maximum"] == 50

        assert result["Standard_Deviation"] == (
            pytest.approx(
                stdev(values),
                abs=0.0001
            )
        )

    def test_single_value_statistics(self):

        result = calculate_descriptive_statistics(
            [10]
        )

        assert result["Count"] == 1
        assert result["Mean"] == 10
        assert result["Median"] == 10

    @pytest.mark.parametrize(
        "reference,alternate",
        [
            ("A", "G"),
            ("G", "A"),
            ("C", "T"),
            ("T", "C")
        ]
    )
    def test_transition_classification(
        self,
        reference,
        alternate
    ):

        assert classify_substitution(
            reference,
            alternate
        ) == "transition"

    @pytest.mark.parametrize(
        "reference,alternate",
        [
            ("A", "C"),
            ("A", "T"),
            ("C", "A"),
            ("C", "G"),
            ("G", "C"),
            ("G", "T"),
            ("T", "A"),
            ("T", "G")
        ]
    )
    def test_transversion_classification(
        self,
        reference,
        alternate
    ):

        assert classify_substitution(
            reference,
            alternate
        ) == "transversion"

    def test_statistics_validation(
        self,
        statistics_results
    ):

        passed, errors = validate_statistics(
            statistics_results
        )

        assert passed, errors

    def test_genome_mutation_total(
        self,
        statistics_results
    ):

        total = sum(
            record["Total_Mutations"]
            for record in statistics_results[
                "genome_statistics"
            ]
        )

        assert total == statistics_results[
            "mutation_summary"
        ]["Total_Mutation_Events"]

    def test_variant_mutation_total(
        self,
        statistics_results
    ):

        total = sum(
            record["Total_Mutations"]
            for record in statistics_results[
                "variant_statistics"
            ]
        )

        assert total == statistics_results[
            "mutation_summary"
        ]["Total_Mutation_Events"]

    def test_mutation_type_total(
        self,
        statistics_results
    ):

        total = sum(
            record["Event_Count"]
            for record in statistics_results[
                "mutation_type_statistics"
            ]
        )

        assert total == statistics_results[
            "mutation_summary"
        ]["Total_Mutation_Events"]

    def test_transition_transversion_total(
        self,
        statistics_results
    ):

        for record in statistics_results[
            "titv_statistics"
        ]:

            assert record["Total_Substitutions"] == (
                record["Transition_Count"]
                + record["Transversion_Count"]
            )

    def test_transition_transversion_ratio(
        self,
        statistics_results
    ):

        for record in statistics_results[
            "titv_statistics"
        ]:

            denominator = record["Transversion_Count"]

            if denominator:

                assert record["Ti_Tv_Ratio"] == (
                    pytest.approx(
                        record["Transition_Count"]
                        / denominator,
                        abs=0.0001
                    )
                )

    def test_normalized_region_density(
        self,
        statistics_results
    ):

        for record in statistics_results[
            "region_statistics"
        ]:

            length = record["Region_Length"]
            genomes = record["Genome_Count"]

            if length and genomes:

                expected = (
                    record["Mutation_Events"]
                    / (length / 1000)
                    / genomes
                )

                assert record[
                    "Mutations_Per_Kb_Per_Genome"
                ] == pytest.approx(
                    expected,
                    abs=0.0001
                )

    def test_amino_acid_deduplication_consistency(
        self,
        statistics_results
    ):

        summary = statistics_results[
            "amino_acid_statistics"
        ]["summary"]

        assert summary["Raw_AA_Observations"] == (
            summary["Unique_AA_Observations"]
            + summary["Duplicate_AA_Observations"]
        )


# ============================================================
# 10. EXPORTER TESTS
# ============================================================

class TestMutationExporter:

    def test_sha256_calculation(self, tmp_path):

        path = tmp_path / "sample.txt"

        content = b"mutation analysis"

        path.write_bytes(content)

        expected = hashlib.sha256(
            content
        ).hexdigest()

        assert calculate_file_hash(path) == expected

    def test_sha256_changes_after_modification(
        self,
        tmp_path
    ):

        path = tmp_path / "sample.txt"

        path.write_text(
            "original",
            encoding="utf-8"
        )

        first = calculate_file_hash(path)

        path.write_text(
            "modified",
            encoding="utf-8"
        )

        second = calculate_file_hash(path)

        assert first != second

    def test_coordinate_record_count(self):

        mapping = build_coordinate_map("A-CG")

        records = build_coordinate_records(mapping)

        assert len(records) == 4

    def test_coordinate_record_fields(self):

        mapping = build_coordinate_map("A-CG")

        records = build_coordinate_records(mapping)

        required = {
            "Alignment_Position",
            "Reference_Position",
            "Is_Reference_Gap",
            "Insertion_Anchor"
        }

        assert required.issubset(records[0])

    def test_export_manifest_exists(self):

        assert MUTATION_EXPORT_MANIFEST.is_file()

    def test_export_manifest_count(
        self,
        export_manifest
    ):

        assert len(export_manifest["Files"]) == (
            export_manifest["Exported_File_Count"]
        )

    def test_exported_file_validation(
        self,
        export_manifest
    ):

        passed, errors = validate_exported_files(
            export_manifest["Files"]
        )

        assert passed, errors

    def test_exported_files_exist(
        self,
        export_manifest
    ):

        for record in export_manifest["Files"]:

            path = BASE_DIR / record["Relative_Path"]

            assert path.is_file()

    def test_exported_file_sizes(
        self,
        export_manifest
    ):

        for record in export_manifest["Files"]:

            path = BASE_DIR / record["Relative_Path"]

            assert path.stat().st_size == (
                record["File_Size_Bytes"]
            )

    def test_exported_file_checksums(
        self,
        export_manifest
    ):

        for record in export_manifest["Files"]:

            path = BASE_DIR / record["Relative_Path"]

            assert calculate_file_hash(path) == (
                record["SHA256"]
            )

    def test_exported_csv_record_counts(
        self,
        export_manifest
    ):

        for record in export_manifest["Files"]:

            if record["Format"].lower() == "csv":

                path = BASE_DIR / record["Relative_Path"]

                table = read_csv(path)

                assert len(table) == (
                    record["Record_Count"]
                )

    def test_exported_json_validity(
        self,
        export_manifest
    ):

        for record in export_manifest["Files"]:

            if record["Format"].lower() == "json":

                path = BASE_DIR / record["Relative_Path"]

                assert isinstance(
                    read_json(path),
                    dict
                )

    def test_unique_export_paths(
        self,
        export_manifest
    ):

        paths = [
            record["Relative_Path"]
            for record in export_manifest["Files"]
        ]

        assert len(paths) == len(set(paths))

    def test_summary_json_available(self):

        summary = read_json(MUTATION_SUMMARY_FILE)

        assert "Dataset_Summary" in summary
        assert "Mutation_Summary" in summary
        assert "Amino_Acid_Summary" in summary


# ============================================================
# 11. VISUALIZER TESTS
# ============================================================

class TestMutationVisualizer:

    def test_figure_manifest_exists(self):

        assert MUTATION_FIGURE_MANIFEST.is_file()

    def test_figure_manifest_status(
        self,
        figure_manifest
    ):

        assert figure_manifest["Status"] == "success"

    def test_figure_count_consistency(
        self,
        figure_manifest
    ):

        assert len(figure_manifest["Figures"]) == (
            figure_manifest["Total_Figures"]
        )

    def test_figure_category_consistency(
        self,
        figure_manifest
    ):

        assert sum(
            figure_manifest["Category_Counts"].values()
        ) == figure_manifest["Total_Figures"]

    def test_unique_figure_paths(
        self,
        figure_manifest
    ):

        paths = [
            record["Relative_Path"]
            for record in figure_manifest["Figures"]
        ]

        assert len(paths) == len(set(paths))

    def test_figure_files_exist(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            assert path.is_file()

    def test_figure_file_sizes(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            assert path.stat().st_size > 0

            assert path.stat().st_size == (
                record["File_Size_Bytes"]
            )

    def test_figure_png_format(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            with Image.open(path) as image:

                assert image.format == "PNG"

    def test_figure_integrity(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            with Image.open(path) as image:

                image.verify()

    def test_figure_decoding(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            with Image.open(path) as image:

                image.load()

    def test_figure_dimensions(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            with Image.open(path) as image:

                assert image.width > 0
                assert image.height > 0

                assert image.width == (
                    record["Width_Pixels"]
                )

                assert image.height == (
                    record["Height_Pixels"]
                )

    def test_figure_resolution(
        self,
        figure_manifest
    ):

        expected = figure_manifest["Expected_DPI"]

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            with Image.open(path) as image:

                dpi = image.info.get("dpi")

                assert dpi is not None

                assert dpi[0] == pytest.approx(
                    expected,
                    abs=1
                )

                assert dpi[1] == pytest.approx(
                    expected,
                    abs=1
                )

    def test_figure_checksums(
        self,
        figure_manifest
    ):

        for record in figure_manifest["Figures"]:

            path = BASE_DIR / record["Relative_Path"]

            assert calculate_file_hash(path) == (
                record["SHA256"]
            )

    @pytest.mark.parametrize(
        "scope",
        COMPARISON_SCOPES
    )
    def test_jaccard_similarity_matrix(
        self,
        scope
    ):

        table = read_csv(
            MUTATION_COMPARISON_DIR
            / f"{scope}_pairwise.csv"
        )

        matrix = build_jaccard_matrix(
            table,
            "similarity"
        )

        assert matrix.shape == (
            len(VARIANTS),
            len(VARIANTS)
        )

        for index in range(len(VARIANTS)):

            assert matrix[index, index] == 1

        for row in range(len(VARIANTS)):

            for column in range(len(VARIANTS)):

                first = matrix[row, column]
                second = matrix[column, row]

                if pd.isna(first):

                    assert pd.isna(second)

                else:

                    assert first == pytest.approx(second)

    @pytest.mark.parametrize(
        "scope",
        COMPARISON_SCOPES
    )
    def test_jaccard_distance_matrix(
        self,
        scope
    ):

        table = read_csv(
            MUTATION_COMPARISON_DIR
            / f"{scope}_pairwise.csv"
        )

        matrix = build_jaccard_matrix(
            table,
            "distance"
        )

        for index in range(len(VARIANTS)):

            assert matrix[index, index] == 0


# ============================================================
# 12. REPORTER TESTS
# ============================================================

class TestMutationReporter:

    def test_missing_value_formatting(self):

        assert format_value(None) == "N/A"

    def test_numeric_value_formatting(self):

        assert format_value(12.5) == "12.5"

    def test_dictionary_formatting(self):

        result = format_dictionary({
            "Total_Genomes": 26
        })

        assert "Total Genomes" in result
        assert "26" in result

    def test_empty_table_formatting(self):

        result = format_table(pd.DataFrame())

        assert result == "No records available."

    def test_table_formatting(self):

        table = pd.DataFrame({
            "Mutation_ID": ["C241T"],
            "Carrier_Count": [25]
        })

        result = format_table(table)

        assert "C241T" in result
        assert "25" in result

    def test_report_assembly(self):

        result = assemble_report(
            "Test Report",
            [
                ("Purpose", "Synthetic test content.")
            ]
        )

        assert "TEST REPORT" in result
        assert "PURPOSE" in result
        assert "Synthetic test content." in result
        assert "END OF REPORT" in result

    def test_atomic_text_writing(self, tmp_path):

        path = tmp_path / "report.txt"

        atomic_write_text(
            path,
            "Mutation report"
        )

        assert path.read_text(
            encoding="utf-8"
        ) == "Mutation report"

    def test_atomic_file_replacement(self, tmp_path):

        path = tmp_path / "report.txt"

        atomic_write_text(path, "old content")
        atomic_write_text(path, "new content")

        assert path.read_text(
            encoding="utf-8"
        ) == "new content"

    def test_atomic_write_creates_directory(
        self,
        tmp_path
    ):

        path = (
            tmp_path
            / "nested"
            / "reports"
            / "report.txt"
        )

        atomic_write_text(path, "test")

        assert path.is_file()

    def test_atomic_write_removes_temporary_files(
        self,
        tmp_path
    ):

        path = tmp_path / "report.txt"

        atomic_write_text(path, "test")

        assert not list(tmp_path.glob("*.tmp"))

    def test_report_content_validation(
        self,
        tmp_path,
        monkeypatch
    ):

        monkeypatch.setattr(
            "src.mutation.reporter.BASE_DIR",
            tmp_path
        )

        content = assemble_report(
            "Test Report",
            [("Summary", "Test content.")]
        )

        path = tmp_path / "report.txt"

        atomic_write_text(path, content)

        record = validate_report(
            path,
            content
        )

        assert record["Validation_Status"] == "passed"

        assert record["File_Size_Bytes"] > 0

    def test_invalid_report_content_rejected(
        self,
        tmp_path
    ):

        path = tmp_path / "report.txt"

        atomic_write_text(
            path,
            "incorrect content"
        )

        with pytest.raises(ValueError):

            validate_report(
                path,
                "expected content"
            )

    def test_empty_report_rejected(self, tmp_path):

        path = tmp_path / "empty.txt"

        path.write_text(
            "",
            encoding="utf-8"
        )

        with pytest.raises(ValueError):

            validate_report(path, "")

    def test_manifest_checksum_mismatch_rejected(
        self,
        tmp_path,
        monkeypatch
    ):

        monkeypatch.setattr(
            "src.mutation.reporter.BASE_DIR",
            tmp_path
        )

        path = tmp_path / "report.txt"

        path.write_text(
            "test",
            encoding="utf-8"
        )

        records = [
            {
                "Relative_Path": "report.txt",
                "File_Size_Bytes": path.stat().st_size,
                "SHA256": "invalid_hash"
            }
        ]

        with pytest.raises(ValueError):

            validate_manifest_files(records)

    def test_manifest_duplicate_paths_rejected(
        self,
        tmp_path,
        monkeypatch
    ):

        monkeypatch.setattr(
            "src.mutation.reporter.BASE_DIR",
            tmp_path
        )

        path = tmp_path / "report.txt"

        path.write_text(
            "test",
            encoding="utf-8"
        )

        record = {
            "Relative_Path": "report.txt",
            "File_Size_Bytes": path.stat().st_size,
            "SHA256": calculate_file_hash(path)
        }

        with pytest.raises(ValueError):

            validate_manifest_files(
                [record, record.copy()]
            )

    def test_report_manifest_status(
        self,
        report_manifest
    ):

        assert report_manifest["Status"] == "success"

    def test_report_manifest_count(
        self,
        report_manifest
    ):

        assert len(report_manifest["Reports"]) == (
            report_manifest["Total_Reports"]
        )

    def test_report_manifest_integrity(
        self,
        report_manifest
    ):

        count = validate_manifest_files(
            report_manifest["Reports"]
        )

        assert count == report_manifest["Total_Reports"]

    def test_reporting_data_validation(self):

        data = load_reporting_data()

        assert validate_reporting_data(data)

    def test_comprehensive_report_generation(self):

        data = load_reporting_data()

        content = build_main_analysis_report(data)

        assert "DATASET SUMMARY" in content
        assert "MUTATION SUMMARY" in content
        assert "AMINO ACID SUMMARY" in content
        assert "SCIENTIFIC LIMITATIONS" in content
        assert "CONCLUSION" in content


# ============================================================
# 13. PIPELINE TESTS
# ============================================================

class TestMutationPipeline:

    def test_successful_stage_execution(self):

        records = []

        result = execute_stage(
            1,
            "Synthetic Stage",
            lambda: 42,
            records
        )

        assert result == 42
        assert len(records) == 1
        assert records[0]["Status"] == "success"

    def test_stage_duration_recorded(self):

        records = []

        execute_stage(
            1,
            "Synthetic Stage",
            lambda: True,
            records
        )

        assert records[0]["Duration_Seconds"] >= 0

    def test_stage_argument_forwarding(self):

        records = []

        result = execute_stage(
            1,
            "Addition",
            lambda first, second: first + second,
            records,
            10,
            20
        )

        assert result == 30

    def test_failed_stage_execution(self):

        records = []

        def failing_stage():

            raise ValueError("Synthetic failure")

        with pytest.raises(ValueError):

            execute_stage(
                1,
                "Failing Stage",
                failing_stage,
                records
            )

        assert len(records) == 1

        assert records[0]["Status"] == "failed"

        assert records[0]["Error_Type"] == "ValueError"

    def test_fail_fast_behavior(self):

        records = []

        next_stage = Mock()

        def failing_stage():

            raise RuntimeError("Stop execution")

        with pytest.raises(RuntimeError):

            execute_stage(
                1,
                "Failing Stage",
                failing_stage,
                records
            )

            execute_stage(
                2,
                "Next Stage",
                next_stage,
                records
            )

        next_stage.assert_not_called()

    def test_validator_wrapper_rejects_invalid_data(
        self,
        monkeypatch
    ):

        monkeypatch.setattr(
            "src.mutation.pipeline.validate_mutation_input",
            lambda data: (
                False,
                ["Synthetic validation failure"]
            )
        )

        monkeypatch.setattr(
            "src.mutation.pipeline.print_mutation_validation_report",
            lambda *args: None
        )

        with pytest.raises(ValueError):

            run_validator({})

    def test_input_fingerprints(self):

        fingerprints = collect_input_fingerprints()

        assert set(fingerprints) == {
            "Aligned_FASTA",
            "Metadata",
            "Reference_GenBank"
        }

        for record in fingerprints.values():

            assert len(record["SHA256"]) == 64

            assert record["File_Size_Bytes"] > 0

    def test_output_fingerprints(self):

        fingerprints = collect_output_fingerprints()

        assert set(fingerprints) == {
            "Export_Manifest",
            "Figure_Manifest",
            "Report_Manifest"
        }

    def test_pipeline_log_exists(self):

        assert MUTATION_PIPELINE_LOG.is_file()

    def test_pipeline_summary_exists(self):

        assert MUTATION_PIPELINE_SUMMARY.is_file()

    def test_pipeline_success(self, pipeline_summary):

        assert pipeline_summary["Status"] == "success"

    def test_pipeline_stage_count(
        self,
        pipeline_summary
    ):

        assert len(pipeline_summary["Stages"]) == (
            pipeline_summary["Total_Stages"]
        )

    def test_pipeline_stage_order(
        self,
        pipeline_summary
    ):

        numbers = [
            record["Stage_Number"]
            for record in pipeline_summary["Stages"]
        ]

        assert numbers == list(
            range(
                1,
                pipeline_summary["Total_Stages"] + 1
            )
        )

    def test_pipeline_stage_names(
        self,
        pipeline_summary
    ):

        expected = [
            "Loader",
            "Validator",
            "Coordinate Mapper",
            "Mutation Detector",
            "Region Annotator",
            "Amino Acid Analyzer",
            "Frequency Analyzer",
            "Variant Comparator",
            "Statistics",
            "Exporter",
            "Visualizer",
            "Reporter"
        ]

        actual = [
            record["Stage_Name"]
            for record in pipeline_summary["Stages"]
        ]

        assert actual == expected

    def test_pipeline_all_stages_successful(
        self,
        pipeline_summary
    ):

        assert all(
            record["Status"] == "success"
            for record in pipeline_summary["Stages"]
        )

    def test_pipeline_no_failed_stages(
        self,
        pipeline_summary
    ):

        assert pipeline_summary["Failed_Stages"] == 0

    def test_pipeline_no_skipped_stages(
        self,
        pipeline_summary
    ):

        assert pipeline_summary["Skipped_Stages"] == 0

    def test_pipeline_input_integrity(
        self,
        pipeline_summary
    ):

        assert pipeline_summary["Input_Integrity"] == (
            "passed"
        )

        assert collect_input_fingerprints() == (
            pipeline_summary["Input_Files"]
        )

    def test_pipeline_output_integrity(
        self,
        pipeline_summary
    ):

        assert collect_output_fingerprints() == (
            pipeline_summary["Output_Manifests"]
        )

    def test_pipeline_duration_consistency(
        self,
        pipeline_summary
    ):

        total_stage_duration = sum(
            record["Duration_Seconds"]
            for record in pipeline_summary["Stages"]
        )

        assert (
            pipeline_summary["Total_Duration_Seconds"]
            + 0.0001
            >= total_stage_duration
        )


# ============================================================
# 14. INTEGRATION TESTS
# ============================================================

class TestMutationIntegration:

    def test_loader_coordinate_integration(
        self,
        mutation_data,
        coordinate_map
    ):

        assert len(
            mutation_data["reference"].seq
        ) == coordinate_map["alignment_length"]

    def test_detector_annotation_integration(
        self,
        mutation_results,
        annotation_results
    ):

        detected = [
            (
                mutation["Sequence_ID"],
                mutation["Mutation_ID"]
            )
            for mutation in mutation_results["mutations"]
        ]

        annotated = [
            (
                mutation["Sequence_ID"],
                mutation["Mutation_ID"]
            )
            for mutation in annotation_results["mutations"]
        ]

        assert sorted(detected) == sorted(annotated)

    def test_annotation_amino_acid_integration(
        self,
        annotation_results,
        amino_acid_results
    ):

        mutation_keys = {
            (
                mutation["Sequence_ID"],
                mutation["Mutation_ID"]
            )
            for mutation in annotation_results["mutations"]
        }

        effect_keys = {
            (
                effect["Sequence_ID"],
                effect["Mutation_ID"]
            )
            for effect in amino_acid_results["effects"]
        }

        assert mutation_keys == effect_keys

    def test_nucleotide_frequency_integration(
        self,
        annotation_results,
        frequency_results
    ):

        mutation_ids = {
            mutation["Mutation_ID"]
            for mutation in annotation_results["mutations"]
        }

        frequency_ids = {
            record["Mutation_ID"]
            for record in frequency_results[
                "nucleotide_frequencies"
            ]
            if record["Group"] == "all"
        }

        assert mutation_ids == frequency_ids

    def test_frequency_comparison_integration(
        self,
        frequency_results,
        comparison_results
    ):

        global_records = [
            record
            for record in frequency_results[
                "nucleotide_frequencies"
            ]
            if record["Group"] == "all"
        ]

        assert len(global_records) == (
            comparison_results["nucleotide"][
                "total_unique_mutations"
            ]
        )

    def test_statistics_export_integration(
        self,
        statistics_results
    ):

        summary = read_json(
            MUTATION_SUMMARY_FILE
        )

        assert summary["Mutation_Summary"] == (
            statistics_results["mutation_summary"]
        )

    def test_export_visualizer_integration(
        self,
        export_manifest,
        figure_manifest
    ):

        assert export_manifest["Exported_File_Count"] > 0

        assert figure_manifest["Total_Figures"] > 0

        assert validate_manifest_files(
            export_manifest["Files"]
        ) == len(export_manifest["Files"])

        assert validate_manifest_files(
            figure_manifest["Figures"]
        ) == len(figure_manifest["Figures"])

    def test_visualizer_reporter_integration(
        self,
        figure_manifest,
        report_manifest
    ):

        assert report_manifest["Input_Validation"][
            "Verified_Figure_Files"
        ] == figure_manifest["Total_Figures"]

    def test_export_reporter_integration(
        self,
        export_manifest,
        report_manifest
    ):

        assert report_manifest["Input_Validation"][
            "Verified_Export_Files"
        ] == export_manifest["Exported_File_Count"]

    def test_reporter_pipeline_integration(
        self,
        report_manifest,
        pipeline_summary
    ):

        assert pipeline_summary["Output_Summary"][
            "Generated_Reports"
        ] == report_manifest["Total_Reports"]

    def test_pipeline_figure_count(
        self,
        pipeline_summary,
        figure_manifest
    ):

        assert pipeline_summary["Output_Summary"][
            "Generated_Figures"
        ] == figure_manifest["Total_Figures"]

    def test_pipeline_mutation_summary(
        self,
        pipeline_summary,
        statistics_results
    ):

        assert pipeline_summary["Mutation_Summary"] == (
            statistics_results["mutation_summary"]
        )


# ============================================================
# 15. DATASET REGRESSION TESTS
# ============================================================

class TestMutationRegression:

    """
    Regression checks for the current 26-genome dataset.

    These expected values describe the current analysis
    checkpoint and must be reviewed if the dataset changes.
    """

    @pytest.fixture(autouse=True)
    def check_dataset_size(self, mutation_data):

        groups = build_genome_groups(
            mutation_data
        )

        if (
            len(mutation_data["sequences"]) != 26
            or any(
                len(groups[variant]) != 5
                for variant in VARIANTS
            )
        ):

            pytest.skip(
                "Regression baseline requires the "
                "original 26-genome dataset."
            )

    def test_alignment_length_regression(
        self,
        coordinate_map
    ):

        assert coordinate_map["alignment_length"] == 29916

    def test_reference_gap_regression(
        self,
        coordinate_map
    ):

        assert coordinate_map["gap_count"] == 13

    def test_mutation_event_regression(
        self,
        mutation_results
    ):

        assert len(
            mutation_results["mutations"]
        ) == 1075

    def test_unique_mutation_regression(
        self,
        mutation_results
    ):

        assert len({
            mutation["Mutation_ID"]
            for mutation in mutation_results["mutations"]
        }) == 300

    @pytest.mark.parametrize(
        "key,expected",
        [
            ("Substitution_Count", 988),
            ("Insertion_Count", 10),
            ("Deletion_Count", 77),
            ("Coding_Mutations", 1005),
            ("Non_Coding_Mutations", 70),
            ("Mixed_Region_Mutations", 0)
        ]
    )
    def test_mutation_summary_regression(
        self,
        statistics_results,
        key,
        expected
    ):

        assert statistics_results[
            "mutation_summary"
        ][key] == expected

    @pytest.mark.parametrize(
        "key,expected",
        [
            ("CDS_Count", 12),
            ("Total_Effect_Records", 1332),
            ("Raw_AA_Observations", 837),
            ("Unique_AA_Observations", 805),
            ("Duplicate_AA_Observations", 32),
            ("Unique_AA_Changes", 233)
        ]
    )
    def test_amino_acid_summary_regression(
        self,
        statistics_results,
        key,
        expected
    ):

        assert statistics_results[
            "amino_acid_statistics"
        ]["summary"][key] == expected

    @pytest.mark.parametrize(
        "variant,expected",
        [
            ("alpha", 205),
            ("beta", 137),
            ("gamma", 208),
            ("delta", 202),
            ("omicron", 323)
        ]
    )
    def test_variant_mutation_count_regression(
        self,
        statistics_results,
        variant,
        expected
    ):

        record = next(
            record
            for record in statistics_results[
                "variant_statistics"
            ]
            if record["Variant"] == variant
        )

        assert record["Total_Mutations"] == expected

    def test_mean_mutation_burden_regression(
        self,
        statistics_results
    ):

        assert statistics_results[
            "global_descriptive_statistics"
        ]["Mean"] == pytest.approx(43.0)

    def test_median_mutation_burden_regression(
        self,
        statistics_results
    ):

        assert statistics_results[
            "global_descriptive_statistics"
        ]["Median"] == 41

    def test_nucleotide_frequency_row_regression(
        self,
        frequency_results
    ):

        assert len(
            frequency_results["nucleotide_frequencies"]
        ) == 1800

    def test_amino_acid_frequency_row_regression(
        self,
        frequency_results
    ):

        assert len(
            frequency_results["amino_acid_frequencies"]
        ) == 1398

    @pytest.mark.parametrize(
        "scope,expected",
        [
            ("nucleotide", 300),
            ("amino_acid", 233),
            ("spike_nucleotide", 79),
            ("rbd_nucleotide", 23),
            ("spike_amino_acid", 58)
        ]
    )
    def test_comparison_scope_regression(
        self,
        comparison_results,
        scope,
        expected
    ):

        assert comparison_results[scope][
            "total_unique_mutations"
        ] == expected

    @pytest.mark.parametrize(
        "scope,expected",
        [
            ("nucleotide", 122),
            ("amino_acid", 98),
            ("spike_nucleotide", 49),
            ("rbd_nucleotide", 15),
            ("spike_amino_acid", 38)
        ]
    )
    def test_characteristic_mutation_regression(
        self,
        comparison_results,
        scope,
        expected
    ):

        assert comparison_results[scope][
            "total_characteristic_mutations"
        ] == expected

    def test_transition_transversion_regression(
        self,
        statistics_results
    ):

        record = next(
            record
            for record in statistics_results[
                "titv_statistics"
            ]
            if record["Group"] == "all"
        )

        assert record["Transition_Count"] == 648
        assert record["Transversion_Count"] == 340

        assert record["Ti_Tv_Ratio"] == (
            pytest.approx(
                1.9059,
                abs=0.0001
            )
        )

    def test_export_file_count_regression(
        self,
        export_manifest
    ):

        assert export_manifest["CSV_File_Count"] == 32

        assert export_manifest["Exported_File_Count"] == 33

    def test_figure_count_regression(
        self,
        figure_manifest
    ):

        assert figure_manifest["Total_Figures"] == 89

    def test_report_count_regression(
        self,
        report_manifest
    ):

        assert report_manifest["Total_Reports"] == 12



# ============================================================
# TEST REPORT GENERATION
# ============================================================

class TeeStream:
    """Write test output to both terminal and report file."""

    def __init__(self, *streams):

        self.streams = streams

    def write(self, message):

        for stream in self.streams:

            stream.write(message)
            stream.flush()

        return len(message)

    def flush(self):

        for stream in self.streams:

            stream.flush()

    def isatty(self):

        return False


def run_mutation_tests():
    """Execute mutation tests and generate a testing report."""

    MUTATION_TEST_REPORT.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with open(
        MUTATION_TEST_REPORT,
        "w",
        encoding="utf-8"
    ) as report:

        output_stream = TeeStream(
            sys.stdout,
            report
        )

        error_stream = TeeStream(
            sys.stderr,
            report
        )

        with redirect_stdout(output_stream), \
             redirect_stderr(error_stream):

            print("=" * 100)
            print("MUTATION UNIT TESTING REPORT")
            print("=" * 100)

            print(
                "Execution date:",
                datetime.now().strftime(
                    "%Y-%m-%d %H:%M:%S"
                )
            )

            print("Test file: tests/test_mutation.py")
            print("Testing framework: pytest")
            print("Analysis: SARS-CoV-2 Mutation Analysis")

            print("=" * 100)
            print()

            exit_code = pytest.main([
                str(Path(__file__).resolve()),
                "-v",
                "--tb=short",
                "--color=no",
                "--durations=10"
            ])

            print()
            print("=" * 100)
            print("FINAL TEST STATUS")
            print("=" * 100)

            if exit_code == pytest.ExitCode.OK:

                print("Mutation testing: SUCCESS")

            else:

                print("Mutation testing: FAILED")

            print(f"Exit code: {int(exit_code)}")

            print(
                "Report file:",
                MUTATION_TEST_REPORT.relative_to(BASE_DIR)
            )

            print("=" * 100)

    return int(exit_code)


# ============================================================
# DIRECT TEST EXECUTION
# ============================================================

if __name__ == "__main__":

    raise SystemExit(run_mutation_tests())
