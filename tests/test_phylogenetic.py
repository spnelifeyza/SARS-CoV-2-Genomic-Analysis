"""
Unit and integration tests for the phylogenetic analysis.

Tests input processing, mathematical calculations,
tree structures, bootstrap analysis, export, visualization,
report generation and pipeline execution.
"""

import json
import logging
import os
import subprocess
import sys

from datetime import datetime
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from Bio import Phylo
from PIL import Image


PROJECT_ROOT = Path(
    __file__
).resolve().parents[1]

if str(PROJECT_ROOT) not in sys.path:

    sys.path.insert(
        0,
        str(PROJECT_ROOT),
    )


from src.config import (
    PHYLOGENETIC_INPUT_FASTA,
    PHYLOGENETIC_INPUT_METADATA,
    PHYLOGENETIC_TEST_REPORT,
    PHYLOGENETIC_EXPORT_MANIFEST,
    PHYLOGENETIC_FIGURE_MANIFEST,
    PHYLOGENETIC_REPORT_MANIFEST,
    PHYLOGENETIC_PIPELINE_SUMMARY,
    PHYLOGENETIC_PIPELINE_LOG,
    REFERENCE_SEQUENCE_ID,
)

from src.phylogenetic.loader import (
    load_phylogenetic_data,
)

from src.phylogenetic.validator import (
    validate_phylogenetic_input,
)

from src.phylogenetic.conserved_regions import (
    analyze_conserved_regions,
)

from src.phylogenetic.distance_matrix import (
    analyze_genetic_distances,
)

from src.phylogenetic.upgma import (
    analyze_upgma,
)

from src.phylogenetic.neighbor_joining import (
    analyze_neighbor_joining,
)

from src.phylogenetic.bootstrap import (
    analyze_bootstrap,
)

from src.phylogenetic.tree_comparator import (
    analyze_tree_comparison,
)

from src.phylogenetic.statistics import (
    analyze_phylogenetic_statistics,
    calculate_descriptive_statistics,
)

from src.phylogenetic import exporter
from src.phylogenetic import visualizer
from src.phylogenetic import reporter
from src.phylogenetic import pipeline


MODELS = (
    "p_distance",
    "jukes_cantor",
)

TEST_BOOTSTRAP_REPLICATES = 5


# ============================================================
# SHARED TEST FIXTURES
# ============================================================


@pytest.fixture(scope="module")
def phylogenetic_data():

    return load_phylogenetic_data()


@pytest.fixture(scope="module")
def conservation_results(phylogenetic_data):

    return analyze_conserved_regions(
        phylogenetic_data
    )


@pytest.fixture(scope="module")
def distance_results(phylogenetic_data):

    return analyze_genetic_distances(
        phylogenetic_data
    )


@pytest.fixture(scope="module")
def upgma_results(distance_results):

    return analyze_upgma(
        distance_results
    )


@pytest.fixture(scope="module")
def nj_results(distance_results):

    return analyze_neighbor_joining(
        distance_results
    )


@pytest.fixture(scope="module")
def bootstrap_results(
    phylogenetic_data,
    upgma_results,
    nj_results,
):

    return analyze_bootstrap(
        phylogenetic_data,
        upgma_results,
        nj_results,
        replicate_count=TEST_BOOTSTRAP_REPLICATES,
        seed=42,
    )


@pytest.fixture(scope="module")
def comparison_results(
    phylogenetic_data,
    distance_results,
    upgma_results,
    nj_results,
):

    return analyze_tree_comparison(
        phylogenetic_data,
        distance_results,
        upgma_results,
        nj_results,
    )


@pytest.fixture(scope="module")
def statistics_results(
    phylogenetic_data,
    conservation_results,
    distance_results,
    upgma_results,
    nj_results,
    bootstrap_results,
    comparison_results,
):

    return analyze_phylogenetic_statistics(
        phylogenetic_data,
        conservation_results,
        distance_results,
        upgma_results,
        nj_results,
        bootstrap_results,
        comparison_results,
    )


# ============================================================
# LOADER TESTS
# ============================================================


class TestPhylogeneticLoader:

    def test_input_fasta_exists(self):

        assert PHYLOGENETIC_INPUT_FASTA.is_file()

    def test_input_metadata_exists(self):

        assert PHYLOGENETIC_INPUT_METADATA.is_file()

    def test_required_result_keys(
        self,
        phylogenetic_data,
    ):

        required_keys = {
            "sequences",
            "reference",
            "query_sequences",
            "metadata",
        }

        assert required_keys.issubset(
            phylogenetic_data
        )

    def test_reference_identifier(
        self,
        phylogenetic_data,
    ):

        assert (
            phylogenetic_data["reference"].id
            == REFERENCE_SEQUENCE_ID
        )

    def test_unique_sequence_identifiers(
        self,
        phylogenetic_data,
    ):

        identifiers = [
            record.id
            for record in phylogenetic_data["sequences"]
        ]

        assert len(identifiers) == len(
            set(identifiers)
        )

    def test_sequence_metadata_matching(
        self,
        phylogenetic_data,
    ):

        sequence_ids = {
            record.id
            for record in phylogenetic_data["sequences"]
        }

        metadata_ids = set(
            phylogenetic_data["metadata"]["Sequence_ID"]
        )

        assert sequence_ids == metadata_ids

    def test_reference_excluded_from_queries(
        self,
        phylogenetic_data,
    ):

        query_ids = {
            record.id
            for record in phylogenetic_data["query_sequences"]
        }

        assert REFERENCE_SEQUENCE_ID not in query_ids

    def test_query_count_consistency(
        self,
        phylogenetic_data,
    ):

        assert len(
            phylogenetic_data["query_sequences"]
        ) == len(
            phylogenetic_data["sequences"]
        ) - 1

    def test_equal_alignment_lengths(
        self,
        phylogenetic_data,
    ):

        lengths = {
            len(record.seq)
            for record in phylogenetic_data["sequences"]
        }

        assert len(lengths) == 1

    def test_uppercase_normalization(
        self,
        phylogenetic_data,
    ):

        for record in phylogenetic_data["sequences"]:

            sequence = str(record.seq)

            assert sequence == sequence.upper()


# ============================================================
# VALIDATOR TESTS
# ============================================================


class TestPhylogeneticValidator:

    def test_valid_dataset(
        self,
        phylogenetic_data,
    ):

        valid, errors = (
            validate_phylogenetic_input(
                phylogenetic_data
            )
        )

        assert valid
        assert not errors

    def test_missing_metadata_rejected(
        self,
        phylogenetic_data,
    ):

        invalid_data = dict(
            phylogenetic_data
        )

        invalid_data["metadata"] = (
            phylogenetic_data["metadata"]
            .iloc[:-1]
            .copy()
        )

        valid, errors = (
            validate_phylogenetic_input(
                invalid_data
            )
        )

        assert not valid
        assert errors


# ============================================================
# CONSERVATION TESTS
# ============================================================


class TestConservationAnalysis:

    def test_site_record_count(
        self,
        conservation_results,
        phylogenetic_data,
    ):

        expected = len(
            phylogenetic_data["reference"].seq
        )

        assert len(
            conservation_results["site_conservation"]
        ) == expected

    def test_reference_coordinate_count(
        self,
        conservation_results,
        phylogenetic_data,
    ):

        reference = str(
            phylogenetic_data["reference"].seq
        )

        ungapped_length = len(
            reference.replace("-", "")
        )

        assert (
            conservation_results["summary"]["reference_site_count"]
            == ungapped_length
        )

    def test_reference_gap_count(
        self,
        conservation_results,
        phylogenetic_data,
    ):

        expected = str(
            phylogenetic_data["reference"].seq
        ).count("-")

        assert (
            conservation_results["summary"]["reference_gap_count"]
            == expected
        )

    def test_site_classification_consistency(
        self,
        conservation_results,
    ):

        summary = conservation_results[
            "summary"
        ]

        total = (
            summary["conserved_site_count"]
            + summary["variable_site_count"]
            + summary["low_callability_site_count"]
            + summary["reference_gap_count"]
        )

        assert total == summary[
            "alignment_length"
        ]

    def test_eligible_site_count(
        self,
        conservation_results,
    ):

        summary = conservation_results[
            "summary"
        ]

        assert summary["eligible_site_count"] == (
            summary["conserved_site_count"]
            + summary["variable_site_count"]
        )

    def test_callable_ratio_range(
        self,
        conservation_results,
    ):

        for record in conservation_results[
            "site_conservation"
        ]:

            assert 0 <= record["callable_ratio"] <= 1

    def test_conservation_score_range(
        self,
        conservation_results,
    ):

        for record in conservation_results[
            "site_conservation"
        ]:

            score = record["conservation_score"]

            if score is not None:

                assert 0 <= score <= 1

    def test_region_count_consistency(
        self,
        conservation_results,
    ):

        assert len(
            conservation_results["conserved_regions"]
        ) == conservation_results[
            "summary"
        ]["conserved_region_count"]

    def test_region_coordinate_lengths(
        self,
        conservation_results,
    ):

        for region in conservation_results[
            "conserved_regions"
        ]:

            expected_length = (
                region["reference_end"]
                - region["reference_start"]
                + 1
            )

            assert region["length"] == expected_length

    def test_total_region_length(
        self,
        conservation_results,
    ):

        total_length = sum(
            region["length"]
            for region in conservation_results[
                "conserved_regions"
            ]
        )

        assert total_length == conservation_results[
            "summary"
        ]["total_conserved_region_length"]

    def test_window_count(
        self,
        conservation_results,
    ):

        assert len(
            conservation_results["window_conservation"]
        ) == conservation_results[
            "summary"
        ]["window_count"]

    def test_window_coverage(
        self,
        conservation_results,
    ):

        total_window_length = sum(
            record["window_length"]
            for record in conservation_results[
                "window_conservation"
            ]
        )

        assert total_window_length == conservation_results[
            "summary"
        ]["reference_site_count"]


# ============================================================
# GENETIC DISTANCE TESTS
# ============================================================


class TestGeneticDistanceAnalysis:

    def test_distance_models(
        self,
        distance_results,
    ):

        assert set(
            distance_results["distance_matrices"]
        ) == set(MODELS)

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_matrix_shape(
        self,
        distance_results,
        model,
    ):

        sequence_count = len(
            distance_results["sequence_ids"]
        )

        matrix = distance_results[
            "distance_matrices"
        ][model]

        assert matrix.shape == (
            sequence_count,
            sequence_count,
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_matrix_symmetry(
        self,
        distance_results,
        model,
    ):

        matrix = distance_results[
            "distance_matrices"
        ][model]

        assert np.allclose(
            matrix,
            matrix.T,
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_zero_diagonal(
        self,
        distance_results,
        model,
    ):

        matrix = distance_results[
            "distance_matrices"
        ][model]

        assert np.allclose(
            np.diag(matrix),
            0,
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_finite_nonnegative_distances(
        self,
        distance_results,
        model,
    ):

        matrix = distance_results[
            "distance_matrices"
        ][model]

        assert np.isfinite(matrix).all()

        assert np.all(
            matrix >= 0
        )

    def test_unique_pair_count(
        self,
        distance_results,
    ):

        n = len(
            distance_results["sequence_ids"]
        )

        assert len(
            distance_results["pairwise_records"]
        ) == n * (n - 1) // 2

    def test_pairwise_count_consistency(
        self,
        distance_results,
    ):

        for record in distance_results[
            "pairwise_records"
        ]:

            assert (
                record["match_count"]
                + record["mismatch_count"]
                == record["callable_count"]
            )

            assert (
                record["callable_count"]
                + record["excluded_count"]
                == record["alignment_length"]
            )

    def test_p_distance_formula(
        self,
        distance_results,
    ):

        for record in distance_results[
            "pairwise_records"
        ]:

            expected = (
                record["mismatch_count"]
                / record["callable_count"]
            )

            assert record["p_distance"] == pytest.approx(
                expected,
                abs=1e-8,
            )

    def test_jukes_cantor_formula(
        self,
        distance_results,
    ):

        for record in distance_results[
            "pairwise_records"
        ]:

            p = (
                record["mismatch_count"]
                / record["callable_count"]
            )

            expected = -0.75 * np.log1p(
                -4 * p / 3
            )

            assert record["jukes_cantor"] == pytest.approx(
                expected,
                abs=1e-8,
            )

    def test_jukes_cantor_not_smaller(
        self,
        distance_results,
    ):

        p = distance_results[
            "distance_matrices"
        ]["p_distance"]

        jc = distance_results[
            "distance_matrices"
        ]["jukes_cantor"]

        assert np.all(
            jc >= p - 1e-8
        )

    def test_callable_matrix_symmetry(
        self,
        distance_results,
    ):

        for key in (
            "callable_count_matrix",
            "callable_ratio_matrix",
        ):

            matrix = distance_results[key]

            assert np.allclose(
                matrix,
                matrix.T,
            )

    def test_callable_ratio_range(
        self,
        distance_results,
    ):

        matrix = distance_results[
            "callable_ratio_matrix"
        ]

        assert np.all(matrix >= 0)
        assert np.all(matrix <= 1)


# ============================================================
# UPGMA TREE TESTS
# ============================================================


class TestUPGMATrees:

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_rooted_tree(
        self,
        upgma_results,
        model,
    ):

        assert upgma_results[
            "trees"
        ][model].rooted

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_terminal_identifiers(
        self,
        upgma_results,
        model,
    ):

        tree = upgma_results[
            "trees"
        ][model]

        actual = {
            node.name
            for node in tree.get_terminals()
        }

        expected = set(
            upgma_results["sequence_ids"]
        )

        assert actual == expected

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_internal_node_count(
        self,
        upgma_results,
        model,
    ):

        tree = upgma_results[
            "trees"
        ][model]

        n = len(
            tree.get_terminals()
        )

        assert len(
            tree.get_nonterminals()
        ) == n - 1

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_binary_structure(
        self,
        upgma_results,
        model,
    ):

        tree = upgma_results[
            "trees"
        ][model]

        assert all(
            len(node.clades) == 2
            for node in tree.get_nonterminals()
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_ultrametric_property(
        self,
        upgma_results,
        model,
    ):

        tree = upgma_results[
            "trees"
        ][model]

        distances = [
            tree.distance(terminal)
            for terminal in tree.get_terminals()
        ]

        assert np.allclose(
            distances,
            distances[0],
            atol=1e-8,
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_nonnegative_branch_lengths(
        self,
        upgma_results,
        model,
    ):

        tree = upgma_results[
            "trees"
        ][model]

        assert all(
            node.branch_length >= -1e-10
            for node in tree.find_clades()
            if node.branch_length is not None
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_merge_history_count(
        self,
        upgma_results,
        model,
    ):

        n = len(
            upgma_results["sequence_ids"]
        )

        assert len(
            upgma_results["merge_history"][model]
        ) == n - 1


# ============================================================
# NEIGHBOR-JOINING TREE TESTS
# ============================================================


class TestNeighborJoiningTrees:

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_unrooted_tree(
        self,
        nj_results,
        model,
    ):

        assert not nj_results[
            "trees"
        ][model].rooted

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_terminal_identifiers(
        self,
        nj_results,
        model,
    ):

        tree = nj_results[
            "trees"
        ][model]

        assert {
            node.name
            for node in tree.get_terminals()
        } == set(
            nj_results["sequence_ids"]
        )

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_internal_node_count(
        self,
        nj_results,
        model,
    ):

        tree = nj_results[
            "trees"
        ][model]

        assert len(
            tree.get_nonterminals()
        ) == len(
            tree.get_terminals()
        ) - 2

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_central_node_degree(
        self,
        nj_results,
        model,
    ):

        tree = nj_results[
            "trees"
        ][model]

        assert len(
            tree.root.clades
        ) == 3

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_branch_count(
        self,
        nj_results,
        model,
    ):

        tree = nj_results[
            "trees"
        ][model]

        expected = (
            2 * len(tree.get_terminals()) - 3
        )

        actual = len(
            list(tree.find_clades())
        ) - 1

        assert actual == expected

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_joining_operation_count(
        self,
        nj_results,
        model,
    ):

        n = len(
            nj_results["sequence_ids"]
        )

        assert len(
            nj_results["merge_history"][model]
        ) == n - 3

    @pytest.mark.parametrize(
        "model",
        MODELS,
    )
    def test_finite_branch_lengths(
        self,
        nj_results,
        model,
    ):

        tree = nj_results[
            "trees"
        ][model]

        branches = [
            node.branch_length
            for node in tree.find_clades()
            if node.branch_length is not None
        ]

        assert np.isfinite(branches).all()


# ============================================================
# BOOTSTRAP TESTS
# ============================================================


class TestBootstrapAnalysis:

    def test_completed_replicates(
        self,
        bootstrap_results,
    ):

        assert bootstrap_results[
            "completed_replicates"
        ] == TEST_BOOTSTRAP_REPLICATES

    def test_replicate_record_count(
        self,
        bootstrap_results,
    ):

        assert len(
            bootstrap_results["replicate_records"]
        ) == TEST_BOOTSTRAP_REPLICATES

    def test_distance_matrix_count(
        self,
        bootstrap_results,
    ):

        assert bootstrap_results[
            "distance_matrix_count"
        ] == TEST_BOOTSTRAP_REPLICATES * 2

    def test_constructed_tree_count(
        self,
        bootstrap_results,
    ):

        assert bootstrap_results[
            "constructed_tree_count"
        ] == TEST_BOOTSTRAP_REPLICATES * 4

    def test_sampled_column_count(
        self,
        bootstrap_results,
    ):

        for record in bootstrap_results[
            "replicate_records"
        ]:

            assert record["sampled_column_count"] == (
                bootstrap_results["alignment_length"]
            )

    def test_unique_column_ratio_range(
        self,
        bootstrap_results,
    ):

        for record in bootstrap_results[
            "replicate_records"
        ]:

            assert 0 < record["unique_column_ratio"] <= 1

    def test_bootstrap_support_range(
        self,
        bootstrap_results,
    ):

        for record in bootstrap_results[
            "support_records"
        ]:

            assert 0 <= record["bootstrap_support"] <= 100

    def test_bootstrap_support_formula(
        self,
        bootstrap_results,
    ):

        for record in bootstrap_results[
            "support_records"
        ]:

            expected = (
                record["observed_count"]
                / record["replicate_count"]
                * 100
            )

            assert record["bootstrap_support"] == pytest.approx(
                expected
            )

    def test_bootstrap_tree_terminal_sets(
        self,
        bootstrap_results,
    ):

        expected = set(
            bootstrap_results["sequence_ids"]
        )

        for method_trees in bootstrap_results[
            "trees"
        ].values():

            for tree in method_trees.values():

                actual = {
                    terminal.name
                    for terminal in tree.get_terminals()
                }

                assert actual == expected

    def test_reproducible_bootstrap(
        self,
        phylogenetic_data,
        upgma_results,
        nj_results,
        bootstrap_results,
    ):

        repeated = analyze_bootstrap(
            phylogenetic_data,
            upgma_results,
            nj_results,
            replicate_count=TEST_BOOTSTRAP_REPLICATES,
            seed=42,
        )

        def support_mapping(results):

            return {
                (
                    record["method"],
                    record["distance_model"],
                    record["split_id"],
                ): record["bootstrap_support"]

                for record in results[
                    "support_records"
                ]
            }

        assert support_mapping(
            repeated
        ) == support_mapping(
            bootstrap_results
        )


# ============================================================
# TREE COMPARISON TESTS
# ============================================================


class TestTreeComparison:

    def test_tree_count(
        self,
        comparison_results,
    ):

        assert len(
            comparison_results["tree_ids"]
        ) == 4

    def test_pairwise_comparison_count(
        self,
        comparison_results,
    ):

        n = len(
            comparison_results["tree_ids"]
        )

        assert len(
            comparison_results["comparison_records"]
        ) == n * (n - 1) // 2

    def test_rf_distance_formula(
        self,
        comparison_results,
    ):

        for record in comparison_results[
            "comparison_records"
        ]:

            expected = (
                record["unique_split_count_a"]
                + record["unique_split_count_b"]
            )

            assert record["rf_distance"] == expected

    def test_normalized_rf_range(
        self,
        comparison_results,
    ):

        for record in comparison_results[
            "comparison_records"
        ]:

            assert 0 <= record["normalized_rf"] <= 1

    def test_jaccard_similarity_range(
        self,
        comparison_results,
    ):

        for record in comparison_results[
            "comparison_records"
        ]:

            assert 0 <= record["jaccard_similarity"] <= 1

    @pytest.mark.parametrize(
        "matrix_name",
        [
            "rf_matrix",
            "normalized_rf_matrix",
            "topology_similarity_matrix",
        ],
    )
    def test_comparison_matrix_symmetry(
        self,
        comparison_results,
        matrix_name,
    ):

        matrix = comparison_results[
            matrix_name
        ]

        assert np.allclose(
            matrix,
            matrix.T,
        )

    def test_rf_matrix_diagonal(
        self,
        comparison_results,
    ):

        assert np.allclose(
            np.diag(comparison_results["rf_matrix"]),
            0,
        )

    def test_similarity_matrix_diagonal(
        self,
        comparison_results,
    ):

        assert np.allclose(
            np.diag(
                comparison_results[
                    "topology_similarity_matrix"
                ]
            ),
            1,
        )

    def test_patristic_matrix_shape_and_symmetry(
        self,
        comparison_results,
    ):

        n = len(
            comparison_results["sequence_ids"]
        )

        for matrix in comparison_results[
            "patristic_matrices"
        ].values():

            assert matrix.shape == (n, n)

            assert np.allclose(
                matrix,
                matrix.T,
            )

            assert np.allclose(
                np.diag(matrix),
                0,
            )

    def test_tree_fit_record_count(
        self,
        comparison_results,
    ):

        assert len(
            comparison_results["tree_fit_records"]
        ) == len(
            comparison_results["tree_ids"]
        )

    def test_nonnegative_fit_errors(
        self,
        comparison_results,
    ):

        for record in comparison_results[
            "tree_fit_records"
        ]:

            assert record["rmse"] >= 0

            assert record["mae"] >= 0


# ============================================================
# STATISTICS TESTS
# ============================================================


class TestPhylogeneticStatistics:

    def test_descriptive_statistics(self):

        results = calculate_descriptive_statistics(
            [1, 2, 3, 4, 5]
        )

        assert results["count"] == 5
        assert results["minimum"] == 1
        assert results["maximum"] == 5
        assert results["mean"] == 3
        assert results["median"] == 3

        assert results[
            "standard_deviation"
        ] == pytest.approx(
            np.sqrt(2)
        )

    def test_empty_statistics(self):

        results = calculate_descriptive_statistics(
            []
        )

        assert results["count"] == 0

        assert results["mean"] is None

    def test_nonfinite_values_rejected(self):

        with pytest.raises(ValueError):

            calculate_descriptive_statistics(
                [1, np.nan]
            )

    def test_reference_distance_record_count(
        self,
        statistics_results,
        phylogenetic_data,
    ):

        expected = (
            len(phylogenetic_data["query_sequences"])
            * len(MODELS)
        )

        assert len(
            statistics_results["reference_distance_records"]
        ) == expected

    def test_variant_pair_count_consistency(
        self,
        statistics_results,
    ):

        unique_pairs = statistics_results[
            "summary"
        ]["unique_pair_count"]

        for summary in statistics_results[
            "model_summaries"
        ]:

            assert (
                summary["within_variant_pair_count"]
                + summary["between_variant_pair_count"]
            ) == unique_pairs

    def test_tree_statistics_count(
        self,
        statistics_results,
    ):

        assert len(
            statistics_results["tree_statistics_records"]
        ) == 4

    def test_model_summary_count(
        self,
        statistics_results,
    ):

        assert len(
            statistics_results["model_summaries"]
        ) == len(MODELS)

    def test_bootstrap_replication_consistency(
        self,
        statistics_results,
    ):

        assert statistics_results[
            "summary"
        ]["bootstrap_replicates"] == (
            TEST_BOOTSTRAP_REPLICATES
        )


# ============================================================
# EXPORTER TESTS
# ============================================================


class TestPhylogeneticExporter:

    def test_numpy_serialization(self):

        data = {
            "array": np.array([1, 2, 3]),
            "integer": np.int64(5),
            "float": np.float64(0.25),
        }

        result = exporter.make_json_serializable(
            data
        )

        assert result == {
            "array": [1, 2, 3],
            "integer": 5,
            "float": 0.25,
        }

    def test_csv_export(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            exporter,
            "BASE_DIR",
            tmp_path,
        )

        path = tmp_path / "records.csv"

        result = exporter.export_records(
            [
                {"name": "A", "value": 1},
                {"name": "B", "value": 2},
            ],
            path,
            "test",
        )

        assert path.is_file()

        assert result["row_count"] == 2

        dataframe = pd.read_csv(path)

        assert dataframe["value"].tolist() == [1, 2]

    def test_matrix_export(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            exporter,
            "BASE_DIR",
            tmp_path,
        )

        matrix = np.array([
            [0.0, 0.1],
            [0.1, 0.0],
        ])

        path = tmp_path / "matrix.csv"

        exporter.export_matrix(
            matrix,
            ["A", "B"],
            path,
            "test",
        )

        loaded = pd.read_csv(
            path,
            index_col=0,
        )

        assert np.allclose(
            loaded.values,
            matrix,
        )

    def test_invalid_matrix_shape_rejected(
        self,
        tmp_path,
    ):

        with pytest.raises(ValueError):

            exporter.export_matrix(
                np.zeros((2, 3)),
                ["A", "B"],
                tmp_path / "invalid.csv",
                "test",
            )

    def test_json_export(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            exporter,
            "BASE_DIR",
            tmp_path,
        )

        path = tmp_path / "summary.json"

        exporter.export_json(
            {"count": 10},
            path,
            "test",
        )

        loaded = json.loads(
            path.read_text(
                encoding="utf-8"
            )
        )

        assert loaded["count"] == 10

    def test_newick_bootstrap_export(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            exporter,
            "BASE_DIR",
            tmp_path,
        )

        monkeypatch.setattr(
            exporter,
            "PHYLOGENETIC_TREES_DIR",
            tmp_path,
        )

        tree = Phylo.read(
            StringIO(
                "((A:0.1,B:0.1)90:0.2,C:0.3);"
            ),
            "newick",
        )

        record = exporter.export_newick_tree(
            tree,
            "test_tree",
            "upgma",
            "p_distance",
            bootstrap_supported=True,
        )

        path = tmp_path / record["filename"]

        assert path.is_file()

        loaded = Phylo.read(
            str(path),
            "newick",
        )

        assert len(
            loaded.get_terminals()
        ) == 3

        supports = [
            node.confidence
            for node in loaded.get_nonterminals()
            if node.confidence is not None
        ]

        assert 90 in supports


# ============================================================
# VISUALIZER TESTS
# ============================================================


class TestPhylogeneticVisualizer:

    def test_bar_chart_creation(self):

        figure = visualizer.create_bar_chart(
            ["A", "B"],
            [1, 2],
            "Test Chart",
            "Value",
        )

        assert len(figure.axes) >= 1

        visualizer.plt.close(figure)

    def test_heatmap_creation(self):

        figure = visualizer.create_heatmap(
            [[0, 1], [1, 0]],
            ["A", "B"],
            ["A", "B"],
            "Test Heatmap",
            "Distance",
            annotate=True,
        )

        assert len(figure.axes) >= 1

        visualizer.plt.close(figure)

    def test_visual_table_creation(self):

        figure = visualizer.create_visual_table(
            pd.DataFrame({
                "Metric": ["Count"],
                "Value": [10],
            }),
            "Test Table",
        )

        assert len(figure.axes) >= 1

        visualizer.plt.close(figure)

    def test_flow_diagram_creation(self):

        figure = visualizer.create_flow_diagram(
            "Test Diagram",
            ["Input", "Processing", "Output"],
        )

        assert len(figure.axes) >= 1

        visualizer.plt.close(figure)

    def test_figure_export_and_manifest(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            visualizer,
            "BASE_DIR",
            tmp_path,
        )

        monkeypatch.setattr(
            visualizer,
            "PHYLOGENETIC_FIGURE_SUBDIRS",
            {"test": tmp_path},
        )

        monkeypatch.setattr(
            visualizer,
            "PHYLOGENETIC_FIGURE_DPI",
            72,
        )

        manifest_path = (
            tmp_path / "figure_manifest.json"
        )

        monkeypatch.setattr(
            visualizer,
            "PHYLOGENETIC_FIGURE_MANIFEST",
            manifest_path,
        )

        figure = visualizer.create_bar_chart(
            ["A", "B"],
            [1, 2],
            "Test Chart",
            "Value",
        )

        figure_exporter = visualizer.FigureExporter()

        figure_exporter.save(
            figure,
            "test",
            "test_chart",
            "Test Chart",
        )

        manifest = figure_exporter.create_manifest()

        assert manifest_path.is_file()

        assert manifest["summary"]["total_figures"] == 1

        image_path = (
            tmp_path
            / manifest["figures"][0]["filename"]
        )

        with Image.open(image_path) as image:

            image.verify()


# ============================================================
# REPORTER TESTS
# ============================================================


class TestPhylogeneticReporter:

    def test_metric_formatting(self):

        content = reporter.format_metrics({
            "Total genomes": 26
        })

        assert "Total genomes" in content
        assert "26" in content

    def test_section_creation(self):

        section = reporter.create_section(
            "TEST SECTION",
            "Test content",
        )

        assert "TEST SECTION" in section

        assert "Test content" in section

    def test_report_creation(self):

        content = reporter.create_report(
            "TEST REPORT",
            [
                reporter.create_section(
                    "RESULTS",
                    "Success",
                )
            ],
        )

        assert "TEST REPORT" in content
        assert "RESULTS" in content
        assert "Success" in content

    def test_report_file_creation(
        self,
        tmp_path,
        monkeypatch,
    ):

        monkeypatch.setattr(
            reporter,
            "BASE_DIR",
            tmp_path,
        )

        monkeypatch.setattr(
            reporter,
            "PHYLOGENETIC_REPORTS_DIR",
            tmp_path,
        )

        record = reporter.write_report(
            "test_report.txt",
            "Test report content",
            "test",
        )

        assert (
            tmp_path / record["filename"]
        ).is_file()

        assert record["size_bytes"] > 0


# ============================================================
# PIPELINE TESTS
# ============================================================


class TestPhylogeneticPipeline:

    def test_successful_step_execution(self):

        records = []

        logger = logging.getLogger(
            "pipeline_test_success"
        )

        result = pipeline.execute_step(
            1,
            "Test Step",
            lambda: 42,
            records,
            logger,
        )

        assert result == 42

        assert records[0]["status"] == "PASSED"

        assert records[0]["duration_seconds"] >= 0

    def test_failed_step_execution(self):

        records = []

        logger = logging.getLogger(
            "pipeline_test_failure"
        )

        def failing_operation():

            raise ValueError(
                "Intentional test failure"
            )

        with pytest.raises(ValueError):

            pipeline.execute_step(
                1,
                "Failing Test Step",
                failing_operation,
                records,
                logger,
            )

        assert records[0]["status"] == "FAILED"

        assert records[0]["error_type"] == "ValueError"

    def test_unexecuted_steps(self):

        records = [{
            "step_number": 1,
            "status": "FAILED",
        }]

        pipeline.append_unexecuted_steps(
            records
        )

        assert len(records) == len(
            pipeline.PIPELINE_STEPS
        )

        assert all(
            record["status"] == "NOT_RUN"
            for record in records[1:]
        )

    def test_successful_pipeline_summary(self):

        records = [
            {
                "step_number": index,
                "status": "PASSED",
            }

            for index in range(
                1,
                len(pipeline.PIPELINE_STEPS) + 1,
            )
        ]

        summary = pipeline.build_pipeline_summary(
            records,
            datetime.now().astimezone(),
            1.0,
            {},
            {},
        )

        assert summary["status"] == "SUCCESS"

        assert summary["failed_steps"] == 0

    def test_failed_pipeline_summary(self):

        records = [{
            "step_number": 1,
            "status": "FAILED",
        }]

        pipeline.append_unexecuted_steps(
            records
        )

        summary = pipeline.build_pipeline_summary(
            records,
            datetime.now().astimezone(),
            1.0,
            {},
            {},
            error=ValueError("Test failure"),
        )

        assert summary["status"] == "FAILED"

        assert summary["failed_steps"] == 1


# ============================================================
# GENERATED OUTPUT INTEGRATION TESTS
# ============================================================


@pytest.fixture(scope="module")
def completed_pipeline_summary():

    if not PHYLOGENETIC_PIPELINE_SUMMARY.exists():

        pytest.skip(
            "Run the phylogenetic pipeline before output checks."
        )

    return json.loads(
        PHYLOGENETIC_PIPELINE_SUMMARY.read_text(
            encoding="utf-8"
        )
    )


class TestGeneratedPhylogeneticOutputs:

    def test_pipeline_completed_successfully(
        self,
        completed_pipeline_summary,
    ):

        assert completed_pipeline_summary[
            "status"
        ] == "SUCCESS"

        assert completed_pipeline_summary[
            "failed_steps"
        ] == 0

        assert completed_pipeline_summary[
            "not_run_steps"
        ] == 0

    def test_pipeline_log_exists(
        self,
        completed_pipeline_summary,
    ):

        assert PHYLOGENETIC_PIPELINE_LOG.is_file()

        assert PHYLOGENETIC_PIPELINE_LOG.stat().st_size > 0

    def test_export_manifest_consistency(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_EXPORT_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        assert len(
            manifest["files"]
        ) + 1 == manifest[
            "summary"
        ]["exported_file_count"]

        assert manifest[
            "summary"
        ]["exported_file_count"] == (
            completed_pipeline_summary[
                "output_summary"
            ]["total_exported_files"]
        )

    def test_exported_files_exist(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_EXPORT_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        for record in manifest["files"]:

            path = PROJECT_ROOT / record["path"]

            assert path.is_file()

            assert path.stat().st_size == record[
                "size_bytes"
            ]

    def test_exported_newick_files_readable(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_EXPORT_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        for record in manifest["files"]:

            if record["file_type"] != "newick":
                continue

            tree = Phylo.read(
                str(PROJECT_ROOT / record["path"]),
                "newick",
            )

            assert len(
                tree.get_terminals()
            ) == record["terminal_count"]

            if record["bootstrap_supported"]:

                support_count = sum(
                    node.confidence is not None
                    for node in tree.get_nonterminals()
                )

                assert support_count == record[
                    "support_count"
                ]

    def test_figure_manifest_consistency(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_FIGURE_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        assert len(
            manifest["figures"]
        ) == manifest[
            "summary"
        ]["total_figures"]

        assert manifest[
            "summary"
        ]["total_figures"] == (
            completed_pipeline_summary[
                "output_summary"
            ]["total_figures"]
        )

    def test_generated_png_files_valid(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_FIGURE_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        for record in manifest["figures"]:

            path = PROJECT_ROOT / record["path"]

            assert path.is_file()

            assert path.stat().st_size == record[
                "size_bytes"
            ]

            with Image.open(path) as image:

                assert image.format == "PNG"

                assert image.width > 0
                assert image.height > 0

                image.verify()

    def test_report_manifest_consistency(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_REPORT_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        assert len(
            manifest["reports"]
        ) == manifest[
            "summary"
        ]["text_report_count"]

    def test_generated_reports_readable(
        self,
        completed_pipeline_summary,
    ):

        manifest = json.loads(
            PHYLOGENETIC_REPORT_MANIFEST.read_text(
                encoding="utf-8"
            )
        )

        for record in manifest["reports"]:

            path = PROJECT_ROOT / record["path"]

            assert path.is_file()

            content = path.read_text(
                encoding="utf-8"
            )

            assert content.strip()

            assert len(
                content.splitlines()
            ) == record["line_count"]

            assert path.stat().st_size == record[
                "size_bytes"
            ]


# ============================================================
# TEST EXECUTION AND REPORT GENERATION
# ============================================================


def main():
    """Execute pytest and save its complete output."""

    PHYLOGENETIC_TEST_REPORT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    command = [
        sys.executable,
        "-m",
        "pytest",
        str(Path(__file__).resolve()),
        "-v",
        "--color=no",
    ]

    environment = os.environ.copy()

    environment["PYTHONIOENCODING"] = "utf-8"
    environment["PYTHONUNBUFFERED"] = "1"

    print("\nPHYLOGENETIC UNIT AND INTEGRATION TESTING")
    print("=" * 75)

    with PHYLOGENETIC_TEST_REPORT.open(
        "w",
        encoding="utf-8",
    ) as report_file:

        report_file.write(
            "PHYLOGENETIC TESTING REPORT\n"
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
            bufsize=1,
        ) as process:

            for line in process.stdout:

                print(
                    line,
                    end="",
                    flush=True,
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
            f"Testing status: {status}\n"
        )

    print("\n" + "=" * 75)

    print(
        f"Testing status: {status}"
    )

    print(
        f"Report saved: "
        f"{PHYLOGENETIC_TEST_REPORT}"
    )

    return exit_code


if __name__ == "__main__":

    sys.exit(main())