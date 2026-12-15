
"""Calculate sequence-level and variant-level alignment statistics."""

import math

import pandas as pd

from src.config import VARIANTS

from src.alignment.global_alignment import (
    run_global_alignment_analysis
)

from src.alignment.local_alignment import (
    run_local_alignment_analysis
)

from src.alignment.dot_plot_analysis import (
    run_dot_plot_analysis
)


def get_variant_name(sequence_id):
    """Identify the variant from a standardized sequence ID."""

    prefix = sequence_id.split("_", 1)[0].lower()

    variant_lookup = {
        variant.lower(): variant
        for variant in VARIANTS
    }

    if prefix not in variant_lookup:
        raise ValueError(
            f"Unknown variant for sequence: {sequence_id}"
        )

    return variant_lookup[prefix]


def index_analysis_results(analysis):
    """Index analysis results by unique sequence identifiers."""

    if not analysis["passed"]:
        raise ValueError("Alignment analysis failed.")

    results = analysis["results"]

    if not results:
        raise ValueError("No analysis results found.")

    indexed_results = {}

    for result in results:

        sequence_id = result["sequence_id"]

        if sequence_id in indexed_results:
            raise ValueError(
                f"Duplicate sequence ID: {sequence_id}"
            )

        if not result["passed"]:
            raise ValueError(
                f"Failed comparison: {sequence_id}"
            )

        indexed_results[sequence_id] = result

    if len(indexed_results) != analysis["comparison_count"]:
        raise ValueError(
            "Analysis comparison count mismatch."
        )

    return indexed_results


def calculate_sequence_statistics(
    global_analysis,
    local_analysis,
    dot_plot_analysis
):
    """Combine all analysis results at the sequence level."""

    global_results = index_analysis_results(
        global_analysis
    )

    local_results = index_analysis_results(
        local_analysis
    )

    dot_plot_results = index_analysis_results(
        dot_plot_analysis
    )

    if not (
        set(global_results)
        == set(local_results)
        == set(dot_plot_results)
    ):
        raise ValueError(
            "Sequence IDs differ between analyses."
        )

    reference_ids = {
        global_analysis["reference_id"],
        local_analysis["reference_id"],
        dot_plot_analysis["reference_id"]
    }

    if len(reference_ids) != 1:
        raise ValueError(
            "Reference IDs differ between analyses."
        )

    region_names = {
        global_analysis["region_name"],
        local_analysis["region_name"],
        dot_plot_analysis["region_name"]
    }

    if len(region_names) != 1:
        raise ValueError(
            "Genomic regions differ between analyses."
        )

    rows = []

    for sequence_id, nw in global_results.items():

        sw = local_results[sequence_id]
        dp = dot_plot_results[sequence_id]

        variant = get_variant_name(sequence_id)

        if not (
            nw["reference_length"]
            == sw["reference_length"]
            == dp["sequence_a_length"]
        ):
            raise ValueError(
                f"Reference length mismatch: {sequence_id}"
            )

        if not (
            nw["query_length"]
            == sw["query_length"]
            == dp["sequence_b_length"]
        ):
            raise ValueError(
                f"Query length mismatch: {sequence_id}"
            )

        rows.append({
            "Sequence_ID": sequence_id,
            "Variant": variant,
            "Reference_ID": nw["reference_id"],
            "Region": nw["region_name"],

            "Reference_Length": nw["reference_length"],
            "Query_Length": nw["query_length"],

            # Needleman-Wunsch statistics
            "NW_Score": nw["alignment_score"],
            "NW_Alignment_Length": nw["alignment_length"],
            "NW_Matches": nw["matches"],
            "NW_Mismatches": nw["mismatches"],
            "NW_Insertions": nw["insertions"],
            "NW_Deletions": nw["deletions"],
            "NW_Gaps": nw["gaps"],
            "NW_Ambiguous": nw["ambiguous_positions"],
            "NW_Identity": nw["sequence_identity"],
            "NW_Execution_Time": nw["execution_time"],

            # Smith-Waterman statistics
            "SW_Score": sw["alignment_score"],
            "SW_Alignment_Length": sw["alignment_length"],
            "SW_Matches": sw["matches"],
            "SW_Mismatches": sw["mismatches"],
            "SW_Insertions": sw["insertions"],
            "SW_Deletions": sw["deletions"],
            "SW_Gaps": sw["gaps"],
            "SW_Ambiguous": sw["ambiguous_positions"],
            "SW_Identity": sw["sequence_identity"],
            "SW_Reference_Coverage": sw["reference_coverage"],
            "SW_Query_Coverage": sw["query_coverage"],
            "SW_Execution_Time": sw["execution_time"],

            # Dot plot statistics
            "DP_Kmer_Size": dp["kmer_size"],
            "DP_Valid_Reference_Kmers": dp["valid_kmers_a"],
            "DP_Valid_Query_Kmers": dp["valid_kmers_b"],
            "DP_Unique_Shared_Kmers": dp["unique_shared_kmers"],
            "DP_Total_Matches": dp["total_matches"],
            "DP_Diagonal_Matches": dp["diagonal_matches"],
            "DP_Off_Diagonal_Matches": dp["off_diagonal_matches"],
            "DP_Comparable_Windows": dp["comparable_windows"],
            "DP_Diagonal_Rate": dp["diagonal_match_percentage"],
            "DP_Execution_Time": dp["execution_time"],

            # Algorithm comparison
            "Score_Difference": (
                sw["alignment_score"]
                - nw["alignment_score"]
            )
        })

    return pd.DataFrame(rows)


def calculate_variant_statistics(sequence_statistics):
    """Aggregate sequence statistics by variant."""

    variant_statistics = (
        sequence_statistics
        .groupby("Variant", sort=False)
        .agg(
            Genome_Count=("Sequence_ID", "count"),

            # Needleman-Wunsch
            NW_Mean_Score=("NW_Score", "mean"),
            NW_Min_Score=("NW_Score", "min"),
            NW_Max_Score=("NW_Score", "max"),
            NW_Std_Score=("NW_Score", "std"),

            NW_Mean_Identity=("NW_Identity", "mean"),
            NW_Min_Identity=("NW_Identity", "min"),
            NW_Max_Identity=("NW_Identity", "max"),
            NW_Std_Identity=("NW_Identity", "std"),

            NW_Total_Mismatches=("NW_Mismatches", "sum"),
            NW_Mean_Mismatches=("NW_Mismatches", "mean"),
            NW_Total_Insertions=("NW_Insertions", "sum"),
            NW_Total_Deletions=("NW_Deletions", "sum"),
            NW_Total_Ambiguous=("NW_Ambiguous", "sum"),

            NW_Mean_Time=("NW_Execution_Time", "mean"),

            # Smith-Waterman
            SW_Mean_Score=("SW_Score", "mean"),
            SW_Min_Score=("SW_Score", "min"),
            SW_Max_Score=("SW_Score", "max"),
            SW_Std_Score=("SW_Score", "std"),

            SW_Mean_Identity=("SW_Identity", "mean"),
            SW_Min_Identity=("SW_Identity", "min"),
            SW_Max_Identity=("SW_Identity", "max"),
            SW_Std_Identity=("SW_Identity", "std"),

            SW_Total_Mismatches=("SW_Mismatches", "sum"),
            SW_Mean_Mismatches=("SW_Mismatches", "mean"),
            SW_Total_Insertions=("SW_Insertions", "sum"),
            SW_Total_Deletions=("SW_Deletions", "sum"),
            SW_Total_Ambiguous=("SW_Ambiguous", "sum"),

            SW_Mean_Reference_Coverage=(
                "SW_Reference_Coverage", "mean"
            ),

            SW_Mean_Query_Coverage=(
                "SW_Query_Coverage", "mean"
            ),

            SW_Mean_Time=("SW_Execution_Time", "mean"),

            # Dot plot
            DP_Mean_Rate=("DP_Diagonal_Rate", "mean"),
            DP_Min_Rate=("DP_Diagonal_Rate", "min"),
            DP_Max_Rate=("DP_Diagonal_Rate", "max"),
            DP_Std_Rate=("DP_Diagonal_Rate", "std"),

            DP_Total_Matches=("DP_Total_Matches", "sum"),

            DP_Total_Diagonal=(
                "DP_Diagonal_Matches", "sum"
            ),

            DP_Total_Off_Diagonal=(
                "DP_Off_Diagonal_Matches", "sum"
            ),

            DP_Total_Comparable=(
                "DP_Comparable_Windows", "sum"
            ),

            DP_Mean_Time=("DP_Execution_Time", "mean"),

            Mean_Score_Difference=(
                "Score_Difference", "mean"
            )
        )
        .reset_index()
    )

    return variant_statistics


def calculate_overall_statistics(sequence_statistics):
    """Calculate overall statistics across all query genomes."""

    return {
        "total_comparisons": len(sequence_statistics),

        "variant_count": (
            sequence_statistics["Variant"].nunique()
        ),

        "mean_nw_score": (
            sequence_statistics["NW_Score"].mean()
        ),

        "mean_sw_score": (
            sequence_statistics["SW_Score"].mean()
        ),

        "mean_nw_identity": (
            sequence_statistics["NW_Identity"].mean()
        ),

        "mean_sw_identity": (
            sequence_statistics["SW_Identity"].mean()
        ),

        "mean_dot_plot_rate": (
            sequence_statistics["DP_Diagonal_Rate"].mean()
        ),

        "total_nw_mismatches": int(
            sequence_statistics["NW_Mismatches"].sum()
        ),

        "total_sw_mismatches": int(
            sequence_statistics["SW_Mismatches"].sum()
        ),

        "total_dot_plot_matches": int(
            sequence_statistics["DP_Total_Matches"].sum()
        ),

        "mean_reference_coverage": (
            sequence_statistics["SW_Reference_Coverage"].mean()
        ),

        "mean_query_coverage": (
            sequence_statistics["SW_Query_Coverage"].mean()
        ),

        "equal_score_count": int(
            (sequence_statistics["Score_Difference"] == 0).sum()
        ),

        "higher_local_score_count": int(
            (sequence_statistics["Score_Difference"] > 0).sum()
        ),

        "total_nw_time": (
            sequence_statistics["NW_Execution_Time"].sum()
        ),

        "total_sw_time": (
            sequence_statistics["SW_Execution_Time"].sum()
        ),

        "total_dot_plot_time": (
            sequence_statistics["DP_Execution_Time"].sum()
        )
    }


def validate_alignment_statistics(
    sequence_statistics,
    variant_statistics,
    overall_statistics
):
    """Validate sequence-level and aggregated statistics."""

    if sequence_statistics.empty:
        raise ValueError(
            "Sequence statistics are empty."
        )

    if variant_statistics.empty:
        raise ValueError(
            "Variant statistics are empty."
        )

    if sequence_statistics["Sequence_ID"].duplicated().any():
        raise ValueError(
            "Duplicate sequence IDs detected."
        )

    if variant_statistics["Variant"].duplicated().any():
        raise ValueError(
            "Duplicate variant groups detected."
        )

    if set(sequence_statistics["Variant"]) != set(VARIANTS):
        raise ValueError(
            "Expected variant groups do not match."
        )

    total_genomes = int(
        variant_statistics["Genome_Count"].sum()
    )

    if total_genomes != len(sequence_statistics):
        raise ValueError(
            "Variant genome count mismatch."
        )

    if overall_statistics["total_comparisons"] != total_genomes:
        raise ValueError(
            "Overall comparison count mismatch."
        )

    # Local alignment must not score below global alignment
    if (sequence_statistics["Score_Difference"] < 0).any():
        raise ValueError(
            "Local alignment score is below global score."
        )

    percentage_columns = [
        "NW_Identity",
        "SW_Identity",
        "SW_Reference_Coverage",
        "SW_Query_Coverage",
        "DP_Diagonal_Rate"
    ]

    for column in percentage_columns:

        values = sequence_statistics[column].dropna()

        if not values.between(0, 100).all():
            raise ValueError(
                f"Invalid percentage values: {column}"
            )

    # Validate dot plot match accounting
    expected_matches = (
        sequence_statistics["DP_Diagonal_Matches"]
        + sequence_statistics["DP_Off_Diagonal_Matches"]
    )

    if not (
        expected_matches
        == sequence_statistics["DP_Total_Matches"]
    ).all():
        raise ValueError(
            "Dot plot match accounting mismatch."
        )

    # Validate aggregated totals
    total_metrics = [
        ("NW_Mismatches", "NW_Total_Mismatches"),
        ("SW_Mismatches", "SW_Total_Mismatches"),
        ("NW_Insertions", "NW_Total_Insertions"),
        ("SW_Insertions", "SW_Total_Insertions"),
        ("NW_Deletions", "NW_Total_Deletions"),
        ("SW_Deletions", "SW_Total_Deletions"),
        ("NW_Ambiguous", "NW_Total_Ambiguous"),
        ("SW_Ambiguous", "SW_Total_Ambiguous"),
        ("DP_Total_Matches", "DP_Total_Matches"),
        ("DP_Diagonal_Matches", "DP_Total_Diagonal"),
        ("DP_Off_Diagonal_Matches", "DP_Total_Off_Diagonal"),
        ("DP_Comparable_Windows", "DP_Total_Comparable")
    ]

    for sequence_column, variant_column in total_metrics:

        sequence_total = sequence_statistics[
            sequence_column
        ].sum()

        variant_total = variant_statistics[
            variant_column
        ].sum()

        if sequence_total != variant_total:
            raise ValueError(
                f"Aggregated total mismatch: {sequence_column}"
            )

    # Independently validate variant-level means
    mean_metrics = [
        ("NW_Score", "NW_Mean_Score"),
        ("SW_Score", "SW_Mean_Score"),
        ("NW_Identity", "NW_Mean_Identity"),
        ("SW_Identity", "SW_Mean_Identity"),
        ("DP_Diagonal_Rate", "DP_Mean_Rate")
    ]

    for _, variant_row in variant_statistics.iterrows():

        variant = variant_row["Variant"]

        group = sequence_statistics[
            sequence_statistics["Variant"] == variant
        ]

        if len(group) != variant_row["Genome_Count"]:
            raise ValueError(
                f"Genome count mismatch: {variant}"
            )

        for sequence_column, variant_column in mean_metrics:

            values = group[sequence_column].dropna()

            expected_mean = (
                math.fsum(values) / len(values)
                if len(values) > 0
                else float("nan")
            )

            actual_mean = variant_row[variant_column]

            if pd.isna(expected_mean) and pd.isna(actual_mean):
                continue

            if not math.isclose(
                expected_mean,
                actual_mean,
                rel_tol=0,
                abs_tol=1e-8
            ):
                raise ValueError(
                    f"Variant mean mismatch: "
                    f"{variant}, {variant_column}"
                )

    return True


def run_alignment_statistics(
    global_analysis=None,
    local_analysis=None,
    dot_plot_analysis=None
):
    """Calculate and validate all alignment statistics."""

    if global_analysis is None:
        global_analysis = run_global_alignment_analysis()

    if local_analysis is None:
        local_analysis = run_local_alignment_analysis()

    if dot_plot_analysis is None:
        dot_plot_analysis = run_dot_plot_analysis()

    sequence_statistics = calculate_sequence_statistics(
        global_analysis,
        local_analysis,
        dot_plot_analysis
    )

    variant_statistics = calculate_variant_statistics(
        sequence_statistics
    )

    overall_statistics = calculate_overall_statistics(
        sequence_statistics
    )

    passed = validate_alignment_statistics(
        sequence_statistics,
        variant_statistics,
        overall_statistics
    )

    return {
        "sequence_statistics": sequence_statistics,
        "variant_statistics": variant_statistics,
        "overall_statistics": overall_statistics,
        "passed": passed
    }


def print_alignment_statistics_report(analysis):
    """Print sequence-level and variant-level statistics."""

    sequence_statistics = analysis["sequence_statistics"]
    variant_statistics = analysis["variant_statistics"]
    overall = analysis["overall_statistics"]

    print("\nALIGNMENT STATISTICS")
    print("=" * 110)

    print("\nSEQUENCE-LEVEL STATISTICS")
    print("-" * 110)

    sequence_columns = [
        "Sequence_ID",
        "NW_Score",
        "SW_Score",
        "NW_Identity",
        "SW_Identity",
        "DP_Diagonal_Rate",
        "Score_Difference"
    ]

    print(
        sequence_statistics[sequence_columns].to_string(
            index=False,
            float_format=lambda value: f"{value:.4f}"
        )
    )

    print("\nVARIANT-LEVEL STATISTICS")
    print("-" * 110)

    variant_columns = [
        "Variant",
        "Genome_Count",
        "NW_Mean_Score",
        "SW_Mean_Score",
        "NW_Mean_Identity",
        "SW_Mean_Identity",
        "DP_Mean_Rate"
    ]

    print(
        variant_statistics[variant_columns].to_string(
            index=False,
            float_format=lambda value: f"{value:.4f}"
        )
    )

    print("\nVARIANT-LEVEL MUTATION STATISTICS")
    print("-" * 110)

    mutation_columns = [
        "Variant",
        "NW_Total_Mismatches",
        "NW_Total_Insertions",
        "NW_Total_Deletions",
        "NW_Total_Ambiguous"
    ]

    print(
        variant_statistics[mutation_columns].to_string(
            index=False
        )
    )

    print("\nOVERALL ALIGNMENT SUMMARY")
    print("-" * 110)

    print(
        f"Total comparisons        : "
        f"{overall['total_comparisons']}"
    )

    print(
        f"Variant count            : "
        f"{overall['variant_count']}"
    )

    print(
        f"Mean NW score            : "
        f"{overall['mean_nw_score']:.4f}"
    )

    print(
        f"Mean SW score            : "
        f"{overall['mean_sw_score']:.4f}"
    )

    print(
        f"Mean NW identity         : "
        f"{overall['mean_nw_identity']:.4f}%"
    )

    print(
        f"Mean SW identity         : "
        f"{overall['mean_sw_identity']:.4f}%"
    )

    print(
        f"Mean dot plot rate       : "
        f"{overall['mean_dot_plot_rate']:.4f}%"
    )

    print(
        f"Total NW mismatches      : "
        f"{overall['total_nw_mismatches']}"
    )

    print(
        f"Total SW mismatches      : "
        f"{overall['total_sw_mismatches']}"
    )

    print(
        f"Total dot plot matches   : "
        f"{overall['total_dot_plot_matches']}"
    )

    print(
        f"Mean reference coverage  : "
        f"{overall['mean_reference_coverage']:.4f}%"
    )

    print(
        f"Mean query coverage      : "
        f"{overall['mean_query_coverage']:.4f}%"
    )

    print(
        f"Equal NW/SW scores       : "
        f"{overall['equal_score_count']}"
    )

    print(
        f"Higher local scores      : "
        f"{overall['higher_local_score_count']}"
    )

    print(
        f"Total NW comparison time : "
        f"{overall['total_nw_time']:.4f} seconds"
    )

    print(
        f"Total SW comparison time : "
        f"{overall['total_sw_time']:.4f} seconds"
    )

    print(
        f"Total DP comparison time : "
        f"{overall['total_dot_plot_time']:.4f} seconds"
    )

    print("=" * 110)

    print(
        "Alignment statistics validation: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_alignment_statistics()

        if not analysis["passed"]:
            raise ValueError(
                "Alignment statistics validation failed."
            )

        print_alignment_statistics_report(analysis)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nAlignment statistics failed: {error}")

        raise SystemExit(1)
