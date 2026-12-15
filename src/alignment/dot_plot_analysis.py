
"""Perform reference-based dot plot analysis of genomic regions."""

import time
import math

from src.config import DOT_PLOT_KMER_SIZE

from src.alignment.dot_plot import (
    generate_dot_plot,
    validate_dot_plot
)

from src.alignment.region_extractor import (
    extract_genomic_regions
)


def calculate_dot_plot_summary(results):
    """Calculate aggregated dot plot statistics."""

    if not results:
        raise ValueError("No dot plot results found.")

    match_rates = [
        result["diagonal_match_percentage"]
        for result in results
        if result["diagonal_match_percentage"] is not None
    ]

    return {
        "total_comparisons": len(results),

        "passed_comparisons": sum(
            result["passed"]
            for result in results
        ),

        "total_matches": sum(
            result["total_matches"]
            for result in results
        ),

        "total_diagonal_matches": sum(
            result["diagonal_matches"]
            for result in results
        ),

        "total_off_diagonal_matches": sum(
            result["off_diagonal_matches"]
            for result in results
        ),

        "total_comparable_windows": sum(
            result["comparable_windows"]
            for result in results
        ),

        "minimum_diagonal_rate": (
            min(match_rates)
            if match_rates else None
        ),

        "maximum_diagonal_rate": (
            max(match_rates)
            if match_rates else None
        ),

        "mean_diagonal_rate": (
            sum(match_rates) / len(match_rates)
            if match_rates else None
        )
    }


def validate_dot_plot_summary(analysis):
    """Independently validate aggregated dot plot statistics."""

    results = analysis["results"]
    summary = analysis["summary"]

    if not results:
        raise ValueError("No dot plot results found.")

    if analysis["comparison_count"] != len(results):
        raise ValueError("Comparison count mismatch.")

    if not all(result["passed"] for result in results):
        raise ValueError("Failed dot plot comparison detected.")

    total_matches = 0
    total_diagonal = 0
    total_off_diagonal = 0
    total_comparable = 0

    calculated_rates = []

    for result in results:

        sequence_id = result["sequence_id"]

        x = result["x_coordinates"]
        y = result["y_coordinates"]

        if len(x) != len(y):
            raise ValueError(
                f"Coordinate count mismatch: {sequence_id}"
            )

        # Recalculate counts directly from coordinates
        matches = len(x)

        diagonal = int(
            (x == y).sum()
        )

        off_diagonal = matches - diagonal

        if matches != result["total_matches"]:
            raise ValueError(
                f"Total match count mismatch: {sequence_id}"
            )

        if diagonal != result["diagonal_matches"]:
            raise ValueError(
                f"Diagonal match count mismatch: {sequence_id}"
            )

        if off_diagonal != result["off_diagonal_matches"]:
            raise ValueError(
                f"Off-diagonal count mismatch: {sequence_id}"
            )

        comparable = result["comparable_windows"]

        maximum_windows = (
            min(
                result["sequence_a_length"],
                result["sequence_b_length"]
            )
            - result["kmer_size"]
            + 1
        )

        if not 0 <= diagonal <= comparable <= maximum_windows:
            raise ValueError(
                f"Invalid comparable window count: {sequence_id}"
            )

        if comparable > min(
            result["valid_kmers_a"],
            result["valid_kmers_b"]
        ):
            raise ValueError(
                f"Comparable window count exceeds valid k-mers: "
                f"{sequence_id}"
            )

        expected_rate = (
            diagonal / comparable * 100
            if comparable > 0
            else None
        )

        actual_rate = result[
            "diagonal_match_percentage"
        ]

        if expected_rate is None:

            if actual_rate is not None:
                raise ValueError(
                    f"Invalid diagonal rate: {sequence_id}"
                )

        else:

            if actual_rate is None or not math.isclose(
                expected_rate,
                actual_rate,
                rel_tol=0,
                abs_tol=1e-8
            ):
                raise ValueError(
                    f"Diagonal rate mismatch: {sequence_id}"
                )

            calculated_rates.append(expected_rate)

        total_matches += matches
        total_diagonal += diagonal
        total_off_diagonal += off_diagonal
        total_comparable += comparable

    # Validate aggregated integer statistics
    expected_counts = {
        "total_comparisons": len(results),
        "passed_comparisons": sum(
            result["passed"]
            for result in results
        ),
        "total_matches": total_matches,
        "total_diagonal_matches": total_diagonal,
        "total_off_diagonal_matches": total_off_diagonal,
        "total_comparable_windows": total_comparable
    }

    for metric, expected_value in expected_counts.items():

        if summary[metric] != expected_value:

            raise ValueError(
                f"Summary mismatch for {metric}: "
                f"expected {expected_value}, "
                f"received {summary[metric]}"
            )

    # Validate total match accounting
    if total_matches != total_diagonal + total_off_diagonal:

        raise ValueError(
            "Summary match accounting mismatch."
        )

    # Independently calculate rate statistics
    expected_rates = {
        "minimum_diagonal_rate": (
            min(calculated_rates)
            if calculated_rates else None
        ),

        "maximum_diagonal_rate": (
            max(calculated_rates)
            if calculated_rates else None
        ),

        "mean_diagonal_rate": (
            math.fsum(calculated_rates) / len(calculated_rates)
            if calculated_rates else None
        )
    }

    for metric, expected_value in expected_rates.items():

        actual_value = summary[metric]

        if expected_value is None:

            if actual_value is not None:
                raise ValueError(
                    f"Invalid summary value for {metric}."
                )

        elif actual_value is None or not math.isclose(
            expected_value,
            actual_value,
            rel_tol=0,
            abs_tol=1e-8
        ):

            raise ValueError(
                f"Summary rate mismatch for {metric}."
            )

    return True


def run_dot_plot_analysis():
    """Compare every extracted query region with the reference."""

    extraction = extract_genomic_regions()

    reference_sequence = (
        extraction["reference_region"]["sequence"]
    )

    query_regions = [
        region
        for region in extraction["regions"]
        if not region["is_reference"]
    ]

    if not query_regions:
        raise ValueError("No query regions found.")

    results = []

    print("\nDOT PLOT ANALYSIS")
    print("=" * 85)

    print("Method           : K-mer based dot plot")
    print(f"Region           : {extraction['region_name']}")
    print(f"Reference ID     : {extraction['reference_id']}")
    print(f"Reference length : {len(reference_sequence)} bp")
    print(f"Query sequences  : {len(query_regions)}")
    print(f"K-mer size       : {DOT_PLOT_KMER_SIZE}")

    print("\nPAIRWISE COMPARISONS")
    print("-" * 85)

    total_start_time = time.perf_counter()

    for index, region in enumerate(
        query_regions,
        start=1
    ):

        sequence_id = region["sequence_id"]
        query_sequence = region["sequence"]

        start_time = time.perf_counter()

        dot_plot = generate_dot_plot(
            reference_sequence,
            query_sequence,
            kmer_size=DOT_PLOT_KMER_SIZE
        )

        passed = validate_dot_plot(
            reference_sequence,
            query_sequence,
            dot_plot
        )

        elapsed_time = (
            time.perf_counter() - start_time
        )

        results.append({
            "reference_id": extraction["reference_id"],
            "sequence_id": sequence_id,
            "region_name": extraction["region_name"],
            **dot_plot,
            "execution_time": elapsed_time,
            "passed": passed
        })

        match_rate = dot_plot[
            "diagonal_match_percentage"
        ]

        rate_text = (
            f"{match_rate:.4f}%"
            if match_rate is not None
            else "N/A"
        )

        print(
            f"[{index:02d}/{len(query_regions):02d}] "
            f"{sequence_id:<35} "
            f"Rate: {rate_text:>9} "
            f"Time: {elapsed_time:.4f}s "
            f"{'PASS' if passed else 'FAIL'}"
        )

    # Calculate summary statistics
    summary = calculate_dot_plot_summary(results)

    analysis = {
        "reference_id": extraction["reference_id"],
        "region_name": extraction["region_name"],
        "kmer_size": DOT_PLOT_KMER_SIZE,
        "comparison_count": len(results),
        "results": results,
        "metadata": extraction["metadata"],
        "summary": summary,
        "passed": (
            bool(results)
            and len(results) == len(query_regions)
            and all(result["passed"] for result in results)
        )
    }

    # Validate summary statistics
    analysis["summary_validation_passed"] = (
        validate_dot_plot_summary(analysis)
    )

    analysis["passed"] = (
        analysis["passed"]
        and analysis["summary_validation_passed"]
    )

    analysis["total_execution_time"] = (
        time.perf_counter() - total_start_time
    )

    return analysis


def print_dot_plot_report(analysis):
    """Print validated dot plot results and summary statistics."""

    results = analysis["results"]
    summary = analysis["summary"]

    print("\nDOT PLOT REPORT")
    print("=" * 130)

    print(
        f"{'Sequence ID':<30}"
        f"{'Valid Ref':>10}"
        f"{'Valid Query':>13}"
        f"{'Shared':>9}"
        f"{'Total':>9}"
        f"{'Diagonal':>10}"
        f"{'Off-Diag':>10}"
        f"{'Comparable':>12}"
        f"{'Rate %':>12}"
    )

    print("-" * 130)

    for result in results:

        match_rate = result[
            "diagonal_match_percentage"
        ]

        rate_text = (
            f"{match_rate:.4f}"
            if match_rate is not None
            else "N/A"
        )

        print(
            f"{result['sequence_id']:<30}"
            f"{result['valid_kmers_a']:>10}"
            f"{result['valid_kmers_b']:>13}"
            f"{result['unique_shared_kmers']:>9}"
            f"{result['total_matches']:>9}"
            f"{result['diagonal_matches']:>10}"
            f"{result['off_diagonal_matches']:>10}"
            f"{result['comparable_windows']:>12}"
            f"{rate_text:>12}"
        )

    print("\nDOT PLOT SUMMARY")
    print("-" * 130)

    print(
        f"Total comparisons        : "
        f"{summary['total_comparisons']}"
    )

    print(
        f"Passed comparisons       : "
        f"{summary['passed_comparisons']}"
        f"/{summary['total_comparisons']}"
    )

    print(
        f"K-mer size               : "
        f"{analysis['kmer_size']}"
    )

    print(
        f"Total matches            : "
        f"{summary['total_matches']}"
    )

    print(
        f"Total diagonal matches   : "
        f"{summary['total_diagonal_matches']}"
    )

    print(
        f"Total off-diagonal       : "
        f"{summary['total_off_diagonal_matches']}"
    )

    print(
        f"Total comparable windows : "
        f"{summary['total_comparable_windows']}"
    )

    rate_metrics = {
        "Minimum diagonal rate": "minimum_diagonal_rate",
        "Maximum diagonal rate": "maximum_diagonal_rate",
        "Mean diagonal rate": "mean_diagonal_rate"
    }

    for label, metric in rate_metrics.items():

        value = summary[metric]

        value_text = (
            f"{value:.4f}%"
            if value is not None
            else "N/A"
        )

        print(
            f"{label:<25}: {value_text}"
        )

    print(
        f"Execution time           : "
        f"{analysis['total_execution_time']:.4f} seconds"
    )

    print("=" * 130)

    print(
        "Dot plot analysis: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )

    print(
        "Dot plot summary validation: "
        + (
            "PASSED"
            if analysis["summary_validation_passed"]
            else "FAILED"
        )
    )


if __name__ == "__main__":

    try:

        analysis = run_dot_plot_analysis()

        if not analysis["passed"]:

            raise ValueError(
                "Dot plot analysis validation failed."
            )

        print_dot_plot_report(analysis)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nDot plot analysis failed: {error}")

        raise SystemExit(1)
