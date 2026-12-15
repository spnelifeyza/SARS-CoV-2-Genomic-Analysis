
"""Perform reference-based local alignment analysis of genomic regions."""

import time

from src.config import (
    MATCH_SCORE,
    MISMATCH_SCORE,
    GAP_SCORE
)

from src.alignment.smith_waterman import (
    smith_waterman
)

from src.alignment.region_extractor import (
    extract_genomic_regions
)

from src.alignment.global_alignment import (
    calculate_alignment_metrics
)


def calculate_coverage(alignment, reference_length, query_length):
    """Calculate reference and query sequence coverage."""

    reference_span = (
        alignment["end_a"] - alignment["start_a"]
    )

    query_span = (
        alignment["end_b"] - alignment["start_b"]
    )

    return {
        "reference_coverage": (
            reference_span / reference_length * 100
        ),
        "query_coverage": (
            query_span / query_length * 100
        )
    }


def validate_local_alignment(
    reference_sequence,
    query_sequence,
    alignment,
    metrics
):
    """Verify local alignment coordinates, integrity and scoring."""

    aligned_reference = alignment["aligned_sequence_a"]
    aligned_query = alignment["aligned_sequence_b"]

    start_a = alignment["start_a"]
    end_a = alignment["end_a"]

    start_b = alignment["start_b"]
    end_b = alignment["end_b"]

    # Verify alignment lengths
    if (
        len(aligned_reference) != len(aligned_query)
        or len(aligned_reference) != alignment["alignment_length"]
    ):

        raise ValueError(
            "Local alignment length mismatch."
        )

    # Verify coordinate boundaries
    if not 0 <= start_a <= end_a <= len(reference_sequence):

        raise ValueError(
            "Invalid reference coordinates."
        )

    if not 0 <= start_b <= end_b <= len(query_sequence):

        raise ValueError(
            "Invalid query coordinates."
        )

    # Verify reference subsequence integrity
    if (
        aligned_reference.replace("-", "")
        != reference_sequence[start_a:end_a]
    ):

        raise ValueError(
            "Reference subsequence integrity mismatch."
        )

    # Verify query subsequence integrity
    if (
        aligned_query.replace("-", "")
        != query_sequence[start_b:end_b]
    ):

        raise ValueError(
            "Query subsequence integrity mismatch."
        )

    # Verify alignment column accounting
    total_positions = (
        metrics["matches"]
        + metrics["mismatches"]
        + metrics["gaps"]
        + metrics["ambiguous_positions"]
    )

    if total_positions != alignment["alignment_length"]:

        raise ValueError(
            "Alignment metric count mismatch."
        )

    # Independently recalculate alignment score
    calculated_score = 0

    for ref_base, query_base in zip(
        aligned_reference,
        aligned_query
    ):

        if ref_base == "-" or query_base == "-":

            calculated_score += GAP_SCORE

        elif ref_base == query_base:

            calculated_score += MATCH_SCORE

        else:

            calculated_score += MISMATCH_SCORE

    if calculated_score != alignment["alignment_score"]:

        raise ValueError(
            "Local alignment score mismatch."
        )

    if calculated_score < 0:

        raise ValueError(
            "Local alignment score cannot be negative."
        )

    if calculated_score == 0 and alignment["alignment_length"] != 0:

        raise ValueError(
            "Zero-score alignment must be empty."
        )

    return True


def run_local_alignment_analysis():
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

    results = []

    print("\nLOCAL ALIGNMENT ANALYSIS")
    print("=" * 85)

    print("Algorithm        : Smith-Waterman")
    print(f"Region           : {extraction['region_name']}")
    print(f"Reference ID     : {extraction['reference_id']}")
    print(f"Reference length : {len(reference_sequence)} bp")
    print(f"Query sequences  : {len(query_regions)}")

    print("\nSCORING PARAMETERS")
    print("-" * 85)

    print(f"Match score      : {MATCH_SCORE}")
    print(f"Mismatch score   : {MISMATCH_SCORE}")
    print(f"Gap score        : {GAP_SCORE}")

    print("\nPAIRWISE ALIGNMENTS")
    print("-" * 85)

    total_start_time = time.perf_counter()

    for index, region in enumerate(
        query_regions,
        start=1
    ):

        sequence_id = region["sequence_id"]
        query_sequence = region["sequence"]

        start_time = time.perf_counter()

        alignment = smith_waterman(
            reference_sequence,
            query_sequence
        )

        metrics = calculate_alignment_metrics(
            alignment["aligned_sequence_a"],
            alignment["aligned_sequence_b"]
        )

        coverage = calculate_coverage(
            alignment,
            len(reference_sequence),
            len(query_sequence)
        )

        passed = validate_local_alignment(
            reference_sequence,
            query_sequence,
            alignment,
            metrics
        )

        elapsed_time = (
            time.perf_counter() - start_time
        )

        results.append({
            "reference_id": extraction["reference_id"],
            "sequence_id": sequence_id,
            "region_name": extraction["region_name"],
            "reference_length": len(reference_sequence),
            "query_length": len(query_sequence),
            **alignment,
            **metrics,
            **coverage,
            "execution_time": elapsed_time,
            "passed": passed
        })

        print(
            f"[{index:02d}/{len(query_regions):02d}] "
            f"{sequence_id:<35} "
            f"Score: {alignment['alignment_score']:>4} "
            f"Time: {elapsed_time:.3f}s PASS"
        )

    total_execution_time = (
        time.perf_counter() - total_start_time
    )

    return {
        "reference_id": extraction["reference_id"],
        "region_name": extraction["region_name"],
        "comparison_count": len(results),
        "results": results,
        "metadata": extraction["metadata"],
        "total_execution_time": total_execution_time,
        "passed": (
            bool(results)
            and len(results) == len(query_regions)
            and all(result["passed"] for result in results)
        )
    }


def print_local_alignment_report(analysis):
    """Print local alignment results and summary statistics."""

    results = analysis["results"]

    print("\nLOCAL ALIGNMENT REPORT")
    print("=" * 125)

    print(
        f"{'Sequence ID':<30}"
        f"{'Score':>7}"
        f"{'Length':>8}"
        f"{'Match':>8}"
        f"{'Mismatch':>10}"
        f"{'Gaps':>7}"
        f"{'Ambig':>7}"
        f"{'Identity %':>12}"
        f"{'Ref Cov %':>12}"
        f"{'Query Cov %':>13}"
    )

    print("-" * 125)

    for result in results:

        identity = result["sequence_identity"]

        identity_text = (
            f"{identity:.4f}"
            if identity is not None
            else "N/A"
        )

        print(
            f"{result['sequence_id']:<30}"
            f"{result['alignment_score']:>7}"
            f"{result['alignment_length']:>8}"
            f"{result['matches']:>8}"
            f"{result['mismatches']:>10}"
            f"{result['gaps']:>7}"
            f"{result['ambiguous_positions']:>7}"
            f"{identity_text:>12}"
            f"{result['reference_coverage']:>12.4f}"
            f"{result['query_coverage']:>13.4f}"
        )

    print("\nLOCAL ALIGNMENT COORDINATES")
    print("-" * 125)

    print(
        f"{'Sequence ID':<35}"
        f"{'Reference Range':>20}"
        f"{'Query Range':>20}"
    )

    for result in results:

        if result["alignment_length"] == 0:

            reference_range = "N/A"
            query_range = "N/A"

        else:

            reference_range = (
                f"{result['start_a'] + 1}-"
                f"{result['end_a']}"
            )

            query_range = (
                f"{result['start_b'] + 1}-"
                f"{result['end_b']}"
            )

        print(
            f"{result['sequence_id']:<35}"
            f"{reference_range:>20}"
            f"{query_range:>20}"
        )

    scores = [
        result["alignment_score"]
        for result in results
    ]

    identities = [
        result["sequence_identity"]
        for result in results
        if result["sequence_identity"] is not None
    ]

    reference_coverages = [
        result["reference_coverage"]
        for result in results
    ]

    query_coverages = [
        result["query_coverage"]
        for result in results
    ]

    print("\nLOCAL ALIGNMENT SUMMARY")
    print("-" * 125)

    print(f"Total comparisons      : {len(results)}")

    print(
        f"Passed comparisons     : "
        f"{sum(r['passed'] for r in results)}"
        f"/{len(results)}"
    )

    print(f"Minimum score          : {min(scores)}")
    print(f"Maximum score          : {max(scores)}")

    print(
        f"Mean score             : "
        f"{sum(scores) / len(scores):.2f}"
    )

    if identities:

        print(
            f"Minimum identity       : "
            f"{min(identities):.4f}%"
        )

        print(
            f"Maximum identity       : "
            f"{max(identities):.4f}%"
        )

        print(
            f"Mean identity          : "
            f"{sum(identities) / len(identities):.4f}%"
        )

    print(
        f"Mean reference coverage: "
        f"{sum(reference_coverages) / len(reference_coverages):.4f}%"
    )

    print(
        f"Mean query coverage    : "
        f"{sum(query_coverages) / len(query_coverages):.4f}%"
    )

    print(
        f"Total mismatches       : "
        f"{sum(r['mismatches'] for r in results)}"
    )

    print(
        f"Total insertions       : "
        f"{sum(r['insertions'] for r in results)}"
    )

    print(
        f"Total deletions        : "
        f"{sum(r['deletions'] for r in results)}"
    )

    print(
        f"Total ambiguity        : "
        f"{sum(r['ambiguous_positions'] for r in results)}"
    )

    print(
        f"Execution time         : "
        f"{analysis['total_execution_time']:.2f} seconds"
    )

    print("=" * 125)

    print(
        "Local alignment analysis: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_local_alignment_analysis()

        if not analysis["passed"]:

            raise ValueError(
                "Local alignment validation failed."
            )

        print_local_alignment_report(analysis)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nLocal alignment analysis failed: {error}")

        raise SystemExit(1)
