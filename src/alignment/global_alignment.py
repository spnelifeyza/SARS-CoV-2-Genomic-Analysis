
"""Perform reference-based global alignment analysis of genomic regions."""

import time

from src.config import (
    MATCH_SCORE,
    MISMATCH_SCORE,
    GAP_SCORE,
    STANDARD_NUCLEOTIDES
)

from src.alignment.needleman_wunsch import (
    needleman_wunsch
)

from src.alignment.region_extractor import (
    extract_genomic_regions
)


def calculate_alignment_metrics(
    aligned_reference,
    aligned_query
):
    """Calculate global alignment comparison metrics."""

    if len(aligned_reference) != len(aligned_query):

        raise ValueError(
            "Aligned sequences must have equal lengths."
        )

    matches = 0
    mismatches = 0
    insertions = 0
    deletions = 0
    ambiguous_positions = 0

    for ref_base, query_base in zip(
        aligned_reference,
        aligned_query
    ):

        if ref_base == "-" and query_base == "-":

            raise ValueError(
                "Double-gap alignment column detected."
            )

        # Exclude ambiguous nucleotide positions
        if (
            ref_base not in STANDARD_NUCLEOTIDES | {"-"}
            or query_base not in STANDARD_NUCLEOTIDES | {"-"}
        ):

            ambiguous_positions += 1

        elif ref_base == "-":

            insertions += 1

        elif query_base == "-":

            deletions += 1

        elif ref_base == query_base:

            matches += 1

        else:

            mismatches += 1

    gaps = insertions + deletions

    comparable_positions = (
        matches
        + mismatches
        + gaps
    )

    sequence_identity = (
        matches / comparable_positions * 100
        if comparable_positions > 0
        else None
    )

    return {
        "matches": matches,
        "mismatches": mismatches,
        "insertions": insertions,
        "deletions": deletions,
        "gaps": gaps,
        "ambiguous_positions": ambiguous_positions,
        "comparable_positions": comparable_positions,
        "sequence_identity": sequence_identity
    }


def validate_global_alignment(
    reference_sequence,
    query_sequence,
    alignment,
    metrics
):
    """Verify pairwise alignment integrity and scoring."""

    aligned_reference = alignment["aligned_sequence_a"]
    aligned_query = alignment["aligned_sequence_b"]

    # Verify alignment lengths
    if (
        len(aligned_reference)
        != len(aligned_query)
        or len(aligned_reference)
        != alignment["alignment_length"]
    ):

        raise ValueError(
            "Global alignment length mismatch."
        )

    # Verify original sequence integrity
    if aligned_reference.replace("-", "") != reference_sequence:

        raise ValueError(
            "Reference sequence integrity mismatch."
        )

    if aligned_query.replace("-", "") != query_sequence:

        raise ValueError(
            "Query sequence integrity mismatch."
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

    # Independently recalculate the alignment score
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
            "Global alignment score mismatch."
        )

    return True


def run_global_alignment_analysis():
    """Compare every extracted query region with the reference."""

    extraction = extract_genomic_regions()

    reference_region = extraction["reference_region"]

    reference_sequence = reference_region["sequence"]

    query_regions = [
        region
        for region in extraction["regions"]
        if not region["is_reference"]
    ]

    results = []

    print("\nGLOBAL ALIGNMENT ANALYSIS")
    print("=" * 85)

    print("Algorithm        : Needleman-Wunsch")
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

        alignment = needleman_wunsch(
            reference_sequence,
            query_sequence
        )

        metrics = calculate_alignment_metrics(
            alignment["aligned_sequence_a"],
            alignment["aligned_sequence_b"]
        )

        passed = validate_global_alignment(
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
            "execution_time": elapsed_time,
            "passed": passed
        })

        print(
            f"[{index:02d}/{len(query_regions):02d}] "
            f"{sequence_id:<35} "
            f"Score: {alignment['alignment_score']:>4} "
            f"Time: {elapsed_time:.3f}s "
            f"PASS"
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


def print_global_alignment_report(analysis):
    """Print global alignment results and summary statistics."""

    results = analysis["results"]

    print("\nGLOBAL ALIGNMENT REPORT")
    print("=" * 115)

    print(
        f"{'Sequence ID':<32}"
        f"{'Score':>8}"
        f"{'Length':>9}"
        f"{'Match':>8}"
        f"{'Mismatch':>10}"
        f"{'Ins':>6}"
        f"{'Del':>6}"
        f"{'Ambig':>8}"
        f"{'Identity %':>13}"
    )

    print("-" * 115)

    for result in results:

        identity = result["sequence_identity"]

        identity_text = (
            f"{identity:.4f}"
            if identity is not None
            else "N/A"
        )

        print(
            f"{result['sequence_id']:<32}"
            f"{result['alignment_score']:>8}"
            f"{result['alignment_length']:>9}"
            f"{result['matches']:>8}"
            f"{result['mismatches']:>10}"
            f"{result['insertions']:>6}"
            f"{result['deletions']:>6}"
            f"{result['ambiguous_positions']:>8}"
            f"{identity_text:>13}"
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

    print("\nGLOBAL ALIGNMENT SUMMARY")
    print("-" * 115)

    print(f"Total comparisons : {len(results)}")

    print(
        f"Passed comparisons: "
        f"{sum(result['passed'] for result in results)}"
        f"/{len(results)}"
    )

    print(f"Minimum score     : {min(scores)}")
    print(f"Maximum score     : {max(scores)}")

    print(
        f"Mean score        : "
        f"{sum(scores) / len(scores):.2f}"
    )

    if identities:

        print(
            f"Minimum identity  : "
            f"{min(identities):.4f}%"
        )

        print(
            f"Maximum identity  : "
            f"{max(identities):.4f}%"
        )

        print(
            f"Mean identity     : "
            f"{sum(identities) / len(identities):.4f}%"
        )

    print(
        f"Total mismatches  : "
        f"{sum(r['mismatches'] for r in results)}"
    )

    print(
        f"Total insertions  : "
        f"{sum(r['insertions'] for r in results)}"
    )

    print(
        f"Total deletions   : "
        f"{sum(r['deletions'] for r in results)}"
    )

    print(
        f"Total ambiguity   : "
        f"{sum(r['ambiguous_positions'] for r in results)}"
    )

    print(
        f"Execution time    : "
        f"{analysis['total_execution_time']:.2f} seconds"
    )

    print("=" * 115)

    print(
        "Global alignment analysis: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_global_alignment_analysis()

        if not analysis["passed"]:

            raise ValueError(
                "Global alignment validation failed."
            )

        print_global_alignment_report(analysis)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nGlobal alignment analysis failed: {error}")

        raise SystemExit(1)
