"""Analyze conserved genomic regions in aligned sequences."""

from collections import Counter
from statistics import mean

from src.config import (
    STANDARD_NUCLEOTIDES,
    GAP_CHARACTER,
    CONSERVATION_THRESHOLD,
    CONSERVATION_MIN_CALLABLE_RATIO,
    CONSERVATION_MIN_REGION_LENGTH,
    CONSERVATION_WINDOW_SIZE
)

from src.mutation.coordinate_mapper import build_coordinate_map

from src.phylogenetic.loader import load_phylogenetic_data
from src.phylogenetic.validator import validate_phylogenetic_input


# ============================================================
# SITE CONSERVATION
# ============================================================

def calculate_site_conservation(data):
    """Calculate conservation and callability for aligned sites."""

    sequences = [
        str(record.seq)
        for record in data["sequences"]
    ]

    reference = str(data["reference"].seq)

    if not sequences:
        raise ValueError("No aligned sequences available.")

    if any(len(seq) != len(reference) for seq in sequences):
        raise ValueError("Aligned sequence lengths do not match.")

    coordinate_map = build_coordinate_map(reference)

    alignment_to_reference = (
        coordinate_map["alignment_to_reference"]
    )

    sequence_count = len(sequences)

    site_records = []

    for position, column in enumerate(
        zip(*sequences),
        start=1
    ):

        nucleotide_counts = Counter(
            nucleotide
            for nucleotide in column
            if nucleotide in STANDARD_NUCLEOTIDES
        )

        callable_count = sum(nucleotide_counts.values())

        callable_ratio = (
            callable_count / sequence_count
        )

        gap_count = column.count(GAP_CHARACTER)

        ambiguous_count = (
            sequence_count - callable_count - gap_count
        )

        conservation_score = (
            max(nucleotide_counts.values()) / callable_count
            if callable_count else None
        )

        reference_position = alignment_to_reference[position]

        # Classify conservation status
        if reference_position is None:

            status = "reference_gap"

        elif (
            callable_count == 0
            or callable_ratio < CONSERVATION_MIN_CALLABLE_RATIO
        ):

            status = "low_callability"

        elif conservation_score >= CONSERVATION_THRESHOLD:

            status = "conserved"

        else:

            status = "variable"

        site_records.append({
            "alignment_position": position,
            "reference_position": reference_position,
            "sequence_count": sequence_count,
            "callable_count": callable_count,
            "callable_ratio": callable_ratio,
            "gap_count": gap_count,
            "ambiguous_count": ambiguous_count,
            "conservation_score": conservation_score,
            "status": status
        })

    return site_records


# ============================================================
# CONSERVED REGION DETECTION
# ============================================================

def identify_conserved_regions(site_records):
    """Group consecutive conserved sites into genomic regions."""

    conserved_regions = []

    current_region = []

    def finalize_region(region):
        """Add a region if it satisfies the minimum length."""

        if len(region) < CONSERVATION_MIN_REGION_LENGTH:
            return

        conserved_regions.append({
            "region_id": len(conserved_regions) + 1,

            "alignment_start":
                region[0]["alignment_position"],

            "alignment_end":
                region[-1]["alignment_position"],

            "reference_start":
                region[0]["reference_position"],

            "reference_end":
                region[-1]["reference_position"],

            "length": len(region),

            "mean_conservation": mean(
                site["conservation_score"]
                for site in region
            ),

            "mean_callable_ratio": mean(
                site["callable_ratio"]
                for site in region
            )
        })

    for site in site_records:

        if site["status"] != "conserved":

            finalize_region(current_region)

            current_region = []

            continue

        if current_region:

            previous = current_region[-1]

            consecutive = (
                site["alignment_position"]
                == previous["alignment_position"] + 1
                and
                site["reference_position"]
                == previous["reference_position"] + 1
            )

            if not consecutive:

                finalize_region(current_region)

                current_region = []

        current_region.append(site)

    # Process the final region
    finalize_region(current_region)

    return conserved_regions


# ============================================================
# WINDOW-BASED CONSERVATION ANALYSIS
# ============================================================

def calculate_window_conservation(site_records):
    """Summarize conservation using non-overlapping windows."""

    reference_sites = [
        site
        for site in site_records
        if site["reference_position"] is not None
    ]

    window_records = []

    for start in range(
        0,
        len(reference_sites),
        CONSERVATION_WINDOW_SIZE
    ):

        window = reference_sites[
            start:start + CONSERVATION_WINDOW_SIZE
        ]

        eligible_sites = [
            site
            for site in window
            if site["status"] in {
                "conserved",
                "variable"
            }
        ]

        conserved_count = sum(
            site["status"] == "conserved"
            for site in window
        )

        window_records.append({
            "window_id": len(window_records) + 1,

            "reference_start":
                window[0]["reference_position"],

            "reference_end":
                window[-1]["reference_position"],

            "window_length": len(window),

            "eligible_site_count": len(eligible_sites),

            "conserved_site_count": conserved_count,

            "mean_conservation": (
                mean(
                    site["conservation_score"]
                    for site in eligible_sites
                )
                if eligible_sites else None
            ),

            "mean_callable_ratio": mean(
                site["callable_ratio"]
                for site in window
            ),

            "conserved_site_ratio": (
                conserved_count / len(window)
            )
        })

    return window_records


# ============================================================
# CONSERVATION SUMMARY
# ============================================================

def summarize_conservation(
    site_records,
    conserved_regions,
    window_records
):
    """Generate overall conservation statistics."""

    status_counts = Counter(
        site["status"]
        for site in site_records
    )

    reference_site_count = sum(
        site["reference_position"] is not None
        for site in site_records
    )

    eligible_sites = [
        site
        for site in site_records
        if site["status"] in {
            "conserved",
            "variable"
        }
    ]

    region_lengths = [
        region["length"]
        for region in conserved_regions
    ]

    return {

        "alignment_length": len(site_records),

        "reference_site_count": reference_site_count,

        "reference_gap_count":
            status_counts["reference_gap"],

        "conserved_site_count":
            status_counts["conserved"],

        "variable_site_count":
            status_counts["variable"],

        "low_callability_site_count":
            status_counts["low_callability"],

        "eligible_site_count":
            len(eligible_sites),

        "mean_conservation": (
            mean(
                site["conservation_score"]
                for site in eligible_sites
            )
            if eligible_sites else None
        ),

        "conserved_site_ratio": (
            status_counts["conserved"] / reference_site_count
            if reference_site_count else 0
        ),

        "conserved_region_count":
            len(conserved_regions),

        "total_conserved_region_length":
            sum(region_lengths),

        "mean_conserved_region_length": (
            mean(region_lengths)
            if region_lengths else 0
        ),

        "longest_conserved_region_length":
            max(region_lengths, default=0),

        "window_count":
            len(window_records)
    }


# ============================================================
# MAIN CONSERVATION ANALYSIS
# ============================================================

def analyze_conserved_regions(data):
    """Perform complete conserved region analysis."""

    site_records = calculate_site_conservation(data)

    conserved_regions = identify_conserved_regions(
        site_records
    )

    window_records = calculate_window_conservation(
        site_records
    )

    summary = summarize_conservation(
        site_records,
        conserved_regions,
        window_records
    )

    return {
        "site_conservation": site_records,
        "conserved_regions": conserved_regions,
        "window_conservation": window_records,
        "summary": summary
    }


# ============================================================
# CONSERVATION REPORT
# ============================================================

def print_conservation_report(results):
    """Print conserved region analysis results."""

    summary = results["summary"]

    print("\nCONSERVED REGION ANALYSIS REPORT")
    print("=" * 65)

    print("\nANALYSIS PARAMETERS")
    print("-" * 65)

    print(
        f"Conservation threshold : "
        f"{CONSERVATION_THRESHOLD:.0%}"
    )

    print(
        f"Minimum callable ratio : "
        f"{CONSERVATION_MIN_CALLABLE_RATIO:.0%}"
    )

    print(
        f"Minimum region length  : "
        f"{CONSERVATION_MIN_REGION_LENGTH} bp"
    )

    print(
        f"Window size            : "
        f"{CONSERVATION_WINDOW_SIZE} bp"
    )

    print("\nSITE CONSERVATION SUMMARY")
    print("-" * 65)

    print(
        f"Alignment positions    : "
        f"{summary['alignment_length']}"
    )

    print(
        f"Reference positions    : "
        f"{summary['reference_site_count']}"
    )

    print(
        f"Reference gap sites    : "
        f"{summary['reference_gap_count']}"
    )

    print(
        f"Conserved sites        : "
        f"{summary['conserved_site_count']}"
    )

    print(
        f"Variable sites         : "
        f"{summary['variable_site_count']}"
    )

    print(
        f"Low callability sites  : "
        f"{summary['low_callability_site_count']}"
    )

    print(
        f"Eligible sites         : "
        f"{summary['eligible_site_count']}"
    )

    score = summary["mean_conservation"]

    score_text = (
        f"{score:.4%}"
        if score is not None else "N/A"
    )

    print(f"Mean conservation      : {score_text}")

    print(
        f"Conserved site ratio   : "
        f"{summary['conserved_site_ratio']:.4%}"
    )

    print("\nCONSERVED REGION SUMMARY")
    print("-" * 65)

    print(
        f"Conserved regions      : "
        f"{summary['conserved_region_count']}"
    )

    print(
        f"Total region length    : "
        f"{summary['total_conserved_region_length']} bp"
    )

    print(
        f"Mean region length     : "
        f"{summary['mean_conserved_region_length']:.2f} bp"
    )

    print(
        f"Longest region length  : "
        f"{summary['longest_conserved_region_length']} bp"
    )

    print("\nWINDOW ANALYSIS")
    print("-" * 65)

    print(
        f"Total windows          : "
        f"{summary['window_count']}"
    )

    print("=" * 65)
    print("Conserved region analysis: SUCCESS")


# ============================================================
# STANDALONE EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        data = load_phylogenetic_data()

        passed, errors = validate_phylogenetic_input(data)

        if not passed:
            raise ValueError(
                "Input validation failed:\n"
                + "\n".join(errors)
            )

        results = analyze_conserved_regions(data)

        print_conservation_report(results)

    except (OSError, ValueError) as error:

        print(f"\nConservation analysis failed: {error}")

        raise SystemExit(1)