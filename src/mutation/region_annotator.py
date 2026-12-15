
"""Annotate nucleotide mutations with reference genomic regions."""

from collections import Counter

from src.config import (
    GENOMIC_REGIONS,
    GENOMIC_SUBREGIONS,
    NON_CODING_REGIONS,
    REFERENCE_GENOME_LENGTH
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input
from src.mutation.coordinate_mapper import build_coordinate_map
from src.mutation.mutation_detector import detect_all_mutations


def intervals_overlap(
    first_start,
    first_end,
    second_start,
    second_end
):
    """Determine whether two inclusive intervals overlap."""

    return (
        first_start <= second_end
        and first_end >= second_start
    )


def find_overlapping_regions(
    start,
    end,
    regions
):
    """Find genomic regions overlapping a coordinate interval."""

    overlapping_regions = []

    for region_name, coordinates in regions.items():

        region_start, region_end = coordinates

        if intervals_overlap(
            start,
            end,
            region_start,
            region_end
        ):

            overlapping_regions.append(region_name)

    return overlapping_regions


def annotate_mutation(mutation):
    """Annotate one nucleotide mutation."""

    mutation_type = mutation["Mutation_Type"]

    reference_start = mutation["Reference_Start"]
    reference_end = mutation["Reference_End"]

    boundary_insertion = False

    if mutation_type == "insertion":

        # An insertion occurs between reference positions.
        anchor = reference_start

        if not 0 <= anchor <= REFERENCE_GENOME_LENGTH:
            raise ValueError(
                f"Invalid insertion anchor: {anchor}"
            )

        left_regions = find_overlapping_regions(
            anchor,
            anchor,
            GENOMIC_REGIONS
        )

        right_regions = find_overlapping_regions(
            anchor + 1,
            anchor + 1,
            GENOMIC_REGIONS
        )

        boundary_insertion = (
            set(left_regions) != set(right_regions)
        )

        regions = list(
            dict.fromkeys(left_regions + right_regions)
        )

        subregions = find_overlapping_regions(
            anchor,
            anchor + 1,
            GENOMIC_SUBREGIONS
        )

    else:

        if not (
            1 <= reference_start
            <= reference_end
            <= REFERENCE_GENOME_LENGTH
        ):
            raise ValueError(
                f"Invalid mutation coordinates: "
                f"{reference_start}-{reference_end}"
            )

        regions = find_overlapping_regions(
            reference_start,
            reference_end,
            GENOMIC_REGIONS
        )

        subregions = find_overlapping_regions(
            reference_start,
            reference_end,
            GENOMIC_SUBREGIONS
        )

    # Identify intergenic mutations
    if not regions:
        regions = ["Intergenic"]

    coding_regions = [
        region
        for region in regions
        if region not in NON_CODING_REGIONS
    ]

    non_coding_regions = [
        region
        for region in regions
        if region in NON_CODING_REGIONS
    ]

    if coding_regions and non_coding_regions:
        region_type = "mixed"

    elif coding_regions:
        region_type = "coding"

    else:
        region_type = "non_coding"

    # Preserve the original mutation record
    annotated_mutation = mutation.copy()

    annotated_mutation.update({
        "Genomic_Regions": ";".join(regions),
        "Genomic_Subregions": ";".join(subregions),
        "Region_Type": region_type,
        "Region_Count": len(regions),
        "Boundary_Insertion": boundary_insertion
    })

    return annotated_mutation


def annotate_all_mutations(mutation_results):
    """Annotate all detected nucleotide mutations."""

    mutations = mutation_results["mutations"]

    annotated_mutations = [
        annotate_mutation(mutation)
        for mutation in mutations
    ]

    region_counts = Counter()
    subregion_counts = Counter()
    region_type_counts = Counter()

    for mutation in annotated_mutations:

        region_counts.update(
            mutation["Genomic_Regions"].split(";")
        )

        if mutation["Genomic_Subregions"]:

            subregion_counts.update(
                mutation["Genomic_Subregions"].split(";")
            )

        region_type_counts[
            mutation["Region_Type"]
        ] += 1

    return {
        "mutations": annotated_mutations,
        "region_counts": dict(region_counts),
        "subregion_counts": dict(subregion_counts),
        "region_type_counts": dict(region_type_counts),
        "total_mutations": len(annotated_mutations)
    }


def print_region_annotation_report(results):
    """Print genomic region annotation results."""

    mutations = results["mutations"]
    region_counts = results["region_counts"]
    subregion_counts = results["subregion_counts"]
    region_type_counts = results["region_type_counts"]

    print("\nREGION ANNOTATION REPORT")
    print("=" * 65)

    print("\nANNOTATION SUMMARY")
    print("-" * 65)

    print(
        f"Annotated mutations    : "
        f"{results['total_mutations']}"
    )

    print(
        f"Coding mutations       : "
        f"{region_type_counts.get('coding', 0)}"
    )

    print(
        f"Non-coding mutations   : "
        f"{region_type_counts.get('non_coding', 0)}"
    )

    print(
        f"Mixed-region mutations : "
        f"{region_type_counts.get('mixed', 0)}"
    )

    print(
        f"Multi-region mutations : "
        f"{sum(m['Region_Count'] > 1 for m in mutations)}"
    )

    print(
        f"Boundary insertions    : "
        f"{sum(m['Boundary_Insertion'] for m in mutations)}"
    )

    print("\nGENOMIC REGION DISTRIBUTION")
    print("-" * 65)

    for region in GENOMIC_REGIONS:

        print(
            f"{region:<23}: "
            f"{region_counts.get(region, 0)}"
        )

    print(
        f"{'Intergenic':<23}: "
        f"{region_counts.get('Intergenic', 0)}"
    )

    print("\nGENOMIC SUBREGION DISTRIBUTION")
    print("-" * 65)

    for subregion in GENOMIC_SUBREGIONS:

        print(
            f"{subregion:<23}: "
            f"{subregion_counts.get(subregion, 0)}"
        )

    print("\nFIRST 10 ANNOTATED MUTATIONS")
    print("-" * 65)

    for mutation in mutations[:10]:

        print(
            f"{mutation['Mutation_ID']:<30}"
            f"{mutation['Genomic_Regions']:<20}"
            f"{mutation['Region_Type']}"
        )

    print("=" * 65)
    print("Region annotation: SUCCESS")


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

        print_region_annotation_report(
            annotation_results
        )

    except (OSError, ValueError) as error:

        print(f"\nRegion annotation failed: {error}")

        raise SystemExit(1)
    