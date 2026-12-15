
"""Extract homologous genomic regions using reference coordinates."""

from src.config import (
    REFERENCE_ACCESSION,
    ALIGNMENT_REGION_NAME,
    ALIGNMENT_REGION_START,
    ALIGNMENT_REGION_END,
    STANDARD_NUCLEOTIDES
)

from src.alignment.loader import (
    load_alignment_data,
    validate_alignment_input
)

from src.alignment.validator import (
    load_aligned_sequences,
    validate_alignment
)


def find_reference_columns(
    aligned_reference,
    start,
    end
):
    """Map reference coordinates to alignment column indices."""

    reference_length = len(
        aligned_reference.replace("-", "")
    )

    if not 1 <= start <= end <= reference_length:

        raise ValueError(
            "Invalid reference region coordinates."
        )

    reference_position = 0
    start_column = None
    end_column = None

    for column, nucleotide in enumerate(
        aligned_reference
    ):

        if nucleotide == "-":
            continue

        reference_position += 1

        if reference_position == start:
            start_column = column

        if reference_position == end:
            end_column = column
            break

    if start_column is None or end_column is None:

        raise ValueError(
            "Reference region could not be located."
        )

    return start_column, end_column


def extract_genomic_regions():
    """Extract corresponding regions from all aligned genomes."""

    data = load_alignment_data()

    passed, errors = validate_alignment_input(data)

    if not passed:
        raise ValueError("\n".join(errors))

    validation = validate_alignment()

    if not validation["passed"]:

        raise ValueError(
            "Multiple sequence alignment validation failed."
        )

    metadata = data["metadata"]
    aligned_sequences = load_aligned_sequences()

    # Identify the reference genome using metadata
    reference_rows = metadata[
        metadata["Accession"] == REFERENCE_ACCESSION
    ]

    if len(reference_rows) != 1:

        raise ValueError(
            "Exactly one reference genome is required."
        )

    reference_id = reference_rows.iloc[0]["Sequence_ID"]

    sequence_map = {
        record.id: str(record.seq).upper()
        for record in aligned_sequences
    }

    if reference_id not in sequence_map:

        raise ValueError(
            "Reference genome not found in alignment."
        )

    aligned_reference = sequence_map[reference_id]

    # Map reference coordinates to MSA columns
    start_column, end_column = find_reference_columns(
        aligned_reference,
        ALIGNMENT_REGION_START,
        ALIGNMENT_REGION_END
    )

    regions = []

    # Extract the same alignment interval for every genome
    for record in aligned_sequences:

        aligned_region = str(record.seq).upper()[
            start_column:end_column + 1
        ]

        ungapped_region = aligned_region.replace(
            "-", ""
        )

        if not ungapped_region:

            raise ValueError(
                f"Empty genomic region: {record.id}"
            )

        ambiguous_count = sum(
            base not in STANDARD_NUCLEOTIDES
            for base in ungapped_region
        )

        regions.append({
            "sequence_id": record.id,
            "is_reference": record.id == reference_id,
            "aligned_sequence": aligned_region,
            "sequence": ungapped_region,
            "aligned_length": len(aligned_region),
            "sequence_length": len(ungapped_region),
            "gap_count": aligned_region.count("-"),
            "ambiguous_count": ambiguous_count
        })

    reference_region = next(
        region for region in regions
        if region["is_reference"]
    )

    # Verify reference region length
    expected_length = (
        ALIGNMENT_REGION_END
        - ALIGNMENT_REGION_START
        + 1
    )

    if reference_region["sequence_length"] != expected_length:

        raise ValueError(
            "Reference region length mismatch."
        )

    # Verify reference sequence content
    original_reference = next(
        record for record in data["sequences"]
        if record.id == reference_id
    )

    expected_sequence = str(
        original_reference.seq
    ).upper()[
        ALIGNMENT_REGION_START - 1:
        ALIGNMENT_REGION_END
    ]

    if reference_region["sequence"] != expected_sequence:

        raise ValueError(
            "Reference region sequence mismatch."
        )

    return {
        "region_name": ALIGNMENT_REGION_NAME,
        "reference_id": reference_id,
        "reference_start": ALIGNMENT_REGION_START,
        "reference_end": ALIGNMENT_REGION_END,
        "alignment_start": start_column + 1,
        "alignment_end": end_column + 1,
        "reference_region": reference_region,
        "regions": regions,
        "metadata": metadata,
        "passed": True
    }


def print_region_extraction_report(results):
    """Print extracted genomic region statistics."""

    regions = results["regions"]

    print("\nGENOMIC REGION EXTRACTION REPORT")
    print("=" * 85)

    print("\nREGION INFORMATION")
    print("-" * 85)

    print(f"Region name       : {results['region_name']}")
    print(f"Reference ID      : {results['reference_id']}")

    print(
        f"Reference interval: "
        f"{results['reference_start']}-"
        f"{results['reference_end']}"
    )

    print(
        f"Alignment interval: "
        f"{results['alignment_start']}-"
        f"{results['alignment_end']}"
    )

    print(
        f"Reference length  : "
        f"{results['reference_region']['sequence_length']} bp"
    )

    print(f"Extracted regions : {len(regions)}")

    print("\nEXTRACTED GENOMIC REGIONS")
    print("-" * 85)

    print(
        f"{'Sequence ID':<40}"
        f"{'Aligned':>10}"
        f"{'Ungapped':>10}"
        f"{'Gaps':>10}"
        f"{'Ambiguous':>12}"
    )

    print("-" * 85)

    for region in regions:

        print(
            f"{region['sequence_id']:<40}"
            f"{region['aligned_length']:>10}"
            f"{region['sequence_length']:>10}"
            f"{region['gap_count']:>10}"
            f"{region['ambiguous_count']:>12}"
        )

    lengths = [
        region["sequence_length"]
        for region in regions
    ]

    ambiguous_regions = sum(
        region["ambiguous_count"] > 0
        for region in regions
    )

    print("\nEXTRACTION SUMMARY")
    print("-" * 85)

    print(f"Total regions          : {len(regions)}")
    print(f"Minimum region length  : {min(lengths)} bp")
    print(f"Maximum region length  : {max(lengths)} bp")

    print(
        f"Mean region length     : "
        f"{sum(lengths) / len(lengths):.2f} bp"
    )

    print(
        f"Regions with ambiguity : "
        f"{ambiguous_regions}"
    )

    print(
        f"Pairwise comparisons   : "
        f"{len(regions) - 1}"
    )

    print("=" * 85)
    print("Region extraction: PASSED")


if __name__ == "__main__":

    try:

        results = extract_genomic_regions()

        print_region_extraction_report(results)

    except (OSError, ValueError, KeyError) as error:

        print(f"\nRegion extraction failed: {error}")

        raise SystemExit(1)
