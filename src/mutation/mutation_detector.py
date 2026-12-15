
"""Detect reference-based nucleotide mutations in aligned genomes."""

from collections import Counter

from src.config import (
    GAP_CHARACTER,
    STANDARD_NUCLEOTIDES,
    MUTATION_TYPES
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input
from src.mutation.coordinate_mapper import build_coordinate_map


def classify_alignment_column(reference_base, query_base):
    """Classify a pair of aligned nucleotide characters."""

    if (
        reference_base == GAP_CHARACTER
        and query_base == GAP_CHARACTER
    ):
        return "shared_gap"

    valid_characters = (
        STANDARD_NUCLEOTIDES | {GAP_CHARACTER}
    )

    if (
        reference_base not in valid_characters
        or query_base not in valid_characters
    ):
        return "ambiguous"

    if reference_base == query_base:
        return "match"

    if reference_base == GAP_CHARACTER:
        return "insertion"

    if query_base == GAP_CHARACTER:
        return "deletion"

    return "substitution"


def create_mutation_record(
    query_record,
    mutation_type,
    columns,
    reference_sequence,
    query_sequence,
    coordinate_map
):
    """Create a structured nucleotide mutation record."""

    alignment_start = columns[0]
    alignment_end = columns[-1]

    reference_allele = "".join(
        reference_sequence[position - 1]
        for position in columns
    ).replace(GAP_CHARACTER, "")

    alternate_allele = "".join(
        query_sequence[position - 1]
        for position in columns
    ).replace(GAP_CHARACTER, "")

    alignment_to_reference = (
        coordinate_map["alignment_to_reference"]
    )

    if mutation_type == "insertion":

        anchor = coordinate_map["insertion_anchors"][
            alignment_start
        ]

        reference_start = anchor
        reference_end = anchor

        mutation_length = len(alternate_allele)

        mutation_id = (
            f"ins{anchor}:{alternate_allele}"
        )

    else:

        reference_start = alignment_to_reference[
            alignment_start
        ]

        reference_end = alignment_to_reference[
            alignment_end
        ]

        mutation_length = len(reference_allele)

        if mutation_type == "substitution":

            mutation_id = (
                f"{reference_allele}"
                f"{reference_start}"
                f"{alternate_allele}"
            )

        else:

            mutation_id = (
                f"del{reference_start}-"
                f"{reference_end}:{reference_allele}"
            )

    variant, _, accession = query_record.id.partition("_")

    return {
        "Sequence_ID": query_record.id,
        "Variant": variant.lower(),
        "Accession": accession,
        "Mutation_ID": mutation_id,
        "Mutation_Type": mutation_type,
        "Alignment_Start": alignment_start,
        "Alignment_End": alignment_end,
        "Reference_Start": reference_start,
        "Reference_End": reference_end,
        "Reference_Allele": reference_allele or "-",
        "Alternate_Allele": alternate_allele or "-",
        "Mutation_Length": mutation_length
    }


def detect_sequence_mutations(
    reference_record,
    query_record,
    coordinate_map
):
    """Detect nucleotide mutations in one aligned genome."""

    reference_sequence = str(reference_record.seq)
    query_sequence = str(query_record.seq)

    if len(reference_sequence) != len(query_sequence):
        raise ValueError(
            "Reference and query alignment lengths differ."
        )

    covered_positions = [
        position
        for position, nucleotide in enumerate(
            query_sequence, start=1
        )
        if nucleotide != GAP_CHARACTER
    ]

    if not covered_positions:
        raise ValueError(
            f"Query sequence contains only gaps: "
            f"{query_record.id}"
        )

    first_covered = covered_positions[0]
    last_covered = covered_positions[-1]

    mutations = []
    column_counts = Counter()

    pending_type = None
    pending_columns = []

    def flush_pending():
        """Save a completed insertion or deletion event."""

        nonlocal pending_type, pending_columns

        if pending_columns:

            mutations.append(
                create_mutation_record(
                    query_record,
                    pending_type,
                    pending_columns,
                    reference_sequence,
                    query_sequence,
                    coordinate_map
                )
            )

        pending_type = None
        pending_columns = []

    for position, (reference_base, query_base) in enumerate(
        zip(reference_sequence, query_sequence),
        start=1
    ):

        column_type = classify_alignment_column(
            reference_base,
            query_base
        )

        # Exclude terminal gaps from deletion calls
        if column_type == "deletion" and (
            position < first_covered
            or position > last_covered
        ):
            column_type = "terminal_gap"

        column_counts[column_type] += 1

        # Shared gaps do not interrupt an indel event
        if column_type == "shared_gap":
            continue

        # Group consecutive insertion or deletion columns
        if column_type in ("insertion", "deletion"):

            if pending_type != column_type:

                flush_pending()

                pending_type = column_type

            pending_columns.append(position)

            continue

        # Complete any pending indel event
        flush_pending()

        # Store individual nucleotide substitutions
        if column_type == "substitution":

            mutations.append(
                create_mutation_record(
                    query_record,
                    column_type,
                    [position],
                    reference_sequence,
                    query_sequence,
                    coordinate_map
                )
            )

    # Save any remaining indel event
    flush_pending()

    return {
        "sequence_id": query_record.id,
        "mutations": mutations,
        "column_counts": dict(column_counts)
    }


def detect_all_mutations(data, coordinate_map):
    """Detect mutations across all non-reference genomes."""

    reference = data["reference"]
    query_sequences = data["query_sequences"]

    all_mutations = []
    sequence_results = []

    for query_record in query_sequences:

        result = detect_sequence_mutations(
            reference,
            query_record,
            coordinate_map
        )

        sequence_results.append(result)

        all_mutations.extend(
            result["mutations"]
        )

    return {
        "mutations": all_mutations,
        "sequence_results": sequence_results,
        "reference_id": reference.id,
        "compared_genomes": len(query_sequences)
    }


def print_mutation_detection_report(results):
    """Print nucleotide mutation detection results."""

    mutations = results["mutations"]

    mutation_counts = Counter(
        mutation["Mutation_Type"]
        for mutation in mutations
    )

    unique_mutations = {
        mutation["Mutation_ID"]
        for mutation in mutations
    }

    column_counts = Counter()

    for result in results["sequence_results"]:

        column_counts.update(
            result["column_counts"]
        )

    print("\nMUTATION DETECTION REPORT")
    print("=" * 65)

    print("\nANALYSIS SUMMARY")
    print("-" * 65)

    print(
        f"Reference ID           : "
        f"{results['reference_id']}"
    )

    print(
        f"Compared genomes       : "
        f"{results['compared_genomes']}"
    )

    print(f"Total mutation events  : {len(mutations)}")
    print(f"Unique mutations       : {len(unique_mutations)}")

    print("\nMUTATION TYPE DISTRIBUTION")
    print("-" * 65)

    for mutation_type in MUTATION_TYPES:

        print(
            f"{mutation_type.capitalize():<23}: "
            f"{mutation_counts[mutation_type]}"
        )

    print("\nALIGNMENT COLUMN CLASSIFICATION")
    print("-" * 65)

    for column_type in (
        "match",
        "substitution",
        "insertion",
        "deletion",
        "shared_gap",
        "ambiguous",
        "terminal_gap"
    ):

        print(
            f"{column_type.capitalize():<23}: "
            f"{column_counts[column_type]}"
        )

    print("\nMUTATIONS PER GENOME")
    print("-" * 65)

    for result in results["sequence_results"]:

        print(
            f"{result['sequence_id']:<30}"
            f"{len(result['mutations']):>5}"
        )

    print("\nFIRST 10 DETECTED MUTATIONS")
    print("-" * 65)

    for mutation in mutations[:10]:

        print(
            f"{mutation['Sequence_ID']:<25}"
            f"{mutation['Mutation_Type']:<15}"
            f"{mutation['Mutation_ID']}"
        )

    print("=" * 65)
    print("Mutation detection: SUCCESS")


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

        results = detect_all_mutations(
            data,
            coordinate_map
        )

        print_mutation_detection_report(results)

    except (OSError, ValueError) as error:

        print(f"\nMutation detection failed: {error}")

        raise SystemExit(1)
