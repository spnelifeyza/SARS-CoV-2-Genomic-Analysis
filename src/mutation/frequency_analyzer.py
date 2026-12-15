
"""Calculate global and variant-specific mutation frequencies."""

from collections import defaultdict

from src.config import (
    VARIANTS,
    GAP_CHARACTER,
    STANDARD_NUCLEOTIDES,
    FREQUENCY_PRECISION,
    GLOBAL_FREQUENCY_GROUP,
    AA_FREQUENCY_EFFECTS
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input
from src.mutation.coordinate_mapper import build_coordinate_map
from src.mutation.mutation_detector import detect_all_mutations
from src.mutation.region_annotator import annotate_all_mutations

from src.mutation.amino_acid_analyzer import (
    load_reference_annotation,
    build_cds_models,
    analyze_amino_acid_mutations
)


def build_genome_groups(data):
    """Group query genomes by variant."""

    groups = {
        GLOBAL_FREQUENCY_GROUP: set()
    }

    for variant in VARIANTS:
        groups[variant] = set()

    for record in data["query_sequences"]:

        variant = record.id.split("_", 1)[0].lower()

        if variant not in VARIANTS:
            raise ValueError(
                f"Unknown variant: {variant}"
            )

        groups[GLOBAL_FREQUENCY_GROUP].add(
            record.id
        )

        groups[variant].add(record.id)

    return groups


def build_sequence_lookup(data):
    """Build aligned sequence and coverage lookup tables."""

    lookup = {}

    for record in data["query_sequences"]:

        sequence = str(record.seq).upper()

        covered = [
            index
            for index, base in enumerate(sequence, start=1)
            if base != GAP_CHARACTER
        ]

        if not covered:
            raise ValueError(
                f"Empty coverage: {record.id}"
            )

        lookup[record.id] = {
            "sequence": sequence,
            "first_covered": covered[0],
            "last_covered": covered[-1]
        }

    return lookup


def calculate_frequency(count, denominator):
    """Calculate percentage frequency."""

    if denominator == 0:
        return None

    return round(
        count / denominator * 100,
        FREQUENCY_PRECISION
    )


def create_frequency_record(
    group,
    genome_ids,
    carriers,
    unknown
):
    """Create frequency metrics for a genome group."""

    group_carriers = carriers & genome_ids

    group_unknown = (
        unknown & genome_ids
    ) - group_carriers

    total = len(genome_ids)

    present = len(group_carriers)
    unavailable = len(group_unknown)

    callable_count = total - unavailable

    absent = callable_count - present

    return {
        "Group": group,
        "Total_Genomes": total,
        "Callable_Genomes": callable_count,
        "Carrier_Count": present,
        "Absent_Count": absent,
        "Unknown_Count": unavailable,
        "Raw_Frequency": calculate_frequency(
            present,
            total
        ),
        "Callable_Frequency": calculate_frequency(
            present,
            callable_count
        )
    }


def is_nucleotide_callable(
    mutation,
    sequence_info,
    coordinate_map
):
    """Check whether a nucleotide event can be assessed."""

    sequence = sequence_info["sequence"]

    first = sequence_info["first_covered"]
    last = sequence_info["last_covered"]

    reference_to_alignment = coordinate_map[
        "reference_to_alignment"
    ]

    mutation_type = mutation["Mutation_Type"]

    if mutation_type == "insertion":

        anchor = mutation["Reference_Start"]

        # Require coverage on both sides of the insertion.
        left = reference_to_alignment.get(anchor)
        right = reference_to_alignment.get(anchor + 1)

        if left is None or right is None:
            return False

        if left < first or right > last:
            return False

        if (
            sequence[left - 1] not in STANDARD_NUCLEOTIDES
            or sequence[right - 1] not in STANDARD_NUCLEOTIDES
        ):
            return False

        insertion_columns = [
            column
            for column, position in
            coordinate_map["insertion_anchors"].items()
            if position == anchor
        ]

        return all(
            sequence[column - 1]
            in (STANDARD_NUCLEOTIDES | {GAP_CHARACTER})
            for column in insertion_columns
        )

    start = mutation["Reference_Start"]
    end = mutation["Reference_End"]

    columns = [
        reference_to_alignment[position]
        for position in range(start, end + 1)
    ]

    if min(columns) < first or max(columns) > last:
        return False

    allowed = (
        STANDARD_NUCLEOTIDES | {GAP_CHARACTER}
    )

    return all(
        sequence[column - 1] in allowed
        for column in columns
    )


def calculate_nucleotide_frequencies(
    annotation_results,
    groups,
    sequence_lookup,
    coordinate_map
):
    """Calculate frequencies of nucleotide mutation IDs."""

    mutation_index = {}

    for mutation in annotation_results["mutations"]:

        mutation_id = mutation["Mutation_ID"]

        if mutation_id not in mutation_index:

            mutation_index[mutation_id] = {
                "record": mutation,
                "carriers": set()
            }

        mutation_index[mutation_id]["carriers"].add(
            mutation["Sequence_ID"]
        )

    frequencies = []

    for mutation_id, entry in mutation_index.items():

        mutation = entry["record"]
        carriers = entry["carriers"]

        unknown = set()

        for sequence_id, sequence_info in sequence_lookup.items():

            if sequence_id in carriers:
                continue

            if not is_nucleotide_callable(
                mutation,
                sequence_info,
                coordinate_map
            ):
                unknown.add(sequence_id)

        for group, genome_ids in groups.items():

            record = {
                "Mutation_ID": mutation_id,
                "Mutation_Type": mutation["Mutation_Type"],
                "Reference_Start": mutation["Reference_Start"],
                "Reference_End": mutation["Reference_End"],
                "Reference_Allele": mutation["Reference_Allele"],
                "Alternate_Allele": mutation["Alternate_Allele"],
                "Mutation_Length": mutation["Mutation_Length"],
                "Genomic_Regions": mutation["Genomic_Regions"],
                "Genomic_Subregions": mutation["Genomic_Subregions"]
            }

            record.update(
                create_frequency_record(
                    group,
                    genome_ids,
                    carriers,
                    unknown
                )
            )

            frequencies.append(record)

    return frequencies


def build_amino_acid_index(amino_acid_results):
    """Deduplicate amino acid observations by genome."""

    index = {}

    for effect in amino_acid_results["effects"]:

        if effect["Mutation_Effect"] not in AA_FREQUENCY_EFFECTS:
            continue

        if not effect["Amino_Acid_Change"]:
            continue

        key = (
            effect["Protein_ID"],
            effect["Amino_Acid_Change"]
        )

        if key not in index:

            index[key] = {
                "record": effect,
                "carriers": set()
            }

        index[key]["carriers"].add(
            effect["Sequence_ID"]
        )

    return index


def is_amino_acid_callable(
    effect,
    sequence_info,
    cds_model,
    coordinate_map,
    sequence_mutations
):
    """Check whether a reference-based codon is assessable."""

    aa_position = effect["Amino_Acid_Position"]

    codon_start = (aa_position - 1) * 3
    codon_end = codon_start + 3

    positions = cds_model["positions"][
        codon_start:codon_end
    ]

    if len(positions) != 3:
        return False

    reference_to_alignment = coordinate_map[
        "reference_to_alignment"
    ]

    columns = [
        reference_to_alignment[position]
        for position in positions
    ]

    sequence = sequence_info["sequence"]

    first = sequence_info["first_covered"]
    last = sequence_info["last_covered"]

    if min(columns) < first or max(columns) > last:
        return False

    codon = "".join(
        sequence[column - 1]
        for column in columns
    )

    if not set(codon).issubset(STANDARD_NUCLEOTIDES):
        return False

    # Conservatively exclude uncertain upstream frames.
    cds_start = cds_model["start"]

    if reference_to_alignment[cds_start] < first:
        return False

    codon_min = min(positions)
    codon_max = max(positions)

    for mutation in sequence_mutations:

        mutation_type = mutation["Mutation_Type"]

        if mutation_type == "substitution":
            continue

        start = mutation["Reference_Start"]
        end = mutation["Reference_End"]

        if end < cds_start or start > codon_max:
            continue

        if mutation_type == "insertion":

            if codon_min <= start < codon_max:
                return False

        elif start <= codon_max and end >= codon_min:
            return False

        if mutation["Mutation_Length"] % 3 != 0:
            return False

        if mutation_type == "deletion":

            affected = [
                position
                for position in cds_model["positions"]
                if start <= position <= end
            ]

            if len(affected) != mutation["Mutation_Length"]:
                return False

    return True


def calculate_amino_acid_frequencies(
    amino_acid_results,
    annotation_results,
    groups,
    sequence_lookup,
    coordinate_map,
    cds_models
):
    """Calculate frequencies of deduplicated AA changes."""

    amino_acid_index = build_amino_acid_index(
        amino_acid_results
    )

    cds_lookup = {
        model["protein_id"]: model
        for model in cds_models
    }

    mutations_by_sequence = defaultdict(list)

    for mutation in annotation_results["mutations"]:

        mutations_by_sequence[
            mutation["Sequence_ID"]
        ].append(mutation)

    frequencies = []

    for key, entry in amino_acid_index.items():

        protein_id, amino_acid_change = key

        effect = entry["record"]
        carriers = entry["carriers"]

        cds_model = cds_lookup[protein_id]

        unknown = set()

        for sequence_id, sequence_info in sequence_lookup.items():

            if sequence_id in carriers:
                continue

            callable_site = is_amino_acid_callable(
                effect,
                sequence_info,
                cds_model,
                coordinate_map,
                mutations_by_sequence[sequence_id]
            )

            if not callable_site:
                unknown.add(sequence_id)

        for group, genome_ids in groups.items():

            record = {
                "Gene": effect["Gene"],
                "Protein_ID": protein_id,
                "Protein_Product": effect["Protein_Product"],
                "Amino_Acid_Change": amino_acid_change,
                "Amino_Acid_Position": effect["Amino_Acid_Position"],
                "Reference_AA": effect["Reference_AA"],
                "Alternate_AA": effect["Alternate_AA"],
                "Mutation_Effect": effect["Mutation_Effect"]
            }

            record.update(
                create_frequency_record(
                    group,
                    genome_ids,
                    carriers,
                    unknown
                )
            )

            frequencies.append(record)

    return frequencies


def analyze_mutation_frequencies(
    data,
    annotation_results,
    amino_acid_results,
    coordinate_map,
    cds_models
):
    """Run nucleotide and amino acid frequency analyses."""

    groups = build_genome_groups(data)

    sequence_lookup = build_sequence_lookup(data)

    nucleotide_frequencies = (
        calculate_nucleotide_frequencies(
            annotation_results,
            groups,
            sequence_lookup,
            coordinate_map
        )
    )

    amino_acid_frequencies = (
        calculate_amino_acid_frequencies(
            amino_acid_results,
            annotation_results,
            groups,
            sequence_lookup,
            coordinate_map,
            cds_models
        )
    )

    return {
        "nucleotide_frequencies": nucleotide_frequencies,
        "amino_acid_frequencies": amino_acid_frequencies,
        "group_sizes": {
            group: len(genomes)
            for group, genomes in groups.items()
        }
    }


def print_frequency_analysis_report(results):
    """Print mutation frequency analysis results."""

    nucleotide = results["nucleotide_frequencies"]
    amino_acid = results["amino_acid_frequencies"]

    global_nucleotide = [
        record for record in nucleotide
        if record["Group"] == GLOBAL_FREQUENCY_GROUP
    ]

    global_amino_acid = [
        record for record in amino_acid
        if record["Group"] == GLOBAL_FREQUENCY_GROUP
    ]

    print("\nMUTATION FREQUENCY REPORT")
    print("=" * 65)

    print("\nGENOME GROUPS")
    print("-" * 65)

    for group, size in results["group_sizes"].items():
        print(f"{group:<25}: {size}")

    print("\nFREQUENCY SUMMARY")
    print("-" * 65)

    print(
        "Unique nucleotide mutations :",
        len(global_nucleotide)
    )

    print(
        "Unique amino acid changes   :",
        len(global_amino_acid)
    )

    print(
        "Nucleotide observations     :",
        sum(
            r["Carrier_Count"]
            for r in global_nucleotide
        )
    )

    print(
        "Amino acid observations     :",
        sum(
            r["Carrier_Count"]
            for r in global_amino_acid
        )
    )

    print(
        "Nucleotide frequency rows   :",
        len(nucleotide)
    )

    print(
        "Amino acid frequency rows   :",
        len(amino_acid)
    )

    print("\nCALLABILITY SUMMARY")
    print("-" * 65)

    print(
        "Nucleotide unknown observations:",
        sum(
            r["Unknown_Count"]
            for r in global_nucleotide
        )
    )

    print(
        "Amino acid unknown observations:",
        sum(
            r["Unknown_Count"]
            for r in global_amino_acid
        )
    )

    print("\nTOP 10 GLOBAL NUCLEOTIDE MUTATIONS")
    print("-" * 65)

    ranked_nucleotide = sorted(
        global_nucleotide,
        key=lambda r: (
            -r["Carrier_Count"],
            r["Mutation_ID"]
        )
    )

    for record in ranked_nucleotide[:10]:

        print(
            f"{record['Mutation_ID']:<28}"
            f"{record['Carrier_Count']:>3}/"
            f"{record['Callable_Genomes']:<5}"
            f"{record['Callable_Frequency']}%"
        )

    print("\nTOP 10 GLOBAL SPIKE AA CHANGES")
    print("-" * 65)

    spike = sorted(
        [
            record for record in global_amino_acid
            if record["Gene"] == "S"
        ],
        key=lambda r: (
            -r["Carrier_Count"],
            r["Amino_Acid_Change"]
        )
    )

    for record in spike[:10]:

        print(
            f"{record['Amino_Acid_Change']:<28}"
            f"{record['Carrier_Count']:>3}/"
            f"{record['Callable_Genomes']:<5}"
            f"{record['Callable_Frequency']}%"
        )

    print("\nFREQUENCY CONSISTENCY CHECK")
    print("-" * 65)

    all_records = nucleotide + amino_acid

    consistent = all(
        (
            r["Carrier_Count"]
            + r["Absent_Count"]
            + r["Unknown_Count"]
            == r["Total_Genomes"]
        )
        and (
            r["Carrier_Count"] + r["Absent_Count"]
            == r["Callable_Genomes"]
        )
        for r in all_records
    )

    if not consistent:
        raise ValueError(
            "Frequency consistency check failed."
        )

    print("Frequency consistency: PASSED")

    print("=" * 65)
    print("Frequency analysis: SUCCESS")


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

        genbank = load_reference_annotation(
            data["reference"]
        )

        cds_models = build_cds_models(genbank)

        amino_acid_results = analyze_amino_acid_mutations(
            data,
            annotation_results,
            coordinate_map,
            cds_models
        )

        results = analyze_mutation_frequencies(
            data,
            annotation_results,
            amino_acid_results,
            coordinate_map,
            cds_models
        )

        print_frequency_analysis_report(results)

    except (OSError, ValueError) as error:

        print(f"\nFrequency analysis failed: {error}")

        raise SystemExit(1)
