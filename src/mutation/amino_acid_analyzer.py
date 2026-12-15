
"""Analyze protein consequences of reference-based mutations."""

from collections import Counter, defaultdict

from Bio import SeqIO
from Bio.Seq import Seq

from src.config import (
    REFERENCE_GENBANK_PATH,
    REFERENCE_ACCESSION,
    REFERENCE_GENOME_LENGTH,
    GAP_CHARACTER,
    STANDARD_NUCLEOTIDES,
    GENETIC_CODE_TABLE,
    AMINO_ACID_EFFECTS
)

from src.mutation.loader import load_mutation_data
from src.mutation.validator import validate_mutation_input
from src.mutation.coordinate_mapper import build_coordinate_map
from src.mutation.mutation_detector import detect_all_mutations
from src.mutation.region_annotator import annotate_all_mutations


def load_reference_annotation(reference_record):
    """Load GenBank annotation and verify reference identity."""

    if not REFERENCE_GENBANK_PATH.is_file():
        raise FileNotFoundError(
            f"GenBank file not found: {REFERENCE_GENBANK_PATH}"
        )

    record = SeqIO.read(
        REFERENCE_GENBANK_PATH,
        "genbank"
    )

    if record.id != REFERENCE_ACCESSION:
        raise ValueError(
            f"Unexpected GenBank reference ID: {record.id}"
        )

    if len(record.seq) != REFERENCE_GENOME_LENGTH:
        raise ValueError(
            "Invalid GenBank reference length."
        )

    aligned_reference = str(
        reference_record.seq
    ).upper().replace(GAP_CHARACTER, "")

    if str(record.seq).upper() != aligned_reference:
        raise ValueError(
            "GenBank and aligned reference sequences differ."
        )

    return record


def build_cds_models(genbank_record):
    """Build CDS models using annotated genomic positions."""

    cds_models = []

    for feature in genbank_record.features:

        if feature.type != "CDS":
            continue

        qualifiers = feature.qualifiers

        gene = qualifiers.get(
            "gene", ["Unknown"]
        )[0]

        protein_id = qualifiers.get(
            "protein_id", [gene]
        )[0]

        product = qualifiers.get(
            "product", ["Unknown"]
        )[0]

        codon_start = int(
            qualifiers.get("codon_start", ["1"])[0]
        )

        translation_table = int(
            qualifiers.get(
                "transl_table",
                [GENETIC_CODE_TABLE]
            )[0]
        )

        # Current reference CDS features are forward-stranded.
        if feature.location.strand != 1:
            raise ValueError(
                f"Unsupported CDS strand: {protein_id}"
            )

        # Preserve compound locations and repeated positions.
        positions = [
            position + 1
            for position in feature.location
        ]

        offset = codon_start - 1

        positions = positions[offset:]

        cds_sequence = str(
            feature.extract(genbank_record.seq)
        ).upper()[offset:]

        if len(cds_sequence) % 3 != 0:
            raise ValueError(
                f"Invalid CDS length: {protein_id}"
            )

        translated = str(
            Seq(cds_sequence).translate(
                table=translation_table
            )
        )

        expected_translation = qualifiers.get(
            "translation", [""]
        )[0]

        if expected_translation:

            observed_translation = (
                translated[:-1]
                if translated.endswith("*")
                else translated
            )

            if observed_translation != expected_translation:
                raise ValueError(
                    f"Reference translation mismatch: "
                    f"{protein_id}"
                )

        position_to_indices = defaultdict(list)

        for index, position in enumerate(positions):

            position_to_indices[position].append(index)

        cds_models.append({
            "gene": gene,
            "protein_id": protein_id,
            "product": product,
            "positions": positions,
            "position_to_indices": dict(
                position_to_indices
            ),
            "position_set": set(positions),
            "sequence": cds_sequence,
            "translation": translated,
            "translation_table": translation_table,
            "start": min(positions),
            "end": max(positions)
        })

    if not cds_models:
        raise ValueError(
            "No CDS features found in GenBank annotation."
        )

    return cds_models


def get_affected_cds_indices(mutation, cds_model):
    """Find coding indices affected by a mutation."""

    start = mutation["Reference_Start"]
    end = mutation["Reference_End"]

    affected_indices = []

    if mutation["Mutation_Type"] == "insertion":

        # Identify insertion junctions inside the CDS.
        positions = cds_model["positions"]

        for index in range(len(positions) - 1):

            if (
                positions[index] == start
                and positions[index + 1] == start + 1
            ):
                affected_indices.append(index)

    else:

        position_map = cds_model[
            "position_to_indices"
        ]

        for position in range(start, end + 1):

            affected_indices.extend(
                position_map.get(position, [])
            )

    return sorted(set(affected_indices))


def classify_codon_effect(
    reference_codon,
    query_codon,
    amino_acid_position,
    translation_table
):
    """Classify the consequence of a reconstructed codon."""

    valid = STANDARD_NUCLEOTIDES

    if (
        len(reference_codon) != 3
        or len(query_codon) != 3
        or not set(reference_codon).issubset(valid)
        or not set(query_codon).issubset(valid)
    ):
        return "ambiguous", "", ""

    reference_aa = str(
        Seq(reference_codon).translate(
            table=translation_table
        )
    )

    query_aa = str(
        Seq(query_codon).translate(
            table=translation_table
        )
    )

    if amino_acid_position == 1 and (
        reference_codon == "ATG"
        and query_codon != "ATG"
    ):
        effect = "start_loss"

    elif reference_aa == query_aa:
        effect = "synonymous"

    elif query_aa == "*":
        effect = "stop_gain"

    elif reference_aa == "*":
        effect = "stop_loss"

    else:
        effect = "missense"

    return effect, reference_aa, query_aa


def create_effect_record(
    mutation,
    cds_model=None,
    effect="non_coding",
    amino_acid_position=None,
    reference_codon="",
    query_codon="",
    reference_aa="",
    query_aa=""
):
    """Create a structured protein consequence record."""

    record = mutation.copy()

    amino_acid_change = ""

    if (
        amino_acid_position is not None
        and reference_aa
        and query_aa
    ):

        alternate = (
            "="
            if reference_aa == query_aa
            else query_aa
        )

        amino_acid_change = (
            f"{reference_aa}"
            f"{amino_acid_position}"
            f"{alternate}"
        )

    record.update({
        "Gene": (
            cds_model["gene"]
            if cds_model else ""
        ),
        "Protein_ID": (
            cds_model["protein_id"]
            if cds_model else ""
        ),
        "Protein_Product": (
            cds_model["product"]
            if cds_model else ""
        ),
        "Amino_Acid_Position": amino_acid_position,
        "Reference_Codon": reference_codon,
        "Alternate_Codon": query_codon,
        "Reference_AA": reference_aa,
        "Alternate_AA": query_aa,
        "Amino_Acid_Change": amino_acid_change,
        "Mutation_Effect": effect
    })

    return record


def analyze_cds_mutations(
    mutations,
    cds_model,
    query_sequence,
    coordinate_map
):
    """Analyze mutations affecting one annotated CDS."""

    reference_to_alignment = coordinate_map[
        "reference_to_alignment"
    ]

    cds_positions = cds_model["positions"]

    effects = []

    indel_indices = set()
    indel_events = []

    # Determine coding indels before analyzing substitutions.
    for mutation, indices in mutations:

        if mutation["Mutation_Type"] == "substitution":
            continue

        indel_indices.update(indices)

        indel_events.append(
            (mutation, indices)
        )

    def upstream_frame_is_uncertain(codon_start):
        """Detect upstream indels that may alter translation."""

        for indel, indices in indel_events:

            if min(indices) >= codon_start:
                continue

            if indel["Mutation_Length"] % 3 != 0:
                return True

            if indel["Mutation_Type"] == "deletion":

                if len(indices) != indel["Mutation_Length"]:
                    return True

        return False

    for mutation, indices in mutations:

        mutation_type = mutation["Mutation_Type"]

        if mutation_type != "substitution":

            length = mutation["Mutation_Length"]

            if (
                mutation_type == "deletion"
                and len(indices) != length
            ):
                effect = "complex"

            elif (
                mutation_type == "insertion"
                and len(indices) != 1
            ):
                effect = "complex"

            elif length % 3 != 0:
                effect = "frameshift"

            elif mutation_type == "insertion":
                effect = "inframe_insertion"

            else:
                effect = "inframe_deletion"

            effects.append(
                create_effect_record(
                    mutation,
                    cds_model,
                    effect,
                    min(indices) // 3 + 1
                )
            )

            continue

        codon_indices = sorted({
            index // 3
            for index in indices
        })

        for codon_index in codon_indices:

            codon_start = codon_index * 3
            codon_end = codon_start + 3

            aa_position = codon_index + 1

            reference_codon = cds_model[
                "sequence"
            ][codon_start:codon_end]

            genomic_positions = cds_positions[
                codon_start:codon_end
            ]

            query_codon = "".join(
                query_sequence[
                    reference_to_alignment[position] - 1
                ]
                for position in genomic_positions
            )

            # Avoid unreliable translation around indels.
            local_indel = any(
                index in indel_indices
                for index in range(
                    codon_start,
                    codon_end
                )
            )

            if (
                local_indel
                or GAP_CHARACTER in query_codon
                or upstream_frame_is_uncertain(codon_start)
            ):

                effects.append(
                    create_effect_record(
                        mutation,
                        cds_model,
                        "complex",
                        aa_position,
                        reference_codon,
                        query_codon
                    )
                )

                continue

            effect, reference_aa, query_aa = (
                classify_codon_effect(
                    reference_codon,
                    query_codon,
                    aa_position,
                    cds_model["translation_table"]
                )
            )

            effects.append(
                create_effect_record(
                    mutation,
                    cds_model,
                    effect,
                    aa_position,
                    reference_codon,
                    query_codon,
                    reference_aa,
                    query_aa
                )
            )

    return effects


def analyze_amino_acid_mutations(
    data,
    annotation_results,
    coordinate_map,
    cds_models
):
    """Analyze protein consequences across all query genomes."""

    mutations_by_sequence = defaultdict(list)

    for mutation in annotation_results["mutations"]:

        mutations_by_sequence[
            mutation["Sequence_ID"]
        ].append(mutation)

    all_effects = []

    for query_record in data["query_sequences"]:

        query_sequence = str(
            query_record.seq
        ).upper()

        mutations = mutations_by_sequence[
            query_record.id
        ]

        mutations_by_protein = defaultdict(list)

        for mutation in mutations:

            affected = False

            for cds_model in cds_models:

                indices = get_affected_cds_indices(
                    mutation,
                    cds_model
                )

                if indices:

                    affected = True

                    mutations_by_protein[
                        cds_model["protein_id"]
                    ].append(
                        (mutation, indices)
                    )

            if not affected:

                effect = (
                    "complex"
                    if mutation["Region_Type"] != "non_coding"
                    else "non_coding"
                )

                all_effects.append(
                    create_effect_record(
                        mutation,
                        effect=effect
                    )
                )

        for cds_model in cds_models:

            protein_mutations = mutations_by_protein[
                cds_model["protein_id"]
            ]

            if not protein_mutations:
                continue

            effects = analyze_cds_mutations(
                protein_mutations,
                cds_model,
                query_sequence,
                coordinate_map
            )

            all_effects.extend(effects)

    effect_counts = Counter(
        record["Mutation_Effect"]
        for record in all_effects
    )

    protein_counts = Counter(
        record["Protein_ID"]
        for record in all_effects
        if record["Protein_ID"]
    )

    unique_aa_changes = {
        (
            record["Protein_ID"],
            record["Amino_Acid_Change"]
        )
        for record in all_effects
        if (
            record["Amino_Acid_Change"]
            and record["Mutation_Effect"] != "synonymous"
        )
    }

    return {
        "effects": all_effects,
        "effect_counts": dict(effect_counts),
        "protein_counts": dict(protein_counts),
        "unique_aa_changes": len(unique_aa_changes),
        "total_effect_records": len(all_effects),
        "total_input_mutations": len(
            annotation_results["mutations"]
        ),
        "cds_count": len(cds_models)
    }


def print_amino_acid_analysis_report(results):
    """Print protein consequence analysis results."""

    print("\nAMINO ACID ANALYSIS REPORT")
    print("=" * 65)

    print("\nANALYSIS SUMMARY")
    print("-" * 65)

    print(
        f"CDS models              : "
        f"{results['cds_count']}"
    )

    print(
        f"Input nucleotide events : "
        f"{results['total_input_mutations']}"
    )

    print(
        f"Protein effect records  : "
        f"{results['total_effect_records']}"
    )

    print(
        f"Unique AA changes       : "
        f"{results['unique_aa_changes']}"
    )

    print("\nMUTATION EFFECT DISTRIBUTION")
    print("-" * 65)

    for effect in AMINO_ACID_EFFECTS:

        count = results["effect_counts"].get(
            effect, 0
        )

        print(f"{effect:<24}: {count}")

    print("\nPROTEIN EFFECT DISTRIBUTION")
    print("-" * 65)

    for protein_id, count in sorted(
        results["protein_counts"].items()
    ):

        print(f"{protein_id:<24}: {count}")

    print("\nFIRST 15 SPIKE AMINO ACID CHANGES")
    print("-" * 65)

    spike_changes = [
        record
        for record in results["effects"]
        if (
            record["Gene"] == "S"
            and record["Amino_Acid_Change"]
            and record["Mutation_Effect"] != "synonymous"
        )
    ]

    for record in spike_changes[:15]:

        print(
            f"{record['Sequence_ID']:<25}"
            f"{record['Mutation_ID']:<12}"
            f"{record['Amino_Acid_Change']:<10}"
            f"{record['Mutation_Effect']}"
        )

    print("=" * 65)
    print("Amino acid analysis: SUCCESS")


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

        genbank_record = load_reference_annotation(
            data["reference"]
        )

        cds_models = build_cds_models(
            genbank_record
        )

        results = analyze_amino_acid_mutations(
            data,
            annotation_results,
            coordinate_map,
            cds_models
        )

        print_amino_acid_analysis_report(results)

    except (OSError, ValueError) as error:

        print(f"\nAmino acid analysis failed: {error}")

        raise SystemExit(1)
