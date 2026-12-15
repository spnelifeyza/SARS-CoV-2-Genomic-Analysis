
"""Calculate descriptive statistics for mutation analysis."""

from collections import Counter, defaultdict
from statistics import mean, median, stdev

from src.config import (
    VARIANTS,
    REFERENCE_GENOME_LENGTH,
    MUTATION_TYPES,
    GENOMIC_REGIONS,
    GENOMIC_SUBREGIONS,
    AMINO_ACID_EFFECTS,
    GLOBAL_FREQUENCY_GROUP,
    STATISTICS_PRECISION,
    MUTATION_DENSITY_SCALE,
    PURINES,
    PYRIMIDINES,
    SUBSTITUTION_TYPES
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

from src.mutation.frequency_analyzer import (
    analyze_mutation_frequencies
)

from src.mutation.variant_comparator import compare_variants


def round_value(value):
    """Round a numeric statistic."""

    if value is None:
        return None

    return round(value, STATISTICS_PRECISION)


def safe_divide(numerator, denominator):
    """Perform division safely."""

    if denominator == 0:
        return None

    return round_value(numerator / denominator)


def calculate_percentage(count, total):
    """Calculate a percentage."""

    return safe_divide(count * 100, total)


def calculate_descriptive_statistics(values):
    """Calculate descriptive statistics for numeric observations."""

    if not values:

        return {
            "Count": 0,
            "Total": 0,
            "Mean": None,
            "Median": None,
            "Minimum": None,
            "Maximum": None,
            "Standard_Deviation": None
        }

    return {
        "Count": len(values),
        "Total": sum(values),
        "Mean": round_value(mean(values)),
        "Median": round_value(median(values)),
        "Minimum": min(values),
        "Maximum": max(values),
        "Standard_Deviation": (
            round_value(stdev(values))
            if len(values) > 1
            else None
        )
    }


def calculate_dataset_statistics(data, coordinate_map):
    """Summarize the analyzed genomic dataset."""

    return {
        "Reference_ID": data["reference"].id,
        "Total_Genomes": len(data["sequences"]),
        "Reference_Count": 1,
        "Query_Genomes": len(data["query_sequences"]),
        "Variant_Count": len(VARIANTS),
        "Reference_Length": coordinate_map["reference_length"],
        "Alignment_Length": coordinate_map["alignment_length"],
        "Reference_Gap_Count": coordinate_map["gap_count"]
    }


def calculate_mutation_summary(annotation_results):
    """Summarize nucleotide mutation events."""

    mutations = annotation_results["mutations"]

    unique_mutations = {
        mutation["Mutation_ID"]
        for mutation in mutations
    }

    type_counts = Counter(
        mutation["Mutation_Type"]
        for mutation in mutations
    )

    total = len(mutations)

    return {
        "Total_Mutation_Events": total,
        "Unique_Mutations": len(unique_mutations),
        "Substitution_Count": type_counts["substitution"],
        "Insertion_Count": type_counts["insertion"],
        "Deletion_Count": type_counts["deletion"],
        "Coding_Mutations": sum(
            mutation["Region_Type"] == "coding"
            for mutation in mutations
        ),
        "Non_Coding_Mutations": sum(
            mutation["Region_Type"] == "non_coding"
            for mutation in mutations
        ),
        "Mixed_Region_Mutations": sum(
            mutation["Region_Type"] == "mixed"
            for mutation in mutations
        )
    }


def calculate_genome_statistics(data, annotation_results):
    """Calculate mutation statistics for each query genome."""

    mutations_by_sequence = defaultdict(list)

    for mutation in annotation_results["mutations"]:

        mutations_by_sequence[
            mutation["Sequence_ID"]
        ].append(mutation)

    records = []

    for query in data["query_sequences"]:

        mutations = mutations_by_sequence[query.id]

        variant, _, accession = query.id.partition("_")

        type_counts = Counter(
            mutation["Mutation_Type"]
            for mutation in mutations
        )

        total = len(mutations)

        spike_count = sum(
            "S" in mutation["Genomic_Regions"].split(";")
            for mutation in mutations
        )

        rbd_count = sum(
            "Spike_RBD" in
            mutation["Genomic_Subregions"].split(";")
            for mutation in mutations
        )

        records.append({
            "Sequence_ID": query.id,
            "Variant": variant.lower(),
            "Accession": accession,
            "Total_Mutations": total,
            "Unique_Mutations": len({
                mutation["Mutation_ID"]
                for mutation in mutations
            }),
            "Substitution_Count": type_counts["substitution"],
            "Insertion_Count": type_counts["insertion"],
            "Deletion_Count": type_counts["deletion"],
            "Inserted_Bases": sum(
                mutation["Mutation_Length"]
                for mutation in mutations
                if mutation["Mutation_Type"] == "insertion"
            ),
            "Deleted_Bases": sum(
                mutation["Mutation_Length"]
                for mutation in mutations
                if mutation["Mutation_Type"] == "deletion"
            ),
            "Spike_Mutations": spike_count,
            "RBD_Mutations": rbd_count,
            "Mutations_Per_Kb": safe_divide(
                total * MUTATION_DENSITY_SCALE,
                REFERENCE_GENOME_LENGTH
            )
        })

    return records


def calculate_variant_statistics(
    genome_statistics,
    annotation_results
):
    """Calculate descriptive statistics for each variant."""

    mutations = annotation_results["mutations"]

    records = []

    for variant in VARIANTS:

        genomes = [
            record
            for record in genome_statistics
            if record["Variant"] == variant
        ]

        variant_mutations = [
            mutation
            for mutation in mutations
            if mutation["Variant"] == variant
        ]

        values = [
            record["Total_Mutations"]
            for record in genomes
        ]

        descriptive = calculate_descriptive_statistics(
            values
        )

        type_counts = Counter(
            mutation["Mutation_Type"]
            for mutation in variant_mutations
        )

        record = {
            "Variant": variant,
            "Genome_Count": len(genomes),
            "Total_Mutations": len(variant_mutations),
            "Unique_Mutations": len({
                mutation["Mutation_ID"]
                for mutation in variant_mutations
            }),
            "Mean_Mutations": descriptive["Mean"],
            "Median_Mutations": descriptive["Median"],
            "Minimum_Mutations": descriptive["Minimum"],
            "Maximum_Mutations": descriptive["Maximum"],
            "Standard_Deviation": descriptive[
                "Standard_Deviation"
            ],
            "Substitution_Count": type_counts["substitution"],
            "Insertion_Count": type_counts["insertion"],
            "Deletion_Count": type_counts["deletion"],
            "Spike_Mutations": sum(
                genome["Spike_Mutations"]
                for genome in genomes
            ),
            "RBD_Mutations": sum(
                genome["RBD_Mutations"]
                for genome in genomes
            ),
            "Mutations_Per_Kb_Per_Genome": safe_divide(
                len(variant_mutations) * MUTATION_DENSITY_SCALE,
                REFERENCE_GENOME_LENGTH * len(genomes)
            )
        }

        records.append(record)

    return records


def calculate_mutation_type_statistics(annotation_results):
    """Calculate mutation event and affected-base distributions."""

    mutations = annotation_results["mutations"]

    total = len(mutations)

    records = []

    for mutation_type in MUTATION_TYPES:

        selected = [
            mutation
            for mutation in mutations
            if mutation["Mutation_Type"] == mutation_type
        ]

        lengths = [
            mutation["Mutation_Length"]
            for mutation in selected
        ]

        records.append({
            "Mutation_Type": mutation_type,
            "Event_Count": len(selected),
            "Unique_Mutations": len({
                mutation["Mutation_ID"]
                for mutation in selected
            }),
            "Affected_Bases": sum(lengths),
            "Percentage": calculate_percentage(
                len(selected), total
            ),
            "Mean_Event_Length": (
                round_value(mean(lengths))
                if lengths else None
            ),
            "Maximum_Event_Length": (
                max(lengths)
                if lengths else None
            )
        })

    return records


def calculate_region_statistics(
    annotation_results,
    genome_statistics
):
    """Calculate global and variant-specific region statistics."""

    mutations = annotation_results["mutations"]

    regions = [
        (name, coordinates, "region")
        for name, coordinates in GENOMIC_REGIONS.items()
    ]

    regions.extend([
        (name, coordinates, "subregion")
        for name, coordinates in GENOMIC_SUBREGIONS.items()
    ])

    regions.append(
        ("Intergenic", None, "region")
    )

    records = []

    for group in [GLOBAL_FREQUENCY_GROUP, *VARIANTS]:

        if group == GLOBAL_FREQUENCY_GROUP:

            group_mutations = mutations
            genome_count = len(genome_statistics)

        else:

            group_mutations = [
                mutation
                for mutation in mutations
                if mutation["Variant"] == group
            ]

            genome_count = sum(
                genome["Variant"] == group
                for genome in genome_statistics
            )

        for region, coordinates, region_type in regions:

            field = (
                "Genomic_Subregions"
                if region_type == "subregion"
                else "Genomic_Regions"
            )

            selected = [
                mutation
                for mutation in group_mutations
                if region in mutation[field].split(";")
            ]

            length = (
                coordinates[1] - coordinates[0] + 1
                if coordinates is not None
                else None
            )

            count = len(selected)

            type_counts = Counter(
                mutation["Mutation_Type"]
                for mutation in selected
            )

            records.append({
                "Group": group,
                "Region": region,
                "Region_Category": region_type,
                "Reference_Start": (
                    coordinates[0]
                    if coordinates else None
                ),
                "Reference_End": (
                    coordinates[1]
                    if coordinates else None
                ),
                "Region_Length": length,
                "Genome_Count": genome_count,
                "Mutation_Events": count,
                "Unique_Mutations": len({
                    mutation["Mutation_ID"]
                    for mutation in selected
                }),
                "Substitution_Count": type_counts["substitution"],
                "Insertion_Count": type_counts["insertion"],
                "Deletion_Count": type_counts["deletion"],
                "Percentage": calculate_percentage(
                    count,
                    len(group_mutations)
                ),
                "Mutations_Per_Kb": (
                    safe_divide(
                        count * MUTATION_DENSITY_SCALE,
                        length
                    )
                    if length else None
                ),
                "Mutations_Per_Kb_Per_Genome": (
                    safe_divide(
                        count * MUTATION_DENSITY_SCALE,
                        length * genome_count
                    )
                    if length else None
                )
            })

    return records


def classify_substitution(reference_base, alternate_base):
    """Classify a substitution as transition or transversion."""

    if reference_base == alternate_base:

        raise ValueError(
            "Substitution bases must differ."
        )

    if (
        reference_base not in PURINES | PYRIMIDINES
        or alternate_base not in PURINES | PYRIMIDINES
    ):

        raise ValueError(
            "Invalid substitution nucleotide."
        )

    if (
        reference_base in PURINES
        and alternate_base in PURINES
    ) or (
        reference_base in PYRIMIDINES
        and alternate_base in PYRIMIDINES
    ):

        return "transition"

    return "transversion"


def calculate_substitution_statistics(annotation_results):
    """Calculate substitution spectra and Ti/Tv ratios."""

    substitutions = [
        mutation
        for mutation in annotation_results["mutations"]
        if mutation["Mutation_Type"] == "substitution"
    ]

    spectrum_records = []
    titv_records = []

    for group in [GLOBAL_FREQUENCY_GROUP, *VARIANTS]:

        selected = [
            mutation
            for mutation in substitutions
            if (
                group == GLOBAL_FREQUENCY_GROUP
                or mutation["Variant"] == group
            )
        ]

        spectrum = Counter()
        categories = Counter()

        for mutation in selected:

            reference = mutation["Reference_Allele"]
            alternate = mutation["Alternate_Allele"]

            category = classify_substitution(
                reference,
                alternate
            )

            spectrum[f"{reference}>{alternate}"] += 1
            categories[category] += 1

        total = len(selected)

        for substitution in SUBSTITUTION_TYPES:

            reference, alternate = substitution.split(">")

            count = spectrum[substitution]

            spectrum_records.append({
                "Group": group,
                "Substitution": substitution,
                "Reference_Base": reference,
                "Alternate_Base": alternate,
                "Category": classify_substitution(
                    reference, alternate
                ),
                "Count": count,
                "Percentage": calculate_percentage(
                    count, total
                )
            })

        transitions = categories["transition"]
        transversions = categories["transversion"]

        titv_records.append({
            "Group": group,
            "Total_Substitutions": total,
            "Transition_Count": transitions,
            "Transversion_Count": transversions,
            "Transition_Percentage": calculate_percentage(
                transitions, total
            ),
            "Transversion_Percentage": calculate_percentage(
                transversions, total
            ),
            "Ti_Tv_Ratio": safe_divide(
                transitions, transversions
            )
        })

    return {
        "substitution_spectrum": spectrum_records,
        "titv_statistics": titv_records
    }


def calculate_amino_acid_statistics(amino_acid_results):
    """Summarize protein consequences and AA observations."""

    effects = amino_acid_results["effects"]

    effect_records = []

    for group in [GLOBAL_FREQUENCY_GROUP, *VARIANTS]:

        selected = [
            effect
            for effect in effects
            if (
                group == GLOBAL_FREQUENCY_GROUP
                or effect["Variant"] == group
            )
        ]

        counts = Counter(
            effect["Mutation_Effect"]
            for effect in selected
        )

        for effect_type in AMINO_ACID_EFFECTS:

            count = counts[effect_type]

            effect_records.append({
                "Group": group,
                "Mutation_Effect": effect_type,
                "Effect_Count": count,
                "Percentage": calculate_percentage(
                    count, len(selected)
                )
            })

    raw_aa_records = [
        effect
        for effect in effects
        if (
            effect["Amino_Acid_Change"]
            and effect["Mutation_Effect"] != "synonymous"
        )
    ]

    unique_observations = {
        (
            effect["Sequence_ID"],
            effect["Protein_ID"],
            effect["Amino_Acid_Change"]
        )
        for effect in raw_aa_records
    }

    unique_changes = {
        (
            effect["Protein_ID"],
            effect["Amino_Acid_Change"]
        )
        for effect in raw_aa_records
    }

    protein_groups = defaultdict(list)

    for effect in effects:

        if effect["Protein_ID"]:

            protein_groups[
                effect["Protein_ID"]
            ].append(effect)

    protein_records = []

    for protein_id, records in protein_groups.items():

        changes = [
            record
            for record in records
            if (
                record["Amino_Acid_Change"]
                and record["Mutation_Effect"] != "synonymous"
            )
        ]

        protein_records.append({
            "Gene": records[0]["Gene"],
            "Protein_ID": protein_id,
            "Protein_Product": records[0]["Protein_Product"],
            "Effect_Records": len(records),
            "Raw_AA_Observations": len(changes),
            "Unique_AA_Observations": len({
                (
                    record["Sequence_ID"],
                    record["Amino_Acid_Change"]
                )
                for record in changes
            }),
            "Unique_AA_Changes": len({
                record["Amino_Acid_Change"]
                for record in changes
            })
        })

    return {
        "summary": {
            "CDS_Count": amino_acid_results["cds_count"],
            "Total_Effect_Records": len(effects),
            "Raw_AA_Observations": len(raw_aa_records),
            "Unique_AA_Observations": len(unique_observations),
            "Duplicate_AA_Observations": (
                len(raw_aa_records) - len(unique_observations)
            ),
            "Unique_AA_Changes": len(unique_changes)
        },
        "effect_statistics": effect_records,
        "protein_statistics": protein_records
    }


def calculate_frequency_statistics(frequency_results):
    """Summarize mutation frequencies and callability."""

    records = []

    sources = {
        "nucleotide": frequency_results[
            "nucleotide_frequencies"
        ],
        "amino_acid": frequency_results[
            "amino_acid_frequencies"
        ]
    }

    for analysis_type, frequencies in sources.items():

        for group in [GLOBAL_FREQUENCY_GROUP, *VARIANTS]:

            selected = [
                record
                for record in frequencies
                if record["Group"] == group
            ]

            possible = sum(
                record["Total_Genomes"]
                for record in selected
            )

            callable_count = sum(
                record["Callable_Genomes"]
                for record in selected
            )

            unknown = sum(
                record["Unknown_Count"]
                for record in selected
            )

            carriers = sum(
                record["Carrier_Count"]
                for record in selected
            )

            absent = sum(
                record["Absent_Count"]
                for record in selected
            )

            records.append({
                "Analysis_Type": analysis_type,
                "Group": group,
                "Frequency_Rows": len(selected),
                "Observed_Mutations": sum(
                    record["Carrier_Count"] > 0
                    for record in selected
                ),
                "Possible_Observations": possible,
                "Callable_Observations": callable_count,
                "Carrier_Observations": carriers,
                "Absent_Observations": absent,
                "Unknown_Observations": unknown,
                "Callability_Percentage": calculate_percentage(
                    callable_count, possible
                )
            })

    return records


def calculate_comparison_statistics(comparison_results):
    """Summarize variant comparison results."""

    records = []

    for scope, result in comparison_results.items():

        similarities = [
            pair["Jaccard_Similarity"]
            for pair in result["pairwise_comparisons"]
            if pair["Jaccard_Similarity"] is not None
        ]

        counts = result["profile_counts"]

        records.append({
            "Analysis_Scope": scope,
            "Unique_Mutations": result[
                "total_unique_mutations"
            ],
            "Universal_Mutations": counts.get("universal", 0),
            "Common_Mutations": counts.get("common", 0),
            "Shared_Mutations": counts.get("shared", 0),
            "Variant_Specific_Mutations": counts.get(
                "variant_specific", 0
            ),
            "Unobserved_Mutations": counts.get("unobserved", 0),
            "Characteristic_Mutations": result[
                "total_characteristic_mutations"
            ],
            "Pairwise_Comparisons": len(
                result["pairwise_comparisons"]
            ),
            "Mean_Jaccard_Similarity": (
                round_value(mean(similarities))
                if similarities else None
            ),
            "Minimum_Jaccard_Similarity": (
                min(similarities)
                if similarities else None
            ),
            "Maximum_Jaccard_Similarity": (
                max(similarities)
                if similarities else None
            )
        })

    return records


def calculate_mutation_statistics(
    data,
    coordinate_map,
    annotation_results,
    amino_acid_results,
    frequency_results,
    comparison_results
):
    """Run all descriptive mutation statistics."""

    genome_statistics = calculate_genome_statistics(
        data,
        annotation_results
    )

    substitution_results = calculate_substitution_statistics(
        annotation_results
    )

    return {
        "dataset_summary": calculate_dataset_statistics(
            data, coordinate_map
        ),
        "mutation_summary": calculate_mutation_summary(
            annotation_results
        ),
        "global_descriptive_statistics": (
            calculate_descriptive_statistics([
                genome["Total_Mutations"]
                for genome in genome_statistics
            ])
        ),
        "genome_statistics": genome_statistics,
        "variant_statistics": calculate_variant_statistics(
            genome_statistics,
            annotation_results
        ),
        "mutation_type_statistics": (
            calculate_mutation_type_statistics(
                annotation_results
            )
        ),
        "region_statistics": calculate_region_statistics(
            annotation_results,
            genome_statistics
        ),
        "substitution_spectrum": substitution_results[
            "substitution_spectrum"
        ],
        "titv_statistics": substitution_results[
            "titv_statistics"
        ],
        "amino_acid_statistics": calculate_amino_acid_statistics(
            amino_acid_results
        ),
        "frequency_statistics": calculate_frequency_statistics(
            frequency_results
        ),
        "comparison_statistics": calculate_comparison_statistics(
            comparison_results
        )
    }


def validate_statistics(results):
    """Validate consistency between statistical outputs."""

    total = results["mutation_summary"][
        "Total_Mutation_Events"
    ]

    errors = []

    if sum(
        record["Total_Mutations"]
        for record in results["genome_statistics"]
    ) != total:

        errors.append("Genome mutation totals differ.")

    if sum(
        record["Total_Mutations"]
        for record in results["variant_statistics"]
    ) != total:

        errors.append("Variant mutation totals differ.")

    if sum(
        record["Event_Count"]
        for record in results["mutation_type_statistics"]
    ) != total:

        errors.append("Mutation type totals differ.")

    expected_genomes = results["dataset_summary"][
        "Query_Genomes"
    ]

    if len(results["genome_statistics"]) != expected_genomes:

        errors.append("Genome statistics count differs.")

    global_spectrum = [
        record
        for record in results["substitution_spectrum"]
        if record["Group"] == GLOBAL_FREQUENCY_GROUP
    ]

    substitution_count = results["mutation_summary"][
        "Substitution_Count"
    ]

    if sum(
        record["Count"]
        for record in global_spectrum
    ) != substitution_count:

        errors.append("Substitution spectrum total differs.")

    for record in results["titv_statistics"]:

        if (
            record["Transition_Count"]
            + record["Transversion_Count"]
            != record["Total_Substitutions"]
        ):

            errors.append(
                f"Ti/Tv mismatch: {record['Group']}"
            )

    aa_statistics = results["amino_acid_statistics"]

    global_effects = [
        record
        for record in aa_statistics["effect_statistics"]
        if record["Group"] == GLOBAL_FREQUENCY_GROUP
    ]

    if sum(
        record["Effect_Count"]
        for record in global_effects
    ) != aa_statistics["summary"]["Total_Effect_Records"]:

        errors.append("Amino acid effect totals differ.")

    for record in results["frequency_statistics"]:

        if (
            record["Carrier_Observations"]
            + record["Absent_Observations"]
            + record["Unknown_Observations"]
            != record["Possible_Observations"]
        ):

            errors.append(
                f"Frequency mismatch: "
                f"{record['Analysis_Type']} / {record['Group']}"
            )

        if (
            record["Carrier_Observations"]
            + record["Absent_Observations"]
            != record["Callable_Observations"]
        ):

            errors.append(
                f"Callability mismatch: "
                f"{record['Analysis_Type']} / {record['Group']}"
            )

    for record in results["comparison_statistics"]:

        profile_total = (
            record["Universal_Mutations"]
            + record["Common_Mutations"]
            + record["Shared_Mutations"]
            + record["Variant_Specific_Mutations"]
            + record["Unobserved_Mutations"]
        )

        if profile_total != record["Unique_Mutations"]:

            errors.append(
                f"Profile mismatch: {record['Analysis_Scope']}"
            )

        if (
            record["Characteristic_Mutations"]
            > record["Variant_Specific_Mutations"]
        ):

            errors.append(
                f"Characteristic count mismatch: "
                f"{record['Analysis_Scope']}"
            )

    return not errors, errors


def print_statistics_report(results):
    """Print the descriptive mutation statistics report."""

    print("\nMUTATION STATISTICS REPORT")
    print("=" * 75)

    sections = {
        "DATASET SUMMARY": results["dataset_summary"],
        "MUTATION SUMMARY": results["mutation_summary"],
        "GLOBAL DESCRIPTIVE STATISTICS": results[
            "global_descriptive_statistics"
        ]
    }

    for title, values in sections.items():

        print(f"\n{title}")
        print("-" * 75)

        for key, value in values.items():

            print(
                f"{key.replace('_', ' '):<35}: {value}"
            )

    print("\nVARIANT STATISTICS")
    print("-" * 75)

    print(
        f"{'Variant':<12}"
        f"{'Total':>8}"
        f"{'Unique':>8}"
        f"{'Mean':>10}"
        f"{'Median':>10}"
        f"{'Min':>7}"
        f"{'Max':>7}"
        f"{'SD':>10}"
    )

    for record in results["variant_statistics"]:

        print(
            f"{record['Variant']:<12}"
            f"{record['Total_Mutations']:>8}"
            f"{record['Unique_Mutations']:>8}"
            f"{str(record['Mean_Mutations']):>10}"
            f"{str(record['Median_Mutations']):>10}"
            f"{str(record['Minimum_Mutations']):>7}"
            f"{str(record['Maximum_Mutations']):>7}"
            f"{str(record['Standard_Deviation']):>10}"
        )

    print("\nMUTATION TYPE STATISTICS")
    print("-" * 75)

    for record in results["mutation_type_statistics"]:

        print(
            f"{record['Mutation_Type']:<15}"
            f"Events: {record['Event_Count']:<6}"
            f"Bases: {record['Affected_Bases']:<6}"
            f"Percentage: {record['Percentage']}%"
        )

    print("\nGLOBAL REGION STATISTICS")
    print("-" * 75)

    print(
        f"{'Region':<16}"
        f"{'Length':>10}"
        f"{'Events':>10}"
        f"{'Unique':>10}"
        f"{'Events/Kb':>12}"
        f"{'Per Genome':>13}"
    )

    for record in results["region_statistics"]:

        if record["Group"] != GLOBAL_FREQUENCY_GROUP:
            continue

        print(
            f"{record['Region']:<16}"
            f"{str(record['Region_Length']):>10}"
            f"{record['Mutation_Events']:>10}"
            f"{record['Unique_Mutations']:>10}"
            f"{str(record['Mutations_Per_Kb']):>12}"
            f"{str(record['Mutations_Per_Kb_Per_Genome']):>13}"
        )

    print("\nGLOBAL SUBSTITUTION SPECTRUM")
    print("-" * 75)

    for record in results["substitution_spectrum"]:

        if record["Group"] != GLOBAL_FREQUENCY_GROUP:
            continue

        print(
            f"{record['Substitution']:<10}"
            f"{record['Category']:<18}"
            f"{record['Count']:>6}"
            f" | {record['Percentage']}%"
        )

    print("\nTRANSITION / TRANSVERSION STATISTICS")
    print("-" * 75)

    for record in results["titv_statistics"]:

        print(
            f"{record['Group']:<12}"
            f"Ti: {record['Transition_Count']:<6}"
            f"Tv: {record['Transversion_Count']:<6}"
            f"Ratio: {record['Ti_Tv_Ratio']}"
        )

    print("\nAMINO ACID STATISTICS")
    print("-" * 75)

    for key, value in results[
        "amino_acid_statistics"
    ]["summary"].items():

        print(
            f"{key.replace('_', ' '):<35}: {value}"
        )

    print("\nGLOBAL CALLABILITY STATISTICS")
    print("-" * 75)

    for record in results["frequency_statistics"]:

        if record["Group"] != GLOBAL_FREQUENCY_GROUP:
            continue

        print(
            f"{record['Analysis_Type']:<15}"
            f"Callable: {record['Callable_Observations']}/"
            f"{record['Possible_Observations']}"
            f" | {record['Callability_Percentage']}%"
        )

    print("\nCOMPARISON STATISTICS")
    print("-" * 75)

    for record in results["comparison_statistics"]:

        print(
            f"{record['Analysis_Scope']:<22}"
            f"Unique: {record['Unique_Mutations']:<5}"
            f"Characteristic: {record['Characteristic_Mutations']:<5}"
            f"Mean Jaccard: {record['Mean_Jaccard_Similarity']}"
        )

    print("\nSTATISTICS CONSISTENCY CHECK")
    print("-" * 75)

    passed, errors = validate_statistics(results)

    if not passed:

        raise ValueError(
            "Statistics validation failed:\n"
            + "\n".join(errors)
        )

    print("Statistics consistency: PASSED")

    print("=" * 75)
    print("Mutation statistics: SUCCESS")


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

        frequency_results = analyze_mutation_frequencies(
            data,
            annotation_results,
            amino_acid_results,
            coordinate_map,
            cds_models
        )

        comparison_results = compare_variants(
            frequency_results
        )

        results = calculate_mutation_statistics(
            data,
            coordinate_map,
            annotation_results,
            amino_acid_results,
            frequency_results,
            comparison_results
        )

        print_statistics_report(results)

    except (OSError, ValueError) as error:

        print(f"\nMutation statistics failed: {error}")

        raise SystemExit(1)
