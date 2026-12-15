
"""Compare nucleotide and amino acid mutation profiles."""

from collections import Counter, defaultdict
from itertools import combinations

from src.config import (
    VARIANTS,
    GLOBAL_FREQUENCY_GROUP,
    CHARACTERISTIC_FREQUENCY_THRESHOLD,
    MIN_CHARACTERISTIC_CALLABLE_RATIO,
    SIMILARITY_PRECISION,
    MUTATION_PROFILE_TYPES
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


def get_mutation_key(record, analysis_type):
    """Return a unique nucleotide or protein mutation key."""

    if analysis_type == "nucleotide":
        return record["Mutation_ID"]

    if analysis_type == "amino_acid":
        return (
            record["Protein_ID"],
            record["Amino_Acid_Change"]
        )

    raise ValueError(
        f"Unsupported analysis type: {analysis_type}"
    )


def build_frequency_index(records, analysis_type):
    """Index frequency records by mutation and group."""

    index = defaultdict(dict)

    for record in records:

        key = get_mutation_key(
            record,
            analysis_type
        )

        group = record["Group"]

        if group in index[key]:
            raise ValueError(
                f"Duplicate frequency record: {key}, {group}"
            )

        index[key][group] = record

    expected_groups = {
        GLOBAL_FREQUENCY_GROUP,
        *VARIANTS
    }

    for key, group_records in index.items():

        if set(group_records) != expected_groups:
            raise ValueError(
                f"Incomplete frequency groups: {key}"
            )

    return dict(index)


def classify_mutation_profile(group_records):
    """Classify the observed distribution of a mutation."""

    present_variants = [
        variant
        for variant in VARIANTS
        if group_records[variant]["Carrier_Count"] > 0
    ]

    global_record = group_records[
        GLOBAL_FREQUENCY_GROUP
    ]

    total = global_record["Total_Genomes"]
    carriers = global_record["Carrier_Count"]

    if total > 0 and carriers == total:
        profile_type = "universal"

    elif len(present_variants) == len(VARIANTS):
        profile_type = "common"

    elif len(present_variants) > 1:
        profile_type = "shared"

    elif len(present_variants) == 1:
        profile_type = "variant_specific"

    else:
        profile_type = "unobserved"

    return profile_type, present_variants


def identify_characteristic_variant(group_records):
    """Identify a conservative characteristic mutation candidate."""

    for variant in VARIANTS:

        target = group_records[variant]

        frequency = target["Callable_Frequency"]

        if frequency is None:
            continue

        if frequency < CHARACTERISTIC_FREQUENCY_THRESHOLD:
            continue

        sufficiently_callable = all(
            group_records[group]["Total_Genomes"] > 0
            and (
                group_records[group]["Callable_Genomes"]
                / group_records[group]["Total_Genomes"]
                >= MIN_CHARACTERISTIC_CALLABLE_RATIO
            )
            for group in VARIANTS
        )

        if not sufficiently_callable:
            continue

        absent_elsewhere = all(
            group_records[other]["Carrier_Count"] == 0
            and group_records[other]["Unknown_Count"] == 0
            for other in VARIANTS
            if other != variant
        )

        if absent_elsewhere:
            return variant

    return ""


def create_mutation_profiles(index):
    """Create cross-variant mutation profile records."""

    profiles = []

    for key, group_records in index.items():

        global_record = group_records[
            GLOBAL_FREQUENCY_GROUP
        ]

        profile_type, present_variants = (
            classify_mutation_profile(group_records)
        )

        characteristic_variant = (
            identify_characteristic_variant(
                group_records
            )
        )

        profile = global_record.copy()

        profile.update({
            "Profile_Type": profile_type,
            "Present_Variants": ";".join(
                present_variants
            ),
            "Variant_Count": len(present_variants),
            "Specific_Variant": (
                present_variants[0]
                if len(present_variants) == 1
                else ""
            ),
            "Is_Characteristic": bool(
                characteristic_variant
            ),
            "Characteristic_Variant": (
                characteristic_variant
            ),
            "Has_Unknown_Observations": (
                global_record["Unknown_Count"] > 0
            )
        })

        for variant in VARIANTS:

            record = group_records[variant]

            profile[f"{variant}_Carrier_Count"] = (
                record["Carrier_Count"]
            )

            profile[f"{variant}_Callable_Genomes"] = (
                record["Callable_Genomes"]
            )

            profile[f"{variant}_Unknown_Count"] = (
                record["Unknown_Count"]
            )

            profile[f"{variant}_Raw_Frequency"] = (
                record["Raw_Frequency"]
            )

            profile[f"{variant}_Callable_Frequency"] = (
                record["Callable_Frequency"]
            )

        profiles.append(profile)

    return profiles


def build_variant_mutation_sets(index):
    """Build observed mutation sets for each variant."""

    mutation_sets = {
        variant: set()
        for variant in VARIANTS
    }

    for key, group_records in index.items():

        for variant in VARIANTS:

            if group_records[variant]["Carrier_Count"] > 0:

                mutation_sets[variant].add(key)

    return mutation_sets


def calculate_jaccard_similarity(first, second):
    """Calculate Jaccard similarity between mutation sets."""

    union = first | second

    if not union:
        return None

    return len(first & second) / len(union)


def compare_variant_pairs(mutation_sets, index):
    """Compare every pair of variant mutation profiles."""

    comparisons = []

    for first, second in combinations(VARIANTS, 2):

        # Exclude mutations with uncertain absence
        # in either of the compared variants.
        comparable_keys = {
            key
            for key, records in index.items()
            if all(
                records[variant]["Carrier_Count"] > 0
                or records[variant]["Unknown_Count"] == 0
                for variant in (first, second)
            )
        }

        first_set = (
            mutation_sets[first] & comparable_keys
        )

        second_set = (
            mutation_sets[second] & comparable_keys
        )

        shared = first_set & second_set

        first_only = first_set - second_set

        second_only = second_set - first_set

        union = first_set | second_set

        similarity = calculate_jaccard_similarity(
            first_set,
            second_set
        )

        comparisons.append({
            "Variant_A": first,
            "Variant_B": second,
            "Variant_A_Mutations": len(first_set),
            "Variant_B_Mutations": len(second_set),
            "Shared_Mutations": len(shared),
            "Variant_A_Only": len(first_only),
            "Variant_B_Only": len(second_only),
            "Union_Mutations": len(union),
            "Excluded_Unknown_Mutations": (
                len(index) - len(comparable_keys)
            ),
            "Jaccard_Similarity": (
                round(similarity, SIMILARITY_PRECISION)
                if similarity is not None
                else None
            ),
            "Jaccard_Distance": (
                round(1 - similarity, SIMILARITY_PRECISION)
                if similarity is not None
                else None
            )
        })

    return comparisons


def summarize_variant_profiles(profiles, mutation_sets):
    """Summarize mutation profiles for each variant."""

    summaries = []

    for variant in VARIANTS:

        observed = len(mutation_sets[variant])

        specific = [
            profile
            for profile in profiles
            if profile["Specific_Variant"] == variant
        ]

        characteristic = [
            profile
            for profile in profiles
            if profile["Characteristic_Variant"] == variant
        ]

        summaries.append({
            "Variant": variant,
            "Observed_Mutations": observed,
            "Variant_Specific_Mutations": len(specific),
            "Characteristic_Mutations": len(characteristic),
            "Shared_Mutations": observed - len(specific)
        })

    return summaries


def compare_mutation_profiles(records, analysis_type):
    """Run mutation profile comparison for one analysis type."""

    index = build_frequency_index(
        records,
        analysis_type
    )

    profiles = create_mutation_profiles(index)

    mutation_sets = build_variant_mutation_sets(index)

    pairwise_comparisons = compare_variant_pairs(
        mutation_sets,
        index
    )

    variant_summaries = summarize_variant_profiles(
        profiles,
        mutation_sets
    )

    profile_counts = Counter(
        profile["Profile_Type"]
        for profile in profiles
    )

    return {
        "profiles": profiles,
        "variant_summaries": variant_summaries,
        "pairwise_comparisons": pairwise_comparisons,
        "profile_counts": dict(profile_counts),
        "total_unique_mutations": len(profiles),
        "total_characteristic_mutations": sum(
            profile["Is_Characteristic"]
            for profile in profiles
        )
    }


def compare_variants(frequency_results):
    """Compare whole-genome, Spike and RBD mutation profiles."""

    nucleotide = frequency_results[
        "nucleotide_frequencies"
    ]

    amino_acid = frequency_results[
        "amino_acid_frequencies"
    ]

    spike_nucleotide = [
        record
        for record in nucleotide
        if "S" in record["Genomic_Regions"].split(";")
    ]

    rbd_nucleotide = [
        record
        for record in nucleotide
        if "Spike_RBD" in record[
            "Genomic_Subregions"
        ].split(";")
    ]

    spike_amino_acid = [
        record
        for record in amino_acid
        if record["Gene"] == "S"
    ]

    return {
        "nucleotide": compare_mutation_profiles(
            nucleotide,
            "nucleotide"
        ),
        "amino_acid": compare_mutation_profiles(
            amino_acid,
            "amino_acid"
        ),
        "spike_nucleotide": compare_mutation_profiles(
            spike_nucleotide,
            "nucleotide"
        ),
        "rbd_nucleotide": compare_mutation_profiles(
            rbd_nucleotide,
            "nucleotide"
        ),
        "spike_amino_acid": compare_mutation_profiles(
            spike_amino_acid,
            "amino_acid"
        )
    }


def print_profile_summary(title, results):
    """Print mutation profile and variant summaries."""

    print(f"\n{title}")
    print("-" * 65)

    print(
        "Unique mutations:",
        results["total_unique_mutations"]
    )

    for profile_type in MUTATION_PROFILE_TYPES:

        count = results["profile_counts"].get(
            profile_type, 0
        )

        print(f"{profile_type:<25}: {count}")

    print(
        "Characteristic mutations:",
        results["total_characteristic_mutations"]
    )

    print("\nVARIANT PROFILE SUMMARY")
    print("-" * 65)

    print(
        f"{'Variant':<12}"
        f"{'Observed':>10}"
        f"{'Specific':>10}"
        f"{'Shared':>10}"
        f"{'Character.':>12}"
    )

    for record in results["variant_summaries"]:

        print(
            f"{record['Variant']:<12}"
            f"{record['Observed_Mutations']:>10}"
            f"{record['Variant_Specific_Mutations']:>10}"
            f"{record['Shared_Mutations']:>10}"
            f"{record['Characteristic_Mutations']:>12}"
        )

    print("\nPAIRWISE JACCARD SIMILARITY")
    print("-" * 65)

    for record in results["pairwise_comparisons"]:

        pair = (
            f"{record['Variant_A']} - "
            f"{record['Variant_B']}"
        )

        similarity = record["Jaccard_Similarity"]

        similarity_text = (
            f"{similarity:.4f}"
            if similarity is not None
            else "N/A"
        )

        print(
            f"{pair:<25}"
            f"{similarity_text:>10}"
            f" | Shared: {record['Shared_Mutations']}"
        )


def print_variant_comparison_report(results):
    """Print complete variant comparison results."""

    print("\nVARIANT COMPARISON REPORT")
    print("=" * 65)

    sections = {
        "nucleotide": "GLOBAL NUCLEOTIDE PROFILES",
        "amino_acid": "GLOBAL AMINO ACID PROFILES",
        "spike_nucleotide": "SPIKE NUCLEOTIDE PROFILES",
        "rbd_nucleotide": "RBD NUCLEOTIDE PROFILES",
        "spike_amino_acid": "SPIKE AMINO ACID PROFILES"
    }

    for key, title in sections.items():

        print_profile_summary(
            title,
            results[key]
        )

    print("\nCHARACTERISTIC SPIKE AA MUTATIONS")
    print("-" * 65)

    profiles = results[
        "spike_amino_acid"
    ]["profiles"]

    for variant in VARIANTS:

        changes = sorted({
            profile["Amino_Acid_Change"]
            for profile in profiles
            if profile["Characteristic_Variant"] == variant
        })

        print(
            f"{variant:<12}: "
            f"{', '.join(changes) if changes else 'None'}"
        )

    print("\nCONSISTENCY CHECK")
    print("-" * 65)

    expected_pairs = (
        len(VARIANTS) * (len(VARIANTS) - 1) // 2
    )

    for key, result in results.items():

        if sum(
            result["profile_counts"].values()
        ) != result["total_unique_mutations"]:

            raise ValueError(
                f"Profile count mismatch: {key}"
            )

        if len(
            result["pairwise_comparisons"]
        ) != expected_pairs:

            raise ValueError(
                f"Pairwise count mismatch: {key}"
            )

    print("Variant comparison consistency: PASSED")

    print("=" * 65)
    print("Variant comparison: SUCCESS")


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

        results = compare_variants(
            frequency_results
        )

        print_variant_comparison_report(results)

    except (OSError, ValueError) as error:

        print(f"\nVariant comparison failed: {error}")

        raise SystemExit(1)
