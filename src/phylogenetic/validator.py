"""Validate genomic data and configuration for phylogenetic analysis."""

from src.config import (
    REFERENCE_SEQUENCE_ID,
    STANDARD_NUCLEOTIDES,
    VARIANT_ORDER,
    CONSERVATION_THRESHOLD,
    CONSERVATION_MIN_CALLABLE_RATIO,
    CONSERVATION_MIN_REGION_LENGTH,
    CONSERVATION_WINDOW_SIZE,
    PHYLOGENETIC_DISTANCE_MODELS,
    PHYLOGENETIC_DEFAULT_DISTANCE_MODEL,
    PHYLOGENETIC_GAP_POLICY,
    PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO,
    PHYLOGENETIC_DISTANCE_PRECISION,
    PHYLOGENETIC_TREE_METHODS,
    PHYLOGENETIC_BOOTSTRAP_REPLICATES,
    PHYLOGENETIC_RANDOM_SEED
)

from src.mutation.validator import validate_mutation_input

from src.phylogenetic.loader import load_phylogenetic_data


# ============================================================
# METADATA VALIDATION
# ============================================================

def validate_phylogenetic_metadata(data):
    """Verify metadata variant labels and sequence correspondence."""

    metadata = data["metadata"]
    errors = []

    required_columns = {
        "Sequence_ID",
        "Variant"
    }

    missing_columns = (
        required_columns - set(metadata.columns)
    )

    if missing_columns:
        errors.append(
            f"Missing metadata columns: "
            f"{sorted(missing_columns)}"
        )

        return errors

    for row in metadata.itertuples(index=False):

        sequence_id = str(row.Sequence_ID).strip()
        variant = str(row.Variant).strip().lower()

        if not sequence_id:
            errors.append(
                "Empty metadata sequence identifier detected."
            )
            continue

        if variant not in VARIANT_ORDER:
            errors.append(
                f"Invalid metadata variant for "
                f"{sequence_id}: {variant}"
            )
            continue

        if sequence_id == REFERENCE_SEQUENCE_ID:
            expected_variant = "reference"

        else:
            expected_variant = (
                sequence_id.split("_", 1)[0].lower()
            )

        if variant != expected_variant:
            errors.append(
                f"Variant mismatch for {sequence_id}: "
                f"expected {expected_variant}, "
                f"found {variant}"
            )

    return errors


# ============================================================
# CALLABLE NUCLEOTIDE VALIDATION
# ============================================================

def validate_callable_nucleotides(data):
    """Verify that each genome contains callable nucleotides."""

    errors = []

    for record in data["sequences"]:

        sequence = str(record.seq)

        callable_count = sum(
            nucleotide in STANDARD_NUCLEOTIDES
            for nucleotide in sequence
        )

        if callable_count == 0:
            errors.append(
                f"No callable nucleotides found in "
                f"{record.id}"
            )

    return errors


# ============================================================
# CONFIGURATION VALIDATION
# ============================================================

def validate_phylogenetic_configuration():
    """Validate phylogenetic analysis parameters."""

    errors = []

    # Conservation parameters
    if not 0 < CONSERVATION_THRESHOLD <= 1:
        errors.append(
            "Conservation threshold must be in (0, 1]."
        )

    if not 0 < CONSERVATION_MIN_CALLABLE_RATIO <= 1:
        errors.append(
            "Conservation callable ratio must be in (0, 1]."
        )

    if CONSERVATION_MIN_REGION_LENGTH < 1:
        errors.append(
            "Minimum conserved region length must be positive."
        )

    if CONSERVATION_WINDOW_SIZE < 1:
        errors.append(
            "Conservation window size must be positive."
        )

    # Genetic distance parameters
    supported_models = {
        "p_distance",
        "jukes_cantor"
    }

    if (
        not PHYLOGENETIC_DISTANCE_MODELS
        or not set(PHYLOGENETIC_DISTANCE_MODELS)
        .issubset(supported_models)
    ):
        errors.append(
            "Unsupported genetic distance model."
        )

    if (
        PHYLOGENETIC_DEFAULT_DISTANCE_MODEL
        not in PHYLOGENETIC_DISTANCE_MODELS
    ):
        errors.append(
            "Invalid default genetic distance model."
        )

    if PHYLOGENETIC_GAP_POLICY != "pairwise_deletion":
        errors.append(
            "Unsupported gap handling policy."
        )

    if not 0 < PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO <= 1:
        errors.append(
            "Pairwise callable ratio must be in (0, 1]."
        )

    if PHYLOGENETIC_DISTANCE_PRECISION < 0:
        errors.append(
            "Distance precision cannot be negative."
        )

    # Phylogenetic tree parameters
    supported_tree_methods = {
        "upgma",
        "neighbor_joining"
    }

    if (
        not PHYLOGENETIC_TREE_METHODS
        or not set(PHYLOGENETIC_TREE_METHODS)
        .issubset(supported_tree_methods)
    ):
        errors.append(
            "Unsupported phylogenetic tree method."
        )

    # Bootstrap parameters
    if PHYLOGENETIC_BOOTSTRAP_REPLICATES < 1:
        errors.append(
            "Bootstrap replicate count must be positive."
        )

    if (
        not isinstance(PHYLOGENETIC_RANDOM_SEED, int)
        or PHYLOGENETIC_RANDOM_SEED < 0
    ):
        errors.append(
            "Random seed must be a non-negative integer."
        )

    return errors


# ============================================================
# MAIN PHYLOGENETIC VALIDATION
# ============================================================

def validate_phylogenetic_input(data):
    """Perform complete phylogenetic input validation."""

    errors = []

    # Reuse existing genomic validation
    _, genomic_errors = validate_mutation_input(data)

    errors.extend(genomic_errors)

    # Phylogenetic-specific validation
    errors.extend(
        validate_phylogenetic_metadata(data)
    )

    errors.extend(
        validate_callable_nucleotides(data)
    )

    errors.extend(
        validate_phylogenetic_configuration()
    )

    return not errors, errors


# ============================================================
# VALIDATION REPORT
# ============================================================

def print_phylogenetic_validation_report(
    data,
    passed,
    errors
):
    """Print phylogenetic validation results."""

    print("\nPHYLOGENETIC VALIDATION REPORT")
    print("=" * 65)

    print("\nDATASET SUMMARY")
    print("-" * 65)

    print(
        f"Total sequences        : "
        f"{len(data['sequences'])}"
    )

    print(
        f"Metadata records       : "
        f"{len(data['metadata'])}"
    )

    print(
        f"Reference ID           : "
        f"{data['reference'].id}"
    )

    print(
        f"Alignment length       : "
        f"{len(data['reference'].seq)}"
    )

    print("\nCONFIGURATION SUMMARY")
    print("-" * 65)

    print(
        f"Distance model         : "
        f"{PHYLOGENETIC_DEFAULT_DISTANCE_MODEL}"
    )

    print(
        f"Gap policy             : "
        f"{PHYLOGENETIC_GAP_POLICY}"
    )

    print(
        f"Conservation threshold : "
        f"{CONSERVATION_THRESHOLD:.0%}"
    )

    print(
        f"Minimum callable ratio : "
        f"{PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO:.0%}"
    )

    print(
        f"Bootstrap replicates   : "
        f"{PHYLOGENETIC_BOOTSTRAP_REPLICATES}"
    )

    print("\nVALIDATION RESULTS")
    print("-" * 65)

    if errors:

        for error in errors:
            print(f"- {error}")

    else:
        print("All genomic validation checks passed.")
        print("All metadata validation checks passed.")
        print("All callable nucleotide checks passed.")
        print("All configuration validation checks passed.")

    print(f"\nTotal validation errors: {len(errors)}")

    print("=" * 65)

    status = "PASSED" if passed else "FAILED"

    print(f"Phylogenetic input validation: {status}")


# ============================================================
# STANDALONE EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        data = load_phylogenetic_data()

        passed, errors = validate_phylogenetic_input(data)

        print_phylogenetic_validation_report(
            data,
            passed,
            errors
        )

        if not passed:
            raise SystemExit(1)

    except (OSError, ValueError) as error:

        print(f"\nPhylogenetic validation failed: {error}")

        raise SystemExit(1)