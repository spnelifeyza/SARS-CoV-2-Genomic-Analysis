
"""Generate validated reports for SARS-CoV-2 mutation analysis."""

import hashlib
import json
import os
import tempfile

from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from src.config import (
    BASE_DIR,
    VARIANTS,
    MUTATION_TABLES_DIR,
    MUTATION_COMPARISON_DIR,
    MUTATION_STATISTICS_DIR,
    MUTATION_SUMMARY_FILE,
    MUTATION_EXPORT_MANIFEST,
    MUTATION_FIGURE_MANIFEST,
    MUTATION_REPORTS_DIR,
    MUTATION_REPORT_MANIFEST,
    MUTATION_REPORT_ENCODING,
    MUTATION_REPORT_WIDTH,
    MUTATION_REPORT_TOP_N,
    CHARACTERISTIC_FREQUENCY_THRESHOLD,
    MIN_CHARACTERISTIC_CALLABLE_RATIO
)


COMPARISON_SCOPES = (
    "nucleotide",
    "amino_acid",
    "spike_nucleotide",
    "rbd_nucleotide",
    "spike_amino_acid"
)


# ============================================================
# REPORT UTILITIES
# ============================================================

def load_json(path):
    """Load a JSON analysis file."""

    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(
            f"JSON file not found: {path}"
        )

    with open(path, "r", encoding="utf-8") as file:
        return json.load(file)


def load_csv(directory, filename):
    """Load an exported analysis table."""

    path = Path(directory) / filename

    if not path.is_file():
        raise FileNotFoundError(
            f"CSV file not found: {path}"
        )

    return pd.read_csv(
        path,
        encoding="utf-8-sig"
    )


def get_relative_path(path):
    """Return a project-relative file path."""

    return Path(path).resolve().relative_to(
        BASE_DIR.resolve()
    ).as_posix()


def calculate_file_hash(path):
    """Calculate the SHA-256 checksum of a file."""

    digest = hashlib.sha256()

    with open(path, "rb") as file:

        for chunk in iter(
            lambda: file.read(65536),
            b""
        ):
            digest.update(chunk)

    return digest.hexdigest()


def format_name(value):
    """Convert internal names into readable labels."""

    return str(value).replace("_", " ").title()


def format_value(value):
    """Format numerical and missing report values."""

    if pd.isna(value):
        return "N/A"

    if isinstance(value, float):
        return f"{value:.4f}".rstrip("0").rstrip(".")

    return str(value)


def format_dictionary(data):
    """Format dictionary entries as report lines."""

    return "\n".join(
        f"{format_name(key):<40}: {format_value(value)}"
        for key, value in data.items()
    )


def format_table(data, columns=None):
    """Convert a DataFrame into a readable text table."""

    if columns is not None:
        data = data[columns].copy()
    else:
        data = data.copy()

    if data.empty:
        return "No records available."

    data.columns = [
        str(column).replace("_", " ")
        for column in data.columns
    ]

    return data.to_string(
        index=False,
        na_rep="N/A",
        float_format=lambda value: f"{value:.4f}"
    )


def section(title):
    """Create a formatted report section heading."""

    return (
        "\n"
        + title.upper()
        + "\n"
        + "-" * MUTATION_REPORT_WIDTH
        + "\n"
    )


def create_report_header(title):
    """Create a standardized report header."""

    return (
        "=" * MUTATION_REPORT_WIDTH
        + "\n"
        + "SARS-CoV-2 GENOMIC ANALYSIS\n"
        + title.upper()
        + "\n"
        + "=" * MUTATION_REPORT_WIDTH
        + "\n"
        + "Generated at UTC: "
        + datetime.now(timezone.utc).isoformat()
        + "\n"
    )


def create_report_footer():
    """Create a standardized report footer."""

    return (
        "\n"
        + "=" * MUTATION_REPORT_WIDTH
        + "\nEND OF REPORT\n"
        + "=" * MUTATION_REPORT_WIDTH
        + "\n"
    )


def assemble_report(title, sections):
    """Combine report sections into a complete document."""

    content = create_report_header(title)

    for heading, body in sections:

        content += section(heading)
        content += str(body).rstrip() + "\n"

    content += create_report_footer()

    return content


# ============================================================
# INPUT LOADING AND VALIDATION
# ============================================================

def validate_manifest_files(records):
    """Verify files against their stored manifest metadata."""

    if not records:
        raise ValueError("Manifest contains no file records.")

    seen_paths = set()

    for record in records:

        path = (
            BASE_DIR / record["Relative_Path"]
        ).resolve()

        if not path.is_relative_to(BASE_DIR.resolve()):

            raise ValueError(
                f"File outside project directory: {path}"
            )

        if path in seen_paths:

            raise ValueError(
                f"Duplicate manifest path: {path}"
            )

        seen_paths.add(path)

        if not path.is_file():

            raise FileNotFoundError(
                f"Manifest file not found: {path}"
            )

        if path.stat().st_size != record["File_Size_Bytes"]:

            raise ValueError(
                f"File size mismatch: {path}"
            )

        actual_hash = calculate_file_hash(path)

        if actual_hash != record["SHA256"]:

            raise ValueError(
                f"SHA-256 mismatch: {path}"
            )

    return len(seen_paths)


def validate_analysis_manifests(
    export_manifest,
    figure_manifest
):
    """Validate exported analysis files and figures."""

    export_records = export_manifest["Files"]
    figure_records = figure_manifest["Figures"]

    if len(export_records) != (
        export_manifest["Exported_File_Count"]
    ):

        raise ValueError(
            "Export manifest file count mismatch."
        )

    if len(figure_records) != (
        figure_manifest["Total_Figures"]
    ):

        raise ValueError(
            "Figure manifest file count mismatch."
        )

    if figure_manifest["Status"] != "success":

        raise ValueError(
            "Figure manifest does not indicate success."
        )

    export_count = validate_manifest_files(
        export_records
    )

    figure_count = validate_manifest_files(
        figure_records
    )

    return {
        "Verified_Export_Files": export_count,
        "Verified_Figure_Files": figure_count,
        "Total_Verified_Files": (
            export_count + figure_count
        ),
        "Validation_Status": "passed"
    }


def load_reporting_data():
    """Load all analysis outputs required for reporting."""

    summary = load_json(
        MUTATION_SUMMARY_FILE
    )

    export_manifest = load_json(
        MUTATION_EXPORT_MANIFEST
    )

    figure_manifest = load_json(
        MUTATION_FIGURE_MANIFEST
    )

    validation = validate_analysis_manifests(
        export_manifest,
        figure_manifest
    )

    core_filenames = {
        "coordinate_mapping": "coordinate_mapping.csv",
        "mutation_events": "mutation_events.csv",
        "annotated_mutations": "annotated_mutations.csv",
        "amino_acid_effects": "amino_acid_effects.csv",
        "sequence_columns": "sequence_column_statistics.csv",
        "nucleotide_frequencies": "nucleotide_frequencies.csv",
        "amino_acid_frequencies": "amino_acid_frequencies.csv"
    }

    core_tables = {
        key: load_csv(
            MUTATION_TABLES_DIR,
            filename
        )
        for key, filename in core_filenames.items()
    }

    statistics_filenames = (
        "genome_statistics",
        "variant_statistics",
        "mutation_type_statistics",
        "region_statistics",
        "substitution_spectrum",
        "titv_statistics",
        "amino_acid_effect_statistics",
        "protein_statistics",
        "frequency_statistics",
        "comparison_statistics"
    )

    statistics = {
        name: load_csv(
            MUTATION_STATISTICS_DIR,
            f"{name}.csv"
        )
        for name in statistics_filenames
    }

    comparisons = {}

    for scope in COMPARISON_SCOPES:

        comparisons[scope] = {
            "profiles": load_csv(
                MUTATION_COMPARISON_DIR,
                f"{scope}_profiles.csv"
            ),

            "variant_summary": load_csv(
                MUTATION_COMPARISON_DIR,
                f"{scope}_variant_summary.csv"
            ),

            "pairwise": load_csv(
                MUTATION_COMPARISON_DIR,
                f"{scope}_pairwise.csv"
            )
        }

    return {
        "summary": summary,
        "export_manifest": export_manifest,
        "figure_manifest": figure_manifest,
        "validation": validation,
        "core_tables": core_tables,
        "statistics": statistics,
        "comparisons": comparisons
    }


def validate_reporting_data(data):
    """Check consistency between exported tables and summary."""

    summary = data["summary"]
    core = data["core_tables"]
    statistics = data["statistics"]

    dataset = summary["Dataset_Summary"]
    mutation = summary["Mutation_Summary"]
    amino_acid = summary["Amino_Acid_Summary"]

    checks = {
        "Alignment length": (
            len(core["coordinate_mapping"]),
            dataset["Alignment_Length"]
        ),

        "Query genome count": (
            len(statistics["genome_statistics"]),
            dataset["Query_Genomes"]
        ),

        "Mutation event count": (
            len(core["mutation_events"]),
            mutation["Total_Mutation_Events"]
        ),

        "Annotated mutation count": (
            len(core["annotated_mutations"]),
            mutation["Total_Mutation_Events"]
        ),

        "Unique mutation count": (
            core["mutation_events"]["Mutation_ID"].nunique(),
            mutation["Unique_Mutations"]
        ),

        "Amino acid effect count": (
            len(core["amino_acid_effects"]),
            amino_acid["Total_Effect_Records"]
        ),

        "Genome mutation total": (
            statistics["genome_statistics"][
                "Total_Mutations"
            ].sum(),
            mutation["Total_Mutation_Events"]
        ),

        "Variant mutation total": (
            statistics["variant_statistics"][
                "Total_Mutations"
            ].sum(),
            mutation["Total_Mutation_Events"]
        ),

        "Mutation type total": (
            statistics["mutation_type_statistics"][
                "Event_Count"
            ].sum(),
            mutation["Total_Mutation_Events"]
        )
    }

    for name, (actual, expected) in checks.items():

        if actual != expected:

            raise ValueError(
                f"{name} mismatch: "
                f"expected {expected}, found {actual}"
            )

    for name in (
        "nucleotide_frequencies",
        "amino_acid_frequencies"
    ):

        frequencies = core[name]

        valid_total = (
            frequencies["Carrier_Count"]
            + frequencies["Absent_Count"]
            + frequencies["Unknown_Count"]
            == frequencies["Total_Genomes"]
        ).all()

        valid_callable = (
            frequencies["Carrier_Count"]
            + frequencies["Absent_Count"]
            == frequencies["Callable_Genomes"]
        ).all()

        if not valid_total or not valid_callable:

            raise ValueError(
                f"Frequency consistency failed: {name}"
            )

    return True


# ============================================================
# DATASET AND MUTATION DETECTION REPORTS
# ============================================================

def build_dataset_report(data):
    """Generate the mutation dataset report."""

    summary = data["summary"]

    groups = summary["Frequency_Group_Sizes"]

    return assemble_report(
        "Mutation Dataset Report",
        [
            (
                "Purpose",
                "Describe the genomic dataset used "
                "for reference-based mutation analysis."
            ),
            (
                "Input files",
                format_dictionary(summary["Input_Files"])
            ),
            (
                "Dataset summary",
                format_dictionary(
                    summary["Dataset_Summary"]
                )
            ),
            (
                "Genome groups",
                format_dictionary(groups)
            ),
            (
                "Methodology",
                "Aligned query genomes are compared against "
                "the reference genome. The reference genome "
                "is excluded from mutation frequency denominators."
            ),
            (
                "Limitations",
                "The dataset represents selected genomic "
                "samples and is not a population-level survey."
            )
        ]
    )


def build_coordinate_mapping_report(data):
    """Generate the coordinate mapping report."""

    mapping = data["core_tables"][
        "coordinate_mapping"
    ]

    gaps = mapping.loc[
        mapping["Reference_Position"].isna()
    ]

    gap_summary = gaps.groupby(
        "Insertion_Anchor",
        dropna=False
    ).agg(
        Alignment_Start=("Alignment_Position", "min"),
        Alignment_End=("Alignment_Position", "max"),
        Gap_Columns=("Alignment_Position", "count")
    ).reset_index()

    return assemble_report(
        "Coordinate Mapping Report",
        [
            (
                "Purpose",
                "Translate alignment positions into "
                "reference genome coordinates."
            ),
            (
                "Algorithm",
                "Scan the aligned reference sequence "
                "from left to right. Increase the reference "
                "coordinate only at non-gap positions. "
                "Assign reference gap columns to the "
                "preceding reference coordinate."
            ),
            (
                "Mapping summary",
                format_dictionary({
                    "Alignment_Length": len(mapping),
                    "Mapped_Reference_Positions": (
                        mapping["Reference_Position"]
                        .notna().sum()
                    ),
                    "Reference_Gap_Columns": len(gaps)
                })
            ),
            (
                "Reference gap groups",
                format_table(gap_summary)
            ),
            (
                "Coordinate conventions",
                "Alignment and reference coordinates "
                "are one-based. An insertion anchor of "
                "zero represents an insertion before "
                "the first reference nucleotide."
            )
        ]
    )


def build_mutation_detection_report(data):
    """Generate the mutation detection report."""

    core = data["core_tables"]
    statistics = data["statistics"]

    column_stats = core["sequence_columns"]

    column_types = [
        "match",
        "substitution",
        "insertion",
        "deletion",
        "shared_gap",
        "ambiguous",
        "terminal_gap"
    ]

    totals = {
        name: int(column_stats[name].sum())
        for name in column_types
    }

    return assemble_report(
        "Mutation Detection Report",
        [
            (
                "Algorithm",
                "Compare each aligned query sequence "
                "against the reference. Classify alignment "
                "columns and group consecutive insertion "
                "or deletion columns into mutation events."
            ),
            (
                "Mutation summary",
                format_dictionary(
                    data["summary"]["Mutation_Summary"]
                )
            ),
            (
                "Alignment column classification",
                format_dictionary(totals)
            ),
            (
                "Mutation type statistics",
                format_table(
                    statistics["mutation_type_statistics"]
                )
            ),
            (
                "Mutation burden per genome",
                format_table(
                    statistics["genome_statistics"],
                    [
                        "Sequence_ID",
                        "Total_Mutations",
                        "Substitution_Count",
                        "Insertion_Count",
                        "Deletion_Count"
                    ]
                )
            ),
            (
                "Mutation handling rules",
                "Shared gaps and ambiguous nucleotides "
                "are excluded from mutation calls. "
                "Terminal query gaps are treated as "
                "potential missing coverage rather than "
                "confirmed deletions."
            ),
            (
                "Limitations",
                "Mutation identifiers are project-specific. "
                "Indel left-normalization is not applied. "
                "Mutation calls depend on the input alignment."
            )
        ]
    )


# ============================================================
# REGION AND AMINO ACID REPORTS
# ============================================================

def build_region_annotation_report(data):
    """Generate the genomic region annotation report."""

    regions = data["statistics"]["region_statistics"]

    regions = regions.loc[
        regions["Group"] == "all"
    ]

    density = regions.dropna(
        subset=["Mutations_Per_Kb_Per_Genome"]
    ).sort_values(
        "Mutations_Per_Kb_Per_Genome",
        ascending=False
    )

    return assemble_report(
        "Genomic Region Annotation Report",
        [
            (
                "Algorithm",
                "Map mutation reference coordinates "
                "to configured genomic regions using "
                "inclusive interval overlap. For insertions, "
                "evaluate both sides of the insertion anchor."
            ),
            (
                "Genomic region statistics",
                format_table(
                    regions,
                    [
                        "Region",
                        "Region_Category",
                        "Region_Length",
                        "Mutation_Events",
                        "Unique_Mutations",
                        "Substitution_Count",
                        "Insertion_Count",
                        "Deletion_Count"
                    ]
                )
            ),
            (
                "Normalized mutation density",
                format_table(
                    density,
                    [
                        "Region",
                        "Mutation_Events",
                        "Mutations_Per_Kb_Per_Genome"
                    ]
                )
            ),
            (
                "Density formula",
                "Density = Mutation events / "
                "((Region length / 1000) x Genome count)"
            ),
            (
                "Limitations",
                "Spike RBD is a subregion of Spike. "
                "Overlapping regions must not be summed "
                "as independent mutation totals. "
                "Density is normalized by reference region "
                "length rather than callable coverage."
            )
        ]
    )


def build_amino_acid_report(data):
    """Generate the amino acid analysis report."""

    statistics = data["statistics"]

    effects = statistics[
        "amino_acid_effect_statistics"
    ]

    global_effects = effects.loc[
        effects["Group"] == "all"
    ].sort_values(
        "Effect_Count",
        ascending=False
    )

    aa_summary = data["summary"][
        "Amino_Acid_Summary"
    ]

    return assemble_report(
        "Amino Acid Analysis Report",
        [
            (
                "Algorithm",
                "Use GenBank CDS annotations and "
                "reference-to-alignment coordinate maps "
                "to identify affected codons. Reconstruct "
                "query codons and classify amino acid effects."
            ),
            (
                "Amino acid summary",
                format_dictionary(aa_summary)
            ),
            (
                "Amino acid effect distribution",
                format_table(
                    global_effects,
                    [
                        "Mutation_Effect",
                        "Effect_Count",
                        "Percentage"
                    ]
                )
            ),
            (
                "Protein statistics",
                format_table(
                    statistics["protein_statistics"]
                )
            ),
            (
                "Deduplication",
                "Genome-level observation key:\n"
                "Sequence_ID + Protein_ID + Amino_Acid_Change\n\n"
                "Distinct amino acid mutation key:\n"
                "Protein_ID + Amino_Acid_Change"
            ),
            (
                "Limitations",
                "Overlapping CDS models can produce "
                "multiple effect records for one nucleotide "
                "mutation. ORF1a and ORF1ab are overlapping "
                "protein models. Indel effects are evaluated "
                "conservatively. Full query protein "
                "reconstruction is not performed."
            )
        ]
    )


# ============================================================
# FREQUENCY ANALYSIS REPORT
# ============================================================

def select_top_frequencies(data):
    """Select the highest callable mutation frequencies."""

    data = data.loc[
        (data["Group"] == "all")
        & data["Callable_Frequency"].notna()
    ]

    return data.sort_values(
        ["Callable_Frequency", "Carrier_Count"],
        ascending=[False, False]
    ).head(MUTATION_REPORT_TOP_N)


def build_frequency_report(data):
    """Generate the mutation frequency report."""

    core = data["core_tables"]

    nucleotide = core["nucleotide_frequencies"]
    amino_acid = core["amino_acid_frequencies"]

    spike = amino_acid.loc[
        amino_acid["Gene"] == "S"
    ]

    nucleotide_columns = [
        "Mutation_ID",
        "Carrier_Count",
        "Callable_Genomes",
        "Unknown_Count",
        "Raw_Frequency",
        "Callable_Frequency"
    ]

    amino_acid_columns = [
        "Gene",
        "Protein_ID",
        "Amino_Acid_Change",
        "Carrier_Count",
        "Callable_Genomes",
        "Unknown_Count",
        "Raw_Frequency",
        "Callable_Frequency"
    ]

    return assemble_report(
        "Mutation Frequency Report",
        [
            (
                "Frequency methodology",
                "Classify observations as carrier, "
                "absent or unknown. Count each genome "
                "at most once per mutation."
            ),
            (
                "Frequency formulas",
                "Raw frequency = "
                "Carrier count / Total genomes x 100\n\n"
                "Callable frequency = "
                "Carrier count / Callable genomes x 100\n\n"
                "Callable genomes = Carrier count + Absent count"
            ),
            (
                "Genome group sizes",
                format_dictionary(
                    data["summary"]["Frequency_Group_Sizes"]
                )
            ),
            (
                "Top nucleotide mutations",
                format_table(
                    select_top_frequencies(nucleotide),
                    nucleotide_columns
                )
            ),
            (
                "Top amino acid mutations",
                format_table(
                    select_top_frequencies(amino_acid),
                    amino_acid_columns
                )
            ),
            (
                "Top Spike amino acid mutations",
                format_table(
                    select_top_frequencies(spike),
                    amino_acid_columns
                )
            ),
            (
                "Callability statistics",
                format_table(
                    data["statistics"]["frequency_statistics"]
                )
            ),
            (
                "Interpretation",
                "Unknown observations are excluded from "
                "callable frequency denominators. "
                "A missing callable estimate must not be "
                "interpreted as zero frequency. "
                "Reported frequencies describe this dataset "
                "rather than population prevalence."
            )
        ]
    )


# ============================================================
# VARIANT COMPARISON REPORT
# ============================================================

def build_variant_comparison_report(data):
    """Generate the variant mutation comparison report."""

    sections = [
        (
            "Mutation profile definitions",
            "Universal: Present in every query genome.\n"
            "Common: Present in every variant group, "
            "but not every genome.\n"
            "Shared: Present in multiple, but not all, "
            "variant groups.\n"
            "Variant-specific: Observed in one variant group.\n"
            "Unobserved: No observed carriers."
        ),
        (
            "Characteristic mutation criteria",
            f"Minimum callable frequency: "
            f"{CHARACTERISTIC_FREQUENCY_THRESHOLD}%\n"
            f"Minimum callable ratio: "
            f"{MIN_CHARACTERISTIC_CALLABLE_RATIO}\n"
            "No observed carriers in other variant groups."
        )
    ]

    for scope in COMPARISON_SCOPES:

        result = data["comparisons"][scope]

        profiles = result["profiles"]

        counts = profiles[
            "Profile_Type"
        ].value_counts().to_dict()

        sections.append(
            (
                f"{format_name(scope)} profile distribution",
                format_dictionary(counts)
            )
        )

        sections.append(
            (
                f"{format_name(scope)} variant summary",
                format_table(result["variant_summary"])
            )
        )

        characteristic = profiles.loc[
            profiles["Characteristic_Variant"].isin(VARIANTS)
        ].copy()

        if "Mutation_ID" in characteristic.columns:

            columns = [
                "Characteristic_Variant",
                "Mutation_ID",
                "Reference_Start",
                "Genomic_Regions"
            ]

        else:

            columns = [
                "Characteristic_Variant",
                "Gene",
                "Protein_ID",
                "Amino_Acid_Change"
            ]

        characteristic = characteristic.sort_values(
            "Characteristic_Variant"
        )

        sections.append(
            (
                f"{format_name(scope)} characteristic mutations",
                format_table(characteristic, columns)
            )
        )

    sections.append(
        (
            "Limitations",
            "Variant-specific means observed in one "
            "variant group within this dataset. "
            "Uncertain absence observations must not be "
            "treated as confirmed absence. Characteristic "
            "mutations are dataset-specific candidates "
            "and not universally validated lineage markers."
        )
    )

    return assemble_report(
        "Variant Mutation Comparison Report",
        sections
    )


# ============================================================
# SIMILARITY ANALYSIS REPORT
# ============================================================

def build_similarity_report(data):
    """Generate the pairwise mutation similarity report."""

    sections = [
        (
            "Algorithm",
            "Construct observed mutation sets for each "
            "variant. Exclude mutations with uncertain "
            "absence in either compared variant group."
        ),
        (
            "Jaccard formulas",
            "Jaccard similarity = Intersection / Union\n"
            "Jaccard distance = 1 - Jaccard similarity\n\n"
            "An empty comparable union produces "
            "an undefined similarity estimate."
        )
    ]

    columns = [
        "Variant_A",
        "Variant_B",
        "Shared_Mutations",
        "Union_Mutations",
        "Excluded_Unknown_Mutations",
        "Jaccard_Similarity",
        "Jaccard_Distance"
    ]

    for scope in COMPARISON_SCOPES:

        pairwise = data["comparisons"][scope][
            "pairwise"
        ]

        sections.append(
            (
                f"{format_name(scope)} pairwise comparisons",
                format_table(pairwise, columns)
            )
        )

        valid = pairwise.dropna(
            subset=["Jaccard_Similarity"]
        )

        if not valid.empty:

            maximum = valid.loc[
                valid["Jaccard_Similarity"].idxmax()
            ]

            minimum = valid.loc[
                valid["Jaccard_Similarity"].idxmin()
            ]

            findings = {
                "Mean_Similarity": (
                    valid["Jaccard_Similarity"].mean()
                ),
                "Highest_Similarity_Pair": (
                    f"{maximum['Variant_A']} - "
                    f"{maximum['Variant_B']}"
                ),
                "Highest_Similarity": (
                    maximum["Jaccard_Similarity"]
                ),
                "Lowest_Similarity_Pair": (
                    f"{minimum['Variant_A']} - "
                    f"{minimum['Variant_B']}"
                ),
                "Lowest_Similarity": (
                    minimum["Jaccard_Similarity"]
                )
            }

            sections.append(
                (
                    f"{format_name(scope)} findings",
                    format_dictionary(findings)
                )
            )

    sections.append(
        (
            "Limitations",
            "Jaccard similarity measures overlap between "
            "observed mutation sets. It does not measure "
            "whole-genome sequence identity, evolutionary "
            "time or phylogenetic distance. The comparable "
            "mutation universe may differ between variant pairs."
        )
    )

    return assemble_report(
        "Mutation Similarity Report",
        sections
    )


# ============================================================
# STATISTICAL ANALYSIS REPORT
# ============================================================

def build_statistics_report(data):
    """Generate the descriptive mutation statistics report."""

    statistics = data["statistics"]

    return assemble_report(
        "Mutation Statistics Report",
        [
            (
                "Global descriptive statistics",
                format_dictionary(
                    data["summary"][
                        "Descriptive_Statistics"
                    ]
                )
            ),
            (
                "Variant descriptive statistics",
                format_table(
                    statistics["variant_statistics"]
                )
            ),
            (
                "Mutation type statistics",
                format_table(
                    statistics["mutation_type_statistics"]
                )
            ),
            (
                "Global substitution spectrum",
                format_table(
                    statistics["substitution_spectrum"].loc[
                        statistics["substitution_spectrum"][
                            "Group"
                        ] == "all"
                    ]
                )
            ),
            (
                "Transition and transversion statistics",
                format_table(
                    statistics["titv_statistics"]
                )
            ),
            (
                "Statistical methodology",
                "Descriptive statistics include mean, "
                "median, minimum, maximum and sample "
                "standard deviation. Transition substitutions "
                "occur within purine or pyrimidine groups. "
                "Transversions occur between these groups."
            ),
            (
                "Transition transversion ratio",
                "Ti/Tv ratio = Transition count / "
                "Transversion count"
            ),
            (
                "Limitations",
                "The statistics are descriptive. "
                "No hypothesis testing or population-level "
                "statistical inference is performed."
            )
        ]
    )


# ============================================================
# EXPORT AND VISUALIZATION REPORTS
# ============================================================

def build_export_report(data):
    """Generate the analysis export inventory report."""

    manifest = data["export_manifest"]

    records = pd.DataFrame(
        manifest["Files"]
    )

    summary = {
        "Exported_Data_Files": (
            manifest["Exported_File_Count"]
        ),
        "CSV_Files": manifest["CSV_File_Count"],
        "JSON_Data_Files": manifest["JSON_File_Count"],
        "Total_CSV_Records": (
            manifest["Total_CSV_Records"]
        ),
        "Manifest_File": get_relative_path(
            MUTATION_EXPORT_MANIFEST
        )
    }

    return assemble_report(
        "Mutation Export Report",
        [
            (
                "Export summary",
                format_dictionary(summary)
            ),
            (
                "Exported file inventory",
                format_table(
                    records,
                    [
                        "Relative_Path",
                        "Format",
                        "Record_Count",
                        "File_Size_Bytes"
                    ]
                )
            ),
            (
                "File integrity",
                format_dictionary({
                    "Verified_Files": (
                        data["validation"][
                            "Verified_Export_Files"
                        ]
                    ),
                    "File_Size_Verification": "passed",
                    "SHA256_Verification": "passed"
                })
            ),
            (
                "Export methodology",
                "CSV and JSON outputs are exported "
                "using individual atomic file replacement. "
                "The export manifest records file metadata "
                "and SHA-256 checksums."
            )
        ]
    )


def build_visualization_report(data):
    """Generate the visualization inventory report."""

    manifest = data["figure_manifest"]

    records = pd.DataFrame(
        manifest["Figures"]
    )

    summary = {
        "Total_Figures": manifest["Total_Figures"],
        "Total_Categories": manifest["Total_Categories"],
        "Figure_Format": manifest["Figure_Format"],
        "Expected_DPI": manifest["Expected_DPI"],
        "Total_Size_MB": round(
            manifest["Total_File_Size_Bytes"] / 1024**2,
            4
        ),
        "Manifest_File": get_relative_path(
            MUTATION_FIGURE_MANIFEST
        )
    }

    return assemble_report(
        "Mutation Visualization Report",
        [
            (
                "Visualization summary",
                format_dictionary(summary)
            ),
            (
                "Figure categories",
                format_dictionary(
                    manifest["Category_Counts"]
                )
            ),
            (
                "Figure inventory",
                format_table(
                    records,
                    [
                        "Relative_Path",
                        "Width_Pixels",
                        "Height_Pixels",
                        "DPI_X",
                        "File_Size_Bytes"
                    ]
                )
            ),
            (
                "Visualizer validation",
                format_dictionary(
                    manifest["Validation"]
                )
            ),
            (
                "Reporter integrity verification",
                format_dictionary({
                    "Verified_Figures": (
                        data["validation"][
                            "Verified_Figure_Files"
                        ]
                    ),
                    "File_Size_Verification": "passed",
                    "SHA256_Verification": "passed"
                })
            ),
            (
                "Limitations",
                "Image integrity verification does not "
                "guarantee optimal visual layout. "
                "Algorithm diagrams may contain explicitly "
                "identified illustrative examples."
            )
        ]
    )


# ============================================================
# COMPREHENSIVE MUTATION ANALYSIS REPORT
# ============================================================

def build_main_analysis_report(data):
    """Generate the comprehensive mutation analysis report."""

    summary = data["summary"]
    statistics = data["statistics"]

    dataset = summary["Dataset_Summary"]
    mutation = summary["Mutation_Summary"]
    amino_acid = summary["Amino_Acid_Summary"]

    variants = statistics["variant_statistics"]

    highest_mean = variants.loc[
        variants["Mean_Mutations"].idxmax()
    ]

    lowest_mean = variants.loc[
        variants["Mean_Mutations"].idxmin()
    ]

    comparison = statistics["comparison_statistics"]

    findings = (
        f"The dataset contains {dataset['Total_Genomes']} "
        f"genomes, including "
        f"{dataset['Reference_Count']} reference genome(s) "
        f"and {dataset['Query_Genomes']} query genomes.\n\n"

        f"A total of {mutation['Total_Mutation_Events']} "
        f"mutation events and "
        f"{mutation['Unique_Mutations']} distinct nucleotide "
        f"mutations were identified.\n\n"

        f"Amino acid analysis generated "
        f"{amino_acid['Total_Effect_Records']} effect records "
        f"and {amino_acid['Unique_AA_Changes']} distinct "
        f"protein-specific amino acid changes.\n\n"

        f"The highest mean mutation burden was observed in "
        f"{highest_mean['Variant'].title()} "
        f"({highest_mean['Mean_Mutations']:.4f} "
        f"events per genome).\n\n"

        f"The lowest mean mutation burden was observed in "
        f"{lowest_mean['Variant'].title()} "
        f"({lowest_mean['Mean_Mutations']:.4f} "
        f"events per genome).\n\n"

        "These comparisons describe the selected samples "
        "and should not be generalized to all genomes "
        "belonging to the corresponding lineages."
    )

    limitations = (
        "1. The dataset contains selected genomic samples "
        "and does not represent population prevalence.\n\n"

        "2. Mutation calls depend on the quality and "
        "representation of the multiple sequence alignment.\n\n"

        "3. Terminal query gaps are excluded from deletion "
        "calls because they may represent missing coverage.\n\n"

        "4. Ambiguous nucleotides and uncertain absence "
        "observations are handled conservatively.\n\n"

        "5. Indel left-normalization is not implemented.\n\n"

        "6. Overlapping CDS models may generate multiple "
        "effect records for one nucleotide event.\n\n"

        "7. Full query protein reconstruction is not "
        "performed. Complex codon and indel effects "
        "require conservative interpretation.\n\n"

        "8. Raw and callable frequencies use different "
        "denominators when unknown observations exist.\n\n"

        "9. Characteristic mutations are dataset-specific "
        "candidates, not universally validated markers.\n\n"

        "10. Jaccard distance is not phylogenetic distance.\n\n"

        "11. Mutation density uses reference region length "
        "rather than genome-specific callable coverage.\n\n"

        "12. Descriptive statistics do not establish "
        "statistical significance or biological causality."
    )

    return assemble_report(
        "Comprehensive Mutation Analysis Report",
        [
            (
                "Objective",
                "Identify and characterize nucleotide "
                "and amino acid mutations in selected "
                "SARS-CoV-2 variant genomes using "
                "reference-based comparative genomic analysis."
            ),
            (
                "Analysis methodology",
                "1. Load aligned genomes and metadata.\n"
                "2. Validate analysis inputs.\n"
                "3. Build reference coordinate maps.\n"
                "4. Detect nucleotide mutation events.\n"
                "5. Annotate genomic regions.\n"
                "6. Analyze amino acid effects.\n"
                "7. Calculate mutation frequencies.\n"
                "8. Compare variant mutation profiles.\n"
                "9. Calculate descriptive statistics.\n"
                "10. Export analysis tables.\n"
                "11. Generate and validate visualizations.\n"
                "12. Generate analysis reports."
            ),
            (
                "Dataset summary",
                format_dictionary(dataset)
            ),
            (
                "Mutation summary",
                format_dictionary(mutation)
            ),
            (
                "Amino acid summary",
                format_dictionary(amino_acid)
            ),
            (
                "Variant comparison",
                format_table(
                    variants,
                    [
                        "Variant",
                        "Genome_Count",
                        "Total_Mutations",
                        "Unique_Mutations",
                        "Mean_Mutations",
                        "Standard_Deviation",
                        "Spike_Mutations",
                        "RBD_Mutations"
                    ]
                )
            ),
            (
                "Mutation profile statistics",
                format_table(comparison)
            ),
            (
                "Key findings",
                findings
            ),
            (
                "Output summary",
                format_dictionary({
                    "CSV_Files": (
                        data["export_manifest"]["CSV_File_Count"]
                    ),
                    "Exported_Data_Files": (
                        data["export_manifest"][
                            "Exported_File_Count"
                        ]
                    ),
                    "Generated_Figures": (
                        data["figure_manifest"]["Total_Figures"]
                    ),
                    "Verified_Analysis_Files": (
                        data["validation"]["Total_Verified_Files"]
                    )
                })
            ),
            (
                "Scientific limitations",
                limitations
            ),
            (
                "Conclusion",
                "The mutation analysis workflow provides "
                "a reproducible description of nucleotide "
                "variation, protein effects, mutation "
                "frequencies and observed mutation profile "
                "relationships within the analyzed dataset. "
                "Phylogenetic analysis is required for "
                "separate investigation of evolutionary "
                "relationships."
            )
        ]
    )


# ============================================================
# REPORT EXPORT AND VALIDATION
# ============================================================

def atomic_write_text(path, content):
    """Write text using atomic file replacement."""

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding=MUTATION_REPORT_ENCODING,
            newline="\n",
            dir=path.parent,
            suffix=".tmp",
            delete=False
        ) as file:

            temporary_path = Path(file.name)

            file.write(content)
            file.flush()

            os.fsync(file.fileno())

        os.replace(
            temporary_path,
            path
        )

    finally:

        if (
            temporary_path is not None
            and temporary_path.exists()
        ):

            temporary_path.unlink()

    return path


def validate_report(path, expected_content):
    """Verify a generated text report."""

    path = Path(path)

    if not path.is_file():

        raise FileNotFoundError(
            f"Report not found: {path}"
        )

    if path.stat().st_size <= 0:

        raise ValueError(
            f"Empty report file: {path}"
        )

    with open(
        path,
        "r",
        encoding=MUTATION_REPORT_ENCODING
    ) as file:

        actual_content = file.read()

    if actual_content != expected_content:

        raise ValueError(
            f"Report content mismatch: {path}"
        )

    if not actual_content.startswith(
        "=" * MUTATION_REPORT_WIDTH
    ):

        raise ValueError(
            f"Invalid report header: {path}"
        )

    if not actual_content.endswith(
        create_report_footer()
    ):

        raise ValueError(
            f"Invalid report footer: {path}"
        )

    return {
        "File_Name": path.name,
        "Relative_Path": get_relative_path(path),
        "Format": "TXT",
        "Encoding": MUTATION_REPORT_ENCODING,
        "Line_Count": len(actual_content.splitlines()),
        "File_Size_Bytes": path.stat().st_size,
        "SHA256": calculate_file_hash(path),
        "Validation_Status": "passed"
    }


def create_report_manifest(records, input_validation):
    """Create and verify the report inventory manifest."""

    paths = [
        record["Relative_Path"]
        for record in records
    ]

    if len(paths) != len(set(paths)):

        raise ValueError(
            "Duplicate report paths detected."
        )

    validate_manifest_files(records)

    manifest = {
        "Analysis": "SARS-CoV-2 Mutation Reporting",

        "Generated_At_UTC": datetime.now(
            timezone.utc
        ).isoformat(),

        "Status": "success",

        "Total_Reports": len(records),

        "Total_TXT_Files": len(records),

        "Total_File_Size_Bytes": sum(
            record["File_Size_Bytes"]
            for record in records
        ),

        "Input_Validation": input_validation,

        "Report_Validation": {
            "File_Existence": "passed",
            "File_Size": "passed",
            "UTF8_Decoding": "passed",
            "Content_Verification": "passed",
            "Report_Header": "passed",
            "Report_Footer": "passed",
            "Duplicate_Paths": "passed",
            "SHA256_Verification": "passed"
        },

        "Reports": records
    }

    content = json.dumps(
        manifest,
        indent=4,
        ensure_ascii=False,
        allow_nan=False
    ) + "\n"

    atomic_write_text(
        MUTATION_REPORT_MANIFEST,
        content
    )

    saved_manifest = load_json(
        MUTATION_REPORT_MANIFEST
    )

    if saved_manifest != manifest:

        raise ValueError(
            "Report manifest verification failed."
        )

    return manifest


# ============================================================
# REPORT GENERATION WORKFLOW
# ============================================================

def generate_mutation_reports():
    """Generate and validate all mutation analysis reports."""

    MUTATION_REPORTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    # Prevent stale success manifests after a failed run.

    MUTATION_REPORT_MANIFEST.unlink(
        missing_ok=True
    )

    # Load and validate existing analysis outputs.

    data = load_reporting_data()

    validate_reporting_data(data)

    # Define report generation tasks.

    report_builders = [
        (
            "mutation_dataset_report.txt",
            build_dataset_report
        ),
        (
            "coordinate_mapping_report.txt",
            build_coordinate_mapping_report
        ),
        (
            "mutation_detection_report.txt",
            build_mutation_detection_report
        ),
        (
            "region_annotation_report.txt",
            build_region_annotation_report
        ),
        (
            "amino_acid_analysis_report.txt",
            build_amino_acid_report
        ),
        (
            "mutation_frequency_report.txt",
            build_frequency_report
        ),
        (
            "variant_comparison_report.txt",
            build_variant_comparison_report
        ),
        (
            "mutation_similarity_report.txt",
            build_similarity_report
        ),
        (
            "mutation_statistics_report.txt",
            build_statistics_report
        ),
        (
            "mutation_export_report.txt",
            build_export_report
        ),
        (
            "mutation_visualization_report.txt",
            build_visualization_report
        ),
        (
            "mutation_analysis_report.txt",
            build_main_analysis_report
        )
    ]

    report_paths = []
    report_records = []

    for filename, builder in report_builders:

        content = builder(data)

        path = MUTATION_REPORTS_DIR / filename

        atomic_write_text(
            path,
            content
        )

        record = validate_report(
            path,
            content
        )

        report_paths.append(path)
        report_records.append(record)

    manifest = create_report_manifest(
        report_records,
        data["validation"]
    )

    return {
        "reports": report_paths,
        "report_records": report_records,
        "manifest": manifest,
        "total_reports": len(report_paths),
        "total_files": len(report_paths) + 1,
        "validation_passed": True
    }


def print_reporting_report(results):
    """Print the mutation reporting execution summary."""

    manifest = results["manifest"]

    print("\nMUTATION REPORTING SUMMARY")
    print("=" * MUTATION_REPORT_WIDTH)

    print(
        "Output directory:",
        get_relative_path(MUTATION_REPORTS_DIR)
    )

    print("\nINPUT VALIDATION")
    print("-" * MUTATION_REPORT_WIDTH)

    for name, value in (
        manifest["Input_Validation"].items()
    ):

        print(
            f"{format_name(name):<45}: {value}"
        )

    print("\nGENERATED REPORTS")
    print("-" * MUTATION_REPORT_WIDTH)

    for index, record in enumerate(
        results["report_records"],
        start=1
    ):

        print(
            f"{index:02d}. "
            f"{record['File_Name']:<45}"
            f"{record['Line_Count']:>6} lines"
        )

    print("\nREPORT VALIDATION")
    print("-" * MUTATION_REPORT_WIDTH)

    for name, status in (
        manifest["Report_Validation"].items()
    ):

        print(
            f"{format_name(name):<45}"
            f"{status.upper()}"
        )

    print("\nREPORT SUMMARY")
    print("-" * MUTATION_REPORT_WIDTH)

    print(
        "Generated reports:",
        results["total_reports"]
    )

    print(
        "Total output files:",
        results["total_files"]
    )

    print(
        "Total report size:",
        f"{manifest['Total_File_Size_Bytes'] / 1024:.2f} KB"
    )

    print(
        "Manifest:",
        get_relative_path(MUTATION_REPORT_MANIFEST)
    )

    print("=" * MUTATION_REPORT_WIDTH)

    print("Mutation reporting: SUCCESS")


if __name__ == "__main__":

    try:

        results = generate_mutation_reports()

        print_reporting_report(results)

    except (
        OSError,
        ValueError,
        KeyError,
        TypeError
    ) as error:

        print(
            f"\nMutation reporting failed: {error}"
        )

        raise SystemExit(1)
