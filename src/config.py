
"""Define project paths, dataset configuration, and genomic validation criteria."""

from pathlib import Path




# ============================================================
# PROJECT PATHS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

# Data directories
RAW_DIR = BASE_DIR / "data" / "raw"
PROCESSED_DIR = BASE_DIR / "data" / "processed"
ALIGNED_DIR = BASE_DIR / "data" / "aligned"

# Results directory
RESULTS_DIR = BASE_DIR / "results"

# Report directories
REPORTS_DIR = RESULTS_DIR / "reports"

PREPROCESSING_REPORTS_DIR = REPORTS_DIR / "preprocessing"
ALIGNMENT_REPORTS_DIR = REPORTS_DIR / "alignment"
MUTATION_REPORTS_DIR = REPORTS_DIR / "mutation"

TEST_REPORTS_DIR = REPORTS_DIR / "tests"

# Table directories
TABLES_DIR = RESULTS_DIR / "tables"

PREPROCESSING_TABLES_DIR = TABLES_DIR / "preprocessing"
ALIGNMENT_TABLES_DIR = TABLES_DIR / "alignment"
MUTATION_TABLES_DIR = TABLES_DIR / "mutation"

# Figure directories
FIGURES_DIR = RESULTS_DIR / "figures"

PREPROCESSING_FIGURES_DIR = FIGURES_DIR / "preprocessing"
ALIGNMENT_FIGURES_DIR = FIGURES_DIR / "alignment"
MUTATION_FIGURES_DIR = FIGURES_DIR / "mutation"


# Log directories
LOGS_DIR = RESULTS_DIR / "logs"

PREPROCESSING_LOGS_DIR = LOGS_DIR / "preprocessing"
ALIGNMENT_LOGS_DIR = LOGS_DIR / "alignment"
MUTATION_LOGS_DIR = LOGS_DIR / "mutation"


# ============================================================
# REFERENCE GENOME CONFIGURATION
# ============================================================

REFERENCE_ACCESSION = "NC_045512.2"
REFERENCE_FASTA = "reference.fasta"


# ============================================================
# VARIANT CONFIGURATION
# ============================================================

VARIANT_CONFIG = {
    "alpha": {
        "lineage": "B.1.1.7",
        "fasta": "alpha.fasta",
        "metadata": "alpha_metadata.csv",
        "color": "#2563EB"
    },
    "beta": {
        "lineage": "B.1.351",
        "fasta": "beta.fasta",
        "metadata": "beta_metadata.csv",
        "color": "#16A34A"
    },
    "gamma": {
        "lineage": "P.1",
        "fasta": "gamma.fasta",
        "metadata": "gamma_metadata.csv",
        "color": "#D97706"
    },
    "delta": {
        "lineage": "B.1.617.2",
        "fasta": "delta.fasta",
        "metadata": "delta_metadata.csv",
        "color": "#DC2626"
    },
    "omicron": {
        "lineage": "BA.1",
        "fasta": "omicron.fasta",
        "metadata": "omicron_metadata.csv",
        "color": "#9333EA"
    }
}


# ============================================================
# DERIVED DATASET SETTINGS
# ============================================================

VARIANTS = list(VARIANT_CONFIG)

VARIANT_ORDER = ["reference", *VARIANTS]

EXPECTED_LINEAGES = {
    variant: settings["lineage"]
    for variant, settings in VARIANT_CONFIG.items()
}

VARIANT_COLORS = {
    "reference": "#64748B",
    **{
        variant: settings["color"]
        for variant, settings in VARIANT_CONFIG.items()
    }
}


# ============================================================
# DATASET VALIDATION CRITERIA
# ============================================================

EXPECTED_REFERENCE_COUNT = 1
MIN_GENOMES_PER_VARIANT = 1

MIN_SEQUENCE_LENGTH = 29000
MAX_SEQUENCE_LENGTH = 30000
MAX_N_PERCENTAGE = 1.0

VALID_NUCLEOTIDES = set("ATGCRYSWKMBDHVN")
STANDARD_NUCLEOTIDES = set("ATGC")


# ============================================================
# METADATA VALIDATION CRITERIA
# ============================================================

REQUIRED_METADATA_COLUMNS = [
    "Accession",
    "Organism_Name",
    "Pangolin",
    "PangoVersions",
    "Isolate_Strain",
    "Length",
    "Nuc_Completeness",
    "Geo_Location",
    "Host",
    "Collection_Date",
    "Release_Date"
]

EXPECTED_ORGANISM = (
    "Severe acute respiratory syndrome coronavirus 2"
)

EXPECTED_HOST = "Homo sapiens"
EXPECTED_COMPLETENESS = "complete"

# ============================================================
# SEQUENCE ALIGNMENT CONFIGURATION
# ============================================================

MAFFT_EXECUTABLE = "mafft"
MAFFT_THREADS = -1

ALIGNMENT_INPUT_FASTA = (
    PROCESSED_DIR / "combined_genomes.fasta"
)

ALIGNMENT_OUTPUT_FASTA = (
    ALIGNED_DIR / "aligned_genomes.fasta"
)

MAFFT_LOG_FILE = (
    ALIGNMENT_REPORTS_DIR / "mafft_execution_log.txt"
)

# ============================================================
# PAIRWISE ALIGNMENT CONFIGURATION
# ============================================================

MATCH_SCORE = 1
MISMATCH_SCORE = -1
GAP_SCORE = -2

ALIGNMENT_REGION_NAME = "Spike_RBD"
ALIGNMENT_REGION_START = 22517
ALIGNMENT_REGION_END = 23185

# Dot plot parameters
DOT_PLOT_KMER_SIZE = 10

# ============================================================
# PIPELINE LOGGING CONFIGURATION
# ============================================================

PREPROCESSING_PIPELINE_LOG = (
    PREPROCESSING_LOGS_DIR / "preprocessing_pipeline.log"
)

ALIGNMENT_PIPELINE_LOG = (
    ALIGNMENT_LOGS_DIR / "alignment_pipeline.log"
)

MUTATION_PIPELINE_LOG = (
    MUTATION_LOGS_DIR / "mutation_pipeline.log"
)

# ============================================================
# MUTATION ANALYSIS CONFIGURATION
# ============================================================

MUTATION_INPUT_FASTA = ALIGNMENT_OUTPUT_FASTA

MUTATION_INPUT_METADATA = (
    PROCESSED_DIR / "combined_metadata.csv"
)

REFERENCE_SEQUENCE_ID = (
    f"Reference_{REFERENCE_ACCESSION}"
)

REFERENCE_GENOME_LENGTH = 29903

GAP_CHARACTER = "-"

VALID_ALIGNED_NUCLEOTIDES = (
    VALID_NUCLEOTIDES | {GAP_CHARACTER}
)

MUTATION_TYPES = (
    "substitution",
    "insertion",
    "deletion"
)

AMBIGUOUS_NUCLEOTIDES = (
    VALID_NUCLEOTIDES - STANDARD_NUCLEOTIDES
)


# ============================================================
# GENOMIC REGION ANNOTATION
# ============================================================

# Reference genome: NC_045512.2
# Coordinates are 1-based and inclusive.

GENOMIC_REGIONS = {
    "5_UTR": (1, 265),
    "ORF1ab": (266, 21555),
    "S": (21563, 25384),
    "ORF3a": (25393, 26220),
    "E": (26245, 26472),
    "M": (26523, 27191),
    "ORF6": (27202, 27387),
    "ORF7a": (27394, 27759),
    "ORF7b": (27756, 27887),
    "ORF8": (27894, 28259),
    "N": (28274, 29533),
    "ORF10": (29558, 29674),
    "3_UTR": (29675, 29903)
}

GENOMIC_SUBREGIONS = {
    "Spike_RBD": (
        ALIGNMENT_REGION_START,
        ALIGNMENT_REGION_END
    )
}

NON_CODING_REGIONS = {
    "5_UTR",
    "3_UTR",
    "Intergenic"
}

# Reference genome annotation
REFERENCE_GENBANK_PATH = RAW_DIR / "reference.gb"

# ============================================================
# AMINO ACID ANALYSIS
# ============================================================

GENETIC_CODE_TABLE = 1

AMINO_ACID_EFFECTS = (
    "synonymous",
    "missense",
    "stop_gain",
    "stop_loss",
    "start_loss",
    "inframe_insertion",
    "inframe_deletion",
    "frameshift",
    "ambiguous",
    "complex",
    "non_coding"
)

# ============================================================
# MUTATION FREQUENCY ANALYSIS
# ============================================================

FREQUENCY_PRECISION = 4

GLOBAL_FREQUENCY_GROUP = "all"

AA_FREQUENCY_EFFECTS = (
    "missense",
    "stop_gain",
    "stop_loss",
    "start_loss"
)

# ============================================================
# VARIANT COMPARISON
# ============================================================

CHARACTERISTIC_FREQUENCY_THRESHOLD = 80.0

MIN_CHARACTERISTIC_CALLABLE_RATIO = 1.0

SIMILARITY_PRECISION = 4

MUTATION_PROFILE_TYPES = (
    "universal",
    "common",
    "shared",
    "variant_specific",
    "unobserved"
)

# ============================================================
# MUTATION STATISTICS
# ============================================================

STATISTICS_PRECISION = 4

MUTATION_DENSITY_SCALE = 1000

PURINES = {"A", "G"}

PYRIMIDINES = {"C", "T"}

SUBSTITUTION_TYPES = (
    "A>C", "A>G", "A>T",
    "C>A", "C>G", "C>T",
    "G>A", "G>C", "G>T",
    "T>A", "T>C", "T>G"
)

# ============================================================
# MUTATION EXPORT
# ============================================================


MUTATION_COMPARISON_DIR = (
    MUTATION_TABLES_DIR / "comparison"
)

MUTATION_STATISTICS_DIR = (
    MUTATION_TABLES_DIR / "statistics"
)

MUTATION_SUMMARY_FILE = (
    MUTATION_TABLES_DIR / "summary.json"
)

MUTATION_EXPORT_MANIFEST = (
    MUTATION_TABLES_DIR / "export_manifest.json"
)

MUTATION_CSV_ENCODING = "utf-8-sig"

MUTATION_JSON_ENCODING = "utf-8"

MUTATION_JSON_INDENT = 4

# ============================================================
# MUTATION VISUALIZATION
# ============================================================

MUTATION_FIGURE_DPI = 300

MUTATION_FIGURE_FORMAT = "png"

MUTATION_TOP_N = 10

MUTATION_HEATMAP_TOP_N = 30

MUTATION_TYPE_COLORS = {
    "substitution": "#2563EB",
    "insertion": "#16A34A",
    "deletion": "#DC2626"
}

MUTATION_PROFILE_COLORS = {
    "universal": "#16A34A",
    "common": "#0891B2",
    "shared": "#94A3B8",
    "variant_specific": "#2563EB",
    "unobserved": "#E5E7EB"
}

SUBSTITUTION_CATEGORY_COLORS = {
    "transition": "#2563EB",
    "transversion": "#D97706"
}

MUTATION_FIGURE_MANIFEST = (
    MUTATION_FIGURES_DIR / "figure_manifest.json"
)

MUTATION_FIGURE_DPI_TOLERANCE = 1.0

# ============================================================
# MUTATION REPORTING CONFIGURATION
# ============================================================


MUTATION_REPORT_MANIFEST = (
    MUTATION_REPORTS_DIR / "report_manifest.json"
)

MUTATION_REPORT_ENCODING = "utf-8"

MUTATION_REPORT_WIDTH = 100

MUTATION_REPORT_TOP_N = 10

# ============================================================
# MUTATION PIPELINE CONFIGURATION
# ============================================================

MUTATION_PIPELINE_SUMMARY = (
    MUTATION_REPORTS_DIR / "pipeline_summary.json"
)

MUTATION_PIPELINE_WIDTH = 100

# ============================================================
# MUTATION TESTING CONFIGURATION
# ============================================================

MUTATION_TEST_REPORT = (
    TEST_REPORTS_DIR / "mutation_unit_testing_report.txt"
)

# ============================================================
# PHYLOGENETIC ANALYSIS CONFIGURATION
# ============================================================

PHYLOGENETIC_INPUT_FASTA = ALIGNMENT_OUTPUT_FASTA
PHYLOGENETIC_INPUT_METADATA = MUTATION_INPUT_METADATA

PHYLOGENETIC_REPORTS_DIR = REPORTS_DIR / "phylogenetic"
PHYLOGENETIC_TABLES_DIR = TABLES_DIR / "phylogenetic"
PHYLOGENETIC_FIGURES_DIR = FIGURES_DIR / "phylogenetic"
PHYLOGENETIC_LOGS_DIR = LOGS_DIR / "phylogenetic"

TREES_DIR = RESULTS_DIR / "trees"
PHYLOGENETIC_TREES_DIR = TREES_DIR / "phylogenetic"


# ============================================================
# PHYLOGENETIC OUTPUT SUBDIRECTORIES
# ============================================================

PHYLOGENETIC_TABLE_SUBDIRS = {
    name: PHYLOGENETIC_TABLES_DIR / name
    for name in (
        "conservation",
        "distance_matrix",
        "bootstrap",
        "comparison",
        "statistics"
    )
}

PHYLOGENETIC_FIGURE_SUBDIRS = {
    name: PHYLOGENETIC_FIGURES_DIR / name
    for name in (
        "conservation",
        "distance_matrix",
        "trees",
        "bootstrap",
        "tree_comparison",
        "statistics",
        "diagrams",
        "tables"
    )
}

PHYLOGENETIC_OUTPUT_DIRS = (
    PHYLOGENETIC_REPORTS_DIR,
    PHYLOGENETIC_LOGS_DIR,
    PHYLOGENETIC_TREES_DIR,
    TEST_REPORTS_DIR,
    *PHYLOGENETIC_TABLE_SUBDIRS.values(),
    *PHYLOGENETIC_FIGURE_SUBDIRS.values(),
)


def initialize_phylogenetic_directories():
    """Create output directories without modifying existing results."""
    for directory in PHYLOGENETIC_OUTPUT_DIRS:
        directory.mkdir(parents=True, exist_ok=True)


# ============================================================
# CONSERVED REGION ANALYSIS
# ============================================================

# Fractions in [0, 1]; conservation uses callable A/C/G/T bases.

CONSERVATION_THRESHOLD = 0.95

CONSERVATION_MIN_CALLABLE_RATIO = 0.95

CONSERVATION_MIN_REGION_LENGTH = 20

CONSERVATION_WINDOW_SIZE = 100


# ============================================================
# GENETIC DISTANCE CONFIGURATION
# ============================================================

PHYLOGENETIC_DISTANCE_MODELS = (
    "p_distance",
    "jukes_cantor"
)

PHYLOGENETIC_DEFAULT_DISTANCE_MODEL = "p_distance"

PHYLOGENETIC_GAP_POLICY = "pairwise_deletion"

PHYLOGENETIC_MIN_PAIRWISE_CALLABLE_RATIO = 0.95

PHYLOGENETIC_DISTANCE_PRECISION = 8


# ============================================================
# TREE CONSTRUCTION AND BOOTSTRAP
# ============================================================

PHYLOGENETIC_TREE_METHODS = (
    "upgma",
    "neighbor_joining"
)

PHYLOGENETIC_BOOTSTRAP_REPLICATES = 100

PHYLOGENETIC_RANDOM_SEED = 42

PHYLOGENETIC_NEWICK_EXTENSION = ".nwk"


# ============================================================
# PHYLOGENETIC EXPORT CONFIGURATION
# ============================================================

PHYLOGENETIC_CSV_ENCODING = "utf-8-sig"

PHYLOGENETIC_JSON_ENCODING = "utf-8"

PHYLOGENETIC_JSON_INDENT = 4

PHYLOGENETIC_SUMMARY_FILE = (
    PHYLOGENETIC_TABLES_DIR / "summary.json"
)

PHYLOGENETIC_EXPORT_MANIFEST = (
    PHYLOGENETIC_TABLES_DIR / "export_manifest.json"
)


# ============================================================
# PHYLOGENETIC VISUALIZATION CONFIGURATION
# ============================================================

PHYLOGENETIC_FIGURE_DPI = 300

PHYLOGENETIC_FIGURE_FORMAT = "png"

PHYLOGENETIC_FIGURE_MANIFEST = (
    PHYLOGENETIC_FIGURES_DIR / "figure_manifest.json"
)


# ============================================================
# PHYLOGENETIC REPORTING CONFIGURATION
# ============================================================

PHYLOGENETIC_REPORT_ENCODING = "utf-8"

PHYLOGENETIC_REPORT_WIDTH = 100

PHYLOGENETIC_REPORT_MANIFEST = (
    PHYLOGENETIC_REPORTS_DIR / "report_manifest.json"
)


# ============================================================
# PHYLOGENETIC PIPELINE CONFIGURATION
# ============================================================

PHYLOGENETIC_PIPELINE_LOG = (
    PHYLOGENETIC_LOGS_DIR / "phylogenetic_pipeline.log"
)

PHYLOGENETIC_PIPELINE_SUMMARY = (
    PHYLOGENETIC_REPORTS_DIR / "pipeline_summary.json"
)

PHYLOGENETIC_PIPELINE_WIDTH = 100


# ============================================================
# PHYLOGENETIC TESTING CONFIGURATION
# ============================================================

PHYLOGENETIC_TEST_REPORT = (
    TEST_REPORTS_DIR / "phylogenetic_unit_testing_report.txt"
)