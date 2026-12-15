
"""Define project paths, dataset configuration, and genomic validation criteria."""

from pathlib import Path


# ============================================================
# PROJECT PATHS
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

RAW_DIR = BASE_DIR / "data" / "raw"
PROCESSED_DIR = BASE_DIR / "data" / "processed"
ALIGNED_DIR = BASE_DIR / "data" / "aligned"

RESULTS_DIR = BASE_DIR / "results"
REPORTS_DIR = RESULTS_DIR / "reports"
TEST_REPORTS_DIR = REPORTS_DIR / "tests"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"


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
    REPORTS_DIR / "mafft_execution_log.txt"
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

# Alignment pipeline logging
LOGS_DIR = RESULTS_DIR / "logs"
ALIGNMENT_PIPELINE_LOG = LOGS_DIR / "alignment_pipeline.log"