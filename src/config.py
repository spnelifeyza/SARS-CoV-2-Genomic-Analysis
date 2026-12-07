
"""Define project paths, dataset settings, and genomic validation criteria."""

from pathlib import Path


# Directory configuration
BASE_DIR = Path(__file__).resolve().parent.parent

RAW_DIR = BASE_DIR / "data" / "raw"
PROCESSED_DIR = BASE_DIR / "data" / "processed"

RESULTS_DIR = BASE_DIR / "results"
REPORTS_DIR = RESULTS_DIR / "reports"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"


# Variant names
VARIANTS = ["alpha", "beta", "gamma", "delta", "omicron"]


# Sequence validation criteria
MIN_SEQUENCE_LENGTH = 29000
MAX_SEQUENCE_LENGTH = 30000
MAX_N_PERCENTAGE = 1.0

REFERENCE_ACCESSION = "NC_045512.2"

VALID_NUCLEOTIDES = set("ATGCRYSWKMBDHVN")
STANDARD_NUCLEOTIDES = set("ATGC")


# Expected Pango lineages
EXPECTED_LINEAGES = {
    "alpha": "B.1.1.7",
    "beta": "B.1.351",
    "gamma": "P.1",
    "delta": "B.1.617.2",
    "omicron": "BA.1"
}


# Required metadata columns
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


# Metadata validation criteria
EXPECTED_ORGANISM = (
    "Severe acute respiratory syndrome coronavirus 2"
)

EXPECTED_HOST = "Homo sapiens"
EXPECTED_COMPLETENESS = "complete"
