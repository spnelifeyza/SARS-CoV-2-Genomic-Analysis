"""Shared data loading and caching utilities for GenomeLab."""

import json
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

from Bio import SeqIO, Phylo, AlignIO


# ============================================================
# PROJECT IMPORTS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parent.parent

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src import config


# ============================================================
# PROJECT DIRECTORIES
# ============================================================

RAW_DIR = config.RAW_DIR
PROCESSED_DIR = config.PROCESSED_DIR
ALIGNED_DIR = config.ALIGNED_DIR

RESULTS_DIR = config.RESULTS_DIR
TABLES_DIR = config.TABLES_DIR
FIGURES_DIR = config.FIGURES_DIR
REPORTS_DIR = config.REPORTS_DIR
LOGS_DIR = config.LOGS_DIR
TREES_DIR = config.TREES_DIR


# ============================================================
# ANALYSIS STAGES
# ============================================================

ANALYSIS_STAGES = (
    "preprocessing",
    "alignment",
    "mutation",
    "phylogenetic",
)


# ============================================================
# DATASET FILES
# ============================================================

COMBINED_FASTA = config.ALIGNMENT_INPUT_FASTA

COMBINED_METADATA = config.MUTATION_INPUT_METADATA

ALIGNED_FASTA = config.ALIGNMENT_OUTPUT_FASTA

REFERENCE_FASTA = RAW_DIR / config.REFERENCE_FASTA

REFERENCE_GENBANK = config.REFERENCE_GENBANK_PATH

GLOBAL_ALIGNMENT_FASTA = (
    ALIGNED_DIR / "global_pairwise_alignments.fasta"
)

LOCAL_ALIGNMENT_FASTA = (
    ALIGNED_DIR / "local_pairwise_alignments.fasta"
)


# ============================================================
# SUMMARY FILES
# ============================================================

MUTATION_SUMMARY = config.MUTATION_SUMMARY_FILE

PHYLOGENETIC_SUMMARY = config.PHYLOGENETIC_SUMMARY_FILE

MAIN_PIPELINE_SUMMARY = (
    REPORTS_DIR / "main" / "main_pipeline_summary.json"
)


# ============================================================
# CUSTOM EXCEPTIONS
# ============================================================

class DataLoaderError(Exception):
    """Raised when a dashboard data file cannot be loaded."""


# ============================================================
# PATH VALIDATION
# ============================================================

def resolve_path(path: str | Path) -> Path:
    """Resolve a path relative to the project root."""

    path = Path(path)

    if not path.is_absolute():
        path = PROJECT_ROOT / path

    return path.resolve()


def validate_file(path: str | Path) -> Path:
    """Check whether the requested file exists."""

    path = resolve_path(path)

    if not path.exists():
        raise DataLoaderError(
            f"File not found: {path}"
        )

    if not path.is_file():
        raise DataLoaderError(
            f"Expected a file: {path}"
        )

    return path


def file_exists(path: str | Path) -> bool:
    """Return whether a file exists."""

    return resolve_path(path).is_file()


def file_signature(path: Path) -> tuple[int, int]:
    """Return modification time and size for cache invalidation."""

    try:
        stat = path.stat()

        return (
            stat.st_mtime_ns,
            stat.st_size,
        )

    except OSError as exc:
        raise DataLoaderError(
            f"Cannot access file: {path}"
        ) from exc


# ============================================================
# CSV LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=128)
def _read_csv(
    path: str,
    signature: tuple[int, int],
    options: dict,
) -> pd.DataFrame:
    """Read and cache a CSV file."""

    return pd.read_csv(path, **options)


def load_csv(
    path: str | Path,
    **kwargs,
) -> pd.DataFrame:
    """Load a CSV file as a pandas DataFrame."""

    path = validate_file(path)

    options = {
        "encoding": "utf-8-sig",
        "low_memory": False,
    }

    options.update(kwargs)

    try:
        return _read_csv(
            str(path),
            file_signature(path),
            options,
        )

    except pd.errors.EmptyDataError:
        return pd.DataFrame()

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read CSV file: {path.name}. {exc}"
        ) from exc


# ============================================================
# JSON LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=128)
def _read_json(
    path: str,
    signature: tuple[int, int],
):
    """Read and cache a JSON file."""

    with open(path, "r", encoding="utf-8-sig") as file:
        return json.load(file)


def load_json(path: str | Path):
    """Load a JSON file."""

    path = validate_file(path)

    try:
        return _read_json(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read JSON file: {path.name}. {exc}"
        ) from exc


# ============================================================
# TEXT AND LOG LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=128)
def _read_text(
    path: str,
    signature: tuple[int, int],
) -> str:
    """Read and cache a text file."""

    return Path(path).read_text(
        encoding="utf-8-sig"
    )


def load_text(path: str | Path) -> str:
    """Load a text report or log file."""

    path = validate_file(path)

    try:
        return _read_text(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read text file: {path.name}. {exc}"
        ) from exc


def load_log(
    path: str | Path,
    last_lines: int | None = None,
) -> str:
    """Load a log file, optionally returning its last lines."""

    content = load_text(path)

    if last_lines is None:
        return content

    if last_lines <= 0:
        return ""

    return "\n".join(
        content.splitlines()[-last_lines:]
    )


# ============================================================
# BINARY FILE LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=32)
def _read_bytes(
    path: str,
    signature: tuple[int, int],
) -> bytes:
    """Read and cache binary file content."""

    return Path(path).read_bytes()


def load_bytes(path: str | Path) -> bytes:
    """Load a file for visualization or download."""

    path = validate_file(path)

    try:
        return _read_bytes(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read file: {path.name}. {exc}"
        ) from exc


# ============================================================
# IMAGE LOADING
# ============================================================

def load_image(path: str | Path) -> bytes:
    """Load an existing analysis image."""

    path = validate_file(path)

    supported_formats = {
        ".png",
        ".jpg",
        ".jpeg",
        ".webp",
    }

    if path.suffix.lower() not in supported_formats:
        raise DataLoaderError(
            f"Unsupported image format: {path.suffix}"
        )

    return load_bytes(path)


# ============================================================
# FASTA LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=32)
def _read_fasta(
    path: str,
    signature: tuple[int, int],
) -> list:
    """Parse and cache FASTA sequence records."""

    return list(
        SeqIO.parse(path, "fasta")
    )


def load_fasta(path: str | Path) -> list:
    """Load genomic sequences from a FASTA file."""

    path = validate_file(path)

    try:
        records = _read_fasta(
            str(path),
            file_signature(path),
        )

        if not records:
            raise ValueError(
                "No FASTA records were found."
            )

        return records

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read FASTA file: {path.name}. {exc}"
        ) from exc


# ============================================================
# MULTIPLE SEQUENCE ALIGNMENT LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=8)
def _read_alignment(
    path: str,
    signature: tuple[int, int],
):
    """Parse and cache a multiple sequence alignment."""

    return AlignIO.read(path, "fasta")


def load_alignment(
    path: str | Path = ALIGNED_FASTA,
):
    """Load an aligned FASTA dataset."""

    path = validate_file(path)

    try:
        return _read_alignment(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read alignment: {path.name}. {exc}"
        ) from exc


# ============================================================
# GENBANK LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=8)
def _read_genbank(
    path: str,
    signature: tuple[int, int],
):
    """Parse and cache a GenBank record."""

    return SeqIO.read(path, "genbank")


def load_genbank(
    path: str | Path = REFERENCE_GENBANK,
):
    """Load the annotated reference genome."""

    path = validate_file(path)

    try:
        return _read_genbank(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read GenBank file: {path.name}. {exc}"
        ) from exc


# ============================================================
# NEWICK TREE LOADING
# ============================================================

@st.cache_data(show_spinner=False, max_entries=32)
def _read_newick(
    path: str,
    signature: tuple[int, int],
):
    """Parse and cache a Newick tree."""

    return Phylo.read(path, "newick")


def load_tree(path: str | Path):
    """Load a phylogenetic tree."""

    path = validate_file(path)

    try:
        return _read_newick(
            str(path),
            file_signature(path),
        )

    except Exception as exc:
        raise DataLoaderError(
            f"Cannot read Newick tree: {path.name}. {exc}"
        ) from exc


# ============================================================
# FILE DISCOVERY
# ============================================================

def discover_files(
    directory: str | Path,
    extensions: tuple[str, ...] | None = None,
    recursive: bool = True,
) -> list[Path]:
    """Discover available files in a directory."""

    directory = resolve_path(directory)

    if not directory.is_dir():
        return []

    iterator = (
        directory.rglob("*")
        if recursive
        else directory.glob("*")
    )

    files = [
        path
        for path in iterator
        if path.is_file()
    ]

    if extensions is not None:
        extensions = tuple(
            extension.lower()
            for extension in extensions
        )

        files = [
            path
            for path in files
            if path.suffix.lower() in extensions
        ]

    return sorted(
        files,
        key=lambda path: str(path).lower(),
    )


# ============================================================
# ANALYSIS STAGE VALIDATION
# ============================================================

def validate_stage(stage: str) -> str:
    """Validate an analysis stage name."""

    stage = stage.strip().lower()

    if stage not in ANALYSIS_STAGES:
        raise DataLoaderError(
            f"Unknown analysis stage: {stage}"
        )

    return stage


# ============================================================
# RESULT PATH HELPERS
# ============================================================

def get_table_path(
    stage: str,
    filename: str,
    category: str | None = None,
) -> Path:
    """Build the path of an analysis table."""

    directory = TABLES_DIR / validate_stage(stage)

    if category:
        directory = directory / category

    return directory / filename


def get_figure_path(
    stage: str,
    filename: str,
    category: str | None = None,
) -> Path:
    """Build the path of an analysis figure."""

    directory = FIGURES_DIR / validate_stage(stage)

    if category:
        directory = directory / category

    return directory / filename


def get_report_path(
    stage: str,
    filename: str,
) -> Path:
    """Build the path of an analysis report."""

    stage = stage.strip().lower()

    if stage not in (*ANALYSIS_STAGES, "main", "tests"):
        raise DataLoaderError(
            f"Unknown report stage: {stage}"
        )

    return REPORTS_DIR / stage / filename


# ============================================================
# ANALYSIS TABLE DISCOVERY
# ============================================================

def list_tables(
    stage: str,
    category: str | None = None,
) -> list[Path]:
    """List available CSV tables for an analysis stage."""

    directory = TABLES_DIR / validate_stage(stage)

    if category:
        directory = directory / category

    return discover_files(
        directory,
        extensions=(".csv",),
    )


# ============================================================
# ANALYSIS FIGURE DISCOVERY
# ============================================================

def list_figures(
    stage: str,
    category: str | None = None,
) -> list[Path]:
    """List available analysis figures."""

    directory = FIGURES_DIR / validate_stage(stage)

    if category:
        directory = directory / category

    return discover_files(
        directory,
        extensions=(".png", ".jpg", ".jpeg", ".webp"),
    )


# ============================================================
# REPORT DISCOVERY
# ============================================================

def list_reports(
    stage: str | None = None,
) -> list[Path]:
    """List available analysis and testing reports."""

    directory = REPORTS_DIR

    if stage:
        stage = stage.strip().lower()

        if stage not in (*ANALYSIS_STAGES, "main", "tests"):
            raise DataLoaderError(
                f"Unknown report stage: {stage}"
            )

        directory = directory / stage

    return discover_files(
        directory,
        extensions=(".txt", ".json", ".pdf"),
    )


# ============================================================
# LOG DISCOVERY
# ============================================================

def list_logs(
    stage: str | None = None,
) -> list[Path]:
    """List available pipeline logs."""

    directory = LOGS_DIR

    if stage:
        stage = stage.strip().lower()

        if stage not in (*ANALYSIS_STAGES, "main"):
            raise DataLoaderError(
                f"Unknown log stage: {stage}"
            )

        directory = directory / stage

    return discover_files(
        directory,
        extensions=(".log",),
    )


# ============================================================
# PHYLOGENETIC TREE DISCOVERY
# ============================================================

def list_trees() -> list[Path]:
    """List available phylogenetic tree files."""

    return discover_files(
        config.PHYLOGENETIC_TREES_DIR,
        extensions=(".nwk", ".newick"),
    )


# ============================================================
# CATEGORY DISCOVERY
# ============================================================

def list_categories(
    directory: str | Path,
) -> list[str]:
    """List available subdirectories."""

    directory = resolve_path(directory)

    if not directory.is_dir():
        return []

    return sorted(
        path.name
        for path in directory.iterdir()
        if path.is_dir()
    )


def list_figure_categories(stage: str) -> list[str]:
    """List figure categories for an analysis stage."""

    return list_categories(
        FIGURES_DIR / validate_stage(stage)
    )


def list_table_categories(stage: str) -> list[str]:
    """List table categories for an analysis stage."""

    return list_categories(
        TABLES_DIR / validate_stage(stage)
    )


# ============================================================
# DATASET LOADING
# ============================================================

def load_metadata() -> pd.DataFrame:
    """Load the combined genomic metadata."""

    return load_csv(COMBINED_METADATA)


def load_combined_genomes() -> list:
    """Load all processed genome records."""

    return load_fasta(COMBINED_FASTA)


def load_aligned_genomes() -> list:
    """Load all aligned genome records."""

    return load_fasta(ALIGNED_FASTA)


def load_reference_genome():
    """Load the reference genome record."""

    records = load_fasta(REFERENCE_FASTA)

    if len(records) != 1:
        raise DataLoaderError(
            "The reference FASTA must contain exactly one record."
        )

    return records[0]


def load_variant_genomes(variant: str) -> list:
    """Load raw genome records for a selected variant."""

    variant = variant.strip().lower()

    if variant not in config.VARIANT_CONFIG:
        raise DataLoaderError(
            f"Unknown variant: {variant}"
        )

    filename = config.VARIANT_CONFIG[variant]["fasta"]

    return load_fasta(RAW_DIR / filename)


def load_variant_metadata(
    variant: str,
) -> pd.DataFrame:
    """Load raw metadata for a selected variant."""

    variant = variant.strip().lower()

    if variant not in config.VARIANT_CONFIG:
        raise DataLoaderError(
            f"Unknown variant: {variant}"
        )

    filename = config.VARIANT_CONFIG[variant]["metadata"]

    return load_csv(RAW_DIR / filename)


# ============================================================
# ANALYSIS SUMMARY LOADING
# ============================================================

def load_mutation_summary() -> dict:
    """Load mutation analysis summary."""

    return load_json(MUTATION_SUMMARY)


def load_phylogenetic_summary() -> dict:
    """Load phylogenetic analysis summary."""

    return load_json(PHYLOGENETIC_SUMMARY)


def load_pipeline_summary() -> dict:
    """Load the main pipeline summary."""

    return load_json(MAIN_PIPELINE_SUMMARY)


# ============================================================
# DATASET INVENTORY
# ============================================================

def get_dataset_inventory() -> pd.DataFrame:
    """Build a dynamic inventory of available genome records."""

    inventory = []

    reference = load_reference_genome()

    inventory.append({
        "Variant": "Reference",
        "Lineage": "Reference",
        "Genome Count": 1,
        "Minimum Length": len(reference.seq),
        "Maximum Length": len(reference.seq),
        "Mean Length": float(len(reference.seq)),
    })

    for variant, settings in config.VARIANT_CONFIG.items():

        records = load_variant_genomes(variant)

        lengths = [
            len(record.seq)
            for record in records
        ]

        inventory.append({
            "Variant": variant.capitalize(),
            "Lineage": settings["lineage"],
            "Genome Count": len(records),
            "Minimum Length": min(lengths),
            "Maximum Length": max(lengths),
            "Mean Length": round(
                sum(lengths) / len(lengths),
                2,
            ),
        })

    return pd.DataFrame(inventory)


# ============================================================
# RESULT INVENTORY
# ============================================================

def get_result_inventory() -> pd.DataFrame:
    """Count available output files for each analysis stage."""

    inventory = []

    for stage in ANALYSIS_STAGES:

        tables = list_tables(stage)
        figures = list_figures(stage)
        reports = list_reports(stage)
        logs = list_logs(stage)

        trees = (
            list_trees()
            if stage == "phylogenetic"
            else []
        )

        inventory.append({
            "Stage": stage.capitalize(),
            "Tables": len(tables),
            "Figures": len(figures),
            "Reports": len(reports),
            "Logs": len(logs),
            "Trees": len(trees),
            "Total": (
                len(tables)
                + len(figures)
                + len(reports)
                + len(logs)
                + len(trees)
            ),
        })

    return pd.DataFrame(inventory)


# ============================================================
# FILE INFORMATION
# ============================================================

def get_file_information(
    path: str | Path,
) -> dict:
    """Return file metadata for the dashboard."""

    path = validate_file(path)

    stat = path.stat()

    try:
        relative_path = str(
            path.relative_to(PROJECT_ROOT)
        )

    except ValueError:
        relative_path = str(path)

    return {
        "name": path.name,
        "stem": path.stem,
        "extension": path.suffix.lower(),
        "path": str(path),
        "relative_path": relative_path,
        "size_bytes": stat.st_size,
        "size_kb": round(
            stat.st_size / 1024,
            2,
        ),
        "modified_at": pd.Timestamp(
            stat.st_mtime,
            unit="s",
            tz="UTC",
        ),
    }


def format_filename(
    path: str | Path,
) -> str:
    """Convert a filename into a readable display label."""

    name = Path(path).stem

    return (
        name
        .replace("_", " ")
        .replace("-", " ")
        .title()
    )


# ============================================================
# CACHE MANAGEMENT
# ============================================================

def clear_data_cache() -> None:
    """Clear cached dashboard data."""

    for reader in (
        _read_csv,
        _read_json,
        _read_text,
        _read_bytes,
        _read_fasta,
        _read_alignment,
        _read_genbank,
        _read_newick,
    ):
        reader.clear()