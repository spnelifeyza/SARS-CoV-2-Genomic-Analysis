"""Reusable download components for the GenomeLab dashboard."""

from pathlib import Path
from io import BytesIO
from html import escape
from zipfile import ZipFile, ZIP_DEFLATED
import mimetypes

import pandas as pd
import streamlit as st

from dashboard.theme import COLORS, FONT_FAMILY

from dashboard.components.tables import dataframe_to_csv


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

RESULTS_DIR = PROJECT_ROOT / "results"
DATA_DIR = PROJECT_ROOT / "data"

ALLOWED_ROOTS = [
    RESULTS_DIR.resolve(),
    DATA_DIR.resolve(),
]


# ============================================================
# DOWNLOAD CONFIGURATION
# ============================================================

ANALYSIS_STAGES = {
    "preprocessing": "Preprocessing",
    "alignment": "Sequence Alignment",
    "mutation": "Mutation Analysis",
    "phylogenetic": "Phylogenetic Analysis",
}

RESULT_CATEGORIES = {
    "tables": "Data Tables",
    "figures": "Analysis Figures",
    "reports": "Analysis Reports",
    "logs": "Pipeline Logs",
    "trees": "Phylogenetic Trees",
}

ALLOWED_EXTENSIONS = {
    ".csv",
    ".tsv",
    ".png",
    ".jpg",
    ".jpeg",
    ".svg",
    ".webp",
    ".json",
    ".txt",
    ".log",
    ".nwk",
    ".newick",
    ".fasta",
    ".fa",
    ".fna",
    ".gb",
    ".gbk",
    ".genbank",
    ".aln",
    ".pdf",
}

MIME_TYPES = {
    ".csv": "text/csv",
    ".tsv": "text/tab-separated-values",
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".svg": "image/svg+xml",
    ".webp": "image/webp",
    ".json": "application/json",
    ".txt": "text/plain",
    ".log": "text/plain",
    ".nwk": "text/plain",
    ".newick": "text/plain",
    ".fasta": "text/plain",
    ".fa": "text/plain",
    ".fna": "text/plain",
    ".gb": "text/plain",
    ".gbk": "text/plain",
    ".genbank": "text/plain",
    ".aln": "text/plain",
    ".pdf": "application/pdf",
    ".zip": "application/zip",
}

FILE_ICONS = {
    ".csv": "table_chart",
    ".tsv": "table_chart",
    ".png": "image",
    ".jpg": "image",
    ".jpeg": "image",
    ".svg": "image",
    ".webp": "image",
    ".json": "data_object",
    ".txt": "description",
    ".log": "terminal",
    ".nwk": "account_tree",
    ".newick": "account_tree",
    ".fasta": "genetics",
    ".fa": "genetics",
    ".fna": "genetics",
    ".gb": "genetics",
    ".gbk": "genetics",
    ".genbank": "genetics",
    ".aln": "align_horizontal_left",
    ".pdf": "picture_as_pdf",
    ".zip": "folder_zip",
}

MAX_PACKAGE_SIZE = 250 * 1024 * 1024


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class DownloadError(Exception):
    """Raised when a download cannot be prepared."""


# ============================================================
# DOWNLOAD STYLES
# ============================================================

DOWNLOAD_CSS = f"""
<style>

.genome-download-title {{
    font-family: {FONT_FAMILY};
    font-size: 16px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-download-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.5;
    margin-bottom: 10px;
}}

.genome-download-file {{
    display: flex;
    align-items: center;
    gap: 12px;
    min-height: 48px;
}}

.genome-download-icon-box {{
    display: flex;
    align-items: center;
    justify-content: center;

    width: 42px;
    height: 42px;
    min-width: 42px;

    border-radius: 9px;

    background-color: {COLORS["lavender"]};
}}

.genome-download-icon {{
    font-family: "Material Symbols Rounded" !important;
    font-size: 23px;
    font-weight: 400;
    font-style: normal;
    font-feature-settings: "liga";
    line-height: 1;

    color: {COLORS["heading"]};
}}

.genome-download-filename {{
    font-size: 13px;
    font-weight: 500;
    color: {COLORS["heading"]};
    overflow-wrap: anywhere;
}}

.genome-download-metadata {{
    font-size: 10px;
    color: {COLORS["muted"]};
    margin-top: 4px;
}}

.genome-download-summary {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.6;
}}

</style>
"""


def apply_download_styles() -> None:
    """Apply reusable download styles."""

    st.html(DOWNLOAD_CSS)


# ============================================================
# PATH VALIDATION
# ============================================================

def validate_download_path(
    path: str | Path,
) -> Path:
    """Validate that a file belongs to an allowed directory."""

    path = Path(path)

    if not path.is_absolute():
        path = PROJECT_ROOT / path

    path = path.resolve()

    if not any(
        path.is_relative_to(root)
        for root in ALLOWED_ROOTS
    ):
        raise DownloadError(
            "Downloads are restricted to data and results."
        )

    if not path.is_file():
        raise DownloadError(
            f"File does not exist: {path.name}"
        )

    if path.suffix.lower() not in ALLOWED_EXTENSIONS:
        raise DownloadError(
            f"Unsupported file type: {path.suffix}"
        )

    return path


# ============================================================
# FILE SIZE FORMATTING
# ============================================================

def format_file_size(size_bytes: int) -> str:
    """Convert a byte count into a readable file size."""

    if size_bytes < 0:
        raise DownloadError(
            "File size cannot be negative."
        )

    size = float(size_bytes)

    units = [
        "B",
        "KB",
        "MB",
        "GB",
        "TB",
    ]

    for unit in units:

        if size < 1024 or unit == "TB":

            if unit == "B":
                return f"{int(size)} B"

            return f"{size:,.2f} {unit}"

        size /= 1024


# ============================================================
# MIME TYPE
# ============================================================

def get_mime_type(path: str | Path) -> str:
    """Return the MIME type of a downloadable file."""

    suffix = Path(path).suffix.lower()

    return MIME_TYPES.get(
        suffix,
        mimetypes.guess_type(str(path))[0]
        or "application/octet-stream",
    )


# ============================================================
# FILE ICON
# ============================================================

def get_file_icon(path: str | Path) -> str:
    """Return a Material Symbols icon for a file."""

    return FILE_ICONS.get(
        Path(path).suffix.lower(),
        "draft",
    )


# ============================================================
# FILE METADATA
# ============================================================

def get_download_information(
    path: str | Path,
) -> dict:
    """Return metadata for a downloadable file."""

    path = validate_download_path(path)

    size_bytes = path.stat().st_size

    return {
        "path": path,

        "name": path.name,

        "extension": path.suffix.lower(),

        "size_bytes": size_bytes,

        "size": format_file_size(size_bytes),

        "mime": get_mime_type(path),

        "icon": get_file_icon(path),

        "relative_path": (
            path.relative_to(PROJECT_ROOT).as_posix()
        ),
    }


# ============================================================
# FILE LOADING
# ============================================================

def read_download_file(
    path: str | Path,
) -> bytes:
    """Read a validated file as binary data."""

    path = validate_download_path(path)

    try:
        return path.read_bytes()

    except OSError as exc:

        raise DownloadError(
            f"Unable to read {path.name}."
        ) from exc


# ============================================================
# RESULT FILE DISCOVERY
# ============================================================

def collect_result_files(
    stage: str | None = None,
    categories: list[str] | None = None,
    extensions: list[str] | None = None,
) -> list[Path]:
    """Discover downloadable analysis result files."""

    if stage is not None:

        stage = stage.strip().lower()

        if stage not in ANALYSIS_STAGES:

            raise DownloadError(
                f"Unknown analysis stage: {stage}"
            )

    if categories is None:
        categories = list(RESULT_CATEGORIES)

    if extensions is None:
        allowed_extensions = ALLOWED_EXTENSIONS

    else:

        allowed_extensions = {
            "." + extension.lower().lstrip(".")
            for extension in extensions
        }

    files = set()

    for category in categories:

        if category not in RESULT_CATEGORIES:

            raise DownloadError(
                f"Unknown result category: {category}"
            )

        directory = RESULTS_DIR / category

        if stage is not None:
            directory = directory / stage

        if not directory.exists():
            continue

        for path in directory.rglob("*"):

            if not path.is_file():
                continue

            if path.suffix.lower() not in allowed_extensions:
                continue

            try:

                validated_path = (
                    validate_download_path(path)
                )

                files.add(validated_path)

            except DownloadError:
                continue

    return sorted(
        files,
        key=lambda path: path.as_posix(),
    )


# ============================================================
# DATA FILE DISCOVERY
# ============================================================

def collect_data_files(
    extensions: list[str] | None = None,
) -> list[Path]:
    """Discover downloadable genomic data files."""

    if not DATA_DIR.exists():
        return []

    if extensions is None:

        allowed_extensions = ALLOWED_EXTENSIONS

    else:

        allowed_extensions = {
            "." + extension.lower().lstrip(".")
            for extension in extensions
        }

    files = set()

    for path in DATA_DIR.rglob("*"):

        if not path.is_file():
            continue

        if path.suffix.lower() not in allowed_extensions:
            continue

        try:

            files.add(
                validate_download_path(path)
            )

        except DownloadError:
            continue

    return sorted(
        files,
        key=lambda path: path.as_posix(),
    )


# ============================================================
# FILE INVENTORY
# ============================================================

def build_download_inventory(
    files: list[Path],
) -> pd.DataFrame:
    """Build a table containing downloadable file information."""

    records = []

    for path in files:

        information = get_download_information(path)

        records.append({
            "File": information["name"],

            "Format": (
                information["extension"]
                .lstrip(".")
                .upper()
            ),

            "Size": information["size"],

            "Size Bytes": information["size_bytes"],

            "Path": information["relative_path"],
        })

    return pd.DataFrame(
        records,
        columns=[
            "File",
            "Format",
            "Size",
            "Size Bytes",
            "Path",
        ],
    )


# ============================================================
# TOTAL FILE SIZE
# ============================================================

def get_total_file_size(
    files: list[Path],
) -> int:
    """Calculate the combined size of validated files."""

    unique_files = {
        validate_download_path(path)
        for path in files
    }

    return sum(
        path.stat().st_size
        for path in unique_files
    )


# ============================================================
# FILE SEARCH
# ============================================================

def search_download_files(
    files: list[Path],
    query: str = "",
) -> list[Path]:
    """Search downloadable files by filename."""

    query = query.strip().lower()

    if not query:
        return list(files)

    return [
        path
        for path in files
        if query in path.name.lower()
    ]


# ============================================================
# ZIP PACKAGE CREATION
# ============================================================

def create_zip_package(
    files: list[Path],
    max_size: int = MAX_PACKAGE_SIZE,
) -> bytes:
    """Create an in-memory ZIP archive."""

    if not files:

        raise DownloadError(
            "No files were selected."
        )

    if max_size < 1:

        raise DownloadError(
            "Package size limit must be positive."
        )

    unique_files = sorted({
        validate_download_path(path)
        for path in files
    })

    total_size = get_total_file_size(
        unique_files
    )

    if total_size > max_size:

        raise DownloadError(
            "Selected files exceed the package size limit: "
            f"{format_file_size(max_size)}."
        )

    buffer = BytesIO()

    try:

        with ZipFile(
            buffer,
            mode="w",
            compression=ZIP_DEFLATED,
            compresslevel=6,
        ) as archive:

            for path in unique_files:

                archive_name = (
                    path.relative_to(PROJECT_ROOT)
                    .as_posix()
                )

                archive.write(
                    path,
                    arcname=archive_name,
                )

    except OSError as exc:

        raise DownloadError(
            "Unable to create the ZIP package."
        ) from exc

    return buffer.getvalue()


# ============================================================
# ANALYSIS STAGE PACKAGE
# ============================================================

def create_stage_package(
    stage: str,
    categories: list[str] | None = None,
) -> bytes:
    """Create a ZIP archive for an analysis stage."""

    files = collect_result_files(
        stage=stage,
        categories=categories,
    )

    return create_zip_package(files)


# ============================================================
# DOWNLOAD HEADER
# ============================================================

def render_download_header(
    title: str = "",
    description: str = "",
) -> None:
    """Render a download section heading."""

    if title:

        st.html(
            f"""
            <div class="genome-download-title">
                {escape(title)}
            </div>
            """
        )

    if description:

        st.html(
            f"""
            <div class="genome-download-description">
                {escape(description)}
            </div>
            """
        )


# ============================================================
# SINGLE FILE DOWNLOAD
# ============================================================

def render_file_download(
    path: str | Path,
    key: str,
    label: str = "Download file",
    full_width: bool = False,
) -> None:
    """Render a download button for a single file."""

    try:

        information = get_download_information(path)

        if information["size_bytes"] > MAX_PACKAGE_SIZE:

            raise DownloadError(
                "File exceeds the download size limit."
            )

        content = read_download_file(path)

    except DownloadError as exc:

        st.error(str(exc))

        return

    st.download_button(
        label=label,

        data=content,

        file_name=information["name"],

        mime=information["mime"],

        icon=":material/download:",

        key=key,

        use_container_width=full_width,
    )


# ============================================================
# FILE DOWNLOAD CARD
# ============================================================

def render_download_card(
    path: str | Path,
    key: str,
) -> None:
    """Render file information with a download button."""

    apply_download_styles()

    try:

        information = get_download_information(path)

    except DownloadError as exc:

        st.error(str(exc))

        return

    with st.container(border=True):

        st.html(
            f"""
            <div class="genome-download-file">

                <div class="genome-download-icon-box">

                    <span class="genome-download-icon">
                        {escape(information["icon"])}
                    </span>

                </div>

                <div>

                    <div class="genome-download-filename">
                        {escape(information["name"])}
                    </div>

                    <div class="genome-download-metadata">
                        {escape(information["size"])}
                        |
                        {escape(information["extension"].upper())}
                    </div>

                </div>

            </div>
            """
        )

        render_file_download(
            path=path,
            key=f"{key}_download",
            full_width=True,
        )


# ============================================================
# DATAFRAME DOWNLOAD
# ============================================================

def render_dataframe_download(
    data: pd.DataFrame,
    filename: str,
    key: str,
    label: str = "Download CSV",
    include_index: bool = False,
) -> None:
    """Download a DataFrame as a CSV file."""

    filename = Path(filename).stem + ".csv"

    st.download_button(
        label=label,

        data=dataframe_to_csv(
            data,
            include_index=include_index,
        ),

        file_name=filename,

        mime="text/csv",

        icon=":material/download:",

        key=key,

        disabled=data.empty,
    )


# ============================================================
# ZIP DOWNLOAD COMPONENT
# ============================================================

def render_zip_download(
    files: list[Path],
    filename: str,
    key: str,
    title: str = "Download Package",
    description: str = "",
) -> None:
    """Prepare and download a ZIP archive on demand."""

    apply_download_styles()

    render_download_header(
        title,
        description,
    )

    if not files:

        st.info(
            "No downloadable files are available."
        )

        return

    try:

        files = sorted({
            validate_download_path(path)
            for path in files
        })

        total_size = get_total_file_size(files)

    except DownloadError as exc:

        st.error(str(exc))

        return

    filename = Path(filename).stem + ".zip"

    st.caption(
        f"{len(files):,} files | "
        f"{format_file_size(total_size)} uncompressed"
    )

    if total_size > MAX_PACKAGE_SIZE:

        st.warning(
            "The selected files exceed the "
            f"{format_file_size(MAX_PACKAGE_SIZE)} limit."
        )

        return

    package_key = f"{key}_package"
    signature_key = f"{key}_signature"

    signature = (
        filename,

        tuple(
            (
                str(path),
                path.stat().st_size,
                path.stat().st_mtime_ns,
            )
            for path in files
        ),
    )

    if (
        st.session_state.get(signature_key)
        != signature
    ):

        st.session_state.pop(
            package_key,
            None,
        )

        st.session_state[signature_key] = signature

    if st.button(
        "Prepare ZIP package",
        icon=":material/folder_zip:",
        key=f"{key}_prepare",
    ):

        try:

            with st.spinner(
                "Preparing download package..."
            ):

                st.session_state[package_key] = (
                    create_zip_package(files)
                )

        except DownloadError as exc:

            st.session_state.pop(
                package_key,
                None,
            )

            st.error(str(exc))

    package = st.session_state.get(
        package_key
    )

    if package is not None:

        st.success(
            "Download package is ready."
        )

        st.download_button(
            label="Download ZIP",

            data=package,

            file_name=filename,

            mime="application/zip",

            icon=":material/download:",

            key=f"{key}_download",
        )


# ============================================================
# STAGE DOWNLOAD COMPONENT
# ============================================================

def render_stage_download(
    stage: str,
    key: str,
    categories: list[str] | None = None,
) -> None:
    """Render a complete analysis stage download."""

    stage = stage.strip().lower()

    try:

        files = collect_result_files(
            stage=stage,
            categories=categories,
        )

    except DownloadError as exc:

        st.error(str(exc))

        return

    render_zip_download(
        files=files,

        filename=f"genomelab_{stage}_results.zip",

        key=key,

        title=f"{ANALYSIS_STAGES[stage]} Package",

        description=(
            "Download generated files for this analysis stage."
        ),
    )


# ============================================================
# INTERACTIVE FILE EXPLORER
# ============================================================

def render_download_explorer(
    files: list[Path],
    key: str,
    title: str = "Available Downloads",
    description: str = "",
    enable_bulk_download: bool = True,
) -> None:
    """Render a searchable downloadable file explorer."""

    apply_download_styles()

    render_download_header(
        title,
        description,
    )

    if not files:

        st.info(
            "No downloadable files are available."
        )

        return

    query = st.text_input(
        "Search files",
        placeholder="Enter a filename...",
        key=f"{key}_search",
    )

    filtered_files = search_download_files(
        files,
        query,
    )

    extensions = sorted({
        path.suffix.lower()
        for path in files
    })

    selected_extensions = st.multiselect(
        "File formats",

        options=extensions,

        format_func=lambda value: (
            value.lstrip(".").upper()
        ),

        placeholder="All formats",

        key=f"{key}_formats",
    )

    if selected_extensions:

        filtered_files = [
            path
            for path in filtered_files
            if path.suffix.lower()
            in selected_extensions
        ]

    if not filtered_files:

        st.info(
            "No files match the selected filters."
        )

        return

    inventory = build_download_inventory(
        filtered_files
    )

    st.dataframe(
        inventory.drop(columns=["Size Bytes"]),

        hide_index=True,

        use_container_width=True,

        height=350,
    )

    st.caption(
        f"{len(filtered_files):,} matching files "
        f"of {len(files):,} available files."
    )

    selected_file = st.selectbox(
        "Select a file to download",

        options=filtered_files,

        format_func=lambda path: (
            path.relative_to(PROJECT_ROOT)
            .as_posix()
        ),

        key=f"{key}_selected_file",
    )

    render_download_card(
        selected_file,
        key=f"{key}_single",
    )

    if enable_bulk_download:

        st.divider()

        render_zip_download(
            files=filtered_files,

            filename="genomelab_selected_files.zip",

            key=f"{key}_bulk",

            title="Download Matching Files",

            description=(
                "Export all files matching "
                "the current search and filters."
            ),
        )


# ============================================================
# COMPLETE RESULTS DOWNLOAD
# ============================================================

def render_complete_results_download(
    key: str,
) -> None:
    """Render a download for all generated results."""

    files = collect_result_files()

    render_zip_download(
        files=files,

        filename="genomelab_complete_results.zip",

        key=key,

        title="Complete Analysis Package",

        description=(
            "Download generated tables, figures, "
            "reports, logs and phylogenetic trees."
        ),
    )