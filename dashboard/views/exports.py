"""Reports and export page for the GenomeLab dashboard."""

from io import BytesIO
from pathlib import Path
import json
import mimetypes
import zipfile

import pandas as pd
import streamlit as st


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

SCAN_DIRECTORIES = {
    "Tables": "results/tables",
    "Figures": "results/figures",
    "Reports": "results/reports",
    "Logs": "results/logs",
    "Trees": "results/trees",
    "Processed Data": "data/processed",
    "Aligned Data": "data/aligned",
}


# ============================================================
# FILE CONFIGURATION
# ============================================================

SUPPORTED_EXTENSIONS = {
    ".csv",
    ".tsv",
    ".json",
    ".txt",
    ".log",
    ".png",
    ".jpg",
    ".jpeg",
    ".webp",
    ".svg",
    ".pdf",
    ".fasta",
    ".fa",
    ".fna",
    ".aln",
    ".gb",
    ".gbk",
    ".genbank",
    ".nwk",
    ".newick",
    ".tree",
    ".tre",
}

IMAGE_EXTENSIONS = {
    ".png",
    ".jpg",
    ".jpeg",
    ".webp",
    ".svg",
}

TEXT_EXTENSIONS = {
    ".txt",
    ".log",
    ".fasta",
    ".fa",
    ".fna",
    ".aln",
    ".gb",
    ".gbk",
    ".genbank",
    ".nwk",
    ".newick",
    ".tree",
    ".tre",
}

STAGE_LABELS = {
    "preprocessing": "Preprocessing",
    "alignment": "Alignment",
    "mutation": "Mutation",
    "phylogenetic": "Phylogenetic",
    "tests": "Tests",
    "pipeline": "Pipeline",
}

STAGE_ORDER = [
    "Preprocessing",
    "Alignment",
    "Mutation",
    "Phylogenetic",
    "Tests",
    "Pipeline",
    "Other",
]

MIME_TYPES = {
    ".csv": "text/csv",
    ".tsv": "text/tab-separated-values",
    ".json": "application/json",
    ".txt": "text/plain",
    ".log": "text/plain",
    ".fasta": "text/plain",
    ".fa": "text/plain",
    ".fna": "text/plain",
    ".nwk": "text/plain",
    ".newick": "text/plain",
    ".pdf": "application/pdf",
}

MAX_PREVIEW_BYTES = 64 * 1024

MAX_IMAGE_BYTES = 20 * 1024 * 1024

MAX_SINGLE_DOWNLOAD_BYTES = 50 * 1024 * 1024

MAX_ARCHIVE_BYTES = 150 * 1024 * 1024

PREVIEW_ROWS = 100


# ============================================================
# INVENTORY COLUMNS
# ============================================================

INVENTORY_COLUMNS = [
    "Filename",
    "Stage",
    "Category",
    "Extension",
    "Size",
    "Size Bytes",
    "Relative Path",
    "Modified",
    "Modified NS",
]


# ============================================================
# FILE UTILITIES
# ============================================================

def format_file_size(size: int) -> str:
    """Convert a byte count into a readable file size."""

    if size < 1024:
        return f"{size} B"

    if size < 1024 ** 2:
        return f"{size / 1024:.2f} KB"

    if size < 1024 ** 3:
        return f"{size / 1024 ** 2:.2f} MB"

    return f"{size / 1024 ** 3:.2f} GB"


def get_mime_type(path: Path) -> str:
    """Determine the download MIME type."""

    extension = path.suffix.lower()

    if extension in MIME_TYPES:

        return MIME_TYPES[extension]

    mime_type, _ = mimetypes.guess_type(
        str(path)
    )

    return mime_type or "application/octet-stream"


def resolve_export_path(
    relative_path,
    root=PROJECT_ROOT,
) -> Path:
    """Resolve a file inside an approved export directory."""

    root = Path(root).resolve()

    candidate = (
        root / relative_path
    ).resolve()

    approved_directories = [
        (root / directory).resolve()

        for directory in SCAN_DIRECTORIES.values()
    ]

    if not candidate.is_relative_to(root):

        raise ValueError(
            "File is outside the project directory."
        )

    if not any(
        candidate.is_relative_to(directory)

        for directory in approved_directories
    ):

        raise ValueError(
            "File is outside the approved export directories."
        )

    if candidate.suffix.lower() not in SUPPORTED_EXTENSIONS:

        raise ValueError(
            "Unsupported file extension."
        )

    if not candidate.is_file():

        raise FileNotFoundError(
            f"File not found: {relative_path}"
        )

    return candidate


def determine_stage(
    path: Path,
    category: str,
    root=PROJECT_ROOT,
) -> str:
    """Identify the analysis stage of a generated file."""

    relative = path.relative_to(root)

    parts = [
        part.lower()
        for part in relative.parts[:-1]
    ]

    if category == "Processed Data":
        return "Preprocessing"

    if category == "Aligned Data":
        return "Alignment"

    for stage, label in STAGE_LABELS.items():

        if stage in parts:

            return label

    return "Other"


# ============================================================
# INVENTORY DISCOVERY
# ============================================================

def collect_export_inventory(
    root=PROJECT_ROOT,
) -> pd.DataFrame:
    """Discover supported files inside result directories."""

    root = Path(root).resolve()

    records = []

    for category, directory in SCAN_DIRECTORIES.items():

        base = root / directory

        if not base.is_dir():

            continue

        for path in sorted(
            base.rglob("*")
        ):

            if not path.is_file():

                continue

            if (
                path.suffix.lower()
                not in SUPPORTED_EXTENSIONS
            ):

                continue

            try:

                resolved = resolve_export_path(
                    path.relative_to(root),
                    root=root,
                )

                stats = resolved.stat()

            except (
                FileNotFoundError,
                PermissionError,
                ValueError,
            ):

                continue

            records.append(
                {
                    "Filename": path.name,

                    "Stage": determine_stage(
                        path,
                        category,
                        root=root,
                    ),

                    "Category": category,

                    "Extension": (
                        path.suffix
                        .lower()
                        .lstrip(".")
                        .upper()
                    ),

                    "Size": format_file_size(
                        stats.st_size
                    ),

                    "Size Bytes": stats.st_size,

                    "Relative Path": (
                        path.relative_to(root)
                        .as_posix()
                    ),

                    "Modified": (
                        pd.Timestamp.fromtimestamp(
                            stats.st_mtime
                        ).strftime(
                            "%Y-%m-%d %H:%M"
                        )
                    ),

                    "Modified NS": stats.st_mtime_ns,
                }
            )

    inventory = pd.DataFrame(
        records,
        columns=INVENTORY_COLUMNS,
    )

    if inventory.empty:

        return inventory

    inventory = inventory.drop_duplicates(
        subset=["Relative Path"]
    )

    return inventory.sort_values(
        [
            "Stage",
            "Category",
            "Filename",
        ]
    ).reset_index(
        drop=True
    )


# ============================================================
# INVENTORY FILTERING
# ============================================================

def filter_inventory(
    inventory: pd.DataFrame,
    stage="All",
    category="All",
    search="",
) -> pd.DataFrame:
    """Filter the export inventory."""

    result = inventory.copy()

    if stage != "All":

        result = result[
            result["Stage"] == stage
        ]

    if category != "All":

        result = result[
            result["Category"] == category
        ]

    search = str(search).strip()

    if search:

        matches = result[
            "Relative Path"
        ].str.contains(
            search,

            case=False,

            regex=False,

            na=False,
        )

        result = result[matches]

    return result.reset_index(
        drop=True
    )


def summarize_inventory(
    inventory: pd.DataFrame,
) -> dict:
    """Calculate export inventory metrics."""

    category_counts = (
        inventory["Category"]
        .value_counts()
        .to_dict()
    )

    return {
        "total_files": len(inventory),

        "tables": category_counts.get(
            "Tables",
            0,
        ),

        "figures": category_counts.get(
            "Figures",
            0,
        ),

        "reports": category_counts.get(
            "Reports",
            0,
        ),

        "logs": category_counts.get(
            "Logs",
            0,
        ),

        "trees": category_counts.get(
            "Trees",
            0,
        ),

        "total_bytes": int(
            inventory["Size Bytes"].sum()
        ),
    }


# ============================================================
# ARCHIVE GENERATION
# ============================================================

def build_export_archive(
    inventory: pd.DataFrame,
    root=PROJECT_ROOT,
) -> bytes:
    """Build a compressed archive of selected result files."""

    if inventory.empty:

        raise ValueError(
            "No files selected for export."
        )

    paths = []

    total_bytes = 0

    relative_paths = (
        inventory["Relative Path"]
        .drop_duplicates()
    )

    for relative_path in relative_paths:

        path = resolve_export_path(
            relative_path,
            root=root,
        )

        total_bytes += path.stat().st_size

        if total_bytes > MAX_ARCHIVE_BYTES:

            raise ValueError(
                "Selected files exceed the archive "
                "size limit. Apply narrower filters."
            )

        paths.append(
            (relative_path, path)
        )

    buffer = BytesIO()

    with zipfile.ZipFile(
        buffer,

        mode="w",

        compression=zipfile.ZIP_DEFLATED,

        compresslevel=3,
    ) as archive:

        for relative_path, path in paths:

            archive.write(
                path,

                arcname=relative_path,
            )

    buffer.seek(0)

    return buffer.getvalue()


def inventory_signature(
    inventory: pd.DataFrame,
) -> tuple:
    """Identify a specific selection of result files."""

    return tuple(
        (
            row["Relative Path"],
            int(row["Size Bytes"]),
            int(row["Modified NS"]),
        )

        for _, row in inventory.iterrows()
    )


# ============================================================
# PAGE HEADER
# ============================================================

def render_header():
    """Render the reports and export header."""

    st.html(
        """
        <div class="page-header">

            <h1>Reports &amp; Export</h1>

            <p>
                Browse, preview and download generated
                genomic analysis results and data files.
            </p>

        </div>
        """
    )


# ============================================================
# SUMMARY METRICS
# ============================================================

def render_inventory_metrics(
    inventory: pd.DataFrame,
):
    """Display file inventory statistics."""

    metrics = summarize_inventory(
        inventory
    )

    columns = st.columns(4)

    columns[0].metric(
        "Available Files",
        metrics["total_files"],
    )

    columns[1].metric(
        "Result Tables",
        metrics["tables"],
    )

    columns[2].metric(
        "Generated Figures",
        metrics["figures"],
    )

    columns[3].metric(
        "Analysis Reports",
        metrics["reports"],
    )

    columns = st.columns(4)

    columns[0].metric(
        "Tree Files",
        metrics["trees"],
    )

    columns[1].metric(
        "Pipeline Logs",
        metrics["logs"],
    )

    columns[2].metric(
        "Data Files",

        int(
            inventory["Category"].isin(
                [
                    "Processed Data",
                    "Aligned Data",
                ]
            ).sum()
        ),
    )

    columns[3].metric(
        "Total File Size",

        format_file_size(
            metrics["total_bytes"]
        ),
    )


# ============================================================
# FILTER CONTROLS
# ============================================================

def render_filters(
    inventory: pd.DataFrame,
) -> pd.DataFrame:
    """Render the file explorer filters."""

    st.subheader(
        "Result Explorer"
    )

    available_stages = [
        stage

        for stage in STAGE_ORDER

        if stage in inventory["Stage"].values
    ]

    available_categories = [
        category

        for category in SCAN_DIRECTORIES

        if category in inventory["Category"].values
    ]

    left, middle, right = st.columns(
        [1, 1, 2]
    )

    with left:

        stage = st.selectbox(
            "Analysis Stage",

            ["All"] + available_stages,

            key="export_stage",
        )

    with middle:

        category = st.selectbox(
            "File Category",

            ["All"] + available_categories,

            key="export_category",
        )

    with right:

        search = st.text_input(
            "Search Files",

            placeholder="Search by filename or path...",

            key="export_search",
        )

    return filter_inventory(
        inventory,

        stage=stage,

        category=category,

        search=search,
    )


# ============================================================
# INVENTORY TABLE
# ============================================================

def render_inventory_table(
    inventory: pd.DataFrame,
):
    """Display the filtered file inventory."""

    total_size = int(
        inventory["Size Bytes"].sum()
    )

    st.caption(
        f"{len(inventory):,} matching files"
        f" | {format_file_size(total_size)}"
    )

    display = inventory[
        [
            "Filename",
            "Stage",
            "Category",
            "Extension",
            "Size",
            "Modified",
        ]
    ].copy()

    st.dataframe(
        display,

        width="stretch",

        height=340,

        hide_index=True,

        column_config={
            "Filename": st.column_config.TextColumn(
                width="large",
            ),

            "Extension": "Format",

            "Modified": "Last Modified",
        },
    )

    manifest = inventory[
        [
            "Filename",
            "Stage",
            "Category",
            "Extension",
            "Size Bytes",
            "Relative Path",
            "Modified",
        ]
    ]

    st.download_button(
        label="Download File Inventory",

        data=manifest.to_csv(
            index=False
        ).encode("utf-8-sig"),

        file_name="genomelab_file_inventory.csv",

        mime="text/csv",

        icon=":material/download:",

        key="export_inventory_download",
    )


# ============================================================
# TEXT PREVIEW
# ============================================================

def read_text_preview(
    path: Path,
    max_bytes=MAX_PREVIEW_BYTES,
):
    """Read a bounded text preview."""

    with path.open("rb") as file:

        content = file.read(
            max_bytes + 1
        )

    truncated = len(content) > max_bytes

    content = content[:max_bytes]

    text = content.decode(
        "utf-8-sig",

        errors="replace",
    )

    return text, truncated


# ============================================================
# FILE PREVIEW
# ============================================================

def render_file_preview(path: Path):
    """Preview the selected file based on its format."""

    extension = path.suffix.lower()

    if extension in IMAGE_EXTENSIONS:

        if path.stat().st_size > MAX_IMAGE_BYTES:

            st.info(
                "This image is too large for an "
                "embedded preview. Download it instead."
            )

            return

        st.image(
            str(path),

            caption=path.name,

            width="stretch",
        )

        return

    if extension in {".csv", ".tsv"}:

        separator = (
            "\t" if extension == ".tsv"
            else ","
        )

        data = pd.read_csv(
            path,

            sep=separator,

            nrows=PREVIEW_ROWS,
        )

        st.caption(
            f"Preview: up to {PREVIEW_ROWS} rows"
            f" | {len(data.columns)} columns"
        )

        st.dataframe(
            data,

            width="stretch",

            hide_index=True,

            height=400,
        )

        return

    if extension == ".json":

        if path.stat().st_size <= MAX_PREVIEW_BYTES:

            with path.open(
                encoding="utf-8-sig"
            ) as file:

                data = json.load(file)

            st.json(
                data,

                expanded=False,
            )

        else:

            content, truncated = read_text_preview(
                path
            )

            st.code(
                content,

                language="json",

                wrap_lines=True,
            )

            if truncated:

                st.caption(
                    "Preview truncated. Download "
                    "the complete JSON file."
                )

        return

    if extension in TEXT_EXTENSIONS:

        content, truncated = read_text_preview(
            path
        )

        st.code(
            content,

            language="text",

            wrap_lines=True,
        )

        if truncated:

            st.caption(
                "Preview limited to the first 64 KB. "
                "Download the file for its full contents."
            )

        return

    if extension == ".pdf":

        st.info(
            "Download the PDF to view the full document."
        )

        return

    st.info(
        "Preview is unavailable for this file type."
    )


# ============================================================
# SINGLE FILE EXPLORER
# ============================================================

def render_file_explorer(
    inventory: pd.DataFrame,
):
    """Render file selection, preview and download."""

    st.subheader(
        "File Preview & Download"
    )

    relative_path = st.selectbox(
        "Select a File",

        inventory["Relative Path"].tolist(),

        key="export_selected_file",
    )

    row = inventory[
        inventory["Relative Path"]
        == relative_path
    ].iloc[0]

    try:

        path = resolve_export_path(
            relative_path
        )

        columns = st.columns(3)

        columns[0].metric(
            "Analysis Stage",

            row["Stage"],
        )

        columns[1].metric(
            "File Format",

            row["Extension"],
        )

        columns[2].metric(
            "File Size",

            row["Size"],
        )

        st.caption(
            relative_path
        )

        if path.stat().st_size <= MAX_SINGLE_DOWNLOAD_BYTES:

            st.download_button(
                label="Download Selected File",

                data=path.read_bytes(),

                file_name=path.name,

                mime=get_mime_type(
                    path
                ),

                type="primary",

                icon=":material/download:",

                key="export_single_file_download",
            )

        else:

            st.warning(
                "This file exceeds the 50 MB individual "
                "download limit. Access the original "
                "file through the project directory."
            )

        with st.container(
            border=True
        ):

            render_file_preview(
                path
            )

    except (
        OSError,
        ValueError,
        pd.errors.ParserError,
    ) as error:

        st.error(
            f"Unable to open the selected file: {error}"
        )


# ============================================================
# BULK ARCHIVE EXPORT
# ============================================================

def render_bulk_export(
    inventory: pd.DataFrame,
):
    """Prepare a ZIP archive of the filtered result files."""

    st.subheader(
        "Bulk Export"
    )

    total_bytes = int(
        inventory["Size Bytes"].sum()
    )

    signature = inventory_signature(
        inventory
    )

    state_key = "genomelab_prepared_archive"

    archive_state = st.session_state.get(
        state_key
    )

    # Remove archives belonging to an old selection.

    if (
        archive_state is not None

        and archive_state["signature"] != signature
    ):

        del st.session_state[state_key]

        archive_state = None

    with st.container(
        border=True
    ):

        left, right = st.columns(2)

        left.metric(
            "Files to Export",

            len(inventory),
        )

        right.metric(
            "Uncompressed Size",

            format_file_size(total_bytes),
        )

        st.caption(
            "The archive contains files matching the "
            "current filters and preserves their original "
            "project directory structure."
        )

        exceeds_limit = (
            total_bytes > MAX_ARCHIVE_BYTES
        )

        if exceeds_limit:

            st.warning(
                "The selection exceeds 150 MB. "
                "Apply narrower filters before exporting."
            )

        prepare_clicked = st.button(
            "Prepare ZIP Archive",

            icon=":material/folder_zip:",

            disabled=exceeds_limit,

            type="primary",

            key="export_prepare_archive",
        )

        if prepare_clicked:

            try:

                with st.spinner(
                    "Preparing the ZIP archive..."
                ):

                    archive = build_export_archive(
                        inventory
                    )

                archive_state = {
                    "signature": signature,

                    "data": archive,
                }

                st.session_state[
                    state_key
                ] = archive_state

            except (
                OSError,
                ValueError,
            ) as error:

                st.error(
                    f"Archive preparation failed: {error}"
                )

        if archive_state is not None:

            st.success(
                "ZIP archive is ready."
            )

            st.download_button(
                label="Download ZIP Archive",

                data=archive_state["data"],

                file_name="GenomeLab_Results.zip",

                mime="application/zip",

                icon=":material/download:",

                key="export_archive_download",
            )


# ============================================================
# MAIN PAGE RENDERER
# ============================================================

def render_exports():
    """Render the complete reports and export page."""

    render_header()

    inventory = collect_export_inventory()

    if inventory.empty:

        st.warning(
            "No generated result files were found."
        )

        return

    render_inventory_metrics(
        inventory
    )

    st.divider()

    filtered = render_filters(
        inventory
    )

    if filtered.empty:

        st.session_state.pop(
            "genomelab_prepared_archive",
            None,
        )

        st.info(
            "No files match the selected filters."
        )

        return

    render_inventory_table(
        filtered
    )

    st.divider()

    render_file_explorer(
        filtered
    )

    st.divider()

    render_bulk_export(
        filtered
    )