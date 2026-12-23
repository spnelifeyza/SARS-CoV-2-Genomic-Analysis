"""Reusable report and log viewers for the GenomeLab dashboard."""

from pathlib import Path
from html import escape
import json
import re

import pandas as pd
import streamlit as st

from dashboard.theme import COLORS, FONT_FAMILY

from dashboard.data_loader import (
    DataLoaderError,
    load_text,
    load_json,
    list_reports,
    list_logs,
    get_file_information,
    format_filename,
)

from dashboard.components.downloads import (
    DownloadError,
    render_file_download,
    validate_download_path,
    format_file_size,
)


# ============================================================
# REPORT CONFIGURATION
# ============================================================

REPORT_STAGES = {
    "main": "Main Pipeline",
    "preprocessing": "Preprocessing",
    "alignment": "Sequence Alignment",
    "mutation": "Mutation Analysis",
    "phylogenetic": "Phylogenetic Analysis",
    "tests": "Software Testing",
}

LOG_LEVELS = [
    "DEBUG",
    "INFO",
    "WARNING",
    "ERROR",
    "CRITICAL",
    "OTHER",
]

LOG_LEVEL_COLORS = {
    "DEBUG": COLORS["muted"],
    "INFO": COLORS["text"],
    "WARNING": COLORS["warning"],
    "ERROR": COLORS["error"],
    "CRITICAL": COLORS["error"],
    "OTHER": COLORS["muted"],
}

LINE_LIMIT_OPTIONS = [
    50,
    100,
    250,
    500,
    1000,
    None,
]

DEFAULT_LINE_LIMIT = 100

MAX_PREVIEW_LINES = 5000

REPORT_EXTENSIONS = {
    ".txt",
    ".json",
    ".log",
    ".pdf",
}

LOG_LEVEL_PATTERN = re.compile(
    r"(?:^|\|\s*|\s|\[)"
    r"(DEBUG|INFO|WARNING|WARN|ERROR|CRITICAL)"
    r"(?=\s*(?:\||\]|:|-|$))",
    flags=re.IGNORECASE,
)


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class ReportError(Exception):
    """Raised when a report cannot be displayed."""


# ============================================================
# REPORT STYLES
# ============================================================

REPORT_CSS = f"""
<style>

.genome-report-title {{
    font-family: {FONT_FAMILY};
    font-size: 16px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-report-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.5;
    margin-bottom: 12px;
}}

.genome-report-metadata {{
    background-color: {COLORS["lavender"]};
    border: 1px solid {COLORS["border"]};
    border-radius: 9px;
    padding: 10px 14px;
    margin-bottom: 10px;

    font-size: 11px;
    color: {COLORS["muted"]};

    overflow-wrap: anywhere;
}}

.genome-report-filename {{
    font-size: 13px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-log-container {{
    background-color: {COLORS["surface"]};

    border: 1px solid {COLORS["border"]};
    border-radius: 10px;

    padding: 12px;

    max-height: 520px;

    overflow: auto;

    font-family:
        "Consolas",
        "Courier New",
        monospace;

    font-size: 11px;
    line-height: 1.7;
}}

.genome-log-line {{
    display: flex;
    gap: 12px;

    min-height: 18px;

    white-space: pre-wrap;
    overflow-wrap: anywhere;
}}

.genome-log-number {{
    min-width: 45px;

    text-align: right;

    color: {COLORS["muted"]};

    opacity: 0.65;

    user-select: none;
}}

.genome-log-message {{
    flex: 1;
    min-width: 0;
}}

.genome-report-summary {{
    font-size: 11px;
    color: {COLORS["muted"]};
    margin-top: 6px;
    margin-bottom: 6px;
}}

</style>
"""


def apply_report_styles() -> None:
    """Apply report and log viewer styles."""

    st.html(REPORT_CSS)


# ============================================================
# REPORT VALIDATION
# ============================================================

def validate_report_path(
    path: str | Path,
) -> Path:
    """Validate a supported report file."""

    try:
        path = validate_download_path(path)

    except DownloadError as exc:
        raise ReportError(str(exc)) from exc

    if path.suffix.lower() not in REPORT_EXTENSIONS:

        raise ReportError(
            f"Unsupported report format: {path.suffix}"
        )

    return path


# ============================================================
# REPORT INFORMATION
# ============================================================

def get_report_details(
    path: str | Path,
) -> dict:
    """Return metadata for a report."""

    path = validate_report_path(path)

    information = get_file_information(path)

    return {
        **information,

        "title": format_filename(path),

        "format": path.suffix.lstrip(".").upper(),

        "formatted_size": format_file_size(
            information["size_bytes"]
        ),
    }


# ============================================================
# REPORT SEARCH
# ============================================================

def search_reports(
    files: list[Path],
    query: str = "",
) -> list[Path]:
    """Search report filenames."""

    query = query.strip().lower()

    if not query:
        return list(files)

    return [
        path
        for path in files
        if query in path.name.lower()
        or query in format_filename(path).lower()
    ]


# ============================================================
# TEXT LINE PROCESSING
# ============================================================

def split_report_lines(
    content: str,
) -> list[str]:
    """Split a text report into individual lines."""

    return content.splitlines()


def search_report_lines(
    lines: list[str],
    query: str = "",
) -> list[str]:
    """Search report content without case sensitivity."""

    query = query.strip().lower()

    if not query:
        return list(lines)

    return [
        line
        for line in lines
        if query in line.lower()
    ]


def limit_report_lines(
    lines: list[str],
    limit: int | None = None,
    from_end: bool = False,
) -> list[str]:
    """Return the first or last selected report lines."""

    if limit is None:
        return list(lines)

    if limit < 0:
        raise ReportError(
            "Line limit cannot be negative."
        )

    if limit == 0:
        return []

    if from_end:
        return lines[-limit:]

    return lines[:limit]


# ============================================================
# LOG LEVEL DETECTION
# ============================================================

def detect_log_level(line: str) -> str:
    """Detect the severity level of a log entry."""

    match = LOG_LEVEL_PATTERN.search(line)

    if match is None:
        return "OTHER"

    level = match.group(1).upper()

    if level == "WARN":
        return "WARNING"

    return level


# ============================================================
# LOG PARSING
# ============================================================

def parse_log_lines(
    content: str,
) -> pd.DataFrame:
    """Parse log content into numbered records."""

    records = []

    for number, line in enumerate(
        content.splitlines(),
        start=1,
    ):

        records.append({
            "Line": number,

            "Level": detect_log_level(line),

            "Message": line,
        })

    return pd.DataFrame(
        records,
        columns=[
            "Line",
            "Level",
            "Message",
        ],
    )


# ============================================================
# LOG FILTERING
# ============================================================

def filter_log_records(
    records: pd.DataFrame,
    levels: list[str] | None = None,
    query: str = "",
) -> pd.DataFrame:
    """Filter parsed logs by severity and search text."""

    required_columns = {
        "Line",
        "Level",
        "Message",
    }

    if not required_columns.issubset(records.columns):

        raise ReportError(
            "Invalid log record structure."
        )

    result = records.copy()

    if levels:

        normalized_levels = [
            level.upper()
            for level in levels
        ]

        result = result.loc[
            result["Level"].isin(
                normalized_levels
            )
        ]

    query = query.strip()

    if query:

        result = result.loc[
            result["Message"]
            .astype("string")
            .str.contains(
                query,
                case=False,
                regex=False,
                na=False,
            )
        ]

    return result.copy()


# ============================================================
# LOG STATISTICS
# ============================================================

def get_log_statistics(
    records: pd.DataFrame,
) -> dict[str, int]:
    """Count log entries by severity level."""

    if "Level" not in records.columns:

        raise ReportError(
            "Log records require a Level column."
        )

    counts = records["Level"].value_counts()

    return {
        level: int(counts.get(level, 0))
        for level in LOG_LEVELS
    }


# ============================================================
# LOG HTML GENERATION
# ============================================================

def build_log_html(
    records: pd.DataFrame,
    show_line_numbers: bool = True,
) -> str:
    """Generate safe HTML for color-coded log entries."""

    required_columns = {
        "Line",
        "Level",
        "Message",
    }

    if not required_columns.issubset(records.columns):

        raise ReportError(
            "Invalid log record structure."
        )

    html_lines = []

    for record in records.to_dict("records"):

        level = record["Level"]

        color = LOG_LEVEL_COLORS.get(
            level,
            COLORS["muted"],
        )

        number_html = ""

        if show_line_numbers:

            number_html = f"""
            <span class="genome-log-number">
                {escape(str(record["Line"]))}
            </span>
            """

        message = escape(
            str(record["Message"])
        )

        html_lines.append(
            f"""
            <div class="genome-log-line">

                {number_html}

                <span
                    class="genome-log-message"
                    style="color: {color};"
                >{message}</span>

            </div>
            """
        )

    return (
        '<div class="genome-log-container">'
        + "".join(html_lines)
        + "</div>"
    )


# ============================================================
# JSON FORMATTING
# ============================================================

def format_json_report(
    content,
    indent: int = 2,
) -> str:
    """Format JSON report content for display."""

    if indent < 0:

        raise ReportError(
            "JSON indentation cannot be negative."
        )

    return json.dumps(
        content,
        indent=indent,
        ensure_ascii=False,
    )


# ============================================================
# JSON FLATTENING
# ============================================================

def flatten_json(
    content,
    parent_key: str = "",
    separator: str = ".",
) -> dict:
    """Flatten nested JSON objects into key-value records."""

    result = {}

    if isinstance(content, dict):

        if not content:
            result[parent_key or "value"] = {}

        for key, value in content.items():

            new_key = (
                f"{parent_key}{separator}{key}"
                if parent_key
                else str(key)
            )

            result.update(
                flatten_json(
                    value,
                    parent_key=new_key,
                    separator=separator,
                )
            )

    elif isinstance(content, list):

        if not content:
            result[parent_key or "value"] = []

        for index, value in enumerate(content):

            new_key = (
                f"{parent_key}[{index}]"
                if parent_key
                else f"[{index}]"
            )

            result.update(
                flatten_json(
                    value,
                    parent_key=new_key,
                    separator=separator,
                )
            )

    else:

        result[parent_key or "value"] = content

    return result


def json_to_dataframe(content) -> pd.DataFrame:
    """Convert structured JSON into a key-value table."""

    flattened = flatten_json(content)

    return pd.DataFrame({
        "Key": list(flattened.keys()),

        "Value": [
            str(value)
            for value in flattened.values()
        ],
    })


# ============================================================
# REPORT INVENTORY
# ============================================================

def get_report_inventory() -> pd.DataFrame:
    """Count available reports by analysis stage."""

    records = []

    for stage, label in REPORT_STAGES.items():

        files = list_reports(stage)

        records.append({
            "Stage": label,

            "Text Reports": sum(
                path.suffix.lower() == ".txt"
                for path in files
            ),

            "JSON Reports": sum(
                path.suffix.lower() == ".json"
                for path in files
            ),

            "PDF Reports": sum(
                path.suffix.lower() == ".pdf"
                for path in files
            ),

            "Total": len(files),
        })

    return pd.DataFrame(records)


# ============================================================
# REPORT HEADER
# ============================================================

def render_report_header(
    title: str = "",
    description: str = "",
) -> None:
    """Render a report section heading."""

    if title:

        st.html(
            f"""
            <div class="genome-report-title">
                {escape(title)}
            </div>
            """
        )

    if description:

        st.html(
            f"""
            <div class="genome-report-description">
                {escape(description)}
            </div>
            """
        )


# ============================================================
# REPORT METADATA
# ============================================================

def render_report_metadata(
    path: str | Path,
) -> None:
    """Display report filename and metadata."""

    details = get_report_details(path)

    modified_at = details["modified_at"]

    if hasattr(modified_at, "strftime"):

        modified_at = modified_at.strftime(
            "%Y-%m-%d %H:%M UTC"
        )

    st.html(
        f"""
        <div class="genome-report-metadata">

            <div class="genome-report-filename">
                {escape(details["name"])}
            </div>

            Format: {escape(details["format"])}
            |
            Size: {escape(details["formatted_size"])}
            |
            Modified: {escape(str(modified_at))}

        </div>
        """
    )


# ============================================================
# TEXT REPORT VIEWER
# ============================================================

def render_text_report(
    path: str | Path,
    key: str,
    enable_search: bool = True,
    enable_download: bool = True,
    height: int = 500,
) -> None:
    """Display a plain-text analysis report."""

    apply_report_styles()

    try:

        path = validate_report_path(path)

        content = load_text(path)

        render_report_metadata(path)

    except (ReportError, DataLoaderError) as exc:

        st.error(str(exc))

        return

    lines = split_report_lines(content)

    total_lines = len(lines)

    if enable_search:

        query = st.text_input(
            "Search report content",
            placeholder="Enter a keyword...",
            key=f"{key}_search",
        )

        lines = search_report_lines(
            lines,
            query,
        )

    matching_lines = len(lines)

    if not lines:

        st.info(
            "No matching report content."
        )

    else:

        visible_lines = lines[:MAX_PREVIEW_LINES]

        st.text_area(
            "Report content",

            value="\n".join(visible_lines),

            height=height,

            disabled=True,

            key=f"{key}_content",

            label_visibility="collapsed",
        )

        st.caption(
            f"Showing {len(visible_lines):,} "
            f"of {matching_lines:,} matching lines "
            f"| Total: {total_lines:,}"
        )

        if matching_lines > MAX_PREVIEW_LINES:

            st.info(
                "Preview limit reached. Download the "
                "original report to view all content."
            )

    if enable_download:

        render_file_download(
            path,
            key=f"{key}_download",
            label="Download original report",
        )


# ============================================================
# JSON REPORT VIEWER
# ============================================================

def render_json_report(
    path: str | Path,
    key: str,
    enable_download: bool = True,
) -> None:
    """Display a JSON report in multiple formats."""

    apply_report_styles()

    try:

        path = validate_report_path(path)

        content = load_json(path)

        render_report_metadata(path)

    except (ReportError, DataLoaderError) as exc:

        st.error(str(exc))

        return

    view_mode = st.radio(
        "Display format",

        options=[
            "Structured",
            "Raw JSON",
            "Key-value table",
        ],

        horizontal=True,

        key=f"{key}_view_mode",
    )

    if view_mode == "Structured":

        st.json(
            content,
            expanded=False,
        )

    elif view_mode == "Raw JSON":

        st.code(
            format_json_report(content),
            language="json",
        )

    else:

        data = json_to_dataframe(content)

        query = st.text_input(
            "Search JSON fields",

            placeholder="Enter a field or value...",

            key=f"{key}_json_search",
        )

        if query.strip():

            mask = (
                data["Key"].str.contains(
                    query,
                    case=False,
                    regex=False,
                    na=False,
                )
                |
                data["Value"].str.contains(
                    query,
                    case=False,
                    regex=False,
                    na=False,
                )
            )

            data = data.loc[mask]

        st.dataframe(
            data,

            hide_index=True,

            use_container_width=True,

            height=450,
        )

        st.caption(
            f"{len(data):,} matching fields"
        )

    if enable_download:

        render_file_download(
            path,
            key=f"{key}_download",
            label="Download JSON report",
        )


# ============================================================
# LOG STATISTICS DISPLAY
# ============================================================

def render_log_statistics(
    records: pd.DataFrame,
) -> None:
    """Display log severity counts."""

    statistics = get_log_statistics(records)

    columns = st.columns(
        4,
        gap="small",
    )

    metrics = [
        ("Total Lines", len(records)),
        ("Info", statistics["INFO"]),
        ("Warnings", statistics["WARNING"]),
        (
            "Errors",
            statistics["ERROR"]
            + statistics["CRITICAL"],
        ),
    ]

    for column, (label, value) in zip(
        columns,
        metrics,
    ):

        with column:

            st.metric(
                label=label,
                value=f"{value:,}",
            )


# ============================================================
# LOG VIEWER
# ============================================================

def render_log_viewer(
    path: str | Path,
    key: str,
    show_statistics: bool = True,
    enable_download: bool = True,
) -> None:
    """Render a searchable, color-coded pipeline log."""

    apply_report_styles()

    try:

        path = validate_report_path(path)

        content = load_text(path)

        render_report_metadata(path)

    except (ReportError, DataLoaderError) as exc:

        st.error(str(exc))

        return

    records = parse_log_lines(content)

    if records.empty:

        st.info(
            "The log file is empty."
        )

        return

    if show_statistics:

        render_log_statistics(records)

    query = st.text_input(
        "Search log messages",

        placeholder="Enter a keyword...",

        key=f"{key}_search",
    )

    level_col, limit_col = st.columns(
        2,
        gap="small",
    )

    with level_col:

        selected_levels = st.multiselect(
            "Log levels",

            options=LOG_LEVELS,

            default=[],

            placeholder="All levels",

            key=f"{key}_levels",
        )

    with limit_col:

        line_limit = st.selectbox(
            "Display last",

            options=LINE_LIMIT_OPTIONS,

            index=LINE_LIMIT_OPTIONS.index(
                DEFAULT_LINE_LIMIT
            ),

            format_func=lambda value: (
                "All lines"
                if value is None
                else f"{value:,} lines"
            ),

            key=f"{key}_line_limit",
        )

    show_line_numbers = st.checkbox(
        "Show line numbers",

        value=True,

        key=f"{key}_line_numbers",
    )

    filtered = filter_log_records(
        records,

        levels=selected_levels,

        query=query,
    )

    matching_count = len(filtered)

    effective_limit = (
        MAX_PREVIEW_LINES
        if line_limit is None
        else min(
            line_limit,
            MAX_PREVIEW_LINES,
        )
    )

    visible = filtered.tail(
        effective_limit
    )

    if visible.empty:

        st.info(
            "No log entries match the filters."
        )

    else:

        st.html(
            build_log_html(
                visible,

                show_line_numbers=show_line_numbers,
            )
        )

    st.caption(
        f"Showing {len(visible):,} "
        f"of {matching_count:,} matching entries "
        f"| Total: {len(records):,}"
    )

    if (
        line_limit is None
        and matching_count > MAX_PREVIEW_LINES
    ):

        st.info(
            "Preview limit reached. Download the "
            "original log to view all entries."
        )

    if enable_download:

        render_file_download(
            path,

            key=f"{key}_download",

            label="Download original log",
        )


# ============================================================
# AUTOMATIC REPORT VIEWER
# ============================================================

def render_report(
    path: str | Path,
    key: str,
) -> None:
    """Choose a viewer based on the report file format."""

    try:

        path = validate_report_path(path)

    except ReportError as exc:

        st.error(str(exc))

        return

    extension = path.suffix.lower()

    if extension == ".json":

        render_json_report(
            path,
            key=key,
        )

    elif extension == ".log":

        render_log_viewer(
            path,
            key=key,
        )

    elif extension == ".txt":

        render_text_report(
            path,
            key=key,
        )

    elif extension == ".pdf":

        apply_report_styles()

        render_report_metadata(path)

        st.info(
            "Download the PDF to view its full content."
        )

        render_file_download(
            path,
            key=f"{key}_download",
            label="Download PDF report",
        )


# ============================================================
# REPORT EXPLORER
# ============================================================

def render_report_explorer(
    key: str,
    stage: str | None = None,
    title: str = "Analysis Reports",
    description: str = "",
) -> None:
    """Render an interactive report file explorer."""

    apply_report_styles()

    render_report_header(
        title,
        description,
    )

    if stage is None:

        selected_stage = st.selectbox(
            "Analysis stage",

            options=[
                None,
                *REPORT_STAGES,
            ],

            format_func=lambda value: (
                "All stages"
                if value is None
                else REPORT_STAGES[value]
            ),

            key=f"{key}_stage",
        )

    else:

        selected_stage = stage.strip().lower()

        if selected_stage not in REPORT_STAGES:

            st.error(
                f"Unknown report stage: {stage}"
            )

            return

    files = list_reports(
        selected_stage
    )

    if not files:

        st.info(
            "No reports are available."
        )

        return

    query = st.text_input(
        "Search report files",

        placeholder="Enter a report name...",

        key=f"{key}_file_search",
    )

    files = search_reports(
        files,
        query,
    )

    if not files:

        st.info(
            "No reports match the search."
        )

        return

    selected_file = st.selectbox(
        "Select report",

        options=files,

        format_func=lambda path: (
            f"{path.parent.name.replace('_', ' ').title()}"
            f" / {path.name}"
        ),

        key=f"{key}_selected_file",
    )

    st.caption(
        f"{len(files):,} available reports"
    )

    render_report(
        selected_file,

        key=f"{key}_viewer_{selected_file.as_posix()}",
    )


# ============================================================
# PIPELINE LOG EXPLORER
# ============================================================

def render_pipeline_logs(
    key: str,
    stage: str | None = None,
) -> None:
    """Display available pipeline execution logs."""

    apply_report_styles()

    render_report_header(
        title="Pipeline Execution Logs",

        description=(
            "Inspect pipeline messages, warnings "
            "and execution errors."
        ),
    )

    files = list_logs(stage)

    if not files:

        st.info(
            "No pipeline logs are available."
        )

        return

    selected_log = st.selectbox(
        "Select pipeline log",

        options=files,

        format_func=lambda path: (
            format_filename(path)
        ),

        key=f"{key}_selected_log",
    )

    render_log_viewer(
        selected_log,

        key=f"{key}_viewer_{selected_log.as_posix()}",
    )


# ============================================================
# TEST REPORT EXPLORER
# ============================================================

def render_test_reports(
    key: str,
) -> None:
    """Display software validation and unit testing reports."""

    render_report_explorer(
        key=key,

        stage="tests",

        title="Software Testing Reports",

        description=(
            "Inspect unit testing and complete "
            "project validation results."
        ),
    )