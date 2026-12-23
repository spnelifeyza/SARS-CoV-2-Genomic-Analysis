"""Pipeline and software validation page for GenomeLab."""

from pathlib import Path
import json
import re

import pandas as pd
import plotly.express as px
import streamlit as st


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

RESULTS_ROOT = PROJECT_ROOT / "results"

MAIN_SUMMARY_PATH = (
    RESULTS_ROOT
    / "reports/main/main_pipeline_summary.json"
)

TEST_REPORTS_ROOT = RESULTS_ROOT / "reports/tests"

STAGES = [
    "Preprocessing",
    "Alignment",
    "Mutation",
    "Phylogenetic",
]

STAGE_COLORS = {
    "Preprocessing": "#94B6A6",
    "Alignment": "#91B0CE",
    "Mutation": "#D89AB5",
    "Phylogenetic": "#AE9ACB",
}

STATUS_COLORS = {
    "PASSED": "#94B6A6",
    "FAILED": "#CE8E99",
    "SKIPPED": "#DFB28D",
    "NOT RUN": "#9CA3AF",
    "UNKNOWN": "#B8AFBF",
    "INTERRUPTED": "#DFB28D",
}


# ============================================================
# PIPELINE METADATA
# ============================================================

PIPELINE_METADATA = {
    "Preprocessing": {
        "module": "src.preprocessing.pipeline",

        "description": (
            "Load, validate, clean and standardize "
            "genomic sequences and metadata."
        ),

        "methods": (
            "Sequence validation, metadata validation, "
            "duplicate detection, nucleotide statistics "
            "and data standardization."
        ),

        "inputs": [
            "data/raw/",
        ],

        "outputs": [
            "data/processed/",
            "results/tables/preprocessing/",
            "results/figures/preprocessing/",
            "results/reports/preprocessing/",
        ],
    },

    "Alignment": {
        "module": "src.alignment.pipeline",

        "description": (
            "Perform multiple sequence alignment and "
            "regional pairwise sequence comparisons."
        ),

        "methods": (
            "MAFFT, Needleman-Wunsch, "
            "Smith-Waterman and Dot Plot."
        ),

        "inputs": [
            "data/processed/",
        ],

        "outputs": [
            "data/aligned/",
            "results/tables/alignment/",
            "results/figures/alignment/",
            "results/reports/alignment/",
        ],
    },

    "Mutation": {
        "module": "src.mutation.pipeline",

        "description": (
            "Identify, annotate and compare genomic "
            "mutations and amino acid changes."
        ),

        "methods": (
            "Reference-based mutation detection, "
            "coordinate mapping, region annotation, "
            "amino acid analysis, mutation frequency "
            "and Jaccard similarity."
        ),

        "inputs": [
            "data/aligned/aligned_genomes.fasta",
            "data/processed/combined_metadata.csv",
            "data/raw/reference.gb",
        ],

        "outputs": [
            "results/tables/mutation/",
            "results/figures/mutation/",
            "results/reports/mutation/",
        ],
    },

    "Phylogenetic": {
        "module": "src.phylogenetic.pipeline",

        "description": (
            "Analyze genomic conservation, genetic "
            "distances and evolutionary relationships."
        ),

        "methods": (
            "Conserved region analysis, p-distance, "
            "Jukes-Cantor, UPGMA, Neighbor Joining, "
            "bootstrap and Robinson-Foulds comparison."
        ),

        "inputs": [
            "data/aligned/aligned_genomes.fasta",
        ],

        "outputs": [
            "results/tables/phylogenetic/",
            "results/trees/phylogenetic/",
            "results/figures/phylogenetic/",
            "results/reports/phylogenetic/",
        ],
    },
}


# ============================================================
# FILE UTILITIES
# ============================================================

def read_text_file(path: Path) -> str:
    """Read a text report with automatic encoding detection."""

    raw = Path(path).read_bytes()

    # UTF-32 BOM detection

    if raw.startswith(
        (
            b"\xff\xfe\x00\x00",
            b"\x00\x00\xfe\xff",
        )
    ):
        return raw.decode(
            "utf-32",
            errors="replace",
        )

    # UTF-16 BOM detection

    if raw.startswith(
        (
            b"\xff\xfe",
            b"\xfe\xff",
        )
    ):
        return raw.decode(
            "utf-16",
            errors="replace",
        )

    # UTF-8 BOM detection

    if raw.startswith(b"\xef\xbb\xbf"):
        return raw.decode(
            "utf-8-sig",
            errors="replace",
        )

    # UTF-16 without BOM

    sample = raw[:4096]

    if sample and sample.count(b"\x00") > len(sample) * 0.2:

        even_nulls = sample[::2].count(b"\x00")

        odd_nulls = sample[1::2].count(b"\x00")

        encoding = (
            "utf-16-le"
            if odd_nulls > even_nulls
            else "utf-16-be"
        )

        return raw.decode(
            encoding,
            errors="replace",
        )

    return raw.decode(
        "utf-8",
        errors="replace",
    )


def read_json_file(path: Path) -> dict:
    """Read a pipeline summary JSON file."""

    with Path(path).open(
        encoding="utf-8-sig"
    ) as file:

        return json.load(file)


def normalize_status(status) -> str:
    """Normalize pipeline status names."""

    value = str(status).strip().upper()

    value = value.replace("_", " ")

    if value in {
        "SUCCESS",
        "PASSED",
        "PASS",
        "COMPLETED",
    }:
        return "PASSED"

    if value in {
        "FAILED",
        "FAILURE",
        "ERROR",
        "FAIL",
    }:
        return "FAILED"

    if value in {"SKIPPED", "SKIP"}:
        return "SKIPPED"

    if value in {"NOT RUN", "PENDING"}:
        return "NOT RUN"

    if value == "INTERRUPTED":
        return "INTERRUPTED"

    return "UNKNOWN"


def format_duration(seconds) -> str:
    """Format a recorded duration."""

    if seconds is None or pd.isna(seconds):
        return "N/A"

    seconds = float(seconds)

    if seconds < 60:
        return f"{seconds:.2f} s"

    minutes = int(seconds // 60)

    remainder = seconds % 60

    return f"{minutes}m {remainder:.2f}s"


# ============================================================
# MAIN PIPELINE SUMMARY
# ============================================================

def load_main_summary() -> dict:
    """Load the main orchestrator summary."""

    return read_json_file(MAIN_SUMMARY_PATH)


def prepare_main_stage_table(
    summary: dict,
) -> pd.DataFrame:
    """Normalize main pipeline stage records."""

    records = []

    stage_map = {
        metadata["module"]: stage
        for stage, metadata in PIPELINE_METADATA.items()
    }

    for item in summary.get("stages", []):

        module = item.get("module", "")

        stage = stage_map.get(
            module,
            item.get("stage_name", "Unknown"),
        )

        records.append({
            "Stage Number": item.get("stage_number"),
            "Stage": stage,
            "Module": module,
            "Status": normalize_status(
                item.get("status")
            ),
            "Duration (s)": item.get("duration_seconds"),
            "Exit Code": item.get("exit_code"),
            "Started At": item.get("started_at"),
            "Completed At": item.get("completed_at"),
        })

    return pd.DataFrame(
        records,
        columns=[
            "Stage Number",
            "Stage",
            "Module",
            "Status",
            "Duration (s)",
            "Exit Code",
            "Started At",
            "Completed At",
        ],
    )


# ============================================================
# PIPELINE STEP COLUMNS
# ============================================================

STEP_COLUMNS = [
    "Step",
    "Name",
    "Status",
    "Duration (s)",
]


# ============================================================
# PREPROCESSING LOG PARSER
# ============================================================

def parse_preprocessing_log(
    text: str,
) -> pd.DataFrame:
    """Parse the preprocessing pipeline log format."""

    pattern = re.compile(
        r"^\s*\[(\d+\.\d+)\]\s*"
        r"(.+?)\s*:\s*"
        r"(STARTED|COMPLETED|PASSED|FAILED|"
        r"SKIPPED|SUCCESS|ERROR)\s*$",
        re.IGNORECASE,
    )

    records = {}

    for line in text.splitlines():

        match = pattern.search(line)

        if not match:
            continue

        section = match.group(1)

        name = match.group(2).strip()

        raw_status = match.group(3).upper()

        key = (section, name)

        # Reset records when another run begins.

        if section == "3.1" and key in records:
            records.clear()

        # Operations may share a section number.

        if key not in records:

            records[key] = {
                "Step": len(records) + 1,
                "Log Section": section,
                "Name": name,
                "Status": "UNKNOWN",
                "Duration (s)": None,
            }

        # Completion replaces STARTED.

        if raw_status != "STARTED":

            records[key]["Status"] = (
                normalize_status(raw_status)
            )

    return pd.DataFrame(
        list(records.values()),
        columns=[
            "Step",
            "Log Section",
            "Name",
            "Status",
            "Duration (s)",
        ],
    )


# ============================================================
# ALIGNMENT LOG PARSER
# ============================================================

def parse_stage_log(
    text: str,
) -> pd.DataFrame:
    """Parse numbered stages from an alignment pipeline log."""

    records = []

    current = None

    header_pattern = re.compile(
        r"^\s*(?:STAGE|STEP)\s+"
        r"(\d+)\s*[:.\-]\s*(.+?)\s*$",
        re.IGNORECASE,
    )

    status_pattern = re.compile(
        r"(?:stage|step)\s+status\s*:\s*"
        r"(PASSED|FAILED|SKIPPED|"
        r"COMPLETED|SUCCESS|NOT RUN)",
        re.IGNORECASE,
    )

    duration_pattern = re.compile(
        r"(?:time|duration)\s*:\s*"
        r"(\d+(?:\.\d+)?)\s*"
        r"(?:seconds?|s)\b",
        re.IGNORECASE,
    )

    for line in text.splitlines():

        header = header_pattern.search(line)

        if header:

            step_number = int(header.group(1))

            if current is not None:
                records.append(current)

            if step_number == 1 and records:
                records = []

            current = {
                "Step": step_number,
                "Name": header.group(2).strip(),
                "Status": "UNKNOWN",
                "Duration (s)": None,
            }

            continue

        if current is None:
            continue

        status = status_pattern.search(line)

        if status:

            current["Status"] = normalize_status(
                status.group(1)
            )

            duration = duration_pattern.search(line)

            if duration:

                current["Duration (s)"] = float(
                    duration.group(1)
                )

    if current is not None:
        records.append(current)

    return pd.DataFrame(
        records,
        columns=STEP_COLUMNS,
    )


# ============================================================
# PIPELINE STEP LOADING
# ============================================================

def load_pipeline_steps(
    stage: str,
) -> pd.DataFrame:
    """Load internal steps from JSON or log records."""

    if stage not in STAGES:

        raise ValueError(
            f"Unknown pipeline stage: {stage}"
        )

    name = stage.lower()

    summary_path = (
        RESULTS_ROOT
        / "reports"
        / name
        / "pipeline_summary.json"
    )

    records = []

    # --------------------------------------------------------
    # MUTATION PIPELINE
    # --------------------------------------------------------

    if stage == "Mutation":

        if not summary_path.is_file():

            return pd.DataFrame(
                columns=STEP_COLUMNS
            )

        summary = read_json_file(summary_path)

        for item in summary.get("Stages", []):

            records.append({
                "Step": item.get("Stage_Number"),

                "Name": item.get("Stage_Name"),

                "Status": normalize_status(
                    item.get("Status")
                ),

                "Duration (s)": item.get(
                    "Duration_Seconds"
                ),
            })

    # --------------------------------------------------------
    # PHYLOGENETIC PIPELINE
    # --------------------------------------------------------

    elif stage == "Phylogenetic":

        if not summary_path.is_file():

            return pd.DataFrame(
                columns=STEP_COLUMNS
            )

        summary = read_json_file(summary_path)

        for item in summary.get("steps", []):

            records.append({
                "Step": item.get("step_number"),

                "Name": item.get("step_name"),

                "Status": normalize_status(
                    item.get("status")
                ),

                "Duration (s)": item.get(
                    "duration_seconds"
                ),
            })

    # --------------------------------------------------------
    # PREPROCESSING AND ALIGNMENT PIPELINES
    # --------------------------------------------------------

    else:

        log_path = (
            RESULTS_ROOT
            / "logs"
            / name
            / f"{name}_pipeline.log"
        )

        if not log_path.is_file():

            return pd.DataFrame(
                columns=STEP_COLUMNS
            )

        content = read_text_file(log_path)

        if stage == "Preprocessing":

            return parse_preprocessing_log(content)

        return parse_stage_log(content)

    return pd.DataFrame(
        records,
        columns=STEP_COLUMNS,
    )


# ============================================================
# TEST REPORT PARSING
# ============================================================

TEST_COUNT_COLUMNS = {
    "passed": "Passed",
    "failed": "Failed",
    "error": "Errors",
    "errors": "Errors",
    "skipped": "Skipped",
    "xfailed": "XFailed",
    "xpassed": "XPassed",
}


def parse_pytest_summary(
    text: str,
) -> dict:
    """Extract the final pytest result summary."""

    summary_line = None

    duration = None

    for line in text.splitlines():

        cleaned = line.strip(" =\t")

        match = re.search(
            r"\bin\s+(\d+(?:\.\d+)?)s\b",
            cleaned,
        )

        if not match:
            continue

        counts = re.findall(
            r"\b(\d+)\s+"
            r"(passed|failed|errors?|skipped|"
            r"xfailed|xpassed)\b",
            cleaned,
            flags=re.IGNORECASE,
        )

        if counts:

            summary_line = cleaned

            duration = float(match.group(1))

    if summary_line is None:

        return {
            "Passed": None,
            "Failed": None,
            "Errors": None,
            "Skipped": None,
            "XFailed": None,
            "XPassed": None,
            "Total": None,
            "Duration (s)": None,
            "Success Rate (%)": None,
            "Status": "UNKNOWN",
        }

    result = {
        "Passed": 0,
        "Failed": 0,
        "Errors": 0,
        "Skipped": 0,
        "XFailed": 0,
        "XPassed": 0,
    }

    for count, label in re.findall(
        r"\b(\d+)\s+"
        r"(passed|failed|errors?|skipped|"
        r"xfailed|xpassed)\b",
        summary_line,
        flags=re.IGNORECASE,
    ):

        column = TEST_COUNT_COLUMNS[label.lower()]

        result[column] += int(count)

    total = sum(result.values())

    result["Total"] = total

    result["Duration (s)"] = duration

    result["Success Rate (%)"] = (
        result["Passed"] / total * 100
        if total
        else None
    )

    if result["Failed"] > 0 or result["Errors"] > 0:

        result["Status"] = "FAILED"

    elif result["Passed"] > 0:

        result["Status"] = "PASSED"

    else:

        result["Status"] = "UNKNOWN"

    return result


def load_test_results():
    """Load stage-specific and full-project test reports."""

    records = []

    for stage in STAGES:

        path = (
            TEST_REPORTS_ROOT
            / f"{stage.lower()}_unit_testing_report.txt"
        )

        if path.is_file():

            result = parse_pytest_summary(
                read_text_file(path)
            )

        else:

            result = parse_pytest_summary("")

        result["Stage"] = stage

        result["Report"] = path.name

        records.append(result)

    stage_results = pd.DataFrame(records)

    full_path = (
        TEST_REPORTS_ROOT
        / "full_project_testing_report.txt"
    )

    if full_path.is_file():

        full_result = parse_pytest_summary(
            read_text_file(full_path)
        )

    else:

        full_result = None

    return stage_results, full_result


# ============================================================
# LOG AND REPORT DISCOVERY
# ============================================================

def discover_pipeline_logs() -> dict:
    """Find available pipeline log files."""

    logs = {}

    main_path = (
        RESULTS_ROOT
        / "logs/main/main_pipeline.log"
    )

    if main_path.is_file():

        logs["Main Pipeline"] = main_path

    for stage in STAGES:

        name = stage.lower()

        path = (
            RESULTS_ROOT
            / "logs"
            / name
            / f"{name}_pipeline.log"
        )

        if path.is_file():

            logs[stage] = path

    return logs


def discover_test_reports() -> dict:
    """Find generated pytest report files."""

    reports = {}

    full_report = (
        TEST_REPORTS_ROOT
        / "full_project_testing_report.txt"
    )

    if full_report.is_file():

        reports["Full Project"] = full_report

    for stage in STAGES:

        path = (
            TEST_REPORTS_ROOT
            / f"{stage.lower()}_unit_testing_report.txt"
        )

        if path.is_file():

            reports[stage] = path

    return reports


# ============================================================
# CHART UTILITIES
# ============================================================

def style_chart(
    fig,
    height=380,
):
    """Apply the existing GenomeLab visual palette."""

    fig.update_layout(
        height=height,

        paper_bgcolor="rgba(0,0,0,0)",

        plot_bgcolor="rgba(0,0,0,0)",

        font=dict(
            family="Poppins, sans-serif",
            color="#51465A",
            size=12,
        ),

        title=dict(
            x=0.02,
            xanchor="left",

            font=dict(
                size=16,
                color="#463E50",
            ),
        ),

        margin=dict(
            l=35,
            r=35,
            t=65,
            b=55,
        ),

        xaxis=dict(
            gridcolor="#E3DDE5",
            zeroline=False,
        ),

        yaxis=dict(
            showgrid=False,
        ),
    )

    return fig


def create_stage_bar(
    data: pd.DataFrame,
    column: str,
    title: str,
    axis_label: str,
    decimals=2,
):
    """Create a pipeline-colored horizontal bar chart."""

    plot_data = data.dropna(
        subset=[column]
    )

    fig = px.bar(
        plot_data,

        x=column,

        y="Stage",

        color="Stage",

        color_discrete_map=STAGE_COLORS,

        category_orders={
            "Stage": STAGES,
        },

        orientation="h",

        title=title,

        labels={
            column: axis_label,
            "Stage": "",
        },
    )

    fig.update_traces(
        texttemplate=f"%{{x:,.{decimals}f}}",

        textposition="outside",

        cliponaxis=False,
    )

    fig.update_layout(
        showlegend=False,

        bargap=0.40,
    )

    fig.update_yaxes(
        autorange="reversed"
    )

    return style_chart(fig)


def create_step_duration_chart(
    steps: pd.DataFrame,
    stage: str,
):
    """Display the recorded execution time of each step."""

    data = steps.dropna(
        subset=["Duration (s)"]
    ).copy()

    data["Step Label"] = data.apply(
        lambda row: (
            f'{int(row["Step"]):02d}. {row["Name"]}'
        ),
        axis=1,
    )

    fig = px.bar(
        data,

        x="Duration (s)",

        y="Step Label",

        orientation="h",

        color="Status",

        color_discrete_map=STATUS_COLORS,

        title=f"{stage} - Step Execution Times",
    )

    fig.update_traces(
        texttemplate="%{x:.4f} s",

        textposition="outside",

        cliponaxis=False,
    )

    fig.update_yaxes(
        autorange="reversed",

        title=None,
    )

    fig.update_layout(
        showlegend=False
    )

    return style_chart(
        fig,

        height=max(
            380,
            35 * len(data) + 110,
        ),
    )


def show_chart(fig, key: str):
    """Render an interactive chart."""

    st.plotly_chart(
        fig,

        width="stretch",

        key=key,

        config={
            "displaylogo": False,
        },
    )


# ============================================================
# MAIN HEADER
# ============================================================

def render_header():
    """Render the pipeline management page header."""

    st.html(
        """
        <div class="page-header">

            <h1>Pipeline &amp; Tests</h1>

            <p>
                Explore analysis workflows, recorded
                execution performance, software validation
                and pipeline reports.
            </p>

        </div>
        """
    )


# ============================================================
# GLOBAL METRICS
# ============================================================

def render_summary_metrics(
    main: dict,
    full_tests,
):
    """Display recorded pipeline and test summaries."""

    columns = st.columns(4)

    columns[0].metric(
        "Pipeline Status",

        normalize_status(
            main.get("status")
        ),
    )

    columns[1].metric(
        "Completed Stages",

        (
            f'{main.get("passed_stages", 0)}'
            f'/{main.get("total_stages", 0)}'
        ),
    )

    columns[2].metric(
        "Execution Time",

        format_duration(
            main.get("total_duration_seconds")
        ),
    )

    passed = (
        full_tests.get("Passed")
        if full_tests
        else None
    )

    columns[3].metric(
        "Passed Tests",

        passed if passed is not None else "N/A",
    )


# ============================================================
# TAB 1 - PIPELINE OVERVIEW
# ============================================================

def render_overview_tab(
    main: dict,
    stage_table: pd.DataFrame,
):
    """Render the recorded main pipeline workflow."""

    st.subheader(
        "Pipeline Overview"
    )

    for stage in STAGES:

        metadata = PIPELINE_METADATA[stage]

        rows = stage_table[
            stage_table["Stage"] == stage
        ]

        if rows.empty:

            status = "UNKNOWN"

            duration = None

        else:

            status = rows.iloc[0]["Status"]

            duration = rows.iloc[0]["Duration (s)"]

        with st.container(border=True):

            left, middle, right = st.columns(
                [4, 1, 1]
            )

            with left:

                st.markdown(f"**{stage}**")

                st.caption(
                    metadata["description"]
                )

                st.caption(
                    metadata["module"]
                )

            with middle:

                st.metric(
                    "Status",
                    status,
                )

            with right:

                st.metric(
                    "Duration",
                    format_duration(duration),
                )

        if stage != STAGES[-1]:

            st.markdown(
                """
                <div style="
                    text-align:center;
                    color:#AE9ACB;
                    font-size:23px;
                ">
                    &#8595;
                </div>
                """,

                unsafe_allow_html=True,
            )

    st.caption(
        f'Run started: {main.get("started_at", "N/A")}'
    )

    st.caption(
        f'Run completed: {main.get("completed_at", "N/A")}'
    )

    st.download_button(
        "Download Main Pipeline Summary",

        data=json.dumps(
            main,
            indent=2,
            ensure_ascii=False,
        ).encode("utf-8"),

        file_name="main_pipeline_summary.json",

        mime="application/json",

        icon=":material/download:",

        key="pipeline_main_summary_download",
    )


# ============================================================
# TAB 2 - PIPELINE DETAILS
# ============================================================

def render_details_tab():
    """Render algorithm and step-level pipeline details."""

    st.subheader(
        "Pipeline Details"
    )

    stage = st.selectbox(
        "Select Analysis Stage",

        options=STAGES,

        key="pipeline_detail_stage",
    )

    metadata = PIPELINE_METADATA[stage]

    st.markdown(
        f'**{metadata["description"]}**'
    )

    st.subheader(
        "Methods and Algorithms"
    )

    st.write(metadata["methods"])

    left, right = st.columns(2)

    with left:

        with st.container(border=True):

            st.markdown(
                "**Input Files and Directories**"
            )

            for path in metadata["inputs"]:

                st.code(
                    path,
                    language=None,
                )

    with right:

        with st.container(border=True):

            st.markdown(
                "**Generated Output Directories**"
            )

            for path in metadata["outputs"]:

                st.code(
                    path,
                    language=None,
                )

    steps = load_pipeline_steps(stage)

    if not steps.empty:

        st.subheader(
            "Recorded Pipeline Steps"
        )

        st.dataframe(
            steps,

            hide_index=True,

            width="stretch",

            column_config={
                "Duration (s)": (
                    st.column_config.NumberColumn(
                        format="%.4f"
                    )
                ),
            },
        )

        if steps["Duration (s)"].notna().any():

            show_chart(
                create_step_duration_chart(
                    steps,
                    stage,
                ),

                "pipeline_step_durations",
            )

        st.download_button(
            "Download Step Statistics",

            data=steps.to_csv(
                index=False
            ).encode("utf-8-sig"),

            file_name=(
                f"{stage.lower()}_pipeline_steps.csv"
            ),

            mime="text/csv",

            key="pipeline_steps_download",
        )

    else:

        st.info(
            "Structured step timings are unavailable "
            "for this stage. View the original pipeline "
            "log in the Pipeline Logs tab."
        )


# ============================================================
# TAB 3 - EXECUTION PERFORMANCE
# ============================================================

def render_performance_tab(
    main: dict,
    data: pd.DataFrame,
):
    """Display recorded main orchestrator execution times."""

    st.subheader(
        "Execution Performance"
    )

    left, right = st.columns(2)

    left.metric(
        "Total Pipeline Duration",

        format_duration(
            main.get("total_duration_seconds")
        ),
    )

    right.metric(
        "Failed Stages",

        main.get("failed_stages", 0),
    )

    show_chart(
        create_stage_bar(
            data,

            "Duration (s)",

            "Execution Time by Analysis Stage",

            "Execution Time (seconds)",
        ),

        "pipeline_execution_chart",
    )

    display = data[
        [
            "Stage",
            "Status",
            "Duration (s)",
            "Exit Code",
            "Started At",
            "Completed At",
        ]
    ].copy()

    st.dataframe(
        display,

        width="stretch",

        hide_index=True,
    )

    st.info(
        "These durations come from the main pipeline "
        "orchestrator. They include process initialization "
        "and execution overhead. Internal step times "
        "may therefore be slightly shorter."
    )


# ============================================================
# TAB 4 - UNIT TESTS
# ============================================================

def render_unit_tests_tab(
    test_results: pd.DataFrame,
    full_tests,
):
    """Display recorded software validation results."""

    st.subheader(
        "Unit Test Results"
    )

    if full_tests is not None:

        columns = st.columns(4)

        columns[0].metric(
            "Passed Tests",
            full_tests.get("Passed"),
        )

        columns[1].metric(
            "Failed Tests",
            full_tests.get("Failed"),
        )

        columns[2].metric(
            "Test Errors",
            full_tests.get("Errors"),
        )

        rate = full_tests.get("Success Rate (%)")

        columns[3].metric(
            "Success Rate",

            (
                f"{rate:.2f}%"
                if rate is not None
                else "N/A"
            ),
        )

        st.caption(
            "Full project test duration: "

            + format_duration(
                full_tests.get("Duration (s)")
            )
        )

    left, right = st.columns(2)

    with left:

        show_chart(
            create_stage_bar(
                test_results,

                "Passed",

                "Passed Tests by Analysis Stage",

                "Passed Tests",

                decimals=0,
            ),

            "pipeline_passed_tests_chart",
        )

    with right:

        show_chart(
            create_stage_bar(
                test_results,

                "Duration (s)",

                "Individual Test Suite Durations",

                "Duration (seconds)",
            ),

            "pipeline_test_duration_chart",
        )

    display = test_results[
        [
            "Stage",
            "Passed",
            "Failed",
            "Errors",
            "Skipped",
            "XFailed",
            "XPassed",
            "Total",
            "Success Rate (%)",
            "Duration (s)",
            "Status",
        ]
    ]

    st.dataframe(
        display,

        width="stretch",

        hide_index=True,
    )

    st.caption(
        "Full-project and individual test-suite results "
        "are separate recorded test runs. Their test "
        "counts and durations are not added together."
    )

    st.download_button(
        "Download Test Statistics",

        data=display.to_csv(
            index=False
        ).encode("utf-8-sig"),

        file_name="genomelab_test_statistics.csv",

        mime="text/csv",

        key="pipeline_test_statistics_download",
    )


# ============================================================
# TAB 5 - PIPELINE LOGS
# ============================================================

def render_logs_tab():
    """Render recorded pipeline logs."""

    st.subheader(
        "Pipeline Logs"
    )

    logs = discover_pipeline_logs()

    if not logs:

        st.info(
            "No pipeline logs are available."
        )

        return

    stage = st.selectbox(
        "Select Pipeline Log",

        options=list(logs),

        key="pipeline_log_stage",
    )

    path = logs[stage]

    content = read_text_file(path)

    lines = content.splitlines()

    left, right = st.columns(2)

    with left:

        search = st.text_input(
            "Search Log",

            key="pipeline_log_search",

            placeholder="Search messages...",
        )

    with right:

        limit = st.selectbox(
            "Displayed Lines",

            options=[
                50,
                100,
                250,
                500,
                "All",
            ],

            index=1,

            key="pipeline_log_limit",
        )

    if search.strip():

        keyword = search.strip().lower()

        lines = [
            line

            for line in lines

            if keyword in line.lower()
        ]

    matching_count = len(lines)

    if limit != "All":

        lines = lines[-int(limit):]

    st.caption(
        f"{len(lines):,} displayed lines "
        f"from {matching_count:,} matching lines"
    )

    if lines:

        st.code(
            "\n".join(lines),

            language="text",

            wrap_lines=True,

            height=500,
        )

    else:

        st.info(
            "No log messages match the search."
        )

    st.download_button(
        "Download Complete Log",

        data=path.read_bytes(),

        file_name=path.name,

        mime="text/plain",

        icon=":material/download:",

        key="pipeline_log_download",
    )


# ============================================================
# TAB 6 - TEST REPORTS
# ============================================================

def render_reports_tab():
    """Render generated pytest reports."""

    st.subheader(
        "Test Reports"
    )

    reports = discover_test_reports()

    if not reports:

        st.info(
            "No generated test reports are available."
        )

        return

    selected = st.selectbox(
        "Select Test Report",

        options=list(reports),

        key="pipeline_test_report",
    )

    path = reports[selected]

    content = read_text_file(path)

    result = parse_pytest_summary(content)

    columns = st.columns(3)

    columns[0].metric(
        "Passed",

        (
            result["Passed"]

            if result["Passed"] is not None

            else "N/A"
        ),
    )

    columns[1].metric(
        "Status",

        result["Status"],
    )

    columns[2].metric(
        "Duration",

        format_duration(
            result["Duration (s)"]
        ),
    )

    st.caption(
        path.relative_to(
            PROJECT_ROOT
        ).as_posix()
    )

    st.download_button(
        "Download Test Report",

        data=path.read_bytes(),

        file_name=path.name,

        mime="text/plain",

        type="primary",

        icon=":material/download:",

        key="pipeline_test_report_download",
    )

    st.code(
        content,

        language="text",

        wrap_lines=True,

        height=500,
    )


# ============================================================
# MAIN PAGE RENDERER
# ============================================================

def render_pipeline():
    """Render the complete pipeline and tests dashboard."""

    render_header()

    try:

        main = load_main_summary()

        stage_table = prepare_main_stage_table(
            main
        )

        test_results, full_tests = (
            load_test_results()
        )

    except (
        OSError,
        ValueError,
        KeyError,
    ) as error:

        st.error(
            f"Unable to load pipeline results: {error}"
        )

        return

    if stage_table.empty:

        st.warning(
            "No recorded pipeline stages are available."
        )

        return

    render_summary_metrics(
        main,

        full_tests,
    )

    st.caption(
        "Recorded results from the most recently "
        "saved pipeline and test reports."
    )

    st.divider()

    tabs = st.tabs(
        [
            "Pipeline Overview",

            "Pipeline Details",

            "Execution Performance",

            "Unit Tests",

            "Pipeline Logs",

            "Test Reports",
        ]
    )

    with tabs[0]:

        render_overview_tab(
            main,
            stage_table,
        )

    with tabs[1]:

        render_details_tab()

    with tabs[2]:

        render_performance_tab(
            main,
            stage_table,
        )

    with tabs[3]:

        render_unit_tests_tab(
            test_results,
            full_tests,
        )

    with tabs[4]:

        render_logs_tab()

    with tabs[5]:

        render_reports_tab()