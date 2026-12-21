"""
Main SARS-CoV-2 genomic analysis pipeline.

Coordinates all four independent analysis pipelines:

1. Genomic Data Preprocessing
2. Sequence Alignment
3. Mutation Analysis
4. Phylogenetic Analysis
"""

import argparse
import json
import os
import subprocess
import sys

from datetime import datetime
from time import perf_counter

from src.config import (
    BASE_DIR,
    LOGS_DIR,
    REPORTS_DIR,
)


# ============================================================
# MAIN PIPELINE CONFIGURATION
# ============================================================


MAIN_LOG_DIR = LOGS_DIR / "main"

MAIN_REPORT_DIR = REPORTS_DIR / "main"

MAIN_PIPELINE_LOG = (
    MAIN_LOG_DIR / "main_pipeline.log"
)

MAIN_PIPELINE_SUMMARY = (
    MAIN_REPORT_DIR / "main_pipeline_summary.json"
)

REPORT_WIDTH = 100


PIPELINE_STAGES = (
    {
        "name": "Genomic Data Preprocessing",
        "module": "src.preprocessing.pipeline",
        "supports_verbose": False,
    },
    {
        "name": "Sequence Alignment",
        "module": "src.alignment.pipeline",
        "supports_verbose": True,
    },
    {
        "name": "Mutation Analysis",
        "module": "src.mutation.pipeline",
        "supports_verbose": True,
    },
    {
        "name": "Phylogenetic Analysis",
        "module": "src.phylogenetic.pipeline",
        "supports_verbose": True,
    },
)


# ============================================================
# LOGGING UTILITIES
# ============================================================


def initialize_main_directories():
    """Create directories for main pipeline outputs."""

    MAIN_LOG_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    MAIN_REPORT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )


def write_log(message, log_file):
    """Write a message to the console and main log file."""

    print(
        message,
        flush=True,
    )

    log_file.write(
        message + "\n"
    )

    log_file.flush()


# ============================================================
# PIPELINE STAGE EXECUTION
# ============================================================


def execute_stage(
    stage_number,
    stage,
    log_file,
    verbose=False,
):
    """Execute an independent analysis pipeline."""

    stage_name = stage["name"]

    module_name = stage["module"]

    command = [
        sys.executable,
        "-u",
        "-m",
        module_name,
    ]

    if verbose and stage["supports_verbose"]:

        command.append("--verbose")

    write_log(
        "\n" + "=" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        f"[{stage_number:02d}/{len(PIPELINE_STAGES):02d}] "
        f"{stage_name.upper()}",
        log_file,
    )

    write_log(
        "=" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        f"Module: {module_name}",
        log_file,
    )

    started_at = datetime.now().astimezone()

    start_time = perf_counter()

    environment = os.environ.copy()

    environment["PYTHONIOENCODING"] = "utf-8"

    environment["PYTHONUNBUFFERED"] = "1"

    error_message = None

    exit_code = 1

    process = None

    try:

        process = subprocess.Popen(
            command,
            cwd=BASE_DIR,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
        )

        for line in process.stdout:

            print(
                line,
                end="",
                flush=True,
            )

            log_file.write(line)

            log_file.flush()

        exit_code = process.wait()

        if exit_code != 0:

            error_message = (
                f"Child pipeline returned exit code {exit_code}."
            )

    except KeyboardInterrupt:

        if process is not None:

            if process.poll() is None:

                process.terminate()

                try:
                    process.wait(timeout=5)

                except subprocess.TimeoutExpired:

                    process.kill()
                    process.wait()

        exit_code = 130

        error_message = (
            "Pipeline interrupted by user."
        )

    except Exception as error:

        if process is not None:

            if process.poll() is None:

                process.terminate()

                try:
                    process.wait(timeout=5)

                except subprocess.TimeoutExpired:

                    process.kill()
                    process.wait()

        exit_code = 1

        error_message = str(error)

    finally:

        if process is not None:

            if process.stdout is not None:

                process.stdout.close()

    duration = (
        perf_counter() - start_time
    )

    if exit_code == 0:

        status = "PASSED"

    elif exit_code == 130:

        status = "INTERRUPTED"

    else:

        status = "FAILED"

    completed_at = datetime.now().astimezone()

    record = {
        "stage_number": stage_number,
        "stage_name": stage_name,
        "module": module_name,
        "command": command,
        "status": status,
        "exit_code": exit_code,
        "started_at": started_at.isoformat(),
        "completed_at": completed_at.isoformat(),
        "duration_seconds": round(duration, 4),
        "error": error_message,
    }

    write_log(
        "\n" + "-" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        f"Stage status: {status}",
        log_file,
    )

    write_log(
        f"Stage duration: {duration:.2f} seconds",
        log_file,
    )

    if error_message:

        write_log(
            f"Error: {error_message}",
            log_file,
        )

    return record


def register_unexecuted_stages(records):
    """Register stages skipped after failure or interruption."""

    executed_numbers = {
        record["stage_number"]
        for record in records
    }

    for number, stage in enumerate(
        PIPELINE_STAGES,
        start=1,
    ):

        if number not in executed_numbers:

            records.append({
                "stage_number": number,
                "stage_name": stage["name"],
                "module": stage["module"],
                "status": "NOT_RUN",
                "exit_code": None,
                "duration_seconds": 0.0,
            })


# ============================================================
# PIPELINE SUMMARY
# ============================================================


def build_pipeline_summary(
    records,
    started_at,
    elapsed_time,
):
    """Create the main pipeline execution summary."""

    passed = sum(
        record["status"] == "PASSED"
        for record in records
    )

    failed = sum(
        record["status"] == "FAILED"
        for record in records
    )

    interrupted = sum(
        record["status"] == "INTERRUPTED"
        for record in records
    )

    not_run = sum(
        record["status"] == "NOT_RUN"
        for record in records
    )

    if interrupted:

        status = "INTERRUPTED"

    elif passed == len(PIPELINE_STAGES):

        status = "SUCCESS"

    else:

        status = "FAILED"

    return {
        "project": "SARS-CoV-2 Genomic Analysis",
        "pipeline": "main_pipeline",
        "status": status,
        "started_at": started_at.isoformat(),
        "completed_at":
            datetime.now().astimezone().isoformat(),

        "total_duration_seconds": round(
            elapsed_time, 4
        ),

        "total_stages": len(PIPELINE_STAGES),
        "passed_stages": passed,
        "failed_stages": failed,
        "interrupted_stages": interrupted,
        "not_run_stages": not_run,
        "stages": records,

        "log_file": MAIN_PIPELINE_LOG.relative_to(
            BASE_DIR
        ).as_posix(),
    }


def save_pipeline_summary(summary):
    """Save the main pipeline summary as JSON."""

    with MAIN_PIPELINE_SUMMARY.open(
        "w",
        encoding="utf-8",
    ) as file:

        json.dump(
            summary,
            file,
            indent=4,
            ensure_ascii=False,
        )


def print_pipeline_summary(
    summary,
    log_file,
):
    """Print the general execution summary."""

    write_log(
        "\n" + "=" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        "MAIN GENOMIC ANALYSIS PIPELINE SUMMARY".center(
            REPORT_WIDTH
        ),
        log_file,
    )

    write_log(
        "=" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        "\nEXECUTION SUMMARY",
        log_file,
    )

    write_log(
        "-" * REPORT_WIDTH,
        log_file,
    )

    metrics = {
        "Pipeline status":
            summary["status"],

        "Total stages":
            summary["total_stages"],

        "Passed stages":
            summary["passed_stages"],

        "Failed stages":
            summary["failed_stages"],

        "Interrupted stages":
            summary["interrupted_stages"],

        "Not executed stages":
            summary["not_run_stages"],

        "Total duration":
            f"{summary['total_duration_seconds']:.2f} seconds",
    }

    for label, value in metrics.items():

        write_log(
            f"{label:25s}: {value}",
            log_file,
        )

    write_log(
        "\nSTAGE EXECUTION DETAILS",
        log_file,
    )

    write_log(
        "-" * REPORT_WIDTH,
        log_file,
    )

    for record in summary["stages"]:

        write_log(
            f"[{record['stage_number']:02d}] "
            f"{record['stage_name']:30s} | "
            f"{record['status']:12s} | "
            f"{record['duration_seconds']:10.2f} s",
            log_file,
        )

    write_log(
        "\nOUTPUT FILES",
        log_file,
    )

    write_log(
        "-" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        f"Main log: {MAIN_PIPELINE_LOG}",
        log_file,
    )

    write_log(
        f"Main summary: {MAIN_PIPELINE_SUMMARY}",
        log_file,
    )

    write_log(
        "=" * REPORT_WIDTH,
        log_file,
    )

    write_log(
        f"Complete genomic analysis pipeline: {summary['status']}",
        log_file,
    )


# ============================================================
# MAIN PIPELINE WORKFLOW
# ============================================================


def run_main_pipeline(verbose=False):
    """Execute the entire genomic analysis workflow."""

    initialize_main_directories()

    started_at = datetime.now().astimezone()

    start_time = perf_counter()

    records = []

    with MAIN_PIPELINE_LOG.open(
        "w",
        encoding="utf-8",
    ) as log_file:

        write_log(
            "=" * REPORT_WIDTH,
            log_file,
        )

        write_log(
            "SARS-CoV-2 GENOMIC ANALYSIS MAIN PIPELINE".center(
                REPORT_WIDTH
            ),
            log_file,
        )

        write_log(
            "=" * REPORT_WIDTH,
            log_file,
        )

        write_log(
            f"Started at: {started_at.isoformat()}",
            log_file,
        )

        for stage_number, stage in enumerate(
            PIPELINE_STAGES,
            start=1,
        ):

            record = execute_stage(
                stage_number,
                stage,
                log_file,
                verbose=verbose,
            )

            records.append(record)

            if record["status"] != "PASSED":

                write_log(
                    "\nMain pipeline stopped. "
                    "Remaining stages will not be executed.",
                    log_file,
                )

                break

        register_unexecuted_stages(
            records
        )

        elapsed_time = (
            perf_counter() - start_time
        )

        summary = build_pipeline_summary(
            records,
            started_at,
            elapsed_time,
        )

        save_pipeline_summary(
            summary
        )

        print_pipeline_summary(
            summary,
            log_file,
        )

    return summary


# ============================================================
# COMMAND-LINE INTERFACE
# ============================================================


def main():
    """Run the main genomic analysis pipeline."""

    parser = argparse.ArgumentParser(
        description=(
            "Run all SARS-CoV-2 genomic analysis "
            "pipelines sequentially."
        )
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help=(
            "Enable detailed output in pipelines "
            "that support verbose execution."
        ),
    )

    args = parser.parse_args()

    summary = run_main_pipeline(
        verbose=args.verbose
    )

    if summary["status"] == "SUCCESS":

        return 0

    if summary["status"] == "INTERRUPTED":

        return 130

    return 1


if __name__ == "__main__":

    raise SystemExit(main())