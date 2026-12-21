"""
Phylogenetic analysis pipeline.

Coordinates the complete phylogenetic analysis workflow,
including input validation, conservation analysis,
genetic distances, tree construction, bootstrap analysis,
statistics, export, visualization and reporting.
"""

import argparse
import json
import logging
import sys

from datetime import datetime
from time import perf_counter

from src.config import (
    PHYLOGENETIC_PIPELINE_LOG,
    PHYLOGENETIC_PIPELINE_SUMMARY,
    PHYLOGENETIC_PIPELINE_WIDTH,
    PHYLOGENETIC_JSON_ENCODING,
    PHYLOGENETIC_JSON_INDENT,
    initialize_phylogenetic_directories,
)

from src.phylogenetic.loader import (
    load_phylogenetic_data,
)

from src.phylogenetic.validator import (
    validate_phylogenetic_input,
)

from src.phylogenetic.conserved_regions import (
    analyze_conserved_regions,
)

from src.phylogenetic.distance_matrix import (
    analyze_genetic_distances,
)

from src.phylogenetic.upgma import (
    analyze_upgma,
)

from src.phylogenetic.neighbor_joining import (
    analyze_neighbor_joining,
)

from src.phylogenetic.bootstrap import (
    analyze_bootstrap,
    print_bootstrap_progress,
)

from src.phylogenetic.tree_comparator import (
    analyze_tree_comparison,
)

from src.phylogenetic.statistics import (
    analyze_phylogenetic_statistics,
)

from src.phylogenetic.exporter import (
    export_phylogenetic_results,
    make_json_serializable,
)

from src.phylogenetic.visualizer import (
    generate_phylogenetic_figures,
)

from src.phylogenetic.reporter import (
    generate_phylogenetic_reports,
)


WIDTH = PHYLOGENETIC_PIPELINE_WIDTH

PIPELINE_STEPS = (
    "Input Loading",
    "Input Validation",
    "Conserved Region Analysis",
    "Genetic Distance Analysis",
    "UPGMA Tree Construction",
    "Neighbor-Joining Tree Construction",
    "Bootstrap Analysis",
    "Tree Comparison",
    "Statistical Analysis",
    "Result Export",
    "Visualization",
    "Report Generation",
)


# ============================================================
# LOGGING CONFIGURATION
# ============================================================


def configure_logging(verbose=False):
    """Configure console and file logging."""

    PHYLOGENETIC_PIPELINE_LOG.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    logger = logging.getLogger(
        "phylogenetic_pipeline"
    )

    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    for handler in logger.handlers[:]:

        handler.close()
        logger.removeHandler(handler)

    file_handler = logging.FileHandler(
        PHYLOGENETIC_PIPELINE_LOG,
        mode="w",
        encoding="utf-8",
    )

    file_handler.setLevel(
        logging.DEBUG
    )

    file_handler.setFormatter(
        logging.Formatter(
            "%(asctime)s | %(levelname)s | %(message)s"
        )
    )

    console_handler = logging.StreamHandler(
        sys.stdout
    )

    console_handler.setLevel(
        logging.DEBUG if verbose else logging.INFO
    )

    console_handler.setFormatter(
        logging.Formatter("%(message)s")
    )

    logger.addHandler(file_handler)

    logger.addHandler(console_handler)

    return logger


# ============================================================
# PIPELINE STEP MANAGEMENT
# ============================================================


def execute_step(
    step_number,
    step_name,
    function,
    step_records,
    logger,
    *args,
    **kwargs,
):
    """Execute and monitor an individual pipeline step."""

    logger.info(
        "[%02d/%02d] %s...",
        step_number,
        len(PIPELINE_STEPS),
        step_name,
    )

    started_at = datetime.now().astimezone()

    start_time = perf_counter()

    record = {
        "step_number": step_number,
        "step_name": step_name,
        "started_at": started_at.isoformat(),
        "status": "RUNNING",
    }

    step_records.append(record)

    try:

        result = function(
            *args,
            **kwargs,
        )

        elapsed_time = (
            perf_counter() - start_time
        )

        record.update({
            "status": "PASSED",
            "duration_seconds": round(
                elapsed_time, 4
            ),
            "completed_at":
                datetime.now().astimezone().isoformat(),
        })

        logger.info(
            "    Status: PASSED | Duration: %.2f seconds",
            elapsed_time,
        )

        return result

    except Exception as error:

        elapsed_time = (
            perf_counter() - start_time
        )

        record.update({
            "status": "FAILED",
            "duration_seconds": round(
                elapsed_time, 4
            ),
            "completed_at":
                datetime.now().astimezone().isoformat(),
            "error_type": type(error).__name__,
            "error_message": str(error),
        })

        logger.error(
            "    Status: FAILED | Duration: %.2f seconds",
            elapsed_time,
        )

        logger.exception(
            "Pipeline step failed: %s",
            step_name,
        )

        raise


def validate_pipeline_input(data):
    """Stop the pipeline if phylogenetic validation fails."""

    is_valid, errors = (
        validate_phylogenetic_input(data)
    )

    if not is_valid:

        raise ValueError(
            f"Phylogenetic input validation failed: {errors}"
        )

    return {
        "validation_passed": True,
        "errors": errors,
    }


def append_unexecuted_steps(step_records):
    """Register stages that were not executed after an error."""

    completed_step_numbers = {
        record["step_number"]
        for record in step_records
    }

    for step_number, step_name in enumerate(
        PIPELINE_STEPS,
        start=1,
    ):

        if step_number not in completed_step_numbers:

            step_records.append({
                "step_number": step_number,
                "step_name": step_name,
                "status": "NOT_RUN",
                "duration_seconds": 0.0,
            })


# ============================================================
# PIPELINE SUMMARY
# ============================================================


def build_pipeline_summary(
    step_records,
    started_at,
    elapsed_time,
    analysis_summary,
    output_summary,
    error=None,
):
    """Build a summary of pipeline execution."""

    passed_steps = sum(
        record["status"] == "PASSED"
        for record in step_records
    )

    failed_steps = sum(
        record["status"] == "FAILED"
        for record in step_records
    )

    skipped_steps = sum(
        record["status"] == "NOT_RUN"
        for record in step_records
    )

    status = (
        "SUCCESS"
        if error is None
        and passed_steps == len(PIPELINE_STEPS)
        else "FAILED"
    )

    return {
        "pipeline": "phylogenetic_analysis",
        "status": status,
        "started_at": started_at.isoformat(),
        "completed_at":
            datetime.now().astimezone().isoformat(),

        "total_duration_seconds": round(
            elapsed_time, 4
        ),

        "total_steps": len(PIPELINE_STEPS),
        "passed_steps": passed_steps,
        "failed_steps": failed_steps,
        "not_run_steps": skipped_steps,

        "analysis_summary": analysis_summary,
        "output_summary": output_summary,

        "steps": step_records,

        "error": (
            None if error is None else {
                "type": type(error).__name__,
                "message": str(error),
            }
        ),
    }


def save_pipeline_summary(summary):
    """Save the execution summary as JSON."""

    PHYLOGENETIC_PIPELINE_SUMMARY.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with PHYLOGENETIC_PIPELINE_SUMMARY.open(
        "w",
        encoding=PHYLOGENETIC_JSON_ENCODING,
    ) as file:

        json.dump(
            make_json_serializable(summary),
            file,
            indent=PHYLOGENETIC_JSON_INDENT,
            ensure_ascii=False,
            allow_nan=False,
        )


def print_pipeline_summary(summary, logger):
    """Display the complete pipeline execution summary."""

    logger.info("\n" + "=" * WIDTH)

    logger.info(
        "PHYLOGENETIC PIPELINE SUMMARY".center(WIDTH)
    )

    logger.info("=" * WIDTH)

    logger.info("\nEXECUTION SUMMARY")
    logger.info("-" * WIDTH)

    logger.info(
        "Pipeline status        : %s",
        summary["status"],
    )

    logger.info(
        "Total steps            : %d",
        summary["total_steps"],
    )

    logger.info(
        "Passed steps           : %d",
        summary["passed_steps"],
    )

    logger.info(
        "Failed steps           : %d",
        summary["failed_steps"],
    )

    logger.info(
        "Not executed steps     : %d",
        summary["not_run_steps"],
    )

    logger.info(
        "Total duration         : %.2f seconds",
        summary["total_duration_seconds"],
    )

    logger.info("\nSTEP EXECUTION DETAILS")
    logger.info("-" * WIDTH)

    for record in summary["steps"]:

        logger.info(
            "[%02d] %-36s | %-10s | %10.2f s",
            record["step_number"],
            record["step_name"],
            record["status"],
            record["duration_seconds"],
        )

    if summary["analysis_summary"]:

        logger.info("\nANALYSIS SUMMARY")
        logger.info("-" * WIDTH)

        analysis = summary[
            "analysis_summary"
        ]

        for key, label in [
            ("sequence_count", "Total sequences"),
            ("query_count", "Query sequences"),
            ("alignment_length", "Alignment length"),
            ("unique_pair_count", "Unique genome pairs"),
            ("conserved_site_count", "Conserved sites"),
            ("conserved_region_count", "Conserved regions"),
            ("tree_count", "Constructed final trees"),
            ("bootstrap_replicates", "Bootstrap replicates"),
            ("tree_comparison_count", "Tree comparisons"),
        ]:

            logger.info(
                "%-23s: %s",
                label,
                analysis.get(key, "N/A"),
            )

    if summary["output_summary"]:

        logger.info("\nOUTPUT SUMMARY")
        logger.info("-" * WIDTH)

        for key, value in (
            summary["output_summary"].items()
        ):

            logger.info(
                "%-30s: %s",
                key.replace("_", " ").title(),
                value,
            )

    logger.info("\nPIPELINE FILES")
    logger.info("-" * WIDTH)

    logger.info(
        "Log file: %s",
        PHYLOGENETIC_PIPELINE_LOG,
    )

    logger.info(
        "Summary file: %s",
        PHYLOGENETIC_PIPELINE_SUMMARY,
    )

    if summary["error"]:

        logger.error(
            "\nError: %s",
            summary["error"]["message"],
        )

    logger.info("=" * WIDTH)

    logger.info(
        "Phylogenetic analysis pipeline: %s",
        summary["status"],
    )


# ============================================================
# MAIN PHYLOGENETIC PIPELINE
# ============================================================


def run_phylogenetic_pipeline(verbose=False):
    """Execute the entire phylogenetic analysis workflow."""

    initialize_phylogenetic_directories()

    logger = configure_logging(verbose)

    started_at = datetime.now().astimezone()

    pipeline_start = perf_counter()

    step_records = []

    analysis_summary = {}

    output_summary = {}

    error = None

    logger.info("=" * WIDTH)

    logger.info(
        "SARS-CoV-2 PHYLOGENETIC ANALYSIS PIPELINE".center(
            WIDTH
        )
    )

    logger.info("=" * WIDTH)

    logger.info(
        "Pipeline started: %s\n",
        started_at.strftime(
            "%Y-%m-%d %H:%M:%S"
        ),
    )

    try:

        # ----------------------------------------------------
        # STEP 1 — INPUT LOADING
        # ----------------------------------------------------

        data = execute_step(
            1,
            PIPELINE_STEPS[0],
            load_phylogenetic_data,
            step_records,
            logger,
        )

        # ----------------------------------------------------
        # STEP 2 — INPUT VALIDATION
        # ----------------------------------------------------

        execute_step(
            2,
            PIPELINE_STEPS[1],
            validate_pipeline_input,
            step_records,
            logger,
            data,
        )

        # ----------------------------------------------------
        # STEP 3 — CONSERVED REGION ANALYSIS
        # ----------------------------------------------------

        conservation_results = execute_step(
            3,
            PIPELINE_STEPS[2],
            analyze_conserved_regions,
            step_records,
            logger,
            data,
        )

        # ----------------------------------------------------
        # STEP 4 — GENETIC DISTANCE ANALYSIS
        # ----------------------------------------------------

        distance_results = execute_step(
            4,
            PIPELINE_STEPS[3],
            analyze_genetic_distances,
            step_records,
            logger,
            data,
        )

        # ----------------------------------------------------
        # STEP 5 — UPGMA
        # ----------------------------------------------------

        upgma_results = execute_step(
            5,
            PIPELINE_STEPS[4],
            analyze_upgma,
            step_records,
            logger,
            distance_results,
        )

        # ----------------------------------------------------
        # STEP 6 — NEIGHBOR-JOINING
        # ----------------------------------------------------

        nj_results = execute_step(
            6,
            PIPELINE_STEPS[5],
            analyze_neighbor_joining,
            step_records,
            logger,
            distance_results,
        )

        # ----------------------------------------------------
        # STEP 7 — BOOTSTRAP ANALYSIS
        # ----------------------------------------------------

        bootstrap_results = execute_step(
            7,
            PIPELINE_STEPS[6],
            analyze_bootstrap,
            step_records,
            logger,
            data,
            upgma_results,
            nj_results,
            progress_callback=print_bootstrap_progress,
        )

        # ----------------------------------------------------
        # STEP 8 — TREE COMPARISON
        # ----------------------------------------------------

        comparison_results = execute_step(
            8,
            PIPELINE_STEPS[7],
            analyze_tree_comparison,
            step_records,
            logger,
            data,
            distance_results,
            upgma_results,
            nj_results,
        )

        # ----------------------------------------------------
        # STEP 9 — STATISTICAL ANALYSIS
        # ----------------------------------------------------

        statistics_results = execute_step(
            9,
            PIPELINE_STEPS[8],
            analyze_phylogenetic_statistics,
            step_records,
            logger,
            data,
            conservation_results,
            distance_results,
            upgma_results,
            nj_results,
            bootstrap_results,
            comparison_results,
        )

        analysis_summary = statistics_results[
            "summary"
        ]

        # ----------------------------------------------------
        # STEP 10 — RESULT EXPORT
        # ----------------------------------------------------

        export_results = execute_step(
            10,
            PIPELINE_STEPS[9],
            export_phylogenetic_results,
            step_records,
            logger,
            conservation_results,
            distance_results,
            upgma_results,
            nj_results,
            bootstrap_results,
            comparison_results,
            statistics_results,
        )

        export_summary = export_results[
            "summary"
        ]

        output_summary.update({
            "csv_files":
                export_summary["csv_file_count"],

            "newick_files":
                export_summary["newick_file_count"],

            "analysis_json_files":
                export_summary["json_file_count"],

            "total_exported_files":
                export_summary["exported_file_count"],
        })

        # ----------------------------------------------------
        # STEP 11 — VISUALIZATION
        # ----------------------------------------------------

        visualization_results = execute_step(
            11,
            PIPELINE_STEPS[10],
            generate_phylogenetic_figures,
            step_records,
            logger,
        )

        output_summary.update({
            "total_figures":
                visualization_results["summary"]["total_figures"],

            "figure_manifest_files": 1,
        })

        # ----------------------------------------------------
        # STEP 12 — REPORT GENERATION
        # ----------------------------------------------------

        report_results = execute_step(
            12,
            PIPELINE_STEPS[11],
            generate_phylogenetic_reports,
            step_records,
            logger,
        )

        report_summary = report_results[
            "summary"
        ]

        output_summary.update({
            "text_reports":
                report_summary["text_report_count"],

            "report_manifest_files":
                report_summary["json_manifest_count"],

            "total_report_files":
                report_summary["total_report_files"],
        })

    except Exception as caught_error:

        error = caught_error

        append_unexecuted_steps(
            step_records
        )

    elapsed_time = (
        perf_counter() - pipeline_start
    )

    summary = build_pipeline_summary(
        step_records,
        started_at,
        elapsed_time,
        analysis_summary,
        output_summary,
        error=error,
    )

    try:

        save_pipeline_summary(summary)

        print_pipeline_summary(
            summary,
            logger,
        )

        return summary

    finally:

        for handler in logger.handlers[:]:

            handler.flush()
            handler.close()
            logger.removeHandler(handler)


# ============================================================
# COMMAND-LINE INTERFACE
# ============================================================


def main():
    """Run the phylogenetic pipeline from the command line."""

    parser = argparse.ArgumentParser(
        description=(
            "Run the complete SARS-CoV-2 "
            "phylogenetic analysis pipeline."
        )
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable detailed pipeline logging.",
    )

    args = parser.parse_args()

    summary = run_phylogenetic_pipeline(
        verbose=args.verbose
    )

    if summary["status"] != "SUCCESS":

        raise SystemExit(1)


if __name__ == "__main__":
    main()