
"""Execute the complete genomic alignment pipeline."""

import sys
import time
import traceback
import argparse

from contextlib import redirect_stdout, redirect_stderr
from datetime import datetime

from src.config import (
    ALIGNMENT_LOGS_DIR,
    ALIGNMENT_PIPELINE_LOG
)

from src.alignment.loader import (
    load_alignment_data,
    validate_alignment_input,
    print_alignment_loading_report
)

from src.alignment.mafft import (
    run_mafft_alignment,
    print_mafft_report
)

from src.alignment.validator import (
    validate_alignment,
    print_alignment_validation_report
)

from src.alignment.region_extractor import (
    extract_genomic_regions,
    print_region_extraction_report
)

from src.alignment.global_alignment import (
    run_global_alignment_analysis,
    print_global_alignment_report
)

from src.alignment.local_alignment import (
    run_local_alignment_analysis,
    print_local_alignment_report
)

from src.alignment.dot_plot_analysis import (
    run_dot_plot_analysis,
    print_dot_plot_report
)

from src.alignment.statistics import (
    run_alignment_statistics,
    print_alignment_statistics_report
)

from src.alignment.exporter import (
    run_alignment_export,
    print_alignment_export_report
)

from src.alignment.visualizer import (
    run_alignment_visualization,
    print_visualization_report
)

from src.alignment.reporter import (
    run_alignment_reporting,
    print_alignment_reporting_report
)



class TeeStream:
    """Manage terminal output and detailed file logging."""

    def __init__(self, terminal, log_file, verbose=False):

        self.terminal = terminal
        self.log_file = log_file
        self.verbose = verbose

        self.detailed_stream = (
            self if verbose else log_file
        )

    def write(self, message):

        self.terminal.write(message)
        self.log_file.write(message)

        self.flush()

        return len(message)

    def flush(self):

        self.terminal.flush()
        self.log_file.flush()


def print_pipeline_header():
    """Print pipeline execution information."""

    print("\n" + "=" * 100)
    print("SARS-CoV-2 GENOMIC ALIGNMENT PIPELINE")
    print("=" * 100)

    print(
        f"Started at : "
        f"{datetime.now().astimezone().isoformat(timespec='seconds')}"
    )

    print(f"Log file   : {ALIGNMENT_PIPELINE_LOG}")

    print("=" * 100)


def execute_stage(
    stage_name,
    stage_function,
    stage_results,
    *args,
    **kwargs
):
    """Execute, time and validate a pipeline stage."""

    stage_number = len(stage_results) + 1

    output_stream = sys.stdout

    terminal = getattr(
        output_stream,
        "terminal",
        output_stream
    )

    detailed_stream = getattr(
        output_stream,
        "detailed_stream",
        output_stream
    )

    terminal.write(
        f"[{stage_number:02d}/11] "
        f"{stage_name:<35} "
    )
    terminal.flush()

    start_time = time.perf_counter()

    try:

        with redirect_stdout(detailed_stream):

            print("\n" + "=" * 100)
            print(
                f"STAGE {stage_number:02d}: "
                f"{stage_name.upper()}"
            )
            print("=" * 100)

            result = stage_function(*args, **kwargs)

            if not isinstance(result, dict):
                raise ValueError(
                    f"Invalid stage result: {stage_name}"
                )

            if not result.get("passed", False):
                raise ValueError(
                    f"Stage validation failed: {stage_name}"
                )

        elapsed_time = time.perf_counter() - start_time

        stage_results.append({
            "stage_number": stage_number,
            "stage_name": stage_name,
            "execution_time": elapsed_time,
            "passed": True
        })

        print(f"PASSED ({elapsed_time:.2f}s)", file=terminal)

        print(
            f"Stage status: PASSED | "
            f"Time: {elapsed_time:.4f}s",
            file=detailed_stream
        )

        return result

    except Exception as error:

        elapsed_time = time.perf_counter() - start_time

        stage_results.append({
            "stage_number": stage_number,
            "stage_name": stage_name,
            "execution_time": elapsed_time,
            "passed": False,
            "error": str(error)
        })

        print("FAILED", file=terminal)

        print(
            f"Stage failed: {stage_name}\nError: {error}",
            file=detailed_stream
        )

        raise


def run_loading_stage():
    """Load and validate alignment input files."""

    data = load_alignment_data()

    passed, errors = validate_alignment_input(data)

    print_alignment_loading_report(
        data,
        passed,
        errors
    )

    if not passed:
        raise ValueError(
            f"Alignment input validation failed: {errors}"
        )

    return {
        "data": data,
        "passed": True
    }


def run_mafft_stage():
    """Execute MAFFT multiple sequence alignment."""

    result = run_mafft_alignment()

    print_mafft_report(result)

    output_path = result["output_path"]

    if not output_path.is_file():
        raise ValueError(
            "MAFFT output file was not created."
        )

    if output_path.stat().st_size == 0:
        raise ValueError(
            "MAFFT output file is empty."
        )

    return {
        **result,
        "passed": True
    }


def run_validation_stage():
    """Validate the generated multiple sequence alignment."""

    result = validate_alignment()

    print_alignment_validation_report(result)

    return result


def run_region_stage():
    """Extract the configured genomic region."""

    result = extract_genomic_regions()

    print_region_extraction_report(result)

    return result


def run_global_stage():
    """Execute global alignment and print its report."""

    result = run_global_alignment_analysis()

    print_global_alignment_report(result)

    return result


def run_local_stage():
    """Execute local alignment and print its report."""

    result = run_local_alignment_analysis()

    print_local_alignment_report(result)

    return result


def run_dot_plot_stage():
    """Execute dot plot analysis and print its report."""

    result = run_dot_plot_analysis()

    print_dot_plot_report(result)

    return result


def run_statistics_stage(
    global_analysis,
    local_analysis,
    dot_plot_analysis
):
    """Calculate statistics from existing analysis results."""

    result = run_alignment_statistics(
        global_analysis,
        local_analysis,
        dot_plot_analysis
    )

    print_alignment_statistics_report(result)

    return result


def run_export_stage(
    global_analysis,
    local_analysis,
    dot_plot_analysis,
    statistics_analysis
):
    """Export previously calculated analysis results."""

    result = run_alignment_export(
        global_analysis,
        local_analysis,
        dot_plot_analysis,
        statistics_analysis
    )

    print_alignment_export_report(result)

    return result


def run_visualization_stage():
    """Generate figures from exported alignment tables."""

    result = run_alignment_visualization()

    print_visualization_report(result)

    return result


def run_reporting_stage(
    loading_data,
    validation_analysis,
    region_analysis,
    global_analysis,
    local_analysis,
    dot_plot_analysis,
    statistics_analysis,
    export_analysis,
    visualization_analysis
):
    """Generate reports without repeating alignment analyses."""

    result = run_alignment_reporting(
        loading_data=loading_data,
        validation_analysis=validation_analysis,
        region_analysis=region_analysis,
        global_analysis=global_analysis,
        local_analysis=local_analysis,
        dot_plot_analysis=dot_plot_analysis,
        statistics_analysis=statistics_analysis,
        export_analysis=export_analysis,
        visualization_analysis=visualization_analysis
    )

    print_alignment_reporting_report(result)

    return result


def print_pipeline_summary(analysis):
    """Print a concise pipeline execution summary."""

    print("\n" + "=" * 75)
    print("ALIGNMENT PIPELINE SUMMARY")
    print("=" * 75)

    print(
        f"Passed stages        : "
        f"{analysis['passed_stage_count']}"
        f"/{analysis['stage_count']}"
    )

    print(
        f"Total genomes        : "
        f"{analysis['genome_count']}"
    )

    print(
        f"Query genomes        : "
        f"{analysis['comparison_count']}"
    )

    print(
        f"Variant count        : "
        f"{analysis['variant_count']}"
    )

    print(
        f"Exported data files  : "
        f"{analysis['exported_file_count']}"
    )

    print(
        f"Generated figures    : "
        f"{analysis['figure_count']}"
    )

    print(
        f"Generated reports    : "
        f"{analysis['report_count']}"
    )

    print(
        f"Total execution time : "
        f"{analysis['total_execution_time']:.2f} seconds"
    )

    print("=" * 75)

    print(
        "Alignment pipeline: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


def run_alignment_pipeline():
    """Run all alignment stages in the required order."""

    pipeline_start_time = time.perf_counter()

    stage_results = []

    print_pipeline_header()

    # Stage 1: Input loading and validation
    loading_analysis = execute_stage(
        "Alignment Input Validation",
        run_loading_stage,
        stage_results
    )

    loading_data = loading_analysis["data"]

    # Stage 2: Multiple sequence alignment
    mafft_analysis = execute_stage(
        "Multiple Sequence Alignment",
        run_mafft_stage,
        stage_results
    )

    # Stage 3: MSA validation
    validation_analysis = execute_stage(
        "Alignment Validation",
        run_validation_stage,
        stage_results
    )

    # Stage 4: Genomic region extraction
    region_analysis = execute_stage(
        "Genomic Region Extraction",
        run_region_stage,
        stage_results
    )

    # Stage 5: Global alignment
    global_analysis = execute_stage(
        "Global Alignment",
        run_global_stage,
        stage_results
    )

    # Stage 6: Local alignment
    local_analysis = execute_stage(
        "Local Alignment",
        run_local_stage,
        stage_results
    )

    # Stage 7: Dot plot analysis
    dot_plot_analysis = execute_stage(
        "Dot Plot Analysis",
        run_dot_plot_stage,
        stage_results
    )

    # Stage 8: Combined statistics
    statistics_analysis = execute_stage(
        "Alignment Statistics",
        run_statistics_stage,
        stage_results,
        global_analysis,
        local_analysis,
        dot_plot_analysis
    )

    # Stage 9: Data export
    export_analysis = execute_stage(
        "Alignment Export",
        run_export_stage,
        stage_results,
        global_analysis,
        local_analysis,
        dot_plot_analysis,
        statistics_analysis
    )

    # Stage 10: Visualization
    visualization_analysis = execute_stage(
        "Alignment Visualization",
        run_visualization_stage,
        stage_results
    )

    # Stage 11: Reporting
    reporting_analysis = execute_stage(
        "Alignment Reporting",
        run_reporting_stage,
        stage_results,
        loading_data,
        validation_analysis,
        region_analysis,
        global_analysis,
        local_analysis,
        dot_plot_analysis,
        statistics_analysis,
        export_analysis,
        visualization_analysis
    )

    overall = statistics_analysis["overall_statistics"]

    passed_stage_count = sum(
        stage["passed"]
        for stage in stage_results
    )

    if len(stage_results) != 11:
        raise ValueError(
            "Pipeline stage count mismatch."
        )

    analysis = {
        "stage_results": stage_results,
        "stage_count": len(stage_results),
        "passed_stage_count": passed_stage_count,

        "genome_count": len(
            loading_data["sequences"]
        ),

        "comparison_count": overall[
            "total_comparisons"
        ],

        "variant_count": overall[
            "variant_count"
        ],

        "exported_file_count": export_analysis[
            "file_count"
        ],

        "figure_count": visualization_analysis[
            "figure_count"
        ],

        "report_count": reporting_analysis[
            "report_count"
        ],

        "total_execution_time": (
            time.perf_counter() - pipeline_start_time
        ),

        "passed": all(
            stage["passed"]
            for stage in stage_results
        )
    }

    print_pipeline_summary(analysis)

    return analysis



def main():
    """Run the pipeline with configurable terminal verbosity."""

    parser = argparse.ArgumentParser(
        description="SARS-CoV-2 genomic alignment pipeline"
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Display detailed analysis reports in the terminal."
    )

    args = parser.parse_args()

    ALIGNMENT_LOGS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    with ALIGNMENT_PIPELINE_LOG.open(
        "w",
        encoding="utf-8"
    ) as log_file:

        stdout_stream = TeeStream(
            sys.stdout,
            log_file,
            verbose=args.verbose
        )

        stderr_stream = TeeStream(
            sys.stderr,
            log_file,
            verbose=True
        )

        with redirect_stdout(stdout_stream):

            with redirect_stderr(stderr_stream):

                try:

                    analysis = run_alignment_pipeline()

                    if not analysis["passed"]:
                        raise ValueError(
                            "Alignment pipeline validation failed."
                        )

                    return 0

                except KeyboardInterrupt:

                    print("\nPipeline interrupted by user.")

                    return 130

                except Exception as error:

                    print("\nALIGNMENT PIPELINE FAILED")
                    print(f"Error: {error}")

                    traceback.print_exc()

                    return 1


if __name__ == "__main__":

    raise SystemExit(main())

# python -m src.alignment.pipeline --verbose 
# to see verbose output pipeline