
"""Generate and save validated alignment analysis reports."""

from contextlib import redirect_stdout
from datetime import datetime
from io import StringIO

from src.config import (
    ALIGNMENT_REPORTS_DIR,
    MATCH_SCORE,
    MISMATCH_SCORE,
    GAP_SCORE,
    ALIGNMENT_REGION_START,
    ALIGNMENT_REGION_END
)

from src.alignment.loader import (
    load_alignment_data,
    validate_alignment_input,
    print_alignment_loading_report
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


def capture_report(report_function, *args, **kwargs):
    """Capture an existing report function's terminal output."""

    buffer = StringIO()

    with redirect_stdout(buffer):

        report_function(*args, **kwargs)

    report_text = buffer.getvalue().strip()

    if not report_text:
        raise ValueError("Generated report is empty.")

    return report_text + "\n"


def save_report(report_text, output_path):
    """Save a text report and validate its contents."""

    if not report_text.strip():
        raise ValueError(
            f"Cannot save empty report: {output_path.name}"
        )

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = output_path.with_suffix(
        output_path.suffix + ".tmp"
    )

    try:

        temporary_path.write_text(
            report_text,
            encoding="utf-8"
        )

        saved_text = temporary_path.read_text(
            encoding="utf-8"
        )

        if saved_text != report_text:
            raise ValueError(
                f"Report content mismatch: {output_path.name}"
            )

        temporary_path.replace(output_path)

    finally:

        if temporary_path.exists():
            temporary_path.unlink()

    return {
        "file_name": output_path.name,
        "file_path": output_path,
        "line_count": len(report_text.splitlines()),
        "size_bytes": output_path.stat().st_size,
        "passed": True
    }


def create_alignment_summary(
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
    """Create an overall summary of the alignment stage."""

    overall = statistics_analysis["overall_statistics"]

    lines = [
        "ALIGNMENT ANALYSIS SUMMARY",
        "=" * 85,

        f"Generated at : "
        f"{datetime.now().astimezone().isoformat(timespec='seconds')}",

        "",
        "DATASET INFORMATION",
        "-" * 85,

        f"Total genomes          : "
        f"{len(loading_data['sequences'])}",

        f"Reference genomes      : 1",

        f"Query genomes          : "
        f"{overall['total_comparisons']}",

        f"Variant count          : "
        f"{overall['variant_count']}",

        f"Reference ID           : "
        f"{region_analysis['reference_id']}",

        "",
        "MULTIPLE SEQUENCE ALIGNMENT",
        "-" * 85,

        "Algorithm              : MAFFT",

        f"Aligned sequences      : "
        f"{validation_analysis['aligned_sequence_count']}",

        f"Alignment length       : "
        f"{validation_analysis['alignment_length']} columns",

        f"All-gap columns        : "
        f"{validation_analysis['all_gap_column_count']}",

        "",
        "GENOMIC REGION",
        "-" * 85,

        f"Region name            : "
        f"{region_analysis['region_name']}",

        f"Reference coordinates  : "
        f"{ALIGNMENT_REGION_START}-{ALIGNMENT_REGION_END}",

        f"Reference region length: "
        f"{len(region_analysis['reference_region']['sequence'])} bp",

        "",
        "ALIGNMENT PARAMETERS",
        "-" * 85,

        f"Match score            : {MATCH_SCORE}",
        f"Mismatch score         : {MISMATCH_SCORE}",
        f"Gap score              : {GAP_SCORE}",

        f"Dot plot k-mer size    : "
        f"{dot_plot_analysis['kmer_size']}",

        "",
        "GLOBAL ALIGNMENT RESULTS",
        "-" * 85,

        f"Comparisons            : "
        f"{global_analysis['comparison_count']}",

        f"Mean alignment score   : "
        f"{overall['mean_nw_score']:.4f}",

        f"Mean sequence identity : "
        f"{overall['mean_nw_identity']:.4f}%",

        f"Total mismatches       : "
        f"{overall['total_nw_mismatches']}",

        "",
        "LOCAL ALIGNMENT RESULTS",
        "-" * 85,

        f"Comparisons            : "
        f"{local_analysis['comparison_count']}",

        f"Mean alignment score   : "
        f"{overall['mean_sw_score']:.4f}",

        f"Mean sequence identity : "
        f"{overall['mean_sw_identity']:.4f}%",

        f"Total mismatches       : "
        f"{overall['total_sw_mismatches']}",

        f"Mean reference coverage: "
        f"{overall['mean_reference_coverage']:.4f}%",

        f"Mean query coverage    : "
        f"{overall['mean_query_coverage']:.4f}%",

        "",
        "DOT PLOT RESULTS",
        "-" * 85,

        f"Comparisons            : "
        f"{dot_plot_analysis['comparison_count']}",

        f"Total matches          : "
        f"{dot_plot_analysis['summary']['total_matches']}",

        f"Diagonal matches       : "
        f"{dot_plot_analysis['summary']['total_diagonal_matches']}",

        f"Off-diagonal matches   : "
        f"{dot_plot_analysis['summary']['total_off_diagonal_matches']}",

        f"Mean diagonal rate     : "
        f"{overall['mean_dot_plot_rate']:.4f}%",

        "",
        "ALGORITHM COMPARISON",
        "-" * 85,

        f"Equal NW/SW scores     : "
        f"{overall['equal_score_count']}",

        f"Higher local scores    : "
        f"{overall['higher_local_score_count']}",

        f"Total NW time          : "
        f"{overall['total_nw_time']:.4f} seconds",

        f"Total SW time          : "
        f"{overall['total_sw_time']:.4f} seconds",

        f"Total dot plot time    : "
        f"{overall['total_dot_plot_time']:.4f} seconds",

        "",
        "VARIANT-LEVEL STATISTICS",
        "-" * 85
    ]

    variant_columns = [
        "Variant",
        "Genome_Count",
        "NW_Mean_Score",
        "SW_Mean_Score",
        "NW_Mean_Identity",
        "SW_Mean_Identity",
        "DP_Mean_Rate"
    ]

    variant_table = (
        statistics_analysis["variant_statistics"]
        [variant_columns]
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.4f}"
        )
    )

    lines.append(variant_table)

    lines.extend([
        "",
        "GENERATED OUTPUTS",
        "-" * 85,

        f"Exported data files    : "
        f"{export_analysis['file_count']}",

        f"Generated figures      : "
        f"{visualization_analysis['figure_count']}",

        f"Individual dot plots   : "
        f"{visualization_analysis['individual_dot_plot_count']}",

        f"Combined dot plots     : "
        f"{visualization_analysis['combined_dot_plot_count']}",

        "",
        "VALIDATION STATUS",
        "-" * 85
    ])

    validation_checks = {
        "Multiple sequence alignment": (
            validation_analysis["passed"]
        ),
        "Region extraction": (
            region_analysis["passed"]
        ),
        "Global alignment": (
            global_analysis["passed"]
        ),
        "Local alignment": (
            local_analysis["passed"]
        ),
        "Dot plot analysis": (
            dot_plot_analysis["passed"]
        ),
        "Dot plot summary": (
            dot_plot_analysis["summary_validation_passed"]
        ),
        "Alignment statistics": (
            statistics_analysis["passed"]
        ),
        "Alignment export": (
            export_analysis["passed"]
        ),
        "Alignment visualization": (
            visualization_analysis["passed"]
        )
    }

    for name, passed in validation_checks.items():

        status = "PASSED" if passed else "FAILED"

        lines.append(
            f"{name:<32}: {status}"
        )

    lines.extend([
        "",
        "=" * 85,

        "Alignment analysis status: "
        + (
            "PASSED"
            if all(validation_checks.values())
            else "FAILED"
        )
    ])

    return "\n".join(lines) + "\n"


def run_alignment_reporting(
    loading_data=None,
    validation_analysis=None,
    region_analysis=None,
    global_analysis=None,
    local_analysis=None,
    dot_plot_analysis=None,
    statistics_analysis=None,
    export_analysis=None,
    visualization_analysis=None
):
    """Generate reports from existing or newly computed results."""

    if loading_data is None:
        loading_data = load_alignment_data()

    loading_passed, loading_errors = (
        validate_alignment_input(loading_data)
    )

    if not loading_passed:
        raise ValueError(
            f"Alignment input validation failed: {loading_errors}"
        )

    if validation_analysis is None:
        validation_analysis = validate_alignment()

    if not validation_analysis["passed"]:
        raise ValueError("MSA validation failed.")

    if region_analysis is None:
        region_analysis = extract_genomic_regions()

    if not region_analysis["passed"]:
        raise ValueError("Region extraction failed.")

    if global_analysis is None:
        global_analysis = run_global_alignment_analysis()

    if local_analysis is None:
        local_analysis = run_local_alignment_analysis()

    if dot_plot_analysis is None:
        dot_plot_analysis = run_dot_plot_analysis()

    if statistics_analysis is None:

        statistics_analysis = run_alignment_statistics(
            global_analysis,
            local_analysis,
            dot_plot_analysis
        )

    if export_analysis is None:

        export_analysis = run_alignment_export(
            global_analysis,
            local_analysis,
            dot_plot_analysis,
            statistics_analysis
        )

    if visualization_analysis is None:

        visualization_analysis = (
            run_alignment_visualization()
        )

    analyses = [
        validation_analysis,
        region_analysis,
        global_analysis,
        local_analysis,
        dot_plot_analysis,
        statistics_analysis,
        export_analysis,
        visualization_analysis
    ]

    if not all(
        analysis["passed"]
        for analysis in analyses
    ):
        raise ValueError(
            "Cannot generate final reports from failed analyses."
        )

    ALIGNMENT_REPORTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    reports = [
        (
            "alignment_loading_report.txt",
            print_alignment_loading_report,
            (
                loading_data,
                loading_passed,
                loading_errors
            )
        ),
        (
            "alignment_validation_report.txt",
            print_alignment_validation_report,
            (validation_analysis,)
        ),
        (
            "region_extraction_report.txt",
            print_region_extraction_report,
            (region_analysis,)
        ),
        (
            "global_alignment_report.txt",
            print_global_alignment_report,
            (global_analysis,)
        ),
        (
            "local_alignment_report.txt",
            print_local_alignment_report,
            (local_analysis,)
        ),
        (
            "dot_plot_report.txt",
            print_dot_plot_report,
            (dot_plot_analysis,)
        ),
        (
            "alignment_statistics_report.txt",
            print_alignment_statistics_report,
            (statistics_analysis,)
        ),
        (
            "alignment_export_report.txt",
            print_alignment_export_report,
            (export_analysis,)
        ),
        (
            "alignment_visualization_report.txt",
            print_visualization_report,
            (visualization_analysis,)
        )
    ]

    exported_reports = []

    print("\nALIGNMENT REPORTING")
    print("=" * 85)

    for filename, report_function, args in reports:

        report_text = capture_report(
            report_function,
            *args
        )

        result = save_report(
            report_text,
            ALIGNMENT_REPORTS_DIR / filename
        )

        exported_reports.append(result)

        print(f"{filename:<55} PASS")

    # Generate overall alignment summary
    summary_text = create_alignment_summary(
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

    summary_result = save_report(
        summary_text,
        ALIGNMENT_REPORTS_DIR / "alignment_summary.txt"
    )

    exported_reports.append(summary_result)

    print(f"{'alignment_summary.txt':<55} PASS")

    expected_count = len(reports) + 1

    if len(exported_reports) != expected_count:
        raise ValueError("Generated report count mismatch.")

    return {
        "exported_reports": exported_reports,

        "report_count": len(exported_reports),

        "total_size_bytes": sum(
            report["size_bytes"]
            for report in exported_reports
        ),

        "passed": all(
            report["passed"]
            for report in exported_reports
        )
    }


def print_alignment_reporting_report(analysis):
    """Print report generation and validation results."""

    print("\nREPORT GENERATION SUMMARY")
    print("=" * 100)

    print(
        f"{'Report Name':<50}"
        f"{'Lines':>10}"
        f"{'Size (KB)':>15}"
        f"{'Validation':>15}"
    )

    print("-" * 100)

    for report in analysis["exported_reports"]:

        status = (
            "PASS"
            if report["passed"]
            else "FAIL"
        )

        print(
            f"{report['file_name']:<50}"
            f"{report['line_count']:>10}"
            f"{report['size_bytes'] / 1024:>15.2f}"
            f"{status:>15}"
        )

    print("-" * 100)

    print(
        f"Generated reports : "
        f"{analysis['report_count']}"
    )

    print(
        f"Validated reports : "
        f"{sum(r['passed'] for r in analysis['exported_reports'])}"
        f"/{analysis['report_count']}"
    )

    print(
        f"Total size        : "
        f"{analysis['total_size_bytes'] / 1024:.2f} KB"
    )

    print(f"Output directory  : {ALIGNMENT_REPORTS_DIR}")

    print("=" * 100)

    print(
        "Alignment reporting: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_alignment_reporting()

        if not analysis["passed"]:
            raise ValueError(
                "Alignment reporting validation failed."
            )

        print_alignment_reporting_report(analysis)

    except (
        OSError,
        ValueError,
        KeyError,
        AssertionError
    ) as error:

        print(f"\nAlignment reporting failed: {error}")

        raise SystemExit(1)
