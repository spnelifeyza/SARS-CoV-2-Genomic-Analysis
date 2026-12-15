
"""Export alignment results, statistics and matching coordinates."""

import pandas as pd

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.config import ALIGNMENT_TABLES_DIR, ALIGNED_DIR

from src.alignment.global_alignment import (
    run_global_alignment_analysis
)

from src.alignment.local_alignment import (
    run_local_alignment_analysis
)

from src.alignment.dot_plot_analysis import (
    run_dot_plot_analysis
)

from src.alignment.statistics import (
    run_alignment_statistics
)


def export_dataframe(dataframe, output_path):
    """Export a DataFrame to CSV and validate its contents."""

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    dataframe.to_csv(
        output_path,
        index=False,
        encoding="utf-8-sig"
    )

    exported = pd.read_csv(
        output_path,
        encoding="utf-8-sig"
    )

    if len(exported) != len(dataframe):
        raise ValueError(
            f"Exported row count mismatch: {output_path.name}"
        )

    if list(exported.columns) != list(dataframe.columns):
        raise ValueError(
            f"Exported column mismatch: {output_path.name}"
        )

    pd.testing.assert_frame_equal(
        dataframe.reset_index(drop=True),
        exported,
        check_dtype=False,
        check_exact=False,
        rtol=1e-9,
        atol=1e-10
    )

    return {
        "file_name": output_path.name,
        "file_path": output_path,
        "record_count": len(exported),
        "size_bytes": output_path.stat().st_size,
        "passed": True
    }


def prepare_pairwise_dataframe(analysis):
    """Prepare scalar pairwise alignment results for CSV export."""

    excluded_fields = {
        "aligned_sequence_a",
        "aligned_sequence_b",
        "matrix_shape"
    }

    rows = []

    for result in analysis["results"]:

        row = {
            key: value
            for key, value in result.items()
            if key not in excluded_fields
        }

        rows.append(row)

    return pd.DataFrame(rows)


def prepare_dot_plot_dataframe(analysis):
    """Prepare dot plot statistics without coordinate arrays."""

    excluded_fields = {
        "x_coordinates",
        "y_coordinates"
    }

    rows = []

    for result in analysis["results"]:

        row = {
            key: value
            for key, value in result.items()
            if key not in excluded_fields
        }

        rows.append(row)

    return pd.DataFrame(rows)


def prepare_dot_plot_coordinates(analysis):
    """Prepare one-based dot plot coordinates for CSV export."""

    rows = []

    for result in analysis["results"]:

        x_coordinates = result["x_coordinates"]
        y_coordinates = result["y_coordinates"]

        if len(x_coordinates) != len(y_coordinates):
            raise ValueError(
                f"Coordinate count mismatch: "
                f"{result['sequence_id']}"
            )

        for x, y in zip(
            x_coordinates,
            y_coordinates
        ):

            rows.append({
                "Sequence_ID": result["sequence_id"],
                "Reference_ID": result["reference_id"],
                "Region": result["region_name"],
                "Kmer_Size": result["kmer_size"],
                "Reference_Position": int(x) + 1,
                "Query_Position": int(y) + 1,
                "Is_Diagonal": bool(x == y)
            })

    columns = [
        "Sequence_ID",
        "Reference_ID",
        "Region",
        "Kmer_Size",
        "Reference_Position",
        "Query_Position",
        "Is_Diagonal"
    ]

    dataframe = pd.DataFrame(
        rows,
        columns=columns
    )

    expected_count = analysis["summary"][
        "total_matches"
    ]

    if len(dataframe) != expected_count:
        raise ValueError(
            "Dot plot coordinate export count mismatch."
        )

    return dataframe


def export_pairwise_fasta(
    analysis,
    output_path,
    algorithm
):
    """Export aligned reference-query pairs in FASTA format."""

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    records = []

    for result in analysis["results"]:

        sequence_id = result["sequence_id"]
        reference_id = result["reference_id"]

        aligned_reference = result[
            "aligned_sequence_a"
        ]

        aligned_query = result[
            "aligned_sequence_b"
        ]

        if len(aligned_reference) != len(aligned_query):
            raise ValueError(
                f"Invalid pairwise alignment: {sequence_id}"
            )

        reference_record = SeqRecord(
            Seq(aligned_reference),
            id=f"{sequence_id}|reference",
            description=(
                f"reference_id={reference_id} "
                f"algorithm={algorithm} "
                f"region={result['region_name']}"
            )
        )

        query_record = SeqRecord(
            Seq(aligned_query),
            id=f"{sequence_id}|query",
            description=(
                f"algorithm={algorithm} "
                f"region={result['region_name']} "
                f"score={result['alignment_score']}"
            )
        )

        records.extend([
            reference_record,
            query_record
        ])

    record_ids = [
        record.id
        for record in records
    ]

    if len(record_ids) != len(set(record_ids)):
        raise ValueError(
            "Duplicate FASTA record IDs detected."
        )

    written_count = SeqIO.write(
        records,
        output_path,
        "fasta"
    )

    if written_count != len(records):
        raise ValueError(
            f"FASTA write count mismatch: {output_path.name}"
        )

    # Reload exported records for validation
    exported_records = list(
        SeqIO.parse(output_path, "fasta")
    )

    if len(exported_records) != len(records):
        raise ValueError(
            f"FASTA record count mismatch: {output_path.name}"
        )

    for original, exported in zip(
        records,
        exported_records
    ):

        if original.id != exported.id:
            raise ValueError(
                f"FASTA identifier mismatch: {original.id}"
            )

        if str(original.seq) != str(exported.seq):
            raise ValueError(
                f"FASTA sequence mismatch: {original.id}"
            )

        expected_description = (
            f"{original.id} {original.description}"
        )

        if exported.description != expected_description:
            raise ValueError(
                f"FASTA description mismatch: {original.id}"
            )

    return {
        "file_name": output_path.name,
        "file_path": output_path,
        "record_count": written_count,
        "size_bytes": output_path.stat().st_size,
        "passed": True
    }


def run_alignment_export(
    global_analysis=None,
    local_analysis=None,
    dot_plot_analysis=None,
    statistics_analysis=None
):
    """Export all validated alignment analysis results."""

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

    analyses = [
        global_analysis,
        local_analysis,
        dot_plot_analysis,
        statistics_analysis
    ]

    if not all(
        analysis["passed"]
        for analysis in analyses
    ):
        raise ValueError(
            "Cannot export failed alignment analyses."
        )

    ALIGNMENT_TABLES_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    ALIGNED_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    exported_files = []

    # Global alignment results
    global_dataframe = prepare_pairwise_dataframe(
        global_analysis
    )

    exported_files.append(
        export_dataframe(
            global_dataframe,
            ALIGNMENT_TABLES_DIR / "global_alignment_results.csv"
        )
    )

    # Local alignment results
    local_dataframe = prepare_pairwise_dataframe(
        local_analysis
    )

    exported_files.append(
        export_dataframe(
            local_dataframe,
            ALIGNMENT_TABLES_DIR / "local_alignment_results.csv"
        )
    )

    # Dot plot statistics
    dot_plot_dataframe = prepare_dot_plot_dataframe(
        dot_plot_analysis
    )

    exported_files.append(
        export_dataframe(
            dot_plot_dataframe,
            ALIGNMENT_TABLES_DIR / "dot_plot_results.csv"
        )
    )

    # Dot plot coordinates
    coordinates_dataframe = prepare_dot_plot_coordinates(
        dot_plot_analysis
    )

    exported_files.append(
        export_dataframe(
            coordinates_dataframe,
            ALIGNMENT_TABLES_DIR / "dot_plot_coordinates.csv"
        )
    )

    # Sequence-level statistics
    exported_files.append(
        export_dataframe(
            statistics_analysis["sequence_statistics"],
            ALIGNMENT_TABLES_DIR / "alignment_statistics.csv"
        )
    )

    # Variant-level statistics
    exported_files.append(
        export_dataframe(
            statistics_analysis["variant_statistics"],
            ALIGNMENT_TABLES_DIR / "variant_alignment_statistics.csv"
        )
    )

    # Overall statistics
    overall_dataframe = pd.DataFrame([
        statistics_analysis["overall_statistics"]
    ])

    exported_files.append(
        export_dataframe(
            overall_dataframe,
            ALIGNMENT_TABLES_DIR / "overall_alignment_statistics.csv"
        )
    )

    # Global pairwise FASTA
    exported_files.append(
        export_pairwise_fasta(
            global_analysis,
            ALIGNED_DIR / "global_pairwise_alignments.fasta",
            algorithm="Needleman-Wunsch"
        )
    )

    # Local pairwise FASTA
    exported_files.append(
        export_pairwise_fasta(
            local_analysis,
            ALIGNED_DIR / "local_pairwise_alignments.fasta",
            algorithm="Smith-Waterman"
        )
    )

    return {
        "exported_files": exported_files,

        "file_count": len(exported_files),

        "total_size_bytes": sum(
            result["size_bytes"]
            for result in exported_files
        ),

        "passed": all(
            result["passed"]
            for result in exported_files
        )
    }


def print_alignment_export_report(analysis):
    """Print exported files and validation results."""

    print("\nALIGNMENT EXPORT REPORT")
    print("=" * 105)

    print(
        f"{'File Name':<45}"
        f"{'Records':>12}"
        f"{'Size (KB)':>15}"
        f"{'Validation':>15}"
    )

    print("-" * 105)

    for result in analysis["exported_files"]:

        status = (
            "PASS"
            if result["passed"]
            else "FAIL"
        )

        print(
            f"{result['file_name']:<45}"
            f"{result['record_count']:>12}"
            f"{result['size_bytes'] / 1024:>15.2f}"
            f"{status:>15}"
        )

    print("\nEXPORT SUMMARY")
    print("-" * 105)

    print(
        f"Exported files       : "
        f"{analysis['file_count']}"
    )

    print(
        f"Validated files      : "
        f"{sum(r['passed'] for r in analysis['exported_files'])}"
        f"/{analysis['file_count']}"
    )

    print(
        f"Total size           : "
        f"{analysis['total_size_bytes'] / 1024:.2f} KB"
    )

    print(f"Tables directory     : {ALIGNMENT_TABLES_DIR}")
    print(f"Alignments directory : {ALIGNED_DIR}")

    print("=" * 105)

    print(
        "Alignment export: "
        + ("PASSED" if analysis["passed"] else "FAILED")
    )


if __name__ == "__main__":

    try:

        analysis = run_alignment_export()

        if not analysis["passed"]:
            raise ValueError(
                "Alignment export validation failed."
            )

        print_alignment_export_report(analysis)

    except (
        OSError,
        ValueError,
        KeyError,
        AssertionError
    ) as error:

        print(f"\nAlignment export failed: {error}")

        raise SystemExit(1)
