
"""Perform multiple sequence alignment using MAFFT."""

import shutil
import subprocess
import time

from src.config import (
    BASE_DIR,
    MAFFT_EXECUTABLE,
    MAFFT_THREADS,
    ALIGNMENT_INPUT_FASTA,
    ALIGNMENT_OUTPUT_FASTA,
    MAFFT_LOG_FILE
)

from src.alignment.loader import (
    load_alignment_data,
    validate_alignment_input
)


def check_mafft_installation():
    """Verify MAFFT availability and retrieve its version."""

    executable = shutil.which(MAFFT_EXECUTABLE)

    if executable is None:
        raise FileNotFoundError(
            "MAFFT executable was not found in PATH."
        )

    result = subprocess.run(
        [executable, "--version"],
        capture_output=True,
        text=True,
        check=True
    )

    version = (
        result.stdout.strip()
        or result.stderr.strip()
    )

    return executable, version


def run_mafft_alignment():
    """Execute MAFFT on validated genomic sequences."""

    # Validate alignment input
    data = load_alignment_data()

    passed, errors = validate_alignment_input(data)

    if not passed:
        raise ValueError(
            "Alignment input validation failed:\n"
            + "\n".join(errors)
        )

    executable, version = check_mafft_installation()

    input_path = ALIGNMENT_INPUT_FASTA
    output_path = ALIGNMENT_OUTPUT_FASTA
    log_path = MAFFT_LOG_FILE

    # Create output directories
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    log_path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temporary_path = output_path.with_suffix(".tmp")

    # Construct MAFFT command
    command = [
        executable,
        "--auto",
        "--nuc",
        "--thread",
        str(MAFFT_THREADS),
        "--inputorder",
        str(input_path)
    ]

    print("\nMULTIPLE SEQUENCE ALIGNMENT")
    print("=" * 65)

    print(f"MAFFT version   : {version}")
    print(f"Input sequences : {len(data['sequences'])}")
    print("Alignment mode  : Automatic")
    print("Sequence type   : Nucleotide")
    print(f"Thread setting  : {MAFFT_THREADS}")

    print("\nMAFFT alignment: STARTED")

    start_time = time.perf_counter()

    try:

        with (
            temporary_path.open(
                "w",
                encoding="utf-8"
            ) as output_file,

            log_path.open(
                "w",
                encoding="utf-8"
            ) as log_file
        ):

            subprocess.run(
                command,
                stdout=output_file,
                stderr=log_file,
                check=True
            )

        if temporary_path.stat().st_size == 0:
            raise ValueError(
                "MAFFT generated an empty output file."
            )

        temporary_path.replace(output_path)

    except (
        OSError,
        ValueError,
        subprocess.CalledProcessError
    ):

        temporary_path.unlink(missing_ok=True)

        raise

    elapsed_time = (
        time.perf_counter() - start_time
    )

    return {
        "mafft_version": version,
        "input_path": input_path,
        "output_path": output_path,
        "log_path": log_path,
        "input_sequence_count": len(data["sequences"]),
        "execution_time": elapsed_time,
        "output_size_bytes": output_path.stat().st_size
    }


def print_mafft_report(results):
    """Print MAFFT execution results."""

    print("\nMAFFT EXECUTION REPORT")
    print("=" * 65)

    print("\nALIGNMENT FILES")
    print("-" * 65)

    print(
        "Input FASTA: "
        + results["input_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        "Aligned FASTA: "
        + results["output_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print(
        "Execution log: "
        + results["log_path"]
        .relative_to(BASE_DIR).as_posix()
    )

    print("\nEXECUTION STATISTICS")
    print("-" * 65)

    print(
        f"Input sequences : "
        f"{results['input_sequence_count']}"
    )

    print(
        f"Execution time  : "
        f"{results['execution_time']:.2f} seconds"
    )

    print(
        f"Output file size: "
        f"{results['output_size_bytes']} bytes"
    )

    print("=" * 65)
    print("MAFFT execution: COMPLETED")


if __name__ == "__main__":

    try:

        results = run_mafft_alignment()

        print_mafft_report(results)

    except (
        OSError,
        ValueError,
        subprocess.CalledProcessError
    ) as error:

        print(f"\nMAFFT execution failed: {error}")

        print(
            f"Check execution log: {MAFFT_LOG_FILE}"
        )

        raise SystemExit(1)
