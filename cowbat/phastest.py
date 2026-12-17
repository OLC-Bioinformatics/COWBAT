#!/usr/bin/env python3

"""Run local PHASTEST Docker analyses on sample assemblies.

The module follows the local PHASTEST Docker Compose installation. PHASTEST
writes results beneath the application ``JOBS`` directory rather than
directly to a requested output directory. For each sample, this module:

1. Locates and stages the assembly in a sample-specific PHASTEST directory.
2. Runs the configured ``phastest`` Docker Compose service.
3. Copies the resulting ``JOBS/<sample>`` tree into the sample output folder.
4. Creates a ZIP archive of the copied result tree.
5. Writes a run-level ``phastest.tsv`` inventory report.

PHASTEST produces a collection of HTML, text, image, and sequence files rather
than one stable tabular result across releases. The inventory report therefore
records status and output locations without attempting to reinterpret the
scientific files.
"""

# Standard library imports
from __future__ import annotations
import csv
import logging
import os
from pathlib import Path
import re
import shutil
from typing import Any

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files


DEFAULT_COMPOSE_PATH = "/docker/phastest/docker-compose.yml"
ASSEMBLY_ATTRIBUTES = (
    "bestassemblyfile",
    "best_assembly_file",
    "assemblyfile",
    "assembly_file",
    "filteredfile",
    "filtered_file",
)
REPORT_HEADERS = (
    "Strain",
    "Status",
    "InputAssembly",
    "ResultDirectory",
    "ResultArchive",
    "ResultFileCount",
    "Mode",
    "PhageOnly",
)


def phastest(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    report_path: str,
    threads: int,
    phastest_app_path: str = "/docker/phastest/phastest-app-docker",
    compose_path: str = DEFAULT_COMPOSE_PATH,
    deep: bool = False,
    phage_only: bool = False,
    force: bool = False,
) -> list[CustomBox]:
    """Run PHASTEST on all samples that have an assembly.

    Args:
        log_file: Main pipeline log file.
        logger: Pipeline logger.
        metadata: Sample metadata objects.
        report_path: Run-level report directory.
        threads: CPU limit supplied to each PHASTEST container.
        phastest_app_path: Local ``phastest-app-docker`` directory containing
            ``DB``, ``JOBS``, and ``sub_programs``. The default is
            ``/docker/phastest/phastest-app-docker``.
        compose_path: Path to the PHASTEST Docker Compose file.
        deep: Add PHASTEST deep-analysis mode.
        phage_only: Request phage-only output.
        force: Remove existing sample results and rerun PHASTEST.

    Returns:
        Updated sample metadata.
    """
    if threads < 1:
        raise ValueError(
            f"PHASTEST threads must be at least one; received {threads}."
        )

    app_path = _validate_app_path(phastest_app_path=phastest_app_path)
    compose_path = _validate_compose_path(compose_path=compose_path)
    os.makedirs(report_path, exist_ok=True)
    combined_report = os.path.join(report_path, "phastest.tsv")
    if os.path.isfile(combined_report):
        os.remove(combined_report)

    rows: list[list[str]] = []
    for sample in metadata:
        try:
            rows.append(
                _process_sample(
                    app_path=app_path,
                    deep=deep,
                    compose_path=compose_path,
                    force=force,
                    log_file=log_file,
                    logger=logger,
                    phage_only=phage_only,
                    sample=sample,
                )
            )
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            logger.exception(
                "PHASTEST analysis failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("phastest"):
                sample.phastest = CustomBox()
            sample.phastest.status = "failed"
            sample.phastest.error = str(exc)
            rows.append(
                [sample.name, "failed", "ND", "ND", "ND", "0",
                 "deep" if deep else "standard", str(phage_only)]
            )

    _write_report(report=combined_report, rows=rows)
    return metadata


def _process_sample(
    *,
    app_path: str,
    deep: bool,
    compose_path: str,
    force: bool,
    log_file: str,
    logger: logging.Logger,
    phage_only: bool,
    sample: CustomBox,
) -> list[str]:
    """Run or reuse PHASTEST results for one sample."""
    assembly_file = _find_assembly_file(sample=sample)
    if assembly_file is None:
        _skip_sample(
            reason="No valid assembly FASTA was available.",
            sample=sample,
        )
        logger.info(
            "Skipping PHASTEST for sample %s: %s",
            sample.name,
            sample.phastest.reason,
        )
        return [
            sample.name, "skipped", "ND", "ND", "ND", "0",
            "deep" if deep else "standard", str(phage_only),
        ]

    _set_metadata_attributes(
        app_path=app_path,
        assembly_file=assembly_file,
        compose_path=compose_path,
        deep=deep,
        phage_only=phage_only,
        sample=sample,
    )

    if force:
        _remove_existing_results(sample=sample)

    if _directory_has_files(path=sample.phastest.result_dir) and not force:
        logger.info(
            "Reusing existing PHASTEST result for sample %s: %s",
            sample.name,
            sample.phastest.result_dir,
        )
    else:
        _stage_assembly(sample=sample)
        sample.commands.phastest = _build_compose_command(
            compose_path=sample.phastest.compose_path,
            sample=sample,
        )
        _run_phastest(
            log_file=log_file,
            logger=logger,
            sample=sample,
        )
        _copy_results(sample=sample)

    archive = _create_result_archive(sample=sample)
    result_files = _list_result_files(path=sample.phastest.result_dir)

    sample.phastest.result_archive = archive
    sample.phastest.result_files = result_files
    sample.phastest.result_file_count = len(result_files)
    sample.phastest.status = "complete"
    sample.phastest.error = ""

    logger.info(
        "PHASTEST result for sample %s: %d file(s) copied to %s",
        sample.name,
        len(result_files),
        sample.phastest.result_dir,
    )

    return [
        sample.name,
        "complete",
        assembly_file,
        sample.phastest.result_dir,
        archive,
        str(len(result_files)),
        "deep" if deep else "standard",
        str(phage_only),
    ]


def _validate_compose_path(*, compose_path: str) -> str:
    """Validate the PHASTEST Docker Compose configuration path."""
    validated = os.path.abspath(os.path.expanduser(compose_path))
    if not os.path.isfile(validated):
        raise FileNotFoundError(
            f"PHASTEST Docker Compose file does not exist: {validated}"
        )
    return validated


def _validate_app_path(*, phastest_app_path: str) -> str:
    """Validate the local PHASTEST application and database directory."""
    app_path = os.path.abspath(os.path.expanduser(phastest_app_path))
    if not os.path.isdir(app_path):
        raise FileNotFoundError(
            f"PHASTEST application directory does not exist: {app_path}"
        )

    expected = {
        "DB": os.path.join(app_path, "DB"),
        "JOBS": os.path.join(app_path, "JOBS"),
        "BLAST": os.path.join(
            app_path,
            "sub_programs",
            "ncbi-blast-2.3.0+",
        ),
    }
    missing = [name for name, path in expected.items() if not os.path.isdir(path)]
    if missing:
        raise FileNotFoundError(
            "PHASTEST application directory is missing required component(s) "
            f"{', '.join(missing)} beneath {app_path}"
        )
    return app_path


def _set_metadata_attributes(
    *,
    app_path: str,
    assembly_file: str,
    compose_path: str,
    deep: bool,
    phage_only: bool,
    sample: CustomBox,
) -> None:
    """Create sample-specific PHASTEST metadata and paths."""
    if not sample.key_exists("phastest"):
        sample.phastest = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.phastest.assembly_file = assembly_file
    sample.phastest.app_path = app_path
    sample.phastest.compose_path = compose_path
    sample.phastest.output_dir = os.path.join(
        sample.general.output_directory,
        "phastest",
    )
    sample.phastest.input_dir = os.path.join(
        os.path.dirname(app_path),
        "phastest_inputs",
    )
    sample.phastest.result_dir = os.path.join(
        sample.phastest.output_dir,
        "results",
    )
    sample.phastest.job_dir = os.path.join(
        app_path,
        "JOBS",
        sample.name,
    )
    os.makedirs(sample.phastest.input_dir, exist_ok=True)
    os.makedirs(sample.phastest.output_dir, exist_ok=True)

    sample.phastest.staged_assembly = os.path.join(
        sample.phastest.input_dir,
        f"{sample.name}.fasta",
    )
    sample.phastest.container_name = _container_name(sample_name=sample.name)
    sample.phastest.mode = "deep" if deep else "standard"
    sample.phastest.phage_only = phage_only
    sample.phastest.status = "prepared"


def _build_compose_command(
    *,
    compose_path: str,
    sample: CustomBox,
) -> list[str]:
    """Construct the supported PHASTEST ``docker compose run`` command."""
    command = [
        "docker",
        "compose",
        "-f",
        compose_path,
        "run",
        "--rm",
        "--name",
        sample.phastest.container_name,
        "phastest",
        "-i",
        "fasta",
        "-s",
        os.path.basename(sample.phastest.staged_assembly),
        "--yes",
    ]
    if sample.phastest.mode == "deep":
        command.extend(["-m", "deep"])
    if sample.phastest.phage_only:
        command.append("--phage-only")
    return command


def _run_phastest(
    *, log_file: str, logger: logging.Logger, sample: CustomBox
) -> None:
    """Execute the PHASTEST Docker Compose service and validate its job output."""
    command = sample.commands.phastest
    command_text = " ".join(command)
    logger.debug(
        "PHASTEST command for sample %s: %s",
        sample.name,
        command_text,
    )
    out, err = run_subprocess(command=command)
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="phastest",
        sample=sample,
    )
    if not _directory_has_files(path=sample.phastest.job_dir):
        raise FileNotFoundError(
            "PHASTEST completed without creating a populated job directory: "
            f"{sample.phastest.job_dir}"
        )


def _stage_assembly(*, sample: CustomBox) -> None:
    """Copy the assembly into the directory mounted at ``/phastest_inputs``."""
    source = os.path.abspath(sample.phastest.assembly_file)
    destination = sample.phastest.staged_assembly
    if os.path.isfile(destination):
        if (
            os.path.getsize(destination) == os.path.getsize(source)
            and os.path.getmtime(destination) >= os.path.getmtime(source)
        ):
            return
    shutil.copy2(source, destination)


def _copy_results(*, sample: CustomBox) -> None:
    """Copy the PHASTEST job tree into the sample output directory."""
    if os.path.isdir(sample.phastest.result_dir):
        shutil.rmtree(sample.phastest.result_dir)
    shutil.copytree(sample.phastest.job_dir, sample.phastest.result_dir)


def _create_result_archive(*, sample: CustomBox) -> str:
    """Create or replace a ZIP archive of the copied PHASTEST results."""
    archive_base = os.path.join(
        sample.phastest.output_dir,
        f"{sample.name}_phastest",
    )
    archive_path = f"{archive_base}.zip"
    if os.path.isfile(archive_path):
        os.remove(archive_path)
    shutil.make_archive(
        archive_base,
        "zip",
        root_dir=sample.phastest.result_dir,
    )
    return archive_path


def _remove_existing_results(*, sample: CustomBox) -> None:
    """Remove copied and shared-job outputs before a forced rerun."""
    for directory in (
        sample.phastest.result_dir,
        sample.phastest.job_dir,
    ):
        if os.path.isdir(directory):
            shutil.rmtree(directory)
    archive = os.path.join(
        sample.phastest.output_dir,
        f"{sample.name}_phastest.zip",
    )
    if os.path.isfile(archive):
        os.remove(archive)


def _list_result_files(*, path: str) -> list[str]:
    """Return result-file paths relative to the copied result directory."""
    if not os.path.isdir(path):
        return []
    return sorted(
        str(file_path.relative_to(path))
        for file_path in Path(path).rglob("*")
        if file_path.is_file()
    )


def _directory_has_files(*, path: str) -> bool:
    """Return whether a directory exists and contains at least one file."""
    return os.path.isdir(path) and any(
        candidate.is_file() for candidate in Path(path).rglob("*")
    )


def _container_name(*, sample_name: str) -> str:
    """Create a Docker-compatible, deterministic sample container name."""
    normalized = re.sub(
        r"[^a-zA-Z0-9_.-]+",
        "-",
        sample_name,
    ).strip("-.")
    return f"phastest-{normalized}"[:120]


def _find_assembly_file(*, sample: CustomBox) -> str | None:
    """Locate a valid assembly from current and legacy sample metadata."""
    candidate_objects = []
    if hasattr(sample, "general"):
        candidate_objects.append(sample.general)
    if hasattr(sample, "assembly"):
        candidate_objects.append(sample.assembly)
    candidate_objects.append(sample)

    for candidate_object in candidate_objects:
        for attribute in ASSEMBLY_ATTRIBUTES:
            value = getattr(candidate_object, attribute, "")
            if _is_valid_assembly_path(value=value):
                return os.path.abspath(str(value))

    output_directory = getattr(
        getattr(sample, "general", None),
        "output_directory",
        "",
    ) or getattr(
        getattr(sample, "general", None),
        "outputdirectory",
        "",
    )
    if not output_directory or not os.path.isdir(output_directory):
        return None

    patterns = (
        "*assembly*.fasta",
        "*assembly*.fa",
        "*assembly*.fna",
        "*contigs*.fasta",
        "*contigs*.fa",
        "*contigs*.fna",
    )
    candidates = sorted(
        {
            str(path)
            for pattern in patterns
            for path in Path(output_directory).rglob(pattern)
            if path.is_file()
            and f"{os.sep}phastest{os.sep}" not in str(path)
        }
    )
    return candidates[0] if len(candidates) == 1 else None


def _is_valid_assembly_path(*, value: Any) -> bool:
    """Return whether a metadata value points to a non-empty assembly file."""
    if not isinstance(value, (str, os.PathLike)):
        return False
    path = str(value).strip()
    if not path or path.casefold() in {"na", "none", "false"}:
        return False
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _skip_sample(*, reason: str, sample: CustomBox) -> None:
    """Record that PHASTEST was intentionally skipped for a sample."""
    if not sample.key_exists("phastest"):
        sample.phastest = CustomBox()
    sample.phastest.status = "skipped"
    sample.phastest.reason = reason


def _write_report(*, report: str, rows: list[list[str]]) -> None:
    """Write the run-level PHASTEST inventory report."""
    with open(report, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(REPORT_HEADERS)
        writer.writerows(rows)


__all__ = ["phastest"]
