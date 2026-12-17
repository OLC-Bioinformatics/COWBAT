#!/usr/bin/env python3

"""Run ECtyper serotype prediction for Escherichia assemblies.

Only samples whose reference genus is ``Escherichia`` are processed. Each
assembly is staged in a sample-specific input directory because ECtyper's
``-i`` argument expects an input directory. ECtyper output is parsed into
sample metadata, a sample-specific report, and a run-level ``ectyper.tsv``.

Expected ECtyper command-line interface::

    ectyper -c <threads> -i <input_directory> -o <output_directory>
"""

# Standard library imports
from __future__ import annotations
import csv
import logging
import os
from pathlib import Path
import re
import shlex
from typing import Any

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files

# Constants
ASSEMBLY_ATTRIBUTES = (
    "bestassemblyfile",
    "best_assembly_file",
    "assemblyfile",
    "assembly_file",
    "filteredfile",
    "filtered_file",
)

NO_O_TYPE_VALUES = {
    "no serotyping-specific genes found",
    "no o-type detected",
    "not determined",
    "nd",
    "na",
    "n/a",
    "",
}

NO_H_TYPE_VALUES = {
    "no serotyping-specific genes found",
    "no h-type detected",
    "not determined",
    "nd",
    "na",
    "n/a",
    "",
}

COMBINED_HEADERS = (
    "Strain",
    "Genus",
    "OType",
    "HType",
    "Serotype",
    "Status",
)


def ectyper(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    report_path: str,
    threads: int,
) -> list[CustomBox]:
    """Run ECtyper on Escherichia assemblies and write combined results.

    Args:
        log_file: Main pipeline log file.
        logger: Pipeline logger.
        metadata: Sample metadata objects.
        report_path: Run-level report directory.
        threads: Number of threads supplied to each ECtyper analysis.

    Returns:
        Updated sample metadata.

    Raises:
        ValueError: If ``threads`` is less than one.
    """
    if threads < 1:
        raise ValueError(
            f"ECtyper threads must be at least one; received {threads}."
        )

    os.makedirs(report_path, exist_ok=True)
    combined_report = os.path.join(report_path, "ectyper.tsv")
    if os.path.isfile(combined_report):
        os.remove(combined_report)

    report_rows: list[list[str]] = []

    for sample in metadata:
        try:
            row = _process_sample(
                log_file=log_file,
                logger=logger,
                sample=sample,
                threads=threads,
            )
            if row is not None:
                report_rows.append(row)
        except (
            FileNotFoundError,
            OSError,
            RuntimeError,
            TypeError,
            ValueError,
        ) as exc:
            logger.exception(
                "ECtyper analysis failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("ectyper"):
                sample.ectyper = CustomBox()
            sample.ectyper.status = "failed"
            sample.ectyper.error = str(exc)

    _write_combined_report(
        report=combined_report,
        rows=report_rows,
    )

    return metadata


def _process_sample(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
    threads: int,
) -> list[str] | None:
    """Run ECtyper and parse results for one Escherichia sample."""
    reference_genus = _get_reference_genus(sample=sample)
    if reference_genus.casefold() != "escherichia":
        _skip_sample(
            logger=logger,
            reason=(
                "ECtyper is restricted to Escherichia samples; reference "
                f"genus was {reference_genus or 'unavailable'}."
            ),
            sample=sample,
        )
        return None

    assembly_file = _find_assembly_file(sample=sample)
    if assembly_file is None:
        _skip_sample(
            logger=logger,
            reason="No valid assembly FASTA was available.",
            sample=sample,
        )
        return None

    _set_metadata_attributes(
        assembly_file=assembly_file,
        sample=sample,
    )
    _stage_assembly(sample=sample)

    sample.commands.ectyper = [
        "ectyper",
        "-c",
        str(threads),
        "-i",
        sample.ectyper.input_dir,
        "-o",
        sample.ectyper.run_output_dir,
    ]

    _run_ectyper_command(
        log_file=log_file,
        logger=logger,
        sample=sample,
    )
    source_report = _find_ectyper_report(sample=sample)
    result = _load_sample_result(
        report=source_report,
        sample_name=sample.name,
        staged_name=sample.ectyper.staged_name,
    )
    row = _store_result(
        result=result,
        sample=sample,
    )
    _write_sample_report(
        report=sample.ectyper.report,
        row=row,
    )
    _write_sample_details_report(
        report=sample.ectyper.details_report,
        result=result,
        sample_name=sample.name,
    )

    sample.ectyper.source_report = source_report
    sample.ectyper.status = "complete"
    sample.ectyper.error = ""

    logger.info(
        "ECtyper result for sample %s: O-type=%s; H-type=%s",
        sample.name,
        sample.ectyper.o_type,
        sample.ectyper.h_type,
    )

    return row


def _set_metadata_attributes(
    *,
    assembly_file: str,
    sample: CustomBox,
) -> None:
    """Create per-sample ECtyper metadata and output paths."""
    if not sample.key_exists("ectyper"):
        sample.ectyper = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.ectyper.assembly_file = assembly_file
    sample.ectyper.output_dir = os.path.join(
        sample.general.output_directory,
        "ectyper",
    )
    sample.ectyper.input_dir = os.path.join(
        sample.ectyper.output_dir,
        "input",
    )
    sample.ectyper.run_output_dir = os.path.join(
        sample.ectyper.output_dir,
        "output",
    )
    os.makedirs(sample.ectyper.input_dir, exist_ok=True)
    os.makedirs(sample.ectyper.run_output_dir, exist_ok=True)

    suffix = _assembly_suffix(path=assembly_file)
    sample.ectyper.staged_name = f"{sample.name}{suffix}"
    sample.ectyper.staged_assembly = os.path.join(
        sample.ectyper.input_dir,
        sample.ectyper.staged_name,
    )
    sample.ectyper.report = os.path.join(
        sample.ectyper.output_dir,
        f"{sample.name}.tsv",
    )
    sample.ectyper.details_report = os.path.join(
        sample.ectyper.output_dir,
        f"{sample.name}_details.tsv",
    )
    sample.ectyper.status = "prepared"


def _stage_assembly(*, sample: CustomBox) -> None:
    """Create a stable symlink to the assembly in ECtyper's input directory."""
    staged_path = sample.ectyper.staged_assembly
    assembly_file = os.path.abspath(sample.ectyper.assembly_file)

    if os.path.lexists(staged_path):
        if os.path.islink(staged_path):
            existing_target = os.path.abspath(
                os.path.realpath(staged_path)
            )
            if existing_target == assembly_file:
                return
        os.remove(staged_path)

    os.symlink(assembly_file, staged_path)


def _run_ectyper_command(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Run ECtyper unless a recognizable output report already exists."""
    existing_report = _find_ectyper_report(
        sample=sample,
        required=False,
    )
    if existing_report:
        logger.info(
            "Reusing existing ECtyper result for sample %s: %s",
            sample.name,
            existing_report,
        )
        return

    command = sample.commands.ectyper
    command_text = " ".join(command)
    logger.debug(
        "ECtyper command for sample %s: %s",
        sample.name,
        command_text,
    )

    out, err = run_subprocess(command=shlex.join(command))
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="ectyper",
        sample=sample,
    )

    _find_ectyper_report(sample=sample)


def _find_ectyper_report(
    *,
    sample: CustomBox,
    required: bool = True,
) -> str:
    """Locate ECtyper's tab-delimited output report.

    ECtyper versions may write ``output.tsv`` directly in the output directory
    or place reports in a nested directory. Candidate files are validated by
    requiring ``Name``, ``O-type``, and ``H-type`` columns.
    """
    preferred = os.path.join(
        sample.ectyper.run_output_dir,
        "output.tsv",
    )

    candidates: list[str] = []

    if (
        os.path.isfile(preferred)
        and _is_ectyper_report(report=preferred)
    ):
        candidates.append(preferred)

    for path in Path(
        sample.ectyper.run_output_dir
    ).rglob("*.tsv"):
        candidate = str(path)

        if candidate in candidates:
            continue

        if (
            path.is_file()
            and _is_ectyper_report(
                report=candidate
            )
        ):
            candidates.append(candidate)

    if len(candidates) == 1:
        return candidates[0]

    if len(candidates) > 1:
        exact_output = [
            path
            for path in candidates
            if os.path.basename(path) == "output.tsv"
        ]

        if len(exact_output) == 1:
            return exact_output[0]

        raise ValueError(
            "Several possible ECtyper reports were found for sample "
            f"{sample.name}: {candidates}"
        )

    if required:
        raise FileNotFoundError(
            "ECtyper completed without producing a recognizable TSV "
            f"report beneath {sample.ectyper.run_output_dir}"
        )

    return ""


def _is_ectyper_report(*, report: str) -> bool:
    """Return whether a TSV file has the required ECtyper columns."""
    try:
        with open(report, "r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = set(reader.fieldnames or [])
    except (OSError, UnicodeDecodeError):
        return False

    return {"Name", "O-type", "H-type"}.issubset(fields)


def _load_sample_result(
    *,
    report: str,
    sample_name: str,
    staged_name: str,
) -> dict[str, str]:
    """Extract the row corresponding to the current sample from ECtyper TSV."""
    with open(report, "r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    if not rows:
        raise ValueError(f"ECtyper report contains no result rows: {report}")

    expected_names = {
        sample_name.casefold(),
        staged_name.casefold(),
        os.path.splitext(staged_name)[0].casefold(),
    }

    matching_rows = []
    for row in rows:
        reported_name = str(row.get("Name", "")).strip()
        normalized_names = {
            reported_name.casefold(),
            os.path.basename(reported_name).casefold(),
            os.path.splitext(os.path.basename(reported_name))[0].casefold(),
        }
        if expected_names.intersection(normalized_names):
            matching_rows.append(row)

    if len(matching_rows) == 1:
        return {
            str(key): _normalize_value(value)
            for key, value in matching_rows[0].items()
            if key is not None
        }
    if len(matching_rows) > 1:
        raise ValueError(
            f"Several ECtyper rows matched sample {sample_name} in {report}"
        )
    if len(rows) == 1:
        return {
            str(key): _normalize_value(value)
            for key, value in rows[0].items()
            if key is not None
        }

    raise ValueError(
        f"No ECtyper row matched sample {sample_name} in {report}"
    )


def _store_result(
    *,
    result: dict[str, str],
    sample: CustomBox,
) -> list[str]:
    """Store ECtyper results in metadata and return the combined report row."""
    original_o_type = result.get("O-type", "ND")
    original_h_type = result.get("H-type", "ND")
    o_type = _normalize_type_call(
        no_call_values=NO_O_TYPE_VALUES,
        value=original_o_type,
    )
    h_type = _normalize_type_call(
        no_call_values=NO_H_TYPE_VALUES,
        value=original_h_type,
    )
    serotype = _format_serotype(o_type=o_type, h_type=h_type)

    sample.ectyper.raw_result = result
    sample.ectyper.reported_name = result.get("Name", "NA")
    sample.ectyper.raw_o_type = original_o_type
    sample.ectyper.raw_h_type = original_h_type
    sample.ectyper.o_type = o_type
    sample.ectyper.h_type = h_type
    sample.ectyper.serotype = serotype

    # Preserve all ECtyper columns under a sanitized namespaced mapping. This
    # avoids collisions caused by punctuation in keys such as ``O-type``.
    sample.ectyper.details = {
        _attribute_name(key): value
        for key, value in result.items()
    }

    return [
        sample.name,
        "Escherichia",
        o_type,
        h_type,
        serotype,
        "complete",
    ]


def _normalize_type_call(
    *,
    no_call_values: set[str],
    value: str,
) -> str:
    """Normalize ECtyper no-call messages to ``ND``."""
    normalized = _normalize_value(value)
    if normalized.casefold() in no_call_values:
        return "ND"
    return normalized


def _format_serotype(*, o_type: str, h_type: str) -> str:
    """Create a compact O:H serotype value."""
    if o_type == "ND" and h_type == "ND":
        return "ND"
    return f"{o_type}:{h_type}"


def _normalize_value(value: Any) -> str:
    """Convert a report value to a deterministic TSV-safe string."""
    if value is None:
        return "NA"
    normalized = str(value).replace("\t", " ").replace("\r", " ")
    normalized = normalized.replace("\n", " ").strip()
    return normalized if normalized else "NA"


def _attribute_name(value: str) -> str:
    """Convert an ECtyper column name to a stable dictionary key."""
    normalized = re_sub_non_identifier(value=value)
    return normalized or "unnamed_field"


def re_sub_non_identifier(*, value: str) -> str:
    """Replace non-alphanumeric characters with underscores."""

    return re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_").casefold()


def _write_sample_report(
    *,
    report: str,
    row: list[str],
) -> None:
    """Write a concise sample-specific ECtyper TSV report."""
    with open(report, "w", encoding="utf-8") as handle:
        handle.write("\t".join(COMBINED_HEADERS) + "\n")
        handle.write("\t".join(row) + "\n")


def _write_sample_details_report(
    *,
    report: str,
    result: dict[str, str],
    sample_name: str,
) -> None:
    """Write all original ECtyper fields for one sample."""
    columns = ["Strain", *result.keys()]
    values = [sample_name, *result.values()]
    with open(report, "w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        handle.write("\t".join(values) + "\n")


def _write_combined_report(
    *,
    report: str,
    rows: list[list[str]],
) -> None:
    """Write the run-level concise ECtyper report."""
    with open(report, "w", encoding="utf-8") as handle:
        handle.write("\t".join(COMBINED_HEADERS) + "\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract the sample reference genus using current and legacy fields."""
    if hasattr(sample, "general"):
        for attribute in ("reference_genus", "referencegenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()

        for attribute in ("closest_refseq_genus", "closestrefseqgenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()

    return str(
        getattr(sample, "general_reference_genus", "") or ""
    ).strip()


def _find_assembly_file(*, sample: CustomBox) -> str | None:
    """Locate a valid sample assembly from current and legacy metadata."""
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
            and f"{os.sep}ectyper{os.sep}" not in str(path)
        }
    )
    return candidates[0] if len(candidates) == 1 else None


def _is_valid_assembly_path(*, value: Any) -> bool:
    """Return whether a metadata value points to a usable assembly file."""
    if not isinstance(value, (str, os.PathLike)):
        return False
    path = str(value).strip()
    if not path or path.casefold() in {"na", "none", "false"}:
        return False
    return os.path.isfile(path) and os.path.getsize(path) > 0


def _assembly_suffix(*, path: str) -> str:
    """Return a FASTA-like suffix accepted by ECtyper."""
    suffixes = Path(path).suffixes
    if suffixes and suffixes[-1].casefold() == ".gz":
        suffixes = suffixes[:-1]
    if suffixes and suffixes[-1].casefold() in {
        ".fa",
        ".fas",
        ".fasta",
        ".fna",
        ".fsa",
    }:
        return suffixes[-1]
    return ".fasta"


def _skip_sample(
    *,
    logger: logging.Logger,
    reason: str,
    sample: CustomBox,
) -> None:
    """Record that ECtyper was intentionally skipped for a sample."""
    logger.info(
        "Skipping ECtyper for sample %s: %s",
        sample.name,
        reason,
    )
    if not sample.key_exists("ectyper"):
        sample.ectyper = CustomBox()
    sample.ectyper.status = "skipped"
    sample.ectyper.reason = reason


__all__ = ["ectyper"]
