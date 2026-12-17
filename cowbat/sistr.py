#!/usr/bin/env python3

"""Run SISTR serovar prediction for Salmonella assemblies.

Only samples whose reference genus is ``Salmonella`` are processed. SISTR is
run against an existing assembly and produces a sample-specific JSON result,
a sample-specific TSV report, and a run-level ``sistr.tsv`` report.

Expected SISTR command-line interface::

    sistr -f json -o <output.json> -t <threads> -T <tmp_dir> <assembly.fasta>
"""

from __future__ import annotations

import json
import logging
import os
import shlex
from pathlib import Path
from typing import Any

from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.methods import write_to_log_files


SISTR_HEADERS = (
    "genome",
    "cgmlst_ST",
    "cgmlst_distance",
    "cgmlst_found_loci",
    "cgmlst_genome_match",
    "cgmlst_matching_alleles",
    "cgmlst_subspecies",
    "h1",
    "h2",
    "o_antigen",
    "serogroup",
    "serovar",
    "serovar_antigen",
    "serovar_cgmlst",
)

ASSEMBLY_ATTRIBUTES = (
    "bestassemblyfile",
    "best_assembly_file",
    "assemblyfile",
    "assembly_file",
    "filteredfile",
    "filtered_file",
)


def sistr(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    report_path: str,
    threads: int,
) -> list[CustomBox]:
    """Run SISTR on Salmonella assemblies and write combined results.

    Args:
        log_file: Main pipeline log file.
        logger: Pipeline logger.
        metadata: Sample metadata objects.
        report_path: Run-level report directory.
        threads: Number of threads supplied to each SISTR analysis.

    Returns:
        Updated sample metadata.

    Raises:
        ValueError: If ``threads`` is less than one.
    """
    if threads < 1:
        raise ValueError(
            f"SISTR threads must be at least one; received {threads}."
        )

    os.makedirs(report_path, exist_ok=True)
    combined_report = os.path.join(report_path, "sistr.tsv")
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
            json.JSONDecodeError,
            OSError,
            RuntimeError,
            TypeError,
            ValueError,
        ) as exc:
            logger.exception(
                "SISTR analysis failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("sistr"):
                sample.sistr = CustomBox()
            sample.sistr.status = "failed"
            sample.sistr.error = str(exc)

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
    """Run SISTR and parse results for one Salmonella sample."""
    reference_genus = _get_reference_genus(sample=sample)
    if reference_genus.casefold() != "salmonella":
        _skip_sample(
            logger=logger,
            reason=(
                "SISTR is restricted to Salmonella samples; reference genus "
                f"was {reference_genus or 'unavailable'}."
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

    sample.commands.sistr = [
        "sistr",
        "-f",
        "json",
        "-o",
        sample.sistr.json_output,
        "-t",
        str(threads),
        "-T",
        sample.sistr.tmp_dir,
        assembly_file,
    ]

    _run_sistr_command(
        log_file=log_file,
        logger=logger,
        sample=sample,
    )
    result = _load_sistr_result(
        json_output=sample.sistr.json_output,
    )
    row = _store_result(
        result=result,
        sample=sample,
    )
    _write_sample_report(
        report=sample.sistr.report,
        row=row,
    )

    sample.sistr.status = "complete"
    sample.sistr.error = ""
    logger.info(
        "SISTR result for sample %s: serovar=%s; serogroup=%s",
        sample.name,
        sample.sistr.serovar,
        sample.sistr.serogroup,
    )

    return row


def _set_metadata_attributes(
    *,
    assembly_file: str,
    sample: CustomBox,
) -> None:
    """Create per-sample SISTR metadata and output paths."""
    if not sample.key_exists("sistr"):
        sample.sistr = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.sistr.assembly_file = assembly_file
    sample.sistr.output_dir = os.path.join(
        sample.general.output_directory,
        "sistr",
    )
    sample.sistr.tmp_dir = os.path.join(
        sample.sistr.output_dir,
        "tmp",
    )
    os.makedirs(sample.sistr.tmp_dir, exist_ok=True)

    sample.sistr.json_output = os.path.join(
        sample.sistr.output_dir,
        f"{sample.name}.json",
    )
    sample.sistr.report = os.path.join(
        sample.sistr.output_dir,
        f"{sample.name}.tsv",
    )
    sample.sistr.status = "prepared"


def _run_sistr_command(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Run SISTR unless the expected JSON result already exists."""
    if os.path.isfile(sample.sistr.json_output):
        logger.info(
            "Reusing existing SISTR result for sample %s: %s",
            sample.name,
            sample.sistr.json_output,
        )
        return

    command = sample.commands.sistr
    command_text = " ".join(command)
    logger.debug(
        "SISTR command for sample %s: %s",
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
        program="sistr",
        sample=sample,
    )

    if not os.path.isfile(sample.sistr.json_output):
        raise FileNotFoundError(
            "SISTR completed without producing the expected JSON output: "
            f"{sample.sistr.json_output}"
        )


def _load_sistr_result(*, json_output: str) -> dict[str, Any]:
    """Load and validate the first result object from SISTR JSON output."""
    with open(json_output, "r", encoding="utf-8") as json_handle:
        data = json.load(json_handle)

    if isinstance(data, list):
        if not data:
            raise ValueError(
                f"SISTR JSON output contains no result objects: {json_output}"
            )
        result = data[0]
    elif isinstance(data, dict):
        result = data
    else:
        raise TypeError(
            "SISTR JSON output must be a list or dictionary; observed "
            f"{type(data).__name__}."
        )

    if not isinstance(result, dict):
        raise TypeError(
            "The first SISTR JSON result is not an object: "
            f"{type(result).__name__}."
        )

    return result


def _store_result(
    *,
    result: dict[str, Any],
    sample: CustomBox,
) -> list[str]:
    """Store SISTR fields in sample metadata and create a report row."""
    sample.sistr.json_data = result
    row: list[str] = []

    for header in SISTR_HEADERS:
        value = _normalize_result_value(
            result.get(header, "NA")
        )

        # The input JSON genome field is not always the pipeline sample name.
        # Preserve the original value separately while ensuring that reports
        # can be joined reliably by sample name.
        if header == "genome":
            sample.sistr.sistr_genome = value
            value = sample.name

        setattr(sample.sistr, header, value)
        row.append(value)

    return row


def _normalize_result_value(value: Any) -> str:
    """Convert a SISTR JSON field to a deterministic TSV-safe string."""
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return str(value)
    if isinstance(value, (dict, list, tuple, set)):
        return json.dumps(
            value,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
        )

    normalized = str(value).replace("\t", " ").replace("\r", " ")
    normalized = normalized.replace("\n", " ")
    return normalized if normalized else "NA"


def _write_sample_report(
    *,
    report: str,
    row: list[str],
) -> None:
    """Write one sample-specific SISTR TSV report."""
    with open(report, "w", encoding="utf-8") as report_handle:
        report_handle.write("\t".join(SISTR_HEADERS) + "\n")
        report_handle.write("\t".join(row) + "\n")


def _write_combined_report(
    *,
    report: str,
    rows: list[list[str]],
) -> None:
    """Write the run-level SISTR TSV report."""
    with open(report, "w", encoding="utf-8") as report_handle:
        report_handle.write("\t".join(SISTR_HEADERS) + "\n")
        for row in rows:
            report_handle.write("\t".join(row) + "\n")


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract the sample reference genus using current and legacy fields."""
    if hasattr(sample, "general"):
        for attribute in ("reference_genus", "referencegenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()

        # Retain the legacy fallback only when the primary taxonomy field is
        # unavailable. This does not override a non-Salmonella reference genus.
        for attribute in ("closest_refseq_genus", "closestrefseqgenus"):
            value = getattr(sample.general, attribute, "")
            if value:
                return str(value).strip()

    return str(
        getattr(sample, "general_reference_genus", "") or ""
    ).strip()


def _find_assembly_file(*, sample: CustomBox) -> str | None:
    """Locate a valid sample assembly from current and legacy metadata.

    Explicit metadata paths are preferred. A conservative filesystem fallback
    is used only when exactly one assembly-like FASTA exists beneath the sample
    output directory.
    """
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
            and f"{os.sep}sistr{os.sep}" not in str(path)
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


def _skip_sample(
    *,
    logger: logging.Logger,
    reason: str,
    sample: CustomBox,
) -> None:
    """Record that SISTR was intentionally skipped for a sample."""
    logger.info(
        "Skipping SISTR for sample %s: %s",
        sample.name,
        reason,
    )
    if not sample.key_exists("sistr"):
        sample.sistr = CustomBox()
    sample.sistr.status = "skipped"
    sample.sistr.reason = reason


__all__ = ["sistr"]
