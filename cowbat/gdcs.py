#!/usr/bin/env python3

"""Calculate gene-detection completeness summaries for typing analyses.

GDCS summarizes the number of detected loci for MLST, rMLST, and cgMLST and
writes a run-level ``gdcs.tsv`` report. The implementation supports both newer
COWBAT metadata and the legacy metadata fields used by the original GDCS
class.

The genus-specific GDCS database root is resolved from either of these layouts::

    <reference_file_path>/GDCS/<Genus>/
    <reference_file_path>/GDCS/GDCS/<Genus>/

The database is used to determine expected locus totals when analysis metadata
does not already provide them. No sequence mapping is performed here; GDCS is
a post-analysis completeness summary.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
import logging
import os
from pathlib import Path
from typing import Any

from Bio import SeqIO
from olctools.accessoryFunctions.metadata import CustomBox


ANALYSES = ("mlst", "rmlst", "cgmlst")
FASTA_EXTENSIONS = {".fa", ".fas", ".fasta", ".fna", ".fsa", ".tfa"}
REPORT_HEADERS = (
    "Strain",
    "Genus",
    "TotalCore",
    "MLST_genes",
    "rMLST_genes",
    "cgMLST_genes",
)


def gdcs(
    *,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
) -> list[CustomBox]:
    """Calculate per-sample gene completeness and write ``gdcs.tsv``.

    Args:
        logger: Pipeline logger.
        metadata: Sample metadata objects populated by typing analyses.
        reference_file_path: Root database directory.
        report_path: Run-level report directory.

    Returns:
        Updated sample metadata.

    Raises:
        FileNotFoundError: If neither supported GDCS database layout exists.
    """
    os.makedirs(report_path, exist_ok=True)
    database_root = _resolve_database_root(
        reference_file_path=reference_file_path
    )
    genus_directories = _discover_genus_directories(
        database_root=database_root
    )

    report = os.path.join(report_path, "gdcs.tsv")
    rows: list[list[str]] = []

    for sample in metadata:
        try:
            row = _process_sample(
                genus_directories=genus_directories,
                logger=logger,
                sample=sample,
            )
            rows.append(row)
        except (OSError, TypeError, ValueError) as exc:
            logger.exception(
                "GDCS calculation failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("gdcs"):
                sample.gdcs = CustomBox()
            sample.gdcs.status = "failed"
            sample.gdcs.error = str(exc)
            rows.append(
                [sample.name, _get_reference_genus(sample=sample) or "ND",
                 "0/0", "0/0", "0/0", "0/0"]
            )

    _write_report(report=report, rows=rows)
    return metadata


def _process_sample(
    *,
    genus_directories: dict[str, str],
    logger: logging.Logger,
    sample: CustomBox,
) -> list[str]:
    """Calculate GDCS values for one sample."""
    if not sample.key_exists("gdcs"):
        sample.gdcs = CustomBox()

    genus = _get_reference_genus(sample=sample) or "ND"
    genus_database = genus_directories.get(genus.casefold())
    database_totals = (
        _get_database_totals(genus_path=genus_database)
        if genus_database is not None
        else {}
    )

    total_present = 0
    total_expected = 0
    analysis_results: dict[str, tuple[int, int]] = {}

    for analysis in ANALYSES:
        analysis_metadata = getattr(sample, analysis, None)
        present, expected = _calculate_analysis_tally(
            analysis_metadata=analysis_metadata,
            database_total=database_totals.get(analysis),
        )
        analysis_results[analysis] = (present, expected)
        setattr(sample.gdcs, f"{analysis}_genes_present", present)
        setattr(sample.gdcs, f"{analysis}_genes_total", expected)

        # Preserve legacy behavior: cgMLST is reported separately but is not
        # included in the TotalCore MLST+rMLST value.
        if analysis != "cgmlst":
            total_present += present
            total_expected += expected

    sample.gdcs.core_results = f"{total_present}/{total_expected}"
    sample.gdcs.coreresults = sample.gdcs.core_results
    sample.gdcs.database_root = (
        os.path.dirname(genus_database) if genus_database else ""
    )
    sample.gdcs.genus_database = genus_database or ""
    sample.gdcs.status = "complete"
    sample.gdcs.error = ""

    logger.info(
        "GDCS result for sample %s: TotalCore=%s; MLST=%d/%d; "
        "rMLST=%d/%d; cgMLST=%d/%d",
        sample.name,
        sample.gdcs.core_results,
        *analysis_results["mlst"],
        *analysis_results["rmlst"],
        *analysis_results["cgmlst"],
    )

    return [
        sample.name,
        genus,
        sample.gdcs.core_results,
        _format_tally(analysis_results["mlst"]),
        _format_tally(analysis_results["rmlst"]),
        _format_tally(analysis_results["cgmlst"]),
    ]


def _calculate_analysis_tally(
    *,
    analysis_metadata: Any,
    database_total: int | None,
) -> tuple[int, int]:
    """Calculate detected and expected loci for one analysis.

    New metadata fields are preferred. Legacy ``combined_metadata_results``
    and ``mismatchestosequencetype`` fields are supported as a fallback.
    """
    if analysis_metadata is None:
        return 0, database_total or 0

    allele_calls = _get_value(analysis_metadata, "allele_calls")
    if isinstance(allele_calls, Mapping):
        expected = len(allele_calls)
        present = sum(
            1
            for value in allele_calls.values()
            if _has_unambiguous_call(value=value)
        )
        return present, expected

    loci = _get_value(analysis_metadata, "loci")
    results = _get_value(analysis_metadata, "results")
    if _is_non_string_iterable(loci):
        locus_list = list(loci)
        expected = len(locus_list)
        present = _count_present_from_results(
            loci=locus_list,
            results=results,
        )
        return present, expected

    combined_results = _get_value(
        analysis_metadata,
        "combined_metadata_results",
    )
    if _is_non_string_iterable(combined_results) or isinstance(
        combined_results, Mapping
    ):
        expected = len(combined_results)
        present = expected
        present, expected = _apply_legacy_mismatches(
            analysis_metadata=analysis_metadata,
            present=present,
            expected=expected,
        )
        return max(present, 0), max(expected, 0)

    explicit_present = _first_integer(
        analysis_metadata,
        (
            "genes_present",
            "loci_present",
            "called_loci",
            "num_loci_found",
            "number_loci_found",
        ),
    )
    explicit_total = _first_integer(
        analysis_metadata,
        (
            "genes_total",
            "total_loci",
            "loci_total",
            "num_loci",
            "number_loci",
        ),
    )
    if explicit_present is not None or explicit_total is not None:
        expected = explicit_total if explicit_total is not None else database_total
        present = explicit_present if explicit_present is not None else 0
        return present, expected or 0

    return 0, database_total or 0


def _has_unambiguous_call(*, value: Any) -> bool:
    """Return whether an allele-call field represents one detected locus."""
    if value is None:
        return False
    if isinstance(value, str):
        normalized = value.strip().casefold()
        return normalized not in {"", "na", "nd", "n", "none", "-"}
    if isinstance(value, Mapping):
        return len(value) == 1
    if _is_non_string_iterable(value):
        return len(list(value)) == 1
    return True


def _count_present_from_results(*, loci: list[Any], results: Any) -> int:
    """Count loci represented by newer analysis result structures."""
    if not isinstance(results, Mapping):
        return 0
    present = 0
    for locus in loci:
        value = results.get(locus)
        if isinstance(value, Mapping):
            if value:
                present += 1
        elif _has_unambiguous_call(value=value):
            present += 1
    return present


def _apply_legacy_mismatches(
    *,
    analysis_metadata: Any,
    present: int,
    expected: int,
) -> tuple[int, int]:
    """Apply the legacy missing-locus semantics to initial locus totals."""
    mismatches = _get_value(
        analysis_metadata,
        "mismatchestosequencetype",
    )
    if mismatches is None:
        mismatches = _get_value(
            analysis_metadata,
            "mismatches_to_sequence_type",
        )
    if not _is_non_string_iterable(mismatches):
        return present, expected

    counted_genes: set[str] = set()
    for mismatch in mismatches:
        if not isinstance(mismatch, Mapping):
            continue
        for gene, allele_value in mismatch.items():
            gene_name = str(gene)
            if gene_name in counted_genes:
                continue
            counted_genes.add(gene_name)
            allele = str(allele_value).strip()

            # Missing from both sample and profile: exclude from denominator.
            if allele == "NA (N)":
                present -= 1
                expected -= 1
            # Missing from sample but present in profile: retain denominator.
            elif "NA (" in allele:
                present -= 1

    return present, expected


def _resolve_database_root(*, reference_file_path: str) -> str:
    """Resolve either supported GDCS directory layout.

    Preferred layout::

        <reference_file_path>/GDCS/<Genus>

    Legacy nested layout::

        <reference_file_path>/GDCS/GDCS/<Genus>
    """
    outer = os.path.join(reference_file_path, "GDCS")
    nested = os.path.join(outer, "GDCS")

    outer_has_genera = _contains_genus_directories(path=outer)
    nested_has_genera = _contains_genus_directories(path=nested)

    if outer_has_genera:
        return outer
    if nested_has_genera:
        return nested

    raise FileNotFoundError(
        "No GDCS genus database directories were found. Checked: "
        f"{outer} and {nested}"
    )


def _contains_genus_directories(*, path: str) -> bool:
    """Return whether a directory contains apparent genus subdirectories."""
    if not os.path.isdir(path):
        return False
    return any(
        entry.is_dir() and entry.name.casefold() != "gdcs"
        for entry in os.scandir(path)
    )


def _discover_genus_directories(
    *,
    database_root: str,
) -> dict[str, str]:
    """Map lowercase genus names to their database directory paths."""
    return {
        entry.name.casefold(): entry.path
        for entry in os.scandir(database_root)
        if entry.is_dir()
    }


def _get_database_totals(*, genus_path: str) -> dict[str, int]:
    """Infer expected analysis locus totals from a genus GDCS directory.

    The function supports analysis-named subdirectories, analysis-named FASTA
    files, and individual target FASTAs whose filenames begin with ``mlst``,
    ``rmlst``, or ``cgmlst``. Database totals are used only when analysis
    metadata does not already expose a locus total.
    """
    totals: dict[str, int] = {}
    for analysis in ANALYSES:
        analysis_dir = _find_case_insensitive_directory(
            parent=genus_path,
            name=analysis,
        )
        if analysis_dir is not None:
            total = _count_loci_in_path(path=analysis_dir)
            if total:
                totals[analysis] = total
                continue

        analysis_file = _find_case_insensitive_fasta(
            parent=genus_path,
            stem=analysis,
        )
        if analysis_file is not None:
            total = _count_fasta_records(path=analysis_file)
            if total:
                totals[analysis] = total
                continue

        prefixed_files = [
            entry.path
            for entry in os.scandir(genus_path)
            if entry.is_file()
            and Path(entry.name).suffix.casefold() in FASTA_EXTENSIONS
            and Path(entry.name).stem.casefold().startswith(
                f"{analysis}_"
            )
        ]
        if prefixed_files:
            totals[analysis] = len(prefixed_files)

    return totals


def _find_case_insensitive_directory(
    *,
    parent: str,
    name: str,
) -> str | None:
    """Locate a case-insensitive child directory."""
    for entry in os.scandir(parent):
        if entry.is_dir() and entry.name.casefold() == name.casefold():
            return entry.path
    return None


def _find_case_insensitive_fasta(
    *,
    parent: str,
    stem: str,
) -> str | None:
    """Locate a case-insensitive analysis-named FASTA file."""
    for entry in os.scandir(parent):
        path = Path(entry.name)
        if (
            entry.is_file()
            and path.suffix.casefold() in FASTA_EXTENSIONS
            and path.stem.casefold() == stem.casefold()
        ):
            return entry.path
    return None


def _count_loci_in_path(*, path: str) -> int:
    """Count expected loci represented by FASTA files under a path."""
    fasta_files = sorted(
        candidate
        for candidate in Path(path).rglob("*")
        if candidate.is_file()
        and candidate.suffix.casefold() in FASTA_EXTENSIONS
    )
    if not fasta_files:
        return 0
    if len(fasta_files) == 1:
        return _count_fasta_records(path=str(fasta_files[0]))
    return len(fasta_files)


def _count_fasta_records(*, path: str) -> int:
    """Count FASTA records in a database file."""
    return sum(1 for _ in SeqIO.parse(path, "fasta"))


def _first_integer(
    metadata_object: Any,
    attributes: tuple[str, ...],
) -> int | None:
    """Return the first integer-like metadata value from candidate fields."""
    for attribute in attributes:
        value = _get_value(metadata_object, attribute)
        if value is None:
            continue
        try:
            return int(value)
        except (TypeError, ValueError):
            continue
    return None


def _get_value(metadata_object: Any, key: str) -> Any:
    """Read a value from object-style or mapping-style metadata."""
    if metadata_object is None:
        return None
    if isinstance(metadata_object, Mapping):
        return metadata_object.get(key)
    return getattr(metadata_object, key, None)


def _is_non_string_iterable(value: Any) -> bool:
    """Return whether a value is an iterable other than text or a mapping."""
    return (
        isinstance(value, Iterable)
        and not isinstance(value, (str, bytes, Mapping))
    )


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract a reference genus using current and legacy metadata fields."""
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


def _format_tally(tally: tuple[int, int]) -> str:
    """Format a ``(present, expected)`` tally."""
    return f"{tally[0]}/{tally[1]}"


def _write_report(
    *,
    report: str,
    rows: list[list[str]],
) -> None:
    """Write the run-level tab-delimited GDCS report."""
    with open(report, "w", encoding="utf-8") as report_handle:
        report_handle.write("\t".join(REPORT_HEADERS) + "\n")
        for row in rows:
            report_handle.write("\t".join(row) + "\n")


__all__ = ["gdcs"]
