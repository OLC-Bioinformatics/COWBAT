#!/usr/bin/env python3

"""Map genus-specific diagnostic targets to corrected paired-end reads.

Expected database layout::

    <reference_file_path>/GeneSeekr/<Genus>/*.fasta

Top-level FASTA files in each genus directory are normalized into a generated
``combined_targets.fasta`` and indexed with KMA. Files below an ``Important``
directory are ignored because only top-level genus FASTA files are discovered.

The module creates three kinds of run-level reports:

``geneseekr_details.tsv``
    Detailed positive and negative results, one row per target gene and best
    target hit.

``geneseekr_<genus>.tsv``
    One row per strain for that genus, with one ``+``/``-`` column per target.

``geneseekr.tsv``
    A multi-scheme report containing a genus-specific header followed by a
    data row for each strain. Repeated headers are intentional because genera
    have different target sets.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
import re
import shlex
from typing import Any

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.methods import write_to_log_files


FASTA_EXTENSIONS = (".fasta", ".fas", ".fa", ".fna", ".fsa", ".tfa")
GENERATED_FASTA_NAMES = {"combined_targets.fasta"}


def geneseekr(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    identity_cutoff: float = 70.0,
    coverage_cutoff: float = 70.0,
    target_root_name: str = "GeneSeekr",
) -> list[CustomBox]:
    """Map genus-specific targets to samples with KMA.

    Args:
        log_file: Main pipeline log file.
        logger: Pipeline logger.
        metadata: Sample metadata objects.
        reference_file_path: Root database directory.
        report_path: Run-level report directory.
        threads: KMA thread count.
        identity_cutoff: Minimum template identity percentage.
        coverage_cutoff: Minimum template coverage percentage.
        target_root_name: Genus-target directory below the database root.

    Returns:
        Updated sample metadata.
    """
    if threads < 1:
        raise ValueError(f"Threads must be at least one; received {threads}.")
    _validate_percentage(name="identity_cutoff", value=identity_cutoff)
    _validate_percentage(name="coverage_cutoff", value=coverage_cutoff)

    os.makedirs(report_path, exist_ok=True)
    report_files = {
        "details": os.path.join(report_path, "geneseekr_details.tsv"),
        "combined": os.path.join(report_path, "geneseekr.tsv"),
    }
    _remove_previous_reports(report_path=report_path)

    target_root = os.path.join(reference_file_path, target_root_name)
    if not os.path.isdir(target_root):
        raise FileNotFoundError(
            f"Genus-specific target root does not exist: {target_root}"
        )

    genus_directories = _discover_genus_directories(target_root=target_root)
    if not genus_directories:
        raise FileNotFoundError(
            f"No genus-specific target directories were found in {target_root}"
        )

    required_genera = _get_required_genera(
        genus_directories=genus_directories,
        metadata=metadata,
    )
    logger.info(
        "GeneSeekr target databases required for this run: %s",
        ", ".join(sorted(required_genera.values())) or "none",
    )

    prepared_databases: dict[str, dict[str, Any]] = {}
    database_errors: dict[str, str] = {}
    for genus_key, genus_name in required_genera.items():
        genus_path = os.path.join(target_root, genus_name)
        try:
            prepared_databases[genus_key] = _ensure_genus_database(
                genus_path=genus_path,
                logger=logger,
            )
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            database_errors[genus_key] = str(exc)
            logger.exception(
                "Could not prepare GeneSeekr targets for genus %s",
                genus_name,
            )

    genus_rows: dict[str, list[tuple[str, dict[str, str]]]] = {}
    genus_targets: dict[str, list[str]] = {}

    for sample in metadata:
        try:
            result = _process_sample(
                coverage_cutoff=coverage_cutoff,
                database_errors=database_errors,
                genus_directories=genus_directories,
                identity_cutoff=identity_cutoff,
                log_file=log_file,
                logger=logger,
                prepared_databases=prepared_databases,
                sample=sample,
                threads=threads,
            )
            if result is None:
                continue

            genus_name, target_names, presence = result
            genus_key = genus_name.casefold()
            genus_targets[genus_key] = target_names
            genus_rows.setdefault(genus_key, []).append((sample.name, presence))

            _append_details_report(
                report=report_files["details"],
                sample=sample,
            )
            _append_combined_presence_report(
                report=report_files["combined"],
                sample=sample,
                target_names=target_names,
                presence=presence,
            )
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            logger.exception(
                "GeneSeekr target mapping failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("geneseekr"):
                sample.geneseekr = CustomBox()
            sample.geneseekr.status = "failed"
            sample.geneseekr.error = str(exc)

    _write_genus_presence_reports(
        genus_directories=genus_directories,
        genus_rows=genus_rows,
        genus_targets=genus_targets,
        report_path=report_path,
    )

    return metadata


def _process_sample(
    *,
    coverage_cutoff: float,
    database_errors: dict[str, str],
    genus_directories: dict[str, str],
    identity_cutoff: float,
    log_file: str,
    logger: logging.Logger,
    prepared_databases: dict[str, dict[str, Any]],
    sample: CustomBox,
    threads: int,
) -> tuple[str, list[str], dict[str, str]] | None:
    """Map one sample and return its genus target presence calls."""
    reference_genus = _get_reference_genus(sample=sample)
    if not reference_genus:
        _skip_sample(
            logger=logger,
            reason="No reference genus was available.",
            sample=sample,
        )
        return None

    genus_key = reference_genus.casefold()
    database_genus = genus_directories.get(genus_key)
    if database_genus is None:
        _skip_sample(
            logger=logger,
            reason=(
                "No genus-specific target database is available for "
                f"{reference_genus}."
            ),
            sample=sample,
        )
        return None

    reads = list(
        getattr(sample.general, "trimmed_corrected_fastq_files", [])
    )
    if len(reads) < 2:
        _skip_sample(
            logger=logger,
            reason=(
                "GeneSeekr expects paired-end corrected reads; "
                f"{len(reads)} read file(s) were available."
            ),
            sample=sample,
        )
        return None

    if genus_key in database_errors:
        raise RuntimeError(database_errors[genus_key])
    if genus_key not in prepared_databases:
        raise RuntimeError(
            f"Target database was not prepared for genus {database_genus}."
        )

    database = prepared_databases[genus_key]
    _set_metadata_attributes(
        database=database,
        database_genus=database_genus,
        sample=sample,
    )

    sample.commands.geneseekr = [
        "kma",
        "-ipe",
        *reads[:2],
        "-o",
        sample.geneseekr.output_prefix,
        "-t_db",
        sample.geneseekr.kma_database,
        "-t",
        str(threads),
        "-ID",
        str(identity_cutoff),
        "-ConClave",
        "2",
        "-mem_mode",
        "-ex_mode",
        "-a",
    ]

    _run_kma_command(
        log_file=log_file,
        logger=logger,
        sample=sample,
    )
    _parse_results(
        coverage_cutoff=coverage_cutoff,
        identity_cutoff=identity_cutoff,
        logger=logger,
        sample=sample,
    )
    _write_sample_details_report(sample=sample)

    target_names = list(sample.geneseekr.target_names)
    presence = {
        target: (
            "+" if sample.geneseekr.best_hits.get(target, []) else "-"
        )
        for target in target_names
    }
    sample.geneseekr.presence = presence
    sample.geneseekr.status = "complete"
    sample.geneseekr.error = ""

    return database_genus, target_names, presence


def _ensure_genus_database(
    *,
    genus_path: str,
    logger: logging.Logger,
) -> dict[str, Any]:
    """Create a normalized combined FASTA and KMA index when required."""
    source_files = _find_source_fastas(genus_path=genus_path)
    if not source_files:
        raise FileNotFoundError(
            f"No target FASTA files were found in {genus_path}"
        )

    combined_fasta = os.path.join(genus_path, "combined_targets.fasta")
    manifest = os.path.join(genus_path, "combined_targets_manifest.tsv")
    index_prefix = os.path.join(genus_path, "combined_targets")

    source_mtime = max(os.path.getmtime(path) for path in source_files)
    rebuild_fasta = (
        not os.path.isfile(combined_fasta)
        or not os.path.isfile(manifest)
        or os.path.getmtime(combined_fasta) < source_mtime
        or os.path.getmtime(manifest) < source_mtime
    )

    if rebuild_fasta:
        target_names = _write_combined_targets(
            combined_fasta=combined_fasta,
            manifest=manifest,
            source_files=source_files,
        )
    else:
        target_names = _read_manifest_target_names(manifest=manifest)

    index_outputs = [
        f"{index_prefix}.name",
        f"{index_prefix}.comp.b",
        f"{index_prefix}.length.b",
        f"{index_prefix}.seq.b",
    ]
    rebuild_index = (
        rebuild_fasta
        or any(not os.path.isfile(path) for path in index_outputs)
        or any(
            os.path.getmtime(path) < os.path.getmtime(combined_fasta)
            for path in index_outputs
            if os.path.isfile(path)
        )
    )

    if rebuild_index:
        command = [
            "kma",
            "index",
            "-i",
            combined_fasta,
            "-o",
            index_prefix,
        ]
        logger.info(
            "Creating genus-specific target KMA index: %s",
            " ".join(command),
        )
        run_subprocess(command=shlex.join(command))

    if not os.path.isfile(f"{index_prefix}.name"):
        raise RuntimeError(
            f"KMA index was not created: {index_prefix}.name"
        )

    return {
        "combined_fasta": combined_fasta,
        "target_names": target_names,
        "index_prefix": index_prefix,
        "manifest": manifest,
        "source_files": source_files,
    }


def _find_source_fastas(*, genus_path: str) -> list[str]:
    """Find top-level source FASTAs, excluding generated combined targets."""
    files = []
    for entry in os.scandir(genus_path):
        if not entry.is_file():
            continue
        if entry.name in GENERATED_FASTA_NAMES:
            continue
        if os.path.splitext(entry.name)[1].casefold() in FASTA_EXTENSIONS:
            files.append(entry.path)
    return sorted(files)


def _write_combined_targets(
    *,
    combined_fasta: str,
    manifest: str,
    source_files: list[str],
) -> list[str]:
    """Normalize target IDs and write the combined FASTA and manifest."""
    combined_records: list[SeqRecord] = []
    manifest_rows = [
        "NormalizedTarget\tTarget\tSourceFile\tOriginalID\tOriginalDescription"
    ]
    used_ids: set[str] = set()
    target_names: list[str] = []

    for source_file in source_files:
        target_name = _sanitize_identifier(
            os.path.splitext(os.path.basename(source_file))[0]
        )
        if not target_name:
            raise ValueError(
                f"Could not derive a target name from {source_file}"
            )
        if target_name not in target_names:
            target_names.append(target_name)

        records = list(SeqIO.parse(source_file, "fasta"))
        if not records:
            raise ValueError(f"Target FASTA is empty: {source_file}")

        for record_number, record in enumerate(records, start=1):
            original_id = record.id or str(record_number)
            variant = _derive_variant_component(
                original_id=original_id,
                record_number=record_number,
                target_name=target_name,
            )
            normalized_id = _make_unique_identifier(
                identifier=f"{target_name}_{variant}",
                used_ids=used_ids,
            )
            used_ids.add(normalized_id)

            combined_records.append(
                SeqRecord(
                    record.seq,
                    id=normalized_id,
                    name=normalized_id,
                    description="",
                )
            )
            manifest_rows.append(
                "\t".join(
                    [
                        normalized_id,
                        target_name,
                        os.path.basename(source_file),
                        original_id,
                        record.description.replace("\t", " "),
                    ]
                )
            )

    SeqIO.write(combined_records, combined_fasta, "fasta")
    Path(manifest).write_text(
        "\n".join(manifest_rows) + "\n",
        encoding="utf-8",
    )
    return target_names


def _derive_variant_component(
    *,
    original_id: str,
    record_number: int,
    target_name: str,
) -> str:
    """Derive a stable variant component from an original FASTA ID."""
    identifier = _sanitize_identifier(original_id)
    prefix = f"{target_name}_"
    if identifier.casefold().startswith(prefix.casefold()):
        identifier = identifier[len(prefix):]
    elif identifier.casefold() == target_name.casefold():
        identifier = str(record_number)
    return identifier or str(record_number)


def _sanitize_identifier(value: str) -> str:
    """Normalize an identifier to letters, digits, dots, underscores, dashes."""
    value = value.strip().replace("|", "-")
    value = re.sub(r"[^A-Za-z0-9._-]+", "-", value)
    return value.strip("-._")


def _make_unique_identifier(*, identifier: str, used_ids: set[str]) -> str:
    """Make a generated target ID unique within the combined FASTA."""
    if identifier not in used_ids:
        return identifier
    counter = 2
    while f"{identifier}-dup{counter}" in used_ids:
        counter += 1
    return f"{identifier}-dup{counter}"


def _read_manifest_target_names(*, manifest: str) -> list[str]:
    """Read ordered report target names from an existing manifest."""
    target_names = []
    with open(manifest, "r", encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[1] not in target_names:
                target_names.append(fields[1])
    return target_names


def _set_metadata_attributes(
    *,
    database: dict[str, Any],
    database_genus: str,
    sample: CustomBox,
) -> None:
    """Create per-sample GeneSeekr metadata attributes."""
    if not sample.key_exists("geneseekr"):
        sample.geneseekr = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.geneseekr.database_genus = database_genus
    sample.geneseekr.combined_fasta = database["combined_fasta"]
    sample.geneseekr.database_manifest = database["manifest"]
    sample.geneseekr.target_names = list(database["target_names"])
    sample.geneseekr.kma_database = database["index_prefix"]
    sample.geneseekr.output_dir = os.path.join(
        sample.general.output_directory,
        "geneseekr",
    )
    os.makedirs(sample.geneseekr.output_dir, exist_ok=True)
    sample.geneseekr.output_prefix = os.path.join(
        sample.geneseekr.output_dir,
        "geneseekr",
    )
    sample.geneseekr.report = f"{sample.geneseekr.output_prefix}.res"
    sample.geneseekr.sample_details_report = os.path.join(
        sample.geneseekr.output_dir,
        "geneseekr_details.tsv",
    )
    sample.geneseekr.status = "prepared"


def _run_kma_command(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Run KMA unless the expected result already exists."""
    if os.path.isfile(sample.geneseekr.report):
        logger.info(
            "Reusing existing GeneSeekr result for sample %s: %s",
            sample.name,
            sample.geneseekr.report,
        )
        return

    command = sample.commands.geneseekr
    out, err = run_subprocess(command=shlex.join(command))
    write_to_log_files(
        command=" ".join(command),
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="geneseekr",
        sample=sample,
    )
    if not os.path.isfile(sample.geneseekr.report):
        raise FileNotFoundError(
            "KMA completed without producing the expected result: "
            f"{sample.geneseekr.report}"
        )


def _parse_results(
    *,
    coverage_cutoff: float,
    identity_cutoff: float,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Parse passing KMA templates and choose the best hit per target."""
    target_names = set(sample.geneseekr.target_names)
    passing_hits: list[dict[str, Any]] = []

    with open(sample.geneseekr.report, "r", encoding="utf-8") as handle:
        if not next(handle, ""):
            raise ValueError(f"Empty KMA result: {sample.geneseekr.report}")

        for line_number, line in enumerate(handle, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                logger.warning(
                    "Skipping malformed GeneSeekr row %d for sample %s",
                    line_number,
                    sample.name,
                )
                continue

            template = fields[0].strip().lstrip("#").strip()
            target_name = _split_template_target(
                target_names=target_names,
                template=template,
            )
            if target_name is None:
                logger.warning(
                    "Could not assign GeneSeekr template %s to a target",
                    template,
                )
                continue

            try:
                score = float(fields[1])
                template_length = int(fields[3])
                identity = float(fields[4])
                coverage = float(fields[5])
                query_identity = float(fields[6])
                query_coverage = float(fields[7])
                depth = float(fields[8])
                p_value = float(fields[10])
            except ValueError:
                continue

            if identity < identity_cutoff or coverage < coverage_cutoff:
                continue

            passing_hits.append(
                {
                    "target_name": target_name,
                    "template": template,
                    "score": score,
                    "template_length": template_length,
                    "identity": identity,
                    "coverage": coverage,
                    "query_identity": query_identity,
                    "query_coverage": query_coverage,
                    "depth": depth,
                    "p_value": p_value,
                }
            )

    best_hits: dict[str, list[dict[str, Any]]] = {}
    for target_name in sample.geneseekr.target_names:
        target_hits = [
            hit
            for hit in passing_hits
            if hit["target_name"] == target_name
        ]
        if not target_hits:
            best_hits[target_name] = []
            continue

        target_hits.sort(key=_hit_sort_key, reverse=True)
        best_key = _hit_sort_key(target_hits[0])
        best_hits[target_name] = [
            hit for hit in target_hits if _hit_sort_key(hit) == best_key
        ]

    sample.geneseekr.passing_hits = passing_hits
    sample.geneseekr.best_hits = best_hits


def _hit_sort_key(hit: dict[str, Any]) -> tuple[float, float, float, float]:
    """Return the target-hit ranking key."""
    return (
        hit["identity"],
        hit["coverage"],
        hit["score"],
        hit["depth"],
    )


def _split_template_target(
    *,
    target_names: set[str],
    template: str,
) -> str | None:
    """Identify the target using the longest known ``target_`` prefix."""
    template_key = template.casefold()
    for target_name in sorted(target_names, key=len, reverse=True):
        if template_key.startswith(f"{target_name.casefold()}_"):
            return target_name
    return None


def _write_sample_details_report(*, sample: CustomBox) -> None:
    """Write a detailed result file in the sample GeneSeekr directory."""
    header = _details_header()
    with open(
        sample.geneseekr.sample_details_report,
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write("\t".join(header) + "\n")
        for row in _details_rows(sample=sample):
            handle.write("\t".join(row) + "\n")


def _append_details_report(*, report: str, sample: CustomBox) -> None:
    """Append detailed calls to the run-level details report."""
    exists = os.path.isfile(report)
    with open(report, "a", encoding="utf-8") as handle:
        if not exists:
            handle.write("\t".join(_details_header()) + "\n")
        for row in _details_rows(sample=sample):
            handle.write("\t".join(row) + "\n")


def _details_header() -> list[str]:
    """Return the detailed report header."""
    return [
        "Strain",
        "Genus",
        "Target",
        "Status",
        "Template",
        "Identity",
        "Coverage",
        "Depth",
        "Score",
        "PValue",
    ]


def _details_rows(*, sample: CustomBox) -> list[list[str]]:
    """Return detailed positive and negative rows for one sample."""
    rows = []
    for target_name in sample.geneseekr.target_names:
        hits = sample.geneseekr.best_hits.get(target_name, [])
        if not hits:
            rows.append(
                [
                    sample.name,
                    sample.geneseekr.database_genus,
                    target_name,
                    "negative",
                    "NA",
                    "0.00",
                    "0.00",
                    "0.00",
                    "0",
                    "NA",
                ]
            )
            continue

        for hit in hits:
            rows.append(
                [
                    sample.name,
                    sample.geneseekr.database_genus,
                    target_name,
                    "positive",
                    str(hit["template"]),
                    f'{hit["identity"]:.2f}',
                    f'{hit["coverage"]:.2f}',
                    f'{hit["depth"]:.2f}',
                    f'{hit["score"]:.0f}',
                    f'{hit["p_value"]:.3g}',
                ]
            )
    return rows


def _append_combined_presence_report(
    *,
    report: str,
    sample: CustomBox,
    target_names: list[str],
    presence: dict[str, str],
) -> None:
    """Append a genus-specific header and one presence row to geneseekr.tsv."""
    header = ["Strain", "Genus", *target_names]
    row = [
        sample.name,
        sample.geneseekr.database_genus,
        *[presence[target] for target in target_names],
    ]
    with open(report, "a", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        handle.write("\t".join(row) + "\n")


def _write_genus_presence_reports(
    *,
    genus_directories: dict[str, str],
    genus_rows: dict[str, list[tuple[str, dict[str, str]]]],
    genus_targets: dict[str, list[str]],
    report_path: str,
) -> None:
    """Write one matrix-style ``geneseekr_<genus>.tsv`` report per genus."""
    for genus_key, rows in genus_rows.items():
        genus_name = genus_directories[genus_key]
        target_names = genus_targets[genus_key]
        report = os.path.join(
            report_path,
            f"geneseekr_{_filename_component(genus_name)}.tsv",
        )
        with open(report, "w", encoding="utf-8") as handle:
            handle.write("\t".join(["Strain", *target_names]) + "\n")
            for strain, presence in rows:
                handle.write(
                    "\t".join(
                        [strain, *[presence[target] for target in target_names]]
                    ) + "\n"
                )


def _filename_component(value: str) -> str:
    """Normalize a genus name for a report filename."""
    return re.sub(r"[^a-z0-9]+", "_", value.casefold()).strip("_")


def _remove_previous_reports(*, report_path: str) -> None:
    """Remove run-level GeneSeekr reports from a previous run."""
    for entry in os.scandir(report_path):
        if not entry.is_file():
            continue
        if entry.name == "geneseekr.tsv" or (
            entry.name.startswith("geneseekr_")
            and entry.name.endswith(".tsv")
        ):
            os.remove(entry.path)


def _discover_genus_directories(*, target_root: str) -> dict[str, str]:
    """Discover genus directories beneath the target root."""
    with os.scandir(target_root) as entries:
        return {
            entry.name.casefold(): entry.name
            for entry in entries
            if entry.is_dir()
        }


def _get_required_genera(
    *,
    genus_directories: dict[str, str],
    metadata: list[CustomBox],
) -> dict[str, str]:
    """Return supported genus directories required by current samples."""
    required = {}
    for sample in metadata:
        genus = _get_reference_genus(sample=sample)
        if genus and genus.casefold() in genus_directories:
            required[genus.casefold()] = genus_directories[genus.casefold()]
    return required


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract the sample reference genus."""
    if hasattr(sample, "general") and hasattr(
        sample.general,
        "reference_genus",
    ):
        return str(sample.general.reference_genus or "").strip()
    return str(
        getattr(sample, "general_reference_genus", "") or ""
    ).strip()


def _skip_sample(
    *,
    logger: logging.Logger,
    reason: str,
    sample: CustomBox,
) -> None:
    """Record an intentionally skipped sample."""
    logger.info("Skipping GeneSeekr for sample %s: %s", sample.name, reason)
    if not sample.key_exists("geneseekr"):
        sample.geneseekr = CustomBox()
    sample.geneseekr.status = "skipped"
    sample.geneseekr.reason = reason


def _validate_percentage(*, name: str, value: float) -> None:
    """Validate a percentage argument."""
    if value < 0 or value > 100:
        raise ValueError(
            f"{name} must be between 0 and 100; received {value}."
        )


__all__ = ["geneseekr"]
