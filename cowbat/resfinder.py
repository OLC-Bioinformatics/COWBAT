#!/usr/bin/env python3

"""Detect acquired antimicrobial-resistance genes with KMA.

This module is genus agnostic. Corrected paired-end reads are mapped against
``<reference_file_path>/resfinder/combinedtargets.fasta``. The KMA database is
created automatically when it is missing or stale. Passing hits are annotated
with gene, allele, resistance class, and phenotype information derived from
the ResFinder database files.

Run-level outputs:

* ``resfinder.tsv`` - concise per-sample resistance summary.
* ``resfinder_details.tsv`` - one row per retained resistance-gene hit.
* ``resfinder.xlsx`` - formatted detailed report for review.

Sample-level KMA files and a detailed TSV are written beneath the sample's
``resfinder`` output directory.
"""
# Standard library imports
from __future__ import annotations
import csv
from collections import defaultdict
import logging
import os
from pathlib import Path
import shlex
from typing import Any

# Third-party imports
from Bio import SeqIO
import xlsxwriter
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files


FASTA_EXTENSIONS = {".fa", ".fas", ".fasta", ".fna", ".fsa", ".tfa"}
INDEX_SUFFIXES = (".comp.b", ".length.b", ".name", ".seq.b")
DETAIL_HEADERS = (
    "Strain",
    "Gene",
    "Allele",
    "Resistance",
    "Phenotype",
    "Template",
    "PercentIdentity",
    "PercentCovered",
    "Depth",
    "Score",
    "PValue",
)
SUMMARY_HEADERS = (
    "Strain",
    "ResistanceGenes",
    "ResistanceClasses",
    "PredictedPhenotypes",
)


def resfinder(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    identity_cutoff: float = 90.0,
    coverage_cutoff: float = 60.0,
) -> list[CustomBox]:
    """Run genus-agnostic ResFinder target mapping.

    Args:
        log_file: Main pipeline log file.
        logger: Pipeline logger.
        metadata: Sample metadata objects.
        reference_file_path: Root database directory.
        report_path: Run-level report directory.
        threads: KMA thread count.
        identity_cutoff: Minimum KMA template identity percentage.
        coverage_cutoff: Minimum KMA template coverage percentage.

    Returns:
        Updated sample metadata.
    """
    if threads < 1:
        raise ValueError(
            f"ResFinder threads must be at least one; received {threads}."
        )
    _validate_percentage(name="identity_cutoff", value=identity_cutoff)
    _validate_percentage(name="coverage_cutoff", value=coverage_cutoff)

    os.makedirs(report_path, exist_ok=True)
    database_path = _find_database_path(
        reference_file_path=reference_file_path
    )
    database = _prepare_database(
        database_path=database_path,
        logger=logger,
    )

    details_report = os.path.join(report_path, "resfinder_details.tsv")
    summary_report = os.path.join(report_path, "resfinder.tsv")
    workbook_report = os.path.join(report_path, "resfinder.xlsx")
    for report in (details_report, summary_report, workbook_report):
        if os.path.isfile(report):
            os.remove(report)

    detail_rows: list[list[str]] = []
    summary_rows: list[list[str]] = []

    for sample in metadata:
        try:
            sample_details, sample_summary = _process_sample(
                coverage_cutoff=coverage_cutoff,
                database=database,
                identity_cutoff=identity_cutoff,
                log_file=log_file,
                logger=logger,
                sample=sample,
                threads=threads,
            )
            detail_rows.extend(sample_details)
            summary_rows.append(sample_summary)
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            logger.exception(
                "ResFinder analysis failed for sample %s",
                sample.name,
            )
            if not sample.key_exists("resfinder"):
                sample.resfinder = CustomBox()
            sample.resfinder.status = "failed"
            sample.resfinder.error = str(exc)
            summary_rows.append([sample.name, "ND", "ND", "ND"])

    _write_tsv(
        headers=DETAIL_HEADERS,
        report=details_report,
        rows=detail_rows,
    )
    _write_tsv(
        headers=SUMMARY_HEADERS,
        report=summary_report,
        rows=summary_rows,
    )
    _write_workbook(
        logger=logger,
        report=workbook_report,
        rows=detail_rows,
    )

    return metadata


def _process_sample(
    *,
    coverage_cutoff: float,
    database: dict[str, Any],
    identity_cutoff: float,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
    threads: int,
) -> tuple[list[list[str]], list[str]]:
    """Run and parse ResFinder for one sample."""
    reads = list(
        getattr(sample.general, "trimmed_corrected_fastq_files", [])
    )
    if len(reads) < 2:
        _set_skipped(
            reason=(
                "ResFinder expects paired-end corrected reads; "
                f"{len(reads)} read file(s) were available."
            ),
            sample=sample,
        )
        logger.info(
            "Skipping ResFinder for sample %s: %s",
            sample.name,
            sample.resfinder.reason,
        )
        return [], [sample.name, "ND", "ND", "ND"]

    _set_metadata_attributes(database=database, sample=sample)
    sample.commands.resfinder = [
        "kma",
        "-ipe",
        *reads[:2],
        "-o",
        sample.resfinder.output_prefix,
        "-t_db",
        sample.resfinder.kma_database,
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

    _run_kma(
        log_file=log_file,
        logger=logger,
        sample=sample,
    )
    hits = _parse_kma_results(
        class_map=database["class_map"],
        coverage_cutoff=coverage_cutoff,
        identity_cutoff=identity_cutoff,
        phenotype_map=database["phenotype_map"],
        report=sample.resfinder.kma_report,
    )
    best_hits = _select_best_hits(hits=hits)
    detail_rows = [
        _detail_row(hit=hit, sample_name=sample.name)
        for hit in best_hits
    ]

    genes = sorted({hit["display_gene"] for hit in best_hits})
    classes = sorted(
        {
            hit["resistance_class"]
            for hit in best_hits
            if hit["resistance_class"] != "ND"
        }
    )
    phenotypes = sorted(
        {
            hit["phenotype"]
            for hit in best_hits
            if hit["phenotype"] != "ND"
        }
    )

    sample.resfinder.hits = best_hits
    sample.resfinder.pipelineresults = _build_pipeline_results(
        hits=best_hits
    )
    sample.resfinder.resistance_genes = genes
    sample.resfinder.resistance_classes = classes
    sample.resfinder.predicted_phenotypes = phenotypes
    sample.resfinder.status = "complete"
    sample.resfinder.error = ""

    _write_tsv(
        headers=DETAIL_HEADERS,
        report=sample.resfinder.details_report,
        rows=detail_rows,
    )

    logger.info(
        "ResFinder result for sample %s: %d retained hit(s); genes=%s",
        sample.name,
        len(best_hits),
        ",".join(genes) or "none",
    )

    return detail_rows, [
        sample.name,
        ";".join(genes) if genes else "ND",
        ";".join(classes) if classes else "ND",
        ";".join(phenotypes) if phenotypes else "ND",
    ]


def _find_database_path(*, reference_file_path: str) -> str:
    """Locate the ResFinder database using common capitalization variants."""
    candidates = (
        os.path.join(reference_file_path, "resfinder"),
        os.path.join(reference_file_path, "ResFinder"),
    )
    for candidate in candidates:
        if os.path.isdir(candidate):
            return candidate
    raise FileNotFoundError(
        "ResFinder database directory was not found. Checked: "
        + ", ".join(candidates)
    )


def _prepare_database(
    *,
    database_path: str,
    logger: logging.Logger,
) -> dict[str, Any]:
    """Validate annotations and ensure that a current KMA index exists."""
    combined_fasta = os.path.join(database_path, "combinedtargets.fasta")
    if not os.path.isfile(combined_fasta):
        combined_fasta = _create_combined_fasta(
            database_path=database_path,
            logger=logger,
        )

    index_prefix = os.path.join(database_path, "combinedtargets_kma")
    index_files = [f"{index_prefix}{suffix}" for suffix in INDEX_SUFFIXES]
    stale = (
        any(not os.path.isfile(path) for path in index_files)
        or any(
            os.path.getmtime(path) < os.path.getmtime(combined_fasta)
            for path in index_files
            if os.path.isfile(path)
        )
    )
    if stale:
        command = [
            "kma",
            "index",
            "-i",
            combined_fasta,
            "-o",
            index_prefix,
        ]
        command_text = shlex.join(command)
        logger.info("Creating ResFinder KMA index: %s", command_text)
        run_subprocess(command=command_text)

    if not os.path.isfile(f"{index_prefix}.name"):
        raise RuntimeError(
            f"ResFinder KMA index was not created: {index_prefix}.name"
        )

    return {
        "combined_fasta": combined_fasta,
        "index_prefix": index_prefix,
        "class_map": _build_class_map(database_path=database_path),
        "phenotype_map": _load_phenotype_map(database_path=database_path),
    }


def _create_combined_fasta(
    *,
    database_path: str,
    logger: logging.Logger,
) -> str:
    """Create ``combinedtargets.fasta`` from ResFinder class ``.tfa`` files."""
    target_files = sorted(
        str(path)
        for path in Path(database_path).glob("*.tfa")
        if path.is_file()
    )
    if not target_files:
        raise FileNotFoundError(
            f"No ResFinder .tfa files were found in {database_path}"
        )

    combined_fasta = os.path.join(database_path, "combinedtargets.fasta")
    records = [
        record
        for target_file in target_files
        for record in SeqIO.parse(target_file, "fasta")
    ]
    if not records:
        raise ValueError("The ResFinder class FASTAs contain no records.")
    SeqIO.write(records, combined_fasta, "fasta")
    logger.info(
        "Created ResFinder combined FASTA with %d targets: %s",
        len(records),
        combined_fasta,
    )
    return combined_fasta


def _build_class_map(*, database_path: str) -> dict[str, str]:
    """Map exact ResFinder template IDs to resistance-class filenames."""
    class_map: dict[str, str] = {}
    for target_file in sorted(Path(database_path).glob("*.tfa")):
        resistance_class = target_file.stem
        for record in SeqIO.parse(str(target_file), "fasta"):
            class_map[record.id] = resistance_class
    return class_map


def _load_phenotype_map(*, database_path: str) -> dict[str, str]:
    """Load phenotype annotations from ResFinder's phenotype text files.

    ResFinder database releases have used different tabular layouts. This
    loader stores mappings for the first field and for every non-empty field
    that resembles a target identifier. The remaining fields are retained as
    a semicolon-delimited annotation.
    """
    phenotype_map: dict[str, str] = {}
    for filename in ("phenotypes.txt", "antibiotic_classes.txt"):
        path = os.path.join(database_path, filename)
        if not os.path.isfile(path):
            continue
        with open(path, "r", encoding="utf-8-sig") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                fields = [field.strip() for field in line.split("\t")]
                if len(fields) < 2:
                    continue
                if fields[0].casefold() in {
                    "gene", "gene_accession", "id", "name", "class"
                }:
                    continue
                annotation = "; ".join(
                    field for field in fields[1:] if field
                ) or "ND"
                for key in fields[:2]:
                    if key:
                        phenotype_map.setdefault(key, annotation)
    return phenotype_map


def _set_metadata_attributes(
    *,
    database: dict[str, Any],
    sample: CustomBox,
) -> None:
    """Create per-sample ResFinder metadata and output paths."""
    if not sample.key_exists("resfinder"):
        sample.resfinder = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.resfinder.output_dir = os.path.join(
        sample.general.output_directory,
        "resfinder",
    )
    os.makedirs(sample.resfinder.output_dir, exist_ok=True)
    sample.resfinder.output_prefix = os.path.join(
        sample.resfinder.output_dir,
        "resfinder",
    )
    sample.resfinder.kma_report = f"{sample.resfinder.output_prefix}.res"
    sample.resfinder.details_report = os.path.join(
        sample.resfinder.output_dir,
        "resfinder_details.tsv",
    )
    sample.resfinder.kma_database = database["index_prefix"]
    sample.resfinder.combined_fasta = database["combined_fasta"]
    sample.resfinder.status = "prepared"


def _run_kma(
    *,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
) -> None:
    """Run KMA unless the expected ResFinder result already exists."""
    if os.path.isfile(sample.resfinder.kma_report):
        logger.info(
            "Reusing existing ResFinder result for sample %s: %s",
            sample.name,
            sample.resfinder.kma_report,
        )
        return

    command = sample.commands.resfinder
    command_text = shlex.join(command)
    logger.debug(
        "ResFinder command for sample %s: %s",
        sample.name,
        command_text,
    )
    out, err = run_subprocess(command=command_text)
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="resfinder",
        sample=sample,
    )
    if not os.path.isfile(sample.resfinder.kma_report):
        raise FileNotFoundError(
            "KMA completed without producing the expected ResFinder report: "
            f"{sample.resfinder.kma_report}"
        )


def _parse_kma_results(
    *,
    class_map: dict[str, str],
    coverage_cutoff: float,
    identity_cutoff: float,
    phenotype_map: dict[str, str],
    report: str,
) -> list[dict[str, Any]]:
    """Parse passing ResFinder KMA hits."""
    hits: list[dict[str, Any]] = []
    with open(report, "r", encoding="utf-8") as handle:
        if not next(handle, ""):
            raise ValueError(f"Empty ResFinder KMA report: {report}")
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            template = fields[0].strip().lstrip("#").strip()
            try:
                score = float(fields[1])
                identity = float(fields[4])
                coverage = float(fields[5])
                depth = float(fields[8])
                p_value = float(fields[10])
            except ValueError:
                continue
            if identity < identity_cutoff or coverage < coverage_cutoff:
                continue

            gene, allele = _parse_template_name(template=template)
            resistance_class = class_map.get(template, "ND")
            phenotype = _find_phenotype(
                gene=gene,
                phenotype_map=phenotype_map,
                template=template,
            )
            display_gene = f"{gene}_{allele}" if allele else gene
            hits.append(
                {
                    "template": template,
                    "gene": gene,
                    "allele": allele,
                    "display_gene": display_gene,
                    "resistance_class": resistance_class,
                    "phenotype": phenotype,
                    "identity": identity,
                    "coverage": coverage,
                    "depth": depth,
                    "score": score,
                    "p_value": p_value,
                }
            )
    return hits


def _parse_template_name(*, template: str) -> tuple[str, str]:
    """Extract gene and allele from a ResFinder template identifier.

    Common identifiers resemble ``ARR_2_1_HQ141279``. The accession and
    sequence-version suffixes are removed by locating the first numeric token:
    preceding tokens form the gene name and that numeric token is the allele.
    If no numeric token exists, the complete identifier is used as the gene.
    """
    tokens = [token for token in template.split("_") if token]
    for index, token in enumerate(tokens):
        if token.isdigit():
            gene = "_".join(tokens[:index]) or template
            return gene, token
    return template, ""


def _find_phenotype(
    *,
    gene: str,
    phenotype_map: dict[str, str],
    template: str,
) -> str:
    """Find the most specific available phenotype annotation."""
    candidates = (
        template,
        template.casefold(),
        gene,
        gene.casefold(),
    )
    casefold_map = {
        key.casefold(): value for key, value in phenotype_map.items()
    }
    for candidate in candidates:
        if candidate in phenotype_map:
            return phenotype_map[candidate]
        if candidate.casefold() in casefold_map:
            return casefold_map[candidate.casefold()]
    return "ND"


def _select_best_hits(*, hits: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Retain best-scoring alleles while preserving genuine gene families."""
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for hit in hits:
        grouped[hit["gene"]].append(hit)

    selected = []
    for gene_hits in grouped.values():
        gene_hits.sort(key=_hit_sort_key, reverse=True)
        best_key = _hit_sort_key(gene_hits[0])
        selected.extend(
            hit for hit in gene_hits if _hit_sort_key(hit) == best_key
        )
    return sorted(
        selected,
        key=lambda hit: (
            hit["resistance_class"],
            hit["gene"],
            hit["allele"],
        ),
    )


def _hit_sort_key(hit: dict[str, Any]) -> tuple[float, float, float, float]:
    """Return a deterministic ranking key for ResFinder hits."""
    return (
        hit["identity"],
        hit["coverage"],
        hit["score"],
        hit["depth"],
    )


def _build_pipeline_results(
    *,
    hits: list[dict[str, Any]],
) -> dict[str, list[str]]:
    """Build the legacy-compatible resistance-class result dictionary."""
    results: dict[str, list[str]] = defaultdict(list)
    for hit in hits:
        value = f'{hit["display_gene"]} ({hit["identity"]:.1f}%)'
        if value not in results[hit["resistance_class"]]:
            results[hit["resistance_class"]].append(value)
    return dict(results)


def _detail_row(*, hit: dict[str, Any], sample_name: str) -> list[str]:
    """Format one detailed ResFinder report row."""
    return [
        sample_name,
        str(hit["gene"]),
        str(hit["allele"] or "NA"),
        str(hit["resistance_class"]),
        str(hit["phenotype"]),
        str(hit["template"]),
        f'{hit["identity"]:.2f}',
        f'{hit["coverage"]:.2f}',
        f'{hit["depth"]:.2f}',
        f'{hit["score"]:.0f}',
        f'{hit["p_value"]:.3g}',
    ]


def _write_tsv(
    *,
    headers: tuple[str, ...],
    report: str,
    rows: list[list[str]],
) -> None:
    """Write a tab-delimited report."""
    with open(report, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)


def _write_workbook(
    *,
    logger: logging.Logger,
    report: str,
    rows: list[list[str]],
) -> None:
    """Write the formatted detailed XLSX report when xlsxwriter is available."""

    workbook = xlsxwriter.Workbook(report)
    worksheet = workbook.add_worksheet("ResFinder")
    header_format = workbook.add_format(
        {
            "bold": True,
            "font_name": "Courier New",
            "font_size": 8,
            "text_wrap": True,
            "valign": "top",
        }
    )
    data_format = workbook.add_format(
        {
            "font_name": "Courier New",
            "font_size": 8,
            "text_wrap": True,
            "valign": "top",
        }
    )

    for column, header in enumerate(DETAIL_HEADERS):
        worksheet.write(0, column, header, header_format)
    widths = [len(header) for header in DETAIL_HEADERS]
    for row_index, row in enumerate(rows, start=1):
        for column, value in enumerate(row):
            worksheet.write(row_index, column, value, data_format)
            widths[column] = min(max(widths[column], len(str(value))), 60)
    for column, width in enumerate(widths):
        worksheet.set_column(column, column, width + 2)
    worksheet.freeze_panes(1, 0)
    worksheet.autofilter(0, 0, max(len(rows), 1), len(DETAIL_HEADERS) - 1)
    workbook.close()


def _set_skipped(*, reason: str, sample: CustomBox) -> None:
    """Record an intentionally skipped sample."""
    if not sample.key_exists("resfinder"):
        sample.resfinder = CustomBox()
    sample.resfinder.status = "skipped"
    sample.resfinder.reason = reason


def _validate_percentage(*, name: str, value: float) -> None:
    """Validate a percentage parameter."""
    if value < 0 or value > 100:
        raise ValueError(
            f"{name} must be between 0 and 100; received {value}."
        )


__all__ = ["resfinder"]
