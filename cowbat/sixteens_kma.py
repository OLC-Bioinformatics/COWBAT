#!/usr/bin/env python3

"""KMA-based 16S read mapping and best-reference reporting."""

from __future__ import annotations

import csv
import logging
import os
import shlex
import subprocess
from glob import glob

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.methods import write_to_log_files
from cowbat.sixteens import _genus_from_reference_title


KMA_INDEX_SUFFIXES = (".name", ".length.b", ".seq.b", ".comp.b")
KMA_RESULT_FIELDS = (
    "Template",
    "Score",
    "Template_Identity",
    "Template_Coverage",
    "Query_Identity",
    "Query_Coverage",
    "Depth",
)
REFERENCE_DATABASES = {
    "sixteens_refseq": ("sixteens_refseq", "sixteens_full"),
    "sixteens_full": ("sixteens_full",),
}


def sixteens_kma(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    reference_database: str = "sixteens_refseq",
    analysis_name: str = "sixteens_kma",
) -> list[CustomBox]:
    """Map corrected reads to a KMA-indexed 16S reference database.

    The default reference is the separately installed RefSeq set. Set
    ``reference_database="sixteens_full"`` to benchmark against the legacy
    Sipprverse references. Use a distinct ``analysis_name`` for each run when
    comparing databases so sample outputs and reports remain separate.
    """
    if threads < 1:
        raise ValueError(
            f"16S KMA threads must be at least one; received {threads}."
        )
    if (
        not analysis_name
        or not analysis_name.replace("_", "").isalnum()
    ):
        raise ValueError(
            "analysis_name must contain only letters, numbers, and "
            "underscores."
        )

    target_path = _reference_target_path(
        reference_file_path=reference_file_path,
        reference_database=reference_database,
    )
    baitfile = _find_reference_fasta(target_path=target_path)
    if not baitfile:
        raise FileNotFoundError(
            f"No 16S reference FASTA was found in {target_path}/bait."
        )

    templates, sequence_templates = _load_reference_templates(
        reference_fasta=baitfile
    )
    kma_database = _ensure_kma_index(
        baitfile=baitfile,
        target_path=target_path,
        logger=logger,
    )
    os.makedirs(report_path, exist_ok=True)

    for sample in metadata:
        _prepare_sample(
            analysis_name=analysis_name,
            kma_database=kma_database,
            reference_database=reference_database,
            reference_fasta=baitfile,
            sample=sample,
            target_path=target_path,
            threads=threads,
        )
        try:
            reads = _get_corrected_reads(sample=sample)
            if not reads:
                sample[analysis_name].status = "skipped"
                sample[analysis_name].reason = (
                    "No corrected FASTQ files were available."
                )
                logger.info(
                    "Skipping 16S KMA for sample %s: %s",
                    sample.name,
                    sample[analysis_name].reason,
                )
                continue

            _run_kma(
                analysis_name=analysis_name,
                kma_database=kma_database,
                log_file=log_file,
                logger=logger,
                reads=reads,
                sample=sample,
                threads=threads,
            )
            hit = _parse_kma_report(
                logger=logger,
                report=sample[analysis_name].report,
                sample=sample,
                sequence_templates=sequence_templates,
                templates=templates,
            )
            if hit is None:
                sample[analysis_name].status = "no_match"
                sample[analysis_name].result = None
                continue

            sample[analysis_name].result = hit
            sample[analysis_name].status = (
                "ambiguous_genus"
                if len(hit["candidate_genera"]) > 1
                else "complete"
            )
        except (
            FileNotFoundError,
            OSError,
            RuntimeError,
            ValueError,
            csv.Error,
            subprocess.SubprocessError,
        ) as error:
            sample[analysis_name].status = "failed"
            sample[analysis_name].error = str(error)
            logger.exception(
                "16S KMA analysis failed for sample %s",
                sample.name,
            )

    _write_reports(
        analysis_name=analysis_name,
        logger=logger,
        metadata=metadata,
        reference_database=reference_database,
        report_path=report_path,
    )
    return metadata


def _reference_target_path(
    *,
    reference_file_path: str,
    reference_database: str,
) -> str:
    """Resolve the installed new or legacy 16S reference directory."""
    try:
        components = REFERENCE_DATABASES[reference_database]
    except KeyError as error:
        raise ValueError(
            "reference_database must be 'sixteens_refseq' or "
            "'sixteens_full'."
        ) from error
    return os.path.join(reference_file_path, *components)


def _find_reference_fasta(*, target_path: str) -> str:
    """Find the combined reference FASTA under the database bait folder."""
    bait_path = os.path.join(target_path, "bait")
    preferred = os.path.join(bait_path, "bacterial_filtered.fa")
    if os.path.isfile(preferred):
        return preferred
    candidates = sorted(
        glob(os.path.join(bait_path, "*.fa"))
        + glob(os.path.join(bait_path, "*.fasta"))
    )
    return candidates[0] if candidates else ""


def _load_reference_templates(*, reference_fasta: str):
    """Load templates and group exact duplicate sequences for ambiguity checks."""
    templates = {}
    sequence_templates = {}
    for record in SeqIO.parse(reference_fasta, "fasta"):
        if record.id in templates:
            raise ValueError(
                f"Duplicate 16S reference identifier in {reference_fasta}: "
                f"{record.id}"
            )
        sequence = str(record.seq).upper()
        if not sequence:
            raise ValueError(
                f"Empty 16S reference sequence in {reference_fasta}: "
                f"{record.id}"
            )
        for name in (record.id, record.description):
            normalized_name = _normalize_template_name(name)
            existing = templates.get(normalized_name)
            if existing is not None and existing.id != record.id:
                raise ValueError(
                    f"Duplicate 16S reference name in {reference_fasta}: "
                    f"{normalized_name}"
                )
            templates[normalized_name] = record
        sequence_templates.setdefault(sequence, []).append(record)
    if not templates:
        raise ValueError(
            f"No reference sequences were found in {reference_fasta}."
        )
    return templates, sequence_templates


def _normalize_template_name(name: str) -> str:
    """Normalize spaces in FASTA/KMA template names for matching."""
    return " ".join(name.split())


def _has_kma_index(*, prefix: str) -> bool:
    """Check that the required KMA index components exist and are nonempty."""
    return all(
        os.path.isfile(f"{prefix}{suffix}")
        and os.path.getsize(f"{prefix}{suffix}") > 0
        for suffix in KMA_INDEX_SUFFIXES
    )


def _ensure_kma_index(
    *,
    baitfile: str,
    target_path: str,
    logger: logging.Logger,
) -> str:
    """Use the installed KMA index or build one for this reference set."""
    index_directory = os.path.join(target_path, "kma")
    index_prefix = os.path.join(index_directory, "sixteens")
    if _has_kma_index(prefix=index_prefix):
        return index_prefix

    os.makedirs(index_directory, exist_ok=True)
    logger.info(
        "Building KMA index for 16S references in %s",
        target_path,
    )
    command = [
        "kma", "index", "-i", baitfile, "-o", index_prefix
    ]
    out, err = run_subprocess(
        command=shlex.join(command),
        check=True,
    )
    if out:
        logger.debug("KMA index stdout: %s", out)
    if err:
        logger.debug("KMA index stderr: %s", err)
    if not _has_kma_index(prefix=index_prefix):
        raise RuntimeError(
            f"KMA did not create a complete 16S index at {index_prefix}."
        )
    return index_prefix


def _prepare_sample(
    *,
    analysis_name: str,
    kma_database: str,
    reference_database: str,
    reference_fasta: str,
    sample: CustomBox,
    target_path: str,
    threads: int,
) -> None:
    """Create per-sample paths and metadata for this KMA analysis."""
    if not sample.key_exists(analysis_name):
        setattr(sample, analysis_name, CustomBox())
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    analysis = sample[analysis_name]
    analysis.database = reference_database
    analysis.kma_database = kma_database
    analysis.reference_fasta = reference_fasta
    analysis.target_path = target_path
    analysis.output_dir = os.path.join(
        sample.general.output_directory, analysis_name
    )
    os.makedirs(analysis.output_dir, exist_ok=True)
    analysis.output_prefix = os.path.join(
        analysis.output_dir, analysis_name
    )
    analysis.report = f"{analysis.output_prefix}.res"
    analysis.status = "prepared"
    analysis.error = ""
    analysis.result = None
    analysis.threads = threads


def _get_corrected_reads(*, sample: CustomBox) -> list[str]:
    """Return existing corrected read paths for one sample."""
    reads = getattr(
        sample.general, "trimmed_corrected_fastq_files", []
    )
    if isinstance(reads, str):
        reads = [reads]
    if not reads:
        return []
    selected_reads = [str(read) for read in reads[:2]]
    for read in selected_reads:
        if not os.path.isfile(read):
            raise FileNotFoundError(
                f"Corrected FASTQ file is missing for sample "
                f"{sample.name}: {read}"
            )
    return selected_reads


def _run_kma(
    *,
    analysis_name: str,
    kma_database: str,
    log_file: str,
    logger: logging.Logger,
    reads: list[str],
    sample: CustomBox,
    threads: int,
) -> None:
    """Run KMA for a sample, requiring a fresh result report."""
    analysis = sample[analysis_name]
    if os.path.isfile(analysis.report):
        os.remove(analysis.report)

    if len(reads) == 1:
        read_arguments = ["-i", reads[0]]
    else:
        read_arguments = ["-ipe", *reads]
    command = [
        "kma",
        *read_arguments,
        "-o",
        analysis.output_prefix,
        "-t_db",
        kma_database,
        "-t",
        str(threads),
        "-ConClave",
        "2",
        "-mem_mode",
        "-1t1",
    ]
    analysis.command = command
    setattr(sample.commands, analysis_name, command)
    command_text = shlex.join(command)
    logger.debug("16S KMA command for %s: %s", sample.name, command_text)
    out, err = run_subprocess(command=command_text, check=True)
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program=analysis_name,
        sample=sample,
    )
    if not os.path.isfile(analysis.report):
        raise FileNotFoundError(
            "KMA completed without creating the expected result report: "
            f"{analysis.report}"
        )


def _parse_kma_report(
    *,
    logger: logging.Logger,
    report: str,
    sample: CustomBox,
    sequence_templates: dict[str, list[SeqRecord]],
    templates: dict[str, SeqRecord],
):
    """Select KMA's strongest template and detect exact-sequence ambiguity."""
    with open(report, "r", encoding="utf-8", newline="") as result_file:
        reader = csv.reader(result_file, delimiter="\t")
        header = next(reader, None)
        if not header:
            raise ValueError(f"KMA result report is empty: {report}")
        header[0] = header[0].lstrip("#").strip()
        columns = [column.strip() for column in header]
        missing_columns = set(KMA_RESULT_FIELDS) - set(columns)
        if missing_columns:
            raise ValueError(
                f"KMA result report is missing columns "
                f"{sorted(missing_columns)}: {report}"
            )

        hits = []
        for line_number, row in enumerate(reader, start=2):
            if not row or not any(field.strip() for field in row):
                continue
            if len(row) != len(columns):
                raise ValueError(
                    f"Malformed KMA result row {line_number} in {report}."
                )
            values = dict(zip(columns, row))
            template = values["Template"].strip()
            normalized_template = _normalize_template_name(template)
            if normalized_template not in templates:
                raise ValueError(
                    f"KMA reported unknown 16S template {template!r} "
                    f"for sample {sample.name}."
                )
            try:
                hit = {
                    "template": template,
                    "score": float(values["Score"]),
                    "template_identity": float(
                        values["Template_Identity"]
                    ),
                    "template_coverage": float(
                        values["Template_Coverage"]
                    ),
                    "query_identity": float(values["Query_Identity"]),
                    "query_coverage": float(values["Query_Coverage"]),
                    "depth": float(values["Depth"]),
                }
            except ValueError as error:
                raise ValueError(
                    f"Non-numeric KMA result for sample {sample.name} "
                    f"on line {line_number}."
                ) from error
            hits.append(hit)

    if not hits:
        logger.info("KMA found no 16S reference for sample %s", sample.name)
        return None

    hits.sort(
        key=lambda hit: (
            -hit["score"],
            -hit["template_identity"],
            -hit["template_coverage"],
            -hit["depth"],
            hit["template"],
        )
    )
    best_hit = hits[0]
    record = templates[
        _normalize_template_name(best_hit["template"])
    ]
    identical_records = sequence_templates[str(record.seq).upper()]
    candidate_genera = sorted({
        _genus_from_reference_title(candidate.description)
        for candidate in identical_records
    } - {"ND"})
    best_hit["reference"] = record.description
    best_hit["sequence"] = str(record.seq)
    best_hit["candidate_count"] = len(identical_records)
    best_hit["candidate_genera"] = candidate_genera
    best_hit["genus"] = (
        candidate_genera[0]
        if len(candidate_genera) == 1
        else "Ambiguous" if candidate_genera else "ND"
    )
    return best_hit


def _write_reports(
    *,
    analysis_name: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_database: str,
    report_path: str,
) -> None:
    """Write one KMA summary row and selected reference sequence per sample."""
    report_file = os.path.join(report_path, f"{analysis_name}.tsv")
    sequence_file = os.path.join(
        report_path, f"{analysis_name}_sequences.fa"
    )
    fields = (
        "Strain",
        "ReferenceDatabase",
        "Template",
        "Reference",
        "PercentIdentity",
        "Genus",
        "TemplateCoverage",
        "QueryCoverage",
        "Depth",
        "Score",
        "IdenticalTemplateCount",
        "CandidateGenera",
        "Status",
        "Error",
    )
    with open(
        report_file, "w", encoding="utf-8", newline=""
    ) as report, open(
        sequence_file, "w", encoding="utf-8"
    ) as sequences:
        writer = csv.DictWriter(
            report,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for sample in metadata:
            analysis = sample[analysis_name]
            hit = getattr(analysis, "result", None)
            error = str(getattr(analysis, "error", "")).replace(
                "\t", " "
            ).replace("\n", " ")
            row = {
                "Strain": sample.name,
                "ReferenceDatabase": reference_database,
                "Template": hit["template"] if hit else "ND",
                "Reference": hit["reference"] if hit else "ND",
                "PercentIdentity": (
                    f"{hit['template_identity']:.2f}" if hit else "ND"
                ),
                "Genus": hit["genus"] if hit else "ND",
                "TemplateCoverage": (
                    f"{hit['template_coverage']:.2f}" if hit else "ND"
                ),
                "QueryCoverage": (
                    f"{hit['query_coverage']:.2f}" if hit else "ND"
                ),
                "Depth": f"{hit['depth']:.2f}" if hit else "ND",
                "Score": f"{hit['score']:.2f}" if hit else "ND",
                "IdenticalTemplateCount": (
                    str(hit["candidate_count"]) if hit else "0"
                ),
                "CandidateGenera": (
                    ";".join(hit["candidate_genera"]) if hit else "ND"
                ),
                "Status": analysis.status,
                "Error": error,
            }
            writer.writerow(row)
            if hit:
                sequence_record = SeqRecord(
                    seq=Seq(hit["sequence"]),
                    id=f"{sample.name}_16S",
                    description=f"reference={hit['template']}",
                )
                SeqIO.write(sequence_record, sequences, "fasta")

    logger.info("Wrote KMA 16S report: %s", report_file)
