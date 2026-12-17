#!/usr/bin/env python3

"""Screen corrected raw reads for virulence-associated targets with KMA."""

# Standard library imports
import csv
import logging
import os
from pathlib import Path
import shlex
from typing import Any

# Third-party imports
from Bio import SeqIO
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files

__author__ = 'adamkoziol'

INDEX_SUFFIXES = ('.comp.b', '.length.b', '.name', '.seq.b')
REPORT_HEADERS = (
    'Strain',
    'Gene',
    'Subtype/Allele',
    'Description',
    'Accession',
    'PercentIdentity',
    'FoldCoverage',
)
DETAIL_HEADERS = (
    'Strain',
    'Template',
    'Gene',
    'Subtype/Allele',
    'Accession',
    'PercentIdentity',
    'PercentCovered',
    'Depth',
    'Score',
    'PValue',
)


def virulence(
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
    """Map corrected paired-end reads to the virulence database.

    The database is expected at ``<reference_file_path>/virulence`` and may
    contain either the supplied ``combinedtargets.fasta`` or individual FASTA
    files. A KMA index is created beside the combined FASTA when necessary.
    Both a legacy-compatible CSV and a detailed TSV are written.
    """
    if threads < 1:
        raise ValueError('Virulence threads must be at least one.')
    _validate_percentage('identity_cutoff', identity_cutoff)
    _validate_percentage('coverage_cutoff', coverage_cutoff)
    os.makedirs(report_path, exist_ok=True)

    database_path = os.path.join(reference_file_path, 'virulence')
    database = _prepare_database(database_path=database_path, logger=logger)
    summary_report = os.path.join(report_path, 'virulence.csv')
    detail_report = os.path.join(report_path, 'virulence_details.tsv')
    rows = []
    details = []

    for sample in metadata:
        try:
            sample_rows, sample_details = _process_sample(
                coverage_cutoff=coverage_cutoff,
                database=database,
                identity_cutoff=identity_cutoff,
                log_file=log_file,
                logger=logger,
                sample=sample,
                threads=threads,
            )
            rows.extend(sample_rows)
            details.extend(sample_details)
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            logger.exception('Virulence analysis failed for %s', sample.name)
            _set_status(sample=sample, status='failed', error=str(exc))

    _write_tsv(report=detail_report, headers=DETAIL_HEADERS, rows=details)
    _write_csv(report=summary_report, headers=REPORT_HEADERS, rows=rows)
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
) -> tuple[list[list[str]], list[list[str]]]:
    """Run KMA and create report rows for one sample."""
    reads = list(
        getattr(sample.general, 'trimmed_corrected_fastq_files', [])
    )
    if len(reads) < 2:
        _set_status(
            sample=sample,
            status='skipped',
            error='Virulence screening requires paired corrected reads.',
        )
        return [], []

    _set_paths(database=database, sample=sample)
    command = [
        'kma', '-ipe', *reads[:2], '-o', sample.virulence.output_prefix,
        '-t_db', sample.virulence.kma_database, '-t', str(threads),
        '-ID', str(identity_cutoff), '-ConClave', '2', '-mem_mode',
        '-ex_mode', '-a',
    ]
    sample.commands.virulence = command
    if not os.path.isfile(sample.virulence.kma_report):
        command_text = shlex.join(command)
        output, error = run_subprocess(command=command_text)
        write_to_log_files(
            command=command_text,
            err=error,
            log_file=log_file,
            logger=logger,
            out=output,
            program='virulence',
            sample=sample,
        )
    if not os.path.isfile(sample.virulence.kma_report):
        raise FileNotFoundError('KMA did not create the virulence report.')

    hits = _parse_results(
        coverage_cutoff=coverage_cutoff,
        identity_cutoff=identity_cutoff,
        report=sample.virulence.kma_report,
        annotations=database['annotations'],
    )
    sample.virulence.hits = hits
    sample.virulence.results = {
        hit['template']: f"{hit['identity']:.2f}" for hit in hits
    }
    _set_status(sample=sample, status='complete', error='')

    summary_rows = [_summary_row(sample.name, hit) for hit in hits]
    detail_rows = [_detail_row(sample.name, hit) for hit in hits]
    _write_csv(
        report=sample.virulence.sample_report,
        headers=REPORT_HEADERS,
        rows=summary_rows,
    )
    return summary_rows, detail_rows


def _prepare_database(*, database_path: str, logger: logging.Logger) -> dict:
    """Find the virulence FASTA, annotations, and ensure its KMA index."""
    if not os.path.isdir(database_path):
        raise FileNotFoundError(database_path)
    combined = os.path.join(database_path, 'combinedtargets.fasta')
    if not os.path.isfile(combined):
        records = [
            record
            for path in sorted(Path(database_path).glob('*.tfa'))
            for record in SeqIO.parse(str(path), 'fasta')
        ]
        if not records:
            raise FileNotFoundError('No virulence FASTA files were found.')
        SeqIO.write(records, combined, 'fasta')

    prefix = os.path.join(database_path, 'virulence_kma')
    index_files = [prefix + suffix for suffix in INDEX_SUFFIXES]
    if any(not os.path.isfile(path) for path in index_files):
        command = ['kma', 'index', '-i', combined, '-o', prefix]
        command_text = shlex.join(command)
        logger.info('Creating virulence KMA index: %s', command_text)
        run_subprocess(command=command_text)
    if not os.path.isfile(prefix + '.name'):
        raise RuntimeError('Virulence KMA index was not created.')
    return {
        'combined_fasta': combined,
        'index_prefix': prefix,
        'annotations': _load_annotations(database_path=database_path),
    }


def _load_annotations(*, database_path: str) -> dict[str, str]:
    """Load gene descriptions from the database notes file."""
    annotations = {}
    notes = os.path.join(database_path, 'notes.txt')
    if not os.path.isfile(notes):
        return annotations
    with open(notes, 'r', encoding='utf-8', errors='replace') as handle:
        for line in handle:
            if ':' not in line:
                continue
            gene, description = line.split(':', 1)
            annotations[gene.strip()] = description.strip()
    return annotations


def _set_paths(*, database: dict, sample: CustomBox) -> None:
    """Create sample metadata paths used by the virulence analysis."""
    if not sample.key_exists('virulence'):
        sample.virulence = CustomBox()
    if not sample.key_exists('commands'):
        sample.commands = CustomBox()
    output_dir = os.path.join(sample.general.output_directory, 'virulence')
    os.makedirs(output_dir, exist_ok=True)
    sample.virulence.output_dir = output_dir
    sample.virulence.output_prefix = os.path.join(output_dir, 'virulence')
    sample.virulence.kma_report = sample.virulence.output_prefix + '.res'
    sample.virulence.sample_report = os.path.join(
        output_dir, 'virulence.csv'
    )
    sample.virulence.kma_database = database['index_prefix']
    sample.virulence.combined_fasta = database['combined_fasta']


def _parse_results(
    *,
    coverage_cutoff: float,
    identity_cutoff: float,
    report: str,
    annotations: dict[str, str],
) -> list[dict[str, Any]]:
    """Parse passing KMA hits and retain the best hit per gene."""
    hits = []
    with open(report, 'r', encoding='utf-8') as handle:
        next(handle, '')
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 11:
                continue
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
            template = fields[0].lstrip('#> ').strip()
            parts = template.split(':')
            gene = parts[0]
            subtype = parts[1] if len(parts) > 1 else 'ND'
            accession = parts[2] if len(parts) > 2 else 'ND'
            hits.append({
                'template': template,
                'gene': gene,
                'subtype': subtype,
                'accession': accession,
                'description': annotations.get(gene, 'ND'),
                'identity': identity,
                'coverage': coverage,
                'depth': depth,
                'score': score,
                'p_value': p_value,
            })
    best = {}
    for hit in hits:
        current = best.get(hit['gene'])
        if current is None or _hit_key(hit) > _hit_key(current):
            best[hit['gene']] = hit
    return [best[key] for key in sorted(best)]


def _hit_key(hit: dict[str, Any]) -> tuple[float, float, float, float]:
    """Return deterministic hit ranking values."""
    return hit['identity'], hit['coverage'], hit['score'], hit['depth']


def _summary_row(sample_name: str, hit: dict[str, Any]) -> list[str]:
    """Format a legacy-compatible virulence row."""
    return [
        sample_name,
        hit['gene'],
        hit['subtype'],
        hit['description'],
        hit['accession'],
        f"{hit['identity']:.2f}",
        f"{hit['depth']:.2f}",
    ]


def _detail_row(sample_name: str, hit: dict[str, Any]) -> list[str]:
    """Format a detailed virulence row."""
    return [
        sample_name,
        hit['template'],
        hit['gene'],
        hit['subtype'],
        hit['accession'],
        f"{hit['identity']:.2f}",
        f"{hit['coverage']:.2f}",
        f"{hit['depth']:.2f}",
        f"{hit['score']:.0f}",
        f"{hit['p_value']:.3g}",
    ]


def _set_status(*, sample: CustomBox, status: str, error: str) -> None:
    """Set the common virulence status fields."""
    if not sample.key_exists('virulence'):
        sample.virulence = CustomBox()
    sample.virulence.status = status
    sample.virulence.error = error


def _write_csv(*, report: str, headers: tuple[str, ...], rows: list) -> None:
    """Write a CSV report."""
    with open(report, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(headers)
        writer.writerows(rows)


def _write_tsv(*, report: str, headers: tuple[str, ...], rows: list) -> None:
    """Write a TSV report."""
    with open(report, 'w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(headers)
        writer.writerows(rows)


def _validate_percentage(name: str, value: float) -> None:
    """Validate an identity or coverage percentage."""
    if not 0 <= value <= 100:
        raise ValueError(f'{name} must be between 0 and 100.')


__all__ = ['virulence']