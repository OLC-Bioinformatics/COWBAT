#!/usr/bin/env python3
"""
STEC allele typing wrapper using existing STEC_KMA methods but operating on
COWBAT CustomBox metadata objects rather than discovering samples on disk.

Pipeline (per sample) (only samples with reference genus Escherichia are
processed):
1) Create per-sample entry in an internal sample_dict mirroring STEC_KMA
   expectations (files, output_path).
2) Bait reads with bbduk ( _bait_reads_bbmap ).
3) Reverse-bait targets ( _reverse_bait_targets_bbmap ).
4) Index baited targets ( _index_baited_sequences ).
5) KMA map baited reads to per-sample allele DB ( _map_allele_sequences_kma ).
6) Parse allele reports ( _parse_allele_reports ).
7) Extract allele sequences ( _extract_allele_sequence ).
8) Extract mapped read names & reads ( _extract_kma_mapped_reads,
   _write_read_names_file, _extract_reads_by_name ).
9) Map reads to alleles with BWA ( _map_reads_bwa ).
10) Build consensus + detect insertions
    (_extract_consensus_insertions_and_sequence).
11) Determine best hits, duplicates, stx profile ( _find_best_hits,
    _find_duplicate_alleles, _calculate_stx_profile ).
12) Write novel allele sequences ( _write_novel_allele_sequences ).
13) Aggregate report ( _write_report ).
14) Persist per-sample results back into sample.stec (CustomBox).

We reuse functions from STEC_KMA.src.methods via dynamic import. The database
path is a single FASTA (not hardcoded). Identity and min_coverage mirror
stec_kma.py defaults (90, 0.7) but are configurable.

On any per-sample failure we log the exception and continue.
"""
from __future__ import annotations

from glob import glob
import logging
import os
from typing import Any, Dict, List

# Third-party imports
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Third-party / local imports
from olctools.accessoryFunctions.metadata import CustomBox

__author__ = 'adamkoziol'

from src.methods import (  # type: ignore
    _find_gene_name,
    _rename_allele_for_folder,
    _bait_reads_bbmap,
    _reverse_bait_targets_bbmap,
    _index_baited_sequences,
    _map_allele_sequences_kma,
    _parse_allele_reports,
    _extract_allele_sequence,
    _extract_kma_mapped_reads,
    _map_reads_bwa as _stec_map_reads_bwa,
    _extract_consensus_insertions_and_sequence,
    _find_best_hits,
    _find_duplicate_alleles,
    _calculate_stx_profile,
    _write_report,
    run_command,
)


def _write_read_names_file(
    *,
    sample_dict: Dict[str, Dict[str, Any]]
) -> Dict[str, Dict[str, Any]]:
    """Write KMA-mapped read names using filesystem-safe allele names."""
    for sample, sequence_dict in sample_dict.items():
        if sequence_dict['kma_sample_db'] is None:
            continue

        sequence_dict['mapped_read_files'] = {}
        sequence_dict['gene_output_dir'] = {}

        for allele, read_list in sequence_dict['mapped_reads'].items():
            allele_name = _rename_allele_for_folder(allele=allele)
            gene_output_dir = os.path.join(
                sequence_dict['output_path'],
                allele_name
            )
            os.makedirs(gene_output_dir, exist_ok=True)
            sequence_dict['gene_output_dir'][allele] = gene_output_dir

            output_file = os.path.join(
                gene_output_dir,
                f'{allele_name}.names'
            )
            with open(output_file, 'w', encoding='utf-8') as out_fh:
                for read_name in read_list:
                    out_fh.write(f'{read_name}\n')
            sequence_dict['mapped_read_files'][allele] = output_file

        for allele, read_file in sequence_dict['mapped_read_files'].items():
            logging.debug(
                '%s Allele %s: read file %s', sample, allele, read_file
            )

    return sample_dict


def _extract_reads_by_name(
    *,
    sample_dict: Dict[str, Dict[str, Any]]
) -> Dict[str, Dict[str, Any]]:
    """Extract KMA-mapped reads with filesystem-safe allele filenames."""
    for sample, sequence_dict in sample_dict.items():
        if sequence_dict['kma_sample_db'] is None:
            continue

        baited_reads = sequence_dict['baited_reads']
        extracted_reads = {}

        for allele, read_file in sequence_dict['mapped_read_files'].items():
            allele_name = _rename_allele_for_folder(allele=allele)
            output_file = os.path.join(
                sequence_dict['gene_output_dir'][allele],
                f'{allele_name}.fastq.gz'
            )
            extracted_reads[allele] = output_file
            filterbyname_cmd = (
                f'filterbyname.sh in={baited_reads} '
                f'out={output_file} '
                f'include=t names={read_file}'
            )
            logging.debug('Filterbyname command: %s', filterbyname_cmd)

            if not os.path.exists(output_file):
                output = run_command(
                    command=filterbyname_cmd,
                    split=False
                )
                logging.debug('Filterbyname output: %s', output.stdout)

        sequence_dict['extracted_reads'] = extracted_reads
        for allele, read_file in extracted_reads.items():
            logging.debug(
                '%s Allele %s: extracted reads %s', sample, allele, read_file
            )

    return sample_dict


def _map_reads_bwa(
    *,
    sample_dict: Dict[str, Dict[str, Any]],
    threads: int
) -> Dict[str, Dict[str, Any]]:
    """Create contained legacy BWA output directories before mapping."""
    for sequence_dict in sample_dict.values():
        if sequence_dict['kma_sample_db'] is None:
            continue

        for allele in sequence_dict['allele_sequences']:
            output_dir = sequence_dict['gene_output_dir'][allele]
            output_bam = os.path.join(output_dir, f'{allele}.bam')
            normalized_output_bam = os.path.abspath(output_bam)
            normalized_output_dir = os.path.abspath(output_dir)
            if os.path.commonpath(
                (normalized_output_dir, normalized_output_bam)
            ) != normalized_output_dir:
                raise ValueError(
                    f'Allele identifier would create an output outside its '
                    f'gene directory: {allele}'
                )
            os.makedirs(os.path.dirname(output_bam), exist_ok=True)

    return _stec_map_reads_bwa(
        sample_dict=sample_dict,
        threads=threads
    )


def _write_novel_allele_sequences(
    *,
    sample_dict: Dict[str, Dict[str, Any]]
) -> None:
    """Write novel allele sequences into each sample's STEC output folder."""
    for sample, sequence_dict in sample_dict.items():
        if sequence_dict['kma_sample_db'] is None:
            continue

        output_path = sequence_dict['output_path']
        os.makedirs(output_path, exist_ok=True)
        for allele, identity in sequence_dict['percent_identity'].items():
            if identity == 100 or identity < 90:
                continue

            gene = _find_gene_name(allele=allele)
            allele_name = _rename_allele_for_folder(allele=allele)
            nucleotide_file = os.path.join(
                output_path,
                f'{sample}_{gene}_nucleotide.fasta'
            )
            amino_acid_file = os.path.join(
                output_path,
                f'{sample}_{allele_name}_amino_acid.fasta'
            )
            nucleotide_record = SeqRecord(
                Seq(sequence_dict['consensus'][allele]),
                id=f'{sample}_{gene}',
                description=''
            )
            amino_acid_record = SeqRecord(
                Seq(sequence_dict['aa_sequence'][allele]),
                id=f'{sample}_{gene}',
                description=''
            )

            with open(nucleotide_file, 'w', encoding='utf-8') as out_fh:
                SeqIO.write(nucleotide_record, out_fh, 'fasta')
            with open(amino_acid_file, 'w', encoding='utf-8') as out_fh:
                SeqIO.write(amino_acid_record, out_fh, 'fasta')


def stec(
    *,  # enforce keyword-only
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    identity: int = 90,
    min_coverage: float = 0.7,
) -> List[CustomBox]:
    """Run the STEC allele typing pipeline on existing metadata samples.

    Args:
        log_file: Unused (kept for interface parity).
        logger: Logger instance.
        metadata: List of sample metadata objects (CustomBox).
        reference_file_path: Path to FASTA database file (single file).
        report_path: Output directory for the combined STEC report.
        threads: Thread count for mapping steps.
        identity: Minimum identity percentage for reverse baiting & KMA.
        min_coverage: Minimum fraction for consensus insertion calling.

    Returns:
        Updated metadata list with sample.stec attributes populated.
    """
    del log_file  # not used directly
    os.makedirs(report_path, exist_ok=True)

    # Build intermediate sample_dict in the shape expected by STEC methods
    sample_dict = {}
    for sample in metadata:
        try:
            # Filter to Escherichia reference genus
            ref_genus = ''
            if (hasattr(sample, 'general') and
                    hasattr(sample.general, 'reference_genus')):
                ref_genus = (
                    getattr(sample.general, 'reference_genus', '') or ''
                )
            else:  # fallback attribute name if present
                ref_genus = (
                    getattr(sample, 'general_reference_genus', '') or ''
                )
            if ref_genus.lower() != 'escherichia':
                # Skip non-Escherichia samples quietly
                continue
            reads = getattr(
                sample.general,
                'trimmed_corrected_fastq_files',
                []
            )
            if not reads:
                logger.warning('No reads for sample %s; skipping', sample.name)
                continue
            # Ensure output directory under sample.general.output_directory
            stec_out = os.path.join(sample.general.output_directory, 'stec')
            os.makedirs(stec_out, exist_ok=True)
            # Mirror _find_samples structure
            sample_dict[sample.name] = {
                'files': reads[:2],  # assume paired-end list order R1,R2
                'output_path': stec_out,
            }
        except (AttributeError, OSError) as exc:  # limited scope
            logger.error('Failed preparing sample %s: %s', sample.name, exc)

    if not sample_dict:
        logger.info(
            'Skipping STEC pipeline: no Escherichia samples with valid reads.'
        )
        return metadata

    # Prefer the pinned operon reference used by current testing. Other
    # current FASTAs in shiga_toxin remain valid; deprecated verotoxin data
    # must not be substituted for this database.
    db_path = os.path.join(reference_file_path, 'shiga_toxin')
    db_fasta = ''
    preferred_fasta = os.path.join(db_path, 'PoreSippRDB_240509.fasta')
    if os.path.isfile(preferred_fasta):
        db_fasta = preferred_fasta
    else:
        fasta_files = glob(os.path.join(db_path, '*.fasta'))
        if fasta_files:
            db_fasta = fasta_files[0]
    if not db_fasta:
        logger.error('No STEC FASTA found in %s', db_path)
        return metadata

    # Stage execution (shared transformations on sample_dict)
    try:
        sample_dict = _bait_reads_bbmap(
            db_fasta=db_fasta,
            sample_dict=sample_dict,
        )
        sample_dict = _reverse_bait_targets_bbmap(
            db_fasta=db_fasta,
            identity=identity,
            sample_dict=sample_dict,
        )
        sample_dict = _index_baited_sequences(sample_dict=sample_dict)
        sample_dict = _map_allele_sequences_kma(
            identity=50,  # preserve internal default from stec_kma.main
            sample_dict=sample_dict,
            threads=threads,
        )
        sample_dict = _parse_allele_reports(sample_dict=sample_dict)
        sample_dict = _extract_allele_sequence(sample_dict=sample_dict)
        sample_dict = _extract_kma_mapped_reads(sample_dict=sample_dict)
        sample_dict = _write_read_names_file(sample_dict=sample_dict)
        sample_dict = _extract_reads_by_name(sample_dict=sample_dict)
        sample_dict = _map_reads_bwa(sample_dict=sample_dict, threads=threads)
        sample_dict = _extract_consensus_insertions_and_sequence(
            sample_dict=sample_dict,
            min_coverage=min_coverage,
        )
        sample_dict = _find_best_hits(sample_dict=sample_dict)
        sample_dict = _find_duplicate_alleles(sample_dict=sample_dict)
        sample_dict = _calculate_stx_profile(sample_dict=sample_dict)
        for sequence_dict in sample_dict.values():
            stx_profiles = sequence_dict.get('stx_profiles')
            if stx_profiles is not None:
                sequence_dict['stx_profiles'] = [
                    gene for gene in stx_profiles
                    if gene.casefold().startswith('stx')
                ]
        _write_novel_allele_sequences(
            sample_dict=sample_dict,
        )
        _write_report(report_path=report_path, sample_dict=sample_dict)
    except RuntimeError as exc:  # pragma: no cover (global safeguard)
        logger.error('Global STEC pipeline failure: %s', exc)

    # Persist results back into each sample (CustomBox)
    for sample in metadata:
        if sample.name not in sample_dict:
            continue
        stec_data = sample_dict[sample.name]
        stx_profiles = stec_data.get('stx_profiles')
        if stx_profiles is None:
            continue
        if not sample.key_exists('stec'):
            sample.stec = CustomBox()
        sample.stec['stx_profiles'] = stx_profiles
    return metadata


__all__ = ['stec']
