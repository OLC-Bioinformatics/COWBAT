#!/usr/bin/env python3

"""
SixteenS rRNA analysis pipeline.

This module mirrors the structure and logging patterns of rmlst.py while
preserving the sixteens_full pipeline steps and external tool usage.

Pipeline overview (per sample):
1) Use each sample's best assembly as the BLAST query
2) Ensure the 16S reference BLAST database exists
3) BLAST assemblies against the reference database and infer genus
4) Map reads to genus-specific targets for the 16S coverage metric
5) Write the report

Outputs:
- TSV report: sixteens.tsv (tab-delimited) with columns:
    Strain, Gene, PercentIdentity, Genus, FoldCoverage
        Gene:      Subject accession token (first FASTA header token) for the
                   best-scoring subject sequence supporting the chosen genus.
        PercentIdentity: Nucleotide identity of the best-scoring HSP for the
                   best subject, calculated as identical bases / alignment
                   length * 100.
        FoldCoverage: Mean depth across the mapped genus reference (samtools
                   depth), representing approximate fold coverage of the 16S.
        Genus:     Selected genus after heuristic ranking.
    A coverage_threshold (positives/subject length) can exclude low-coverage subjects
    from genus consideration prior to ranking.
- FASTA: sixteens_sequences.fa containing representative reference
    sequences used

Notes:
- Assembly sequences determine the genus; corrected reads are only used to
  calculate fold coverage.
- Subprocess calls are shell-quoted for compatibility with run_subprocess.
- Concurrency is managed via ThreadPoolExecutor at sample granularity.
- Metadata is stored on sample.sixteens to align with project patterns.
"""

from __future__ import annotations

# Standard library imports
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import logging
import os
import shlex
from glob import glob
from typing import Dict, List, Optional

# Third-party imports
from Bio import SeqIO

# Local/project imports
from olctools.accessoryFunctions.accessoryFunctions import (
    make_path,
    run_subprocess,
)
from olctools.accessoryFunctions.metadata import CustomBox

__author__ = 'adamkoziol'


def sixteens(
    *,  # enforce keyword-only
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    allow_soft_clips: bool = False,
    coverage_threshold: float = 0.0,
) -> List[CustomBox]:
    """Run the SixteenS pipeline on a set of samples.

    Args:
        log_file: Path to central log file.
        logger: Logger instance for messages.
        metadata: List of sample metadata objects.
        reference_file_path: Path to reference databases root.
        report_path: Output reports directory.
        threads: Max worker threads at sample level.
        allow_soft_clips: Whether to accept internal soft clips in parsing.
        coverage_threshold: Minimum (positives / subject length) required to count
            a subject toward genus determination (0.0 disables filtering).

    Returns:
        Updated list of sample metadata with sixteens results.
    """

    # Log the start of the 16S analyses
    logger.info('Performing 16S analyses')
    # Silence unused warnings if not referenced directly below
    del log_file

    # Validate report directory
    os.makedirs(report_path, exist_ok=True)

    # Stage 0: ensure BLAST DB
    _ensure_blast_db(
        logger=logger,
        reference_file_path=reference_file_path,
    )

    # Prepare per-sample attributes
    for sequence in metadata:
        _set_metadata_attributes(
            logger=logger,
            reference_file_path=reference_file_path,
            sample=sequence,
        )
        # Store soft-clip and coverage policy on sample
        sequence.sixteens.allow_soft_clips = bool(allow_soft_clips)
        sequence.sixteens.coverage_threshold = float(coverage_threshold)

    # Stage 1: prepare the assembly query
    _run_stage_parallel(
        logger=logger,
        metadata=metadata,
        stage_name='prepare_assembly',
        func=_prepare_assembly_input,
    )

    # Stage 6: BLAST
    _run_stage_parallel(
        logger=logger,
        metadata=metadata,
        stage_name='blast',
        func=_run_blast,
    )

    # Stage 7: Parse BLAST to infer genus
    _run_stage_parallel(
        logger=logger,
        metadata=metadata,
        stage_name='parse_blast',
        func=_parse_blast,
    )

    # Stage 8: Map to genus targets
    _run_stage_parallel(
        logger=logger,
        metadata=metadata,
        stage_name='mapping',
        func=_map_to_genus,
        threads=threads,
    )

    # Stage 9: Parse mapping and write reports
    _write_reports(
        logger=logger,
        metadata=metadata,
        report_path=report_path,
    )

    return metadata


def _set_metadata_attributes(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    reference_file_path: str,
    sample: CustomBox,
) -> None:
    """
    Create sixteens attributes and paths on the sample.

    Args:
        logger: Logger instance.
        reference_file_path: Path to references root.
        report_path: Directory for reports.
        sample: Sample metadata object.
    """
    # Attach sixteens container
    if not sample.key_exists('sixteens'):
        sample.sixteens = CustomBox()

    # Paths
    sample.sixteens.output_dir = os.path.join(
        sample.general.output_directory,
        'sixteens',
    )
    os.makedirs(sample.sixteens.output_dir, exist_ok=True)

    sample.sixteens.logout = os.path.join(
        sample.sixteens.output_dir,
        'logout.txt',
    )
    sample.sixteens.logerr = os.path.join(
        sample.sixteens.output_dir,
        'logerr.txt',
    )

    # Reference target root and bait file
    sample.sixteens.target_path = os.path.join(
        reference_file_path,
        'sixteens_full',
    )
    bait_dir = os.path.join(sample.sixteens.target_path, 'bait')
    bait_candidates = (
        glob(os.path.join(bait_dir, '*.fa'))
        + glob(os.path.join(bait_dir, '*.fasta'))
    )
    sample.sixteens.baitfile = bait_candidates[0] if bait_candidates else ''
    if not sample.sixteens.baitfile:
        logger.warning('No bait FASTA found for sample %s', sample.name)

    # Derived paths
    sample.sixteens.baited_fastq = os.path.join(
        sample.sixteens.output_dir,
        'sixteens_targetMatches.fastq',
    )
    sample.sixteens.subsampled_fastq = os.path.join(
        sample.sixteens.output_dir,
        'sixteens_subsampled.fastq',
    )
    sample.sixteens.assembly_file = ''
    sample.sixteens.fasta = os.path.join(
        sample.sixteens.output_dir,
        'sixteens_subsampled.fasta',
    )
    sample.sixteens.blastreport = os.path.join(
        sample.sixteens.output_dir,
        'sixteens_blast.tsv',
    )
    sample.sixteens.mapping_prefix = os.path.join(
        sample.sixteens.output_dir,
        'sixteens_mapping',
    )
    sample.sixteens.mapping_bam = sample.sixteens.mapping_prefix + '.bam'
    sample.sixteens.mapping_sam = sample.sixteens.mapping_prefix + '.sam'

    # Result attributes
    sample.sixteens.sortedgenera = 'ND'
    sample.sixteens.genus = 'ND'
    sample.sixteens.sequences = {}
    sample.sixteens.sixteens_match = ''
    sample.sixteens.gene = 'ND'
    sample.sixteens.fold_coverage = None


def _run_stage_parallel(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    metadata: List[CustomBox],
    stage_name: str,
    func,
    threads: Optional[int] = None,
) -> None:
    """Run a sample-level stage in parallel across metadata.

    Args:
        logger: Logger instance.
        metadata: List of samples.
        stage_name: Descriptive name for logging.
        func: Callable(sample) -> None, executed per sample.
        threads: Optional max workers; defaults to len(metadata).
    """
    logger.info('Starting stage: %s', stage_name)
    max_workers = threads or max(1, len(metadata))
    futures = []
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        for sample in metadata:
            futures.append(executor.submit(func, sample=sample, logger=logger))
        for future in as_completed(futures):
            exc = future.exception()
            if exc:
                logger.error('Stage %s error: %s', stage_name, exc)


def _prepare_assembly_input(
    *,
    sample: CustomBox,
    logger: logging.Logger,
) -> None:
    """Select the sample's best assembly as the BLAST query."""
    assembly_file = getattr(sample.general, 'best_assembly_file', '')
    if (
        not assembly_file
        or assembly_file == 'NA'
        or not os.path.isfile(assembly_file)
    ):
        sample.sixteens.assembly_file = ''
        logger.warning('No best assembly for 16S BLAST: %s', sample.name)
        return

    sample.sixteens.assembly_file = assembly_file


def _bait_reads(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """Bait reads against the 16S reference using bbduk or mirabait.

    Args:
        sample: The sample to process.
        logger: Logger instance for logging.
    """
    # Best-effort; skip if already done
    if os.path.isfile(sample.sixteens.baited_fastq):
        return

    # Check for input reads
    reads = getattr(sample.general, 'trimmed_corrected_fastq_files', [])
    if not reads:
        logger.warning('No input reads for sample %s', sample.name)
        return

    # bbduk.sh call
    cmd = [
        'bbduk.sh',
        f'in={reads[0]}',
        f'outm={sample.sixteens.baited_fastq}',
        f'ref={sample.sixteens.baitfile}',
        'k=49',
        'fixjunk',
        'threads=1',  # leave global parallelism to executor
    ]
    if len(reads) > 1:
        cmd[1] = f'in1={reads[0]}'
        cmd.insert(2, f'in2={reads[1]}')
    logger.debug(' '.join(cmd))
    run_subprocess(command=shlex.join(cmd))
    return


def _reverse_bait_reads(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """
    Optional reverse-bait. Skip quietly if tools are unavailable.

    Args:
        sample: The sample to process.
        logger: Logger instance for logging.
    """
    # Return if FASTQ missing or already done
    if not os.path.isfile(sample.sixteens.baited_fastq):
        return
    # Produce a cleaned file to avoid replacing original
    rev_bait = os.path.join(
        sample.sixteens.output_dir, 'sixteens_targetMatches_rev.fastq'
    )

    # Skip if already done
    if os.path.isfile(rev_bait):
        return

    # Set the command for bbduk.sh
    cmd = [
        'bbduk.sh',
        f'in={sample.sixteens.baited_fastq}',
        f'outm={rev_bait}',
        f'ref={sample.sixteens.baitfile}',
        'k=19',
        'maskmiddle=t',
        'threads=1',
    ]
    logger.debug(' '.join(cmd))
    run_subprocess(command=shlex.join(cmd))
    # Replace baited_fastq pointer with reverse-bait output
    sample.sixteens.baited_fastq = rev_bait


def _subsample_reads(
    *,
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """Subsample ~1000 reads from baited FASTQ and output FASTA.

    Preferred path: reformat.sh directly to FASTA with samplereadstarget.
    Fallback (if reformat.sh missing) is currently not implemented here;
    could be extended to use seqtk if needed.
    """
    if os.path.isfile(sample.sixteens.fasta):
        return

    # Check for source FASTQ
    source = (
        sample.sixteens.baited_fastq
        if os.path.isfile(sample.sixteens.baited_fastq)
        else getattr(sample.general, 'trimmed_corrected_fastq_files', [''])[0]
    )
    if not source or not os.path.isfile(source):
        logger.warning('No FASTQ to subsample for %s', sample.name)
        return

    # Set the command for reformatting
    cmd = [
        'reformat.sh',
        f'in={source}',
        f'out={sample.sixteens.fasta}',
        'samplereadstarget=1000',
        'overwrite=t',
    ]
    logger.debug(' '.join(cmd))
    run_subprocess(command=shlex.join(cmd))
    return


def _ensure_blast_db(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    reference_file_path: str
) -> None:
    """
    Create BLAST DB from bait FASTA if not present.

    Args:
        logger: Logger instance for logging.
        reference_file_path: Path to the reference file.
    """

    # Set target path for bait FASTA
    target_path = os.path.join(
        reference_file_path,
        "sixteens_full",
        'bait'
    )

    # Find bait FASTA
    bait_candidates = glob(os.path.join(target_path, "*.fa")) + glob(
        os.path.join(target_path, "*.fasta")
    )

    # Select bait FASTA
    bait = bait_candidates[0] if bait_candidates else ""
    if not bait or not os.path.isfile(bait):
        return
    nin = bait + '.nin'
    if os.path.isfile(nin):
        return

    # Set the command for makeblastdb
    cmd = ['makeblastdb', '-in', bait, '-dbtype', 'nucl']
    logger.debug(' '.join(cmd))
    run_subprocess(command=shlex.join(cmd))
    if not os.path.isfile(nin):
        raise RuntimeError(f'makeblastdb did not create its index: {nin}')


def _run_blast(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """
    Run blastn of the sample assembly against bait DB (outfmt 6 TSV).

    Args:
        sample: The sample data.
        logger: The logger instance.
    """
    # Skip if already done
    if os.path.isfile(sample.sixteens.blastreport):
        return

    # Warn if the selected assembly is missing
    assembly_file = sample.sixteens.assembly_file
    if not assembly_file or not os.path.isfile(assembly_file):
        logger.warning('No assembly for BLAST: %s', sample.name)
        return

    # Set the name of the BLAST DB
    db = sample.sixteens.baitfile

    # Warn if no DB
    if not db or not os.path.isfile(db):
        logger.warning('No BLAST DB/bait for %s', sample.name)
        return

    # Keep this synchronized with _parse_blast and _top_blast_identity.
    outfmt_fields = (
        '6 qseqid sseqid positive mismatch gaps evalue bitscore slen length '
        'qstart qend qseq sstart send sseq nident'
    )

    # Set the command for blastn
    cmd = [
        'blastn',
        '-query', assembly_file,
        '-db', db,
        '-max_target_seqs', '1',
        '-outfmt', outfmt_fields,
        '-num_threads', '1',
        '-out', sample.sixteens.blastreport
    ]
    logger.debug(' '.join(cmd))
    run_subprocess(command=shlex.join(cmd))
    if not os.path.isfile(sample.sixteens.blastreport):
        raise RuntimeError(
            f'BLAST completed without creating its report: '
            f'{sample.sixteens.blastreport}'
        )


def _genus_from_reference_title(title: str) -> str:
    """Extract genus from legacy GI or accession-pipe-title FASTA headers."""
    if '|' in title:
        taxonomy = title.rsplit('|', 1)[-1].strip()
    else:
        tokens = title.split()
        taxonomy = ' '.join(tokens[1:]) if len(tokens) > 1 else ''
    return taxonomy.split(maxsplit=1)[0] if taxonomy else 'ND'


def _parse_blast(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> None:
    """Parse BLAST TSV and infer genus.

    Field indices (must match _run_blast outfmt):
    0 qseqid, 1 sseqid, 2 positive, 3 mismatch, 4 gaps, 5 evalue,
    6 bitscore, 7 slen, 8 length, 9 qstart, 10 qend, 11 qseq,
    12 sstart, 13 send, 14 sseq, 15 nident.

    Args:
        sample: The sample data.
        logger: The logger instance.
    """
    # Set the path to the BLAST report
    report = sample.sixteens.blastreport

    # Handle missing report
    if not os.path.isfile(report):
        sample.sixteens.sortedgenera = 'ND'
        sample.sixteens.genus = 'ND'
        return

    # Build accession -> title map from bait FASTA (once per sample run)
    accession_title: Dict[str, str] = {}
    if sample.sixteens.baitfile and os.path.isfile(sample.sixteens.baitfile):
        try:
            for rec in SeqIO.parse(sample.sixteens.baitfile, 'fasta'):
                # Header pattern: gi|...|ref|ACCESSION| <TITLE>
                header = rec.description
                parts_h = header.split()
                if parts_h:
                    accession_token = parts_h[0]
                    accession_title[accession_token] = header
        except (OSError, ValueError) as exc:
            logger.debug('Failed parsing bait FASTA headers: %s', exc)

    # Aggregators
    genus_counts: Dict[str, int] = {}
    top_bits: Dict[str, float] = {}
    # Per-subject aggregates
    subj_pos: Dict[str, int] = {}
    subj_slen: Dict[str, int] = {}
    subj_best_bits: Dict[str, float] = {}
    subj_best_identity: Dict[str, float] = {}
    subj_genus: Dict[str, str] = {}

    with open(report, 'r', encoding='utf-8') as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            # Expect 16 fields (indices 0-15) per outfmt spec
            if len(parts) < 16:
                continue
            sseqid = parts[1]
            try:
                positives = int(parts[2])
                bits = float(parts[6])
                slen = int(parts[7])
                alignment_length = int(parts[8])
                identical_bases = int(parts[15])
            except (ValueError, IndexError):
                continue
            if slen <= 0 or alignment_length <= 0:
                continue
            # Recover full title if present
            title_line = accession_title.get(sseqid, sseqid)
            genus = _genus_from_reference_title(title_line)
            if genus == 'ND':
                continue

            # Subject-level aggregates
            subj_pos[sseqid] = subj_pos.get(sseqid, 0) + positives
            if sseqid not in subj_slen:
                subj_slen[sseqid] = slen
            if bits > subj_best_bits.get(sseqid, float('-inf')):
                subj_best_bits[sseqid] = bits
                subj_best_identity[sseqid] = (
                    identical_bases / alignment_length
                ) * 100.0
            subj_genus[sseqid] = genus

    # Apply coverage threshold filtering at subject level
    threshold = getattr(sample.sixteens, 'coverage_threshold', 0.0)
    valid_subjects = []
    for sid, pos in subj_pos.items():
        slen = subj_slen.get(sid, 0)
        if slen <= 0:
            continue
        cov = pos / slen
        if cov >= threshold:
            valid_subjects.append(sid)

    # Tally genera from valid subjects
    for sid in valid_subjects:
        genus = subj_genus.get(sid, 'ND')
        if genus == 'ND':
            continue
        genus_counts[genus] = genus_counts.get(genus, 0) + 1
        top_bits[genus] = max(
            subj_best_bits.get(sid, 0.0),
            top_bits.get(genus, 0.0),
        )

    # Handle no valid genera
    if not genus_counts:
        sample.sixteens.sortedgenera = 'ND'
        sample.sixteens.genus = 'ND'
        return

    # Sort genera by top bitscore, then count, then name (legacy style)
    sorted_genera = sorted(
        genus_counts.items(),
        key=lambda kv: (
            -top_bits.get(kv[0], 0.0),
            -kv[1],
            kv[0],
        ),
    )

    # Store sorted genera and chosen genus (top of list)
    sample.sixteens.sortedgenera = ','.join([g for g, _ in sorted_genera])
    sample.sixteens.genus = sorted_genera[0][0]

    # Determine percent identity from the best-scoring HSP for the best
    # subject of the chosen genus.
    chosen_genus = sample.sixteens.genus
    genus_subjects = [
        sid for sid in valid_subjects
        if subj_genus.get(sid) == chosen_genus
    ]

    # Find the best subject for the chosen genus
    if genus_subjects:
        best_subject = max(
            genus_subjects,
            key=lambda sid: subj_best_bits.get(sid, float('-inf')),
        )
        sample.sixteens.best_subject = best_subject
        sample.sixteens.sixteens_match = accession_title.get(
            best_subject, best_subject
        )
        sample.sixteens.gene = best_subject  # accession token
        sample.sixteens.percent_identity = subj_best_identity.get(best_subject)
    else:
        sample.sixteens.percent_identity = None
    logger.debug(
        'Parsed BLAST for %s: top genus %s; sorted: %s',
        sample.name,
        sample.sixteens.genus,
        sample.sixteens.sortedgenera,
    )


def _map_to_genus(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger,
    threads: int = 1
) -> None:
    """
    Map reads to genus-specific targets with bowtie2 and samtools.

    Args:
        sample: The sample data.
        logger: The logger instance.
        threads: Number of threads to use for bowtie2.
    """
    # Skip if genus not determined
    if sample.sixteens.genus in ('ND', '', None):
        return

    # Locate genus FASTA
    genus_dir = os.path.join(
        sample.sixteens.target_path, 'genera', sample.sixteens.genus
    )
    fasta_candidates = glob(os.path.join(genus_dir, '*.fa')) + glob(
        os.path.join(genus_dir, '*.fasta')
    )
    if not fasta_candidates:
        logger.warning('No genus FASTA for %s (%s)', sample.name,
                       sample.sixteens.genus)
        return
    ref_fasta = fasta_candidates[0]

    # Build bowtie2 index if needed
    idx_prefix = sample.sixteens.mapping_prefix
    bwt2_index_files = [idx_prefix + ext for ext in ('.1.bt2', '.1.bt2l')]
    have_index = any(os.path.isfile(f) for f in bwt2_index_files)
    if not have_index:
        # Set the command for bowtie2-build
        cmd_idx = ['bowtie2-build', ref_fasta, idx_prefix]
        logger.debug(' '.join(cmd_idx))
        run_subprocess(command=shlex.join(cmd_idx))
        if not any(os.path.isfile(path) for path in bwt2_index_files):
            raise RuntimeError(
                f'bowtie2-build did not create an index for {ref_fasta}'
            )

    # Run bowtie2
    # Reads are used only for the coverage metric, not genus identification.
    reads = getattr(sample.general, 'trimmed_corrected_fastq_files', [])
    if not isinstance(reads, (list, tuple)):
        reads = []
    reads = [
        read for read in reads
        if read and read != 'NA' and os.path.isfile(read)
    ]
    if not reads:
        logger.warning('No corrected reads for 16S coverage: %s', sample.name)
        return

    if len(reads) >= 2:
        bwt2_cmd = [
            'bowtie2', '-x', idx_prefix, '-1', reads[0], '-2', reads[1],
            '-S', sample.sixteens.mapping_sam, '-p', str(max(1, threads)),
        ]
    else:
        inp = reads[0]
        bwt2_cmd = [
            'bowtie2', '-x', idx_prefix, '-U', inp,
            '-S', sample.sixteens.mapping_sam, '-p', str(max(1, threads)),
        ]
    logger.debug(' '.join(bwt2_cmd))
    run_subprocess(command=shlex.join(bwt2_cmd))
    if not os.path.isfile(sample.sixteens.mapping_sam):
        raise RuntimeError(
            f'bowtie2 completed without creating a SAM file for {sample.name}'
        )

    # samtools sort and index
    sort_cmd = [
        'samtools', 'sort', '-o', sample.sixteens.mapping_bam,
        sample.sixteens.mapping_sam,
    ]
    logger.debug(' '.join(sort_cmd))
    run_subprocess(command=shlex.join(sort_cmd))
    if not os.path.isfile(sample.sixteens.mapping_bam):
        raise RuntimeError(
            f'samtools sort did not create a BAM file for {sample.name}'
        )

    index_cmd = ['samtools', 'index', sample.sixteens.mapping_bam]
    logger.debug(' '.join(index_cmd))
    run_subprocess(command=shlex.join(index_cmd))
    if not os.path.isfile(sample.sixteens.mapping_bam + '.bai'):
        raise RuntimeError(
            f'samtools index did not create a BAM index for {sample.name}'
        )


def _write_reports(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    metadata: List[CustomBox],
    report_path: str
) -> None:
    """Create sixteens.tsv and sixteens_sequences.fa in report_path.

    Adds Gene (subject accession) and FoldCoverage (mean mapped depth) columns.

    Args:
        logger: Logger instance.
        metadata: List of sample metadata.
        report_path: Directory for reports.
    """

    # Prepare report paths
    make_path(report_path)
    tsv_path = os.path.join(report_path, 'sixteens.tsv')
    seq_path = os.path.join(report_path, 'sixteens_sequences.fa')

    header = ['Strain', 'Gene', 'PercentIdentity', 'Genus', 'FoldCoverage']
    rows: List[List[str]] = []

    # Collect sequences used (first sequence of genus FASTA)
    records_to_write: List[SeqIO.SeqRecord] = []

    for sample in metadata:
        # Percent identity: use stored value from BLAST parsing if available
        pid = getattr(sample.sixteens, 'percent_identity', None)
        if pid is None:
            pid = _top_blast_identity(sample=sample)

        # Gene (subject accession token)
        gene = getattr(sample.sixteens, 'gene', 'ND') or 'ND'

        # Fold coverage: mean mapped depth from BAM (compute once & store)
        fcov = getattr(sample.sixteens, 'fold_coverage', None)
        if fcov is None:
            fcov = _mean_coverage(sample=sample, logger=logger)
            sample.sixteens.fold_coverage = fcov

        rows.append([
            sample.name,
            gene,
            f'{pid:.2f}' if pid is not None else 'ND',
            sample.sixteens.genus or 'ND',
            f'{fcov:.2f}' if fcov is not None else 'ND',
        ])

        # Sequence export: first record from genus FASTA if present
        genus_dir = os.path.join(
            sample.sixteens.target_path, 'genera', sample.sixteens.genus
        )
        fasta_candidates = glob(os.path.join(genus_dir, '*.fa')) + glob(
            os.path.join(genus_dir, '*.fasta')
        )
        if fasta_candidates:
            try:
                for rec in SeqIO.parse(fasta_candidates[0], 'fasta'):
                    rec.id = f'{sample.name}_16S'
                    rec.description = ''
                    records_to_write.append(rec)
                    break
            except (OSError, ValueError) as exc:
                logger.debug('Failed reading FASTA for %s: %s',
                             sample.name, exc)

    # Write TSV
    with open(tsv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(header)
        writer.writerows(rows)

    # Write sequences
    if records_to_write:
        with open(seq_path, 'w', encoding='utf-8') as f:
            SeqIO.write(records_to_write, f, 'fasta')


def _top_blast_identity(
    *,  # Enforce keyword arguments
    sample: CustomBox
) -> Optional[float]:
    """Fallback percent identity calculation.

    Normally percent identity is computed and stored during _parse_blast
    tied to the chosen genus. This function is retained for backward
    compatibility when parse step did not set sample.sixteens.percent_identity.
    It recalculates using best bitscore subject across all records.

    Args:
        sample: The sample data.

    Returns:
        Percent identity as float, or None if not computable.
    """
    # Extract the BLAST report path
    path = sample.sixteens.blastreport
    if not os.path.isfile(path):
        return None

    # Initialize aggregators
    subj_best_bits: Dict[str, float] = {}
    subj_best_identity: Dict[str, float] = {}

    # Parse the BLAST report
    with open(path, 'r', encoding='utf-8') as f:
        # Iterate lines
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')

            # Expect 16 fields (indices 0-15) per outfmt spec
            if len(parts) < 16:
                continue

            # Extract relevant fields
            sseqid = parts[1]
            try:
                bits = float(parts[6])
                alignment_length = int(parts[8])
                identical_bases = int(parts[15])
            except (ValueError, IndexError):
                continue
            if alignment_length <= 0:
                continue

            # Track best bitscore per subject
            if bits > subj_best_bits.get(sseqid, float('-inf')):
                subj_best_bits[sseqid] = bits
                subj_best_identity[sseqid] = (
                    identical_bases / alignment_length
                ) * 100.0

    # No subjects found
    if not subj_best_identity:
        return None

    # Pick subject with highest bitscore
    best_subject = max(subj_best_bits.items(), key=lambda kv: kv[1])[0]
    return subj_best_identity.get(best_subject)


def _mean_coverage(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> Optional[float]:
    """
    Compute mean coverage using samtools depth on BAM.

    Args:
        sample: The sample data.
        logger: The logger instance.

    Returns:
        Mean coverage as float, or None if not computable.
    """

    # Extract BAM path
    bam = sample.sixteens.mapping_bam
    if not os.path.isfile(bam):
        return None

    # Set the command for samtools depth
    cmd = ['samtools', 'depth', bam]
    out, err = run_subprocess(command=shlex.join(cmd))
    if err:
        logger.warning(
            'samtools depth reported an error for %s: %s',
            sample.name,
            err.strip(),
        )

    # Parse output for mean depth
    try:
        # Initialize accumulators
        total = 0
        count = 0

        # Iterate lines
        for line in out.splitlines():

            # Expect 3 tab-delimited fields: ref, pos, depth
            parts = line.split('\t')

            # Expect 3 tab-delimited fields: ref, pos, depth
            if len(parts) == 3:

                # Accumulate depth
                total += int(parts[2])
                count += 1
        return (total / count) if count else None
    except (ValueError, IndexError) as exc:
        logger.debug('Failed to parse depth for %s: %s', sample.name, exc)
        return None
