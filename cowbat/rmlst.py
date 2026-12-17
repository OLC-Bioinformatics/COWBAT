#!/usr/env/python3

"""
Perform rMLST analyses on raw reads using KMA
"""

# Standard imports
from concurrent.futures import as_completed, ThreadPoolExecutor
import logging
import os
import sqlite3
from typing import (
    Dict,
    List,
    Tuple
)

# Third-party imports
from Bio import SeqIO
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files
from cowbat.rmlst_sqlite import (
    _get_rmlst_profiles,
    _sqlite_database
)

__author__ = 'adamkoziol'


def rmlst(
    *,  # Enforce keyword arguments
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int
) -> List[CustomBox]:
    """
    Perform rMLST analyses on raw reads using KMA

    Args:
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        metadata (CustomBox): List of metadata objects for the samples.
        reference_file_path (str): Path to the reference database.
        report_path (str): Path to save the report.
        threads (int): Number of threads to use.

    Returns:
        CustomBox: Updated metadata after all processing steps.
    """
    # Ensure that the SQLite reference database exists
    rmlst_database, profile = _sqlite_database(
        logger=logger,
        reference_file_path=reference_file_path
    )

    # Get rMLST gene names
    rmlst_genes = _get_rmlst_genes(profile_path=profile)

    # Set the path to the rMLST database
    rmlst_database_path = os.path.join(
        reference_file_path,
        'rmlst',
    )

    # Run the KMA analyses on the samples
    _run_kma_analyses(
        log_file=log_file,
        logger=logger,
        metadata=metadata,
        rmlst_genes=rmlst_genes,
        rmlst_database_path=rmlst_database_path,
        threads=threads
    )

    # Load the SQLite database
    conn = sqlite3.connect(rmlst_database)

    # Set the name of the report
    report = os.path.join(
        report_path,
        'rmlst.tsv'
    )

    # Delete the report if it exists
    if os.path.isfile(report):
        os.remove(report)

    # Parse the KMA results and get matching profiles
    _parse_results_and_get_profiles(
        conn=conn,
        logger=logger,
        metadata=metadata,
        report=report
    )

    # Close database connection
    conn.close()

    return metadata


def _run_kma_analyses(
    *,  # Enforce keyword arguments
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    rmlst_genes: set[str],
    rmlst_database_path: str,
    threads: int
) -> None:
    """
    Run the KMA analyses on the samples

    Args:
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        metadata (List[CustomBox]): List of metadata objects for the samples.
        rmlst_genes (set[str]): Set of rMLST gene names.
        rmlst_database_path (str): Path to the rMLST database.
        threads (int): Number of threads to use.
    """
    for sample in metadata:
        # Create the necessary attributes for the metadata objects
        sample = _set_metadata_attributes(
            reference_file_path=rmlst_database_path,
            sample=sample,
            threads=threads
        )

        # Run the KMA command on the filtered database
        _run_kma_command(
            log_file=log_file,
            logger=logger,
            sample=sample
        )

        # Ensure that all the rMLST genes are present in the sample
        unmapped = _identify_unmapped_genes(
            logger=logger,
            rmlst_genes=rmlst_genes,
            sample=sample
        )

        # If there are unmapped genes, filter the database
        if unmapped:
            best_alleles = _gene_specific_rmlst_database(
                log_file=log_file,
                logger=logger,
                sample=sample,
                rmlst_database_path=rmlst_database_path,
                threads=threads,
                unmapped_genes=unmapped
            )

            # Update the report with the best allele calls
            _update_report(
                best_alleles=best_alleles,
                logger=logger,
                sample=sample
            )


def _run_kma_command(
    *,  # Enforce keyword arguments
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox
) -> None:
    """
    Run the KMA command on the filtered database

    Args:
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        sample (CustomBox): Metadata object for the sample.
    """
    if not os.path.isfile(sample.rmlst.report):
        command = ' '.join(sample.commands.rmlst)
        # Log the command
        logger.debug(command)
        out, err = run_subprocess(
            command=command
        )
        # Write the command and the outputs to the log files
        write_to_log_files(
            command=command,
            err=err,
            log_file=log_file,
            logger=logger,
            out=out,
            program='rmlst',
            sample=sample
        )
        if not os.path.isfile(sample.rmlst.report):
            raise FileNotFoundError(
                'KMA completed without creating the expected rMLST report: '
                f'{sample.rmlst.report}. stderr: {err.strip()}'
            )


def _parse_results_and_get_profiles(
    *,  # Enforce keyword arguments
    conn: sqlite3.Connection,
    logger: logging.Logger,
    metadata: CustomBox,
    report: str
) -> None:
    """
    Parse the KMA results and get matching profiles

    Args:
        conn: SQLite database connection
        logger: Logger object
        metadata: List of metadata objects for the samples
        report: Path to the KMA rMLST report
    """
    for sample in metadata:
        # Parse the KMA results
        sample = _parse_kma_results(
            logger=logger,
            sample=sample
        )
        # Get matching profiles
        sample = _get_rmlst_profiles(
            conn=conn,
            logger=logger,
            report=report,
            sample=sample
        )


def _get_rmlst_genes(
    *,  # Enforce keyword arguments
    profile_path: str
) -> set[str]:
    """
    Extract rMLST gene names from profile file header

    Args:
        profile_path: Path to profile.txt

    Returns:
        Set of BACT* gene names
    """
    with open(profile_path, 'r', encoding='utf-8') as rmlst_database:
        header = rmlst_database.readline().strip().split('\t')
    return {col for col in header if col.startswith('BACT')}


def _set_metadata_attributes(
    *,  # Enforce keyword arguments
    reference_file_path: str,
    sample: CustomBox,
    threads: int
) -> CustomBox:
    """
    Create attributes for the metadata objects

    Args:
        reference_file_path (str): Path to the reference database
        sample (CustomBox): Metadata object for the sample
        threads (int): Number of threads to use

    Returns:
        CustomBox: Updated metadata object
    """
    # Set the rMLST database
    rmlst_database = os.path.join(
        reference_file_path,
        'rmlst'
    )

    # Create the rMLST attribute
    if not sample.key_exists('rmlst'):
        sample.rmlst = CustomBox()

    # Create the rMLST directory attribute
    sample.rmlst.output_dir = os.path.join(
        sample.general.output_directory,
        'rmlst'
    )

    # Create the output directory
    os.makedirs(sample.rmlst.output_dir, exist_ok=True)

    # Set the name of the KMA rMLST report
    sample.rmlst.report = os.path.join(
        sample.rmlst.output_dir,
        'rmlst.res'
    )

    # Set the name of the KMA rMLST analyses
    sample.rmlst.outputs = os.path.join(
        sample.rmlst.output_dir,
        'rmlst'
    )

    # Set the KMA rMLST system call
    sample.commands.rmlst = [
        'kma',
        '-ipe', *sample.general.trimmed_corrected_fastq_files,
        '-o', sample.rmlst.outputs,
        '-t_db', rmlst_database,
        '-t', str(threads),   # Threading
        '-ID', '50',          # Low threshold for imperfect matches
        '-mem_mode',          # Memory mode
        '-a'                  # All alignments
    ]
    return sample


def _identify_unmapped_genes(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    rmlst_genes: set[str],
    sample: CustomBox
) -> set[str]:
    """
    Identify genes that are not mapped to the sample

    Args:
        logger (logging.Logger): Logger object
        rmlst_genes (set[str]): Set of rMLST gene names
        sample (CustomBox): Metadata object for the sample

    Returns:
        set[str]: Set of genes that are not mapped to the sample
    """
    # Create a list of all templates in the counts file
    genes = set()

    # Parse the KMA results
    with open(sample.rmlst.report, 'r', encoding='utf-8') as res_file:
        # Skip header
        next(res_file)
        # Iterate over the lines in the file
        for line in res_file:

            fields = line.strip().split('\t')

            # Extract the allele
            allele = fields[0]

            # Extract the gene name
            gene = allele.split('_')[0]

            # Extract the identity
            identity = float(fields[4])

            # Add the gene to the set if the identity is 100%
            if identity == 100.0:
                # Add the gene to the set
                genes.add(gene)

    # Use a set comparison to identify genes that do not have a match in the
    # KMA outputs
    unmapped_genes = rmlst_genes - genes

    # Log the results
    logger.debug(
        'Sample: %s, unmapped genes: %s',
        sample.name, unmapped_genes
    )

    return unmapped_genes


def _gene_specific_rmlst_database(
    *,  # Enforce keyword arguments
    log_file: str,
    logger: logging.Logger,
    rmlst_database_path: str,
    sample: CustomBox,
    threads: int,
    unmapped_genes: set[str],
) -> Dict[str, str]:
    """
    Create a FASTA file of the unmapped alleles

    Args:
        log_file (str): Path to the
        logger (logging.Logger): Logger object
        rmlst_database_path (str): Path to the rMLST database
        sample (CustomBox): Metadata object for the sample
        threads (int): Number of threads
        unmapped_genes (set[str]): Set of unmapped gene names
        num_alleles (int): Maximum number of alleles to include in
            sub-databases

    Returns:
        Dict[str, str]: Dictionary of gene names and best allele calls
    """

    best_alleles_dict = {}
    # Iterate over the unmapped genes
    for gene in unmapped_genes:
        # Create the FASTA file
        gene_database_path, gene_alleles = _link_rmlst_gene_file(
            gene=gene,
            logger=logger,
            sample=sample,
            rmlst_database_path=rmlst_database_path
        )

        # Set the KMA database name
        gene_database_name = os.path.join(
            gene_database_path,
            gene
        )

        # Log the paths
        logger.debug('gene_database_path: %s', gene_database_path)
        logger.debug('gene_database_name: %s', gene_database_name)

        # Create and run KMA index command
        _create_and_run_kma_index(
            gene_database_name=gene_database_name,
            gene_alleles=gene_alleles,
            log_file=log_file,
            logger=logger,
            sample=sample
        )

        # Create and run KMA gene command
        gene_specific_report = _create_and_run_kma_gene_command(
            gene_database_name=gene_database_name,
            gene_database_path=gene_database_path,
            log_file=log_file,
            logger=logger,
            sample=sample,
            threads=threads
        )

        # Log the gene-specific report path
        logger.debug('gene_specific_report: %s', gene_specific_report)

        # Parse the KMA results to extract all matches exceeding the p-value
        # threshold
        best_alleles, best_line = _filter_database(
            gene=gene,
            gene_alleles=gene_alleles,
            gene_database_path=gene_database_path,
            gene_specific_report=gene_specific_report,
            log_file=log_file,
            logger=logger,
            sample=sample,
            threads=threads
        )

        if best_alleles and best_line:
            best_alleles_dict[best_alleles] = best_line
        else:
            logger.debug(
                'No best allele identified for gene %s (best_alleles=%s).',
                gene,
                best_alleles
            )
    return best_alleles_dict


def _create_and_run_kma_index(
    *,  # Enforce keyword arguments
    gene_database_name: str,
    gene_alleles: str,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox
) -> None:
    """
    Create and run KMA index command

    Args:
        gene_database_name (str): Name of the gene database
        gene_alleles (str): Path to the gene-specific FASTA file
        log_file (str): Path to the log file
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample
    """
    kma_gene_index_command = (
        f'kma index -i {gene_alleles} -o {gene_database_name}'
    )

    # Log the command
    logger.debug(kma_gene_index_command)

    # KMA requires all of these files to use the gene-specific database.
    index_files = [
        f'{gene_database_name}.name',
        f'{gene_database_name}.length.b',
        f'{gene_database_name}.seq.b',
        f'{gene_database_name}.comp.b'
    ]
    if not all(os.path.isfile(path) for path in index_files):
        out, err = run_subprocess(
            command=kma_gene_index_command
        )

        # Write the command and the outputs to the log files
        write_to_log_files(
            command=kma_gene_index_command,
            err=err,
            log_file=log_file,
            logger=logger,
            out=out,
            program='rmlst',
            sample=sample
        )

        missing_index_files = [
            path for path in index_files if not os.path.isfile(path)
        ]
        if missing_index_files:
            raise FileNotFoundError(
                'KMA completed without creating the required gene-specific '
                f'index files: {", ".join(missing_index_files)}. '
                f'stderr: {err.strip()}'
            )


def _create_and_run_kma_gene_command(
    *,  # Enforce keyword arguments
    gene_database_name: str,
    gene_database_path: str,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
    threads: int
) -> str:
    """
    Create and run KMA gene command

    Args:
        gene_database_name (str): Name of the gene database
        gene_database_path (str): Path to the gene database
        log_file (str): Path to the log file
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample
        threads (int): Number of threads to use

    Returns:
        str: Path to the gene-specific KMA report
    """
    kma_gene_command = (
        'kma '
        f'-ipe {" ".join(sample.general.trimmed_corrected_fastq_files)} '
        f'-o {gene_database_name} '
        f'-t_db {gene_database_name} '
        f'-t {threads} '    # Threading
        '-mem_mode '        # Memory mode
        '-sasm '            # Skip alignment
        '-ck'               # Count k-mers over pseudo alignment
    )

    # Log the command
    logger.debug("KMA gene command: %s", kma_gene_command)

    # Set the name of the report
    gene_specific_report = f'{gene_database_name}.res'

    # Log the paths
    logger.debug("gene_database_path: %s", gene_database_path)
    logger.debug("gene_database_name: %s", gene_database_name)
    logger.debug("gene_specific_report: %s", gene_specific_report)

    # Run the KMA command on the gene database
    if not os.path.isfile(gene_specific_report):
        out, err = run_subprocess(
            command=kma_gene_command
        )

        # Write the command and the outputs to the log files
        write_to_log_files(
            command=kma_gene_command,
            err=err,
            log_file=log_file,
            logger=logger,
            out=out,
            program='rmlst',
            sample=sample
        )
        if not os.path.isfile(gene_specific_report):
            raise FileNotFoundError(
                'KMA completed without creating the expected gene-specific '
                f'rMLST report: {gene_specific_report}. '
                f'stderr: {err.strip()}'
            )

    return gene_specific_report


def _link_rmlst_gene_file(
    *,  # Enforce keyword arguments
    gene: str,
    logger: logging.Logger,
    rmlst_database_path: str,
    sample: CustomBox
) -> Tuple[str, str]:
    """
    Create a symlink to the rMLST gene file in the sample directory

    Args:
        gene (str): Name of the gene
        logger (logging.Logger): Logger object
        rmlst_database_path (str): Path to the rMLST database
        sample (CustomBox): Metadata object for the sample

    Returns:
        Tuple[str, str]: Path to the gene database and the filtered FASTA file
    """

    # Set the name and path of the gene file
    gene_file = os.path.join(
        rmlst_database_path,
        f'{gene}.tfa'
    )

    # Set the path to the gene database
    gene_database_path = os.path.join(
        sample.rmlst.output_dir,
        gene
    )

    # Create the directory
    os.makedirs(gene_database_path, exist_ok=True)

    # Set the path to the filtered rMLST database
    gene_alleles = os.path.join(
        gene_database_path,
        f'{gene}.fasta'
    )

    # Create a symlink to the gene file
    try:
        os.symlink(
            gene_file,
            gene_alleles
        )
        # Log the symlink creation
        logger.debug('Created symlink to %s', gene_alleles)
    except FileExistsError:
        logger.debug('Symlink to %s already exists', gene_alleles)

    return gene_database_path, gene_alleles


def _filter_database(
    *,  # Enforce keyword arguments
    gene: str,
    gene_alleles: str,
    gene_database_path: str,
    gene_specific_report: str,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox,
    threads: int,
    max_alleles: int = 1,
    p_value_threshold: float = 1.0e-20
) -> Tuple[str, str]:
    """
    Filter the rMLST database to only include loci present in the sample

    Args:
        gene (str): Name of the unmapped gene
        gene_alleles (str): Path to the gene-specific FASTA file
        gene_database_path (str): Path to the gene database
        gene_specific_report (str): Path to the gene-specific KMA report
        log_file (str): Path to the log file
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample
        threads (int): Number of threads to use
        max_alleles (int): Maximum number of alleles to include in the
            sub-databases. Default is 1
        p_value_threshold (float): P-value threshold for filtering alleles

    Returns:
        Tuple[str, str]: Path to the gene database and the filtered FASTA file
    """
    # Log the gene-specific report path
    logger.debug(
        'Filtering database with gene-specific report: %s',
        gene_specific_report
    )
    logger.debug('gene_database_path: %s', gene_database_path)
    logger.debug('gene_alleles: %s', gene_alleles)

    # Parse the KMA report and extract all the alleles that exceed the p-value
    # threshold
    alleles = _extract_alleles(
        gene_specific_report=gene_specific_report,
        p_value_threshold=p_value_threshold
    )

    if not alleles:
        logger.debug('No alleles pass p-value threshold for gene %s', gene)
        return '', ''  # Signal no refinement

    # Set the path to the filtered rMLST database
    gene_database_path = gene_database_path + '_filtered'
    os.makedirs(gene_database_path, exist_ok=True)

    # Extract the sequence of the alleles from the gene-specific FASTA file
    sequences = _extract_sequences(
        gene_alleles=gene_alleles,
        alleles=alleles
    )

    if not sequences:
        logger.debug(
            'No sequences extracted for gene %s (possible mismatch).', gene
        )
        return '', ''

    # Determine the number of sub-databases to create (ceiling division)
    num_sub_databases = (len(sequences) + max_alleles - 1) // max_alleles

    # Initialize lists to store the KMA commands and report files
    kma_commands, report_files = _create_sub_databases(
        gene=gene,
        gene_database_path=gene_database_path,
        sequences=sequences,
        max_alleles=max_alleles,
        log_file=log_file,
        logger=logger,
        sample=sample
    )

    # Run KMA commands in parallel
    _run_kma_commands_in_parallel(
        kma_commands=kma_commands,
        report_files=report_files,
        threads=threads
    )

    # Process each sub-database to find the best allele call
    best_allele, best_line = _process_sub_databases(
        gene=gene,
        gene_database_path=gene_database_path,
        num_sub_databases=num_sub_databases,
        logger=logger
    )

    return best_allele, best_line


def _extract_alleles(
    *,  # Enforce keyword arguments
    gene_specific_report: str,
    p_value_threshold: float
) -> set[str]:
    """
    Extract alleles from the KMA report that exceed the p-value threshold

    Args:
        gene_specific_report (str): Path to the gene-specific KMA report
        p_value_threshold (float): P-value threshold for filtering alleles

    Returns:
        set[str]: Set of alleles that exceed the p-value threshold
    """
    alleles = set()
    with open(gene_specific_report, 'r', encoding='utf-8') as res_file:
        # Skip header
        next(res_file)
        # Iterate over the lines in the file
        for line in res_file:
            fields = line.strip().split('\t')
            template = fields[0]
            p_value = float(fields[-1])
            # Check if the p-value is below the threshold
            if p_value < p_value_threshold:
                # Add the allele to the set
                alleles.add(template)
    return alleles


def _extract_sequences(
    *,  # Enforce keyword arguments
    gene_alleles: str,
    alleles: set[str]
) -> List[SeqIO.SeqRecord]:
    """
    Extract sequences of the alleles from the gene-specific FASTA file

    Args:
        gene_alleles (str): Path to the gene-specific FASTA file
        alleles (set[str]): Set of alleles to extract

    Returns:
        List[SeqIO.SeqRecord]: List of sequences for the alleles
    """
    sequences = []
    with open(gene_alleles, 'r', encoding='utf-8') as fasta_file:
        records = SeqIO.parse(fasta_file, 'fasta')
        for record in records:
            if record.id in alleles:
                sequences.append(record)
    return sequences


def _create_sub_databases(
    *,  # Enforce keyword arguments
    gene: str,
    gene_database_path: str,
    sequences: List[SeqIO.SeqRecord],
    max_alleles: int,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox
) -> Tuple[List[list], List[str]]:
    """
    Create sub-databases for the alleles

    Args:
        gene (str): Name of the unmapped gene
        gene_database_path (str): Path to the gene database
        sequences (List[SeqIO.SeqRecord]): List of sequences for the alleles
        max_alleles (int): Maximum number of alleles to include in the
            sub-databases
        log_file (str): Path to the log file
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample

    Returns:
        Tuple[List[str], List[str]]: Lists of KMA commands and report files
    """
    kma_commands = []
    report_files = []

    # Ceiling division to get number of sub-databases
    num_sub_databases = (
        (len(sequences) + max_alleles - 1) // max_alleles
    ) if sequences else 0
    logger.debug(
        'Gene %s split into %d sub-databases',
        gene,
        num_sub_databases
    )

    for database_number in range(num_sub_databases):
        # Set the path to the sub-database
        sub_database = os.path.join(
            gene_database_path,
            f'{gene}_{database_number}.fasta'
        )

        # Log the sub-database creation
        logger.debug('Creating sub-database: %s', sub_database)

        # Write the alleles to the sub-database file
        # Slice selection
        slice_records = sequences[
            database_number * max_alleles: (
                database_number + 1
            ) * max_alleles
        ]
        if not slice_records:
            continue  # Skip empty
        _write_alleles_to_sub_database(
            sub_database=sub_database,
            sequences=slice_records
        )

        # Index the sub-database
        sub_database_index = os.path.join(
            gene_database_path,
            f'{gene}_{database_number}'
        )

        # Create and run the KMA index command for the sub-database
        _create_and_run_kma_sub_index(
            sub_database=sub_database,
            sub_database_index=sub_database_index,
            log_file=log_file,
            logger=logger,
            sample=sample
        )

        # Set the name of the sub-database report
        sub_database_report = f'{sub_database_index}.res'

        # Create the KMA command for the sub-database analysis
        kma_sub_command = _create_kma_sub_command(
            sub_database_index=sub_database_index,
            sample=sample
        )

        # Log the command
        logger.debug(' '.join(kma_sub_command))

        # Store commands for parallel execution
        kma_commands.append(kma_sub_command)
        report_files.append(sub_database_report)

    return kma_commands, report_files


def _write_alleles_to_sub_database(
    *,  # Enforce keyword arguments
    sub_database: str,
    sequences: List[SeqIO.SeqRecord],
) -> None:
    """
    Write the alleles to the sub-database file

    Args:
        sub_database (str): Path to the sub-database file
        sequences (List[SeqIO.SeqRecord]): List (slice) of sequences for the
    """
    # sequences is already the correct slice; write directly
    with open(sub_database, 'w', encoding='utf-8') as sub_file:
        SeqIO.write(sequences, sub_file, 'fasta')


def _create_and_run_kma_sub_index(
    *,  # Enforce keyword arguments
    sub_database: str,
    sub_database_index: str,
    log_file: str,
    logger: logging.Logger,
    sample: CustomBox
) -> None:
    """
    Create and run the KMA index command for the sub-database

    Args:
        sub_database (str): Path to the sub-database file
        sub_database_index (str): Path to the sub-database index
        log_file (str): Path to the log file
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample
    """
    kma_sub_index_command = (
        f'kma index -i {sub_database} -o {sub_database_index}'
    )

    # Log the command
    logger.debug(kma_sub_index_command)

    # Set the name of the sub-database index output file
    sub_database_index_output = os.path.join(
        os.path.dirname(sub_database_index),
        f'{os.path.basename(sub_database_index)}.name'
    )

    if not os.path.isfile(sub_database_index_output):
        # Run the KMA index command
        out, err = run_subprocess(
            command=kma_sub_index_command
        )

        # Write the command and the outputs to the log files
        write_to_log_files(
            command=kma_sub_index_command,
            err=err,
            log_file=log_file,
            logger=logger,
            out=out,
            program='rmlst',
            sample=sample
        )


def _create_kma_sub_command(
    *,  # Enforce keyword arguments
    sub_database_index: str,
    sample: CustomBox
) -> List[str]:
    """
    Create the KMA command for the sub-database analysis

    Args:
        sub_database_index (str): Path to the sub-database index
        sample (CustomBox): Metadata object for the sample

    Returns:
        List[str]: KMA command for the sub-database analysis (argument list)
    """
    return [
        'kma',
        '-ipe', *sample.general.trimmed_corrected_fastq_files,
        '-o', sub_database_index,
        '-t_db', sub_database_index,
        '-t', '1',          # force single thread per tiny db
        '-ID', '99',
        '-mem_mode'
    ]


def _run_kma_commands_in_parallel(
    *,  # Enforce keyword arguments
    kma_commands: List[list],
    report_files: List[str],
    threads: int
) -> None:
    """
    Run KMA commands in parallel

    Args:
        kma_commands (List[list]): List of KMA commands
        report_files (List[str]): List of report files
        threads: int
    """
    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = [
            executor.submit(
                _run_kma_search,
                kma_command=cmd,
            )
            for cmd, report in zip(kma_commands, report_files)
            if not os.path.isfile(report)
        ]
        for future in as_completed(futures):
            future.result()


def _process_sub_databases(
    *,  # Enforce keyword arguments
    gene: str,
    gene_database_path: str,
    num_sub_databases: int,
    logger: logging.Logger
) -> Tuple[str, str]:
    """
    Process each sub-database to find the best allele call

    Args:
        gene (str): Name of the unmapped gene
        gene_database_path (str): Path to the gene database
        num_sub_databases (int): Number of sub-databases
        logger (logging.Logger): Logger object

    Returns:
        Tuple[str, str]: Best allele and best line
    """
    best_allele = ''
    best_allele_identity = 0.0
    best_line = ''

    for database_number in range(num_sub_databases):
        sub_database_index = os.path.join(
            gene_database_path,
            f'{gene}_{database_number}'
        )
        sub_database_report = f'{sub_database_index}.res'
        if not os.path.isfile(sub_database_report):
            logger.debug(
                'Missing sub-database report (skip): %s', sub_database_report
            )
            continue
        with open(sub_database_report, 'r', encoding='utf-8') as res_file:
            try:
                header = next(res_file)
                if not header.strip():
                    continue
                for line in res_file:
                    if not line.strip():
                        continue
                    fields = line.strip().split('\t')
                    if len(fields) < 5:
                        continue
                    template = fields[0]
                    try:
                        identity = float(fields[4])
                    except ValueError:
                        continue
                    if identity > best_allele_identity:
                        best_allele = template
                        best_allele_identity = identity
                        best_line = line
                        logger.debug(
                            'Allele: %s, identity: %.1f%%', template, identity
                        )
            except StopIteration:
                continue

    logger.debug(
        'Best allele call: %s, identity: %.1f%%',
        best_allele, best_allele_identity
    )
    return best_allele, best_line


def _run_kma_search(
    *,
    kma_command: List[str],
) -> None:
    """
    Run KMA search and handle logging

    Args:
        kma_command (List[str]): KMA search command (argument list)
    """
    run_subprocess(command=kma_command)


def _update_report(
    *,  # Enforce keyword arguments
    best_alleles: dict[str, str],
    logger: logging.Logger,
    sample: CustomBox
):
    """
    Update the KMA report with the best allele calls

    Args:
        best_alleles (dict[str, str]): Dictionary of gene names and
            best allele calls
        logger (logging.Logger): Logger object
        sample (CustomBox): Metadata object for the sample
    """
    # Read existing lines
    with open(sample.rmlst.report, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    # Parse lines and find insertion points
    updated_lines = [lines[0]]  # Keep header
    current_gene = None

    for line in lines[1:]:  # Skip header
        fields = line.strip().split('\t')
        gene = fields[0].split('_')[0]  # Extract BACT number

        # Check if we need to insert any new results before this gene
        if current_gene != gene:
            for allele, result in best_alleles.items():
                if (
                    allele.split('_')[0] < gene
                    and allele not in [
                        line.split('\t')[0] for line in updated_lines
                    ]
                ):
                    logger.debug('Inserting result: %s', result)
                    updated_lines.append(result)

        # Add current line
        updated_lines.append(line)
        current_gene = gene

    # Add any remaining results at end
    for allele, result in best_alleles.items():
        if allele not in [line.split('\t')[0] for line in updated_lines]:
            updated_lines.append(result + '\n')

    # Write back to file
    with open(sample.rmlst.report, 'w', encoding='utf-8') as updated_file:
        updated_file.writelines(updated_lines)


def _parse_kma_results(
    *,  # Enforce keyword arguments
    cutoff: float = 100.0,
    logger: logging.Logger,
    sample: CustomBox,
) -> CustomBox:
    """Parse KMA rMLST results, grouping multiple alleles by locus.

    Args:
        cutoff: Minimum percent identity threshold
        logger: Logger object
        sample: CustomBox object containing sample metadata

    Returns:
        Updated sample object with parsed results grouped by locus
    """
    # Initialize results structure
    sample.rmlst.results = {}

    with open(sample.rmlst.report, 'r', encoding='utf-8') as res_file:
        next(res_file)
        for line in res_file:
            fields = line.strip().split('\t')

            template = fields[0]
            if '_' not in template:
                continue  # Skip lines without an underscore

            locus = template.split('_')[0]
            allele = template.split('_')[1]
            identity = float(fields[4])
            depth = float(fields[8])

            if identity >= cutoff:
                # Initialize locus dict if needed
                if locus not in sample.rmlst.results:
                    sample.rmlst.results[locus] = {}

                # Store result data
                sample.rmlst.results[locus][allele] = {
                    'identity': identity,
                    'depth': depth,
                    'template_coverage': float(fields[5]),
                    'query_coverage': float(fields[7])
                }

    # Get best allele call for each locus
    sample.rmlst.allele_calls = _get_allele_calls(sample=sample)

    # Log the results
    logger.debug(
        'Sample: %s, results: %s',
        sample.name, sample.rmlst.allele_calls
    )

    return sample


def _get_allele_calls(
    # *, # Enforce keyword arguments
    sample: CustomBox,
) -> dict[str, list[str]]:
    """Extract allele calls meeting depth criteria for each locus.

    Args:
        sample: CustomBox object with parsed rMLST results

    Returns:
        Dictionary mapping locus IDs to lists of matching allele numbers
    """
    allele_calls = {}

    # Iterate over loci and alleles
    for locus, alleles in sample.rmlst.results.items():

        # Store the alleles in the allele_calls dictionary
        allele_calls[locus] = list(alleles.keys())

    return allele_calls
