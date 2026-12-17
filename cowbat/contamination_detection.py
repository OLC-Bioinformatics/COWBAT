#!/usr/bin/env python3

"""
Confindr contamination detection in raw reads
"""

# Standard imports
from collections.abc import Hashable
import logging
import os
from typing import (
    Any,
    Dict,
    List,
    Optional
)

# Third-party imports
import pandas as pd
from olctools.accessoryFunctions.accessoryFunctions import (
    run_subprocess,
    write_to_log_file
)
from olctools.accessoryFunctions.metadata import CustomBox

__author__ = 'adamkoziol'


def contamination_finder(
    *,  # Enforce keyword arguments
    database_path: str,
    input_path: str,
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    debug: bool = False,
    report_path: Optional[str] = None,
    threads: int = 12
) -> List[CustomBox]:
    """
    Helper function to get ConFindr integrated into the assembly pipeline.

    Args:
        database_path (str): Path to the database directory.
        input_path (str): Path to the input directory.
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger object.
        metadata (List[CustomBox]): List of metadata sample objects.
        debug (bool): Whether to keep intermediate files for debugging.
        report_path (Optional[str]): Path to the report directory.
        threads (int): Number of threads to use.
    Returns:
        List[CustomBox]: Updated metadata sample objects.
    """
    logger.info('Calculating contamination in reads')

    # Set the path variables
    report_path = report_path if report_path else os.path.join(
        input_path, 'confindr')

    # Create the report path if required
    os.makedirs(report_path, exist_ok=True)

    confindr_report = os.path.join(
        input_path, 'confindr', 'confindr_report.csv')
    pipeline_report = os.path.join(report_path, 'confindr_report.tsv')

    # Only proceed if the ConFindr report doesn't exist
    if not os.path.isfile(confindr_report):
        run_confindr(
            database_path=database_path,
            debug=debug,
            log_file=log_file,
            logger=logger,
            input_path=input_path,
            reportpath=report_path,
            threads=threads,
        )

    # Load the ConFindr report into a dictionary using pandas
    confindr_results = load_confindr_report(confindr_report=confindr_report)

    # Process the ConFindr results for each sample
    metadata = process_confindr_results(
        confindr_results=confindr_results,
        logger=logger,
        metadata=metadata,
    )

    # Write the processed results to the pipeline report
    write_pipeline_report(
        metadata=metadata,
        pipeline_report=pipeline_report
    )

    return metadata


def run_confindr(
    *,  # Enforce keyword arguments
    database_path: str,
    debug: bool,
    log_file: str,
    input_path: str,
    logger: logging.Logger,
    reportpath: str,
    threads: int
) -> None:
    """
    Run ConFindr to detect contamination in reads.

    Args:
        database_path (str): Path to the database directory.
        debug (bool): Whether to keep intermediate files for debugging.
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger object.
        input_path (str): Path to the input directory.
        reportpath (str): Path to the report directory.
        threads (int): Number of threads to use.
    Returns:
        None
    """
    os.makedirs(reportpath, exist_ok=True)
    logger.debug('Running ConFindr for input directory: %s', input_path)

    # Create the necessary paths
    output_path = os.path.join(input_path, "confindr")
    confindr_database_path = _prepare_confindr_database(
        database_path=database_path
    )
    _remove_incompatible_confindr_screen_cache(
        output_path=output_path,
        logger=logger,
    )

    # Construct the ConFindr system call
    system_call = (
        f'confindr.py -i {input_path} -o {output_path} -t {threads} --rmlst '
        f'-d {confindr_database_path}'
    )

    # Keep the files if the debug option is specified
    if debug:
        system_call += ' -k'

    # Run the ConFindr system call
    out, err = run_subprocess(command=system_call)
    write_to_log_file(
        out=system_call,
        err=system_call,
        log_file=log_file
    )
    write_to_log_file(
        out=out,
        err=err,
        log_file=log_file,
        sample_log=None,
        sample_err=None
    )
    confindr_report = os.path.join(output_path, 'confindr_report.csv')
    if not os.path.isfile(confindr_report):
        raise FileNotFoundError(
            f'ConFindr completed without creating its report: '
            f'{confindr_report}'
        )
    logger.info('Contamination detection complete!')


def _remove_incompatible_confindr_screen_cache(
    *,
    output_path: str,
    logger: logging.Logger,
) -> None:
    """Remove cached Mash screens with IDs ConFindr cannot parse."""
    for directory, _, filenames in os.walk(output_path):
        for filename in filenames:
            if not filename.endswith('_screen.tab'):
                continue

            screen_path = os.path.join(directory, filename)
            with open(screen_path, 'r', encoding='utf-8') as screen_file:
                incompatible = any(
                    len(fields := line.rstrip('\n').split('\t')) < 5
                    or len(fields[4].split('/')) < 3
                    for line in screen_file
                    if line.strip()
                )
            if incompatible:
                os.remove(screen_path)
                logger.warning(
                    'Removing incompatible cached ConFindr Mash screen: %s',
                    screen_path,
                )


def _prepare_confindr_database(*, database_path: str) -> str:
    """Expose the installed databases in the flat layout ConFindr expects."""
    database_files = {
        'Escherichia_db_cgderived.fasta': os.path.join(
            database_path, 'ConFindr', 'Escherichia_db_cgderived.fasta'
        ),
        'Listeria_db_cgderived.fasta': os.path.join(
            database_path, 'ConFindr', 'Listeria_db_cgderived.fasta'
        ),
        'Salmonella_db_cgderived.fasta': os.path.join(
            database_path, 'ConFindr', 'Salmonella_db_cgderived.fasta'
        ),
        'refseq.msh': os.path.join(
            database_path, 'ConFindr', 'refseq.msh'
        ),
        'rMLST_combined.fasta': os.path.join(
            database_path, 'rMLST', 'rMLST_combined.fasta'
        ),
    }
    confindr_database_path = os.path.join(database_path, '.confindr')
    os.makedirs(confindr_database_path, exist_ok=True)

    for filename, source_path in database_files.items():
        if not os.path.isfile(source_path):
            raise FileNotFoundError(
                f'Required ConFindr database file was not found: {source_path}'
            )

        link_path = os.path.join(confindr_database_path, filename)
        if os.path.lexists(link_path):
            if os.path.islink(link_path):
                if os.path.realpath(link_path) == os.path.realpath(source_path):
                    continue
                os.unlink(link_path)
            else:
                raise FileExistsError(
                    f'ConFindr database path points to an unexpected file: '
                    f'{link_path}'
                )
        os.symlink(source_path, link_path)

    return confindr_database_path


def load_confindr_report(
    *,  # Enforce keyword arguments
    confindr_report: str,
) -> Dict[Hashable, Any]:
    """
    Load the ConFindr report into a dictionary using pandas.

    Args:
        confindr_report (str): Path to the ConFindr report.

    Returns:
        Dict[str, Dict[str, Any]]: Dictionary containing ConFindr results.
    """
    return pd.read_csv(confindr_report, index_col=0).T.to_dict()


def process_confindr_results(
    *,  # Enforce keyword arguments
    confindr_results: Dict[Hashable, Any],
    logger: logging.Logger,
    metadata: List[CustomBox],
) -> List[CustomBox]:
    """
    Process the ConFindr results for each sample.

    Args:
        confindr_results (Dict[Hashable, Any]): Dictionary containing
        ConFindr results.
        logging (logging.Logger): Logger object.
        metadata (List[CustomBox]): List of metadata sample objects.
    Returns:
        List[CustomBox]: Updated metadata sample objects.
    """
    if not metadata or not confindr_results:
        logger.warning('No metadata or ConFindr results to process.')
        return metadata

    for sample in metadata:
        logger.debug(
            'Processing ConFindr results for sample: %s',
            sample.name)
        sample.confindr = CustomBox()

        # Iterate through the dictionary to find the outputs for each sample
        for line in confindr_results:
            if sample.name not in line:
                continue

            # Set the values using the appropriate keys as the attributes
            genus = confindr_results[line]['Genus']
            sample.confindr.genus = (
                genus if isinstance(genus, str) else 'ND'
            )
            status = confindr_results[line]['ContamStatus']
            if isinstance(genus, str) and genus.strip().casefold() == \
                    'error processing sample':
                sample.confindr.num_contaminated_snvs = 'ND'
                sample.confindr.contamination_status = 'Error'
                sample.confindr.percent_contamination = 'ND'
                sample.confindr.percent_contamination_std = 'ND'
                continue

            sample.confindr.num_contaminated_snvs = \
                confindr_results[line]['NumContamSNVs']

            # Handle percent contamination calculations
            sample.confindr.percent_contamination = get_confindr_value(
                result_line=confindr_results[line],
                key='PercentContam',
                default=0
            )
            sample.confindr.percent_contamination_std = get_confindr_value(
                result_line=confindr_results[line],
                key='PercentContamStandardDeviation',
                default=0
            )

            if status is True or (
                isinstance(status, str) and status.strip().casefold() == 'true'
            ):
                sample.confindr.contamination_status = 'Contaminated'
            elif status is False or (
                isinstance(status, str)
                and status.strip().casefold() == 'false'
            ):
                sample.confindr.contamination_status = 'Clean'
            else:
                sample.confindr.contamination_status = status

    return metadata


def get_confindr_value(
    *,
    result_line: Dict[str, Any],
    key: str,
    default: Any
) -> Any:
    """
    Get a value from the ConFindr result line, handling missing keys.

    Args:
        result_line (Dict[str, Any]): Dictionary containing a line of ConFindr
        results.
        key (str): Key to look up in the result line.
        default (Any): Default value to return if the key is missing or invalid

    Returns:
        Any: Value from the result line or the default value.
    """
    try:
        value = result_line[key]
        return value if str(value) != 'nan' else default
    except KeyError:
        return default


def write_pipeline_report(
    *,  # Enforce keyword arguments
    metadata: List[CustomBox],
    pipeline_report: str
) -> None:
    """
    Write the processed ConFindr results to the pipeline report.

    Args:
        metadata (List[CustomBox]): List of metadata sample objects.
        pipeline_report (str): Path to the pipeline report.
    """
    with open(pipeline_report, 'w', encoding='utf-8') as tsv:
        data = 'Strain\tGenus\tNumContamSNVs\tContamStatus\tPercentContam\t' \
            'PercentContamSTD\n'
        for sample in metadata:
            data += (
                f'{sample.name}\t'
                f'{sample.confindr.genus}\t'
                f'{sample.confindr.num_contaminated_snvs}\t'
                f'{sample.confindr.contamination_status}\t'
                f'{sample.confindr.percent_contamination}\t'
                f'{sample.confindr.percent_contamination_std}\n'
            )
        tsv.write(data)
