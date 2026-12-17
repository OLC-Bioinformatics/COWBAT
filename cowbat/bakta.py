#!/usr/env/python3

"""
Annotate genomes with Bakta
"""

# Standard imports
import json
import logging
import os
import shlex
from typing import List

# Third-party imports
from olctools.accessoryFunctions.accessoryFunctions import (
    run_subprocess,
    write_to_log_file
)
from olctools.accessoryFunctions.metadata import CustomBox

__author__ = 'adamkoziol'

BAKTA_DB_SCHEMA_VERSION = 6
BAKTA_IMAGE = (
    'oschwengers/bakta@sha256:'
    'cce1ab4c9f4eb1905f49f74ff15d4fa279af0c8db5c9956a49072d08dc635a61'
)


def bakta(
    *,  # Enforce keyword arguments
    log_file: str,
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    sequence_path: str,
) -> List[CustomBox]:
    """
    Annotation of genomes with Bakta

    Args:
        error_logger (logging.Logger): Logger for recording errors.
        log_file (str): Path to the log file.
        logger (logging.Logger): Logger for recording information.
        metadata (List[CustomBox]): List of metadata objects for the samples.
        reference_file_path (str): Path to the reference database.
        sequence_path (str): Path to the sequence files.

    Returns:
        List[CustomBox]: Updated metadata after all processing steps.

    Raises:
        RuntimeError: If there is an issue with the Bakta analyses.
    """

    # Create the necessary attributes
    metadata = _create_attributes(
        logger=logger,
        metadata=metadata,
        reference_file_path=reference_file_path,
        sequence_path=sequence_path
    )

    for sample in metadata:
        # Run Bakta analyses
        if sample.general.best_assembly_file == 'NA':
            continue

        logger.debug('Running Bakta command %s', sample.commands.bakta)

        # Run Bakta
        out, err = run_subprocess(
            command=sample.commands.bakta,
        )
        if not any(
            filename.lower().endswith(('.gff', '.gff3'))
            for filename in os.listdir(sample.bakta.output_dir)
        ):
            raise RuntimeError(
                f'Bakta completed without creating a GFF report for '
                f'{sample.name} in {sample.bakta.output_dir}'
            )

        # After Bakta finishes, parse GFF to populate gene-count metrics
        _populate_bakta_gene_counts(
            sample=sample,
            logger=logger
        )

        # Write the command to the log file
        write_to_log_file(
            out=sample.commands.bakta,
            err=sample.commands.bakta,
            log_file=log_file,
            sample_log=sample.general.log_out,
            sample_err=sample.general.log_err
        )

        # Write the stdout and stderr to the log file
        write_to_log_file(
            out=out,
            err=err,
            log_file=log_file,
            sample_log=sample.general.log_out,
            sample_err=sample.general.log_err
        )

    return metadata


def _create_attributes(
    *,  # Enforce keyword arguments
    logger: logging.Logger,
    metadata: List[CustomBox],
    reference_file_path: str,
    sequence_path: str
) -> List[CustomBox]:
    """
    Create the necessary attributes for Bakta analyses

    Args:
        logger (logging.Logger): Logger for recording information.
        metadata (List[CustomBox]): List of metadata objects for the samples.
        reference_file_path (str): Path to the reference database.
        sequence_path (str): Path to the sequence files.

    Returns:
        List[CustomBox]: Updated metadata
    """
    # Set the bakta-specific reference file path
    bakta_reference_file_path = os.path.join(
        reference_file_path,
        'bakta',
        'db'
    )
    _validate_bakta_database(database_path=bakta_reference_file_path)

    # Create the necessary attributes
    for sample in metadata:
        sample.bakta = CustomBox()
        sample.bakta.output_dir = os.path.join(
            sample.general.output_directory,
            'bakta'
        )

        # Create the output directory
        os.makedirs(sample.bakta.output_dir, exist_ok=True)

        # Set the docker-specific paths
        sample.bakta.docker_assembly_file = os.path.join(
            '/data',
            'BestAssemblies',
            sample.name + '.fasta'
        )
        sample.bakta.docker_output_dir = os.path.join(
            '/data',
            sample.name,
            'bakta'
        )

        # Create the output directory
        os.makedirs(sample.bakta.output_dir, exist_ok=True)

        # Create the system call
        bakta_command = [
            'bakta',
            '-o',
            sample.bakta.docker_output_dir,
            sample.bakta.docker_assembly_file,
            '--force',
            '--db',
            '/db',
        ]
        docker_command = [
            'docker',
            'run',
            '-v',
            f'{bakta_reference_file_path}:/db',
            '-v',
            f'{sequence_path}:/data',
            '--rm',
            '--entrypoint',
            '/bin/bash',
            BAKTA_IMAGE,
            '-c',
            shlex.join(bakta_command),
        ]
        sample.commands.bakta = shlex.join(docker_command)
        logger.debug(
            'Bakta command for %s: %s', sample.name, sample.commands.bakta
        )

    return metadata


def _validate_bakta_database(*, database_path: str) -> None:
    """Require the full database schema supported by the pinned image."""
    version_path = os.path.join(database_path, 'version.json')
    if not os.path.isfile(version_path):
        raise FileNotFoundError(
            f'Bakta database metadata is missing: {version_path}. '
            'Install the full Bakta database schema 6.'
        )

    try:
        with open(version_path, encoding='utf-8') as version_file:
            version = json.load(version_file)
        major = int(version['major'])
        minor = int(version['minor'])
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise RuntimeError(
            f'Could not read Bakta database version: {version_path}'
        ) from error

    if major != BAKTA_DB_SCHEMA_VERSION or version.get('type') != 'full':
        raise RuntimeError(
            f'Incompatible Bakta database at {database_path}: expected full '
            f'schema {BAKTA_DB_SCHEMA_VERSION}, found {major}.{minor} '
            f'({version.get("type", "unknown")}).'
        )


def _populate_bakta_gene_counts(
    *,  # Enforce keyword arguments
    sample: CustomBox,
    logger: logging.Logger
) -> CustomBox:
    """
    Parse Bakta GFF/GFF3 in sample.bakta.output_dir to fill:
      sample.bakta.predicted_genes_total
      sample.bakta.predicted_genes_over_3000bp
      sample.bakta.predicted_genes_over_1000bp
      sample.bakta.predicted_genes_over_500bp
      sample.bakta.predicted_genes_under_500bp

    Args:
        sample (CustomBox): Sample metadata object.
        logger (logging.Logger): Logger for recording information.

    Returns:
        CustomBox: Updated sample metadata object.
    """
    # Extract the Bakta output directory
    outdir = getattr(sample.bakta, "output_dir", "")

    # If the output directory does not exist, return
    if not outdir or not os.path.isdir(outdir):
        logger.debug(
            "No Bakta output dir for %s", getattr(sample, "name", "unknown")
        )
        return sample

    # Collect any gff/gff3 files
    gffs = [os.path.join(outdir, f) for f in os.listdir(outdir)
            if f.lower().endswith((".gff", ".gff3"))]
    if not gffs:
        logger.debug("No Bakta GFF found for %s in %s", sample.name, outdir)
        return sample

    # Calculate gene counts
    total = over3000 = over1000 = over500 = under500 = 0

    # Parse each GFF file
    for gff in gffs:
        try:
            with open(gff, "r", encoding="utf-8") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 5:
                        continue
                    if parts[2].lower() != "cds":
                        continue
                    try:
                        start = int(parts[3])
                        end = int(parts[4])
                        length = abs(end - start) + 1
                    except IndexError:
                        continue
                    total += 1
                    if length > 3000:
                        over3000 += 1
                    elif length > 1000:
                        over1000 += 1
                    elif length > 500:
                        over500 += 1
                    else:
                        under500 += 1
        except OSError as exc:
            logger.debug("Skipping unreadable GFF %s: %s", gff, exc)

    # Store on sample.bakta
    sample.bakta.predicted_genes_total = total
    sample.bakta.predicted_genes_over_3000bp = over3000
    sample.bakta.predicted_genes_over_1000bp = over1000
    sample.bakta.predicted_genes_over_500bp = over500
    sample.bakta.predicted_genes_under_500bp = under500
    logger.debug("Bakta gene counts for %s: total=%d", sample.name, total)
    logger.debug("Bakta gene counts for %s: >3000bp=%d", sample.name, over3000)
    logger.debug("Bakta gene counts for %s: >1000bp=%d", sample.name, over1000)
    logger.debug("Bakta gene counts for %s: >500bp=%d", sample.name, over500)
    logger.debug("Bakta gene counts for %s: <500bp=%d", sample.name, under500)
    return sample
