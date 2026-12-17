#!/usr/bin/env python3

"""Remove intermediate Teacup files while preserving useful reports."""

# Standard library imports
import logging
import os
import re
from typing import Iterable

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

__author__ = 'adamkoziol'

REMOVE_PATTERNS = (
    r'\.fastq(?:\.gz)?$',
    r'\.bam$',
    r'\.bai$',
    r'\.bt2$',
    r'\.tab$',
    r'^before',
    r'^baitedtargets',
    r'\.fastg$',
    r'\.gfa$',
    r'\.sam$',
)


def cleanup_intermediate_files(
    *,
    logger: logging.Logger,
    metadata: Iterable[CustomBox],
) -> None:
    """Remove known intermediate files from each Teacup sample directory.

    Reports and metadata files are retained. Corrected reads are also kept
    because they may be required for restarting a later checkpoint.
    """
    logger.info('Removing intermediate files')
    patterns = tuple(re.compile(pattern) for pattern in REMOVE_PATTERNS)
    for sample in metadata:
        output_directory = getattr(sample.general, 'output_directory', None)
        if not output_directory or not os.path.isdir(output_directory):
            continue
        original_reads = _original_read_paths(sample=sample)
        for directory, _, files in os.walk(output_directory):
            for filename in files:
                path = os.path.abspath(os.path.join(directory, filename))
                if path in original_reads:
                    continue
                if not _should_remove(filename=filename, directory=directory,
                                       patterns=patterns):
                    continue
                try:
                    os.remove(path)
                    logger.debug('Removed intermediate file: %s', path)
                except OSError as exc:
                    logger.warning('Could not remove %s: %s', path, exc)


def _original_read_paths(*, sample: CustomBox) -> set[str]:
    """Return normalized paths explicitly identified as input FASTQs."""
    general = getattr(sample, 'general', None)
    paths = set()
    for attribute in ('fastq_files', 'raw_fastq_files', 'input_fastq_files'):
        value = getattr(general, attribute, []) or []
        if isinstance(value, (str, os.PathLike)):
            value = [value]
        paths.update(os.path.abspath(os.fspath(path)) for path in value)
    return paths


def _should_remove(*, filename, directory, patterns) -> bool:
    """Return whether a file matches a removable intermediate pattern."""
    if filename == 'baitedtargets.fa' or 'trimmed_corrected' in filename:
        return False
    if 'coregenome' in directory or 'prophages' in directory:
        return False
    return any(pattern.search(filename) for pattern in patterns)


__all__ = ['cleanup_intermediate_files']