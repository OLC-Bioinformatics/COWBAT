#!/usr/bin/env python3

"""Reduced Teacup COWBAT pipeline entry point."""

from argparse import ArgumentParser
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

from cowbat.assemble import assemble
from cowbat.genus_specific_typing import genus_specific_typing
from cowbat.pipeline import Pipeline, resolve_parental_database_path
from cowbat.pipeline import sample_metadata as _pipeline_sample_metadata
from cowbat.pipeline import write_checkpoint as _pipeline_write_checkpoint
from cowbat.quality import quality
from cowbat.quality_report import write_quality_report
from cowbat.report_and_cleanup import report_and_cleanup
from cowbat.stec import stec
from cowbat.teacup_agnostic_typing import teacup_agnostic_typing
from cowbat.teacup_taxonomy import teacup_taxonomy
from cowbat.teacup_version import __version__ as TEACUP_VERSION

# Compatibility names for callers that replace individual Teacup stages.
agnostic_typing = teacup_agnostic_typing
taxonomy = teacup_taxonomy
sample_metadata = _pipeline_sample_metadata
write_checkpoint = _pipeline_write_checkpoint


PROGRAMS = [
    "bbduk.sh", "blastn", "bowtie2", "bowtie2-build", "bwa",
    "confindr.py", "docker", "ectyper", "fastqc", "kma",
    "makeblastdb", "mash", "multiqc", "pilon", "qualimap", "quast.py",
    "reformat.sh", "samtools", "sistr", "SeqSero2_package.py", "skesa",
]


class TeacupCOWBAT(Pipeline):
    """Run preprocessing, assembly, selected taxonomy, and typing stages."""

    pipeline_name = "Teacup COWBAT"
    teacup = True
    checkpoint_filename = ".checkpoint.teacup"
    pipeline_version = TEACUP_VERSION

    def _load_metadata(self):
        return sample_metadata(
            error_logger=self.error_logger,
            logger=self.logger,
            metadata=self.metadata,
            sequence_path=self.sequence_path,
        )

    def _write_checkpoint(self, *, step: str) -> None:
        write_checkpoint(checkpoint_file=self.checkpoint_file, step=step)

    def __init__(
        self,
        sequence_path: str,
        database_path: str,
        logging_level: str,
        threads: int | None = None,
    ) -> None:
        super().__init__(
            sequence_path=sequence_path,
            database_path=database_path,
            logging_level=logging_level,
            stages=[
                ("quality", quality),
                ("assemble", assemble),
                ("taxonomy", taxonomy),
                ("quality_report", write_quality_report),
                ("agnostic_typing", agnostic_typing),
                ("stec", stec),
                ("genus_specific_typing", genus_specific_typing),
                ("report_and_cleanup", report_and_cleanup),
            ],
            programs=PROGRAMS,
            threads=threads,
        )


def cli() -> None:
    """Run the Teacup command-line pipeline."""
    parser = ArgumentParser(
        description="Run the reduced Teacup COWBAT pipeline"
    )
    parser.add_argument(
        "-v", "--version", action="version", version="Teacup COWBAT"
    )
    parser.add_argument("-s", "--sequence_path", required=True)
    database_path_group = parser.add_mutually_exclusive_group(required=True)
    database_path_group.add_argument("-d", "--database_path")
    database_path_group.add_argument(
        "-p", "--parental_database_path", "--parental-database-path",
        dest="parental_database_path",
    )
    parser.add_argument("-t", "--threads", type=int)
    parser.add_argument(
        "-l", "--log",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        default="INFO",
    )
    arguments = parser.parse_args()
    database_path = arguments.database_path
    if arguments.parental_database_path is not None:
        database_path = resolve_parental_database_path(
            parental_database_path=arguments.parental_database_path,
            analysis_type="teacup",
        )
    TeacupCOWBAT(
        sequence_path=arguments.sequence_path,
        database_path=database_path,
        logging_level=arguments.log,
        threads=arguments.threads,
    ).main()


if __name__ == "__main__":
    cli()
