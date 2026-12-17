#!/usr/bin/env python3

"""Shared checkpointed pipeline runner used by COWBAT entry points."""

import inspect
import multiprocessing
import os
import re
import traceback
from datetime import datetime
from typing import Any, Callable

from cowbat.methods import (
    check_programs,
    initialize_logging,
    read_checkpoint,
    sample_metadata,
    tilde_expand,
    write_checkpoint,
)
from cowbat.version import __version__


def resolve_parental_database_path(
    *, parental_database_path: str, analysis_type: str
) -> str:
    """Return the newest valid suite-version directory under a parent path."""
    if analysis_type not in {"teacup", "cowbat"}:
        raise ValueError("analysis_type must be either 'teacup' or 'cowbat'")

    parent_path = os.path.abspath(os.path.expanduser(parental_database_path))
    if not os.path.isdir(parent_path):
        raise FileNotFoundError(
            f"Parental database path is not a directory: {parent_path}"
        )

    suite_types = (
        ("teacup", "cowbat")
        if analysis_type == "teacup"
        else (analysis_type,)
    )
    for suite_type in suite_types:
        version_pattern = re.compile(
            rf"^{re.escape(suite_type)}-(\d{{6}})$"
        )
        candidates = []
        with os.scandir(parent_path) as entries:
            for entry in entries:
                match = version_pattern.fullmatch(entry.name)
                if not match or not entry.is_dir():
                    continue
                try:
                    datetime.strptime(match.group(1), "%y%m%d")
                except ValueError:
                    continue
                candidates.append((match.group(1), entry.path))

        if candidates:
            return max(candidates, key=lambda candidate: candidate[0])[1]

    expected = (
        "teacup-YYMMDD or cowbat-YYMMDD"
        if analysis_type == "teacup"
        else f"{analysis_type}-YYMMDD"
    )
    raise FileNotFoundError(
        f"No {expected} database directory found in {parent_path}"
    )


class Pipeline:
    """Run a configured sequence of metadata-processing stages."""

    pipeline_name = "COWBAT"
    teacup = False
    checkpoint_filename = ".checkpoint"
    pipeline_version = __version__

    def __init__(
        self,
        *,
        sequence_path: str,
        database_path: str,
        logging_level: str,
        stages: list[tuple[str, Callable[..., Any]]],
        programs: list[str],
        threads: int | None = None,
    ) -> None:
        self.sequence_path = tilde_expand(path=sequence_path)
        self.database_path = tilde_expand(path=database_path)
        if not os.path.isdir(self.sequence_path):
            raise FileNotFoundError(
                f"Sequence path is not a directory: {self.sequence_path}"
            )
        if not os.path.isdir(self.database_path):
            raise FileNotFoundError(
                f"Database path is not a directory: {self.database_path}"
            )
        if threads is not None and threads < 1:
            raise ValueError(
                f"Threads must be at least one; received {threads}."
            )
        self.report_path = os.path.join(self.sequence_path, "reports")
        self.checkpoint_file = os.path.join(
            self.sequence_path,
            self.checkpoint_filename,
        )
        self.log_file = os.path.join(self.sequence_path, "log_file")
        self.error_log_file = os.path.join(self.sequence_path, "error.log")
        self.logger, self.error_logger = initialize_logging(
            error_log_file=self.error_log_file,
            log_file=self.log_file,
            logging_level=logging_level,
        )
        self.logger.info(
            "Welcome to %s version %s",
            self.pipeline_name,
            self.pipeline_version,
        )

        if check_programs(logger=self.logger, programs=programs):
            raise SystemExit

        self.last_step = read_checkpoint(
            checkpoint_file=self.checkpoint_file
        )
        self.logger.info("Starting from step: %s", self.last_step)
        self.pipeline_steps = stages
        self.metadata: list[Any] = []
        self.threads = (
            threads if threads is not None
            else max(1, multiprocessing.cpu_count() - 1)
        )

    def main(self) -> None:
        """Load sample metadata and run the configured stages."""
        self.metadata = self._load_metadata()
        self.run_next_step()

    def _load_metadata(self) -> list[Any]:
        """Load metadata through an entry-point-overridable hook."""
        return sample_metadata(
            error_logger=self.error_logger,
            logger=self.logger,
            metadata=self.metadata,
            sequence_path=self.sequence_path,
        )

    def _write_checkpoint(self, *, step: str) -> None:
        """Write a checkpoint through an entry-point-overridable hook."""
        write_checkpoint(
            checkpoint_file=self.checkpoint_file,
            step=step,
        )

    def run_next_step(self) -> None:
        """Run stages after the last successful checkpoint."""
        start_index = 0
        if self.last_step:
            for index, (step, _) in enumerate(self.pipeline_steps):
                if step == self.last_step:
                    start_index = index + 1
                    break

        for step, method in self.pipeline_steps[start_index:]:
            self.logger.info("Running %s section of COWBAT", step)
            try:
                parameters = inspect.signature(method).parameters
                arguments = {
                    "analysis_type": step,
                    "error_logger": self.error_logger,
                    "commit": self.pipeline_version,
                    "log_file": self.log_file,
                    "logger": self.logger,
                    "metadata": self.metadata,
                    "reference_file_path": self.database_path,
                    "report_path": self.report_path,
                    "sequence_path": self.sequence_path,
                    "teacup": self.teacup,
                    "threads": self.threads,
                }
                filtered_arguments = {
                    key: value for key, value in arguments.items()
                    if key in parameters
                }
                self.metadata = method(**filtered_arguments)
                self._write_checkpoint(step=step)
                self.logger.info("Saved checkpoint at step: %s", step)
            except Exception as exc:
                self.logger.error(
                    "Pipeline terminated due to an error at step '%s': %s",
                    step,
                    exc,
                )
                self.logger.error(traceback.format_exc())
                self.error_logger.error(traceback.format_exc())
                raise
