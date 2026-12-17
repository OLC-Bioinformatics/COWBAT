"""Tests for read-based SeqSero2 integration."""

import csv
import logging
import shlex
from pathlib import Path
from unittest.mock import patch

import pytest
from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.seqsero2 import _parse_seqsero2_result, seqsero2


SEQsero_OUTPUT = (
    "O antigen prediction\t9\n"
    "H1 antigen prediction (fliC)\tg\n"
    "H2 antigen prediction (fljB)\t-\n"
    "Predicted subspecies\tenterica\n"
    "Predicted antigenic profile\t9:g:-\n"
    "Predicted serotype\tTyphimurium\n"
    "Note: example note\n"
)


def _sample(tmp_path, *, genus="Salmonella", paired=True):
    """Create sample metadata and real FASTQ placeholders."""
    read_files = []
    for suffix in ("_R1.fastq", "_R2.fastq") if paired else ("_R1.fastq",):
        read_file = tmp_path / f"sample{suffix}"
        read_file.write_text("@read\nACGT\n+\n!!!!\n", encoding="utf-8")
        read_files.append(str(read_file))

    return CustomBox({
        "name": "sample",
        "general": {
            "reference_genus": genus,
            "trimmed_corrected_fastq_files": read_files,
            "output_directory": str(tmp_path / "sample-output"),
        },
    })


def _write_result_from_command(command):
    """Simulate SeqSero2 writing its expected output file."""
    command_parts = shlex.split(command)
    output_dir = Path(command_parts[command_parts.index("-d") + 1])
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "SeqSero_result.txt").write_text(
        SEQsero_OUTPUT,
        encoding="utf-8",
    )
    return "SeqSero2 stdout", "SeqSero2 stderr"


def test_parse_seqsero2_result_maps_serotype_fields(tmp_path):
    """Parse SeqSero2's labels, including H antigen and note fields."""
    result_file = tmp_path / "SeqSero_result.txt"
    result_file.write_text(SEQsero_OUTPUT, encoding="utf-8")

    result = _parse_seqsero2_result(result_file=str(result_file))

    assert result == {
        "o_antigen_prediction": "9",
        "h1_antigen_prediction": "g",
        "h2_antigen_prediction": "-",
        "predicted_subspecies": "enterica",
        "predicted_antigenic_profile": "9:g:-",
        "predicted_serotype": "Typhimurium",
        "note": "example note",
    }


def test_seqsero2_runs_paired_reads_without_an_assembly(tmp_path):
    """Use paired corrected reads and report the resulting serotype."""
    sample = _sample(tmp_path)
    report_path = tmp_path / "reports"

    with patch(
        "cowbat.seqsero2.run_subprocess",
        side_effect=_write_result_from_command,
    ) as run_subprocess, patch("cowbat.seqsero2.write_to_log_files"):
        result = seqsero2(
            log_file="pipeline.log",
            logger=logging.getLogger("seqsero2-test"),
            metadata=[sample],
            report_path=str(report_path),
            threads=4,
        )

    assert result == [sample]
    command = shlex.split(run_subprocess.call_args.kwargs["command"])
    assert command[command.index("-m") + 1] == "a"
    assert command[command.index("-t") + 1] == "2"
    assert command[command.index("-p") + 1] == "4"
    assert command[command.index("-i") + 1:command.index("-d")] == [
        str(Path(sample.general.trimmed_corrected_fastq_files[0]).resolve()),
        str(Path(sample.general.trimmed_corrected_fastq_files[1]).resolve()),
    ]
    assert set(run_subprocess.call_args.kwargs) == {"command"}
    assert sample.seqsero2.status == "complete"
    assert sample.seqsero2.predicted_serotype == "Typhimurium"

    with open(report_path / "seqsero.tsv", newline="", encoding="utf-8") as handle:
        report_row = next(csv.DictReader(handle, delimiter="\t"))
    assert report_row["Status"] == "complete"
    assert report_row["PredictedSerotype"] == "Typhimurium"

    with open(sample.seqsero2.report, newline="", encoding="utf-8") as handle:
        sample_row = next(csv.DictReader(handle, delimiter="\t"))
    assert sample_row["Status"] == "complete"


def test_seqsero2_uses_single_read_input_type(tmp_path):
    """Pass the SeqSero2 single-end input selector for one FASTQ."""
    sample = _sample(tmp_path, paired=False)

    with patch(
        "cowbat.seqsero2.run_subprocess",
        side_effect=_write_result_from_command,
    ) as run_subprocess, patch("cowbat.seqsero2.write_to_log_files"):
        seqsero2(
            log_file="pipeline.log",
            logger=logging.getLogger("seqsero2-test"),
            metadata=[sample],
            report_path=str(tmp_path / "reports"),
            threads=1,
        )

    command = shlex.split(run_subprocess.call_args.kwargs["command"])
    assert command[command.index("-t") + 1] == "3"


def test_seqsero2_skips_non_salmonella_samples(tmp_path):
    """Do not invoke SeqSero2 for samples outside its supported genus."""
    sample = _sample(tmp_path, genus="Escherichia")

    with patch("cowbat.seqsero2.run_subprocess") as run_subprocess:
        seqsero2(
            log_file="pipeline.log",
            logger=logging.getLogger("seqsero2-test"),
            metadata=[sample],
            report_path=str(tmp_path / "reports"),
            threads=1,
        )

    run_subprocess.assert_not_called()
    assert sample.seqsero2.status == "skipped"
    assert "Salmonella" in sample.seqsero2.reason


def test_seqsero2_marks_missing_output_as_failed(tmp_path):
    """Do not report a successful result if the tool produced no file."""
    sample = _sample(tmp_path)

    with patch(
        "cowbat.seqsero2.run_subprocess",
        return_value=("stdout", "stderr"),
    ), patch("cowbat.seqsero2.write_to_log_files"):
        seqsero2(
            log_file="pipeline.log",
            logger=logging.getLogger("seqsero2-test"),
            metadata=[sample],
            report_path=str(tmp_path / "reports"),
            threads=1,
        )

    assert sample.seqsero2.status == "failed"
    assert "without producing" in sample.seqsero2.error


def test_seqsero2_rejects_nonpositive_thread_count():
    """Fail clearly rather than forwarding an invalid thread count."""
    with pytest.raises(ValueError, match="at least one"):
        seqsero2(
            log_file="pipeline.log",
            logger=logging.getLogger("seqsero2-test"),
            metadata=[],
            report_path="reports",
            threads=0,
        )
