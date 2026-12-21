"""Tests for the KMA-based 16S workflow."""

import csv
import logging
import shlex
from pathlib import Path

from olctools.accessoryFunctions.metadata import CustomBox

from cowbat.sixteens_kma import sixteens_kma


KMA_RESULT_HEADER = (
    "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
    "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\t"
    "q_value\tp_value\n"
)


def test_sixteens_kma_indexes_maps_and_reports_ambiguous_genus(
    tmp_path, monkeypatch
):
    """Map paired reads and avoid a genus call for identical cross-genus refs."""
    reference_file_path = tmp_path / "references"
    reference_path = (
        reference_file_path
        / "sixteens_refseq"
        / "sixteens_full"
    )
    bait_path = reference_path / "bait" / "bacterial_filtered.fa"
    bait_path.parent.mkdir(parents=True)
    sequence = "ACGT" * 50
    bait_path.write_text(
        ">NR_000001.1|Bacillus subtilis 16S ribosomal RNA gene\n"
        f"{sequence}\n"
        ">NR_000002.1|Geobacillus subtilis 16S ribosomal RNA gene\n"
        f"{sequence}\n",
        encoding="utf-8",
    )

    read_paths = []
    for read_name in ("reads_R1.fastq", "reads_R2.fastq"):
        read_path = tmp_path / read_name
        read_path.write_text("@read\nACGT\n+\nIIII\n", encoding="utf-8")
        read_paths.append(str(read_path))

    sample = CustomBox({
        "name": "sample1",
        "general": {
            "output_directory": str(tmp_path / "sample1"),
            "trimmed_corrected_fastq_files": read_paths,
        },
    })
    commands = []

    def fake_run_subprocess(*, command, check):
        assert check is True
        arguments = shlex.split(command)
        commands.append(arguments)
        if arguments[1] == "index":
            prefix = Path(arguments[arguments.index("-o") + 1])
            prefix.parent.mkdir(parents=True, exist_ok=True)
            for suffix in (".name", ".length.b", ".seq.b", ".comp.b"):
                Path(f"{prefix}{suffix}").write_text(
                    "index", encoding="utf-8"
                )
        else:
            output_prefix = Path(arguments[arguments.index("-o") + 1])
            Path(f"{output_prefix}.res").write_text(
                KMA_RESULT_HEADER
                + "NR_000001.1|Bacillus\t900\t0\t200\t99.50\t"
                "80.00\t100.00\t85.00\t12.50\t1.0\t1e-20\n",
                encoding="utf-8",
            )
        return "", ""

    monkeypatch.setattr(
        "cowbat.sixteens_kma.run_subprocess", fake_run_subprocess
    )
    monkeypatch.setattr(
        "cowbat.sixteens_kma.write_to_log_files",
        lambda **_kwargs: None,
    )

    result = sixteens_kma(
        log_file="run.log",
        logger=logging.getLogger("sixteens_kma"),
        metadata=[sample],
        reference_file_path=str(reference_file_path),
        report_path=str(tmp_path / "reports"),
        threads=2,
    )

    assert result == [sample]
    assert len(commands) == 2
    assert commands[0][:4] == [
        "kma",
        "index",
        "-i",
        str(bait_path),
    ]
    assert "-ipe" in commands[1]
    assert "-ConClave" in commands[1]
    assert "-mem_mode" in commands[1]
    assert sample.sixteens_kma.status == "ambiguous_genus"
    assert sample.sixteens_kma.result["candidate_genera"] == [
        "Bacillus",
        "Geobacillus",
    ]

    report_path = tmp_path / "reports" / "sixteens_kma.tsv"
    with report_path.open(encoding="utf-8", newline="") as report_file:
        rows = list(csv.DictReader(report_file, delimiter="\t"))
    assert rows[0]["Template"] == "NR_000001.1|Bacillus"
    assert rows[0]["Genus"] == "Ambiguous"
    assert rows[0]["CandidateGenera"] == "Bacillus;Geobacillus"
    assert rows[0]["PercentIdentity"] == "99.50"
    assert (tmp_path / "reports" / "sixteens_kma_sequences.fa").is_file()


def test_sixteens_kma_marks_sample_without_reads_as_skipped(
    tmp_path, monkeypatch
):
    """Write an explicit skipped result when corrected reads are unavailable."""
    reference_file_path = tmp_path / "references"
    reference_path = (
        reference_file_path
        / "sixteens_refseq"
        / "sixteens_full"
    )
    bait_path = reference_path / "bait" / "bacterial_filtered.fa"
    bait_path.parent.mkdir(parents=True)
    bait_path.write_text(
        ">NR_000001.1|Bacillus subtilis 16S\n" + "ACGT" * 50 + "\n",
        encoding="utf-8",
    )
    sample = CustomBox({
        "name": "sample1",
        "general": {
            "output_directory": str(tmp_path / "sample1"),
            "trimmed_corrected_fastq_files": [],
        },
    })
    monkeypatch.setattr(
        "cowbat.sixteens_kma._ensure_kma_index",
        lambda **_kwargs: str(tmp_path / "kma_index"),
    )

    sixteens_kma(
        log_file="run.log",
        logger=logging.getLogger("sixteens_kma"),
        metadata=[sample],
        reference_file_path=str(reference_file_path),
        report_path=str(tmp_path / "reports"),
        threads=1,
    )

    assert sample.sixteens_kma.status == "skipped"
    report = (tmp_path / "reports" / "sixteens_kma.tsv").read_text(
        encoding="utf-8"
    )
    assert "sample1\tsixteens_refseq\tND\tND\tND\tND" in report
