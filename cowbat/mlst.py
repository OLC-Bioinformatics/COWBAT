#!/usr/bin/env python3

"""Perform genus-specific MLST analyses on corrected paired-end reads."""

from glob import glob
from contextlib import redirect_stdout
from io import StringIO
import logging
import os
import shlex
import sqlite3
from Bio import SeqIO
from Bio.Seq import Seq
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox
from olctools.database_setup import get_mlst

from cowbat.methods import write_to_log_files
from cowbat.mlst_sqlite import ensure_mlst_sqlite_database, get_mlst_profiles


ST_COLUMN_CANDIDATES = (
    "ST", "SequenceType", "Sequence Type", "sequence_type", "st"
)
PROFILE_METADATA_COLUMNS = {
    "clonal_complex", "clonalcomplex", "clonal complex", "cc",
    "species", "genus", "notes",
}
PUBMLST_SCHEME_BY_GENUS = {
    "citrobacter": "Citrobacter freundii",
}


def mlst(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
) -> list[CustomBox]:
    """Run genus-specific MLST analyses for genera present in the run."""
    if threads < 1:
        raise ValueError(
            f"MLST threads must be at least one; received {threads}."
        )

    os.makedirs(report_path, exist_ok=True)
    for report in glob(os.path.join(report_path, "mlst*.tsv")):
        os.remove(report)

    mlst_root = os.path.join(reference_file_path, "MLST")
    if not os.path.isdir(reference_file_path):
        raise FileNotFoundError(
            f"Reference database root does not exist: "
            f"{reference_file_path}"
        )
    os.makedirs(mlst_root, exist_ok=True)

    genus_directories = _discover_genus_directories(mlst_root=mlst_root)
    required_genera = _get_required_database_genera(
        genus_directories=genus_directories,
        metadata=metadata,
    )
    logger.info(
        "MLST databases required for this run: %s",
        ", ".join(sorted(required_genera.values())) or "none",
    )

    prepared_databases: dict[str, str] = {}
    database_errors: dict[str, str] = {}
    for genus_key, database_genus in required_genera.items():
        genus_directories.setdefault(genus_key, database_genus)
        genus_database_path = os.path.join(mlst_root, database_genus)
        try:
            _ensure_mlst_definition(
                genus=database_genus,
                genus_database_path=genus_database_path,
                logger=logger,
            )
            prepared_databases[genus_key] = _ensure_kma_database(
                genus_database_path=genus_database_path,
                logger=logger,
            )
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            database_errors[genus_key] = str(exc)
            logger.exception(
                "Could not prepare the MLST KMA database for genus %s",
                database_genus,
            )

    individual_report = os.path.join(report_path, "mlst.tsv")
    for sample in metadata:
        try:
            _process_sample(
                database_errors=database_errors,
                genus_directories=genus_directories,
                individual_report=individual_report,
                log_file=log_file,
                logger=logger,
                mlst_root=mlst_root,
                prepared_databases=prepared_databases,
                report_path=report_path,
                sample=sample,
                threads=threads,
            )
        except (
            FileNotFoundError, OSError, RuntimeError, sqlite3.Error, ValueError
        ) as exc:
            logger.exception("MLST analysis failed for sample %s", sample.name)
            if not sample.key_exists("mlst"):
                sample.mlst = CustomBox()
            sample.mlst.status = "failed"
            sample.mlst.error = str(exc)

    return metadata


def _process_sample(
    *,
    database_errors: dict[str, str],
    genus_directories: dict[str, str],
    individual_report: str,
    log_file: str,
    logger: logging.Logger,
    mlst_root: str,
    prepared_databases: dict[str, str],
    report_path: str,
    sample: CustomBox,
    threads: int,
) -> None:
    """Run MLST for one sample and append that sample to ``mlst.tsv``."""
    reference_genus = _get_reference_genus(sample=sample)
    if not reference_genus:
        _skip_sample(
            logger=logger,
            reason="No reference genus was available.",
            sample=sample,
        )
        return

    genus_key = reference_genus.casefold()
    database_genus = genus_directories.get(genus_key)
    if database_genus is None:
        _skip_sample(
            logger=logger,
            reason=f"No MLST database is available for genus {reference_genus}.",
            sample=sample,
        )
        return

    reads = list(
        getattr(sample.general, "trimmed_corrected_fastq_files", [])
    )
    if not reads:
        _skip_sample(
            logger=logger,
            reason="No corrected FASTQ files were available.",
            sample=sample,
        )
        return
    if len(reads) < 2:
        _skip_sample(
            logger=logger,
            reason=(
                "MLST expects paired-end corrected reads, but "
                f"{len(reads)} read file(s) were available."
            ),
            sample=sample,
        )
        return

    if genus_key in database_errors:
        raise RuntimeError(
            "The genus-specific MLST database could not be prepared: "
            f"{database_errors[genus_key]}"
        )
    if genus_key not in prepared_databases:
        raise RuntimeError(
            "The required genus-specific MLST database was not prepared: "
            f"{database_genus}"
        )

    genus_database_path = os.path.join(mlst_root, database_genus)
    _set_metadata_attributes(
        database_genus=database_genus,
        genus_database_path=genus_database_path,
        sample=sample,
        threads=threads,
    )

    profile_path = _find_profile_file(
        genus_database_path=genus_database_path
    )
    sample.mlst.profile = profile_path
    sample.mlst.loci = _get_profile_loci(profile_path=profile_path)
    sample.mlst.kma_database = prepared_databases[genus_key]

    # ConClave 2 improves assignment of reads shared by closely related
    # alleles. The downstream parser remains strict: accepted allele calls
    # must have 100% template identity and 100% template coverage.
    sample.commands.mlst = [
        "kma", "-ipe", *reads[:2],
        "-o", sample.mlst.output_prefix,
        "-t_db", sample.mlst.kma_database,
        "-t", str(threads),
        "-ID", "50",
        "-ConClave", "2",
        "-mem_mode", "-a",
    ]
    _run_kma_command(log_file=log_file, logger=logger, sample=sample)
    _parse_kma_results(logger=logger, sample=sample)

    # KMA can distribute short-read evidence among highly redundant allele
    # templates. If exact raw-read calls are missing, retry with the assembled
    # genome and use only exact, full-template assembly calls to fill the
    # missing loci. Existing raw-read calls are never replaced.
    missing_loci = [
        locus
        for locus, calls in sample.mlst.allele_calls.items()
        if not calls
    ]
    if missing_loci:
        _refine_missing_loci_with_assembly(
            logger=logger,
            missing_loci=missing_loci,
            sample=sample,
            threads=threads,
        )

    sqlite_database = ensure_mlst_sqlite_database(
        genus_database_path=genus_database_path,
        logger=logger,
        profile_path=profile_path,
    )
    genus_report = os.path.join(
        report_path, f"mlst_{database_genus.lower()}.tsv"
    )
    sample.mlst.combined_report = genus_report

    with sqlite3.connect(sqlite_database) as connection:
        get_mlst_profiles(
            connection=connection,
            logger=logger,
            report=genus_report,
            sample=sample,
        )

    _append_individual_result(
        report=individual_report,
        sample=sample,
    )
    sample.mlst.individual_report = individual_report
    sample.mlst.status = "complete"
    sample.mlst.error = ""


def _append_individual_result(*, report: str, sample: CustomBox) -> None:
    """Append one report row for every best-scoring MLST profile.

    A scheme-specific header is written before each sample because different
    genera use different MLST loci. When several profiles tie, each potential
    profile is written on its own line. Locus fields show the observed allele
    call and, when it differs or is missing, the allele expected by that
    particular profile.
    """
    loci = list(sample.mlst.loci)
    matches = list(sample.mlst.matches.get("match_details", []))
    exact_matches = [match for match in matches if match.get("exact")]
    selected_matches = exact_matches or matches
    header = ["Strain", "Genus", "SequenceType", "Matches", *loci]

    with open(report, "a", encoding="utf-8") as report_file:
        report_file.write("\t".join(header) + "\n")

        if not selected_matches:
            row = [
                sample.name,
                str(sample.mlst.database_genus),
                "NA",
                "0",
                *[
                    _format_profile_allele(
                        expected="",
                        observed=sample.mlst.allele_calls.get(locus, []),
                    )
                    for locus in loci
                ],
            ]
            report_file.write("\t".join(row) + "\n")
            return

        for match in selected_matches:
            row = [
                sample.name,
                str(sample.mlst.database_genus),
                str(match["ST"]),
                str(match["matches"]),
            ]

            for locus in loci:
                detail = match["alleles"][locus]
                row.append(
                    _format_profile_allele(
                        expected=str(detail["expected"]),
                        observed=[
                            str(allele)
                            for allele in detail["observed"]
                        ],
                    )
                )

            report_file.write("\t".join(row) + "\n")


def _format_profile_allele(
    *,
    expected: str,
    observed: list[str],
) -> str:
    """Format one locus relative to a candidate MLST profile."""
    if not observed:
        return f"NA (expected {expected})" if expected else "NA"

    if len(observed) > 1:
        observed_text = " ".join(observed)
        return (
            f"{observed_text} (expected {expected})"
            if expected
            else f"{observed_text} (ambiguous)"
        )

    if expected and observed[0] != expected:
        return f"{observed[0]} (expected {expected})"

    return observed[0]

def _format_observed_alleles(*, observed: list[str]) -> str:
    """Format observed alleles for the individual per-sample report."""
    if not observed:
        return "NA"
    if len(observed) == 1:
        return str(observed[0])
    return " ".join(str(allele) for allele in observed) + " (ambiguous)"


def identify_sequence_type_column(*, columns: list[str]) -> str:
    """Identify the sequence-type column in an MLST profile header."""
    exact_matches = [c for c in ST_COLUMN_CANDIDATES if c in columns]
    if len(exact_matches) == 1:
        return exact_matches[0]
    if len(exact_matches) > 1:
        raise ValueError(
            f"Multiple sequence-type columns were found: {exact_matches}"
        )

    candidates = {c.strip().casefold() for c in ST_COLUMN_CANDIDATES}
    matches = [c for c in columns if c.strip().casefold() in candidates]
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        raise ValueError(
            f"Multiple normalized sequence-type columns were found: {matches}"
        )
    raise ValueError(
        "The MLST profile does not contain a recognized sequence-type "
        f"column. Expected one of {ST_COLUMN_CANDIDATES}; observed {columns}."
    )


def _discover_genus_directories(*, mlst_root: str) -> dict[str, str]:
    """Return lowercase genus keys mapped to actual directory names."""
    with os.scandir(mlst_root) as entries:
        return {
            entry.name.casefold(): entry.name
            for entry in entries
            if entry.is_dir()
        }


def _get_required_database_genera(
    *,
    genus_directories: dict[str, str],
    metadata: list[CustomBox],
) -> dict[str, str]:
    """Return the genus database names required by the current samples."""
    required: dict[str, str] = {}
    for sample in metadata:
        genus = _get_reference_genus(sample=sample)
        if not genus:
            continue
        genus_key = genus.casefold()
        required[genus_key] = genus_directories.get(genus_key, genus)
    return required


def _ensure_mlst_definition(
    *,
    genus: str,
    genus_database_path: str,
    logger: logging.Logger,
) -> None:
    """Download a missing PubMLST definition into its genus directory."""
    try:
        profile_path = _find_profile_file(
            genus_database_path=genus_database_path
        )
        _get_profile_loci(profile_path=profile_path)
        _find_allele_fasta(genus_database_path=genus_database_path)
        return
    except FileNotFoundError:
        pass

    scheme = PUBMLST_SCHEME_BY_GENUS.get(genus.casefold(), genus)
    force_scheme_name = scheme != genus
    os.makedirs(genus_database_path, exist_ok=True)
    arguments = CustomBox({
        "genus": scheme,
        "repository_url": "http://pubmlst.org/data/dbases.xml",
        "force_scheme_name": force_scheme_name,
        "path": genus_database_path,
    })
    logger.info(
        "MLST definition for %s is missing; attempting PubMLST download "
        "of %s into %s",
        genus,
        scheme,
        genus_database_path,
    )
    downloader_output = StringIO()
    with redirect_stdout(downloader_output):
        get_mlst.main(arguments)

    try:
        profile_path = _find_profile_file(
            genus_database_path=genus_database_path
        )
        _get_profile_loci(profile_path=profile_path)
        _find_allele_fasta(genus_database_path=genus_database_path)
    except FileNotFoundError as exc:
        details = downloader_output.getvalue().strip()
        message = (
            f"PubMLST did not create a usable MLST definition for genus "
            f"{genus} at {genus_database_path}."
        )
        if details:
            message = f"{message} Downloader output: {details}"
        raise RuntimeError(message) from exc

    downloaded_files = sorted(
        path
        for path in glob(os.path.join(genus_database_path, "*"))
        if os.path.isfile(path) and os.path.getsize(path) > 0
    )
    with open(
        os.path.join(genus_database_path, "complete"),
        "w",
        encoding="utf-8",
    ) as complete_file:
        complete_file.write("\n".join(downloaded_files))

    logger.info(
        "Downloaded MLST definition for %s to %s",
        genus,
        genus_database_path,
    )
    if downloader_output.getvalue().strip():
        logger.debug("PubMLST downloader output: %s", downloader_output.getvalue())


def _get_reference_genus(*, sample: CustomBox) -> str:
    """Extract the taxonomy reference genus from sample metadata."""
    if hasattr(sample, "general") and hasattr(
        sample.general, "reference_genus"
    ):
        return str(
            getattr(sample.general, "reference_genus", "") or ""
        ).strip()
    return str(
        getattr(sample, "general_reference_genus", "") or ""
    ).strip()


def _skip_sample(
    *, logger: logging.Logger, reason: str, sample: CustomBox
) -> None:
    """Log and record that MLST was intentionally skipped."""
    logger.info("Skipping MLST for sample %s: %s", sample.name, reason)
    if not sample.key_exists("mlst"):
        sample.mlst = CustomBox()
    sample.mlst.status = "skipped"
    sample.mlst.reason = reason


def _ensure_kma_database(
    *, genus_database_path: str, logger: logging.Logger
) -> str:
    """Return an existing KMA index or create one from a combined FASTA."""
    try:
        return _find_kma_database(
            genus_database_path=genus_database_path
        )
    except FileNotFoundError:
        logger.info(
            "No KMA index found in %s; attempting to create one",
            genus_database_path,
        )

    allele_fasta = _find_allele_fasta(
        genus_database_path=genus_database_path
    )
    index_prefix = os.path.join(genus_database_path, "mlst")
    command = [
        "kma", "index", "-i", allele_fasta, "-o", index_prefix
    ]
    logger.info(
        "Creating KMA MLST index for %s from %s",
        os.path.basename(genus_database_path),
        allele_fasta,
    )
    logger.debug("KMA index command: %s", " ".join(command))
    out, err = run_subprocess(command=shlex.join(command))
    if out:
        logger.debug("KMA index stdout: %s", out)
    if err:
        logger.debug("KMA index stderr: %s", err)

    if not os.path.isfile(f"{index_prefix}.name"):
        raise RuntimeError(
            "KMA indexing did not create the expected index file: "
            f"{index_prefix}.name"
        )
    return index_prefix


def _find_allele_fasta(*, genus_database_path: str) -> str:
    """Locate a combined allele FASTA suitable for KMA indexing."""
    preferred_names = (
        "combinedtargets.fasta", "combinedtargets.fa",
        "combinedtargets.fna", "combinedtargets.tfa",
        "alleles.fasta", "alleles.fa", "alleles.fna",
        "mlst.fasta", "mlst.fa", "mlst.fna",
    )
    for filename in preferred_names:
        candidate = os.path.join(genus_database_path, filename)
        if os.path.isfile(candidate) and os.path.getsize(candidate) > 0:
            return candidate

    candidates = sorted(
        path
        for pattern in ("*.fasta", "*.fa", "*.fna")
        for path in glob(os.path.join(genus_database_path, pattern))
        if os.path.isfile(path)
        and os.path.getsize(path) > 0
        and "profile" not in os.path.basename(path).casefold()
    )
    if not candidates:
        raise FileNotFoundError(
            "No combined MLST allele FASTA was found in "
            f"{genus_database_path}. Expected combinedtargets.fasta, "
            "alleles.fasta, mlst.fasta, or another combined FASTA."
        )
    if len(candidates) > 1:
        raise ValueError(
            "Several possible combined MLST allele FASTA files were found "
            f"in {genus_database_path}: {candidates}"
        )
    return candidates[0]


def _find_profile_file(*, genus_database_path: str) -> str:
    """Locate the genus-specific MLST profile file."""
    for filename in (
        "profile.txt", "profiles.txt", "profiles.tsv", "profile.tsv"
    ):
        candidate = os.path.join(genus_database_path, filename)
        if os.path.isfile(candidate):
            return candidate

    candidates = sorted(
        path
        for path in glob(os.path.join(genus_database_path, "*profile*"))
        if os.path.isfile(path) and not path.endswith(".sqlite")
    )
    if not candidates:
        raise FileNotFoundError(
            f"No MLST profile file was found in {genus_database_path}"
        )
    if len(candidates) > 1:
        raise ValueError(
            "Several possible MLST profile files were found in "
            f"{genus_database_path}: {candidates}"
        )
    return candidates[0]


def _get_profile_loci(*, profile_path: str) -> list[str]:
    """Extract and validate locus names from an MLST profile header."""
    with open(profile_path, "r", encoding="utf-8") as profile_file:
        header = profile_file.readline().strip()
    if not header:
        raise ValueError(f"MLST profile has an empty header: {profile_path}")

    columns = header.split("\t")
    duplicates = sorted({c for c in columns if columns.count(c) > 1})
    if duplicates:
        raise ValueError(
            f"MLST profile contains duplicate columns: {duplicates}"
        )

    st_column = identify_sequence_type_column(columns=columns)
    excluded = {st_column.casefold(), *PROFILE_METADATA_COLUMNS}
    loci = [
        column for column in columns
        if column.strip().casefold() not in excluded
    ]
    if not loci:
        raise ValueError(f"No MLST loci were found in {profile_path}")
    return loci


def _find_kma_database(*, genus_database_path: str) -> str:
    """Locate an existing KMA database prefix for a genus."""
    for prefix in (
        os.path.join(genus_database_path, "mlst"),
        os.path.join(genus_database_path, "combinedtargets"),
    ):
        if os.path.isfile(f"{prefix}.name"):
            return prefix

    name_files = sorted(glob(os.path.join(genus_database_path, "*.name")))
    if not name_files:
        raise FileNotFoundError(
            f"No KMA index was found in {genus_database_path}."
        )
    if len(name_files) > 1:
        raise ValueError(
            "Several possible KMA indexes were found in "
            f"{genus_database_path}: {name_files}"
        )
    return name_files[0][:-len(".name")]


def _set_metadata_attributes(
    *,
    database_genus: str,
    genus_database_path: str,
    sample: CustomBox,
    threads: int,
) -> CustomBox:
    """Create per-sample MLST metadata attributes."""
    if not sample.key_exists("mlst"):
        sample.mlst = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()

    sample.mlst.database_genus = database_genus
    sample.mlst.database_path = genus_database_path
    sample.mlst.output_dir = os.path.join(
        sample.general.output_directory, "mlst"
    )
    os.makedirs(sample.mlst.output_dir, exist_ok=True)
    sample.mlst.output_prefix = os.path.join(
        sample.mlst.output_dir, "mlst"
    )
    sample.mlst.report = f"{sample.mlst.output_prefix}.res"
    sample.mlst.threads = threads
    sample.mlst.status = "prepared"
    return sample


def _run_kma_command(
    *, log_file: str, logger: logging.Logger, sample: CustomBox
) -> None:
    """Run the genus-specific KMA MLST command."""
    if os.path.isfile(sample.mlst.report):
        logger.info(
            "Reusing existing MLST report for sample %s: %s",
            sample.name,
            sample.mlst.report,
        )
        return

    command = sample.commands.mlst
    command_text = " ".join(command)
    logger.debug("MLST command for %s: %s", sample.name, command_text)
    out, err = run_subprocess(command=shlex.join(command))
    write_to_log_files(
        command=command_text,
        err=err,
        log_file=log_file,
        logger=logger,
        out=out,
        program="mlst",
        sample=sample,
    )
    if not os.path.isfile(sample.mlst.report):
        raise FileNotFoundError(
            "KMA completed without producing the expected MLST report: "
            f"{sample.mlst.report}"
        )


def _parse_kma_results(
    *,
    logger: logging.Logger,
    sample: CustomBox,
    identity_cutoff: float = 100.0,
    template_coverage_cutoff: float = 100.0,
) -> CustomBox:
    """Parse exact KMA MLST allele calls and group them by locus.

    Query coverage is retained as metadata but is not used as an acceptance
    criterion. For allele calling, a hit must cover the complete allele
    template at 100% identity. This avoids discarding a valid allele merely
    because KMA reports less than 100% query coverage, while partial templates
    and mismatching alleles remain excluded.
    """
    sample.mlst.results = {}
    known_loci = set(sample.mlst.loci)

    with open(sample.mlst.report, "r", encoding="utf-8") as result_file:
        if not next(result_file, ""):
            raise ValueError(
                f"MLST KMA report is empty: {sample.mlst.report}"
            )
        for line_number, line in enumerate(result_file, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                logger.warning(
                    "Skipping malformed MLST row %d for sample %s",
                    line_number,
                    sample.name,
                )
                continue
            template = fields[0].strip().lstrip("#").strip()
            try:
                identity = float(fields[4])
                template_coverage = float(fields[5])
                query_coverage = float(fields[7])
                depth = float(fields[8])
            except ValueError:
                logger.warning(
                    "Skipping MLST row with nonnumeric values for %s: %s",
                    sample.name,
                    line.rstrip(),
                )
                continue

            locus, allele = _split_template_name(
                known_loci=known_loci, template=template
            )
            if locus is None or allele is None:
                logger.debug(
                    "Could not assign MLST template %s for sample %s",
                    template,
                    sample.name,
                )
                continue

            if (
                identity < identity_cutoff
                or template_coverage < template_coverage_cutoff
            ):
                continue

            sample.mlst.results.setdefault(locus, {})[allele] = {
                "identity": identity,
                "depth": depth,
                "template_coverage": template_coverage,
                "query_coverage": query_coverage,
                "source": "raw_reads",
            }

    sample.mlst.allele_calls = {
        locus: sorted(
            sample.mlst.results.get(locus, {}).keys(),
            key=_allele_sort_key,
        )
        for locus in sample.mlst.loci
    }
    if not sample.mlst.results:
        logger.warning(
            "No exact MLST allele calls were detected for sample %s",
            sample.name,
        )
    logger.debug(
        "Sample %s MLST allele calls: %s",
        sample.name,
        sample.mlst.allele_calls,
    )
    return sample


def _refine_missing_loci_with_assembly(
    *,
    logger: logging.Logger,
    missing_loci: list[str],
    sample: CustomBox,
    threads: int,
) -> None:
    """Fill missing raw-read calls by exact sequence search in the assembly.

    This fallback deliberately does not run KMA on the assembly. A complete,
    highly redundant allele database can cause KMA's template assignment to
    select an incorrect exact profile allele. Instead, each known allele
    sequence for a missing locus is searched directly in both orientations of
    every assembly contig. An allele is accepted only when its complete
    sequence occurs exactly in the assembly.

    Existing raw-read allele calls are never replaced.

    Args:
        logger: Pipeline logger.
        missing_loci: Loci without an exact raw-read call.
        sample: Sample metadata.
        threads: Unused; retained for interface stability.
    """
    del threads

    assembly_file = _find_assembly_file(sample=sample)
    if assembly_file is None:
        logger.info(
            "No assembly was found for sample %s; missing MLST loci remain "
            "unresolved: %s",
            sample.name,
            ", ".join(missing_loci),
        )
        return

    allele_fasta = _find_allele_fasta(
        genus_database_path=sample.mlst.database_path
    )
    sample.mlst.assembly_file = assembly_file
    sample.mlst.assembly_refinement_method = "exact_sequence_search"
    sample.mlst.assembly_allele_database = allele_fasta

    assembly_records = list(SeqIO.parse(assembly_file, "fasta"))
    if not assembly_records:
        raise ValueError(
            f"Assembly contains no FASTA records: {assembly_file}"
        )

    missing_locus_set = set(missing_loci)
    recovered: dict[str, dict[str, dict[str, float | str]]] = {}
    audit_matches: list[dict[str, str | int]] = []

    for record in SeqIO.parse(allele_fasta, "fasta"):
        locus, allele = _split_template_name(
            known_loci=missing_locus_set,
            template=record.id,
        )
        if locus is None or allele is None:
            continue

        allele_sequence = str(record.seq).upper()
        if not allele_sequence:
            continue
        reverse_complement = str(
            Seq(allele_sequence).reverse_complement()
        )

        matched_contig = ""
        matched_contig_index = 0
        matched_start = -1
        orientation = ""
        assembly_match_sequence = ""

        for contig_index, contig_record in enumerate(
            assembly_records,
            start=1,
        ):
            contig_sequence = str(contig_record.seq).upper()
            forward_start = contig_sequence.find(allele_sequence)
            if forward_start >= 0:
                matched_contig = contig_record.id
                matched_contig_index = contig_index
                matched_start = forward_start
                orientation = "forward"
                assembly_match_sequence = contig_sequence[
                    forward_start:forward_start + len(allele_sequence)
                ]
                break

            reverse_start = contig_sequence.find(reverse_complement)
            if reverse_start >= 0:
                matched_contig = contig_record.id
                matched_contig_index = contig_index
                matched_start = reverse_start
                orientation = "reverse"
                # Orient the assembly match to the allele template so that
                # the audit alignment is directly comparable.
                assembly_match_sequence = str(
                    Seq(
                        contig_sequence[
                            reverse_start:reverse_start + len(allele_sequence)
                        ]
                    ).reverse_complement()
                )
                break

        if not matched_contig:
            continue

        start_1_based = matched_start + 1
        end_1_based = matched_start + len(allele_sequence)
        recovered.setdefault(locus, {})[allele] = {
            "identity": 100.0,
            "depth": 0.0,
            "template_coverage": 100.0,
            "query_coverage": 100.0,
            "source": "assembly_exact_sequence",
            "assembly_contig": matched_contig,
            "assembly_contig_index": str(matched_contig_index),
            "assembly_start": str(start_1_based),
            "assembly_end": str(end_1_based),
            "orientation": orientation,
        }
        audit_matches.append({
            "locus": locus,
            "allele": allele,
            "template_name": record.id,
            "template_sequence": allele_sequence,
            "assembly_sequence": assembly_match_sequence,
            "contig": matched_contig,
            "contig_index": matched_contig_index,
            "start": start_1_based,
            "end": end_1_based,
            "orientation": orientation,
        })

    audit_file = os.path.join(
        sample.mlst.output_dir,
        "assembly_exact_matches.aln",
    )
    _write_assembly_exact_match_audit(
        assembly_file=assembly_file,
        audit_file=audit_file,
        matches=audit_matches,
        missing_loci=missing_loci,
        sample_name=sample.name,
    )
    sample.mlst.assembly_exact_match_audit = audit_file

    recovered_loci = []
    for locus in missing_loci:
        locus_results = recovered.get(locus, {})
        if not locus_results:
            continue

        sample.mlst.results[locus] = locus_results
        sample.mlst.allele_calls[locus] = sorted(
            locus_results,
            key=_allele_sort_key,
        )
        recovered_loci.append(locus)

    if not sample.mlst.key_exists("allele_sources"):
        sample.mlst.allele_sources = {}

    for locus in sample.mlst.loci:
        calls = sample.mlst.allele_calls.get(locus, [])
        if not calls:
            sample.mlst.allele_sources[locus] = "unresolved"
        elif locus in recovered_loci:
            sample.mlst.allele_sources[locus] = "assembly_exact_sequence"
        else:
            sample.mlst.allele_sources[locus] = "raw_reads"

    if recovered_loci:
        logger.info(
            "Recovered exact assembly MLST calls for sample %s: %s",
            sample.name,
            ", ".join(
                f"{locus}="
                f"{'/'.join(sample.mlst.allele_calls[locus])}"
                for locus in recovered_loci
            ),
        )
    else:
        logger.info(
            "Exact assembly sequence search did not recover calls for sample "
            "%s: %s",
            sample.name,
            ", ".join(missing_loci),
        )


def _write_assembly_exact_match_audit(
    *,
    assembly_file: str,
    audit_file: str,
    matches: list[dict[str, str | int]],
    missing_loci: list[str],
    sample_name: str,
    line_width: int = 70,
) -> None:
    """Write an alignment-style audit of exact assembly allele matches.

    The output resembles a KMA ``.aln`` file, but it is explicitly labelled
    as a direct exact-sequence search rather than a KMA alignment. Coordinates
    are 1-based and inclusive on the assembly contig.
    """
    matched_loci = {str(match["locus"]) for match in matches}

    with open(audit_file, "w", encoding="utf-8") as audit_handle:
        audit_handle.write(
            "# MLST assembly exact-sequence refinement audit\n"
        )
        audit_handle.write(f"# Sample: {sample_name}\n")
        audit_handle.write(f"# Assembly: {assembly_file}\n")
        audit_handle.write(
            "# Method: exact full-length allele substring search in both "
            "orientations; no KMA assembly call was used\n"
        )
        audit_handle.write(
            "# Coordinates: 1-based, inclusive, relative to the assembly "
            "contig\n"
        )
        audit_handle.write(
            "# Missing raw-read loci tested: "
            f"{','.join(missing_loci)}\n"
        )
        unresolved = [
            locus for locus in missing_loci if locus not in matched_loci
        ]
        audit_handle.write(
            "# Loci without an exact assembly allele: "
            f"{','.join(unresolved) if unresolved else 'none'}\n\n"
        )

        if not matches:
            audit_handle.write(
                "# No complete exact allele sequence was found in the "
                "assembly.\n"
            )
            return

        for match in sorted(
            matches,
            key=lambda item: (
                str(item["locus"]),
                _allele_sort_key(str(item["allele"])),
            ),
        ):
            template_sequence = str(match["template_sequence"])
            assembly_sequence = str(match["assembly_sequence"])
            audit_handle.write(
                f"# {match['template_name']}\n"
                f"# source=assembly_exact_sequence "
                f"contig={match['contig']} "
                f"contig_index={match['contig_index']} "
                f"start={match['start']} end={match['end']} "
                f"orientation={match['orientation']} "
                "identity=100.00 coverage=100.00\n"
            )

            for offset in range(0, len(template_sequence), line_width):
                template_block = template_sequence[
                    offset:offset + line_width
                ]
                assembly_block = assembly_sequence[
                    offset:offset + line_width
                ]
                match_line = "|" * len(template_block)
                audit_handle.write(f"template:\t{template_block}\n")
                audit_handle.write(f"         \t{match_line}\n")
                audit_handle.write(f"assembly:\t{assembly_block}\n\n")


def _find_assembly_file(*, sample: CustomBox) -> str | None:
    """Locate an existing assembly path in common COWBAT metadata fields.

    Explicit metadata paths are preferred. A conservative filesystem fallback
    searches the sample output directory for assembly-like FASTA filenames,
    excluding MLST outputs and allele databases.
    """
    candidate_attributes = (
        "bestassemblyfile",
        "best_assembly_file",
        "assemblyfile",
        "assembly_file",
        "filteredfile",
        "filtered_file",
    )

    candidate_objects = []
    if hasattr(sample, "general"):
        candidate_objects.append(sample.general)
    if hasattr(sample, "assembly"):
        candidate_objects.append(sample.assembly)
    candidate_objects.append(sample)

    for candidate_object in candidate_objects:
        for attribute in candidate_attributes:
            value = getattr(candidate_object, attribute, "")
            if isinstance(value, str) and os.path.isfile(value):
                return value

    output_directory = getattr(
        getattr(sample, "general", None),
        "output_directory",
        "",
    )
    if not output_directory or not os.path.isdir(output_directory):
        return None

    patterns = (
        "*assembly*.fasta",
        "*assembly*.fa",
        "*assembly*.fna",
        "*contigs*.fasta",
        "*contigs*.fa",
        "*contigs*.fna",
    )
    candidates = sorted(
        {
            path
            for pattern in patterns
            for path in glob(
                os.path.join(output_directory, "**", pattern),
                recursive=True,
            )
            if os.path.isfile(path)
            and f"{os.sep}mlst{os.sep}" not in path
        }
    )

    return candidates[0] if len(candidates) == 1 else None


def _split_template_name(
    *, known_loci: set[str], template: str
) -> tuple[str | None, str | None]:
    """Split a KMA template identifier into its locus and allele."""
    template_key = template.casefold()
    for locus in sorted(known_loci, key=len, reverse=True):
        for separator in ("_", "-", ":"):
            prefix = f"{locus.casefold()}{separator}"
            if template_key.startswith(prefix):
                allele = template[len(prefix):].strip()
                if allele:
                    return locus, allele
    return None, None


def _allele_sort_key(allele: str) -> tuple[int, int | str]:
    """Sort numeric allele identifiers before nonnumeric identifiers."""
    return (0, int(allele)) if allele.isdigit() else (1, allele)


__all__ = ["mlst"]
