#!/usr/bin/env python3
"""Run MOB-recon 3.1.9 in Docker and create plasmid/AMR summaries."""

# Standard library imports
from __future__ import annotations
import csv
import logging
import os
import re
import shlex

# Third-party imports
from Bio import SeqIO
from Bio.Seq import Seq
from olctools.accessoryFunctions.accessoryFunctions import run_subprocess
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.methods import write_to_log_files

IMAGE = "quay.io/biocontainers/mob_suite:3.1.9--pyhdfd78af_1"
ASSEMBLY_FIELDS = (
    "bestassemblyfile", "best_assembly_file", "assemblyfile",
    "assembly_file", "filteredfile", "filtered_file",
)
MOB_HEADERS = (
    "Strain", "ClusterID", "Contig", "Size", "PercentGC",
    "Incompatibility", "IncompatibilityAccession", "RelaxaseType",
    "MatingPairFormationType", "OriginOfTransferType",
    "PredictedMobility", "MashNearestNeighbor", "MashNeighborDistance",
)
AMR_HEADERS = (
    "Strain", "Gene", "Allele", "Resistance", "Phenotype",
    "PercentIdentity", "PercentCovered", "Contig", "Location",
    "PrimaryClusterID", "PlasmidIncompatibilitySets", "PlacementMethod",
)


def mobrecon(
    *,
    log_file: str,
    logger: logging.Logger,
    metadata: list[CustomBox],
    reference_file_path: str,
    report_path: str,
    threads: int,
    container_image: str = IMAGE,
    database_path: str | None = None,
    ca_bundle: str | None = None,
    force: bool = False,
) -> list[CustomBox]:
    """Run containerized MOB-recon and join its output to ResFinder hits."""
    if threads < 1:
        raise ValueError("MOB-recon threads must be at least one")
    database_path = database_path or os.path.join(
        reference_file_path, "mob_suite"
    )
    database_path = _validate_database(database_path)
    if ca_bundle:
        ca_bundle = os.path.abspath(os.path.expanduser(ca_bundle))
        if not os.path.isfile(ca_bundle):
            raise FileNotFoundError(f"CA bundle does not exist: {ca_bundle}")

    os.makedirs(report_path, exist_ok=True)
    targets = _load_targets(metadata, reference_file_path)
    mob_rows, amr_rows = [], []
    for sample in metadata:
        try:
            sample_mob, sample_amr = _process_sample(
                ca_bundle=ca_bundle,
                database_path=database_path,
                force=force,
                image=container_image,
                log_file=log_file,
                logger=logger,
                sample=sample,
                targets=targets,
                threads=threads,
            )
            mob_rows.extend(sample_mob)
            amr_rows.extend(sample_amr)
        except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
            logger.exception("MOB-recon failed for sample %s", sample.name)
            if not sample.key_exists("mobrecon"):
                sample.mobrecon = CustomBox()
            sample.mobrecon.status = "failed"
            sample.mobrecon.error = str(exc)

    _write_tsv(os.path.join(report_path, "mob_recon_summary.tsv"), MOB_HEADERS, mob_rows)
    _write_tsv(os.path.join(report_path, "amr_summary.tsv"), AMR_HEADERS, amr_rows)
    return metadata


def _process_sample(*, ca_bundle, database_path, force, image, log_file,
                    logger, sample, targets, threads):
    assembly = _assembly(sample)
    if not assembly:
        _skip(sample, "No valid assembly FASTA was available")
        return [], _unplaced_rows(sample)
    _set_paths(sample, assembly)
    command = _docker_command(
        assembly=assembly,
        ca_bundle=ca_bundle,
        database_path=database_path,
        image=image,
        output_dir=sample.mobrecon.output_dir,
        threads=threads,
    )
    sample.commands.mobrecon = command
    if force or not os.path.isfile(sample.mobrecon.contig_report):
        command_text = shlex.join(command)
        out, err = run_subprocess(command=command_text)
        write_to_log_files(
            command=command_text, err=err, log_file=log_file,
            logger=logger, out=out, program="mobrecon", sample=sample,
        )
        if not os.path.isfile(sample.mobrecon.contig_report):
            raise FileNotFoundError(
                "MOB-recon did not create contig_report.txt: "
                f"{sample.mobrecon.contig_report}"
            )
    else:
        logger.info("Reusing MOB-recon result for %s: %s", sample.name,
                    sample.mobrecon.contig_report)

    contigs = _read_report(sample.mobrecon.contig_report)
    mob_rows = _mob_rows(sample.name, contigs)
    amr_rows, placements = _join_amr(sample, assembly, contigs, targets)
    sample.mobrecon.report_rows = contigs
    sample.mobrecon.report_dict = dict(enumerate(contigs))
    sample.mobrecon.pipelineresults = _pipeline_results(contigs)
    sample.mobrecon.amr_placements = placements
    sample.mobrecon.container_image = image
    sample.mobrecon.database_path = database_path
    sample.mobrecon.status = "complete"
    sample.mobrecon.error = ""
    _write_tsv(sample.mobrecon.summary_report, MOB_HEADERS, mob_rows)
    _write_tsv(sample.mobrecon.amr_report, AMR_HEADERS, amr_rows)
    return mob_rows, amr_rows


def _docker_command(*, assembly, ca_bundle, database_path, image,
                    output_dir, threads):
    """Build the MOB-recon 3.1.9 command.

    MOB-recon performs MOB-typer internally in current releases. The obsolete
    ``--run_typer`` argument must not be supplied. The stable parent output
    directory is mounted at ``/output`` and MOB-recon writes to the child
    ``/output/mob_suite_output``. This is required because force mode removes
    and recreates its output directory, and Docker mount points cannot be
    removed from inside the container.
    """
    input_dir = os.path.dirname(os.path.abspath(assembly))
    command = [
        "docker", "run", "--rm", f"--cpus={threads}",
        "--user", f"{os.getuid()}:{os.getgid()}",
        "-v", f"{input_dir}:/input:ro",
        # Mount the stable parent directory. MOB-recon's force mode deletes
        # and recreates its outdir, so the outdir itself must not be a Docker
        # mount point.
        "-v", f"{os.path.abspath(output_dir)}:/output",
        "-v", f"{database_path}:/database:ro",
    ]
    if ca_bundle:
        command.extend([
            "-v", f"{ca_bundle}:/certificates/ca-bundle.pem:ro",
            "-e", "SSL_CERT_FILE=/certificates/ca-bundle.pem",
            "-e", "REQUESTS_CA_BUNDLE=/certificates/ca-bundle.pem",
            "-e", "CURL_CA_BUNDLE=/certificates/ca-bundle.pem",
        ])
    command.extend([
        "--entrypoint", "mob_recon", image,
        "-i", f"/input/{os.path.basename(assembly)}",
        "-o", "/output/mob_suite_output", "-n", str(threads),
        "-d", "/database", "-f",
    ])
    return command


def _validate_database(path):
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isdir(path):
        raise FileNotFoundError(f"MOB-suite database is missing: {path}")
    if not os.path.isfile(os.path.join(path, "status.txt")):
        raise FileNotFoundError(
            f"MOB-suite database is not initialized (status.txt missing): {path}"
        )
    return path


def _set_paths(sample, assembly):
    if not sample.key_exists("mobrecon"):
        sample.mobrecon = CustomBox()
    if not sample.key_exists("commands"):
        sample.commands = CustomBox()
    output = os.path.join(sample.general.output_directory, "mobrecon")
    run_output = os.path.join(output, "mob_suite_output")
    os.makedirs(output, exist_ok=True)
    sample.mobrecon.assembly_file = assembly
    sample.mobrecon.output_dir = output
    sample.mobrecon.run_output_dir = run_output
    sample.mobrecon.contig_report = os.path.join(
        run_output,
        "contig_report.txt",
    )
    sample.mobrecon.summary_report = os.path.join(
        output,
        "mob_recon_summary.tsv",
    )
    sample.mobrecon.amr_report = os.path.join(output, "amr_summary.tsv")
    sample.mobrecon.status = "prepared"


def _read_report(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"MOB-recon report has no header: {path}")
        return [
            {str(key).strip(): _clean(value) for key, value in row.items()
             if key is not None}
            for row in reader
        ]


def _mob_rows(strain, contigs):
    rows = []
    for row in contigs:
        if _field(row, "molecule_type").casefold() == "chromosome":
            continue
        rows.append([
            strain, _field(row, "primary_cluster_id"),
            _field(row, "contig_id"), _field(row, "size"),
            _field(row, "gc"), _field(row, "rep_type(s)"),
            _field(row, "rep_type_accession(s)"),
            _field(row, "relaxase_type(s)"), _field(row, "mpf_type"),
            _field(row, "orit_type(s)"), _field(row, "predicted_mobility"),
            _field(row, "mash_nearest_neighbor"),
            _field(row, "mash_neighbor_distance"),
        ])
    return rows


def _join_amr(sample, assembly, contigs, targets):
    hits = _hits(sample)
    if not hits:
        return [], []
    records = list(SeqIO.parse(assembly, "fasta"))
    index = _contig_index(contigs)
    incompatibilities = _incompatibilities(contigs)
    rows, placements = [], []
    for hit in hits:
        sequence = targets.get(str(hit.get("template", "")), "")
        contig = _exact_contig(records, sequence) if sequence else None
        mob = _match_contig(index, contig or "")
        molecule = _field(mob, "molecule_type").casefold()
        cluster = _field(mob, "primary_cluster_id")
        location = molecule if molecule in {"plasmid", "chromosome"} else "unresolved"
        inc = sorted(incompatibilities.get(cluster, set()))
        method = "exact_full_length_sequence" if contig else "unresolved"
        rows.append([
            sample.name, str(hit.get("gene", "ND")),
            str(hit.get("allele", "") or "NA"),
            str(hit.get("resistance_class", "ND")),
            str(hit.get("phenotype", "ND")), _number(hit.get("identity")),
            _number(hit.get("coverage")), contig or "ND", location, cluster,
            ";".join(inc) if inc else "ND", method,
        ])
        placements.append({
            **hit, "contig": contig or "ND", "location": location,
            "primary_cluster_id": cluster, "incompatibility_sets": inc,
            "placement_method": method,
        })
    return rows, placements


def _load_targets(metadata, reference_file_path):
    candidates = [
        getattr(getattr(sample, "resfinder", None), "combined_fasta", "")
        for sample in metadata
    ] + [
        os.path.join(reference_file_path, "resfinder", "combinedtargets.fasta"),
        os.path.join(reference_file_path, "ResFinder", "combinedtargets.fasta"),
    ]
    for path in candidates:
        if path and os.path.isfile(path):
            return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}
    return {}


def _hits(sample):
    hits = getattr(getattr(sample, "resfinder", None), "hits", [])
    return list(hits) if isinstance(hits, (list, tuple)) else []


def _exact_contig(records, sequence):
    reverse = str(Seq(sequence).reverse_complement())
    matches = [r.id for r in records if sequence in str(r.seq).upper()
               or reverse in str(r.seq).upper()]
    return matches[0] if len(matches) == 1 else None


def _contig_index(contigs):
    index = {}
    for row in contigs:
        for alias in _aliases(_field(row, "contig_id")):
            index.setdefault(alias, row)
    return index


def _match_contig(index, name):
    for alias in _aliases(name):
        if alias in index:
            return index[alias]
    return {}


def _aliases(name):
    if not name or name == "ND":
        return set()
    values = {name, name.split("|")[-1]}
    for value in list(values):
        match = re.match(r"^([^_]+)_length(?:=|_)", value)
        if match:
            values.add(match.group(1))
    return {value.casefold() for value in values}


def _incompatibilities(contigs):
    output = {}
    for row in contigs:
        cluster = _field(row, "primary_cluster_id")
        replicons = _field(row, "rep_type(s)")
        if cluster == "ND":
            continue
        output.setdefault(cluster, set())
        if replicons != "ND":
            output[cluster].update(x.strip() for x in re.split(r"[,;]", replicons)
                                   if x.strip())
    return output


def _pipeline_results(contigs):
    return {
        _field(row, "primary_cluster_id"): _field(row, "rep_type(s)")
        for row in contigs
        if _field(row, "molecule_type").casefold() != "chromosome"
        and _field(row, "primary_cluster_id") != "ND"
    }


def _unplaced_rows(sample):
    return [[sample.name, str(h.get("gene", "ND")),
             str(h.get("allele", "") or "NA"),
             str(h.get("resistance_class", "ND")),
             str(h.get("phenotype", "ND")), _number(h.get("identity")),
             _number(h.get("coverage")), "ND", "unresolved", "ND", "ND",
             "no_assembly"] for h in _hits(sample)]


def _assembly(sample):
    for obj in (getattr(sample, "general", None),
                getattr(sample, "assembly", None), sample):
        if obj is None:
            continue
        for field in ASSEMBLY_FIELDS:
            value = getattr(obj, field, "")
            if isinstance(value, (str, os.PathLike)):
                path = str(value).strip()
                if path.casefold() not in {"", "na", "none", "false"} \
                        and os.path.isfile(path) and os.path.getsize(path) > 0:
                    return os.path.abspath(path)
    return None


def _field(row, name):
    for key, value in row.items():
        if key.casefold() == name.casefold():
            return _clean(value)
    return "ND"


def _clean(value):
    text = "" if value is None else str(value).strip()
    return "ND" if not text or text.casefold() in {"nan", "na", "n/a"} else text


def _number(value):
    try:
        return f"{float(value):.2f}"
    except (TypeError, ValueError):
        return "ND"


def _skip(sample, reason):
    if not sample.key_exists("mobrecon"):
        sample.mobrecon = CustomBox()
    sample.mobrecon.status = "skipped"
    sample.mobrecon.reason = reason


def _write_tsv(path, headers, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)


__all__ = ["mobrecon"]
