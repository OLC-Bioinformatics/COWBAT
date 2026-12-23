## COWBAT Installation

### Dependencies

* Linux system
* [Conda](https://conda.io/docs/user-guide/install/linux.html)
* [Docker](https://www.docker.com/)

#### Conda method

The way I install conda:

```
wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh -O miniconda.sh
bash miniconda.sh -b -p $HOME/miniconda
export PATH="$HOME/miniconda/bin:$PATH"
conda config --set always_yes yes
conda update -q conda
```

The easiest way to install COWBAT is to download the source code [GitHub Link](https://github.com/OLC-Bioinformatics/COWBAT.git)

```
git clone https://github.com/OLC-Bioinformatics/COWBAT.git
cd COWBAT
git clone https://github.com/OLC-LOC-Bioinformatics/genewrappers.git ../genewrappers
git clone https://github.com/OLC-LOC-Bioinformatics/genemethods.git ../genemethods
export PATH="/path/to/repository/COWBAT/compat:/path/to/repository/COWBAT:$PATH"
CONDA_CHANNEL_PRIORITY=strict \
PIP_CERT=/etc/ssl/certs/ca-certificates.crt \
GIT_SSL_CAINFO=/etc/ssl/certs/ca-certificates.crt \
conda env create -f environment.yml
conda env create -f environment-seqsero2.yml
source activate cowbat
export PATH="$(conda run -n seqsero2 python -c 'import site; print(site.getsitepackages()[0] + "/bin")'):$(dirname "$CONDA_PREFIX")/seqsero2/bin:$PATH"
```

The environment pins the STEC helper to release `v2025.05.20.1`; the
environment creation step requires Git access to the STEC_KMA repository.
Genewrappers and Genemethods are installed in editable mode from sibling
checkouts so this Python 3.12 environment uses their current source instead of
the Python 3.9-only Genemethods Conda package. Keep both checkouts beside
COWBAT as shown above.
The COWBAT environment uses Python 3.12 and Biopython 1.81 to satisfy
ConFindr 0.8.2. SeqSero2 is installed in its own Conda environment because its
Biopython 1.73 requirement conflicts with the main environment's Biopython
requirement.
The extra `PATH` entry makes its command available while the COWBAT environment
remains active. Because SeqSero2 needs its own Python interpreter, use
`$CONDA_PREFIX/bin/python` when invoking Python modules from the main
environment after adding SeqSero2 to `PATH`.

#### Teacup-only Conda environment

For the reduced Teacup pipeline, create the smaller environment from
`environment-teacup.yml`. It omits GTDB-Tk and MetaPhlAn, which are used by
full COWBAT. Teacup runs Bakta in its pinned Docker image, so Docker must be
available on the host; a separate host Bakta installation is not needed.
SeqSero2 remains in its separate environment because its Biopython requirement
conflicts with the Teacup environment.

From the COWBAT checkout, create and activate the environments, then add the
SeqSero2 executable to `PATH`:

```
conda env create --prefix /path/to/virtual_environments/teacup -f environment-teacup.yml
conda env create --prefix /path/to/virtual_environments/seqsero2 -f environment-seqsero2.yml
conda activate /path/to/virtual_environments/teacup
export PATH="/path/to/virtual_environments/seqsero2/bin:$PATH"
```

The Teacup STEC stage imports STEC_KMA source from the sibling checkout. If it
is not already present, clone the compatible release before installing:

```
git clone --branch v2025.05.20.1 https://github.com/OLC-Bioinformatics/STEC_KMA.git ../STEC_KMA
```

Install the updated sibling repositories in editable mode from the COWBAT
checkout, in dependency order:

```
python -m pip install -e ../genewrappers
python -m pip install -e ../genemethods
python -m pip install -e ../STEC_KMA
python -m pip install -e .
```

The installed workflow commands are `cowbat` and `teacup`. The deprecated
standalone `assembly_pipeline.py`, `assembly_typing.py`, and
`validate_cowbat.py` scripts are not installed; use the supported workflow
commands instead. The source `compat/` directory contains `cowbat.py` and
`teacup.py` compatibility wrappers; keep it on `PATH` if using those older
command names.
Full COWBAT also requires the PHASTEST Docker Compose application checkout and
the Docker Compose v2 plugin. Set `COWBAT_PHASTEST_APP_PATH` to the
`phastest-app-docker` directory and `COWBAT_PHASTEST_COMPOSE_PATH` to its
`docker-compose.yml` file if they are not under `/docker/phastest`.

#### Docker method

Docker must already be installed

The docker image relies on conda to install all the dependencies, so the cowbat environment must be sourced within 
the container prior to launch. The supplied command below launches container, and immediately sources the environment, and runs the 
pipeline, but it is also possible to run those commands separately from within the container. For additional details on the run
command, please see [the tutorial](tutorial.md).

```
git clone https://github.com/OLC-Bioinformatics/COWBAT.git
cd COWBAT
docker build \
	--build-context genewrappers=../genewrappers \
	--build-context genemethods=../genemethods \
	-t cowbat:latest .
docker run -it --name cowbat --rm \
	-v /var/run/docker.sock:/var/run/docker.sock \
	-v /host/path/sequences:/host/path/sequences \
	-v /host/path/database:/host/path/database \
	-v /host/path/phastest:/docker/phastest \
	-e COWBAT_PHASTEST_APP_PATH=/docker/phastest/phastest-app-docker \
	-e COWBAT_PHASTEST_COMPOSE_PATH=/docker/phastest/docker-compose.yml \
	cowbat:latest /bin/bash -c "cowbat -s /host/path/sequences -d /host/path/database"
```

Replace `cowbat` with `teacup` in that command for the reduced Teacup
workflow. The paths must be mounted at the same absolute path inside the
container so nested Docker analyses can see them on the host.

### Databases

Install the suite-managed reference databases with the OLCTools setup script.
Choose `teacup` or `cowbat` explicitly. The setup downloads the shared OLC
targets, Mash, ConFindr, rMLST, MLST, and the pinned PoreSippR Shiga toxin
operon FASTA. Full COWBAT also downloads ResFinder and virulence targets.

During a COWBAT or Teacup run, a missing genus-specific MLST definition is also
requested from PubMLST and saved under `MLST/<Genus>` in the selected database
suite. The PubMLST downloader's configured default scheme is used when
available; Citrobacter uses the supported `Citrobacter freundii` scheme.
Downloads require network access. If PubMLST cannot provide a usable
definition, the sample's MLST result is marked failed and the remaining
pipeline stages continue.

NOTE: If you want rMLST databases, you must contact Keith Jolley (keith.jolley@zoo.ox.ac.uk)
for an account, and for the necessary keys. 

IMPORTANT NOTE: The `-c` flag should be provided with the path to the directory where `secret.txt` is stored,
not to the `secret.txt` itself.

```
"$CONDA_PREFIX/bin/python" -m olctools.database_setup.database_setup \
	-d /PATH/TO/DATABASE_ROOT \
	-c /PATH/TO/RMLST/CREDENTIALS \
	--analysis-type teacup
```

The setup creates a date-versioned folder under the supplied root, such as
`/PATH/TO/DATABASE_ROOT/teacup-YYMMDD`. Pass that generated folder as
`--database_path` to use a specific version, or pass its parent with
`--parental-database-path /PATH/TO/DATABASE_ROOT` to automatically select the
latest Teacup version. Use `--analysis-type cowbat` to create the corresponding
`cowbat-YYMMDD` folder for the full suite; COWBAT supports the same
`--parental-database-path` option. These path options are mutually exclusive.
Both suites download
the curated GeneSeekr targets from Figshare (DOI:
[10.6084/m9.figshare.34506402](https://doi.org/10.6084/m9.figshare.34506402))
when no valid `GeneSeekr/<Genus>/*.fasta` tree is already present. Use
`--geneseekr-source /PATH/TO/GeneSeekr` to provide a local source tree, or
`-o` to refresh the installed archive.
Bakta's full database is downloaded by the suite setup using the same pinned
Bakta 1.11.4 container used for annotation. The setup mounts the host CA bundle
into the container and validates the full schema-6 database before accepting
it, including the bundled AMRFinderPlus release declared by the database
metadata. If Bakta's post-download AMRFinderPlus refresh fails, setup reports
the warning and accepts the archive only when its bundled release is complete.
The COWBAT Python environment does not need a separate Bakta installation.
MetaPhlAn, GTDB-Tk, MOB-suite, PHASTEST, SISTR, and ECtyper databases remain
managed by their respective tools and must be provisioned separately.
Full COWBAT expects an initialized MOB-suite database at
`<database_path>/mob_suite`; MOB-recon uses the pinned
`quay.io/biocontainers/mob_suite:3.1.9--pyhdfd78af_1` container. If the
database is not already present, initialize it with:

```
docker run --rm \
	-v /PATH/TO/cowbat-YYMMDD/mob_suite:/database \
	--entrypoint mob_init \
	quay.io/biocontainers/mob_suite:3.1.9--pyhdfd78af_1 \
	-d /database
```

SeqSero2 runs on trimmed/corrected read FASTQs for Salmonella samples; it does
not require an assembly or a separately provisioned database. Its run-level
results are written separately to `reports/seqsero.tsv`. Summary/metadata
reports continue to use SISTR for Salmonella serotyping.

### Testing

[Unit tests](tests.md)
