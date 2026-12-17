## Tutorial

### Basic settings

The pipelines are designed to run with a minimum of two supplied parameters:

    * path to FASTQ sequence data (-s)
    * path to reference database (-d)

Both commands are installed in the shared `cowbat` environment. The separate
SeqSero2 environment must also be on `PATH` as described in the installation
guide.

The following command will run the pipeline on the supplied sequences with default parameters
    
```
cowbat -s /path/to/sequences -d /path/to/database

```

For the reduced Teacup workflow, run:

```
teacup -s /path/to/sequences -d /path/to/database

```

To automatically use the newest installed suite database under a parent
directory, use `--parental-database-path` instead of `-d`. The suite name is
used to select the matching `teacup-YYMMDD` or `cowbat-YYMMDD` directory:

```
cowbat -s /path/to/sequences --parental-database-path /path/to/databases
teacup -s /path/to/sequences --parental-database-path /path/to/databases
```

### Optional parameters

Both commands accept `-t/--threads` and `-l/--log` (`DEBUG`, `INFO`,
`WARNING`, `ERROR`, or `CRITICAL`). Their required paths and all available
options are listed by `cowbat --help` and `teacup --help`.

```
```