## Tests

A test script and test datasets are included in the repository to ensure that installation of the script and dependencies 
was successful. To run the unit tests (make sure that the cowbat conda environment is active):

```
cd COWBAT
pytest
```

If any test fails, check the output to see where the issues occurred

The Teacup end-to-end integration test is opt-in because it requires a clean
FASTQ directory and a configured Teacup/COWBAT database. Run it with:

```
COWBAT_TEST_SEQUENCE_PATH=/path/to/fastqs \
COWBAT_TEST_DATABASE_PATH=/path/to/teacup-or-cowbat-database \
pytest -m integration tests/test_teacup.py
```

Without both variables, the integration test is skipped; unit and workflow
contract tests still run.