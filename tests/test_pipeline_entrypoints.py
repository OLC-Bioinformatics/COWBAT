"""Contract tests for the full and reduced COWBAT entry points."""

import logging
from contextlib import ExitStack
from unittest.mock import patch

import pytest
from olctools.accessoryFunctions.metadata import CustomBox

import cowbat.cowbat as full_entrypoint
import cowbat.teacup as teacup_entrypoint
from cowbat.cowbat import CowbatCOWBAT
from cowbat.pipeline import resolve_parental_database_path
from cowbat.teacup import TeacupCOWBAT
from cowbat.teacup_agnostic_typing import teacup_agnostic_typing
from cowbat.teacup_taxonomy import teacup_taxonomy


def _make_pipeline(pipeline_class, tmp_path, threads=2, create_paths=True):
    if create_paths:
        (tmp_path / 'sequences').mkdir(exist_ok=True)
        (tmp_path / 'databases').mkdir(exist_ok=True)
    with patch('cowbat.pipeline.check_programs', return_value=[]), \
            patch(
                'cowbat.pipeline.initialize_logging',
                return_value=(logging.getLogger('pipeline'),
                              logging.getLogger('pipeline-errors')),
            ), \
            patch('cowbat.pipeline.read_checkpoint', return_value=''):
        return pipeline_class(
            sequence_path=str(tmp_path / 'sequences'),
            database_path=str(tmp_path / 'databases'),
            logging_level='INFO',
            threads=threads,
        )


def test_pipeline_requires_existing_directories_and_positive_threads(tmp_path):
    with pytest.raises(FileNotFoundError, match='Sequence path'):
        _make_pipeline(CowbatCOWBAT, tmp_path, create_paths=False)

    sequence_path = tmp_path / 'sequences'
    sequence_path.mkdir()
    with pytest.raises(FileNotFoundError, match='Database path'):
        _make_pipeline(CowbatCOWBAT, tmp_path, create_paths=False)

    database_path = tmp_path / 'databases'
    database_path.mkdir()
    with pytest.raises(ValueError, match='Threads must be at least one'):
        _make_pipeline(
            CowbatCOWBAT, tmp_path, threads=0, create_paths=False
        )


def test_entry_points_have_distinct_stage_contracts(tmp_path):
    """Full COWBAT keeps broad dispatch; Teacup selects reduced dispatch."""
    full = _make_pipeline(CowbatCOWBAT, tmp_path)
    teacup = _make_pipeline(TeacupCOWBAT, tmp_path)

    assert [name for name, _ in full.pipeline_steps] == [
        'quality', 'assemble', 'taxonomy', 'quality_report',
        'agnostic_typing', 'stec', 'genus_specific_typing',
        'report_and_cleanup',
    ]
    assert [name for name, _ in teacup.pipeline_steps] == [
        'quality', 'assemble', 'taxonomy', 'quality_report',
        'agnostic_typing', 'stec', 'genus_specific_typing',
        'report_and_cleanup',
    ]
    assert full.pipeline_steps[2][1].__module__ == 'cowbat.taxonomy'
    assert teacup.pipeline_steps[2][1].__module__ == 'cowbat.teacup_taxonomy'
    assert full.pipeline_steps[4][1].__module__ == 'cowbat.agnostic_typing'
    assert (
        teacup.pipeline_steps[4][1].__module__
        == 'cowbat.teacup_agnostic_typing'
    )
    assert full.teacup is False
    assert teacup.teacup is True
    assert full.checkpoint_file.endswith('.checkpoint.cowbat')
    assert teacup.checkpoint_file.endswith('.checkpoint.teacup')
    assert full.checkpoint_file != teacup.checkpoint_file


@pytest.mark.parametrize(
    'analysis_type',
    ('teacup', 'cowbat'),
)
def test_resolves_latest_matching_database_version(tmp_path, analysis_type):
    parent = tmp_path / 'databases'
    parent.mkdir()
    older = parent / f'{analysis_type}-260914'
    newer = parent / f'{analysis_type}-261001'
    unrelated_name = (
        'cowbat-261015' if analysis_type == 'teacup' else 'teacup-261015'
    )
    unrelated = parent / unrelated_name
    invalid = parent / f'{analysis_type}-269931'
    for directory in (older, newer, unrelated, invalid):
        directory.mkdir()

    resolved = resolve_parental_database_path(
        parental_database_path=str(parent),
        analysis_type=analysis_type,
    )

    assert resolved == str(newer)


def test_teacup_resolver_falls_back_to_cowbat_database(tmp_path):
    parent = tmp_path / 'databases'
    parent.mkdir()
    cowbat_database = parent / 'cowbat-261015'
    cowbat_database.mkdir()

    resolved = resolve_parental_database_path(
        parental_database_path=str(parent),
        analysis_type='teacup',
    )

    assert resolved == str(cowbat_database)


def test_teacup_resolver_prefers_teacup_over_newer_cowbat(tmp_path):
    parent = tmp_path / 'databases'
    parent.mkdir()
    teacup_database = parent / 'teacup-261001'
    teacup_database.mkdir()
    (parent / 'cowbat-261015').mkdir()

    resolved = resolve_parental_database_path(
        parental_database_path=str(parent),
        analysis_type='teacup',
    )

    assert resolved == str(teacup_database)


@pytest.mark.parametrize(
    ('entrypoint', 'pipeline_class', 'analysis_type'),
    (
        (teacup_entrypoint, TeacupCOWBAT, 'teacup'),
        (full_entrypoint, CowbatCOWBAT, 'cowbat'),
    ),
)
def test_cli_accepts_parental_database_path(
    tmp_path, monkeypatch, entrypoint, pipeline_class, analysis_type
):
    parent = tmp_path / 'databases'
    versioned_path = parent / f'{analysis_type}-261001'
    versioned_path.mkdir(parents=True)
    monkeypatch.setattr(
        'sys.argv',
        [
            analysis_type,
            '--sequence_path', str(tmp_path / 'sequences'),
            '--parental-database-path', str(parent),
        ],
    )
    with patch.object(entrypoint, pipeline_class.__name__) as pipeline:
        entrypoint.cli()

    pipeline.assert_called_once()
    assert pipeline.call_args.kwargs['database_path'] == str(versioned_path)
    pipeline.return_value.main.assert_called_once()


def test_teacup_cli_falls_back_to_parental_cowbat_database(
    tmp_path, monkeypatch
):
    parent = tmp_path / 'databases'
    cowbat_database = parent / 'cowbat-261015'
    cowbat_database.mkdir(parents=True)
    monkeypatch.setattr(
        'sys.argv',
        [
            'teacup',
            '--sequence_path', str(tmp_path / 'sequences'),
            '--parental-database-path', str(parent),
        ],
    )
    with patch.object(teacup_entrypoint, 'TeacupCOWBAT') as pipeline:
        teacup_entrypoint.cli()

    assert pipeline.call_args.kwargs['database_path'] == str(cowbat_database)
    pipeline.return_value.main.assert_called_once()


@pytest.mark.parametrize(
    ('entrypoint', 'analysis_type'),
    ((teacup_entrypoint, 'teacup'), (full_entrypoint, 'cowbat')),
)
def test_database_path_options_are_mutually_exclusive(
    monkeypatch, entrypoint, analysis_type
):
    monkeypatch.setattr(
        'sys.argv',
        [
            analysis_type,
            '--sequence_path', '/reads',
            '--database_path', f'/databases/{analysis_type}-261001',
            '--parental_database_path', '/databases',
        ],
    )

    with pytest.raises(SystemExit):
        entrypoint.cli()


def test_parental_database_path_requires_matching_version(tmp_path):
    parent = tmp_path / 'databases'
    parent.mkdir()
    (parent / 'teacup-latest').mkdir()
    (parent / 'cowbat-latest').mkdir()

    with pytest.raises(
        FileNotFoundError,
        match='teacup-YYMMDD or cowbat-YYMMDD',
    ):
        resolve_parental_database_path(
            parental_database_path=str(parent),
            analysis_type='teacup',
        )


def test_entry_points_preflight_all_stage_commands():
    """Check command names invoked by shared shell-backed stages."""
    required_commands = {
        'bowtie2-build', 'confindr.py', 'makeblastdb', 'reformat.sh',
        'SeqSero2_package.py',
    }

    assert required_commands <= set(full_entrypoint.PROGRAMS)
    assert required_commands <= set(teacup_entrypoint.PROGRAMS)
    assert 'docker' in teacup_entrypoint.PROGRAMS
    assert 'bakta' not in teacup_entrypoint.PROGRAMS
    assert 'docker compose' in full_entrypoint.PROGRAMS
    assert 'docker compose' not in teacup_entrypoint.PROGRAMS
    assert 'centrifuge' not in full_entrypoint.PROGRAMS
    assert 'centrifuge' not in teacup_entrypoint.PROGRAMS


def test_both_workflows_run_every_stage_through_finalization(tmp_path):
    """Execute each configured stage and checkpoint through finalization."""
    stage_names = (
        'quality', 'assemble', 'taxonomy', 'quality_report',
        'agnostic_typing', 'stec', 'genus_specific_typing',
        'report_and_cleanup',
    )
    stage_symbols = (
        'quality', 'assemble', 'taxonomy', 'write_quality_report',
        'agnostic_typing', 'stec', 'genus_specific_typing',
        'report_and_cleanup',
    )
    workflows = (
        (CowbatCOWBAT, full_entrypoint, False, 'cowbat.pipeline'),
        (TeacupCOWBAT, teacup_entrypoint, True, 'cowbat.teacup'),
    )

    for index, (pipeline_class, entrypoint, teacup, checkpoint_module) in \
            enumerate(workflows):
        sequence_path = tmp_path / f'sequences-{index}'
        sequence_path.mkdir()
        database_path = tmp_path / 'databases'
        database_path.mkdir(exist_ok=True)
        metadata = [CustomBox({'name': 'sample'})]
        logger = logging.getLogger(f'pipeline-{index}')
        error_logger = logging.getLogger(f'pipeline-errors-{index}')
        with ExitStack() as stack:
            stack.enter_context(
                patch('cowbat.pipeline.check_programs', return_value=[])
            )
            stack.enter_context(patch(
                'cowbat.pipeline.initialize_logging',
                return_value=(logger, error_logger),
            ))
            stack.enter_context(
                patch('cowbat.pipeline.read_checkpoint', return_value='')
            )
            checkpoints = stack.enter_context(patch(
                f'{checkpoint_module}.write_checkpoint'
            ))
            stage_mocks = {
                step: stack.enter_context(patch.object(
                    entrypoint, symbol, autospec=True,
                    return_value=metadata,
                ))
                for step, symbol in zip(stage_names, stage_symbols)
            }

            pipeline = pipeline_class(
                sequence_path=str(sequence_path),
                database_path=str(database_path),
                logging_level='INFO',
                threads=2,
            )
            pipeline.metadata = metadata
            pipeline.run_next_step()

        assert [name for name, _ in pipeline.pipeline_steps] == list(stage_names)
        assert all(mock.call_count == 1 for mock in stage_mocks.values())
        assert stage_mocks['report_and_cleanup'].call_args.kwargs['teacup'] \
            is teacup
        assert [call.kwargs['step'] for call in checkpoints.call_args_list] \
            == list(stage_names)


def test_teacup_taxonomy_runs_mash_and_both_sixteens_analyses():
    """Teacup taxonomy runs legacy and KMA 16S workflows."""
    metadata = [CustomBox({
        'name': 'sample',
        'general': {},
        'mash': {'closest_refseq_genus': 'Escherichia'},
    })]
    with patch('cowbat.teacup_taxonomy.run_mash_analyses',
               return_value=metadata) as mash, \
            patch('cowbat.teacup_taxonomy.sixteens',
                  return_value=metadata) as sixteens, \
            patch('cowbat.teacup_taxonomy.sixteens_kma',
                  return_value=metadata) as sixteens_kma, \
            patch('cowbat.teacup_taxonomy.write_metadata_to_file') as write:
        result = teacup_taxonomy(
            error_logger=logging.getLogger('error'),
            log_file='pipeline.log', logger=logging.getLogger('pipeline'),
            metadata=metadata, reference_file_path='/db',
            report_path='/reports', threads=2,
        )

    assert result is metadata
    assert metadata[0].general.reference_genus == 'Escherichia'
    mash.assert_called_once()
    sixteens.assert_called_once()
    sixteens_kma.assert_called_once()
    assert sixteens_kma.call_args.kwargs['reference_database'] \
        == 'sixteens_refseq'
    assert write.call_count == 2


def test_teacup_agnostic_typing_runs_only_rmlst():
    """Teacup agnostic typing does not invoke resistance or plasmid stages."""
    metadata = [CustomBox({'name': 'sample'})]
    with patch('cowbat.teacup_agnostic_typing.rmlst',
               return_value=metadata) as rmlst, \
            patch(
                'cowbat.teacup_agnostic_typing.write_metadata_to_file'
            ) as write:
        result = teacup_agnostic_typing(
            error_logger=logging.getLogger('error'),
            log_file='pipeline.log', logger=logging.getLogger('pipeline'),
            metadata=metadata, reference_file_path='/db',
            report_path='/reports', threads=2,
        )

    assert result is metadata
    rmlst.assert_called_once()
    write.assert_called_once()
