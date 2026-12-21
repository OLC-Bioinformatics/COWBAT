"""Unit tests for taxonomy orchestration."""

# Standard library imports
import logging
from unittest.mock import patch

# Third-party imports
from olctools.accessoryFunctions.metadata import CustomBox

# Local imports
from cowbat.taxonomy import taxonomy
from cowbat.teacup_taxonomy import teacup_taxonomy


def test_taxonomy_runs_stages_in_order_and_returns_updated_metadata():
    """Pass each stage's metadata to the next taxonomy analysis."""
    metadata = [CustomBox({'name': 'sample1'})]
    mash_metadata = [CustomBox({'name': 'after-mash'})]
    gtdb_metadata = [CustomBox({'name': 'after-gtdb'})]
    sixteens_metadata = [CustomBox({'name': 'after-sixteens'})]
    calls = []

    def record(name, result):
        def stage(**kwargs):
            calls.append((name, kwargs.get('metadata')))
            return result
        return stage

    with patch('cowbat.taxonomy.run_mash_analyses',
               side_effect=record('mash', mash_metadata)), \
           patch('cowbat.taxonomy.run_metaphlan_analyses',
               side_effect=record('metaphlan', mash_metadata)), \
         patch('cowbat.taxonomy.gtdbtk',
               side_effect=lambda **kwargs: calls.append(('gtdbtk', None))
               or 'gtdbtk.tsv'), \
         patch('cowbat.taxonomy.parse_gtbdtk_output',
               side_effect=lambda **kwargs: calls.append(
                   ('parse_gtdbtk', kwargs['metadata'])
               ) or gtdb_metadata), \
         patch('cowbat.taxonomy.sixteens',
               side_effect=record('sixteens', sixteens_metadata)), \
         patch('cowbat.taxonomy.sixteens_kma',
               side_effect=record('sixteens_kma', sixteens_metadata)), \
         patch('cowbat.taxonomy.write_metadata_to_file') as write_metadata:
        result = taxonomy(
            error_logger=logging.getLogger('taxonomy-errors'),
            log_file='pipeline.log',
            logger=logging.getLogger('taxonomy'),
            metadata=metadata,
            reference_file_path='/references',
            report_path='/reports',
            sequence_path='/sequences',
            threads=4,
        )

    assert result == sixteens_metadata
    assert [name for name, _ in calls] == [
        'mash', 'metaphlan', 'gtdbtk', 'parse_gtdbtk', 'sixteens',
        'sixteens_kma'
    ]
    assert calls[0][1] == metadata
    assert calls[1][1] == mash_metadata
    assert calls[3][1] == mash_metadata
    assert calls[4][1] == gtdb_metadata
    assert calls[5][1] == sixteens_metadata
    assert write_metadata.call_count == 4


def test_teacup_taxonomy_copies_mash_genus_for_downstream_typing():
    """Expose Mash's genus in the shared field required by rMLST."""
    metadata = [CustomBox({
        'name': 'sample1',
        'general': {},
        'mash': {'closest_refseq_genus': 'Escherichia'},
    })]

    with patch(
        'cowbat.teacup_taxonomy.run_mash_analyses', return_value=metadata
    ), patch(
        'cowbat.teacup_taxonomy.sixteens', return_value=metadata
    ) as sixteens, patch(
        'cowbat.teacup_taxonomy.sixteens_kma', return_value=metadata
    ) as sixteens_kma, patch(
        'cowbat.teacup_taxonomy.write_metadata_to_file'
    ):
        result = teacup_taxonomy(
            error_logger=logging.getLogger('taxonomy-errors'),
            log_file='pipeline.log',
            logger=logging.getLogger('taxonomy'),
            metadata=metadata,
            reference_file_path='/references',
            report_path='/reports',
            threads=2,
        )

    assert result is metadata
    assert metadata[0].general.reference_genus == 'Escherichia'
    assert sixteens.call_args.kwargs['metadata'] is metadata
    assert sixteens_kma.call_args.kwargs['metadata'] is metadata
