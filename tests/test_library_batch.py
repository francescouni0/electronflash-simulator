"""A library of simulations prepared from one definition file."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from minibeam.simulation import library_batch

ROOT = Path(__file__).resolve().parents[1]


class LibraryBatchTests(unittest.TestCase):
    def definition(self, folder, entries, defaults=None):
        path = Path(folder)/'library.json'
        path.write_text(json.dumps(dict(schema_version=1, name='test', defaults=defaults or {
            'target': 'water', 'beam-input': 'new-beam', 'beam-events': '1000', 'replay-jobs': '1'},
            entries=entries)))
        return path

    def test_shipped_definitions_are_valid(self):
        for path in sorted((ROOT/'configs/library').glob('*.json')):
            with self.subTest(path.name):
                self.assertTrue(library_batch.check(path, ROOT))

    def test_entries_get_the_defaults_and_names_are_folders(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = self.definition(tmp, [dict(name='a', settings={'beam-events': '5'})])
            _, entries = library_batch.load(path)
            self.assertEqual(entries[0]['settings']['beam-events'], '5')
            self.assertEqual(entries[0]['settings']['target'], 'water')
            for bad in ('', '../a', 'a/b', '.hidden'):
                with self.assertRaisesRegex(ValueError, 'unique folder names'):
                    library_batch.load(self.definition(tmp, [dict(name=bad)]))
            with self.assertRaisesRegex(ValueError, 'unique folder names'):
                library_batch.load(self.definition(tmp, [dict(name='a'), dict(name='a')]))

    def test_prepare_once_then_skip_refuse_changes_and_add_entries(self):
        def fake(request, repo, folder):
            folder.mkdir(parents=True)
            (folder/'chain.json').write_text(json.dumps(request))
        with tempfile.TemporaryDirectory() as tmp, \
                patch('minibeam.simulation.beam_chain.prepare', side_effect=fake) as prepare, \
                patch('minibeam.simulation.beam_chain.check'), patch('builtins.print'):
            output = Path(tmp)/'library'
            path = self.definition(tmp, [dict(name='a', settings={'applicator-mm': '70'})])
            self.assertEqual(library_batch.prepare(path, output), (['a'], []))
            record = json.loads((output/'a'/library_batch.RECORD).read_text())
            self.assertEqual(record['settings']['applicator-mm'], '70')
            # Again with one more entry: only the new one is prepared.
            path = self.definition(tmp, [dict(name='a', settings={'applicator-mm': '70'}), dict(name='b')])
            self.assertEqual(library_batch.prepare(path, output), (['b'], ['a']))
            self.assertEqual(prepare.call_count, 2)
            # Another job split is not another simulation: the prepared entry is kept.
            path = self.definition(tmp, [dict(name='a', settings={'applicator-mm': '70', 'beam-jobs': '100'})])
            self.assertEqual(library_batch.prepare(path, output), ([], ['a']))
            # A changed entry is never silently replaced.
            path = self.definition(tmp, [dict(name='a', settings={'applicator-mm': '40'})])
            with self.assertRaisesRegex(ValueError, 'other settings'):
                library_batch.prepare(path, output)
            # A folder left by an interrupted preparation is not taken for a prepared entry.
            (output/'c').mkdir()
            path = self.definition(tmp, [dict(name='c')])
            with self.assertRaisesRegex(FileExistsError, 'not a prepared library entry'):
                library_batch.prepare(path, output)
            with self.assertRaisesRegex(ValueError, 'Not in'):
                library_batch.prepare(path, output, only=['missing'])


if __name__ == '__main__':
    unittest.main()
