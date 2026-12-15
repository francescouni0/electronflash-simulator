"""Only synthetic ROOT inputs: verify reuse, invalidation, ordering and atomicity."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import uproot

from minibeam.analysis.phase_space import geometry, export_forward
from minibeam.io.phase_space_cache import cached_fingerprint, prepare_forward, cached_json
from minibeam.io.runs import fingerprint


class PhaseSpaceCacheTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.environment = patch.dict(os.environ,EFSIM_PHASE_SPACE_CACHE=str(self.root/'cache'))
        self.environment.start()
        self.addCleanup(self.environment.stop)
        self.source = self.root/'phase_space.root'
        self.write_source()
        (self.root/'run.json').write_text(json.dumps(dict(status='complete',kind='beam_phase_space',actual_events=10)))

    def write_source(self, energy=8.):
        arrays={key:np.zeros(6) for key in ('PrePosition_X','PrePosition_Y','PrePosition_Z','PreDirection_X','PreDirection_Y')}
        arrays.update(PreDirection_Z=np.array([1,-1,1,1,-1,1.]),KineticEnergy=np.full(6,energy),
                      Weight=np.arange(1,7,dtype=float),PDGCode=np.full(6,11,dtype=np.int32))
        with uproot.recreate(self.source) as target:
            target.mktree('beam',{key:value.dtype for key,value in arrays.items()})
            target['beam'].extend(arrays)

    def test_validation_and_hash_are_reused_without_root_or_byte_reads(self):
        expected=geometry(self.source)
        expected_hash=cached_fingerprint(self.source)
        self.assertEqual(expected_hash,fingerprint(self.source))
        with patch('minibeam.analysis.phase_space._geometry',side_effect=AssertionError('Repeated full validation')), \
             patch('minibeam.io.runs.fingerprint',side_effect=AssertionError('Repeated full checksum')):
            self.assertEqual(geometry(self.source),expected)
            self.assertEqual(cached_fingerprint(self.source),expected_hash)

    def test_source_change_invalidates_cache_even_when_size_and_mtime_match(self):
        first=geometry(self.source)
        digest=cached_fingerprint(self.source)
        stat=self.source.stat()
        self.write_source(energy=9.)
        os.utime(self.source,ns=(stat.st_atime_ns,stat.st_mtime_ns))
        second=geometry(self.source)
        self.assertNotEqual(first['species'],second['species'])
        self.assertNotEqual(digest['sha256'],cached_fingerprint(self.source)['sha256'])

    def test_subset_reuse_preserves_order_values_and_avoids_duplicate_storage(self):
        before=self.source.read_bytes()
        first=self.root/'field-01/incident.root'
        second=self.root/'field-02/incident.root'
        prepare_forward(self.source,first,max_records=2)
        with patch('minibeam.analysis.phase_space.export_forward',side_effect=AssertionError('Repeated export')), \
             patch('minibeam.io.runs.fingerprint',side_effect=AssertionError('Repeated source hash')):
            prepare_forward(self.source,second,max_records=2)
        self.assertTrue(os.path.samefile(first,second))
        with first.open('rb') as stream,uproot.open(stream) as source:
            values=source['PhaseSpace'].arrays(library='np')
        np.testing.assert_array_equal(values['Weight'],[1.,3.])
        np.testing.assert_array_equal(values['KineticEnergy'],[8.,8.])
        self.assertEqual(len(values['PDGCode']),2)
        report=json.loads(second.with_suffix('.json').read_text())
        self.assertEqual(report['retained_records'],2)
        self.assertEqual(report['input']['sha256'],fingerprint(self.source)['sha256'])
        self.assertEqual(self.source.read_bytes(),before)
        with self.assertRaises(FileExistsError):prepare_forward(self.source,second,max_records=2)
        with self.assertRaises(ValueError):prepare_forward(self.source,self.source,overwrite=True)

    def test_corrupt_summary_rebuilds_and_failed_exports_are_not_reused(self):
        geometry(self.source)
        for path in (self.root/'cache').glob('*/result.json'):
            path.write_text('{broken')
        self.assertEqual(geometry(self.source)['entries'],6)
        output=self.root/'bad/incident.root'
        with self.assertRaises(ValueError):prepare_forward(self.source,output,max_records=5)
        self.assertFalse(output.exists())
        self.assertEqual(list((self.root/'cache').glob('*/prepared.json')),[])
        prepare_forward(self.source,output,max_records=4)
        self.assertEqual(geometry(output)['entries'],4)
        for manifest in (self.root/'cache').glob('*/prepared.json'):
            manifest.write_text('[]')
        prepare_forward(self.source,self.root/'repaired/incident.root',max_records=4)
        self.assertEqual(geometry(self.root/'repaired/incident.root')['entries'],4)

    def test_modified_prepared_artifact_is_rebuilt(self):
        first=self.root/'first/incident.root'
        prepare_forward(self.source,first)
        prepared=Path(json.loads(first.with_suffix('.json').read_text())['shared_prepared_root'])
        prepared.chmod(0o644)
        prepared.write_bytes(b'broken cache artifact')
        second=self.root/'second/incident.root'
        prepare_forward(self.source,second)
        self.assertEqual(geometry(second)['entries'],4)

    def test_concurrent_preparations_build_only_once(self):
        from concurrent.futures import ThreadPoolExecutor
        import threading
        import time
        barrier=threading.Barrier(2)
        builds=[]
        def build():
            builds.append(True)
            time.sleep(.05)
            return {'ready':True}
        def worker():
            barrier.wait(timeout=5)
            return cached_json(self.source,'concurrency-test',build)
        with ThreadPoolExecutor(max_workers=2) as pool:
            results=list(pool.map(lambda _:worker(),range(2)))
        self.assertEqual(results,[{'ready':True},{'ready':True}])
        self.assertEqual(len(builds),1)

    def test_gui_uses_validated_counts_without_opening_root(self):
        from minibeam.gui.phase_space import particle_counts
        geometry(self.source)
        with patch('uproot.open',side_effect=AssertionError('GUI reopened validated ROOT')):
            self.assertEqual(particle_counts(self.source),{'total':6,'forward':4})
            self.assertEqual(particle_counts(self.source,forward=True),{'total':6,'forward':4})

    def test_direct_export_limit_and_invalid_limits(self):
        output=self.root/'limited.root'
        export_forward(self.source,output,max_records=1)
        self.assertEqual(geometry(output)['forward_entries'],1)
        for limit in (0,-1,1.5):
            with self.assertRaises(ValueError):prepare_forward(self.source,self.root/'invalid.root',max_records=limit)
