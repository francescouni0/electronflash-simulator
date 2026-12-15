"""Archived BEAM input contracts and the independently translated Gate model."""
from pathlib import Path
import tempfile
import unittest
import numpy as np

from minibeam.simulation.egs_machine import (
    APPLICATORS_MM, ENERGIES_MEV, REFERENCE, SOURCE_SIGMA_MM,
    load_machine, read_spectrum, materials_from_pegs, read_jaws,
)


class EGSMachineTests(unittest.TestCase):
    def test_spectrum_count_error_identifies_the_input_and_both_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'trial.spectrum'
            path.write_text('title\n2,0,1\n1,0.2\n2,0.3\n3,0.5\n')
            with self.assertRaisesRegex(ValueError, 'trial.spectrum declares 2 spectrum bins but contains 3 rows'):
                read_spectrum(path)

    def test_archived_head_and_all_applicator_lengths(self):
        for diameter, exit_mm in ((10,532.055),(30,679.055),(40,729.055),(70,987.055),(100,1109.055)):
            with self.subTest(diameter=diameter):
                model=load_machine(diameter)
                self.assertAlmostEqual(model['head_end_z_mm'],329.055)
                self.assertAlmostEqual(model['exit_z_mm'],exit_mm)
                self.assertAlmostEqual(model['layers'][0]['z_max_mm'],.055)
                self.assertEqual(model['layers'][0]['regions'][0]['material'],'TI521ICRU')
                for layer in model['layers']:
                    self.assertGreater(layer['z_max_mm'],layer['z_min_mm'])
                    for previous,region in zip(layer['regions'],layer['regions'][1:]):
                        self.assertEqual(previous['rmax1_mm'],region['rmin1_mm'])
                        self.assertEqual(previous['rmax2_mm'],region['rmin2_mm'])
                self.assertEqual(model['missing_reference_spectrum_replaced'],diameter in (30,40))
        model=load_machine(70)
        self.assertAlmostEqual(model['layers'][-1]['z_max_mm']-model['layers'][-1]['z_min_mm'],605.)
        self.assertAlmostEqual(model['layers'][-1]['regions'][0]['rmax1_mm'],35.)
        self.assertAlmostEqual(SOURCE_SIGMA_MM,.21233045007200477)

    def test_nonuniform_histogram_mass_and_mean(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'spectrum'
            p.write_text('Test histogram\n2,0,1\n1,1\n4,1\n')
            result=read_spectrum(p)
            np.testing.assert_allclose(result['probabilities'],[.25,.75])
            self.assertAlmostEqual(result['mean_MeV'],2.)
            p.write_text('Test histogram\n2,0,0\n1,1\n4,1\n')
            result=read_spectrum(p)
            np.testing.assert_allclose(result['probabilities'],[.5,.5])
            np.testing.assert_allclose(result['density_per_MeV'],[.5,1/6])
            for content in ('title\n2,0,1\n1,1\n1,1\n','title\n2,0,1\n1,-1\n4,1\n',
                            'title\n3,0,1\n1,1\n4,1\n','title\n2,0,7\n1,1\n4,1\n'):
                p.write_text(content)
                with self.assertRaises(ValueError):read_spectrum(p)
        self.assertAlmostEqual(load_machine()['spectrum']['mean_MeV'],8.310974792044572)
        for energy in ENERGIES_MEV:
            self.assertGreater(load_machine(30,energy)['spectrum']['mean_MeV'],0)

    def test_pegs_materials_keep_surrogates_and_rw3_tokens_distinct(self):
        materials=materials_from_pegs()
        carbon=materials['TecaPeek']
        self.assertEqual(carbon['elements'],['C'])
        self.assertEqual(carbon['mass_fractions'],[1.])
        self.assertAlmostEqual(carbon['density_g_cm3'],1.32)
        for name in ('AIR521ICRU','PMMA521ICRU','RW3','RW3[PTW]','RW3_corr'):
            self.assertAlmostEqual(sum(materials[name]['mass_fractions']),1.)
        plain=dict(zip(materials['RW3']['elements'],materials['RW3']['mass_fractions']))
        ptw=dict(zip(materials['RW3[PTW]']['elements'],materials['RW3[PTW]']['mass_fractions']))
        self.assertAlmostEqual(plain['H'],.4895)
        self.assertAlmostEqual(ptw['H'],.0759)
        self.assertNotEqual(materials['RW3']['gate_name'],materials['RW3[PTW]']['gate_name'])

    def test_jaw_contents_override_misleading_filename(self):
        model=read_jaws(REFERENCE/'jaws/jaw9MeV_1-2x2cm.egsinp')
        self.assertEqual(model['positions_mm'],[-5.,5.,-10.,10.])
        self.assertEqual([p['half_width_mm'] for p in model['pairs']],[40.,45.])
        self.assertEqual([(p['z_min_mm'],p['z_max_mm']) for p in model['pairs']],[(.01,3.),(4.,7.)])
        self.assertAlmostEqual(model['egs_transport']['electron_kinetic_cut_MeV'],.1890010539)


if __name__=='__main__':unittest.main()
