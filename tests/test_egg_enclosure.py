import tempfile
import unittest
from pathlib import Path

import numpy as np
import SimpleITK as sitk

from minibeam.gui.commands import build_command, defaults, workflow_for
from minibeam.simulation.ct_preparation import AIR_TAG, conservative_protection
from minibeam.simulation.ct_resources import calculation_zone, transport_image
from minibeam.simulation.egg_enclosure import (
    ACRYLIC_TAG, EGG_DATA, ENCLOSURE_STL, WATER_TAG, acrylic_at, add_enclosure, fit_enclosure, read_enclosure,
)
from minibeam.simulation.multifield import prepare


class EggEnclosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.image = sitk.ReadImage(str(EGG_DATA / 'ct.nii.gz'))
        cls.body = sitk.ReadImage(str(EGG_DATA / 'structures/001_BODY.nii.gz'))
        cls.cad = read_enclosure(ENCLOSURE_STL)

    def test_bottom_seats_inside_the_shelf_opening(self):
        fit = fit_enclosure(self.image, self.body, self.cad)
        self.assertAlmostEqual(self.cad['hole_diameter'], 20., places=4)
        self.assertGreater(fit['insertion'], 2.)
        self.assertLess(fit['insertion'], 5.)
        self.assertGreaterEqual(fit['clearance'], 0.)
        x, _, z = fit['offset']
        shelf_y = fit['shelf_y'] + 1
        self.assertFalse(acrylic_at(self.cad, fit, x, shelf_y, z))
        self.assertTrue(acrylic_at(self.cad, fit, x + 15, shelf_y, z))
        zz, yy, xx = np.nonzero(sitk.GetArrayViewFromImage(self.body))
        at_shelf = yy * self.image.GetSpacing()[1] >= fit['shelf_y']
        sx, sy, sz = self.image.GetSpacing()
        self.assertTrue(at_shelf.any())
        self.assertFalse(acrylic_at(self.cad, fit, xx[at_shelf] * sx, yy[at_shelf] * sy, zz[at_shelf] * sz).any())

    def test_mounted_transport_grid_keeps_body_voxels(self):
        crop, zone = calculation_zone(self.image, 'body', body=self.body)
        crop_body = sitk.RegionOfInterest(self.body, zone['size_xyz'], zone['index_xyz'])
        transport, _ = transport_image(crop, requested=(1., 1., 1.25))
        mounted, masks, region, report = add_enclosure(self.image, self.body, transport, crop_body, AIR_TAG)
        acrylic = masks['egg_enclosure_mask.mhd']
        self.assertGreater(mounted.GetSize()[1], transport.GetSize()[1])
        self.assertEqual(mounted.GetSpacing(), transport.GetSpacing())
        start = [axis.start for axis in reversed(region)]
        np.testing.assert_allclose(mounted.TransformIndexToPhysicalPoint(start), transport.GetOrigin())
        pixels = sitk.GetArrayViewFromImage(mounted)
        body_cells = conservative_protection(sitk.GetArrayViewFromImage(crop_body), transport.GetSize())
        self.assertFalse((acrylic[region] & body_cells).any())
        np.testing.assert_array_equal(pixels[region][body_cells], sitk.GetArrayViewFromImage(transport)[body_cells])
        np.testing.assert_array_equal(pixels == ACRYLIC_TAG, acrylic)
        self.assertEqual(report['material'], 'G4_PLEXIGLASS')
        self.assertFalse(np.any(pixels == WATER_TAG))

    def test_water_fills_both_sides_of_the_shelf_and_respects_body_and_keep_mask(self):
        crop, zone = calculation_zone(self.image, 'body', body=self.body)
        crop_body = sitk.RegionOfInterest(self.body, zone['size_xyz'], zone['index_xyz'])
        keep = sitk.Image(crop.GetSize(), sitk.sitkUInt8)
        keep.CopyInformation(crop)
        keep[1, 1, 1] = 1
        transport, _ = transport_image(crop, requested=(1., 1., 1.25))
        mounted, masks, region, report = add_enclosure(
            self.image, self.body, transport, crop_body, AIR_TAG, water_fill=True, keep=keep)
        water = masks['egg_water_mask.mhd']
        acrylic = masks['egg_enclosure_mask.mhd']
        pixels = sitk.GetArrayViewFromImage(mounted)
        self.assertFalse((water & acrylic).any())
        for native in (crop_body, keep):
            protected = conservative_protection(sitk.GetArrayViewFromImage(native), transport.GetSize())
            self.assertFalse((water[region] & protected).any())
            np.testing.assert_array_equal(pixels[region][protected],
                                          sitk.GetArrayViewFromImage(transport)[protected])
        np.testing.assert_array_equal(pixels == WATER_TAG, water)
        origin = np.asarray(report['cad_origin_native_mm'])
        for (x, y, z), expected in (
            ((25, -25, 15), WATER_TAG),    # below the shelf
            ((25, -25, 90), WATER_TAG),    # above the egg
            ((25, -25, 42), ACRYLIC_TAG),  # shelf
            ((57, -25, 90), ACRYLIC_TAG),  # wall
            ((25, -25, 3), ACRYLIC_TAG),   # base
        ):
            index = mounted.TransformPhysicalPointToIndex((origin + [x, -z, y]).tolist())
            self.assertEqual(mounted[index], expected)
        fill = report['water_fill']
        self.assertEqual(fill['material'], 'G4_WATER')
        self.assertEqual(fill['surface_cad_z_mm'], self.cad['upper'][2])
        self.assertGreater(fill['volume_ml'], 2000.)

    def test_gui_option_is_shared_by_egg_fields(self):
        repo = EGG_DATA.parents[2]
        workflow = workflow_for('egg', beam_input='exit-disc')
        self.assertEqual(defaults(workflow)['ct-egg-enclosure'], 'off')
        self.assertNotIn('ct-egg-enclosure', defaults(workflow_for('mouse')))
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / 'run'
            values = {**defaults(workflow), 'ct-egg-enclosure': 'water', 'output': str(output)}
            command = build_command(workflow, values, repo)
            index = command.index('--ct-egg-enclosure')
            self.assertEqual(command[index + 1], 'water')
            settings = {key: values[key] for key in ('target', 'ct', 'body-mask', 'target-mask',
                                                     'ct-positioning', 'ct-egg-enclosure')}
            plan = dict(schema_version=1, normalization='accumulated-dose', settings=settings,
                        fields=[dict(name='Side', settings={'source-model': 'exit-disc', 'beam-direction': '+x'})])
            field, = prepare(plan, repo, output)
            self.assertEqual(field['settings']['ct-egg-enclosure'], 'water')
