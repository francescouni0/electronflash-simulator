"""The three CT panels retain their projected bore and independent zoom."""
import unittest

from matplotlib.backend_bases import MouseEvent
import numpy as np
import SimpleITK as sitk
from matplotlib.backends.backend_agg import FigureCanvasAgg

from minibeam.analysis.ct_validation import plot_geometry
from minibeam.gui.slice_scroll import bind_slice_scroll
from minibeam.gui.theme import CT_VIEWPORT
from minibeam.simulation.ct_geometry import placement


class CTApplicatorProjectionTests(unittest.TestCase):
    def test_projection_survives_scrolling_away_from_the_isocentre(self):
        image = sitk.Image([51, 31, 21], sitk.sitkInt16)
        image.SetSpacing((.8, 1., 1.5))
        plan = placement(image, beam_direction='+z')
        figure, axes = plot_geometry(image, plan, diameter_mm=6., indices=[0, 0, 0], viewport=CT_VIEWPORT)
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        panels = [ax.get_window_extent() for ax in axes]
        self.assertEqual(len(figure.axes), 3)
        np.testing.assert_allclose([p.width for p in panels], panels[0].width)
        np.testing.assert_allclose([p.height for p in panels], panels[0].height)
        outlines = [next(p for p in ax.patches if p.get_label() == 'Projected applicator') for ax in axes]
        np.testing.assert_allclose(np.ptp(outlines[0].get_xy(), axis=0), [6., 6.])
        np.testing.assert_allclose(np.ptp(outlines[1].get_xy(), axis=0), [6., 31.5])

        before = axes[0].get_xlim()
        wheel = []
        bind_slice_scroll(canvas, lambda axis, step: wheel.append((axis, step)), zoom=True)
        zoom = MouseEvent('scroll_event', canvas, *axes[0].transData.transform((0., 0.)), key='control', step=1)
        canvas.callbacks.process('scroll_event', zoom)
        limits = axes[0].get_xlim()
        self.assertLess(abs(limits[1] - limits[0]), abs(before[1] - before[0]))
        self.assertFalse(wheel)
        _, axes = plot_geometry(image, plan, 6., [0, 0, 1], figure, viewport=CT_VIEWPORT, preserve_view=True)
        self.assertEqual(axes[0].get_xlim(), limits)
