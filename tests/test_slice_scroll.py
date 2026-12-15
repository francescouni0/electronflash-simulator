"""Slice navigation follows the hovered panel after redraw, without editing beams."""
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import Mock

from matplotlib.figure import Figure

from minibeam.gui.slice_scroll import bind_slice_scroll, next_slice


class SliceScrollTests(TestCase):
    def test_hover_mapping_redraw_rebinding_and_toolbar(self):
        figure = Figure()
        figure.subplots(1, 3)
        figure.add_axes([.9, .1, .02, .5])  # colorbar
        canvas = SimpleNamespace(figure=figure, toolbar=SimpleNamespace(mode=''), mpl_connect=Mock(return_value=1))
        callback = Mock()
        bind_slice_scroll(canvas, callback)
        scroll = canvas.mpl_connect.call_args.args[1]
        for panel, axis in enumerate((2, 1, 0)):
            scroll(SimpleNamespace(inaxes=figure.axes[panel], step=1))
            callback.assert_called_with(axis, 1)
        callback.reset_mock()
        for area in (None, figure.axes[3]):
            scroll(SimpleNamespace(inaxes=area, step=1))
        callback.assert_not_called()
        canvas.toolbar.mode = 'pan/zoom'
        scroll(SimpleNamespace(inaxes=figure.axes[0], step=1))
        callback.assert_not_called()
        canvas.toolbar.mode = ''
        figure.clear(); figure.subplots(3, 1)
        replacement = Mock()
        bind_slice_scroll(canvas, replacement)
        canvas.mpl_connect.assert_called_once()
        scroll(SimpleNamespace(inaxes=figure.axes[2], step=-2))
        replacement.assert_called_once_with(0, -2)

    def test_single_panel_colorbar_and_bounds(self):
        figure = Figure(); figure.subplots(1, 2)
        canvas = SimpleNamespace(figure=figure, mpl_connect=Mock(return_value=1))
        callback = Mock()
        bind_slice_scroll(canvas, callback, single_axis=lambda: 1)
        scroll = canvas.mpl_connect.call_args.args[1]
        scroll(SimpleNamespace(inaxes=figure.axes[1], step=1))
        callback.assert_not_called()
        scroll(SimpleNamespace(inaxes=figure.axes[0], step=-1))
        callback.assert_called_once_with(1, -1)
        self.assertEqual(next_slice(0, -1, 5), 0)
        self.assertEqual(next_slice(4, 1, 5), 4)
        self.assertEqual(next_slice(0, 1, 1), 0)

    def test_setup_and_fields_change_only_slice_indices(self):
        from minibeam.gui.app import App
        from minibeam.gui.fields import FieldEditor
        image = SimpleNamespace(GetSize=lambda: (4, 5, 6))
        form = SimpleNamespace(key='mouse', values=lambda: {'ct': 'mouse.mha'})
        app = SimpleNamespace(current_form=lambda: form, anatomy_slice_indices=[1, 2, 3],
                              anatomy_preview=SimpleNamespace(image=image), refresh_setup_preview=Mock())
        App.scroll_planning_slice(app, 2, 1)
        self.assertEqual(app.anatomy_slice_indices, [1, 2, 4])
        app.refresh_setup_preview.assert_called_once()
        fields = SimpleNamespace(task='mouse', plot_image=image, plot_indices=[1, 2, 3], preview_all=Mock())
        FieldEditor.scroll_slice(fields, 0, -1)
        self.assertEqual(fields.plot_indices, [0, 2, 3])
        fields.preview_all.assert_called_once()

    def test_dose_scroll_updates_one_slider_and_one_slice_render(self):
        from minibeam.gui.dose_viewer import DoseViewer
        values = [1, 2, 3]
        sliders = [SimpleNamespace(get=lambda i=i: values[i],
                                   set=lambda value, i=i: values.__setitem__(i, value)) for i in range(3)]
        viewer = SimpleNamespace(ready=True, sliders=sliders, slice_changed=Mock(),
                                 data=SimpleNamespace(display_image=SimpleNamespace(GetSize=lambda: (4, 5, 6))))
        DoseViewer.scroll_slice(viewer, 1, 1)
        self.assertEqual(values, [1, 3, 3])
        self.assertTrue(viewer.ready)
        viewer.slice_changed.assert_called_once()

    def test_placement_and_result_preview_scroll_handlers(self):
        from minibeam.gui.ct_viewer import CTViewer
        from minibeam.gui.app import App
        image = SimpleNamespace(GetSize=lambda: (4, 5, 6))
        placement = SimpleNamespace(indices=[1, 2, 3], image=image, sliders=[Mock(), Mock(), Mock()],
                                    slice_changed=Mock())
        CTViewer.scroll_slice(placement, 2, 1)
        placement.sliders[2].set.assert_called_once_with(4)
        placement.slice_changed.assert_called_once_with(2, 4)
        result = SimpleNamespace(volume=SimpleNamespace(shape=(6, 5, 4)),
                                 slice=SimpleNamespace(get=lambda: 2, set=Mock()), draw_slice=Mock())
        App.scroll_result_slice(result, 0, 1)
        result.slice.set.assert_called_once_with(3)
        result.draw_slice.assert_called_once()
