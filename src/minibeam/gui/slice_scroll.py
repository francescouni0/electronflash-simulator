"""Mouse-wheel slice navigation shared by the embedded image canvases."""
import math

from matplotlib.layout_engine import ConstrainedLayoutEngine
from minibeam.analysis.ct_validation import VIEWS


class SliceLayout(ConstrainedLayoutEngine):
    """Reuse margins until a resize, a panel rebuild or a title height change."""

    def execute(self, figure):
        if not any(ax.get_gid() in ('ct-0', 'ct-1', 'ct-2') for ax in figure.axes):
            return super().execute(figure)
        panels = tuple(id(ax) for ax in figure.axes)
        titles = tuple(text.get_text().count('\n') for text in figure.texts)
        key = (tuple(figure.bbox.bounds), figure.dpi, panels, titles)
        if key != getattr(self, '_previous', None):
            super().execute(figure)
            self._previous = key


def bind_slice_scroll(canvas, callback, *, single_axis=None, zoom=False):
    """Call callback(image_axis, signed_steps) for the slice under the pointer.

    Resolve axes on each event because redraws replace Matplotlib axes. Ignore
    toolbars, colorbars and margins. Matplotlib normalizes Linux and Windows
    wheel events. Rebinding updates the handler without adding subscriptions.
    single_axis supplies the active image axis for a one-panel result preview.
    """
    if type(canvas.figure.get_layout_engine()) is ConstrainedLayoutEngine:
        canvas.figure.set_layout_engine(SliceLayout())
    canvas._slice_scroll_callback = callback
    canvas._slice_scroll_axis = single_axis
    canvas._slice_scroll_zoom = zoom
    if hasattr(canvas, '_slice_scroll_connection'):
        return

    def scroll(event):
        if getattr(getattr(canvas, 'toolbar', None), 'mode', ''):
            return
        axes = canvas.figure.axes
        views = axes[:1] if canvas._slice_scroll_axis is not None else axes[:3]
        step = event.step
        if not step or not math.isfinite(step):
            return
        target = event.inaxes
        if target is None:
            return
        control = 'ctrl' in getattr(event, 'modifiers', ()) or getattr(event, 'key', None) in ('control', 'ctrl')
        if (canvas._slice_scroll_zoom and control
                and target.get_gid() in ('ct-0', 'ct-1', 'ct-2')
                and event.xdata is not None and event.ydata is not None):
            factor = 1.2 ** -max(-10, min(10, step))
            for centre, getter, setter in ((event.xdata, target.get_xlim, target.set_xlim),
                                           (event.ydata, target.get_ylim, target.set_ylim)):
                lo, hi = getter()
                setter(centre + factor * (lo - centre), centre + factor * (hi - centre))
            canvas.draw_idle()
            return
        if target not in views:
            return
        axis = (canvas._slice_scroll_axis() if canvas._slice_scroll_axis is not None
                else VIEWS[axes.index(event.inaxes)][0])
        canvas._slice_scroll_callback(axis, int(math.copysign(max(1, round(abs(step))), step)))

    canvas._slice_scroll_connection = canvas.mpl_connect('scroll_event', scroll)


def next_slice(index, step, count):
    return min(count - 1, max(0, int(round(index)) + step))
