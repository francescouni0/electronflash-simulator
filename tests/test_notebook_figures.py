"""Notebook figures must produce image data even without an inline pyplot backend."""
import importlib.util
import unittest
from unittest.mock import patch


@unittest.skipUnless(importlib.util.find_spec("IPython"), "Requires notebook dependencies")
class NotebookFigureTests(unittest.TestCase):
    def test_unmanaged_figure_is_displayed_as_png(self):
        from matplotlib.figure import Figure
        from IPython.display import Image
        from notebooks._common import show_figure

        figure = Figure(figsize=(2, 2))
        figure.subplots().plot([0, 1], [0, 1])
        with patch("IPython.display.display") as display:
            show_figure(figure)
        rendered = display.call_args.args[0]
        self.assertIsInstance(rendered, Image)
        self.assertTrue(rendered.data.startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertIsNotNone(rendered._repr_png_())
