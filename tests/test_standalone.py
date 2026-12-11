"""Regression checks for standalone fragmentation rendering."""

import importlib.abc
import sys
import unittest
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

from pydrawglycan.fragment_path import _resolve_overlay_path
from pydrawglycan import draw_glycan


class RejectExternalApplication(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "glycostudio" or fullname.startswith("glycostudio."):
            raise AssertionError("Rendering attempted to import its consuming application")


class StandaloneTests(unittest.TestCase):
    def test_descriptor_resolves_by_identity_and_linkage(self):
        gal = SimpleNamespace(mono=SimpleNamespace(base="Gal"),
                              bond=SimpleNamespace(code="b1-4"), children=[])
        glcnac = SimpleNamespace(mono=SimpleNamespace(base="GlcNAc"),
                                 bond=SimpleNamespace(code="b1-6"), children=[])
        root = SimpleNamespace(children=[glcnac, gal])
        indices, node = _resolve_overlay_path(
            root, [{"position": 6, "residue": "Glc2NAc", "subtree_signature": "glcnac[]"}]
        )
        self.assertEqual(indices, [1])
        self.assertIs(node, glcnac)
        self.assertIs(_resolve_overlay_path(root, [0])[1], gal)
        with self.assertRaises(IndexError):
            _resolve_overlay_path(root, [{"position": 3, "residue": "Fuc"}])

    def test_fragment_render_without_external_application(self):
        blocker = RejectExternalApplication()
        sys.meta_path.insert(0, blocker)
        try:
            fig, _, _ = draw_glycan(
                "Gal(b1-4)GlcNAc",
                fragment_payload={"glycosidic": [
                    {"path": [0], "series": "B", "label": "B1"}
                ]},
            )
            fig.canvas.draw()
            import matplotlib.pyplot as plt
            plt.close(fig)
        finally:
            sys.meta_path.remove(blocker)


if __name__ == "__main__":
    unittest.main()
