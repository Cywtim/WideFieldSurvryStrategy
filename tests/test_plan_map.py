import importlib.util
from pathlib import Path
import tempfile
import unittest

from wfst_strategy.plot_daily_plan import (
    _draw_program_markers, _draw_reference_fields, _field_boxes, _field_width, _project_mask, render_daily_plan,
)


@unittest.skipUnless(importlib.util.find_spec("matplotlib") and importlib.util.find_spec("numpy"),
                     "requires plotting dependencies")
class PlanMapTests(unittest.TestCase):
    def test_bundled_reference_does_not_depend_on_profile_directory(self):
        from wfst_strategy.config import daily_plot_reference, load
        import numpy as np

        examples = Path(__file__).resolve().parents[1] / "examples"
        profile, _ = load(examples / "wfst" / "project.json")
        with tempfile.TemporaryDirectory() as tmp:
            # Model a new site with no local map or adjacent data repository.
            profile["_root"] = Path(tmp)
            ref = daily_plot_reference(profile)
            with ref.open("rb") as source, np.load(source, allow_pickle=False) as arrays:
                self.assertEqual(arrays["mask"].shape, (720, 1440))
                self.assertEqual(len(arrays["width_deg"]), len(arrays["grid_ra_deg"]))
                self.assertAlmostEqual(float(arrays["height_deg"]), 2.6)
            profile["daily_plot_reference"] = "private/sky.npz"
            self.assertEqual(daily_plot_reference(profile), Path(tmp) / "private/sky.npz")
        generic, _ = load(examples / "independent" / "project.json")
        self.assertIsNone(daily_plot_reference(generic))

    def test_projection_preserves_north_and_east_left(self):
        import numpy as np

        # Mark a patch around RA 0 north of the equator. It belongs left of 18 h.
        mask = np.zeros((180, 360), dtype=bool)
        mask[90:, :30] = True
        mask[90:, 330:] = True
        image = _project_mask(mask)
        self.assertTrue(image[96, 90])
        self.assertFalse(image[83, 90])
        self.assertFalse(image[96, 270])
        self.assertFalse(image[-1, 0])

    def test_field_width_and_clipped_bounds(self):
        import numpy as np

        ra = np.array([10., 12., 15.])
        dec = np.array([30., 32., 36.])
        self.assertEqual(_field_width(13, 34, ra, dec, [2., 3., 4.]), 3.)
        self.assertEqual(_field_boxes(89, 89, 3, 2.6),
                         [(-180, 89, -179, 90), (178, 89, 180, 90)])
        self.assertEqual(_field_boxes(90, 89, 3, 2.6), [(177, 89, 180, 90)])
        self.assertEqual(_field_boxes(30, 90, 3, 2.6), [])
        self.assertEqual(_field_boxes(270, 0, 3, 2.6), [(-3, 0, 0, 2.6)])

    def test_program_symbols_and_counts_use_commanded_pointings(self):
        import numpy as np
        from matplotlib.figure import Figure
        from matplotlib.markers import MarkerStyle

        row = {"commanded_ra_deg": 30, "commanded_dec_deg": -10, "band": "r"}
        programs = ["WF", "DH", "EX.NEP", "EX.M31", "temp", "temp", "unclassified"]
        exposures = [dict(row, program=program) for program in programs] + [row]
        ax = Figure().add_subplot(111, projection="mollweide")
        handles = _draw_program_markers(ax, exposures)
        self.assertEqual([h.get_label() for h in handles],
                         ["WF (1)", "DH (1)", "NEP (1)", "M31 (1)", "temp (2)"])
        for h, shape in zip(handles, ["s", "^", "o", "D", "*"]):
            marker = MarkerStyle(shape)
            path = marker.get_path().transformed(marker.get_transform())
            np.testing.assert_allclose(h.get_paths()[0].vertices, path.vertices)
            np.testing.assert_allclose(h.get_offsets(), np.deg2rad([[-120, -10]]))

    def test_reference_draws_repeats_and_both_modes_write_png(self):
        import numpy as np
        from matplotlib.figure import Figure

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "field-map.npz"
            np.savez(ref, mask=np.zeros((20, 40), dtype="uint8"),
                     grid_ra_deg=[270], grid_dec_deg=[0], width_deg=[3], height_deg=2.6)
            row = {"commanded_ra_deg": 270, "commanded_dec_deg": 0, "band": "r"}
            exposures = [row, row]
            ax = Figure().add_subplot(111, projection="mollweide")
            _draw_reference_fields(ax, exposures, ref)
            paths = ax.collections[0].get_paths()
            self.assertEqual(len(paths), 2)
            np.testing.assert_equal(paths[0].vertices, paths[1].vertices)
            draft = dict(exposures=exposures, project="Survey A", status="draft",
                         night="2026-12-01", start_utc="2026-12-01T22:00:00+00:00",
                         end_utc="2026-12-02T01:00:00+00:00")
            for reference in (None, ref.name):
                profile = dict(_root=root, daily_plot_reference=reference, timezone="UTC")
                for rows in (exposures, []):
                    result = root / "plan.png"
                    render_daily_plan(result, dict(draft, exposures=rows), profile)
                    self.assertTrue(result.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
