"""Exercise the independent saved-draft renderer and its output contract."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class PlotDraftCliTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.profile = root / "telescope" / "project.json"
        shutil.copytree(ROOT / "examples" / "independent", self.profile.parent)
        # Redrawing the draft needs no exposure history and no scheduler run.
        (self.profile.parent / "exposures.csv").unlink()
        self.source = root / "draft.json"
        self.output = root / "previews" / "night.png"
        profile = json.loads(self.profile.read_text())
        self.draft = {
            "status": "draft", "project": profile["project"], "revision": profile["revision"],
            "night": "2026-12-08", "start_utc": "2026-12-09T02:00:00Z", "end_utc": "2026-12-09T03:00:00Z",
            "exposures": [{"commanded_ra_deg": 93.0, "commanded_dec_deg": -30.0, "band": "i"}],
        }

    def invoke(self):
        self.source.write_text(json.dumps(self.draft))
        return subprocess.run(
            [sys.executable, "-B", "-m", "wfst_strategy.plot_daily_plan",
             "--profile", str(self.profile), "--input", str(self.source), "--output", str(self.output)],
            cwd=ROOT, capture_output=True, text=True
        )

    def test_redraws_without_modifying_nightly_products(self):
        obs = self.profile.parent / "obs" / "261208"
        obs.mkdir(parents=True)
        csv = obs / "261208_daily_update.csv"
        csv.write_bytes(b"original observing list")
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(self.output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertEqual(csv.read_bytes(), b"original observing list")
        self.assertEqual(list(obs.iterdir()), [csv])
        self.assertEqual(json.loads(self.source.read_text()), self.draft)

    def test_invalid_input_preserves_preview(self):
        self.output.parent.mkdir()
        self.output.write_bytes(b"old preview")
        for changes, reason in [
            ({"revision": "other-revision"}, "revision"),
            ({"status": "report"}, "nightly draft"),
            ({"exposures": [{"band": "i", "commanded_ra_deg": 10, "commanded_dec_deg": -180}]}, "Dec"),
        ]:
            with self.subTest(reason=reason):
                original = self.draft.copy()
                self.draft.update(changes)
                result = self.invoke()
                self.draft = original
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(reason, result.stderr)
                self.assertEqual(self.output.read_bytes(), b"old preview")
