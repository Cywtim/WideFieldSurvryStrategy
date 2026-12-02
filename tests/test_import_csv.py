import csv
import json
import tempfile
import unittest
from pathlib import Path

from wfst_strategy.import_csv import convert


class ImportCSVTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        self.source = folder / "observed.csv"
        self.mapping = folder / "mapping.json"
        self.output = folder / "normalized.csv"
        columns = dict(exposure_id="Frame", observed_at="Start", program="Survey",
                       target_id="Field", band="Filter", seconds="Exposure", quality="Flag")
        self.mapping.write_text(json.dumps({
            "columns": columns, "quality": {"OK": "accepted", "?": "pending"},
            "timezone": "America/New_York",
        }))
        self.header = "Frame,Start,Survey,Field,Filter,Exposure,Flag\n"

    def convert(self, stamp, flag="OK"):
        self.source.write_text(self.header + f"1,{stamp},Alpha,B,i,30,{flag}\n")
        return convert(self.source, self.mapping, self.output)

    def test_offsets_and_local_civil_time(self):
        for stamp in ("2026-12-01 23:30:00", "2026-12-02T04:30:00Z", "2026-12-02T06:30:00+02:00"):
            self.assertEqual(self.convert(stamp, "?"), 1)
            with self.output.open() as handle:
                row = next(csv.DictReader(handle))
            self.assertEqual(row["observed_at"], "2026-12-02T04:30:00+00:00")
            self.assertEqual((row["target_id"], row["quality"]), ("B", "pending"))

    def test_rejected_input_preserves_previous_output(self):
        self.convert("2026-12-01T19:30:00Z")
        previous = self.output.read_bytes()
        for stamp, flag in (("2026-03-08T02:30", "OK"), ("2026-11-01T01:30", "OK"),
                            ("2026-12-01T19:30:00Z", "unspecified")):
            with self.assertRaisesRegex(ValueError, "line 2"):
                self.convert(stamp, flag)
            self.assertEqual(self.output.read_bytes(), previous)
        with self.assertRaisesRegex(ValueError, "distinct"):
            convert(self.source, self.mapping, self.source)
