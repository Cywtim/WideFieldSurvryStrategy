"""Exercise replay cutoffs and state isolation for the WFST period driver."""

import csv
import json
import tempfile
import unittest
from datetime import date
from pathlib import Path

from wfst_strategy.native_wfst.native_inputs import prepare_inputs, rotation_snapshot


class NativeInputsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "relocated data"
        self.root.mkdir()
        self.scratch = Path(tmp.name) / "trial"
        self.profile = {
            "_root": self.root, "timezone": "Asia/Shanghai", "targets": "targets.csv",
            "exposures": "logs/exposures.csv", "programs": {
                "WF": {"grid": "w", "bands": ["u"]}, "DH": {"grid": "d", "bands": ["u"]}},
            "grids": {"w": {"groups": "w.csv", "group_version": "wf"},
                      "d": {"groups": "d.csv", "group_version": "dh", "version": "corrected"}},
            "native": {"geometry": {"mask.npy": "asset"}, "group_versions": {"WF": "wf", "DH": "dh"},
                       "dh_history_seed": {"through": "2026-12-02", "directory": "logs/dh",
                                           "group_version": "dh", "bands": ["u"]},
                       "rotation_seed": "logs/rotation_seed.json"},
        }
        self.file("asset", "reference")
        self.file("w.csv", "field_id,group\n100,0\n")
        self.file("d.csv", "field_id,group\n200,1\n201,1\n")
        self.file("targets.csv", "program,target_id,field_id\nDH,alpha,200\nDH,beta,201\n")
        self.file("logs/groups/wf/sci_summary_u.csv", "group,261205,261202\n0,1.0,0.5\n")
        self.file("logs/dh/sci_summary_u.csv", "group,261205,261202,261202.1\n0,1,1,\n1,1,62.1,\n")
        self.file("logs/exposures.csv", "program,target_id,observed_at,grid_version,band\n"
                  "DH,alpha,2026-12-03T20:00:00+00:00,corrected,u\n"
                  "DH,alpha,2026-12-04T20:00:00+00:00,corrected,u\n")
        self.snap("logs/rotation_seed.json", "2026-12-02", "wf", {"0": "261202"})

    def file(self, relative, text):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return path

    def snap(self, relative, night, version, picked):
        self.file(relative, json.dumps({"night": night, "group_version": version, "last_picked": picked}))

    def test_mismatched_native_membership(self):
        from wfst_strategy.native_wfst.native_inputs import check_layout
        with self.assertRaisesRegex(ValueError, "native field membership"):
            check_layout(self.profile, {0: [1234567]}, 1)

    def test_reads_prior_calendar_nights_and_approved_state_only(self):
        self.snap("obs/261203/rotation.json", "2026-12-03", "wf", {"7": "261203"})
        self.snap("obs/261204/rotation.json", "2026-12-04", "wf", {"8": "261204"})
        self.snap("trials/261203/rotation.json", "2026-12-03", "wf", {"10": "261203"})
        # Legacy trial layouts must also stay excluded from official rotation.
        self.snap("obs/trials/261203/rotation.json", "2026-12-03", "wf", {"9": "261203"})
        prepare_inputs(self.profile, date(2026, 12, 4), self.scratch)
        matrix = self.scratch / "sci_list/sci_summary_u.csv"
        with matrix.open() as stream:
            reader = csv.DictReader(stream)
            rows = {row["group"]: row for row in reader}
            self.assertEqual(reader.fieldnames, ["group", "261203", "261202", "261201", "261130"])
        self.assertEqual(rows["0"]["261202"], "0.5")
        self.assertEqual(rows["1"]["261202"], "62.1")
        self.assertEqual(rows["1"]["261203"], "0.5")
        self.assertEqual(rotation_snapshot(self.profile, date(2026, 12, 4), self.scratch)["last_picked"],
                         {"7": "261203"})
        (self.scratch / "mask.npy").write_text("changed scratch copy")
        self.assertEqual((self.root / "asset").read_text(), "reference")

    def test_missing_history_or_group_revision_is_actionable(self):
        path = self.root / "logs/groups/wf/sci_summary_u.csv"
        path.unlink()
        with self.assertRaisesRegex(ValueError, "Restore the local observing history"):
            prepare_inputs(self.profile, date(2026, 12, 3), self.scratch)
        self.profile["native"]["group_versions"]["DH"] = "other"
        with self.assertRaisesRegex(ValueError, "must match the active"):
            prepare_inputs(self.profile, date(2026, 12, 3), self.scratch.with_name("next"))

    def test_replays_before_seed_and_ignores_incompatible_rotation(self):
        self.snap("obs/261201/rotation.json", "2026-12-01", "other", {"2": "261201"})
        prepare_inputs(self.profile, date(2026, 12, 2), self.scratch)
        self.assertEqual(rotation_snapshot(self.profile, date(2026, 12, 2), self.scratch)["last_picked"], {})
