"""Import native logs from an independent telescope through the public CLI."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from wfst_strategy.nightly_update import _commit

ROOT = Path(__file__).resolve().parents[1]

# A camera team's adapter for JSON night files, independent of the WFST workbook.
ADAPTER = '''import argparse
import csv
import json
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--nightly-input", required=True, type=Path)
parser.add_argument("--output-dir", required=True, type=Path)
args = parser.parse_args()
source = args.nightly_input
output = args.output_dir
output.mkdir()
raw = Path("raw/nightly")
sources = {f.name: f for f in raw.glob("*.json")}
sources[source.name] = source
rows, audits = [], []
for name, path in sorted(sources.items()):
    night = json.loads(path.read_text())
    rows.append(dict(exposure_id=night["id"], observed_at=night["time"], program="Monitoring",
                     target_id=night["target"], band="i", seconds=40, quality=night["quality"]))
    audits.append(dict(night=night["night"], source=str(raw / name), input_rows=1,
                       accepted=int(night["quality"] == "accepted"),
                       rejected=int(night["quality"] == "rejected"), pending=0))
for filename, records in [("exposures.csv", rows), ("nightly_import.csv", audits)]:
    with (output / filename).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
summary = dict(ledger_rows=len(rows), archived_nights=len(audits), selected_input_rows=len(rows))
(output / "import_summary.json").write_text(json.dumps(summary))
incoming = json.loads(source.read_text())
archive = incoming.get("archive_path", str(raw / source.name))
print(json.dumps(dict(night=incoming["night"], archive_path=archive,
                      nightly_result=next(a for a in audits if a["night"] == incoming["night"]))))
'''


class NightlyUpdateTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.project = self.root / "southern camera"
        shutil.copytree(ROOT / "examples/independent", self.project)
        self.profile = self.project / "project.json"
        conf = json.loads(self.profile.read_text())
        conf.update(exposures="logs/exposures.csv", complete_nights=[], nightly_log_adapter="camera.py")
        self.profile.write_text(json.dumps(conf))
        (self.project / "camera.py").write_text(ADAPTER)
        self.ledger = self.project / conf["exposures"]
        self.ledger.parent.mkdir()
        self.ledger.write_text((self.project / "exposures.csv").read_text().splitlines()[0] + "\n")

    def source(self, day=1, quality="accepted", **changes):
        night = f"2026-12-{day:02d}"
        source = self.root / f"{night}.json"
        night_data = dict(night=night, id=f"camera-{day}", time=f"{night}T23:00:00-03:00",
                          target="A", quality=quality)
        night_data.update(changes)
        source.write_text(json.dumps(night_data))
        return source

    def cli(self, *args, success=True):
        env = dict(os.environ, PYTHONPATH=str(ROOT), PYTHONDONTWRITEBYTECODE="1")
        result = subprocess.run([sys.executable, "-B", "-m", "wfst_strategy",
                                 "--profile", str(self.profile), *map(str, args)],
                                cwd=self.root, env=env, capture_output=True, text=True)
        if not success:
            self.assertNotEqual(result.returncode, 0)
            return result.stderr
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads(result.stdout)

    def update(self, path, *flags, **kwargs):
        return self.cli("logs", "update", path, *flags, **kwargs)

    def history(self):
        with self.ledger.open(newline="") as f:
            return {r["exposure_id"]: r["quality"] for r in csv.DictReader(f)}

    def test_new_nights_retry_and_corrected_file(self):
        first, second = self.source(1), self.source(2)
        published = self.update(first)
        archive = self.project / "raw/nightly" / first.name
        self.assertEqual(published["status"], "updated")
        self.assertEqual(published["night"], "2026-12-01")
        self.assertEqual(Path(published["archive_path"]), archive)
        self.assertEqual(archive.read_bytes(), first.read_bytes())
        self.assertEqual(self.update(first)["status"], "unchanged")
        self.update(second)
        self.assertEqual(self.history(), {"camera-1": "accepted", "camera-2": "accepted"})

        original = archive.read_bytes()
        corrected = self.source(1, quality="rejected")
        self.update(corrected, success=False)
        self.assertEqual(archive.read_bytes(), original)
        self.assertEqual(self.history()["camera-1"], "accepted")
        self.update(corrected, "--replace")
        self.assertEqual(archive.read_bytes(), corrected.read_bytes())
        self.assertEqual(self.history(), {"camera-1": "rejected", "camera-2": "accepted"})
        counts = self.cli("report", "--since", "2026-12-01", "--as-of", "2026-12-02")
        a = next(row for row in counts["rows"] if row["target_id"] == "A")
        self.assertEqual(a["accepted_exposures"], 1)
        self.assertFalse(a["counts_complete"])

    def test_invalid_input_and_unsafe_archive_do_not_replace_history(self):
        self.update(self.source(1))
        paths = [self.ledger, self.ledger.parent / "nightly_import.csv", self.ledger.parent / "import_summary.json"]
        before = [path.read_bytes() for path in paths]
        broken = self.source(2)
        broken.write_text("invalid json")
        self.update(broken, success=False)
        self.update(self.source(2, target="unknown"), success=False)
        self.assertIn("import audit", self.update(self.source(2, time="2026-12-04T23:00:00-03:00"),
                                                   success=False))
        self.update(self.source(2, archive_path="../escaped.json"), success=False)
        self.assertFalse((self.root / "escaped.json").exists())
        self.assertFalse((self.project / "raw/nightly" / broken.name).exists())
        self.assertEqual([path.read_bytes() for path in paths], before)

    def test_missing_previous_raw_night_cannot_drop_history(self):
        first = self.source(1)
        self.update(first)
        (self.project / "raw/nightly" / first.name).unlink()
        second = self.source(2)
        self.update(second, success=False)
        self.assertFalse((self.project / "raw/nightly" / second.name).exists())
        self.assertEqual(self.history(), {"camera-1": "accepted"})
        corrected = self.source(1, quality="rejected")
        self.assertIn("--replace", self.update(corrected, success=False))
        self.assertEqual(self.update(corrected, "--replace")["status"], "updated")

    def test_profile_regex_dates_and_adapter_agree(self):
        conf = json.loads(self.profile.read_text())
        conf.update(nightly_log_filename_pattern=r"(?P<night>[0-9]{4}-[0-9]{2}-[0-9]{2})[.]json",
                    nightly_log_date_format="%Y-%m-%d")
        self.profile.write_text(json.dumps(conf))
        source = self.source(2)
        upper = source.rename(source.with_suffix(".JSON"))
        self.assertEqual(self.update(upper)["night"], "2026-12-02")
        for name, fragment in (("prefix2026-12-02.json", "does not match"),
                               ("2026-02-30.json", "Invalid observing night"),
                               ("2026-12-03.json", "differs from filename")):
            candidate = self.root / name
            shutil.copyfile(upper, candidate)
            self.assertIn(fragment, self.update(candidate, success=False))
            self.assertFalse((self.project / "raw/nightly" / name).exists())
        conf["nightly_log_filename_pattern"] = "[0-9]+"
        self.profile.write_text(json.dumps(conf))
        self.assertIn("named 'night'", self.update(upper, success=False))

    def test_failed_publication_restores_previous_files(self):
        work = self.root / "work"
        work.mkdir()
        journal = self.root / ".nightly-rollback"
        new_archive, old_log, ledger = [self.root / n for n in ("archive", "audit", "ledger")]
        old_log.write_text("old audit")
        ledger.write_text("old ledger")
        staged = []
        for i, dest in enumerate((new_archive, old_log, ledger)):
            src = work / str(i)
            src.write_text("replacement")
            staged.append((src, dest))
        replace = os.replace

        def fail_on_ledger(src, dest):
            if src == staged[-1][0]:
                raise OSError("simulated disk failure")
            replace(src, dest)

        with patch("wfst_strategy.nightly_update.os.replace", side_effect=fail_on_ledger):
            with self.assertRaisesRegex(OSError, "simulated disk failure"):
                _commit(self.root, staged, journal, work)
        self.assertFalse(new_archive.exists())
        self.assertEqual(old_log.read_text(), "old audit")
        self.assertEqual(ledger.read_text(), "old ledger")
        self.assertFalse(journal.exists())
