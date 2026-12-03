"""Regression checks through the CLI, including the two published examples."""
import csv
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def cli(profile, *args):
    return subprocess.run([sys.executable, "-B", "-m", "wfst_strategy", "--profile", str(profile), *args],
                          cwd=ROOT, capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))


class ProjectTests(unittest.TestCase):
    def test_independent_night(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        telescope = Path(temp.name) / "southern"
        shutil.copytree(ROOT / "examples/independent", telescope)
        profile = telescope / "project.json"
        obs = cli(profile, "report", "--as-of", "2026-12-01")
        self.assertEqual(obs.returncode, 0, obs.stderr)
        a, b = json.loads(obs.stdout)["rows"]
        self.assertEqual((a["visit_nights"], a["due_by"], b["accepted_exposures"]), (1, "2026-12-08", 0))
        draft = cli(profile, "plan", "--start", "2026-12-09T02:00:00Z", "--end", "2026-12-09T03:00:00Z")
        self.assertEqual(draft.returncode, 0, draft.stderr)
        result = json.loads(draft.stdout)
        self.assertEqual([(e["target_id"], e["band"]) for e in result["exposures"]], [("A", "i")])
        # After midnight UTC, the allocation still belongs to the December 8 observing night.
        night_dir = telescope / "obs" / "261208"
        csv_path = night_dir / "261208_daily_update.csv"
        png_path = csv_path.with_suffix(".png")
        self.assertEqual(result["daily_update"], {"csv": str(csv_path.resolve()), "png": str(png_path.resolve())})
        with csv_path.open(newline="") as stream:
            saved = list(csv.reader(stream))
        self.assertEqual(len(saved), 2)
        self.assertEqual(saved[1][6:8], ["i", "40"])
        old_image = png_path.read_bytes()
        self.assertTrue(old_image.startswith(b"\x89PNG\r\n\x1a\n"))

        args = ("plan", "--start", "2026-12-09T02:00:00Z", "--end", "2026-12-09T02:00:01Z")
        conflict = cli(profile, *args, "--output", str(png_path))
        self.assertNotEqual(conflict.returncode, 0)
        self.assertEqual(png_path.read_bytes(), old_image)
        # A one-second allocation cannot fit an exposure. Both products should refresh.
        json_path = telescope / "draft.json"
        empty = cli(profile, *args, "--output", str(json_path))
        self.assertEqual(empty.returncode, 0, empty.stderr)
        self.assertEqual(json.loads(json_path.read_text())["exposures"], [])
        with csv_path.open(newline="") as stream:
            self.assertEqual(list(csv.reader(stream)), saved[:1])
        self.assertNotEqual(png_path.read_bytes(), old_image)
        self.assertEqual(set(night_dir.iterdir()), {csv_path, png_path})
        self.assertEqual(set(night_dir.parent.iterdir()), {night_dir})

    def test_requests_survive_invalid_first_submission_edits_and_cancel(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder) / "wf"
            shutil.copytree(ROOT / "examples/wfst", work)
            profile = work / "project.json"
            args = ["--program","temp","--id","T1"]
            def run(*opts):
                p = cli(profile, *opts)
                self.assertEqual(p.returncode, 0, p.stderr)
                return json.loads(p.stdout)
            failed = cli(profile, "temp", "add", *args, "--ra", "34", "--dec", "40")
            self.assertNotEqual(failed.returncode, 0)
            self.assertEqual(run("temp", "list")["requests"], [])
            created = run("temp", "add", *args, "--from-target", "WF", "1850",
                          "--start","2026-12-04T20:00+08:00","--end","2026-12-04T23:00+08:00")
            self.assertEqual((created["revision"], created["field_id"]), (1, "1850"))
            self.assertEqual(created["recipe"]["placement"], "auto")
            # A store created before placement was configurable can be read and edited in place.
            conf = json.loads(profile.read_text())
            path = work / conf.get("request_store", "state/requests.sqlite3")
            with sqlite3.connect(path) as database:
                del created["recipe"]["placement"]
                database.execute("UPDATE revisions SET body=? WHERE target=? AND revision=1",
                                 (json.dumps(created), "T1"))
            self.assertEqual(run("temp", "list")["requests"][0]["recipe"]["placement"], "auto")
            self.assertEqual(run("temp", "edit", *args, "--placement", "auto")["revision"], 1)
            self.assertNotEqual(cli(profile, "temp", "edit", *args, "--placement", "up").returncode, 0)
            self.assertEqual(run("temp","edit",*args,"--bands","r","g")["revision"], 2)
            self.assertEqual(run("temp","edit",*args,"--bands","r","g")["revision"], 2)
            self.assertFalse(run("temp","cancel",*args)["active"])
            self.assertEqual(run("temp","cancel",*args)["revision"], 3)
            self.assertEqual(len(run("temp","list")["requests"]), 1)
            self.assertEqual(run("validate")["targets"], 7)
            self.assertEqual(run("report","--as-of","2026-12-01")["rows"][-1]["accepted_exposures"], 0)

    def test_group_relabel_does_not_change_field_history(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder) / "wf"
            shutil.copytree(ROOT / "examples/wfst", work)
            profile = work / "project.json"
            def report():
                p=cli(profile,"report","--as-of","2026-12-01")
                self.assertEqual(p.returncode,0,p.stderr)
                return json.loads(p.stdout)["rows"]
            before = report()
            with (work / "groups.csv").open() as f:
                groups = list(csv.DictReader(f))
            with (work / "groups.csv").open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=["field_id","group"])
                writer.writeheader()
                for group in groups:
                    writer.writerow(dict(group, group=int(group["group"])+48))
            conf=json.loads(profile.read_text())
            conf["grids"]["wide"]["group_version"]="regrouped"
            profile.write_text(json.dumps(conf))
            after = report()
            self.assertNotEqual(before[0]["group"], after[0]["group"])
            for old,new in zip(before,after):
                for key in ("program","target_id","last_visit","bands","due_by"):
                    self.assertEqual(old[key], new[key])
