"""Publish the CSV and sky map for one local observing night."""

from datetime import date
import fcntl
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from .daily_csv import write_daily_csv
from .plot_daily_plan import render_daily_plan


def daily_paths(root: Path, night: date):
    night_id = night.strftime("%y%m%d")
    directory = root / "obs" / night_id
    stem = f"{night_id}_daily_update"
    return directory / f"{stem}.csv", directory / f"{stem}.png"


def write_daily_pair(paths, draft, profile, targets):
    csv_path, png_path = paths
    directory = csv_path.parent
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".daily-", dir=directory) as scratch:
        work = Path(scratch)
        write_daily_csv(work / csv_path.name, draft, profile, targets)
        render_daily_plan(work / png_path.name, draft, profile)

        # Serialize same-directory writers and preserve the previous pair if
        # replacing the second file fails. Render both before publishing either.
        fd = os.open(directory, os.O_RDONLY)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
            if any(directory.glob("*_update_[0-9]*.csv")):
                raise ValueError(f"{directory} contains period CSVs. Publish the complete period schedule together.")
            for path in paths:
                if path.is_symlink() or (path.exists() and not path.is_file()):
                    raise ValueError(f"Expected a regular file at {path}")
            backup = work / "previous.csv"
            if csv_path.exists():
                os.link(csv_path, backup)
            os.replace(work / csv_path.name, csv_path)
            try:
                os.replace(work / png_path.name, png_path)
            except OSError:
                if backup.exists():
                    os.replace(backup, csv_path)
                else:
                    csv_path.unlink()
                raise
        finally:
            os.close(fd)
