"""Publish a telescope adapter's observed history and archive the supplied night file."""

import csv
from datetime import date, datetime
import fcntl
import filecmp
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zoneinfo import ZoneInfo

from . import config, history, requests


def night_from_filename(profile, filename):
    rule = config.nightly_filename_rule(profile)
    if rule is None:
        return None
    matcher, fmt = rule
    match = matcher.fullmatch(filename)
    if not match or not match["night"]:
        raise ValueError(f"Night filename {filename!r} does not match {matcher.pattern!r}")
    try:
        return datetime.strptime(match["night"], fmt).date()
    except ValueError as exc:
        raise ValueError(f"Invalid observing night in {filename!r}; expected {fmt}") from exc


def _project_path(root, relative):
    if not isinstance(relative, str) or not relative.strip():
        raise ValueError("Expected a project-relative file path")
    name = Path(relative)
    if name.is_absolute() or ".." in name.parts or name == Path("."):
        raise ValueError(f"Expected a project-relative file path: {relative}")
    path = root / name
    if path.resolve() != path or (path.exists() and not path.is_file()):
        raise ValueError(f"Expected a regular file inside the project: {relative}")
    return path


def _scientific_records(path, profile):
    """Compare scientific identities across imports, independent of XLSX/CSV provenance."""
    rows = {}
    zone = ZoneInfo(profile["timezone"])
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            stamp = config.instant(row["observed_at"])
            day = history.observing_night(stamp, zone, profile.get("night_boundary_hour", 12))
            rows[row["exposure_id"]] = (day, stamp, row["program"], row["target_id"],
                                        row["band"], float(row["seconds"]), row["quality"])
    return rows


def _audit_nights(path):
    dates = set()
    for row in config.table(path, ("night",)):
        night = date.fromisoformat(row["night"])
        if night in dates:
            raise ValueError(f"Duplicate night in the import audit: {night}")
        dates.add(night)
    return dates


def _protected_inputs(profile, profile_path, script):
    root = profile["_root"]
    inputs = [profile_path, script, root / profile["targets"], requests.database(profile)]
    for grid in profile.get("grids", {}).values():
        inputs.extend(root / grid[key] for key in ("catalog", "groups") if grid.get(key))
    reference = config.daily_plot_reference(profile)
    if isinstance(reference, Path):
        inputs.append(reference)
    return {p.resolve() for p in inputs}


def _run_adapter(profile, script, incoming, stage):
    # Make the same engine available to the adapter when running from a source checkout.
    env = os.environ.copy()
    engine_root = str(Path(__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [engine_root, env.get("PYTHONPATH")]))
    env["SURVEY_STRATEGY_PROFILE"] = str(profile)
    result = subprocess.run([sys.executable, "-B", str(script), "--nightly-input", str(incoming),
                             "--output-dir", str(stage)], cwd=profile.parent, env=env,
                            capture_output=True, text=True)
    if result.returncode:
        raise ValueError(result.stderr.strip() or f"Nightly adapter exited with code {result.returncode}")
    manifest = json.loads(result.stdout)
    if not isinstance(manifest, dict):
        raise ValueError("Nightly adapter must return a JSON object")
    return manifest


def _rollback(root, journal):
    entries = json.loads((journal / "files.json").read_text())
    for index, relative in reversed(list(enumerate(entries))):
        dest = _project_path(root, relative)
        backup = journal / str(index)
        if backup.exists():
            # Keep the backup until all restores succeed, including after an interruption.
            restoring = journal / "restoring"
            restoring.unlink(missing_ok=True)
            os.link(backup, restoring)
            os.replace(restoring, dest)
        else:
            dest.unlink(missing_ok=True)


def _retire(journal, work):
    os.rename(journal, work / "retired")


def _commit(root, files, journal, work):
    # The active exposure ledger is replaced last, always as one complete file.
    # An interrupted publication can be rolled back on the next update.
    prepared = work / "backups"
    prepared.mkdir()
    entries = []
    for index, (_, dest) in enumerate(files):
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            os.link(dest, prepared / str(index))
        entries.append(str(dest.relative_to(root)))
    (prepared / "files.json").write_text(json.dumps(entries))
    os.rename(prepared, journal)
    try:
        for src, dest in files:
            os.replace(src, dest)
    except BaseException:
        _rollback(root, journal)
        _retire(journal, work)
        raise
    _retire(journal, work)


def update(profile, targets, source, replace=False, *, profile_path=None):
    root = profile["_root"].resolve()
    script_name = profile.get("nightly_log_adapter")
    if not script_name:
        raise ValueError("Set nightly_log_adapter in the telescope profile before importing native logs")
    script = _project_path(root, script_name)
    if script.suffix != ".py" or not script.is_file():
        raise ValueError(f"Missing project Python adapter: {script}")
    source = Path(source).absolute()
    if not source.is_file():
        raise ValueError(f"Missing night file: {source}")
    expected_night = night_from_filename(profile, source.name)
    profile_path = Path(profile_path or root / "project.json").resolve()
    ledger = _project_path(root, profile["exposures"])
    logs = ledger.parent
    logs.mkdir(parents=True, exist_ok=True)
    journal = logs / ".nightly-rollback"
    lock = os.open(root, os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if journal.exists():
            with TemporaryDirectory(dir=logs) as recovery:
                _rollback(root, journal)
                _retire(journal, Path(recovery))
        with TemporaryDirectory(prefix=".nightly-", dir=logs) as scratch:
            work = Path(scratch).resolve()
            (work / "input").mkdir()
            incoming = work / "input" / source.name
            shutil.copyfile(source, incoming)
            stage = work / "snapshot"
            manifest = _run_adapter(profile_path, script, incoming, stage)
            night = date.fromisoformat(manifest["night"])
            if expected_night is not None and night != expected_night:
                raise ValueError(f"Adapter night {night} differs from filename night {expected_night}")
            archive = _project_path(root, manifest["archive_path"])
            if not archive.is_relative_to(root / "raw" / "nightly") or archive.name != source.name:
                raise ValueError("archive_path must preserve the source filename under raw/nightly/")
            if archive.exists():
                if archive.name not in os.listdir(archive.parent):
                    raise ValueError(f"Use the existing archive filename's exact spelling for {archive.name!r}")
                if not filecmp.cmp(archive, incoming, shallow=False) and not replace:
                    raise ValueError(f"A different file is archived for {night}; use --replace to correct that night")
            if manifest.get("previous_archive_path"):
                previous = _project_path(root, manifest["previous_archive_path"])
                if not previous.is_relative_to(root / "raw" / "nightly"):
                    raise ValueError("previous_archive_path must be under raw/nightly/")
                if previous != archive and not replace:
                    raise ValueError(f"{night} already uses {previous.name}; pass --replace to switch its source")

            files = [(incoming, archive)]
            extras = manifest.get("products", {})
            if not isinstance(extras, dict):
                raise ValueError("Adapter products must map staged filenames to project-relative paths")
            for name, relative in extras.items():
                dest = _project_path(root, relative)
                if (not isinstance(name, str) or Path(name).name != name or
                        not dest.is_relative_to(root / "logs") or
                        any(part.startswith(".") for part in dest.relative_to(root).parts)):
                    raise ValueError(f"Invalid nightly product: {name} -> {relative}")
                files.append((stage / name, dest))
            for name in ("nightly_import.csv", "import_summary.json"):
                files.append((stage / name, _project_path(root, str((logs / name).relative_to(root)))))
            candidate = stage / "exposures.csv"
            files.append((candidate, ledger))
            if any(not f.is_file() or f.is_symlink() for f, _ in files):
                raise ValueError("Nightly adapter did not produce all expected files")
            if len({dst for _, dst in files}) != len(files) or len({src for src, _ in files}) != len(files):
                raise ValueError("Nightly product paths must be distinct")
            if _protected_inputs(profile, profile_path, script).intersection(dst for _, dst in files):
                raise ValueError("Nightly product would overwrite a project input")
            if not isinstance(json.loads((stage / "import_summary.json").read_text()), dict):
                raise ValueError("Import summary must be a JSON object")
            audit = logs / "nightly_import.csv"
            nights = _audit_nights(stage / "nightly_import.csv")
            if night not in nights or (audit.exists() and not _audit_nights(audit) <= nights):
                raise ValueError("Rebuild would omit a night from the import audit")
            history.validate_exposures(profile, targets, candidate)
            after = _scientific_records(candidate, profile)
            before = _scientific_records(ledger, profile) if ledger.exists() else {}
            if any(item[0] not in nights and key not in before for key, item in after.items()):
                raise ValueError("New exposures must belong to an observing night in the import audit")
            for key, item in before.items():
                if after.get(key) == item:
                    continue
                if item[0] != night:
                    raise ValueError("Rebuild would remove or change exposures on another night; restore its raw history first")
                if not replace:
                    raise ValueError(f"Rebuild changes existing exposure {key} on {night}; pass --replace to correct it")
            changed = [(src, dst) for src, dst in files
                       if not dst.exists() or not filecmp.cmp(src, dst, shallow=False)]
            if changed:
                _commit(root, changed, journal, work)
            return {**manifest, "project": profile["project"], "night": night.isoformat(),
                    "status": "updated" if changed else "unchanged", "archive_path": str(archive),
                    "exposure_log": str(ledger)}
    finally:
        os.close(lock)
