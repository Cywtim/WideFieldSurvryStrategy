"""Store dated requests and their revisions in one local SQLite database."""
import json
import sqlite3
from contextlib import closing
from datetime import datetime, timezone

from .config import check_recipe, check_window, coords, numeric


def database(profile):
    return profile["_root"] / profile.get("request_store", "state/requests.sqlite3")


def _stored_request(body, profile):
    target = json.loads(body)
    default = profile["programs"].get(target["program"], {}).get("placement", "auto")
    target.setdefault("recipe", {}).setdefault("placement", default)
    return target


def saved(profile):
    path = database(profile)
    if not path.exists():
        return []
    with closing(sqlite3.connect(path)) as conn:
        if not conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='revisions'").fetchone():
            return []
        rows = conn.execute("""SELECT body FROM revisions r WHERE project=? AND revision=(
            SELECT MAX(revision) FROM revisions WHERE project=r.project AND program=r.program
            AND target=r.target) ORDER BY program,target""", (profile["project"],))
        return [_stored_request(row[0], profile) for row in rows]


def change(profile, catalog, args):
    name = args.program
    if name not in profile["programs"] or profile["programs"][name]["kind"].lower() != "temp":
        raise ValueError("Select a configured temporary-request program")
    key = (profile["project"], name, args.id)
    if not args.id.strip() or any((t["program"], t["target_id"]) == key[1:] for t in catalog):
        raise ValueError("Choose a nonempty request ID distinct from catalog targets")
    path = database(profile)
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path, timeout=10)) as conn, conn:
        conn.execute("""CREATE TABLE IF NOT EXISTS revisions (
            project TEXT, program TEXT, target TEXT, revision INTEGER,
            changed_utc TEXT, body TEXT NOT NULL,
            PRIMARY KEY(project,program,target,revision))""")
        conn.execute("BEGIN IMMEDIATE")
        prior = conn.execute("""SELECT body FROM revisions WHERE project=? AND program=?
            AND target=? ORDER BY revision DESC LIMIT 1""", key).fetchone()
        old = _stored_request(prior[0], profile) if prior else None
        if args.action == "add":
            if args.from_target:
                if args.ra is not None or args.dec is not None:
                    raise ValueError("Choose a catalog target or sky coordinates")
                source = next((t for t in catalog if [t["program"], t["target_id"]] == args.from_target), None)
                if source is None:
                    raise ValueError("Unknown source target")
                target = {k: source[k] for k in ("ra_deg","dec_deg","field_id","grid","grid_version","group") if source.get(k) is not None}
            else:
                if args.ra is None or args.dec is None:
                    raise ValueError("Supply --ra and --dec or --from-target PROGRAM TARGET")
                ra, dec = coords(args.ra, args.dec)
                target = {"ra_deg": ra, "dec_deg": dec}
            target.update(program=name, target_id=args.id, active=True)
        elif old is None:
            raise ValueError(f"Unknown request {name}/{args.id}")
        else:
            target = dict(old)
        if args.action == "cancel":
            target["active"] = False
        else:
            if not target["active"]:
                raise ValueError("This request was cancelled")
            for opt, field in (("start","window_start"),("end","window_end")):
                if getattr(args, opt) is not None:
                    target[field] = getattr(args, opt)
            if not target.get("window_start") or not target.get("window_end"):
                raise ValueError("Dated requests need --start and --end with offsets")
            check_window(target)
            spec = dict(target.get("recipe", {}))
            spec.setdefault("placement", profile["programs"][name].get("placement", "auto"))
            if getattr(args, "placement", None) is not None:
                spec["placement"] = args.placement
            if spec["placement"] != "auto":
                raise ValueError("Temporary request placement must be 'auto'")
            for opt, field in (("bands","bands"),("seconds","exposure_seconds"),("count","exposures_per_band")):
                value = getattr(args, opt)
                if value is not None:
                    spec[field] = value
            for field, lower, upper in (("min_altitude_deg", -90, 90), ("max_altitude_deg", -90, 90),
                                      ("max_gap_seconds", 0, 86400)):
                value = getattr(args, field, None)
                if value is not None:
                    spec[field] = numeric(value, field, lower, upper)
            if spec.get("min_altitude_deg", -90) > spec.get("max_altitude_deg", 90):
                raise ValueError("Minimum altitude exceeds maximum altitude")
            for field in ("ordered", "allow_split"):
                value = getattr(args, field, None)
                if value is not None:
                    spec[field] = value
            if getattr(args, "clear_max_gap", False):
                spec.pop("max_gap_seconds", None)
            check_recipe(dict(profile["programs"][name], **spec))
            target["recipe"] = spec
        revision = old["revision"] if old else 0
        target["revision"] = revision
        if old == target:
            return old
        if args.action == "add" and old:
            raise ValueError("Request ID already exists; use temp edit")
        target["revision"] += 1
        now = datetime.now(timezone.utc).isoformat()
        conn.execute("INSERT INTO revisions VALUES (?,?,?,?,?,?)",
                     (*key, target["revision"], now, json.dumps(target, ensure_ascii=False)))
        return target
