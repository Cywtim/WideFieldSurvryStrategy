"""Quality-aware revisit windows for individual WF pointings and filters."""

from collections import Counter
from datetime import timedelta
from pathlib import Path

from ..history import _load


class PointingCadence:
    def __init__(self, limits, night, accepted, rejected, fields, observed_yesterday=(), *, balance=None):
        self.minimum, self.maximum = limits
        self.night = night
        self.accepted = accepted
        self.rejected = rejected
        self.fields = fields
        self.yesterday = night - timedelta(days=1)
        self.observed_yesterday = set(observed_yesterday)
        self.coverage_bands = tuple(balance["bands"]) if balance else ()
        self.window_start = (night - timedelta(days=balance["window_nights"] - 1)) if balance else None
        self.committed = set()

    def status(self, field, band):
        """Return the scheduling reason and priority; zero means too early."""
        key = (int(field), band)
        last = self.accepted.get(key)
        age = (self.night - last).days if last else None
        if age is not None and age < self.minimum:
            return "cooldown", 0
        if age is not None and age <= self.maximum:
            return "due", 5 if age == self.maximum else 4
        failed = self.rejected.get(key)
        if failed is not None and (last is None or failed > last):
            return "retry", 3
        if age is None:
            return "first_visit", 1
        return "overdue", 2

    def window_weight(self, fields, band):
        """Count live revisit opportunities, weighting the last night twice."""
        total = 0
        for field in fields:
            reason, rank = self.status(field, band)
            if reason == "due":
                total += 2 if rank == 5 else 1
        return total

    def spatial_repeat(self, field, band):
        """A prior-night attempt in any filter yields to new sky, except a same-filter retry."""
        return (field in self.observed_yesterday
                and self.rejected.get((field, band)) != self.yesterday)

    def completes_coverage(self, field, band, provisional=()):
        """Would this visit supply the last missing filter in tonight's rolling window?"""
        if band not in self.coverage_bands:
            return False
        field = int(field)
        missing = set()
        for other_band in self.coverage_bands:
            key = (field, other_band)
            latest = self.accepted.get(key)
            covered = (latest is not None and latest >= self.window_start
                       or key in self.committed or key in provisional)
            if not covered:
                missing.add(other_band)
        return missing == {band}

    def visit_priority(self, field, band, provisional=()):
        rank = self.status(field, band)[1]
        if not rank or (int(field), band) in self.committed or (int(field), band) in provisional:
            return (0, False, False)
        return rank, self.completes_coverage(field, band, provisional), not self.spatial_repeat(field, band)

    def group_priority(self, fields, bands):
        """Compare feasible groups by revisit urgency and then by fields they can finish."""
        if not self.coverage_bands:
            return ()
        priorities = [self.visit_priority(field, band) for field in fields for band in bands]
        due = sum(max(0, rank - 3) for rank, _, _ in priorities)
        completions = Counter(rank for rank, completes, _ in priorities if completes)
        return (max((p[0] for p in priorities), default=0), due,
                *(completions[r] for r in range(5, 0, -1)))

    def ranked_visits(self, visits, band, provisional=()):
        eligible = [(self.visit_priority(field, band, provisional), i, field) for i, field in visits]
        eligible.sort(key=lambda row: row[0], reverse=True)
        return [(i, field) for priority, i, field in eligible if priority[0]]

    def pass_runs(self, groups, members, band, provisional=()):
        """Split a pass when equally urgent fields differ in completion or spatial priority."""
        tiers = {}
        priorities_per_rank = {}
        for group in groups:
            for field in members[group]:
                key = self.visit_priority(field, band, provisional)
                if key[0]:
                    tiers.setdefault(key, {}).setdefault(group, set()).add(field)
                    priorities_per_rank.setdefault(key[0], set()).add(key[1:])

        if all(len(choices) == 1 for choices in priorities_per_rank.values()):
            return [(group, None) for group in groups]

        runs = []
        for key in sorted(tiers, reverse=True):
            for group, fields in tiers[key].items():
                if runs and runs[-1][0] == group:
                    runs[-1][1].update(fields)
                else:
                    runs.append((group, fields))
        return runs

    def report(self, bands):
        counts = {b: dict(Counter(self.status(f, b)[0] for f in self.fields)) for b in bands}
        report = {"unit": "WF field_id and band", "cadence_nights": [self.minimum, self.maximum],
                "history_through": (self.night - timedelta(days=1)).isoformat(),
                "history_source": "normalized exposure ledger", "grid_pairs_by_status": counts,
                "spatial_priority": {"observing_night": self.yesterday.isoformat(),
                                     "matched_fields_attempted_any_band": len(self.observed_yesterday),
                                     "same_band_rejections_eligible_for_retry": True}}
        if self.coverage_bands:
            report["completion_priority"] = {
                "bands": list(self.coverage_bands), "window_start": self.window_start.isoformat(),
                "window_end": self.night.isoformat(), "tie_break_order": ["cadence", "band_completion", "spatial"],
                "fields_one_visit_from_completion": {
                    b: sum(self.completes_coverage(f, b) for f in self.fields) for b in self.coverage_bands
                },
            }
        return report


def load_cadence(profile, targets, night, *, balance=None, history_events=None):
    """Use accepted exposures before this observing night on the active grid."""
    policy = profile["programs"]["WF"]
    limits = policy.get("cadence_nights")
    if not limits:
        return None
    fields = {str(t["target_id"]): int(t["field_id"]) for t in targets
              if t["program"] == "WF" and t.get("grid") == policy["grid"]}
    events = history_events
    if events is None:
        events, _ = _load(profile, targets, Path(profile["_root"]) / profile["exposures"],
                          night - timedelta(days=1))
    yesterday = night - timedelta(days=1)
    observed_yesterday = set()
    accepted, rejected = {}, {}
    for (program, target), visits in events.items():
        if program != "WF" or target not in fields:
            continue
        for stamp, band, _, quality, _ in visits:
            if stamp == yesterday:
                observed_yesterday.add(fields[target])
            if quality == "pending":
                continue
            history = accepted if quality == "accepted" else rejected
            key = (fields[target], band)
            history[key] = max(stamp, history.get(key, stamp))
    return PointingCadence(limits, night, accepted, rejected, set(fields.values()), observed_yesterday, balance=balance)
