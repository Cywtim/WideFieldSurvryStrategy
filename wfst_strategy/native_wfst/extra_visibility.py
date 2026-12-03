"""Preflight a band visit using the commanded ICRS coordinates and actual shutter times."""

import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, SkyCoord
from astropy.time import TimeDelta


class ExtraVisibility:
    def __init__(self, limits, location, target_limits=None):
        self.low, self.high = map(float, limits)
        if not -90 <= self.low < self.high <= 90:
            raise ValueError("EX altitude limits must be increasing degrees within [-90, 90]")
        self.target_limits = target_limits or {}
        self.location = location
        self.omissions = []

    def emit(
        self,
        writer,
        sequence,
        now,
        stop,
        band,
        block,
        names,
        durations,
        required,
        groups,
        overhead,
        period,
    ):
        coords = list(zip(*block.get("extra_radec", [])))
        for tile in block.get("extra_target", []):
            coords.append(writer.geometry.id_to_radec(int(tile)))
        if not coords:
            return sequence, now
        if isinstance(names, str):
            names = [names] * len(coords)
        if np.isscalar(durations):
            durations = [durations] * len(coords)
        if required is None:
            required = [False] * len(coords)
        if groups is None:
            groups = [None] * len(coords)

        batches = {}
        for index, (position, name, duration, must, group) in enumerate(
            zip(coords, names, durations, required, groups)
        ):
            # Ungrouped targets get independent visits even when they share a name.
            key = ("single", index) if group is None else ("group", group)
            batches.setdefault(key, []).append((position, str(name), float(duration), bool(must)))
        for (kind, key), batch in batches.items():
            omitted = self._violation(batch, now, stop, overhead)
            if omitted:
                group = key.item() if isinstance(key, np.generic) else key
                self.omissions.append(
                    dict(
                        period=period,
                        band=str(band),
                        group=group if kind == "group" else None,
                        targets=[entry[1] for entry in batch],
                        limits_deg=list(self.limits(omitted["violating_target"])),
                        mandatory=any(entry[3] for entry in batch),
                        **omitted
                    )
                )
                continue
            for (ra, dec), name, seconds, _ in batch:
                sequence, now = writer.adding_extra_pointing_radec(
                    sequence,
                    now,
                    band,
                    ra,
                    dec,
                    obstime=seconds,
                    extra_job=name,
                    extra_overhead=overhead,
                )
        return sequence, now

    def limits(self, name):
        return self.target_limits.get(name, (self.low, self.high))

    def _violation(self, batch, opening, stop, overhead):
        ra, dec, times, labels = [], [], [], []
        elapsed = 0.0
        for (x, y), name, seconds, _ in batch:
            offsets = np.linspace(0, seconds, max(2, int(np.ceil(seconds / 10)) + 1))
            ra.extend([x] * len(offsets))
            dec.extend([y] * len(offsets))
            labels.extend([name] * len(offsets))
            times.extend(elapsed + offsets)
            elapsed += seconds + overhead
        samples = opening + TimeDelta(times, format="sec")
        if samples[-1] > stop:
            return dict(reason="window", violating_target=labels[-1], utc=samples[-1].iso, stop_utc=stop.iso)
        altitude = (
            SkyCoord(ra, dec, frame="icrs", unit="rad")
            .transform_to(AltAz(obstime=samples, location=self.location, pressure=0 * u.hPa))
            .alt.deg
        )
        # Report the member most distant from the permitted range.
        low, high = np.transpose([self.limits(name) for name in labels])
        distance = np.maximum(low - altitude, altitude - high)
        index = int(np.argmax(distance))
        if distance[index] > 0:
            return dict(
                reason="altitude",
                violating_target=labels[index],
                altitude_deg=float(altitude[index]),
                utc=samples[index].iso,
            )
        return None
