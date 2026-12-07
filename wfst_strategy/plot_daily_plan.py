"""Render a single-night draft in equatorial coordinates, east to the left."""

from collections import Counter, defaultdict
from datetime import datetime, timezone
import math
from pathlib import Path
from zoneinfo import ZoneInfo

from .config import daily_plot_reference


# Label, outline marker and area (pt²) for commanded centers on the WFST reference map.
_PROGRAM_STYLES = {
    "WF": ("WF", "s", 32),
    "DH": ("DH", "^", 70),
    "EX.NEP": ("NEP", "o", 58),
    "EX.M31": ("M31", "D", 54),
    "temp": ("temp", "*", 145),
}


# Match the WFST observed-pointing map so measured and planned filters read alike.
_FILL_ALPHA = 0.75
_BAND_COLORS = {"u": "dodgerblue", "g": "limegreen", "r": "darkorange", "i": "red", "z": "purple"}
_OTHER_COLORS = ("#0072b2", "#aa4499", "#009e73", "#664733", "#332288", "#e69f00")


def _map_lon(ra_deg):
    """Display longitude in degrees, centered on 18 hours of right ascension."""
    return (270 - ra_deg + 180) % 360 - 180


def _project_mask(mask):
    """Sample an equatorial raster at Mollweide image pixel centers."""
    import numpy as np

    rows, cols = mask.shape
    x = 2 * (np.arange(cols) + 0.5) / cols - 1
    y = 2 * (np.arange(rows) + 0.5) / rows - 1
    theta = np.arcsin(y)
    dec = np.rad2deg(np.arcsin((2 * theta + np.sin(2 * theta)) / np.pi))
    lon = 180 * x[None, :] / np.cos(theta[:, None])
    ra = (270 - lon) % 360
    row = ((dec + 90) * rows / 180).astype(int)
    col = (ra * cols / 360).astype(int) % cols
    return mask[row[:, None], col] & (np.abs(lon) <= 180)


def _field_boxes(ra, dec, width, height):
    """Bounds of the legacy corner-anchored rectangle, split at the map seam."""
    right = _map_lon(ra)
    left = right - width
    top = min(dec + height, 90)
    if top <= dec:
        return []
    if right == -180:
        return [(180 - width, dec, 180, top)]
    if left >= -180:
        return [(left, dec, right, top)]
    return [(-180, dec, right, top), (left + 360, dec, 180, top)]


def _field_width(ra, dec, grid_ra, grid_dec, widths):
    """Use the width at the nearest reference row under WFST's L1 coordinate metric."""
    import numpy as np

    index = np.argmin(np.abs(grid_ra - ra) + np.abs(grid_dec - dec))
    return widths[index]


def _draw_reference_fields(ax, exposures, reference):
    import astropy.units as u
    from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord
    import numpy as np
    from matplotlib.collections import PatchCollection
    from matplotlib.colors import ListedColormap
    from matplotlib.image import BboxImage
    from matplotlib.patches import Rectangle

    with reference.open("rb") as stream, np.load(stream, allow_pickle=False) as data:
        mask = data["mask"]
        grid_ra, grid_dec, widths = (data[k] for k in ("grid_ra_deg", "grid_dec_deg", "width_deg"))
        height = float(data["height_deg"].item())
    if (mask.ndim != 2 or not mask.size or mask.dtype.kind not in "bu"
            or mask.shape[1] != 2 * mask.shape[0] or np.any(mask > 1)):
        raise ValueError(f"Invalid equatorial extinction mask in {reference}")
    if (grid_ra.ndim != 1 or not grid_ra.size or grid_dec.shape != grid_ra.shape
            or widths.shape != grid_ra.shape or not np.isfinite([grid_ra, grid_dec, widths]).all()
            or np.any(widths <= 0) or np.any(widths > 360) or not 0 < height <= 180):
        raise ValueError(f"Invalid field dimensions in {reference}")

    image = BboxImage(ax.bbox, origin="lower", interpolation="nearest",
                      cmap=ListedColormap(["white", (220 / 256,) * 3]), zorder=0)
    image.set_data(_project_mask(mask))
    image.set_clim(0, 1)
    image.set_clip_path(ax.patch)
    ax.add_artist(image)

    # Repeated exposures stack independently, as in the WFST daily-update maps.
    patches = []
    widths_by_position = {}
    for row in exposures:
        ra, dec = row["commanded_ra_deg"] % 360, row["commanded_dec_deg"]
        if (ra, dec) not in widths_by_position:
            widths_by_position[ra, dec] = _field_width(ra, dec, grid_ra, grid_dec, widths)
        for left, bottom, right, top in _field_boxes(ra, dec, widths_by_position[ra, dec], height):
            patches.append(Rectangle((math.radians(left), math.radians(bottom)),
                                     math.radians(right-left), math.radians(top-bottom)))
    ax.add_collection(PatchCollection(patches, edgecolor="red", facecolor="white",
                                      alpha=0.2, linewidth=1, zorder=3))

    # Show the accumulated outline opacity for one through five coincident exposures.
    ax.text(-2.1, -0.25, "Dither Counts", color="red", fontsize=9)
    for count in range(1, 6):
        x = -2.2 + 0.2 * (count - 1)
        ax.add_patch(Rectangle((x, -0.5), 0.2, 0.2, facecolor="white", edgecolor="red",
                               alpha=1 - 0.8 ** count, linewidth=1, zorder=4))
        ax.text(x + 0.1, -0.62, str(count), color="red", fontsize=8, ha="center")

    longitude = np.linspace(0, 360, 100) * u.deg
    ecliptic = SkyCoord(lon=longitude, lat=np.zeros(100) * u.deg,
                        frame=GeocentricTrueEcliptic(equinox="J2000")).icrs
    ax.scatter(np.deg2rad(_map_lon(ecliptic.ra.deg)), ecliptic.dec.rad,
               s=5, color="yellow", alpha=0.2, zorder=4)


def _draw_program_markers(ax, exposures):
    """Overlay one marker per program and commanded position; legend counts exposures."""
    import numpy as np

    positions = defaultdict(set)
    counts = Counter()
    for row in exposures:
        program = row.get("program")
        if program in _PROGRAM_STYLES:
            positions[program].add((row["commanded_ra_deg"] % 360, row["commanded_dec_deg"]))
            counts[program] += 1

    handles = []
    for program, (label, marker, size) in _PROGRAM_STYLES.items():
        if counts[program]:
            ra, dec = np.asarray(sorted(positions[program])).T
            handles.append(ax.scatter(np.deg2rad(_map_lon(ra)), np.deg2rad(dec),
                                      marker=marker, s=size, facecolors="none",
                                      edgecolors="#273442", linewidths=0.7, zorder=6,
                                      label=f"{label} ({counts[program]})"))
    return handles


def _band_palette(counts, profile):
    from matplotlib.colors import to_rgba

    project_bands = {band for rule in profile.get("programs", {}).values() for band in rule.get("bands", ())}
    colors = dict(_BAND_COLORS)
    for i, band in enumerate(sorted((project_bands | counts.keys()) - colors.keys())):
        colors[band] = _OTHER_COLORS[i % len(_OTHER_COLORS)]
    return {band: to_rgba(color, alpha=_FILL_ALPHA) for band, color in colors.items()}


def _draw_blocks(ax, positions, shape, size, bands, colors, *, divider):
    """Fill the program marker in equal-width strips, one per exposure."""
    from matplotlib.collections import PathCollection
    from matplotlib.markers import MarkerStyle
    from matplotlib.transforms import Bbox, IdentityTransform

    marker = MarkerStyle(shape)
    outline = marker.get_path().transformed(marker.get_transform())
    bounds = outline.get_extents()
    for i, band in enumerate(bands):
        path = outline
        if len(bands) > 1:
            left = bounds.xmin + i * bounds.width / len(bands)
            right = bounds.xmin + (i + 1) * bounds.width / len(bands)
            path = outline.clip_to_bbox(Bbox.from_extents(left, bounds.ymin, right, bounds.ymax))
        layer = PathCollection([path], sizes=[size], offsets=positions, offset_transform=ax.transData,
                               facecolors=colors[band], edgecolors="white" if len(bands) > 1 else "none",
                               linewidths=divider, zorder=5)
        layer.set_transform(IdentityTransform())
        ax.add_collection(layer, autolim=False)


def _marker_style(program):
    _, shape, area = _PROGRAM_STYLES.get(program, ("", "o", 32))
    return shape, area


def _draw_centers(ax, fields, counts, colors, *, reference, point_styles):
    """Fill markers by filter while retaining the multiplicity of repeated exposures."""
    import numpy as np
    from matplotlib.lines import Line2D

    grouped = defaultdict(list)
    for position, bands in fields.items():
        ordered = tuple(b for b in colors for _ in range(bands[b]))
        shape, area = point_styles.get(position, ("o", 23))
        grouped[shape, area, ordered].append(position)
    for (shape, area, bands), points in grouped.items():
        ra_deg, dec_deg = np.asarray(points).T
        positions = np.column_stack((np.deg2rad(_map_lon(ra_deg)), np.deg2rad(dec_deg)))
        _draw_blocks(ax, positions, shape, area, bands, colors, divider=0.28)
    handles = [Line2D([], [], color=colors[b], marker="o", linestyle="none",
                      label=f"{b} ({counts[b]})") for b in colors if b in counts]
    if not reference:
        lon = np.linspace(-np.pi, np.pi, 721)
        ra = np.deg2rad(270) - lon
        dec = np.arctan(math.tan(math.radians(23.4393)) * np.sin(ra))
        ecliptic, = ax.plot(lon, dec, color="#59636b", linewidth=1, linestyle="--",
                            label="J2000 ecliptic", zorder=2)
        handles.append(ecliptic)
    return handles


def render_daily_plan(path, draft, profile):
    """Write one PNG of every exposure in the draft, using its commanded position."""
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    exposures = draft["exposures"]
    counts = Counter(row["band"] for row in exposures)
    fields = defaultdict(Counter)
    point_styles = {}
    reference = daily_plot_reference(profile)
    for row in exposures:
        pos = (row["commanded_ra_deg"] % 360, row["commanded_dec_deg"])
        fields[pos][row["band"]] += 1
        if reference:
            style = _marker_style(row.get("program"))
            if pos not in point_styles or style[1] > point_styles[pos][1]:
                point_styles[pos] = style
    colors = _band_palette(counts, profile)

    program_count = len({r["program"] for r in exposures if r.get("program") in _PROGRAM_STYLES})
    program_rows = math.ceil(program_count / 5) if reference else 0
    band_rows = math.ceil((len(counts) + (0 if reference else 1)) / 5)
    band_height = 0.27 * band_rows + (0.20 if band_rows else 0)
    program_height = 0.27 * program_rows + (0.20 if program_rows else 0)
    footer = 0.78 + band_height + program_height + (0.20 if reference else 0)
    height = 4.85 + footer
    fig = Figure(figsize=(9.0, height), facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111, projection="mollweide")
    fig.subplots_adjust(left=0.09, right=0.95, top=1 - 0.99 / height, bottom=footer / height)
    if reference:
        _draw_reference_fields(ax, exposures, reference)
    filters = _draw_centers(ax, fields, counts, colors, reference=bool(reference), point_styles=point_styles)
    symbols = _draw_program_markers(ax, exposures) if reference else []
    y = 0.04
    if reference:
        fig.text(0.5, y / height, "Gray: extinction mask     ·     Yellow dots: ecliptic     ·     Red outlines: planned fields",
                 ha="center", va="bottom", fontsize=8, color="#45515a")
        y += 0.20
    for handles, title, space in ((filters, "One colored block per exposure  ·  totals by filter", band_height),
                                  (symbols, "Program symbol (exposures)", program_height)):
        if handles:
            fig.legend(handles=handles, title=title, loc="lower center", ncol=min(5, len(handles)),
                       frameon=False, fontsize=9, title_fontsize=9, borderaxespad=0,
                       bbox_to_anchor=(0.5, y / height))
            y += space

    lon_ticks = np.arange(-150, 151, 30)
    ax.set_xticks(np.deg2rad(lon_ticks))
    ax.set_xticklabels([f"{int((270 - lon) % 360 / 15)}h" for lon in lon_ticks])
    ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
    ax.set_xlabel("Right ascension (ICRS, east to the left)", fontsize=9)
    ax.set_ylabel("Declination", fontsize=9, labelpad=12)
    ax.tick_params(labelsize=8, colors="#354451")
    ax.grid(True, color="#aeb4b8", linewidth=0.6)
    ax.set_axisbelow(True)

    fig.suptitle(f"Daily update  ·  {draft['project']}  ·  {draft['night']}  ·  {draft['status'].capitalize()}",
                 fontsize=15, y=1 - 0.10 / height)
    start, end = [datetime.fromisoformat(draft[key].replace("Z", "+00:00"))
                  for key in ("start_utc", "end_utc")]
    for offset, (name, zone) in enumerate((("UTC", timezone.utc),
                                          (f"Local ({profile['timezone']})", ZoneInfo(profile["timezone"])))):
        form = "%Y-%m-%d %H:%M:%S" if name == "UTC" else "%Y-%m-%d %H:%M:%S %z"
        interval = f"{start.astimezone(zone):{form}} to {end.astimezone(zone):{form}}"
        fig.text(0.5, 1 - (0.45 + offset * 0.20) / height, f"{name}   {interval}",
                 ha="center", va="center", fontsize=9)

    if not exposures:
        ax.text(0.5, 0.57, "No exposures scheduled", transform=ax.transAxes,
                ha="center", va="center", fontsize=12,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 4})
    fig.text(0.5, (footer - 0.41) / height,
             f"{len(exposures)} scheduled exposures    ·    {len(fields)} distinct commanded centers",
             ha="center", fontsize=9)
    fig.savefig(path, format="png", dpi=150)


def main(argv=None):
    """Redraw a saved allocation without running the planner or publishing an observing list."""
    import argparse
    from datetime import date
    import json
    from tempfile import TemporaryDirectory

    from . import config

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", type=Path, required=True, help="Project profile used to create the draft")
    parser.add_argument("--input", type=Path, required=True, help="Saved nightly plan JSON")
    parser.add_argument("--output", type=Path, required=True, help="Destination PNG")
    args = parser.parse_args(argv)
    try:
        if args.output.suffix.lower() != ".png":
            raise ValueError("Choose a .png output")
        if args.output.resolve() in {args.input.resolve(), args.profile.resolve()}:
            raise ValueError("Choose an output distinct from the draft and profile")
        profile, _ = config.load(args.profile)
        draft = json.loads(args.input.read_text(encoding="utf-8"))
        if not isinstance(draft, dict) or not isinstance(draft.get("exposures"), list) or draft.get("status") != "draft":
            raise ValueError("Expected a nightly draft with status 'draft' and an exposures list")
        if (draft.get("project"), draft.get("revision")) != (profile["project"], profile["revision"]):
            raise ValueError("The project or revision differs from the draft")
        for key in ("facility", "instrument_id"):
            if key in draft and draft[key] != profile[key]:
                raise ValueError(f"The {key} differs from the draft")
        date.fromisoformat(draft["night"])
        start, end = (config.instant(draft[key]) for key in ("start_utc", "end_utc"))
        if end <= start:
            raise ValueError("Invalid draft allocation interval")
        for row in draft["exposures"]:
            if not isinstance(row, dict) or not isinstance(row.get("band"), str) or not row["band"].strip():
                raise ValueError("Each exposure needs a band")
            row["commanded_ra_deg"], row["commanded_dec_deg"] = config.coords(
                row["commanded_ra_deg"], row["commanded_dec_deg"]
            )

        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=args.output.parent) as scratch:
            candidate = Path(scratch) / "preview.png"
            render_daily_plan(candidate, draft, profile)
            candidate.replace(args.output)
        print(args.output)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, ImportError) as exc:
        parser.exit(2, f"daily plan plot: {exc}\n")


if __name__ == "__main__":
    main()
