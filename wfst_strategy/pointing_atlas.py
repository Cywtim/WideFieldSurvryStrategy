"""Static detail sheets for the commanded centers of an indexed night."""
from collections import Counter, defaultdict
from pathlib import Path
import math

from .plot_daily_plan import _band_palette, _draw_blocks, _marker_style


def _sheets(points):
    """Split each program footprint into legible groups of at most fourteen labels."""
    if len(points) <= 14:
        yield points
        return
    longitude = [p["x"] for p in points]
    latitude = [p["dec"] for p in points]
    scale = math.cos(math.radians(sum(latitude) / len(latitude)))
    axis = "x" if (max(longitude) - min(longitude)) * scale > max(latitude) - min(latitude) else "dec"
    ordered = sorted(points, key=lambda p: p[axis])
    middle = len(ordered) // 2
    yield from _sheets(ordered[:middle])
    yield from _sheets(ordered[middle:])


def _collect(periods):
    centers = {}
    for period in periods:
        for row in period["rows"]:
            pos = row["ra_deg"] % 360, row["dec_deg"]
            point = centers.setdefault(pos, dict(ra=pos[0], dec=pos[1], bands=Counter(), names=set(), programs=set()))
            point["bands"][row["band"]] += 1
            point["names"].add(row["object_name"])
            point["programs"].add("temp" if period["kind"] == "temp" else row.get("program") or "Unclassified")
    groups = defaultdict(list)
    for point in centers.values():
        groups[tuple(sorted(point["programs"]))].append(point)
    for programs, points in sorted(groups.items()):
        # Place the RA seam in the largest empty interval for this footprint.
        ras = sorted({p["ra"] for p in points})
        gaps = [((ra - ras[i-1]) % 360, ra) for i, ra in enumerate(ras)]
        origin = max(gaps)[1]
        for p in points:
            p["x"] = origin + (p["ra"] - origin) % 360
        for sheet in _sheets(points):
            yield programs, sheet


def _page(points, programs, colors, title, index, pages):
    from matplotlib.figure import Figure
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    from matplotlib.lines import Line2D

    fig = Figure(figsize=(12, 7))
    ax = fig.add_axes([0.23, 0.18, 0.54, 0.64])
    counts = Counter()
    for p in points:
        counts.update(p["bands"])
    label = " / ".join(programs)
    fig.text(.05, .925, label + "  ·  Pointing detail", fontsize=21, fontweight="bold", color="#172b3a")
    fig.text(.05, .87, f"{title}    ·    {len(points)} commanded centers    ·    {sum(counts.values())} exposures",
             fontsize=11, color="#344d60")
    fig.text(.95, .935, f"{index} / {pages}", ha="right", color="#405565", fontsize=10)
    ax.set_facecolor("#f5f8fa")
    ax.grid(color="#d7e0e6", linewidth=.6)
    ax.tick_params(labelsize=9, colors="#445866")
    for spine in ax.spines.values():
        spine.set_edgecolor("#bbc8d1")
    ax.set_xlabel("Right ascension (ICRS, east to the left)")
    ax.set_ylabel("Declination", labelpad=1)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x % 360:.2f}°"))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.2f}°"))
    xs, ys = [p["x"] for p in points], [p["dec"] for p in points]
    dx, dy = max(.1, (max(xs) - min(xs)) * .12), max(.1, (max(ys) - min(ys)) * .12)
    ax.set_xlim(max(xs) + dx, min(xs) - dx)
    ax.set_ylim(min(ys) - dy, max(ys) + dy)
    shape, _ = max((_marker_style(k) for k in programs), key=lambda s: s[1])
    ordered = sorted(points, key=lambda p: -p["x"])
    middle = (len(ordered) + 1) // 2
    for left, side in [(True, ordered[:middle]), (False, ordered[middle:])]:
        for i, point in enumerate(sorted(side, key=lambda p: -p["dec"])):
            pos = (point["x"], point["dec"])
            counts_by_band = point["bands"]
            sequence = [band for band in colors for _ in range(counts_by_band[band])]
            _draw_blocks(ax, [pos], shape, 260, sequence, colors, divider=.8)
            ax.scatter(*pos, marker=shape, s=260, facecolors="none", edgecolors="#283b49", linewidths=.85, zorder=6)
            rail = .165 if left else .835
            height = .18 + .64 * (1 - (i + .5) / len(side))
            ax.annotate("", xy=pos, xytext=(rail, height), textcoords=fig.transFigure,
                        arrowprops=dict(arrowstyle="-", color="#889ca9", linewidth=.7), zorder=2)
            align = "right" if left else "left"
            fig.text(rail, height + .004, " / ".join(sorted(point["names"])), ha=align, va="bottom",
                     fontsize=9, fontweight="bold", color="#203440", wrap=True)
            recipe = "   ".join(f"{b}×{counts_by_band[b]}" for b in colors if counts_by_band[b])
            fig.text(rail, height - .002, recipe, ha=align, va="top", fontsize=10, color="#223b49")
    handles = [Line2D([], [], linestyle="", marker="s", markerfacecolor=colors[b], markeredgecolor="#555",
                      markeredgewidth=.4, markersize=9, label=f"{b} ({counts[b]})") for b in colors if counts[b]]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025), frameon=False,
               ncol=max(1, min(6, len(handles))), title="One block per exposure  ·  page totals by filter")
    return fig


def write_pointing_atlas(path, periods, night, profile, *, status="Trial"):
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure

    pages = list(_collect(periods))
    bands = Counter()
    for _, points in pages:
        for point in points:
            bands.update(point["bands"])
    colors = _band_palette(bands, profile)
    title = f"{profile['project']}   ·   {night}   ·   {status}"
    with PdfPages(path, metadata={"Title": title + " pointing detail"}) as pdf:
        if not pages:
            fig = Figure(figsize=(12, 7))
            fig.text(.5, .5, title + "\nNo exposures scheduled", ha="center")
            pdf.savefig(fig)
            fig.savefig(Path(path).with_suffix(".png"), dpi=150)
        for i, (programs, points) in enumerate(pages, 1):
            fig = _page(points, programs, colors, title, i, len(pages))
            pdf.savefig(fig)
            if i == 1:
                fig.savefig(Path(path).with_suffix(".png"), dpi=150)
