"""Plot target centers colored by observed nights in a frequency report."""

import argparse
import json
import math
from pathlib import Path
from typing import Optional


def render(report: dict, output: Path, band: Optional[str] = None) -> Path:
    """Write a per-program sky map using the frequency table as its data source."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    output = Path(output)
    if output.suffix.lower() not in {".png", ".pdf", ".svg"}:
        raise ValueError("choose a .png, .pdf or .svg output")
    if not report["rows"]:
        raise ValueError("the report has no target centers to plot")
    panels = {}
    for row in report["rows"]:
        if band is not None and band not in row["bands"]:
            continue
        metric = row if band is None else row["bands"][band]
        nights = metric["observed_nights"]
        exact = metric.get("counts_complete", row["counts_complete"])
        ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
        if not math.isfinite(ra) or not -90 <= dec <= 90:
            raise ValueError(f"invalid coordinates for {row['program']}/{row['target_id']}")
        panels.setdefault(row["program"], []).append((ra % 360 / 15, dec, nights, exact))
    if not panels:
        raise ValueError(f"no targets use band {band!r}")

    points = [p for fields in panels.values() for p in fields]
    max_nights = max(p[2] for p in points)
    scale = Normalize(vmin=0, vmax=max(1, max_nights))
    figure = Figure(figsize=(8.4, 0.9 + 3.0 * len(panels)), constrained_layout=True)
    FigureCanvasAgg(figure)
    axes = figure.subplots(len(panels), 1, sharex=True, squeeze=False)[:, 0]
    band_label = f"{band} band" if band is not None else "across all bands"
    figure.suptitle(
        f"{report['project']} · Observed nights {band_label}\n"
        f"{report['since']} to {report['as_of']}", fontsize=13
    )
    for ax, (program, fields) in zip(axes, sorted(panels.items())):
        detections = [p for p in fields if p[2] > 0]
        zeros = [p for p in fields if p[2] == 0 and p[3]]
        uncertain = [p for p in fields if not p[3]]
        if detections:
            x, y, counts, _ = zip(*detections)
            ax.scatter(x, y, s=38, c=counts, cmap="viridis", norm=scale,
                       edgecolors="#30383e", linewidths=0.45)
        if zeros:
            x, y, _, _ = zip(*zeros)
            ax.scatter(x, y, s=38, facecolors="none", edgecolors="#4f5d64", linewidths=1)
        if uncertain:
            x, y, _, _ = zip(*uncertain)
            ax.scatter(x, y, s=75, marker="x", color="#a33a20", linewidths=1)
        ax.set_title(program, loc="left", fontsize=11)
        ax.set_xlim(24, 0)
        ax.set_ylim(-94, 94)
        ax.set_yticks(range(-90, 91, 45))
        ax.set_xticks(range(0, 25, 3))
        ax.set_ylabel("Dec (deg)")
        ax.grid(alpha=0.22)
        ax.set_axisbelow(True)
    axes[-1].set_xlabel("Right ascension (hours)")
    if max_nights:
        colorbar = figure.colorbar(ScalarMappable(norm=scale, cmap="viridis"),
                                   ax=list(axes), shrink=0.80, pad=0.025)
        colorbar.set_label("Observed nights")
        colorbar.locator = MaxNLocator(nbins=5, integer=True)
        colorbar.update_ticks()
    handles = []
    if any(not p[2] and p[3] for p in points):
        handles.append(Line2D([], [], ls="none", marker="o", markerfacecolor="none",
                              color="#4f5d64", label="Confirmed zero"))
    if any(not p[3] for p in points):
        handles.append(Line2D([], [], ls="none", marker="x", color="#a33a20",
                              label="Incomplete count (lower bound)"))
    if handles:
        axes[-1].legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.26),
                        ncol=len(handles), frameon=False, fontsize=9)
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=160)
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="frequency report JSON")
    parser.add_argument("--output", required=True, type=Path, help="PNG, PDF or SVG")
    parser.add_argument("--band", help="select a filter from the report")
    args = parser.parse_args(argv)
    try:
        data = json.loads(args.input.read_text(encoding="utf-8"))
        print(render(data, args.output, args.band))
    except (ValueError, OSError, KeyError, ImportError) as exc:
        parser.exit(2, f"sky map: {exc}\n")


if __name__ == "__main__":
    main()
