"""Draw the portfolio cover from the focal risk calculation."""
from csv import DictReader
from math import radians, sin
from pathlib import Path

from figure_style import COLORS, SANS, finish, new_figure, style_axes


def main():
    validation = Path(__file__).resolve().parents[1] / "validation"
    with (validation / "focal.csv").open(newline="", encoding="utf-8") as source:
        focal, = DictReader(source)
    n = int(focal["n"])
    low = float(focal["low"])
    aligned = float(focal["aligned"])
    doubling = float(focal["doubling_deg"])
    increment = float(focal["risk_90"]) - aligned
    cap = max(1.2, 2.2 * doubling)
    angles = [i * cap / 240 for i in range(241)]
    risk = [aligned + increment * sin(radians(angle)) ** 2 for angle in angles]

    fig, ax = new_figure(
        f"Worst-case prediction variance doubles at a tilt of about {doubling:.2f}°.",
        f"Fixed-spectrum rotations in one simulated {n} × {n} Gaussian training design",
    )
    # Leave room for the x-axis label above the template's note block.
    plot = ax.get_position()
    bottom = 0.21
    ax.set_position([plot.x0, bottom, plot.width, plot.y1 - bottom])
    blue = COLORS["main"]
    ink = COLORS["ink"]
    guide = COLORS["neutral"]
    style_axes(ax, grid_axis="y")
    ax.plot(angles, risk, color=blue, linewidth=2.1)
    ax.hlines(2 * aligned, 0, doubling, color=guide, linestyle="dashed", linewidth=0.9)
    ax.vlines(doubling, 0, 2 * aligned, color=guide, linestyle="dashed", linewidth=0.9)
    ax.scatter([0, doubling], [aligned, 2 * aligned], c=[ink, blue], s=13, zorder=3)
    ax.annotate(f"Aligned · {aligned:.2f}", xy=(0, aligned), xytext=(6, -7),
                textcoords="offset points", color=ink, va="top", fontsize=10, family=SANS)
    ax.annotate(f"{doubling:.3f}° doubles risk to {2 * aligned:.2f}",
                xy=(doubling, 2 * aligned), xytext=(8, -7), textcoords="offset points",
                color=blue, va="top", fontsize=10, fontweight="bold", family=SANS)
    ax.set(xlim=(-0.02 * cap, 1.01 * cap), ylim=(0, 1.08 * max(risk)),
           xlabel="Maximum principal angle (degrees)", ylabel="Prediction-noise risk")
    finish(
        fig,
        note=f"At each cap, the curve takes the worst rotation with eigenvalue floor {low:.3f}.",
        source="Gaussian design calculation, validation/focal.csv",
        credit="ByronLi0207/angle-budget",
        path=validation / "cover.png",
    )


if __name__ == "__main__":
    main()
