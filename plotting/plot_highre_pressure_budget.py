"""Reproduce the high-Re pressure profile and drag-change figure.

From the report root, run python plotting/plot_highre_pressure_budget.py.
The included CSVs are terminal face-centre pressures and same-iterate
integral load coefficients at the accepted L0, L1 and L2 endpoints.
Gregory and O'Reilly's 24 taps come from the 10-degree upper-surface
zone of the NASA Turbulence Modeling Resource digitization at Re=2.88e6.
See https://tmbwg.github.io/turbmodels/NACA0012_validation/CP_Gregory_expdata.dat

To re-extract the raw inputs, pass --study PATH to the folder containing
force-summary.csv and reports/ on low-re at commit ddefe395da3a04f6a486e247895e64df93bfd415.
"""

import argparse
import csv
import hashlib
import io
import re
from pathlib import Path
from zipfile import ZipFile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "cache"
STATIONS = DATA / "highre_pressure_surface.csv"
LOADS = DATA / "highre_pressure_terminal.csv"
GREGORY = ROOT.parent / "data/reference" / "highre_pressure_gregory.csv"
BLUE = "#246288"
TEAL = "#22796d"
INK = "#273b47"
AMBER = "#ab6235"
GRID = "#dbe0e3"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def extract(study):
    manifest = rows(study / "force-summary.csv")
    final = sorted((r for r in manifest if r["both_forces_pass"] == "True"),
                   key=lambda r: r["grid"])
    if [r["grid"] for r in final] != ["L0", "L1", "L2"]:
        raise ValueError("Expected one accepted endpoint per grid")
    DATA.mkdir(exist_ok=True)
    with STATIONS.open("w", newline="", encoding="utf-8") as surfaces, LOADS.open("w", newline="", encoding="utf-8") as loads:
        surface_writer = csv.writer(surfaces)
        load_writer = csv.writer(loads)
        surface_writer.writerow(["grid", "x_over_c", "y_over_c", "p_kinematic"])
        load_writer.writerow(["grid", "iteration", "cd_total", "cd_pressure", "cd_viscous", "archive_sha256"])
        for entry in final:
            archive_path = study / entry["archive"]
            archive_hash = hashlib.sha256(archive_path.read_bytes()).hexdigest()
            if archive_hash != entry["sha256"]:
                raise ValueError(f"Checksum mismatch for {archive_path.name}")
            grid, stop = entry["grid"], entry["to_iteration"]
            with ZipFile(archive_path) as source:
                wall = source.read(f"postProcessing/airfoilSurface/{stop}/p_airfoil.raw").decode()
                for line in wall.splitlines():
                    if line and not line.startswith("#"):
                        x, y, _, p = line.split()
                        surface_writer.writerow([grid, x, y, p])
                log = source.read("log.simpleFoam.tail").decode()
                last = re.split(r"(?m)^Time = (\d+)\s*$", log)
                if last[-2] != stop:
                    raise ValueError(f"Incorrect final iteration in {archive_path.name}")
                match = re.search(r"(?m)^\s*Cd:\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)", last[-1])
                load_writer.writerow([grid, stop, *match.groups(), archive_hash])


def pressure_integrals(wall):
    """Resolve pressure drag before/after 0.05c from the two surface polygons."""
    front = total = 0.
    angle = np.deg2rad(10)
    for side in (1, -1):
        surface = wall[side * wall[:, 1] > 0]
        surface = surface[np.argsort(surface[:, 0])]
        # In this 2-D extrusion the face centre bisects the straight edge.
        # Reconstruct the surface vertices from the known leading edge.
        vertices = np.zeros((len(surface) + 1, 2))
        for j, centre in enumerate(surface[:, :2]):
            vertices[j + 1] = 2 * centre - vertices[j]
        np.testing.assert_allclose(vertices[-1], [1, 0], atol=1e-8)
        dx, dy = np.diff(vertices, axis=0).T
        if np.any(dx <= 0):
            raise ValueError("Surface vertices must progress toward the trailing edge")
        # Integral of -Cp (n . e_D) ds/c. Kinematic p_inf=0 and U_inf=c=1.
        contribution = side * 2 * surface[:, 2] * (dy*np.cos(angle) - dx*np.sin(angle))
        front_share = np.clip((0.05 - vertices[:-1, 0]) / dx, 0, 1)
        total += contribution.sum()
        front += contribution @ front_share
    return np.array([front, total-front])


def prepare():
    surface_rows = rows(STATIONS)
    pressure_parts = {}
    wall_by_grid = {}
    integral_loads = {}
    for load in rows(LOADS):
        grid = load["grid"]
        wall = np.array([[float(r["x_over_c"]), float(r["y_over_c"]), float(r["p_kinematic"])]
                         for r in surface_rows if r["grid"] == grid])
        wall_by_grid[grid] = wall
        pressure_parts[grid] = pressure_integrals(wall)
        forces = np.array([float(load[name]) for name in ("cd_total", "cd_pressure", "cd_viscous")])
        np.testing.assert_allclose(pressure_parts[grid].sum(), forces[1], rtol=0, atol=1e-8)
        np.testing.assert_allclose(forces[1:].sum(), forces[0], rtol=0, atol=1e-9)
        integral_loads[grid] = forces
    change = 1e4 * (integral_loads["L2"] - integral_loads["L0"])
    budget = np.r_[1e4*(pressure_parts["L2"] - pressure_parts["L0"]), change[2], change[0]]
    np.testing.assert_allclose(budget[:3].sum(), budget[3], rtol=0, atol=1e-4)
    fine = wall_by_grid["L2"]
    top = fine[fine[:, 1] > 0]
    top = top[np.argsort(top[:, 0])]
    taps = np.array([[float(r["x_over_c"]), float(r["cp"])] for r in rows(GREGORY)])
    interior = taps[(taps[:, 0] >= top[0, 0]) & (taps[:, 0] <= top[-1, 0])]
    predicted = np.interp(interior[:, 0], top[:, 0], 2*top[:, 2])
    print(f"{len(interior)} interior taps | Cp MAE = {np.mean(np.abs(predicted-interior[:, 1])):.5f}")
    print("Drag-count contributions (front pressure, aft pressure, viscous, net):", budget)
    return top, taps, budget


def make_figure(output):
    top, taps, changes = prepare()
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.0, "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42, "axes.labelcolor": INK, "text.color": INK,
        "axes.edgecolor": "#697781", "axes.linewidth": .65, "xtick.color": INK,
        "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig = plt.figure(figsize=(6.45, 1.83))
    pressure = fig.add_axes([.075, .235, .382, .71])
    bridge = fig.add_axes([.587, .235, .398, .71])
    pressure.axvspan(0, .05, color="#e6f1ed", zorder=0, linewidth=0)
    pressure.plot(top[:, 0], 2*top[:, 2], color=BLUE, linewidth=1.4)
    pressure.plot(taps[:, 0], taps[:, 1], linestyle="none", marker="o",
                  markersize=3.15, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=.72)
    pressure.set(xlim=(-.008, 1.01), ylim=(.55, -5.85), xlabel="Chordwise position, $x/c$",
                 ylabel="Upper-surface $C_p$", xticks=np.linspace(0, 1, 6), yticks=[0,-1,-2,-3,-4,-5])
    pressure.grid(axis="y", linewidth=.5, color=GRID)
    pressure.set_axisbelow(True)
    pressure.legend(handles=[
        Line2D([], [], color=BLUE, lw=1.4, label=r"L2 SST, $Re_c=6.0\times10^6$"),
        Line2D([], [], linestyle="none", marker="o", ms=3.3, markerfacecolor="white",
               markeredgecolor=INK, markeredgewidth=.72, label=r"Gregory, $Re_c=2.88\times10^6$")],
        loc="upper right", frameon=False, fontsize=7.4, handlelength=1.45,
        borderpad=.1, labelspacing=.25, handletextpad=.45)

    bottom = np.r_[0, np.cumsum(changes[:2]), 0]
    top_edge = bottom + changes
    centers = np.arange(4)
    bridge.set(xlim=(-.55, 3.55), ylim=(-12.15, 1.05),
               ylabel="Change in $C_D$ (counts)", yticks=[-10,-5,0],
               xticks=centers, xticklabels=["Pressure\nfirst 5%", "Pressure\nlast 95%", "Viscous", "Total"])
    bridge.grid(axis="y", color=GRID, linewidth=.5, zorder=0)
    bridge.set_axisbelow(True)
    bridge.axhline(0, color="#88949a", linewidth=.65)
    half_width = .29
    for j in range(3):
        bridge.plot([j+half_width, j+1-half_width], [top_edge[j]]*2,
                    linewidth=.7, dashes=(2,1.6), color="#68767e", zorder=2)
    bridge.bar(centers, changes, bottom=bottom, width=2*half_width,
               color=[TEAL, AMBER, AMBER, INK], edgecolor="none", zorder=3)
    for j, change in enumerate(changes):
        label = f"{change:+.2f}".replace("-", "−")
        if change > 0:
            yy = top_edge[j]+.47
            va = "bottom"
        else:
            yy = top_edge[j]-.48
            va = "top"
        bridge.text(j, yy, label, ha="center", va=va, fontsize=8.05)
    # Geometry follows the fine mesh. Highlight the same region as the shaded profile strip.
    key = bridge.inset_axes([.30, .47, .40, .40])
    shape_x = np.r_[0., top[:, 0], 1.]
    shape_y = np.r_[0., top[:, 1], 0.]
    key.fill_between(shape_x, -shape_y, shape_y, color="#d6dfe0")
    key.plot(shape_x, shape_y, color="#637680", lw=.53)
    key.plot(shape_x, -shape_y, color="#637680", lw=.53)
    front_x = np.r_[shape_x[shape_x<.05], .05]
    front_y = np.interp(front_x, shape_x, shape_y)
    key.fill_between(front_x, -front_y, front_y, color=TEAL, zorder=3)
    key.plot([.05,.05], [-front_y[-1],front_y[-1]], color=TEAL, lw=.9)
    key.annotate("First 5% chord", xy=(.032,.017), xytext=(.42,.173),
                 ha="center", va="bottom", fontsize=7.2, color=TEAL,
                 arrowprops={"arrowstyle":"-", "lw":.6, "color":TEAL, "shrinkB":1.1})
    key.set(xlim=(-.015,1.015), ylim=(-.09,.29), aspect="equal")
    key.axis("off")
    for ax in (pressure, bridge):
        ax.tick_params(length=2.6, width=.6, pad=2.1)
        ax.xaxis.labelpad=3
        ax.yaxis.labelpad=3
    bridge.tick_params(axis="x", length=0, pad=2)
    output.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(output / f"highre_pressure_budget.{suffix}", dpi=450, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT.parent / "figs")
    args = parser.parse_args()
    if args.study:
        extract(args.study)
    make_figure(args.out)
