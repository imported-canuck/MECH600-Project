"""Compare the computed suction-side velocity fields on the saved C-grids."""

import argparse
from csv import DictReader
from pathlib import Path
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np


STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY / "code"))
from analysis.surface import foam_list
from mesh.generate import thickness, wall_normal


def foam_array(path, dtype):
    count, content = foam_list(path)
    values = np.fromstring(content.replace("(", " ").replace(")", " "), sep=" ", dtype=dtype)
    return count, values


def front_strip(case, chord, x_limits, height_mm):
    """Return the front-plane quads near the upper airfoil and their solved cell IDs."""
    mesh = case / "constant" / "polyMesh"
    point_count, points = foam_array(mesh / "points", float)
    points = points.reshape(point_count, 3)
    face_count, faces = foam_array(mesh / "faces", np.int64)
    faces = faces.reshape(face_count, 5)
    if not np.all(faces[:, 0] == 4):
        raise ValueError(f"Expected quadrilateral faces in {mesh}.")
    _, owners = foam_array(mesh / "owner", np.int64)
    quads = points[faces[:, 1:]] / chord
    center = quads.mean(axis=1)
    select = ((np.abs(quads[:, :, 2]) < 1e-8).all(axis=1)
              & (center[:, 0] >= x_limits[0] - 0.002)
              & (center[:, 0] <= x_limits[1] + 0.002)
              & (center[:, 1] > 0.0)
              & (center[:, 1] < 0.085))
    xy = quads[select, :, :2].copy()
    wall_height = np.vectorize(thickness)(np.clip(xy[:, :, 0], 0, 1))
    xy[:, :, 1] = (xy[:, :, 1] - wall_height) * chord * 1000
    visible = (xy[:, :, 1].max(axis=1) >= 0.0) & (xy[:, :, 1].min(axis=1) <= height_mm)
    ids = owners[select][visible]
    slopes = np.array([wall_normal(x) for x in center[select, 0][visible]])
    tangent = np.column_stack((slopes[:, 1], -slopes[:, 0]))
    return xy[visible], ids, tangent


def wall_tangential_velocity(path, cells, tangent, speed):
    text = path.read_text()
    match = re.search(r"\binternalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\(\s*(.*?)\s*\)\s*;",
                      text, re.S)
    if match is None:
        raise ValueError(f"Missing cell velocity vectors in {path}.")
    count, values = match.groups()
    velocity = np.fromstring(values.replace("(", " ").replace(")", " "), sep=" ").reshape(int(count), 3)
    return np.sum(velocity[cells, :2] * tangent, axis=1) / speed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=STUDY.parent)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    x_limits, height_mm = (0.004, 0.158), 1.05
    scale = TwoSlopeNorm(vmin=-0.18, vcenter=0, vmax=0.65)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 180, "pdf.fonttype": 42})
    figure, axes = plt.subplots(2, 3, figsize=(11.8, 5.2), sharex=True, sharey=True, layout="constrained")
    figure.suptitle("Suction-side flow near the separation bubble", fontweight="bold")

    for row, (model, case_id) in enumerate((("SST", "low_sst_016"), ("SST-LM", "low_lm_016"))):
        original = args.baseline / f"medium_{model}"
        refined = STUDY / model
        for column, (folder, iteration, title) in enumerate(((original, 7000, "Original medium · 7,000"),
                                                           (refined, 7000, "Refined · 7,000"),
                                                           (refined, 12000, "Refined · 12,000"))):
            case = folder / "cases" / case_id
            with (folder / f"report-{iteration}" / "summary.csv").open(newline="") as stream:
                summary = next(DictReader(stream))
            quads, cells, tangent = front_strip(case, 0.20, x_limits, height_mm)
            u_t = wall_tangential_velocity(case / str(iteration) / "U", cells, tangent, 10.0)
            ax = axes[row, column]
            collection = PolyCollection(quads, array=u_t, cmap="RdBu", norm=scale,
                                        linewidths=0, edgecolors="none", rasterized=True)
            ax.add_collection(collection)
            ax.axvline(0.10, color="#8e5a0c", ls="--", lw=1.15, zorder=3)
            for key, marker, color in (("x_sep_over_c", "^", "#323238"), ("x_reatt_over_c", "v", "#027d6c")):
                ax.plot(float(summary[key]), 0.045, marker=marker, color=color, markersize=5.5, zorder=4)
            if row == 0:
                ax.set_title(title, loc="left")
            if column == 0:
                ax.set_ylabel(model + "\nVertical offset (mm)")
            if row == 1:
                ax.set_xlabel("Chord position, $x/c$")
            ax.set(xlim=x_limits, ylim=(0, height_mm), xticks=(0.02, 0.06, 0.10, 0.14),
                   yticks=(0.0, 0.25, 0.50, 0.75, 1.0))
            ax.set_facecolor("#fafafa")
    figure.colorbar(collection, ax=axes, label=r"Tangential velocity, $U_t/U_\infty$", extend="both", shrink=0.90)
    figure.legend(handles=[Line2D([], [], color="#8e5a0c", ls="--", label="Hata approximate reattachment"),
                           Line2D([], [], marker="^", color="#323238", ls="", label="Separation from wall shear"),
                           Line2D([], [], marker="v", color="#027d6c", ls="", label="First reattachment from wall shear")],
                  loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    for extension in ("png", "pdf"):
        figure.savefig(args.out / f"bubble-velocity.{extension}")
    plt.close(figure)


if __name__ == "__main__":
    main()
