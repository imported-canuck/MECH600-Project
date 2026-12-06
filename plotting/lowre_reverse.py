"""Render the L1 SST-LM velocity section from the packaged mesh samples.

From the report root, run python plotting/lowre_reverse.py. To resample the
original 12,000-iteration OpenFOAM case, also pass --checkpoint and --summary.
Requires NumPy and Matplotlib. Units in the NPZ are metres and m/s.
"""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.tri import Triangulation
from matplotlib.ticker import FuncFormatter
import numpy as np


HERE = Path(__file__).resolve().parent
CASE = "sstlm_L1_Tu100"
NOMINAL_TU = 1.0
SNAPSHOT = 12000


def foam_array(text, cols, dtype, vector_field=False):
    start = r"internalField\s+nonuniform\s+List<vector>\s+" if vector_field else r"(?m)^"
    match = re.search(start + r"(\d+)\s*\n\(\s*\n", text)
    end = text.index("\n)", match.end())
    values = text[match.end():end].translate(str.maketrans("()", "  "))
    return np.fromstring(values, dtype=dtype, sep=" ").reshape(int(match[1]), cols)


def polygon_centers(points):
    # Area centroid of each front-plane cell polygon. Translation limits
    # cancellation in very thin near-wall cells.
    origin = points.mean(axis=1)
    p = points - origin[:, None, :]
    q = np.roll(p, -1, axis=1)
    cross = p[:, :, 0] * q[:, :, 1] - p[:, :, 1] * q[:, :, 0]
    return origin + ((p + q) * cross[:, :, None]).sum(axis=1) / (3 * cross.sum(axis=1)[:, None])


def mesh_triangles(centers, cell_vertex_ids, points):
    # Connect native neighbouring cell centres around each mesh vertex.
    cells_at_vertex = defaultdict(list)
    for cell, vertices in enumerate(cell_vertex_ids):
        for vertex in vertices:
            cells_at_vertex[int(vertex)].append(cell)
    faces = []
    for vertex, neighbours in cells_at_vertex.items():
        if len(neighbours) < 3:
            continue
        neighbours = np.asarray(neighbours)
        offset = centers[neighbours] - points[vertex, :2]
        ordered = neighbours[np.argsort(np.arctan2(offset[:, 1], offset[:, 0]))]
        for i in range(1, len(ordered) - 1):
            faces.append([ordered[0], ordered[i], ordered[i+1]])
    return np.asarray(faces, dtype=np.int32)


def resample(checkpoint, summary, data_file):
    with summary.open(encoding="utf-8-sig", newline="") as stream:
        result, = csv.DictReader(stream)
    sources = {"case.json", "constant/polyMesh/points", "constant/polyMesh/faces",
               "constant/polyMesh/owner", "constant/polyMesh/boundary", f"{SNAPSHOT}/U"}
    source = {}
    with tarfile.open(checkpoint, mode="r|gz") as archive:
        for entry in archive:
            if entry.name in sources:
                source[entry.name] = archive.extractfile(entry).read().decode()
    case = json.loads(source["case.json"])
    assert (case["id"], case["model"], case["radius"], case["tu"], case["level"]) == (
        CASE, "kOmegaSSTLM", 100, NOMINAL_TU, "medium")
    assert result["id"] == CASE and float(result["surface_time"]) == SNAPSHOT
    chord = float(case["chord"])
    points = foam_array(source["constant/polyMesh/points"], 3, float)
    faces = foam_array(source["constant/polyMesh/faces"], 5, np.int32)
    assert np.all(faces[:, 0] == 4)
    vertices = faces[:, 1:]
    owners = foam_array(source["constant/polyMesh/owner"], 1, np.int32).ravel()
    U = foam_array(source[f"{SNAPSHOT}/U"], 3, float, vector_field=True)
    boundary = re.search(r"\bairfoil\s*\{([^}]*)\}", source["constant/polyMesh/boundary"])[1]
    start = int(re.search(r"startFace\s+(\d+)", boundary)[1])
    count = int(re.search(r"nFaces\s+(\d+)", boundary)[1])
    wall = points[np.unique(vertices[start:start+count])]
    y0 = np.min(points[:, 2])
    wall = wall[(wall[:, 2] == y0) & (wall[:, 1] >= 0), :2]
    wall = wall[np.argsort(wall[:, 0])]
    assert np.all(np.diff(wall[:, 0]) > 0)
    wall_mid = (wall[:-1] + wall[1:]) / 2
    wall_angle = np.arctan2(np.diff(wall[:, 1]), np.diff(wall[:, 0]))

    front = np.flatnonzero(np.all(points[vertices, 2] == y0, axis=1))
    centers = polygon_centers(points[vertices[front], :2])
    h = centers[:, 1] - np.interp(centers[:, 0], wall[:, 0], wall[:, 1])
    subset = ((centers[:, 0] > 0) & (centers[:, 0] < .13 * chord) &
              (h > -1e-9) & (h < .0055))
    ids = front[subset]
    xy = centers[subset]
    angle = np.interp(xy[:, 0], wall_mid[:, 0], wall_angle)
    tangent = np.column_stack((np.cos(angle), np.sin(angle)))
    tangential = (U[owners[ids], :2] * tangent).sum(axis=1)
    triangles = mesh_triangles(xy, vertices[ids], points)
    provenance = {
        "case": CASE, "level": "L1", "model": case["model"], "nominal_Tu_pct": NOMINAL_TU,
        "Re_c": case["reynolds"], "alpha_deg": case["alpha"], "radius_over_c": case["radius"],
        "iteration": SNAPSHOT, "cells": int(result["cells"]),
        "source": checkpoint.name, "sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        "source_fields": [f"{SNAPSHOT}/U", "constant/polyMesh"],
        "projection": "Cell velocity projected onto the local increasing-x wall tangent.",
    }
    np.savez_compressed(data_file, xy=xy, ut=tangential, triangles=triangles, wall=wall,
                        chord=chord, Uinf=float(case["speed"]), provenance=json.dumps(provenance),
                        xs=float(result["x_sep_over_c"]), xr=float(result["x_reatt_over_c"]))


def render(data_file, output):
    with np.load(data_file, allow_pickle=False) as data:
        xy, ut, tri, wall = [data[k] for k in ("xy", "ut", "triangles", "wall")]
        chord, speed, xs, xr = [float(data[k]) for k in ("chord", "Uinf", "xs", "xr")]
        print(data["provenance"])
    # Preserve the native chordwise coordinate and actual airfoil surface.
    # Stretch the vertical distance above the curved surface, in the fluid
    # only, to make the separated layer visible at final print size.
    stretch = 6.0
    x = 100 * xy[:, 0] / chord
    wx = 100 * wall[:, 0] / chord
    wy = 1000 * wall[:, 1]
    ywall = np.interp(x, wx, wy)
    h = 1000 * xy[:, 1] - ywall
    y = ywall + stretch*h
    values = ut / speed
    selection = np.flatnonzero((x >= 100*xs) & (x <= 100*xr) & (h >= 0))
    peak = selection[np.argmin(values[selection])]
    print(f"Most negative sampled cell in the first reversed interval: Ut/Uinf={values[peak]:.6f}, "
          f"x/c={x[peak]/100:.6f}, vertical height above wall={h[peak]:.5f} mm")

    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":7.8, "axes.linewidth":.55,
                         "axes.labelcolor":"#263947", "text.color":"#263947",
                         "xtick.color":"#263947", "ytick.color":"#263947", "pdf.fonttype":42})
    fig = plt.figure(figsize=(3.36, 1.88), facecolor="white")
    ax = fig.add_axes([.04, .227, .797, .731])
    cax = fig.add_axes([.877, .253, .030, .575])
    xx = np.linspace(0, 11, 700)
    yy = np.interp(xx, wx, wy)
    cmap = LinearSegmentedColormap.from_list("signed_velocity",
        ["#872b29", "#d87855", "#f6e1cc", "#faf9ee", "#a1c8ce", "#508797", "#245168"], N=256)
    # The neutral midpoint carries exactly zero signed tangential velocity.
    vmax = 2.
    vmin = min(-.4, np.floor(np.min(values[selection])*5)/5)
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0., vmax=vmax)
    levels = np.r_[np.linspace(vmin,0,55),np.linspace(0,vmax,90)[1:]]
    triangles = Triangulation(x, y, triangles=tri)
    filled = ax.tricontourf(triangles, values, levels=levels, norm=norm, cmap=cmap, extend="both",
                            antialiased=False)
    ax.tricontour(triangles, values, levels=[0], colors="#542c22", linewidths=.55)
    ax.fill_between(xx, yy, 0, facecolor="#e8e9e5", zorder=3)
    ax.plot(xx, yy, color="#374752", linewidth=.8, zorder=4)
    ax.set(xlim=(.30,9.0), ylim=(1,13.6), xlabel="Chordwise position, $x/c$ (%)",
           xticks=(1,3,5,7,9), yticks=[])
    ax.spines[["left","right","top"]].set_visible(False)
    ax.tick_params(axis="x", length=2.5, width=.55, pad=2)
    ax.xaxis.labelpad=3
    def mark(xi,yi,xt,yt,label,align="left"):
        ax.scatter(xi, yi, s=11, edgecolor="#24333d", facecolor="white", linewidth=.6, zorder=6)
        ax.annotate(label, (xi,yi), xytext=(xt,yt), textcoords="data", ha=align, va="center",
                    fontsize=7.3, color="#23323d", zorder=7, arrowprops={
                    "arrowstyle":"-", "shrinkA":1.8, "shrinkB":2.8, "lw":.55, "color":"#34444e"})
    mark(xs*100, np.interp(xs*100,wx,wy), 1.34, 2.0, "Separation")
    mark(xr*100, np.interp(xr*100,wx,wy), 6.32, 4.5, "Reattachment", "center")
    ax.annotate("Reverse flow", (x[peak], y[peak]), xytext=(1.45,11.35), ha="left", va="bottom",
                fontsize=7.5, color="white", zorder=7, arrowprops={
                  "arrowstyle":"-", "shrinkA":1.7, "shrinkB":2.4, "lw":.75, "color":"white"})
    ax.scatter(x[peak],y[peak],marker="o",s=10,facecolor="#702b24",edgecolor="white",linewidth=.65,zorder=8)
    # Calibrate the enlarged fluid layer independently of the airfoil height.
    bx, by, delta = 8.57, 10.97, 0.25 * stretch
    ax.plot([bx, bx], [by, by+delta], lw=.65, color="#263947")
    for cap in (by, by+delta):
        ax.plot([bx-.10,bx+.10], [cap,cap], lw=.65, color="#263947")
    ax.text(bx-.22, by+delta/2, "0.25 mm", va="center", ha="right", fontsize=6.8)
    cb = fig.colorbar(filled,cax=cax,ticks=[vmin,0,1,2],format=FuncFormatter(lambda z,pos:f"{z:g}"),
                      spacing="uniform", extendfrac=.025)
    cb.outline.set_linewidth(.45)
    cb.ax.tick_params(labelsize=7.1, width=.45,length=2,pad=2)
    cb.ax.set_title(r"$U_t/U_\infty$",fontsize=8.2,pad=6)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output, dpi=450, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE/"cache/lowre_reverse.npz")
    parser.add_argument("--output", type=Path, default=HERE.parent/"figs"/"lowre_reverse.png")
    parser.add_argument("--checkpoint", type=Path, help="Optional original OpenFOAM tar.gz")
    parser.add_argument("--summary", type=Path, help="Matching report-12000/summary.csv")
    args = parser.parse_args()
    if bool(args.checkpoint) != bool(args.summary):
        parser.error("--checkpoint and --summary must be given together")
    if args.checkpoint:
        resample(args.checkpoint,args.summary,args.data)
    render(args.data,args.output)


if __name__ == "__main__":
    main()
