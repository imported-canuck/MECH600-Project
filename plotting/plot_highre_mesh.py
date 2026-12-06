"""Render the L0 mesh and the original high-Re L2 SST wall-distance profiles.

Run from any directory with NumPy and Matplotlib installed. The packaged
edge data can be rebuilt with --highre-report plus either --foam-case
(an actual blockMesh case) or --checkpoint (the chord-scaled L0 archive).
Use --git-dir to refresh both original iteration-12,000 yPlus_airfoil.raw
face-centre profiles, pinned to the high-re-v2 revision below. Chord and
freestream speed are unity in these original runs.
"""

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import numpy as np


HERE = Path(__file__).resolve().parent
DATA = HERE / "cache" / "highre_mesh.npz"
WALL_DATA = HERE / "cache" / "highre_L2_wall_resolution.npz"
REVISION = "71501ac7cf0af05d4bff529ad425cad091bd45fb"
OUTPUT = HERE.parent / "figs"


def array_body(text):
    header = re.search(r"(?m)^(\d+)\s*\n\(\s*\n", text)
    size = int(header[1])
    return size, text[header.end():text.index("\n)", header.end())]


def xy_dictionary(text):
    """Allow only the unit scale and z of the vertices/edges to differ."""
    text = re.sub(r"(?m)^scale\s+[\d.eE+-]+;", "scale 1;", text)
    for section, following in [("vertices", "blocks"), ("edges", "boundary")]:
        start = text.index("\n" + section + "\n")
        stop = text.index("\n" + following + "\n", start)
        section_text = re.sub(r"\(([-+.\dEe]+) ([-+.\dEe]+) (?:1|0\.01)\)",
                              r"(\1 \2 1)", text[start:stop])
        text = text[:start] + section_text + text[stop:]
    return text


def planar_mesh(read, reference, wall_reference, source):
    current = read("system/blockMeshDict").decode()
    if xy_dictionary(current) != xy_dictionary(reference):
        raise ValueError("The source mesh differs from the high-Re L0 dictionary in plane.")
    chord = float(re.search(r"(?m)^scale\s+([\d.eE+-]+);", current)[1])
    count, body = array_body(read("constant/polyMesh/points").decode())
    pts = np.fromstring(body.translate(str.maketrans("()", "  ")), sep=" ").reshape(count, 3)
    count, body = array_body(read("constant/polyMesh/faces").decode())
    faces = np.fromstring(body.replace("4(", " ").replace(")", " "), sep=" ",
                          dtype=np.int32).reshape(count, 4)
    on_plane = np.isclose(pts[:, 2], pts[:, 2].min(), atol=1e-12)
    front = faces[on_plane[faces].all(axis=1)]
    if len(front) != 36000:
        raise ValueError(f"Expected 36,000 coarse-grid cells, found {len(front)}.")
    point_ids = np.flatnonzero(on_plane)
    remap = np.full(len(pts), -1, dtype=np.int32)
    remap[point_ids] = np.arange(len(point_ids))
    xy = pts[point_ids, :2] / chord
    front = remap[front]
    edge_pairs = np.stack([front, np.roll(front, -1, axis=1)], axis=2).reshape(-1, 2)
    edges = np.unique(np.sort(edge_pairs, axis=1), axis=0)
    boundary = read("constant/polyMesh/boundary").decode()

    def patch_edges(name):
        patch = re.search(r"\b" + name + r"\s*\{([^}]+)\}", boundary)[1]
        start = int(re.search(r"startFace\s+(\d+)", patch)[1])
        size = int(re.search(r"nFaces\s+(\d+)", patch)[1])
        patch_faces = faces[start:start + size]
        assert (on_plane[patch_faces].sum(axis=1) == 2).all()
        return remap[patch_faces[on_plane[patch_faces]].reshape(-1, 2)]

    wall, far = patch_edges("airfoil"), patch_edges("farfield")
    mid = xy[wall].mean(axis=1)
    distances = np.linalg.norm(mid[:, None] - wall_reference[None, :], axis=2)
    if len(mid) != len(wall_reference) or len(np.unique(distances.argmin(axis=1))) != len(mid):
        raise ValueError("Wall faces do not correspond one-to-one to the high-Re export.")
    error = distances.min(axis=1).max()
    if error > 1e-8:
        raise ValueError(f"High-Re wall-face coordinate mismatch: {error:.3g} chord.")
    metadata = dict(source=source, reference_archive="sst_L0_relax05-1961.zip",
                    dictionary_sha256=hashlib.sha256(reference.encode()).hexdigest(),
                    source_dictionary_sha256=hashlib.sha256(current.encode()).hexdigest(),
                    plane_cells=len(front), plane_vertices=len(xy), plane_edges=len(edges),
                    airfoil_faces=len(wall), farfield_faces=len(far),
                    max_wall_position_difference_chords=error)
    return dict(xy=xy, edges=edges, wall=wall, farfield=far, provenance=json.dumps(metadata))


def refresh(data, highre_report, case, checkpoint):
    with ZipFile(highre_report) as report:
        reference = report.read("system/blockMeshDict").decode()
        surface = np.loadtxt(io.BytesIO(report.read("postProcessing/airfoilSurface/25000/p_airfoil.raw")))
    if case:
        mesh = planar_mesh(lambda name: (case / name).read_bytes(), reference, surface[:, :2],
                           "OpenFOAM blockMesh case")
    else:
        with tarfile.open(checkpoint) as archive:
            mesh = planar_mesh(lambda name: archive.extractfile(name).read(), reference, surface[:, :2],
                               checkpoint.name)
    print(mesh["provenance"])
    data.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(data, **mesh)


def extract_wall_profiles(git_dir):
    profiles = {}
    for key, case in (("resolved", "sst_L2"), ("wall_function", "sst_wf")):
        path = f"highre/data/{case}/postProcessing/airfoilSurface/12000/yPlus_airfoil.raw"
        raw = subprocess.check_output(["git", f"--git-dir={git_dir}", "show", f"{REVISION}:{path}"])
        a = np.loadtxt(io.BytesIO(raw))
        assert a.shape == (450, 4) and (a[:, 3] > 0).all()
        for side, mask in (("upper", a[:, 1] > 0), ("lower", a[:, 1] < 0)):
            rows = a[mask][:, [0, 3]]
            rows = rows[np.argsort(rows[:, 0])]
            assert rows.shape == (225, 2) and np.all(np.diff(rows[:, 0]) > 0)
            profiles[f"{key}_{side}"] = rows
    np.savez_compressed(WALL_DATA, **profiles)


def render(data, out):
    with np.load(data, allow_pickle=False) as mesh:
        xy = mesh["xy"]
        lines = xy[mesh["edges"]]
        wall, farfield = [xy[mesh[name]] for name in ("wall", "farfield")]
    ink = "#273b46"
    blue = "#235d74"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.2,
                         "axes.labelcolor": ink, "text.color": ink, "xtick.color": ink,
                         "ytick.color": ink, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(6.50, 1.64), facecolor="white")
    fig.text(.005, .95, "L0 domain", va="top", fontsize=8.1, weight="semibold", color=ink)
    fig.text(.194, .95, "L0 airfoil and wake", va="top", fontsize=8.1, weight="semibold", color=ink)
    fig.text(.624, .95, "L2 wall resolution", va="top", fontsize=8.1, weight="semibold", color=ink)
    locator = fig.add_axes([.005, .24, .15, .54], aspect="equal")
    detail = fig.add_axes([.238, .22, .341, .615], aspect="equal")
    resolution = fig.add_axes([.701,.22,.283,.565])
    locator.add_collection(LineCollection(lines, linewidths=.18, colors="#aabac1",
                                          rasterized=True))
    locator.add_collection(LineCollection(farfield, linewidths=.7, colors=ink))
    locator.plot(.5, 0, "o", color="#a44c2d", markersize=2.8, zorder=4)
    locator.set(xlim=(-108, 107), ylim=(-97, 97))
    locator.set_axis_off()
    # Radius is measured from (0.3c, 0), the centre of the C-grid's outer arc.
    locator.annotate("", (-99.7, -8), (.3, -8),
                     arrowprops={"arrowstyle": "<->", "lw": .75, "color": blue,
                                 "shrinkA": 0, "shrinkB": 0, "mutation_scale": 7})
    locator.text(-49, -21, "$100c$", ha="center", va="top", color=blue, fontsize=8.0,
                 bbox={"facecolor":"white", "edgecolor":"none", "pad":.2, "alpha":.93})
    # Clip distant edges before rendering the near-field panel.
    limits = (-.085, 1.255, -.21, .25)
    near = ((lines[:, :, 0].min(axis=1) <= limits[1])
            & (lines[:, :, 0].max(axis=1) >= limits[0])
            & (lines[:, :, 1].min(axis=1) <= limits[3])
            & (lines[:, :, 1].max(axis=1) >= limits[2]))
    detail.add_collection(LineCollection(lines[near], linewidths=.21, colors="#819aa7",
                                         rasterized=True))
    detail.add_collection(LineCollection(wall, linewidths=.95, colors=ink))
    detail.set(xlim=limits[:2], ylim=limits[2:], xticks=[0, .5, 1],
               yticks=[-.15, 0, .15], xlabel="$x/c$", ylabel="$y/c$")
    detail.set_xticklabels(["0", "0.5", "1"])
    detail.set_yticklabels(["−0.15", "0", "0.15"])
    detail.tick_params(length=2, width=.55, labelsize=7.5, pad=2)
    for spine in detail.spines.values():
        spine.set_color("#627782")
        spine.set_linewidth(.55)
    detail.xaxis.labelpad=1
    detail.yaxis.labelpad=1
    # At x/c > 0.3 the mesh generator's inner offset is vertical.
    upper = wall.reshape(-1, 2)
    upper = np.unique(upper[upper[:, 1] > 0], axis=0)
    xb = .61
    yb = np.interp(xb, upper[:, 0], upper[:, 1])
    detail.annotate("", (xb, yb), (xb, yb+.1), arrowprops={
        "arrowstyle": "|-|", "lw": 1, "shrinkA": 0, "shrinkB": 0,
        "color": blue, "mutation_scale": 3.4})
    detail.text(xb+.022, yb+.056, "$0.1c$", fontsize=7.8,
                va="center", color=blue, bbox={"fc":"white","ec":"none","alpha":.94,"pad":.8})
    detail.annotate("Wake", (1.10, 0), (1.05, -.149), fontsize=7.7,
                    ha="center", color=ink, bbox={"fc":"white","ec":"none","alpha":.94,"pad":.6},
                    arrowprops={"arrowstyle":"-", "lw":.65, "color":ink})
    resolution.set_yscale("log")
    resolution.set(xlim=(0,1), ylim=(.01,300), xticks=(0,.5,1), xticklabels=("0","0.5","1"),
                   yticks=(.01,.1,1,10,100), yticklabels=("0.01","0.1","1","10","100"),
                   xlabel=r"$x/c$", ylabel=r"$y^+$")
    resolution.minorticks_off()
    resolution.tick_params(length=2.3, width=.55, labelsize=7.4, pad=2)
    resolution.xaxis.labelpad = resolution.yaxis.labelpad = 1
    resolution.spines[["top", "right"]].set_visible(False)
    for k in ("left","bottom"):
        resolution.spines[k].set_color("#627782")
        resolution.spines[k].set_linewidth(.55)
    resolution.axhspan(30,300,color="#f3ece5")
    resolution.axhspan(.01,1,color="#eaf2ef")
    resolution.axhline(30,c="#cfb294",lw=.55)
    resolution.axhline(1,c="#92b7aa",lw=.55)
    with np.load(WALL_DATA, allow_pickle=False) as profiles:
        for key, color in (("resolved","#10685a"),("wall_function","#954220")):
            for side, style in (("upper","-"),("lower",(0,(3,1.5)))):
                x,y = profiles[f"{key}_{side}"].T
                resolution.plot(x,y,lw=.95,color=color,ls=style)
    resolution.text(.97,138,"Wall function",ha="right",fontsize=7.1,color="#803a23")
    resolution.text(.98,.46,"Wall-resolved",ha="right",fontsize=7.1,color="#145e53")
    side_key = [Line2D([], [], color=ink, lw=1, ls=style, label=name) for name, style in
                (("Upper", "-"), ("Lower", (0, (3, 1.5))))]
    resolution.legend(handles=side_key, loc="lower center", bbox_to_anchor=(.50,1.03),
                      ncol=2, fontsize=7.2, frameon=False, borderaxespad=0, borderpad=0,
                      handlelength=1.5, columnspacing=1.25, handletextpad=.43)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"highre_mesh.{ext}", dpi=420)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    parser.add_argument("--highre-report", type=Path, help="sst_L0_relax05-1961.zip")
    parser.add_argument("--git-dir", type=Path, help="Refresh L2 y+ profiles from the pinned repo revision")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--foam-case", type=Path, help="Case regenerated with blockMesh")
    source.add_argument("--checkpoint", type=Path, help="sst_L0_Tu016-12000.tar.gz")
    args = parser.parse_args()
    if args.git_dir:
        extract_wall_profiles(args.git_dir)
    if args.foam_case or args.checkpoint:
        if not args.highre_report:
            parser.error("Provide --highre-report for the dictionary and wall-centre check.")
        refresh(args.data, args.highre_report, args.foam_case, args.checkpoint)
    render(args.data, args.out)
