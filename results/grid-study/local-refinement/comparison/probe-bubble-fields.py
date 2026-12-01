"""Sample SST-LM fields along normals to the NACA 0012 suction surface.

Wall x/c identifies the foot of each normal. Probe coordinates and distances
use the same chord scale. The probe fields use linear interpolation on
triangulated cell centroids. Wall Cp and Cf use linear interpolation between
surface face centers. gammaInt is the transported SST-LM model variable.
"""

import argparse
from csv import DictReader, DictWriter
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.interpolate import LinearNDInterpolator


STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY / "code"))
from analysis.surface import block, foam_list, stripped
from mesh.generate import thickness, wall_normal


WALL_STATIONS = np.array([.025, .05, .06, .075, .08, .086, .094, .10, .11, .115, .12, .13, .14, .15])
NORMAL_DISTANCES = np.array([.0005, .001, .003, .006])


def numeric_list(path, dtype):
    count, text = foam_list(path)
    values = np.fromstring(text.replace("(", " ").replace(")", " "), sep=" ", dtype=dtype)
    return count, values


def internal_field(path, size):
    expression = r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\)\s*;"
    match = re.search(expression, path.read_text(), re.S)
    if match is None:
        raise ValueError(f"Expected a nonuniform internal field in {path}.")
    count = int(match[1])
    values = np.fromstring(match[2].replace("(", " ").replace(")", " "), sep=" ")
    if len(values) != count * size:
        raise ValueError(f"Unexpected internal field size in {path}.")
    return values.reshape(count, size)


def cell_centroids(mesh, chord):
    n_points, point_values = numeric_list(mesh / "points", float)
    points = point_values.reshape(n_points, 3)
    n_faces, face_values = numeric_list(mesh / "faces", int)
    faces = face_values.reshape(n_faces, 5)
    if not np.all(faces[:, 0] == 4):
        raise ValueError(f"Expected an extruded quadrilateral grid in {mesh}.")
    _, owners = numeric_list(mesh / "owner", int)

    front_and_back = block(stripped(mesh / "boundary"), "frontAndBack")
    start = int(re.search(r"startFace\s+(\d+)", front_and_back)[1])
    count = int(re.search(r"nFaces\s+(\d+)", front_and_back)[1])
    cell_ids, indices = np.unique(owners[start:start + count], return_index=True)
    if np.any(cell_ids != np.arange(len(cell_ids))):
        raise ValueError(f"The front-and-back patch must cover all cell IDs in {mesh}.")

    # Each cell has two identical plane faces in x and y. Their polygon
    # centroid gives the cell centroid coordinates for the extruded slab.
    polygons = points[faces[start + indices, 1:], :2] / chord
    next_vertex = np.roll(polygons, -1, axis=1)
    cross = (polygons[:, :, 0] * next_vertex[:, :, 1]
             - polygons[:, :, 1] * next_vertex[:, :, 0])
    return ((polygons + next_vertex) * cross[..., None]).sum(axis=1) / (3 * cross.sum(axis=1)[:, None])


def probe_rows(mesh_name, folder, iterations):
    case = folder / "cases" / "low_lm_016"
    metadata = json.loads((case / "case.json").read_text())
    locations = cell_centroids(case / "constant" / "polyMesh", metadata["chord"])
    selected = ((locations[:, 0] > .015) & (locations[:, 0] < .18)
                & (locations[:, 1] > 0) & (locations[:, 1] < .10))
    wall_points = np.array([(x, thickness(x)) for x in WALL_STATIONS])
    normals = np.array([wall_normal(x) for x in WALL_STATIONS])
    tangents = np.column_stack((normals[:, 1], -normals[:, 0]))
    targets = wall_points[:, None, :] + normals[:, None, :] * NORMAL_DISTANCES[None, :, None]

    for iteration in iterations:
        report = folder / f"report-{iteration}"
        with (report / "low_lm_016_surface.csv").open(newline="") as stream:
            surface = np.array([(float(row["x_over_c"]), float(row["cp"]), float(row["cf"]))
                                for row in DictReader(stream) if row["side"] == "upper"])
        cp = np.interp(WALL_STATIONS, surface[:, 0], surface[:, 1])
        cf = np.interp(WALL_STATIONS, surface[:, 0], surface[:, 2])
        time = case / str(iteration)
        gamma = internal_field(time / "gammaInt", 1)
        velocity = internal_field(time / "U", 3)
        samples = np.column_stack((gamma, velocity[:, :2]))
        fields = LinearNDInterpolator(locations[selected], samples[selected])(targets)
        tangent_velocity = (fields[:, :, 1:] * tangents[:, None, :]).sum(axis=-1) / metadata["speed"]
        if not np.all(np.isfinite(fields)):
            raise ValueError(f"A probe is outside the interpolated cell region for {mesh_name} at {iteration}.")

        for i, wall_x in enumerate(WALL_STATIONS):
            for j, distance in enumerate(NORMAL_DISTANCES):
                yield {
                    "mesh": mesh_name,
                    "iteration": iteration,
                    "wall_x_over_c": wall_x,
                    "normal_distance_over_c": distance,
                    "probe_x_over_c": targets[i, j, 0],
                    "probe_y_over_c": targets[i, j, 1],
                    "wall_cp": cp[i],
                    "wall_cf": cf[i],
                    "gammaInt": fields[i, j, 0],
                    "tangential_U_over_Uinf": tangent_velocity[i, j],
                }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-root", type=Path, default=STUDY.parent,
                        help="Directory containing the archived medium_SST-LM case")
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("field-probes.csv"))
    args = parser.parse_args()
    rows = list(probe_rows("original_medium", args.baseline_root / "medium_SST-LM", (7000,)))
    rows.extend(probe_rows("refined", STUDY / "SST-LM", (7000, 12000)))
    with args.out.open("w", newline="", encoding="utf-8") as stream:
        writer = DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
