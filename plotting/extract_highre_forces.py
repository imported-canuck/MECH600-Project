"""Rebuild the force figure inputs from the original Git tree and the archived runs.

Pass --git-dir pointing to the project's .git directory, --supplement pointing
to high-re-sst-relax05-100c, and --controls pointing to the downloaded
mech600-high-sst-1936-forces.zip. The report can be replotted without these
archives using the packaged data.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

import numpy as np


DATA = Path(__file__).resolve().parent / "cache"
REVISION = "71501ac7cf0af05d4bff529ad425cad091bd45fb"
CELLS = {"L0": 36000, "L1": 81000, "L2": 181980}
# The six approximate original costs are the author's recorded 8-core timings.
ORIGINAL = {"sst_L0": ("L0", 2.8), "sst_L1": ("L1", 5.7),
            "sst_L2": ("L2", 10.3), "sst_domain": ("L1", 2.2),
            "sa_L2": ("L2", 8.8), "sst_wf": ("L2", 8.6)}
WINDOW = 2000
CL_REF, CD_REF = (np.interp(10.0, (8.08, 10.10), values)
                  for values in ((.8701, 1.0775), (.00995, .01175)))


def forces(content, start, stop):
    # Named coefficient columns in forceCoeffs are Time, Cd, Cd(f), Cd(r), Cl, ...
    header = next(line for line in content.splitlines() if line.startswith(b"# Time"))
    columns = header[1:].split()
    result = np.loadtxt(io.BytesIO(content), usecols=[columns.index(k) for k in (b"Time", b"Cl", b"Cd")])
    np.testing.assert_array_equal(result[:, 0], np.arange(start+1, stop+1))
    assert np.isfinite(result[:, 1:]).all()
    return result[:, 1:]


def summarize(values):
    a, b = values[-2*WINDOW:-WINDOW], values[-WINDOW:]
    assert a.shape == b.shape == (WINDOW, 2)
    ranges = np.maximum.reduce([np.ptp(a, axis=0), np.ptp(b, axis=0), abs(a.mean(0)-b.mean(0))])
    return b.mean(axis=0), ranges / np.array([1e-4, 1e-5])


def row(case, series, grid, iterations, values, hours):
    (cl, cd), (rl, rd) = summarize(values)
    return dict(case=case, series=series, grid=grid, cells=CELLS[grid],
                iterations=iterations, cl=cl, cd=cd, cl_error_pct=100*(cl/CL_REF-1),
                cd_error_pct=100*(cd/CD_REF-1), core_hours=hours, r_cl=rl, r_cd=rd,
                pass_both=bool(max(rl, rd) <= 1))


def write_rows(name, rows):
    with (DATA/name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def read_case(z, start, end):
    return forces(z.read(f"postProcessing/forceCoeffs/{start}/coefficient.dat"), start, end)


def residual_history(content, start, stop):
    """Initial linear-solve residuals recorded by solverInfo each SIMPLEC sweep."""
    header = next(line for line in content.splitlines() if line.startswith(b"# Time"))
    columns = header[1:].split()
    names = (b"Time", b"p_initial", b"Ux_initial", b"Uy_initial", b"k_initial", b"omega_initial")
    values = np.loadtxt(io.BytesIO(content), usecols=[columns.index(name) for name in names])
    np.testing.assert_array_equal(values[:, 0], np.arange(start + 1, stop + 1))
    assert np.isfinite(values).all() and (values[:, 1:] > 0).all()
    return values[:, 1:]


def extract_matched_controls(path):
    """Read the paired L1 controls, preserving each equation's initial residual."""
    matched = {}
    packed = {}
    run_signatures = []
    archive_names = []
    digests = []
    with ZipFile(path) as outer:
        for key, filename in (("orig", "sst_L1-1938.zip"), ("damped", "sst_L1_relax05-1936.zip")):
            archive_bytes = outer.read(filename)
            archive_names.append(filename)
            digests.append(hashlib.sha256(archive_bytes).hexdigest())
            with ZipFile(io.BytesIO(archive_bytes)) as z:
                info = json.loads(z.read("summary.json"))
                assert (info["cells"], info["ranks"], info["target_iteration"]) == (81000, 8, 15000)
                run_signatures.append((info["mesh_dict_sha256"], z.read("system/fvSchemes")))
                factors = info["u_relaxation"], info["scalar_relaxation"], info["p_field_relaxation"]
                assert factors == ((0.90, 0.80, None) if key == "orig" else (0.50, 0.50, 0.50))
                matched[key] = residual_history(z.read("postProcessing/residuals/0/solverInfo.dat"), 0, 15000)
                history = read_case(z, 0, 15000)
                print(f"Matched 15k control {filename} (R_CL, R_CD): {summarize(history)[1]}")
                packed["cd24_"+key] = history[-24:, 1]
                if key == "orig":
                    log = z.read("log.simpleFoam.tail").decode()
                    parts = np.array([[float(x) for x in l.split()[1:4]]
                                      for l in log.splitlines() if re.match(r"^\s*Cd:\s", l)])
                    print("Original control, archived tail ranges [total, pressure, viscous]", np.ptp(parts, axis=0))
    assert run_signatures[0] == run_signatures[1], "Mesh or spatial schemes differ"
    np.savez_compressed(DATA / "highre_L1_matched_residuals.npz",
                        columns=np.array(["p", "Ux", "Uy", "k", "omega"]),
                        source_archives=np.array(archive_names), source_sha256=np.array(digests),
                        original=matched["orig"], relaxation_050=matched["damped"])
    return packed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--git-dir", required=True, type=Path)
    parser.add_argument("--supplement", required=True, type=Path)
    parser.add_argument("--controls", required=True, type=Path)
    parser.add_argument("--relax04", type=Path, help="Optional sst_L1_relax04-1947.zip for the text check")
    args = parser.parse_args()
    DATA.mkdir(exist_ok=True)
    endpoints = []
    for case, (grid, hours) in ORIGINAL.items():
        path = f"highre/data/{case}/postProcessing/forceCoeffs/0/coefficient.dat"
        content = subprocess.check_output(["git", f"--git-dir={args.git_dir}", "show", f"{REVISION}:{path}"])
        endpoints.append(row(case, "original", grid, 12000, forces(content, 0, 12000), hours))
    with (args.supplement/"force-summary.csv").open() as source:
        checks = list(csv.DictReader(source))
    packed = {}
    checkpoint_stats = []
    medium_residuals = []
    for grid in CELLS:
        segments = []
        end = elapsed = 0
        for check in sorted((r for r in checks if r["grid"] == grid), key=lambda r: int(r["to_iteration"])):
            start, stop = int(check["from_iteration"]), int(check["to_iteration"])
            assert start == end
            archive = args.supplement / check["archive"]
            assert hashlib.sha256(archive.read_bytes()).hexdigest() == check["sha256"]
            with ZipFile(archive) as z:
                info = json.loads(z.read("summary.json"))
                assert info["cells"] == CELLS[grid] and info["target_iteration"] == stop
                segment = read_case(z, start, stop)
                residual = residual_history(z.read(f"postProcessing/residuals/{start}/solverInfo.dat"), start, stop)
                initial_max = residual[-1].max()
                if grid == "L1":
                    medium_residuals.append(residual)
            elapsed += int(check["segment_elapsed_s"])
            hours = elapsed * int(check["ranks"]) / 3600
            np.testing.assert_allclose(hours, float(check["cumulative_core_hours"]), atol=5.1e-5)
            s = row("sst_"+grid, "accepted", grid, stop, segment, hours)
            np.testing.assert_allclose([s["r_cl"], s["r_cd"]],
                [float(check["cl_tolerance_ratio"]), float(check["cd_tolerance_ratio"])], atol=6e-7)
            np.testing.assert_allclose([s["cl"], s["cd"]], [float(check["cl_final_2000_mean"]),
                float(check["cd_final_2000_mean"])], atol=1e-12, rtol=0)
            checkpoint_stats.append(dict(grid=grid, job=check["job_id"], end=stop, r_cl=s["r_cl"],
                r_cd=s["r_cd"], max_initial_residual=initial_max, cumulative_core_hours=hours))
            end = stop
            segments.append(segment)
        assert s["pass_both"]
        endpoints.append(s)
        packed[grid] = np.concatenate(segments)
    write_rows("highre_endpoints.csv", endpoints)
    write_rows("highre_checkpoints.csv", checkpoint_stats)
    packed.update(extract_matched_controls(args.controls))
    if args.relax04:
        with ZipFile(args.relax04) as z:
            print("0.40 at 25k (R_CL, R_CD):", summarize(read_case(z, 0, 25000))[1])
    np.savez_compressed(DATA/"highre_force_history.npz", **packed)
    np.savez_compressed(DATA/"highre_L1_initial_residuals.npz",
                       columns=np.array(["p", "Ux", "Uy", "k", "omega"]),
                       residuals=np.concatenate(medium_residuals))
    accepted = [r for r in endpoints if r["series"] == "accepted"]
    for name in ("cl", "cd"):
        coarse, medium, fine = [r[name] for r in accepted]
        ratio = (coarse-medium) / (medium-fine)
        p = np.log(ratio)/np.log(1.5)
        extra = (fine-medium)/(ratio-1)
        print(f"{name}: p={p:.6f}; extrapolate={fine+extra:.9f}; fine GCI={125*abs(extra/fine):.7f}%")


if __name__ == "__main__":
    main()
