"""Build the common refinement mesh and run the two existing low-Re setups."""

import argparse
from datetime import datetime
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import patch

import study
from analysis import surface
from foam.dictionaries import write_case


SOURCE = Path(__file__).resolve().parent
MODELS = ("SST", "SST-LM")
MILESTONES = (7000, 12000)
ITERATION_LINE = re.compile(r"^Time = (\d+)\s*$")
RUN_LOGGED = study.run_logged


def progress(name, message):
    print(f"[{datetime.now():%H:%M:%S} {name}] {message}", flush=True)


def baseline(model):
    return json.loads((SOURCE / "baseline" / f"{model}.json").read_text())


def mesh_fingerprint(poly_mesh):
    digest = hashlib.sha256()
    for name in ("points", "faces", "owner", "neighbour", "boundary"):
        digest.update(name.encode())
        with (poly_mesh / name).open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
    return digest.hexdigest()


def prepare_mesh(run, work):
    spec = baseline("SST")
    shared = run / "checked-mesh"
    shared.mkdir()
    progress("mesh", "Generating the targeted C-grid.")
    write_case(work, spec, flavor=spec["flavor"], nprocs=spec["nprocs"],
               end_time=spec["iterations"], write_interval=spec["write_interval"])
    mesh_command = [sys.executable, str(SOURCE / "mesh" / "generate.py"),
                    "--chord", str(spec["chord"]), "--radius", str(spec["radius"]),
                    "--alpha", str(spec["alpha"]), "--level", spec["level"],
                    "--wall", spec["wall_treatment"], "--transition", "--bubble-refinement",
                    "--backend", spec["mesh_backend"], "--output", "airfoil.msh",
                    "--metadata", "mesh.json"]
    environment = dict(os.environ, FOAM_FILEHANDLER="uncollated")
    try:
        RUN_LOGGED(mesh_command, work, "log.mesh", environment)
        RUN_LOGGED(["gmshToFoam", "airfoil.msh"], work, "log.gmshToFoam", environment)
        poly_mesh = work / "constant" / "polyMesh"
        study.set_patches(poly_mesh / "boundary")
        audit = study.check_imported_mesh(work, environment)
        target = shared / "polyMesh"
        shutil.copytree(poly_mesh, target, ignore=shutil.ignore_patterns("sets"))
        study.save_json(shared / "status.json", {
            "mesh_checked": True,
            "mesh_geometry_audit": audit,
            "sha256": mesh_fingerprint(target),
        })
        cells = json.loads((work / "mesh.json").read_text())["cells"]
        progress("mesh", f"Validated {cells:,} cells. Extended audit {audit}.")
    finally:
        for name in ("mesh.json", "log.mesh", "log.gmshToFoam", "log.checkMesh.basic", "log.checkMesh"):
            if (work / name).is_file():
                shutil.copyfile(work / name, shared / name)


def stream_solver(model, stage_start, stage_end, interval, command, case, name, environment):
    """Echo a completed SIMPLE iteration only after the next one begins."""
    stage = "startup" if name == "log.warmup" else "final schemes"
    progress(model, f"Starting {stage} through iteration {stage_end:,}.")
    current = None
    log_path = case / name
    with log_path.open("a", encoding="utf-8", buffering=1) as log:
        log.write(f"\n# {' '.join(command)}\n")
        with subprocess.Popen(command, cwd=case, env=environment, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, errors="replace") as solver:
            for line in solver.stdout:
                log.write(line)
                match = ITERATION_LINE.fullmatch(line)
                if not match:
                    continue
                if current is not None and current > stage_start and current % interval == 0:
                    progress(model, f"Completed iteration {current:,}/{MILESTONES[-1]:,}.")
                current = int(match[1])
            code = solver.wait()
    if code:
        raise RuntimeError(f"Solver exited with code {code}. See {log_path.resolve()}.")
    if current != stage_end:
        raise RuntimeError(f"Solver stopped at {current}. Expected {stage_end}. See {log_path.resolve()}.")
    progress(model, f"Completed iteration {stage_end:,}/{MILESTONES[-1]:,}.")


def report(case, output, iteration, spec):
    report_dir = output / f"report-{iteration}"
    report_dir.mkdir()
    checkpoints = [iteration - offset * spec["write_interval"] for offset in (2, 1, 0)]
    incomplete = [str(step) for step in checkpoints if not (case / str(step) / "p").is_file()]
    if incomplete:
        subprocess.run(["reconstructPar", "-case", str(case), "-time", ",".join(incomplete),
                        "-fields", "(p yPlus wallShearStress)"], check=True)
    history = []
    for step in checkpoints:
        with patch.object(surface, "latest_time", return_value=case / str(step)):
            rows, _ = surface.surface_rows(case, spec)
        metrics = surface.surface_metrics(rows, spec["wall_treatment"])
        history.append({"iteration": step, **{
            key: metrics.get(key) for key in ("x_sep_over_c", "x_reatt_over_c", "y_plus_max_upper",
                                               "upper_separation_intervals")
        }})
    with (report_dir / "reattachment-history.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=history[0].keys())
        writer.writeheader()
        writer.writerows(history)
    subprocess.run([sys.executable, str(SOURCE / "analysis" / "analyze.py"), str(case),
                    "--out", str(report_dir), "--plots"], check=True)
    with (report_dir / "summary.csv").open(newline="") as stream:
        summary = next(csv.DictReader(stream))
    locations = [row["x_reatt_over_c"] for row in history]
    span = (max(locations) - min(locations)) * spec["chord"] * 1000 if all(
        location is not None for location in locations) else None
    span_text = f"{span:.3f} mm" if span is not None else "undetermined"
    progress(output.name, f"Checkpoint {iteration:,}: x_s/c={summary.get('x_sep_over_c') or 'none'}, "
             f"x_r/c={summary.get('x_reatt_over_c') or 'none'}, last three x_r span {span_text}, "
             f"force plateau {summary.get('force_plateau', 'undetermined')}.")
    for step in checkpoints[:-1]:
        shutil.rmtree(case / str(step))


def solve(run, work, model, interval):
    output = run / model
    output.mkdir()
    shared = run / "checked-mesh"
    spec = baseline(model)
    case = work / spec["id"]
    case.mkdir()
    status = json.loads((shared / "status.json").read_text())
    if status.get("mesh_checked") is not True:
        raise RuntimeError("The common mesh must be imported and checked first.")
    write_case(case, spec, flavor=spec["flavor"], nprocs=spec["nprocs"],
               end_time=MILESTONES[-1], write_interval=spec["write_interval"])
    copied = case / "constant" / "polyMesh"
    shutil.copytree(shared / "polyMesh", copied)
    if mesh_fingerprint(copied) != status["sha256"]:
        raise RuntimeError("The case mesh does not match the checked common mesh.")
    progress(model, f"Using checked shared mesh SHA-256 {status['sha256'][:16]}.")
    for name in ("mesh.json", "log.checkMesh", "log.checkMesh.basic"):
        shutil.copyfile(shared / name, case / name)
    # Logs live in cluster home so that they are visible while the solver runs.
    for name in ("log.warmup", "log.solve"):
        (case / name).symlink_to(output / name)
    study.save_json(case / "run-status.json", status)
    spec.update(refinement="suction_side_bubble_streamwise")

    for milestone in MILESTONES:
        resume = milestone != MILESTONES[0]
        spec["iterations"] = milestone

        def run_logged(command, case, name, env):
            if name in {"log.warmup", "log.solve"}:
                if name == "log.warmup":
                    start, end = 0, spec["warmup"]
                else:
                    start, end = (MILESTONES[0] if resume else spec["warmup"]), milestone
                stream_solver(model, start, end, interval, command, case, name, env)
            else:
                RUN_LOGGED(command, case, name, env)

        study.run_logged = run_logged
        study.run_case(case, spec, SimpleNamespace(resume=resume, mesh_only=False, launcher="mpirun", mpi_type=None))
        progress(model, f"Analyzing the {milestone:,}-iteration checkpoint.")
        report(case, output, milestone, spec)

    final_files = ["0", "constant", "system", "postProcessing", "case.json", "mesh.json",
                   "run-status.json", "airfoil.foam", *map(str, MILESTONES)]
    archive = output / "case.tar.gz"
    partial = archive.with_suffix(".gz.part")
    subprocess.run(["tar", "-czf", str(partial), "-C", str(case), *final_files], check=True)
    subprocess.run(["tar", "-tzf", str(partial)], stdout=subprocess.DEVNULL, check=True)
    partial.replace(archive)
    progress(model, f"DONE. Solver and reports complete. Case archive: {archive}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("prep", *MODELS))
    parser.add_argument("run", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--progress-every", type=int, default=250)
    args = parser.parse_args()
    if args.progress_every < 1:
        parser.error("--progress-every must be positive")
    if args.task == "prep":
        prepare_mesh(args.run, args.work)
    else:
        solve(args.run, args.work, args.task, args.progress_every)


if __name__ == "__main__":
    main()
