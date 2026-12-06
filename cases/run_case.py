"""Reproduce the low-Re and supplemental high-Re OpenCFD v2312 runs."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess


ROOT = Path(__file__).resolve().parent
CASES = json.loads((ROOT / "matrix.json").read_text())


def set_entry(path, key, value):
    text, count = re.subn(rf"^({key}\s+)[^;]+;", rf"\g<1>{value};",
                          path.read_text(), flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"Expected one top-level {key} entry in {path}")
    path.write_text(text)


def configure_stage(case, spec, start, end):
    system = case / "system"
    if "case" in spec:  # Low-Re cases have two convection dictionaries.
        scheme = "startup" if start == 0 else "final"
        shutil.copyfile(system / f"fvSchemes.{scheme}", system / "fvSchemes")
    control = system / "controlDict"
    set_entry(control, "startTime", start)
    set_entry(control, "endTime", end)


def prepare(name, case):
    spec = CASES[name]
    if case.exists():
        raise FileExistsError(f"Choose a new work directory: {case}")
    shutil.copytree(ROOT / "inputs" / spec["inputs"], case)
    shutil.copyfile(ROOT / "meshes" / spec["mesh"], case / "system/blockMeshDict")
    if "solution_override" in spec:
        shutil.copyfile(ROOT / "overrides" / spec["solution_override"], case / "system/fvSolution")
    set_entry(case / "system/decomposeParDict", "numberOfSubdomains", spec["ranks"])
    if "case" in spec:
        for filename, record in (("case.json", spec["case"]), ("mesh.json", spec["mesh_info"])):
            (case / filename).write_text(json.dumps(record, indent=2) + "\n")
    configure_stage(case, spec, 0, spec["stages"][0])
    (case / "recipe.txt").write_text(name + "\n")


def run_logged(case, log, *command):
    print(f"[{case.name}] {' '.join(command)} -> {log}", flush=True)
    with (case / log).open("w") as out:
        subprocess.run(command, cwd=case, stdout=out, stderr=subprocess.STDOUT, check=True)


def solve(case, through):
    name = (case / "recipe.txt").read_text().strip()
    spec = CASES[name]
    stages, ranks = spec["stages"], spec["ranks"]
    through = stages[-1] if through is None else through
    if through not in stages:
        raise ValueError(f"Select an archived stage endpoint from {stages}")
    if int(os.environ.get("SLURM_NTASKS", ranks)) < ranks:
        raise ValueError(f"Request at least {ranks} MPI tasks for {name}")
    os.environ.update(FOAM_FILEHANDLER="uncollated", OMP_NUM_THREADS="1")
    state = case / "completed-stage.txt"
    start = int(state.read_text()) if state.exists() else 0
    if start >= through:
        print(f"{name} has already completed iteration {start}.")
        return
    if (case / "running-stage.txt").exists():
        raise RuntimeError(f"Incomplete previous stage in {case}. Inspect its logs; use a fresh directory for an automatic rerun.")
    if start == 0:
        run_logged(case, "log.blockMesh", "blockMesh")
        run_logged(case, "log.checkMesh.basic", "checkMesh", "-allTopology")
        run_logged(case, "log.checkMesh", "checkMesh", "-allTopology", "-allGeometry")
        grid = (case / "log.checkMesh").read_text()
        findings = re.findall(r"^\s*\*\*\*\s*(.+)", grid, flags=re.MULTILINE)
        allowed = ("High aspect ratio cells found", "Cells with small determinant", "Concave cells (using face planes) found")
        if ("Cell volumes OK" not in grid or not re.search(r"Mesh has\s+2\s+solution", grid)
                or "Face angle check failed" in grid or any(not f.startswith(allowed) for f in findings)):
            raise RuntimeError(f"Unexpected mesh check result. Inspect {case / 'log.checkMesh'}.")
    low = "case" in spec
    for end in stages:
        if not start < end <= through:
            continue
        marker = case / "running-stage.txt"
        marker.write_text(f"{start} {end}\n")
        configure_stage(case, spec, start, end)
        if not low or start == 0:
            run_logged(case, f"log.decompose.{start}", "decomposePar", "-force", "-time", str(start))
        log = ("log.warmup" if start == 0 else "log.solve") if low else f"log.solve.{start}-{end}"
        run_logged(case, log, "mpirun", "-np", str(ranks), "simpleFoam", "-parallel")
        if not all((case / f"processor{i}" / str(end) / "U").is_file() for i in range(ranks)):
            raise RuntimeError(f"The solver exited without writing iteration {end} on every rank.")
        if not low or end == stages[-1]:
            times = "10000,11000,12000" if low else str(end)
            run_logged(case, f"log.reconstruct.{end}", "reconstructPar", "-time", times)
        state.write_text(f"{end}\n")
        marker.unlink()
        start = end
    if start == stages[-1]:
        (case / "airfoil.foam").touch()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="show case IDs, ranks and stage endpoints")
    for action in ("prepare", "run", "solve"):
        sub = commands.add_parser(action)
        if action != "solve":
            sub.add_argument("name", choices=sorted(CASES), metavar="CASE")
        sub.add_argument("directory", type=Path)
        if action != "prepare":
            sub.add_argument("--through", type=int, help="stop at this stage endpoint")
    args = parser.parse_args()
    if args.command == "list":
        for name, spec in CASES.items():
            print(f"{name:20s}  {spec['ranks']} ranks   {spec['stages']}")
        return
    case = args.directory.resolve()
    if args.command != "solve":
        prepare(args.name, case)
    if args.command != "prepare":
        solve(case, args.through)


if __name__ == "__main__":
    main()
