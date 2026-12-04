"""Bundle completed Slurm reports and import them into the local project."""

import argparse
import csv
import io
import json
from pathlib import Path, PurePosixPath
import re
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile


REPORT_NAME = re.compile(r"report-([0-9]+)")
MANIFESTS = ("jobs.tsv", "run-manifest.tsv", "manifest.tsv")


def completed_report(files, read, report):
    summary = report / "summary.csv"
    metadata = report / "setup" / "provenance.json"
    if summary not in files:
        return False

    # Low-Re reports include provenance. High-Re runs may finish with a summary alone.
    if metadata in files:
        provenance = json.loads(read(metadata))
        end = int(REPORT_NAME.fullmatch(report.name)[1])
        if int(provenance.get("end_iteration", end)) != end:
            return False
        if provenance.get("exit_code", 0) not in (0, "0"):
            return False
    elif report.name != "report-15000":
        return False

    rows = csv.DictReader(io.StringIO(read(summary).decode("utf-8-sig")))
    return next(rows, None) is not None


def collect(root, bundle):
    selected = {PurePosixPath(name) for name in MANIFESTS if (root / name).is_file()}
    completed = []
    for folder in sorted((root / "reports").glob("*/report-*")):
        if not folder.is_dir() or not REPORT_NAME.fullmatch(folder.name):
            continue
        group = PurePosixPath(folder.relative_to(root).as_posix())
        files = {PurePosixPath(path.relative_to(root).as_posix())
                 for path in folder.rglob("*") if path.is_file()}
        if completed_report(files, lambda key: (root / key).read_bytes(), group):
            selected.update(files)
            completed.append(group)
    if not completed:
        raise SystemExit(f"No completed reports in {root / 'reports'}")
    for name in selected:
        if not (root / name).resolve().is_relative_to(root.resolve()):
            raise ValueError(f"Report path points outside the run directory: {name}")

    bundle.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=bundle.parent, suffix=".part", delete=False) as temporary:
        partial = Path(temporary.name)
    try:
        with ZipFile(partial, "w", compression=ZIP_DEFLATED) as archive:
            for name in sorted(selected):
                archive.write(root / name, name.as_posix())
        partial.replace(bundle)
    finally:
        partial.unlink(missing_ok=True)
    print(f"Collected {len(completed)} completed reports in {bundle}")
    for folder in completed:
        print(folder)


def archive_paths(archive):
    files = set()
    seen = set()
    for name in archive.namelist():
        path = PurePosixPath(name)
        if (path.is_absolute() or name != path.as_posix() or ".." in path.parts
                or "\\" in name or ":" in name or name.casefold() in seen):
            raise ValueError(f"Unsafe or duplicate archive path: {name}")
        report_file = (len(path.parts) >= 4 and path.parts[0] == "reports"
                       and REPORT_NAME.fullmatch(path.parts[2]))
        if name not in MANIFESTS and not report_file:
            raise ValueError(f"Unexpected archive path: {name}")
        files.add(path)
        seen.add(name.casefold())
    return files


def import_bundle(bundle, destination):
    destination = destination.resolve()
    with ZipFile(bundle) as archive:
        damaged = archive.testzip()
        if damaged:
            raise ValueError(f"Archive checksum failed: {damaged}")

        files = archive_paths(archive)
        groups = {PurePosixPath(*path.parts[:3]) for path in files if path.parts[0] == "reports"}
        if not groups or not all(completed_report(files, lambda key: archive.read(key.as_posix()),
                                                   group) for group in groups):
            raise ValueError("Archive contains an incomplete report")

        updates = []
        for path in sorted(files):
            target = destination / path
            if not target.resolve().is_relative_to(destination):
                raise ValueError(f"Target path points outside the destination: {target}")
            if target.exists():
                content = archive.read(path.as_posix())
                existing = target.read_bytes()
                if existing == content:
                    continue
                if path.as_posix() not in MANIFESTS or not content.startswith(existing):
                    raise ValueError(f"Existing report differs: {target}")
            updates.append((path, target))

        for path, target in updates:
            target.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(dir=target.parent, delete=False) as temporary:
                partial = Path(temporary.name)
                temporary.write(archive.read(path.as_posix()))
            try:
                partial.replace(target)
            finally:
                partial.unlink(missing_ok=True)

    print(f"Verified {len(groups)} reports in {destination}; copied {len(updates)} files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    collect_command = commands.add_parser("collect")
    collect_command.add_argument("run_root", type=Path)
    collect_command.add_argument("bundle", type=Path)
    import_command = commands.add_parser("import")
    import_command.add_argument("bundle", type=Path)
    import_command.add_argument("destination", type=Path)
    args = parser.parse_args()
    if args.action == "collect":
        collect(args.run_root, args.bundle)
    else:
        import_bundle(args.bundle, args.destination)


if __name__ == "__main__":
    main()
