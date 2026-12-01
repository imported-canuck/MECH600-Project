"""Show one line per solver update and ring a terminal bell on completion."""

from pathlib import Path
import subprocess
import sys
import time


TERMINAL_STATES = {"CANCELLED", "FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "DEADLINE", "BOOT_FAIL"}


def scheduler_states(job_ids):
    result = subprocess.run(["sacct", "-X", "-n", "-P", "-j", ",".join(job_ids),
                             "-o", "JobIDRaw,State"], text=True, capture_output=True)
    return dict(line.split("|", 1) for line in result.stdout.splitlines() if "|" in line)


def main():
    run = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    jobs = dict(line.split() for line in (run / "jobs.tsv").read_text().splitlines())
    offsets = dict.fromkeys(jobs, 0)
    shown = {}
    done = {}
    print("Watching the cluster jobs. Ctrl+C stops this display while the jobs keep running.", flush=True)
    next_scheduler_read = 0
    states = {}
    while len(done) < len(jobs):
        if time.monotonic() >= next_scheduler_read:
            states = scheduler_states(jobs.values())
            next_scheduler_read = time.monotonic() + 20
        for task, job_id in jobs.items():
            if task in done:
                continue
            log = run / f"{task}.slurm.log"
            if log.is_file():
                with log.open() as stream:
                    stream.seek(offsets[task])
                    while line := stream.readline():
                        if not line.endswith("\n"):
                            break
                        offsets[task] = stream.tell()
                        if line.startswith("[") and f" {task}] " in line:
                            print(line.rstrip(), flush=True)
            code = run / f"{task}.exit"
            state = states.get(job_id, "").strip().split(" ")[0].rstrip("+")
            if code.is_file():
                done[task] = code.read_text().strip() == "0"
                print(f"\a{task} job {job_id} {'finished' if done[task] else 'failed'}.", flush=True)
            elif state in TERMINAL_STATES:
                done[task] = False
                print(f"\a{task} job {job_id}: {state}.", flush=True)
            elif state and state != shown.get(task):
                shown[task] = state
                print(f"{task} job {job_id}: {state}.", flush=True)
        if len(done) < len(jobs):
            time.sleep(3)
    print("\aAll study jobs finished." if all(done.values()) else "\aStudy ended with errors.", flush=True)
    return 0 if all(done.values()) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\nProgress display stopped.")
