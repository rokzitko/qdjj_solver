"""Run one low-priority worker at a time; resume verified records after interruption."""

import argparse
import fcntl
import hashlib
import json
import os
import signal
import subprocess
import sys

import psutil

from qdjj_solver import cosh_grid
from qdjj_solver.common.io import fingerprint, json_value, numerical_environment, source_provenance, write_json
from .study import HERE, measure, plan, tasks

NICE = 15
RSS_STOP = 26_000_000_000  # 6 decimal GB headroom below the requested 32 GB
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")


def implementation():
    return dict(solver=source_provenance(),
                scripts={name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                         for name in ("run.py", "study.py")})


def run_worker(task, identity):
    """Supervise the complete process tree, including the parent, during a single solve."""
    parent = psutil.Process()
    request = json.dumps(dict(task=task, implementation=fingerprint(identity["implementation"]),
                              config=identity["input"]))
    command = [sys.executable, "-B", "-m", "convergence.run", "--worker", request]
    child = subprocess.Popen(command, cwd=HERE.parent, stdout=subprocess.PIPE, start_new_session=True,
                             env=dict(os.environ, **dict.fromkeys(THREADS, "1")))
    peak = 0
    try:
        while True:
            total = parent.memory_info().rss
            for process in parent.children(recursive=True):
                try:
                    total += process.memory_info().rss
                except psutil.NoSuchProcess:
                    continue
            peak = max(peak, total)
            if peak >= RSS_STOP:
                raise MemoryError(f"study process tree reached {peak/1e9:.2f} GB")
            try:
                output, _ = child.communicate(timeout=.1)
                break
            except subprocess.TimeoutExpired:
                continue
    finally:
        if child.poll() is None:
            os.killpg(child.pid, signal.SIGKILL)
            child.wait()
    if child.returncode:
        raise RuntimeError(f"worker exit {child.returncode}: {task}")
    row = json.loads(output)
    if row["worker_peak_bytes"]+parent.memory_info().rss >= RSS_STOP:
        raise MemoryError("worker high-water mark exceeded the operating threshold")
    row["sampled_tree_peak_bytes"] = peak
    return row


def load(path, identity):
    if not path.exists():
        return []
    saved = json.loads(path.read_text())
    if saved["identity"] != identity or saved["sha256"] != fingerprint((identity, saved["rows"])):
        raise ValueError(f"{path}: resume needs identical settings, solver, scripts and unmodified data")
    return saved["rows"]


def run(config, profile, gamma, dry_run):
    queue = list(tasks(config, profile, gamma))
    checks = plan(config, profile, gamma)
    dims = checks["dimensions"]
    margin = min(v["margin"] for v in checks["charge_checks"].values())
    print(f"Gamma={gamma}: {len(dims)} QP, {len(queue)-len(dims)} DMRG, "
          f"max dimension {max(dims.values()):,}, min charge margin {margin:.6g}", flush=True)
    if dry_run:
        return
    identity = dict(profile=profile, gamma=gamma, input=config, checks=checks,
                    baths={n: cosh_grid(int(n)//2, **config["bath"]).record() for n in checks["charge_checks"]},
                    implementation=implementation(), environment=numerical_environment(),
                    nice=os.nice(0), rss_stop_bytes=RSS_STOP, threads=dict.fromkeys(THREADS, 1))
    path = HERE/"runs"/profile/f"gamma{gamma}.json"
    rows = load(path, identity)
    for index, task in enumerate(queue):
        if index < len(rows):
            if any(rows[index][k] != v for k, v in task.items()):
                raise ValueError("out-of-order saved records")
            continue
        n = task["levels"]
        row = run_worker(task, identity)
        if (row["hamiltonian_sha256"] != checks["charge_checks"][str(n)]["hamiltonian_sha256"]
                or row["bath_sha256"] != fingerprint(identity["baths"][str(n)])
                or row["nice"] != identity["nice"]):
            raise RuntimeError("worker model, bath or priority differs from the plan")
        rows.append(row)
        write_json(path, dict(identity=identity, rows=rows, sha256=fingerprint((identity, rows))))
        if task["backend"] == "dmrg" or index % 10 == 0 or row["seconds"] > 5 or index+1 == len(queue):
            label = f'chi={task["chi_max"]}' if task["backend"] == "dmrg" else f'K={task["cutoff"]}'
            print(f'  {index+1}/{len(queue)} N={n} {label}: E={row["energy"]:.13f}, '
                  f'r={row["residual"]:.2g}, {row["seconds"]:.3g} s, '
                  f'{row["worker_peak_bytes"]/1e9:.2f} GB', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["quick", "full"], default="quick")
    parser.add_argument("--gamma", type=float)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--report", action="store_true", help="validate and plot after each hybridization")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if os.nice(0) < NICE:
        os.nice(NICE-os.nice(0))
    if args.worker:
        request = json.loads(args.worker)
        if request["implementation"] != fingerprint(implementation()):
            raise RuntimeError("solver or calculation scripts changed during the study")
        row = measure(request["config"], request["task"])
        print(json.dumps(json_value(dict(row, nice=os.nice(0))), allow_nan=False))
        return
    config = json.loads((HERE/"input.json").read_text())
    if config["qp"]["max_memory_gib"] > 21 or max(config[args.profile]["bonds"]) > 192:
        raise ValueError("allocation limits exceed the validated study settings")
    gammas = config["gammas"] if args.profile == "full" else config["gammas"][:1]
    if args.gamma is not None:
        if args.gamma not in config["gammas"]:
            parser.error("gamma must be one of the configured hybridizations")
        gammas = [args.gamma]
    (HERE/"runs").mkdir(exist_ok=True)
    with (HERE/"runs"/"study.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for gamma in gammas:
            run(config, args.profile, gamma, args.dry_run)
            if args.report and not args.dry_run:
                subprocess.run([sys.executable, "-B", "-m", "convergence.report", "--profile", args.profile,
                                "--gamma", str(gamma)], cwd=HERE.parent, check=True,
                               env=dict(os.environ, **dict.fromkeys(THREADS, "1")))


if __name__ == "__main__":
    main()
