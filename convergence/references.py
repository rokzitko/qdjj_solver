"""Complete the DMRG grid without repeating the timed QP study or changing its records."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
import os
from pathlib import Path

from qdjj_solver.common.io import fingerprint, numerical_environment, write_json
from .study import HERE, tasks


def extra_tasks(config, profile, gamma):
    """Two bond dimensions at each QP bath omitted from the original DMRG ladder."""
    grid = config[profile]
    levels = {t["levels"] for t in tasks(config, profile, gamma) if t["backend"] == "qp"}
    for n in sorted(levels.difference(grid["reference_levels"])):
        # The quick ladder is sized for N <= 6. Its QP grid extends to N = 10.
        for chi in config["full"]["bonds"]:
            yield dict(gamma=gamma, levels=n, backend="dmrg", chi_max=chi, cutoff=None)


def extend(config, profile, gamma, jobs, dry_run):
    from .run import RSS_STOP, THREADS, implementation, load, run_worker

    root = HERE/"runs"/profile
    base = json.loads((root/f"gamma{gamma}.json").read_text())
    identity = base["identity"]
    original = list(tasks(config, profile, gamma))
    if (identity["profile"] != profile or identity["gamma"] != gamma or identity["input"] != config
            or identity["implementation"] != implementation() or identity["environment"] != numerical_environment()
            or identity["nice"] != os.nice(0) or identity["rss_stop_bytes"] != RSS_STOP
            or identity["threads"] != dict.fromkeys(THREADS, 1)
            or base["sha256"] != fingerprint((identity, base["rows"]))
            or len(base["rows"]) != len(original)
            or any(not t.items() <= row.items() for t, row in zip(original, base["rows"], strict=True))):
        raise ValueError(f"Gamma={gamma}: need the intact, complete original run and the same setup")
    queue = list(extra_tasks(config, profile, gamma))
    path = root/"bath"/f"gamma{gamma}.json"
    # The original checksum fixes all baths, solver options, code and environment.
    provenance = dict(base_sha256=base["sha256"], jobs=jobs, gamma=gamma, profile=profile,
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    rows = load(path, provenance)
    if len(rows) > len(queue) or any(not t.items() <= row.items() for t, row in zip(queue, rows, strict=False)):
        raise ValueError("out-of-order saved DMRG records")
    print(f"Gamma={gamma}: {len(queue)-len(rows)} additional DMRG solves remaining", flush=True)
    if dry_run:
        return
    for task in queue[len(rows):]:
        n = str(task["levels"])
        row = run_worker(task, identity)
        if (row["hamiltonian_sha256"] != identity["checks"]["charge_checks"][n]["hamiltonian_sha256"]
                or row["bath_sha256"] != fingerprint(identity["baths"][n])
                or row["nice"] != identity["nice"] or not row["converged"]):
            raise RuntimeError(f"inconsistent or unconverged DMRG reference: {task}")
        rows.append(row)
        write_json(path, dict(identity=provenance, rows=rows, sha256=fingerprint((provenance, rows))))
        print(f"Gamma={gamma} {len(rows)}/{len(queue)} N={n} chi={row['chi_max']}: "
              f"E={row['energy']:.14f}, r={row['residual']:.2g}, {row['seconds']:.3g} s, "
              f"tree {row['sampled_tree_peak_bytes']/1e9:.2f} GB", flush=True)


def main():
    from .run import NICE

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["quick", "full"], default="quick")
    parser.add_argument("--gamma", type=float)
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=1,
                        help="maximum concurrent hybridizations; each worker monitors the entire process tree")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if os.nice(0) < NICE:
        os.nice(NICE-os.nice(0))
    config = json.loads((HERE/"input.json").read_text())
    if max(config["full"]["bonds"]) > 192 or config["dmrg"]["threads"] != 1:
        raise ValueError("use the validated single-threaded DMRG settings")
    gammas = config["gammas"] if args.profile == "full" else config["gammas"][:1]
    if args.gamma is not None:
        if args.gamma not in config["gammas"]:
            parser.error("gamma must be one of the configured hybridizations")
        gammas = [args.gamma]
    with (HERE/"runs"/"study.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        # Threads only supervise isolated low-priority processes, one per hybridization.
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(extend, config, args.profile, g, args.jobs, args.dry_run) for g in gammas]
            for future in futures:
                future.result()


if __name__ == "__main__":
    main()
