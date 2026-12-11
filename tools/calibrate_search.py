"""Tune the climate's parameters on Earth's relief with `kuniumi calibrate`.

Ticket M4-60. A pattern search over the `--set` overrides of
`kuniumi calibrate` (crates/kuniumi-cli/src/calibrate.rs): each parameter of
the configuration (`tools/calibrate_search.json`) moves within its range
(published where a source gives one, otherwise approved by the owner with
the ticket's plan, as its source says), and the objective is the sum of
the squared ratios of the scores of `report.txt` to the thresholds agreed
with the owner, so that the thresholds are met where every ratio is at
most 1.

The search:

1. From the configuration's start values, each round runs every parameter
   one step up and one step down (within its bounds), at most `--jobs` runs
   at a time. If some move lowers the objective, the combination of every
   improving move is run too, and the better of it and the best single move
   is taken; otherwise every step is halved. After `--rounds` rounds, or
   once every step is below a hundredth of its first, the search stops.
2. The pruning: every parameter whose value differs from its default is set
   back to it, one at a time with the others tuned; those whose default
   raises the objective by at most `--prune` (relative, 2 %) and keeps every
   ratio at most 1 are set back together, in the order of their objectives,
   each kept only if the combination stays within both.

A search may tune only some of the configuration's parameters (`--keys`,
ticket M4-62: the others are not set and keep the model's defaults), start
from another's result (`--start` its best.json, with `--step-scale` for
smaller first steps), and `--margin` (below 1) adds to
the objective 100 times the squared excess of each ratio over it, so that a
search on 10,000 cells leaves room for the scores on 40,000 cells, which
differ by a few hundredths of a ratio. The configuration's start values are
the result of ticket M4-60's earlier searches, and the ticket's last search
ran from them with `--margin 0.95 --step-scale 0.5 --rounds 6` (the
ticket's Result).

Runs are cached under `--out`/<cells>/<hash of the parameters>/ (the
report, the images and `params.json`), so that a search resumes where it
stopped. Every run is deterministic (the climate is bit for bit the same on
every platform), and so is the search: its choices depend only on the
reports, ties going to the earlier parameter of the configuration.

Standard library only (D-11). Usage, from the repository root after
`cargo build --release -p kuniumi-cli` (the pinned Python, D-23):

    mise exec -- python tools/calibrate_search.py \\
        --config tools/calibrate_search.json --data data/earth \\
        --out out/M4-60/search

    mise exec -- python tools/calibrate_search.py \\
        --config tools/calibrate_search.json \\
        --score out/M4-60/40k-tuned/report.txt

The first prints each round and ends with the tuned values, their ratios
and the `--set` arguments (also written to `--out`/best.json); the second
prints the ratios of one report.
"""

import argparse
import concurrent.futures
import hashlib
import json
import os
import subprocess
import sys


def read_report(path):
    """The `key = value` lines of a report (the first value of each key)."""
    values = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or " = " not in line:
                continue
            key, _, value = line.partition(" = ")
            values.setdefault(key.strip(), value.strip())
    return values


def ratios(report, thresholds):
    """Each threshold's name and the ratio of its score to it."""
    out = []
    for t in thresholds:
        if "rms" in t:
            score = abs(float(report[t["rms"]]))
        else:
            model = float(report[t["mean"] + "_model_mean_" + t["unit"]])
            observed = float(report[t["mean"] + "_observed_mean_" + t["unit"]])
            score = abs(model - observed)
            if t.get("relative"):
                score /= abs(observed)
        out.append((t["name"], score / t["max"]))
    return out


def objective(report, thresholds):
    """The sum of the squared ratios, plus `MARGIN_WEIGHT` times the
    squared excess of each ratio over its threshold's margin (`--margin`,
    none by default); infinite for a run with warnings."""
    if report is None or report.get("warnings") != "0":
        return float("inf")
    total = 0.0
    for t, (_, r) in zip(thresholds, ratios(report, thresholds)):
        total += r * r
        if "margin" in t and r > t["margin"]:
            total += MARGIN_WEIGHT * (r - t["margin"]) ** 2
    return total


# The weight of a ratio's excess over its margin in the objective.
MARGIN_WEIGHT = 100.0


def largest_ratio(report, thresholds):
    """The largest ratio; infinite for a run with warnings."""
    if report is None or report.get("warnings") != "0":
        return float("inf")
    return max(r for _, r in ratios(report, thresholds))


class Runner:
    """Runs `kuniumi calibrate`, cached by the parameters."""

    def __init__(self, args, keys):
        self.args = args
        self.keys = keys
        self.dir = os.path.join(args.out, str(args.cells))
        os.makedirs(self.dir, exist_ok=True)

    def path(self, values):
        text = json.dumps([[k, values[k]] for k in self.keys])
        return os.path.join(self.dir, hashlib.sha1(text.encode()).hexdigest()[:12])

    def run_one(self, values):
        d = self.path(values)
        report = os.path.join(d, "report.txt")
        if not os.path.exists(report):
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "params.json"), "w", encoding="utf-8") as f:
                json.dump({k: values[k] for k in self.keys}, f, indent=1)
            command = [
                self.args.kuniumi, "calibrate", "--data", self.args.data,
                "--out", d, "--cells", str(self.args.cells),
                "--seed", str(self.args.seed),
            ]
            for k in self.keys:
                command += ["--set", "%s=%r" % (k, values[k])]
            with open(os.path.join(d, "log.txt"), "w", encoding="utf-8") as log:
                done = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
            if done.returncode != 0 or not os.path.exists(report):
                return None
        return read_report(report)

    def run(self, many):
        """The reports of the parameter sets `many`, in their order."""
        with concurrent.futures.ThreadPoolExecutor(self.args.jobs) as pool:
            return list(pool.map(self.run_one, many))


def clip(p, value):
    return round(min(p["max"], max(p["min"], value)), 6)


def search(runner, config, rounds, start, step_scale):
    params = config["parameters"]
    thresholds = config["thresholds"]
    keys = [p["key"] for p in params]
    x = {p["key"]: clip(p, start.get(p["key"], p["start"])) for p in params}
    steps = {p["key"]: p["step"] * step_scale for p in params}
    fx = objective(runner.run([x])[0], thresholds)
    print("start: objective %.4f" % fx, flush=True)
    for r in range(rounds):
        if all(steps[k] < p["step"] * step_scale / 100 for k, p in zip(keys, params)):
            break
        moves = []
        for p in params:
            k = p["key"]
            for sign in (1, -1):
                y = dict(x)
                y[k] = clip(p, x[k] + sign * steps[k])
                if y[k] != x[k]:
                    moves.append((k, y))
        values = [objective(rep, thresholds) for rep in runner.run([y for _, y in moves])]
        best = {}
        for (k, y), fy in zip(moves, values):
            if fy < fx and (k not in best or fy < best[k][1]):
                best[k] = (y[k], fy)
        if not best:
            for k in keys:
                steps[k] /= 2
            print("round %d: no move improves; steps halved" % (r + 1), flush=True)
            continue
        combined = dict(x)
        for k, (value, _) in best.items():
            combined[k] = value
        fc = objective(runner.run([combined])[0], thresholds)
        # The best single move, the earlier parameter on a tie.
        k, (value, fy) = min(best.items(), key=lambda kv: (kv[1][1], keys.index(kv[0])))
        if len(best) > 1 and fc < fy:
            x, fx = combined, fc
            moved = ", ".join(sorted(best, key=keys.index))
        else:
            x = dict(x)
            x[k] = value
            fx = fy
            moved = k
        print("round %d: objective %.4f (%s)" % (r + 1, fx, moved), flush=True)
    return x, fx


def prune(runner, config, x, fx, tolerance):
    """Sets back to their defaults the parameters that do not matter: a
    reset is kept where the objective stays within `tolerance` (relative) of
    the search's and the largest ratio does not rise above 1 (nor above the
    search's, if that was above 1)."""
    params = config["parameters"]
    thresholds = config["thresholds"]
    ceiling = max(1.0, largest_ratio(runner.run([x])[0], thresholds))
    moved = [p for p in params if x[p["key"]] != p["default"]]
    resets = []
    for p in moved:
        y = dict(x)
        y[p["key"]] = p["default"]
        resets.append(y)
    reports = runner.run(resets)
    candidates = sorted(
        (objective(rep, thresholds), i, p)
        for i, (p, rep) in enumerate(zip(moved, reports))
        if objective(rep, thresholds) <= fx * (1 + tolerance)
        and largest_ratio(rep, thresholds) <= ceiling
    )
    pruned = dict(x)
    best = fx
    for _, _, p in candidates:
        y = dict(pruned)
        y[p["key"]] = p["default"]
        rep = runner.run([y])[0]
        fz = objective(rep, thresholds)
        if fz <= fx * (1 + tolerance) and largest_ratio(rep, thresholds) <= ceiling:
            pruned, best = y, fz
            print("pruned %s: objective %.4f" % (p["key"], fz), flush=True)
    return pruned, best


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    a.add_argument("--config", required=True)
    a.add_argument("--data", default="data/earth")
    a.add_argument("--out", default="out/M4-60/search")
    a.add_argument("--kuniumi", default="target/release/kuniumi")
    a.add_argument("--cells", type=int, default=10000)
    a.add_argument("--seed", type=int, default=1)
    a.add_argument("--jobs", type=int, default=12)
    a.add_argument("--rounds", type=int, default=10)
    a.add_argument("--prune", type=float, default=0.02)
    a.add_argument("--start", help="start from the values of this best.json "
                   "(a search's result) instead of the configuration's")
    a.add_argument("--step-scale", type=float, default=1.0,
                   help="the first steps as this share of the configuration's")
    a.add_argument("--margin", type=float,
                   help="penalise every ratio above this (below 1, so that a "
                   "search on 10,000 cells leaves room for 40,000)")
    a.add_argument("--score", help="print the ratios of this report and stop")
    a.add_argument("--keys", help="tune only these parameters of the "
                   "configuration (comma-separated keys); the others are not "
                   "set and keep the model's defaults")
    args = a.parse_args()
    with open(args.config, encoding="utf-8") as f:
        config = json.load(f)
    if args.keys:
        wanted = args.keys.split(",")
        known = [p["key"] for p in config["parameters"]]
        unknown = [k for k in wanted if k not in known]
        if unknown:
            print("unknown keys: %s" % ", ".join(unknown), file=sys.stderr)
            return 2
        config["parameters"] = [p for p in config["parameters"] if p["key"] in wanted]
    if args.margin is not None:
        for t in config["thresholds"]:
            t["margin"] = args.margin
    if args.score:
        report = read_report(args.score)
        for name, r in ratios(report, config["thresholds"]):
            print("%-45s %.3f%s" % (name, r, "" if r <= 1 else "  (above)"))
        print("objective %.4f" % objective(report, config["thresholds"]))
        return 0
    keys = [p["key"] for p in config["parameters"]]
    runner = Runner(args, keys)
    start = {}
    if args.start:
        with open(args.start, encoding="utf-8") as f:
            start = json.load(f)["values"]
    x, fx = search(runner, config, args.rounds, start, args.step_scale)
    x, fx = prune(runner, config, x, fx, args.prune)
    report = runner.run([x])[0]
    print("tuned: objective %.4f, run %s" % (fx, runner.path(x)))
    for name, r in ratios(report, config["thresholds"]):
        print("  %-45s %.3f" % (name, r))
    # Every parameter, so that the line reproduces the tuned run whatever
    # the model's defaults: since ticket M4-61 they are the tuned values of
    # ticket M4-60, and a parameter's `default` is its value before (until
    # then only the parameters that differed from it were printed).
    sets = ["--set %s=%r" % (k, x[k]) for k in keys]
    print(" ".join(sets))
    with open(os.path.join(args.out, "best.json"), "w", encoding="utf-8") as f:
        json.dump({"objective": fx, "values": x, "set": sets}, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
