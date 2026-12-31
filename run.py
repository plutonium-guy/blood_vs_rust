#!/usr/bin/env python3
"""Check parity, then time every variant. Writes results.json and table.md to results/,
or to results/subset/ when --workloads is given."""
import argparse, itertools, json, pathlib, platform, random, statistics, subprocess, sys, time

ROOT = pathlib.Path(__file__).parent
PLAIN = ["c", "cpp", "rust", "blood-wrap"]  # integer overflow wraps (undefined for signed C/C++)
CHECKED = ["rust-checked", "blood"]        # integer overflow traps
LANGS = PLAIN + CHECKED
INPUTS = {"matmul": "512", "wordcount": "inputs/words.txt",
          "json": "inputs/data.json", "nbody": "2048",
          "nqueen": "12", "bintree": "18", "kmer": "3000000", "sieve": "20000000",
          "sort": "1000000", "lcs": "4000", "bfs": "200000"}

ap = argparse.ArgumentParser()
ap.add_argument("--rounds", type=int, default=6, help="processes per variant")
ap.add_argument("--reps", type=int, default=1, help="timed runs per process, after one warm-up")
ap.add_argument("--workloads", nargs="+", choices=INPUTS)
args = ap.parse_args()
INPUTS = {w: INPUTS[w] for w in args.workloads or INPUTS}

jobs = list(itertools.product(INPUTS, ["naive", "opt"], LANGS))
if "json" in INPUTS:
    jobs.append(("json", "tuned", "c"))


def run(job, reps):
    w, v, lang = job
    p = subprocess.run([ROOT / "bin" / lang, w, v, INPUTS[w], str(reps)],
                       cwd=ROOT, capture_output=True, text=True)
    if p.returncode:
        sys.exit(f"{job} failed ({p.returncode}): {p.stderr}")
    lines = p.stdout.split()
    return [int(l[3:]) / 1e6 for l in lines if l.startswith("ns=")], lines[-1]


start = time.time()
expected, samples = {}, {j: [] for j in jobs}
for j in jobs:  # parity gate: no timing is kept unless every output matches
    out = run(j, 0)[1]
    if expected.setdefault(j[0], out) != out:
        sys.exit(f"PARITY FAILURE {j}: {out} != {expected[j[0]]}")
print("parity ok:", expected)

rng = random.Random(1)
for r in range(args.rounds):  # one process at a time, order reshuffled every round
    for j in rng.sample(jobs, len(jobs)):
        samples[j] += run(j, args.reps)[0]
    print(f"round {r + 1}/{args.rounds} {time.time() - start:.0f}s", flush=True)

med = {j: statistics.median(s) for j, s in samples.items()}


def spread(j):  # interquartile range as % of median
    q = statistics.quantiles(samples[j], n=4)
    return 100 * (q[2] - q[0]) / med[j]


L = ["Median ms (interquartile range as % of median).", "",
     "| workload | version | " + " | ".join(LANGS) + " | gap, checks off | gap, checks on |",
     "|---|---|" + "---:|" * (len(LANGS) + 2)]
for w, v in itertools.product(INPUTS, ["naive", "opt"]):
    gaps = [max(g) / min(g) for g in ([med[w, v, l] for l in s] for s in (PLAIN, CHECKED))]
    L.append(f"| {w} | {v} | " + " | ".join(f"{med[w, v, l]:.1f} ({spread((w, v, l)):.1f}%)" for l in LANGS)
             + f" | {gaps[0]:.2f}x | {gaps[1]:.2f}x |")
if "json" in INPUTS:
    L += ["", f"C json `tuned`: {med['json', 'tuned', 'c']:.1f} ms."]
L += ["",
      "Speedup from optimizing, within each language (naive / opt):", "",
      "| workload | " + " | ".join(LANGS) + " |", "|---|" + "---:|" * len(LANGS)]
for w in INPUTS:
    L.append(f"| {w} | " + " | ".join(f"{med[w, 'naive', l] / med[w, 'opt', l]:.1f}x" for l in LANGS) + " |")
table = "\n".join(L) + "\n"
print(table)


def ver(*c):
    return subprocess.run(c, capture_output=True, text=True).stdout.splitlines()[0]


res = ROOT / "results" / ("subset" if args.workloads else "")
res.mkdir(parents=True, exist_ok=True)
(res / "table.md").write_text(table)
(res / "results.json").write_text(json.dumps({
    "host": {"cpu": ver("sysctl", "-n", "machdep.cpu.brand_string"), "os": platform.platform(),
             "clang": ver("clang", "--version"), "rustc": ver("rustc", "--version"),
             "blood": ver(pathlib.Path.home() / ".blood/bin/blood", "--version")},
    "rounds": args.rounds, "reps": args.reps, "outputs": expected,
    "samples_ms": {"/".join(j): s for j, s in samples.items()}}, indent=1))
