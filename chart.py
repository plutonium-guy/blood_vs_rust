#!/usr/bin/env python3
"""Draw results/chart.svg from results/results.json."""
import json, pathlib, statistics

res = pathlib.Path(__file__).parent / "results"
data = json.loads((res / "results.json").read_text())["samples_ms"]
med = {k: statistics.median(v) for k, v in data.items()}
WORK = {"matmul": "Matrix multiply", "wordcount": "Word count", "json": "JSON scan", "nbody": "N-body",
        "nqueen": "N-queens", "bintree": "Binary trees", "kmer": "K-mer count", "sieve": "Prime sieve",
        "sort": "Sort", "lcs": "Longest common subsequence", "bfs": "Breadth-first search"}
WORK = {w: t for w, t in WORK.items() if f"{w}/naive/c" in med}
LANG = {"c": "C", "cpp": "C++", "rust": "Rust", "blood-wrap": "Blood (no checks)",
        "rust-checked": "Rust (checks)", "blood": "Blood"}
SERIES = [("naive", "Naive", "#257de0"), ("opt", "Optimized", "#f47230")]
PW, PH, LEFT, BAR = 440, 230, 124, 12
o = []


def text(x, y, s, size=12, fill="#191919", extra=""):
    o.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" {extra}>{s}</text>')


text(24, 32, "Optimizing usually changed run time more than language did", 18, extra='font-weight="600"')
text(24, 52, "Median ms per run, lower is better. Each panel has its own scale. Apple M2 Max, one thread. Checks: traps on integer overflow.", fill="#666666")
for i, (_, name, col) in enumerate(SERIES):
    o.append(f'<rect x="{24 + i * 80}" y="66" width="12" height="12" rx="2" fill="{col}"/>')
    text(41 + i * 80, 76, name)
for p, (w, title) in enumerate(WORK.items()):
    x0, y0 = 24 + (p % 2) * (PW + 24), 96 + (p // 2) * (PH + 16)
    top = max(med[f"{w}/{v}/{l}"] for v, _, _ in SERIES for l in LANG)
    text(x0, y0 + 16, title, 14, extra='font-weight="600"')
    for r, (l, name) in enumerate(LANG.items()):
        y = y0 + 28 + r * 33
        text(x0 + LEFT - 8, y + 17, name, extra='text-anchor="end"')
        for s, (v, vn, col) in enumerate(SERIES):
            ms = med[f"{w}/{v}/{l}"]
            bw, by = ms / top * (PW - LEFT - 48), y + s * (BAR + 2)
            o.append(f'<path d="M{x0 + LEFT} {by}h{bw - 4:.1f}q4 0 4 4v{BAR - 8}q0 4 -4 4h-{bw - 4:.1f}z" '
                     f'fill="{col}"><title>{title}, {name}, {vn}: {ms:.1f} ms</title></path>')
            text(x0 + LEFT + bw + 5, by + 10, f"{ms:.0f}" if ms >= 100 else f"{ms:.1f}", 11, "#666666")
    o.append(f'<path d="M{x0 + LEFT} {y0 + 24}v198" stroke="#c8c8c8"/>')
W, H = 24 * 3 + PW * 2, 96 + (len(WORK) + 1) // 2 * (PH + 16) + 8
(res / "chart.svg").write_text(
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    f'font-family="system-ui, sans-serif"><rect width="{W}" height="{H}" fill="#ffffff"/>' + "".join(o) + "</svg>\n")
