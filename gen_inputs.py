#!/usr/bin/env python3
"""Write deterministic benchmark inputs to inputs/."""
import json, pathlib, random

out = pathlib.Path(__file__).parent / "inputs"
out.mkdir(exist_ok=True)

rng = random.Random(42)
letters = "abcdefghijklmnopqrstuvwxyz"
vocab = sorted({"".join(rng.choices(letters, k=rng.randint(2, 12))) for _ in range(50_000)})
rng.shuffle(vocab)
weights = [1 / (i + 1) for i in range(len(vocab))]
words = rng.choices(vocab, weights, k=2_000_000)
(out / "words.txt").write_text(
    "\n".join(" ".join(words[i:i + 12]) for i in range(0, len(words), 12)) + "\n")

notes = ["plain note", 'say "hi"', "path C:\\tmp", "", "two\nlines"]
rows = [{"id": i, "name": rng.choice(vocab), "score": rng.randint(-10**6, 10**6),
         "active": rng.random() < 0.5, "parent": None,
         "tags": rng.sample(vocab, rng.randint(0, 4)), "note": rng.choice(notes),
         "pos": {"x": rng.randint(-999, 999), "y": rng.randint(-999, 999)}}
        for i in range(150_000)]
(out / "data.json").write_text(json.dumps(rows))
