import csv
import math
import statistics
from pathlib import Path

results = Path(__file__).resolve().parent / "results"
with (results / "exp091-control-robustness.csv").open(encoding="utf-8-sig", newline="") as f:
    rows = list(csv.DictReader(f))
errors = {(int(r["weight_case"]), int(r["iterations"]), int(r["trial"]), r["method"]):
          float(r["error"]) for r in rows}
with (results / "exp091-paired-mse.csv").open("w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["weight_case", "iterations", "comparison", "mean_mse_difference", "approx95_halfwidth"])
    for w in range(4):
        for k in (2, 6, 12, 26):
            for a, b in (("none", "one"), ("one", "fitted")):
                differences = [errors[w, k, t, a] ** 2 - errors[w, k, t, b] ** 2 for t in range(200)]
                writer.writerow([w, k, a + "-" + b, statistics.mean(differences),
                                 1.96 * statistics.stdev(differences) / math.sqrt(len(differences))])
