"""Read public data from local R in memory. Compare exact label tests with Welch results."""
import csv
import io
import itertools
import subprocess
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/tables"


def plants():
    stream = subprocess.check_output(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"),
                                      "--stream"], text=True)
    groups = {k: [] for k in ["ctrl", "trt1", "trt2"]}
    for r in csv.DictReader(io.StringIO(stream), delimiter="\t"):
        groups[r["group"]].append(round(100 * float(r["weight"])))
    if any(len(x) != 10 for x in groups.values()):
        raise ValueError("Expected ten observations per group")
    return groups


def exact(a, b):
    """Equal group sizes, integer hundredths, every subset of observation indices."""
    if not a or len(a) != len(b):
        raise ValueError("Require two equally sized nonempty groups")
    total, observed = sum(a+b), sum(b)-sum(a)
    extreme = count = 0
    for subset in itertools.combinations(a+b, len(a)):
        count += 1
        extreme += abs(2*sum(subset)-total) >= abs(observed)
    return extreme, count


def holm(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    adjusted = [0.] * len(order)
    floor = 0.
    for i, index in enumerate(order):
        floor = min(1., max(floor, (len(order)-i)*values[index]))
        adjusted[index] = floor
    return adjusted


if __name__ == "__main__":
    data = plants()
    OUT.mkdir(exist_ok=True, parents=True)
    rows = []
    for a, b in itertools.combinations(data, 2):
        k, n = exact(data[a], data[b])
        diff = (mean(data[b])-mean(data[a]))/100
        rows.append([b+"-"+a, f"{diff:.3f}", k, n, k/n])
    with (OUT / "plant_exact.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["contrast", "difference", "extreme", "assignments", "raw_p", "holm_p"])
        for row, p in zip(rows, holm([r[-1] for r in rows])):
            writer.writerow([*row[:-1], f"{row[-1]:.8f}", f"{p:.8f}"])
            print(row[0], "difference", row[1], "exact P", round(row[-1], 6))
