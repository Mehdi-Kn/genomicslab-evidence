"""Audit selected numerical claims without fitting the original study models."""

import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "modules/public/data"
TABLES = ROOT / "results/tables"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def classify(measured, target, tolerance):
    return "within" if abs(measured - target) <= tolerance else "outside"


def audit():
    for r in read(DATA / "10326076.tsv"):
        estimate = int(r["cells"]) * int(r["reads_per_cell"])
        yield r["library"], "reads", estimate, int(r["million_reads"]) * 1000000, 500000
    counts = {r["class"]: int(r["count"]) for r in read(DATA / "9439720.tsv")}
    for label, classes, unit in [
        ("Total small variants", "SNV IN-DEL IN-INS", "alleles"),
        ("Total SVs", "DEL DUP mCNV INS INV CPX CTX", "loci"),
    ]:
        yield label, unit, sum(counts[k] for k in classes.split()), counts[label], 0
    drought = read(DATA / "t3.tsv")
    for p in (0.01, 0.05):
        hits = {
            r["target_id"]
            for r in drought
            if abs(float(r["log2fc"])) >= 1 and float(r["adjusted_p"]) < p
        }
        yield f"Drought P < {p}", "genes", len(hits), 12523, 0
    soil = {r["source"]: int(r["sequences"]) for r in read(DATA / "10890093.tsv")}
    text = soil.pop("narrative")
    yield "Soil totals", "sequences", sum(soil.values()), text, 0
    fam = {r["class"]: int(r["families"]) for r in read(DATA / "11096106.tsv")}
    target = fam.pop("total")
    yield "Plant families", "families", sum(fam.values()), target, 0


def main():
    rows = [[k, u, v, t, h, v - t, classify(v, t, h)] for k, u, v, t, h in audit()]
    with (TABLES / "checks.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "claim unit calculated reported tolerance difference status".split()
        )
        writer.writerows(rows)
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    ax.axis("off")
    labels = ["Check", "Calculated", "Reported", "Allowed gap", "Result"]
    cells = [[k, f"{v:,}", f"{t:,}", f"{h:,}", s] for k, u, v, t, h, d, s in rows]
    tab = ax.table(
        cellText=cells,
        colLabels=labels,
        cellLoc="left",
        colLoc="left",
        colWidths=[0.27, 0.20, 0.20, 0.18, 0.15],
        bbox=[0, 0, 1, 0.94],
    )
    tab.auto_set_font_size(False)
    tab.set_fontsize(11)
    for (row, col), cell in tab.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor(
            "#143a50" if not row else "#f0f5f6" if row % 2 else "#e2edef"
        )
        if row == 0:
            cell.set_text_props(color="white", weight="bold")
        elif col == 4:
            cell.set_facecolor(
                "#f9d7bb" if rows[row - 1][-1] == "outside" else "#c7e8db"
            )
    ax.set_title(
        "Do the reported numbers agree with their components?",
        loc="left",
        weight="bold",
        fontsize=15,
    )
    fig.savefig(ROOT / "results/figures/checks.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
