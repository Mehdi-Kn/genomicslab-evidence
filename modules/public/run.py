"""Generate the 14 public-data companions after the PlantGrowth case study."""

import csv
import subprocess
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from extract import BASE, DATA, r_data, verify

RESULTS = BASE.parents[1] / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"


def read(raw):
    return list(csv.DictReader(raw.decode().splitlines(), delimiter="\t"))


def data(key):
    return read((DATA / f"{key}.tsv").read_bytes())


def report(number, fields, rows, metric, axis, *, labels=None, log=False):
    with (TABLES / f"public{number:02}.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
    values = [float(r[metric]) for r in rows]
    labels = labels or [str(r[0]) for r in rows]
    fig, ax = plt.subplots(
        figsize=(8, max(2.7, 0.35 * len(rows) + 1.35)), layout="constrained"
    )
    if log:
        ax.set_xscale("log")
        ax.scatter(values, labels, color="#146965", s=65)
        ax.set_xlim(min(values) / 2, max(values) * 6)
    else:
        ax.barh(
            labels, values, color=["#146965" if v >= 0 else "#af4726" for v in values]
        )
        ax.axvline(0, color="#253b52", lw=0.8)
        ax.margins(x=0.22)
    for i, value in enumerate(values):
        ax.annotate(
            f"{value:,.9g}",
            (value, i),
            xytext=(5 if value >= 0 else -5, 0),
            textcoords="offset points",
            va="center",
            ha="left" if value >= 0 else "right",
        )
    ax.invert_yaxis()
    ax.set_xlabel(axis, labelpad=9)
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    fig.savefig(FIGURES / f"public{number:02}.png", dpi=180)
    plt.close(fig)


def foundations():
    chicks = subprocess.check_output(
        ["bash", str(BASE / "retention.sh")], input=r_data("ChickWeight")
    )
    report(
        1,
        "diet baseline day21 percent",
        [list(r.values()) for r in read(chicks)],
        3,
        "Chicks measured on day 21 (% of day 0)",
        labels=[f"Diet {i}" for i in range(1, 5)],
    )
    report(
        2,
        "dose_mg OJ VC OJ_minus_VC",
        [list(r.values()) for r in read(r_data("means"))],
        3,
        "Mean length difference (orange juice − ascorbic acid)",
        labels=["0.5 mg", "1 mg", "2 mg"],
    )
    petals = {}
    for row in read(r_data("iris")):
        petals.setdefault(row["Species"], []).append(float(row["Petal.Length"]))
    a, b = petals["versicolor"], petals["virginica"]
    low, high = max(min(a), min(b)), min(max(a), max(b))
    report(
        3,
        "species n min_cm max_cm shared_min_cm shared_max_cm inside",
        [
            [k, len(v), min(v), max(v), low, high, sum(low <= x <= high for x in v)]
            for k, v in petals.items()
        ],
        -1,
        f"Flowers with petal length {low}–{high} cm (inclusive)",
    )
    exact = read((TABLES / "plant_exact.tsv").read_bytes())
    welch = read((TABLES / "plant_welch.tsv").read_bytes())
    rows = []
    for e, w in zip(exact, welch, strict=True):
        if e["contrast"] != w["contrast"] or float(e["difference"]) != float(
            w["difference"]
        ):
            raise ValueError("PlantGrowth estimates disagree")
        rows.append(
            [e["contrast"], e["difference"], e["raw_p"], e["holm_p"], w["holm_p"]]
        )
    report(
        4,
        "contrast difference exact_raw exact_holm welch_holm",
        rows,
        1,
        "Difference in mean dry weight (first group minus second)",
    )


def genomics():
    libs = data("10326076")
    rows = []
    for r in libs:
        estimate = int(r["cells"]) * int(r["reads_per_cell"]) / 1e6
        rows.append(
            [
                r["library"],
                estimate,
                r["million_reads"],
                round(estimate - int(r["million_reads"]), 6),
            ]
        )
    report(
        5,
        "library estimated_M published_M residual_M",
        rows,
        3,
        "Estimated minus published reads (millions)",
    )
    counts = {r["class"]: int(r["count"]) for r in data("9439720")}
    for num, key, classes, unit in [
        (6, "Total small variants", "SNV IN-DEL IN-INS", "alternate alleles"),
        (7, "Total SVs", "DEL DUP mCNV INS INV CPX CTX", "SV loci"),
    ]:
        total = sum(counts[c] for c in classes.split())
        if total != counts[key]:
            raise ValueError(key)
        rows = [
            [c, counts[c], round(100 * counts[c] / total, 4), total, counts[key]]
            for c in classes.split()
        ]
        report(
            num,
            "class count percent computed_total published_total",
            rows,
            1,
            f"Cohort {unit} (log scale)",
            log=True,
        )
    rows = []
    for condition in ["fresh", "frozen"]:
        group = [r for r in libs if condition in r["library"]]
        rows.append(
            [
                condition,
                len(group),
                mean(int(r["genes_median"]) for r in group),
                mean(int(r["reads_per_cell"]) for r in group),
                round(mean(float(r["in_cells_pct"]) for r in group), 2),
            ]
        )
    report(
        9,
        "state libraries mean_of_medians mean_of_depths mean_in_cells_pct",
        rows,
        2,
        "Genes per cell (average of two library medians)",
    )


def drought(records):
    pairs = {(r["target_id"], int(r["day"])) for r in records}
    if len(pairs) != len(records):
        raise ValueError("Duplicate target and day")
    rows = []
    for cutoff in (0.01, 0.05):
        selected = [
            (r["target_id"], int(r["day"]))
            for r in records
            if float(r["adjusted_p"]) < cutoff and abs(float(r["log2fc"])) >= 1
        ]
        for day in (6, 9, 12, 15, None):
            ids = [g for g, d in selected if day is None or day == d]
            rows.append([cutoff, day or "any", len(ids), len(set(ids))])
    return rows


def remaining():
    rows = drought(data("t3"))
    report(
        8,
        "adjusted_p_below day records distinct_targets",
        rows,
        3,
        "Distinct targets passing both filters",
        labels=[
            (
                f"adj. P < {p}   ·   {d} day"
                if d == "any"
                else f"adj. P < {p}   ·   day {d}"
            )
            for p, d, *_ in rows
        ],
    )
    soil = {r["group"]: r for r in data("9082682")}
    rows = []
    for code, name in zip("CGT", ["Cultivated", "Grassland", "Forest"]):
        near, far = [float(soil[code + i]["shannon"]) for i in "12"]
        rows.append([name, near, far, round(far - near, 2)])
    report(
        10, "land near far difference", rows, 3, "Shannon diversity (far minus near)"
    )
    report(
        11,
        "entry year angstrom atoms",
        [list(data(k)[0].values()) for k in ("1CRN", "1EJG", "3NIR")],
        2,
        "Reported diffraction resolution (Å)",
    )
    counts = {r["source"]: int(r["sequences"]) for r in data("10890093")}
    total = counts.pop("narrative")
    report(
        12,
        "land sequences table_sum text_total residual",
        [
            [k, n, sum(counts.values()), total, sum(counts.values()) - total]
            for k, n in counts.items()
        ],
        1,
        "Sequences by land use (Table A1)",
    )
    groups = data("4847172")
    pooled = groups.pop()
    rows = [
        [
            r["group"],
            r["n"],
            r["observed"],
            r["expected"],
            round(float(r["observed"]) - float(r["expected"]), 3),
        ]
        for r in groups
    ]
    rows.append(
        [
            "equal mean",
            sum(int(r[1]) for r in rows),
            *[round(mean(float(r[i]) for r in rows), 5) for i in (2, 3, 4)],
        ]
    )
    rows.append(
        [
            "published total",
            "",
            pooled["observed"],
            pooled["expected"],
            round(float(pooled["observed"]) - float(pooled["expected"]), 3),
        ]
    )
    report(
        13,
        "group n Ho He difference",
        rows,
        4,
        "Observed minus expected heterozygosity",
    )
    counts = {r["class"]: int(r["families"]) for r in data("11096106")}
    total = counts.pop("total")
    report(
        14,
        "category families percent computed_total published_total",
        [
            [k, n, round(100 * n / total, 3), sum(counts.values()), total]
            for k, n in counts.items()
        ],
        2,
        "Share of gene families across 69 genomes (%)",
    )


if __name__ == "__main__":
    verify()
    foundations()
    genomics()
    remaining()
