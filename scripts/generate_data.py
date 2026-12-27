#!/usr/bin/env python3
"""Write a small, deterministic, fictional sequencing-QC teaching table."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
rows = [
    ("C01", "control", 1250000, 93.1), ("C02", "control", 980000, 89.9),
    ("C03", "control", 1400000, 95.4), ("C04", "control", 1110000, 92.0),
    ("C05", "control", 870000, 86.1), ("C06", "control", 1310000, 94.3),
    ("T01", "treated", 1530000, 94.1), ("T02", "treated", 1660000, 96.0),
    ("T03", "treated", 1480000, 93.5), ("T04", "treated", 1720000, 96.4),
    ("T05", "treated", 1450000, 90.7), ("T06", "treated", 1590000, 95.0),
]
path = ROOT / "datasets/synthetic/library_qc.tsv"
path.parent.mkdir(parents=True, exist_ok=True)
with path.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["sample_id", "group", "total_reads", "q30_pct"])
    writer.writerows(rows)
print(path.relative_to(ROOT))
