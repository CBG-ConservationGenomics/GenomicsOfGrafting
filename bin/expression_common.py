#!/usr/bin/env python3
"""Shared readers for the graft-junction expression workflow."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path


CATALOG_FIELDS = (
    "study_id",
    "citation",
    "use",
    "priority",
    "sampling",
    "species_binomials",
    "combinations",
    "timepoints",
    "accessions",
    "library",
    "notes",
)
USES = {"rna-seq", "near", "array", "review", "no"}
TARGET_FIELDS = (
    "Orthogroup",
    "gene",
    "species_id",
    "binomial",
    "locus_id",
    "protein_id",
    "sequence_id",
)


def read_tsv(path: str | Path | None) -> list[dict]:
    if path is None:
        return []
    file = Path(path)
    if not file.is_file() or file.stat().st_size == 0:
        return []
    with file.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        return []
    if rows[0] and set(rows[0]) == {""}:
        return []
    first = next(iter(rows[0]))
    if first and first.startswith("#"):
        return []
    return rows


def write_tsv(path: str | Path, rows: list[dict], fields: tuple[str, ...] | list[str]) -> None:
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def load_species(path: str | Path) -> list[dict]:
    """Species entries from conf/species.yaml. Comments are ignored."""
    species = []
    current = None
    for line in Path(path).read_text().splitlines():
        text = line.split("#", 1)[0].strip()
        if text.startswith("- id:"):
            if current:
                species.append(current)
            current = {"id": text.split(":", 1)[1].strip().strip("\"'")}
        elif current is not None and ":" in text:
            key, value = text.split(":", 1)
            current[key.strip()] = value.strip().strip("\"'")
    if current:
        species.append(current)
    return species


def binomial(entry: dict) -> str:
    return f"{entry.get('genus', '').strip()} {entry.get('species', '').strip()}".strip()


def species_index(entries: list[dict]) -> dict[str, str]:
    """Map a lower-case binomial to the species id."""
    index = {}
    for entry in entries:
        name = binomial(entry).lower()
        if name and entry.get("id"):
            index[name] = entry["id"]
    return index


def split_binomials(value: str) -> list[str]:
    return [part.strip() for part in (value or "").split(";") if part.strip()]


def locus_key(value: str) -> str:
    """Comparable locus token. Isoform suffixes such as .1 and .2.1 are removed."""
    token = (value or "").strip()
    if not token:
        return ""
    if "|" in token:
        token = token.split("|")[-1]
    token = token.split()[0]
    match = re.match(
        r"^(Solyc\d+g\d+|AT[1-5MC]G\d+|Niben\d+Scf\w+g\d+|(?:XP|NP|WP|YP)_\d+)",
        token,
        flags=re.I,
    )
    if match:
        return match.group(1).upper()
    return re.sub(r"\.\d+$", "", token).upper()


def _betacf(a: float, b: float, x: float) -> float:
    am = bm = az = 1.0
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    bz = 1.0 - qab * x / qap
    for m in range(1, 201):
        em = float(m)
        tem = em + em
        d = em * (b - em) * x / ((qam + tem) * (a + tem))
        ap = az + d * am
        bp = bz + d * bm
        d = -(a + em) * (qab + em) * x / ((a + tem) * (qap + tem))
        app = ap + d * az
        bpp = bp + d * bz
        am = ap / bpp
        bm = bp / bpp
        az = app / bpp
        bz = 1.0
        if abs(az - am) < 3e-12 * abs(az):
            return az
    return az


def regularized_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_beta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log(1.0 - x) - log_beta)
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def student_t_two_sided(t_stat: float, df: float) -> float:
    """Two-sided Student's t p-value."""
    if df <= 0 or math.isnan(t_stat):
        return 1.0
    x = df / (df + t_stat * t_stat)
    return min(1.0, max(0.0, regularized_beta(df / 2.0, 0.5, x)))


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    count = len(pvalues)
    if count == 0:
        return []
    order = sorted(range(count), key=lambda index: pvalues[index])
    adjusted = [1.0] * count
    running = 1.0
    for rank in range(count, 0, -1):
        index = order[rank - 1]
        value = pvalues[index] * count / rank
        running = min(running, value)
        adjusted[index] = min(1.0, running)
    return adjusted


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def variance(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    center = mean(values)
    return sum((value - center) ** 2 for value in values) / (len(values) - 1)


def welch(left: list[float], right: list[float]) -> tuple[float, float]:
    """Difference of means (right minus left) and a two-sided Welch p-value."""
    if len(left) < 2 or len(right) < 2:
        return mean(right) - mean(left), 1.0
    mean_left = mean(left)
    mean_right = mean(right)
    var_left = variance(left)
    var_right = variance(right)
    if var_left == 0.0 and var_right == 0.0:
        return mean_right - mean_left, (0.0 if mean_left != mean_right else 1.0)
    se = math.sqrt(var_left / len(left) + var_right / len(right))
    if se == 0.0:
        return mean_right - mean_left, (0.0 if mean_left != mean_right else 1.0)
    t_stat = (mean_right - mean_left) / se
    denominator = 0.0
    if var_left > 0.0:
        denominator += (var_left / len(left)) ** 2 / (len(left) - 1)
    if var_right > 0.0:
        denominator += (var_right / len(right)) ** 2 / (len(right) - 1)
    degrees = (var_left / len(left) + var_right / len(right)) ** 2 / denominator if denominator else 1.0
    return mean_right - mean_left, student_t_two_sided(t_stat, degrees)
