#!/usr/bin/env python3
"""Compare characterized-gene time courses across species.

Each series stays inside one study, one species, one control class, and one
sampled side. The value at a measured hour is the mean log2(CPM + 1) of the
replicates, then a z-score across that series. Spearman correlation uses only
hours both series measured. A hour the other series measured can be filled by
a straight line between neighboring samples when those samples are at most
--max-gap hours apart. That fill-in is drawn and is not part of the
correlation. Nothing is added before the first sample or after the last.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

from expression_common import locus_key, read_tsv, write_tsv
from expression_heatmap import load_counts, log2_cpm
from expression_network import spearman
from write_summary_pages import esc, page, refresh_report_nav


MAX_GAP_HOURS = 48.0
MIN_SHARED = 3
UNIT_HOURS = {
    "h": 1.0,
    "hr": 1.0,
    "hrs": 1.0,
    "hour": 1.0,
    "hours": 1.0,
    "hag": 1.0,
    "d": 24.0,
    "day": 24.0,
    "days": 24.0,
    "dag": 24.0,
}
PROFILE_FIELDS = (
    "orthogroup",
    "gene",
    "locus_id",
    "species_id",
    "study_id",
    "control_class",
    "sampled_side",
    "hour",
    "log2_cpm",
    "z",
    "n_replicates",
)
COMPARISON_FIELDS = (
    "orthogroup",
    "gene_a",
    "locus_a",
    "species_a",
    "study_a",
    "gene_b",
    "locus_b",
    "species_b",
    "study_b",
    "control_class",
    "sampled_side",
    "shared_hours",
    "n_shared",
    "spearman",
    "peak_hour_a",
    "peak_hour_b",
    "interpolated_a",
    "interpolated_b",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--plan", default="")
    parser.add_argument("--max-gap", type=float, default=MAX_GAP_HOURS)
    parser.add_argument("--min-shared", type=int, default=MIN_SHARED)
    parser.add_argument("--out", required=True)
    parser.add_argument("--profiles", default="")
    parser.add_argument("--comparisons", default="")
    parser.add_argument("--report-dir", default="")
    return parser.parse_args()


def to_hours(value: str, unit: str) -> float | None:
    """Clock time in hours after grafting. A range or an unknown unit is skipped."""
    text = (value or "").strip()
    kind = (unit or "").strip().lower().rstrip(".")
    if not text or not kind:
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    if number < 0 or math.isnan(number):
        return None
    factor = UNIT_HOURS.get(kind)
    if factor is None:
        return None
    return round(number * factor, 4)


def format_hour(hour: float) -> str:
    if abs(hour - round(hour)) < 1e-6:
        return str(int(round(hour)))
    return f"{hour:.2f}".rstrip("0").rstrip(".")


def _zscores(values: list[float]) -> list[float]:
    if not values:
        return []
    mean = sum(values) / len(values)
    variance = sum((value - mean) ** 2 for value in values) / len(values)
    spread = math.sqrt(variance)
    if spread == 0:
        return [0.0 for _value in values]
    return [(value - mean) / spread for value in values]


def interpolated_z(measured: list[tuple[float, float]], hour: float, max_gap: float) -> float | None:
    """Linear z-score between the neighboring measured hours, inside max_gap."""
    earlier = [item for item in measured if item[0] < hour]
    later = [item for item in measured if item[0] > hour]
    if not earlier or not later:
        return None
    left = max(earlier, key=lambda item: item[0])
    right = min(later, key=lambda item: item[0])
    span = right[0] - left[0]
    if span <= 0 or span > max_gap:
        return None
    fraction = (hour - left[0]) / span
    return left[1] + fraction * (right[1] - left[1])


def _control(row: dict) -> str:
    named = (row.get("control_class") or "").strip()
    if named:
        return named
    return (row.get("condition") or "").strip()


def profiles_from(
    counts: dict[str, dict[str, float]],
    samples: list[str],
    sheet: list[dict],
    targets: list[dict],
) -> list[dict]:
    by_sample = {row.get("sample") or "": row for row in sheet}
    by_locus: dict[str, dict] = {}
    for target in targets:
        key = locus_key(target.get("locus_id") or "")
        if key and key not in by_locus:
            by_locus[key] = target
    libraries = []
    for sample in samples:
        libraries.append(sum(row.get(sample, 0.0) for row in counts.values()))
    buckets: dict[tuple, dict[float, list[float]]] = defaultdict(lambda: defaultdict(list))
    partners: dict[tuple, dict[str, list[str]]] = {}
    for sample, library in zip(samples, libraries):
        meta = by_sample.get(sample)
        if meta is None or library <= 0:
            continue
        hour = to_hours(meta.get("time_value") or "", meta.get("time_unit") or "")
        if hour is None:
            continue
        study = (meta.get("study_id") or "").strip()
        species = (meta.get("species_id") or "").strip()
        if not study or not species:
            continue
        control = _control(meta)
        side = (meta.get("sampled_side") or "").strip()
        for locus, target in by_locus.items():
            if (target.get("species_id") or "").strip() != species:
                continue
            if locus not in counts:
                continue
            value = log2_cpm(counts[locus].get(sample, 0.0), library)
            if value is None:
                continue
            key = (target.get("Orthogroup") or "", locus, study, species, control, side)
            buckets[key][hour].append(value)
            info = partners.setdefault(key, {"scion": [], "rootstock": []})
            for field in ("scion", "rootstock"):
                name = (meta.get(field) or "").strip()
                if name and name not in info[field]:
                    info[field].append(name)
    built = []
    for (orthogroup, locus, study, species, control, side), hours in buckets.items():
        target = by_locus[locus]
        points = []
        for hour in sorted(hours):
            values = hours[hour]
            n = len(values)
            mean = sum(values) / n
            if n >= 2:
                sd = math.sqrt(sum((value - mean) ** 2 for value in values) / (n - 1))
                se = sd / math.sqrt(n)
            else:
                se = 0.0
            points.append(
                {
                    "hour": hour,
                    "mean": mean,
                    "se": se,
                    "n": n,
                }
            )
        means = [point["mean"] for point in points]
        series_mean = sum(means) / len(means)
        spread = math.sqrt(sum((value - series_mean) ** 2 for value in means) / len(means))
        scaled = _zscores(means)
        for point, score in zip(points, scaled):
            point["z"] = score
            point["z_se"] = point["se"] / spread if spread > 0 else 0.0
        built.append(
            {
                "orthogroup": orthogroup,
                "gene": (target.get("gene") or "").strip(),
                "locus": target.get("locus_id") or locus,
                "study": study,
                "species": species,
                "control": control,
                "side": side,
                "binomial": (target.get("binomial") or "").strip(),
                "scions": partners.get((orthogroup, locus, study, species, control, side), {}).get("scion", []),
                "stocks": partners.get((orthogroup, locus, study, species, control, side), {}).get("rootstock", []),
                "points": points,
            }
        )
    built.sort(key=lambda item: (item["orthogroup"], item["species"], item["study"], item["locus"], item["control"], item["side"]))
    return built


def _measured(series: dict) -> list[tuple[float, float]]:
    return [(point["hour"], point["z"]) for point in series["points"]]


def _peak(series: dict) -> float | None:
    if not series["points"]:
        return None
    best = max(series["points"], key=lambda point: (point["z"], -point["hour"]))
    return best["hour"]


def comparisons_from(series: list[dict], max_gap: float, min_shared: int) -> list[dict]:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for item in series:
        groups[(item["orthogroup"], item["control"], item["side"])].append(item)
    rows = []
    need = max(2, min_shared)
    for group in groups.values():
        for index, left in enumerate(group):
            for right in group[index + 1 :]:
                if not left["species"] or left["species"] == right["species"]:
                    continue
                pair = tuple(sorted((left, right), key=lambda item: (item["species"], item["study"], item["locus"])))
                first, second = pair
                shared = sorted({point["hour"] for point in first["points"]} & {point["hour"] for point in second["points"]})
                if len(shared) < need:
                    continue
                left_z = {point["hour"]: point["z"] for point in first["points"]}
                right_z = {point["hour"]: point["z"] for point in second["points"]}
                correlation = spearman([left_z[hour] for hour in shared], [right_z[hour] for hour in shared])
                first_measured = {point["hour"] for point in first["points"]}
                second_measured = {point["hour"] for point in second["points"]}
                first_z = _measured(first)
                second_z = _measured(second)
                filled_first = []
                filled_second = []
                for hour in sorted(second_measured - first_measured):
                    if interpolated_z(first_z, hour, max_gap) is not None:
                        filled_first.append(hour)
                for hour in sorted(first_measured - second_measured):
                    if interpolated_z(second_z, hour, max_gap) is not None:
                        filled_second.append(hour)
                peak_first = _peak(first)
                peak_second = _peak(second)
                rows.append(
                    {
                        "orthogroup": first["orthogroup"],
                        "gene_a": first["gene"],
                        "locus_a": first["locus"],
                        "species_a": first["species"],
                        "study_a": first["study"],
                        "gene_b": second["gene"],
                        "locus_b": second["locus"],
                        "species_b": second["species"],
                        "study_b": second["study"],
                        "control": first["control"],
                        "side": first["side"],
                        "shared": shared,
                        "spearman": correlation,
                        "peak_a": peak_first,
                        "peak_b": peak_second,
                        "filled_a": filled_first,
                        "filled_b": filled_second,
                        "first": first,
                        "second": second,
                    }
                )
    rows.sort(
        key=lambda item: (
            item["orthogroup"],
            -abs(item["spearman"]),
            item["species_a"],
            item["species_b"],
            item["locus_a"],
            item["locus_b"],
        )
    )
    return rows


def profile_rows(series: list[dict]) -> list[dict]:
    rows = []
    for item in series:
        for point in item["points"]:
            rows.append(
                {
                    "orthogroup": item["orthogroup"],
                    "gene": item["gene"] or item["locus"],
                    "locus_id": item["locus"],
                    "species_id": item["species"],
                    "study_id": item["study"],
                    "control_class": item["control"],
                    "sampled_side": item["side"],
                    "hour": format_hour(point["hour"]),
                    "log2_cpm": f"{point['mean']:.4f}",
                    "z": f"{point['z']:.4f}",
                    "n_replicates": str(point["n"]),
                }
            )
    return rows


def comparison_rows(rows: list[dict]) -> list[dict]:
    written = []
    for item in rows:
        written.append(
            {
                "orthogroup": item["orthogroup"],
                "gene_a": item["gene_a"] or item["locus_a"],
                "locus_a": item["locus_a"],
                "species_a": item["species_a"],
                "study_a": item["study_a"],
                "gene_b": item["gene_b"] or item["locus_b"],
                "locus_b": item["locus_b"],
                "species_b": item["species_b"],
                "study_b": item["study_b"],
                "control_class": item["control"],
                "sampled_side": item["side"],
                "shared_hours": ", ".join(format_hour(hour) for hour in item["shared"]),
                "n_shared": str(len(item["shared"])),
                "spearman": f"{item['spearman']:.4f}",
                "peak_hour_a": "" if item["peak_a"] is None else format_hour(item["peak_a"]),
                "peak_hour_b": "" if item["peak_b"] is None else format_hour(item["peak_b"]),
                "interpolated_a": ", ".join(format_hour(hour) for hour in item["filled_a"]),
                "interpolated_b": ", ".join(format_hour(hour) for hour in item["filled_b"]),
            }
        )
    return written


def gene_label(gene: str, locus: str) -> str:
    """Display label for a gene using its own locus ID instead of another species' seed ID."""
    gene = (gene or "").strip()
    locus = (locus or "").strip()
    if not locus:
        return gene
    if not gene:
        return locus
    stem = locus.split(".")[0].lower()
    if stem and stem in gene.lower():
        return gene
    if "(" in gene and ")" in gene:
        return locus
    return f"{gene} ({locus})"


def graft_label(series: dict) -> str:
    """Species in the graft: scion and rootstock when the sheet names them."""
    scions = series.get("scions") or []
    stocks = series.get("stocks") or []
    if len(scions) == 1 and len(stocks) == 1:
        if scions[0] == stocks[0]:
            return f"{scions[0]} self-graft"
        return f"{scions[0]} grafted to {stocks[0]}"
    named = [*scions, *stocks]
    if named:
        return " × ".join(named)
    if series.get("binomial"):
        return series["binomial"]
    return series.get("species") or ""


def _chart(item: dict, max_gap: float) -> str:
    first = item["first"]
    second = item["second"]
    first_z = _measured(first)
    second_z = _measured(second)
    first_hours = {hour for hour, _score in first_z}
    second_hours = {hour for hour, _score in second_z}
    plotted = []
    for series, measured, other_hours, color in (
        (first, first_z, second_hours, "#1b4332"),
        (second, second_z, first_hours, "#8a3e2b"),
    ):
        dots = [
            {
                "hour": point["hour"],
                "z": point["z"],
                "z_se": point.get("z_se", 0.0),
                "mean": point.get("mean"),
                "se": point.get("se", 0.0),
                "n": point.get("n", 0),
                "filled": False,
            }
            for point in series["points"]
        ]
        for hour in sorted(other_hours - {dot["hour"] for dot in dots}):
            score = interpolated_z(measured, hour, max_gap)
            if score is None:
                continue
            dots.append({"hour": hour, "z": score, "z_se": 0.0, "filled": True})
        dots.sort(key=lambda dot: dot["hour"])
        plotted.append(
            {
                "color": color,
                "label": graft_label(series),
                "gene": gene_label(series["gene"], series["locus"]),
                "measured": measured,
                "dots": dots,
            }
        )
    hours = [dot["hour"] for series in plotted for dot in series["dots"]]
    scores = []
    for series in plotted:
        for dot in series["dots"]:
            err = dot["z_se"] if not dot["filled"] else 0.0
            scores.append(dot["z"] - err)
            scores.append(dot["z"] + err)
    if not hours:
        return ""
    low_h, high_h = min(hours), max(hours)
    if high_h == low_h:
        high_h = low_h + 1
    low_z, high_z = min(scores), max(scores)
    if high_z - low_z < 0.5:
        mid = (low_z + high_z) / 2
        low_z, high_z = mid - 0.5, mid + 0.5
    width, height = 720, 220
    left, right, top, bottom = 42, 16, 16, 32

    def x_of(hour: float) -> float:
        return left + (hour - low_h) / (high_h - low_h) * (width - left - right)

    def y_of(score: float) -> float:
        return top + (high_z - score) / (high_z - low_z) * (height - top - bottom)

    parts = [
        f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{esc(plotted[0]["label"])} and {esc(plotted[1]["label"])}">'
    ]
    for series in plotted:
        measured = series["measured"]
        for (hour, score), (next_hour, next_score) in zip(measured, measured[1:]):
            if next_hour - hour > max_gap:
                continue
            parts.append(
                f'<line x1="{x_of(hour):.1f}" y1="{y_of(score):.1f}" x2="{x_of(next_hour):.1f}" y2="{y_of(next_score):.1f}" '
                f'stroke="{series["color"]}" stroke-width="2"/>'
            )
        for dot in series["dots"]:
            x = x_of(dot["hour"])
            y = y_of(dot["z"])
            if dot["filled"]:
                tip = f"{series['label']} · {format_hour(dot['hour'])} h · interpolated"
                parts.append(
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="#fffdf8" stroke="{series["color"]}" stroke-width="2">'
                    f"<title>{esc(tip)}</title></circle>"
                )
            else:
                if dot["z_se"] > 0:
                    y_hi = y_of(dot["z"] + dot["z_se"])
                    y_lo = y_of(dot["z"] - dot["z_se"])
                    parts.append(
                        f'<line x1="{x:.1f}" y1="{y_hi:.1f}" x2="{x:.1f}" y2="{y_lo:.1f}" '
                        f'stroke="{series["color"]}" stroke-width="1.4" stroke-opacity="0.75"/>'
                        f'<line x1="{x - 3:.1f}" y1="{y_hi:.1f}" x2="{x + 3:.1f}" y2="{y_hi:.1f}" '
                        f'stroke="{series["color"]}" stroke-width="1.4" stroke-opacity="0.75"/>'
                        f'<line x1="{x - 3:.1f}" y1="{y_lo:.1f}" x2="{x + 3:.1f}" y2="{y_lo:.1f}" '
                        f'stroke="{series["color"]}" stroke-width="1.4" stroke-opacity="0.75"/>'
                    )
                if dot["n"] >= 2 and dot["mean"] is not None:
                    tip = (
                        f"{series['label']} · {format_hour(dot['hour'])} h · "
                        f"z {dot['z']:.2f} ± {dot['z_se']:.2f} · "
                        f"log2(CPM+1) {dot['mean']:.2f} ± {dot['se']:.2f} (n={dot['n']})"
                    )
                else:
                    tip = f"{series['label']} · {format_hour(dot['hour'])} h · z {dot['z']:.2f} (n={dot['n']})"
                parts.append(
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="{series["color"]}">'
                    f"<title>{esc(tip)}</title></circle>"
                )
    for hour in sorted({dot["hour"] for series in plotted for dot in series["dots"]}):
        parts.append(
            f'<text x="{x_of(hour):.1f}" y="{height - 8}" text-anchor="middle" font-size="11" fill="#5e584e">{esc(format_hour(hour))}</text>'
        )
    parts.append("</svg>")
    legend = []
    for series in plotted:
        text = series["label"]
        if series["gene"] and series["gene"] not in text:
            text = f"{text} · {series['gene']}"
        legend.append(
            f'<span><i style="background:{series["color"]}"></i>{esc(text)}</span>'
        )
    return f'<p class="legend-pills">{"".join(legend)}</p>' + "".join(parts)


def _panel(item: dict, citations: dict[str, str], max_gap: float) -> str:
    def study_name(study: str) -> str:
        return citations.get(study) or study

    shared = ", ".join(format_hour(hour) for hour in item["shared"])
    filled = sorted(set(item["filled_a"]) | set(item["filled_b"]))
    filled_text = ", ".join(format_hour(hour) for hour in filled) if filled else "none"
    left = graft_label(item["first"])
    right = graft_label(item["second"])
    gene_left = gene_label(item["gene_a"], item["locus_a"])
    gene_right = gene_label(item["gene_b"], item["locus_b"])
    genes = gene_left if gene_left == gene_right else f"{gene_left} and {gene_right}"
    where = " · ".join(bit for bit in (item["control"], item["side"]) if bit)
    title = genes
    if item["orthogroup"]:
        title = f"{item['orthogroup']} · {title}"
    note = (
        f"{left} ({study_name(item['study_a'])}) and {right} ({study_name(item['study_b'])}). "
        f"Spearman {item['spearman']:.2f} on measured hours {shared}. "
        f"Filled in, and not in the correlation: {filled_text}. "
        f"Peak hours {format_hour(item['peak_a']) if item['peak_a'] is not None else '—'} and "
        f"{format_hour(item['peak_b']) if item['peak_b'] is not None else '—'}."
    )
    if where:
        note = f"{where}. " + note
    return (
        '<section class="panel">'
        f"<h2>{esc(title)}</h2>"
        f'<p class="note">{esc(note)}</p>'
        f"{_chart(item, max_gap)}</section>"
    )


_OKABE_ITO = (
    "#0072B2",  # blue
    "#D55E00",  # vermilion
    "#009E73",  # bluish green
    "#CC79A7",  # reddish purple
    "#E69F00",  # orange
    "#56B4E9",  # sky blue
    "#333333",  # charcoal
    "#F0E442",  # yellow
)
_SERIES_COLORS = {
    ("intact", "both"): "#333333",
    ("intact", ""): "#333333",
    ("homograft", "scion"): "#0072B2",
    ("homograft", "rootstock"): "#56B4E9",
    ("homograft", "both"): "#0072B2",
    ("homograft", ""): "#0072B2",
    ("wound", "scion"): "#D55E00",
    ("wound", "rootstock"): "#E69F00",
    ("wound", "both"): "#D55E00",
    ("wound", ""): "#D55E00",
    ("compatible_heterograft", "scion"): "#009E73",
    ("compatible_heterograft", "rootstock"): "#009E73",
    ("incompatible_heterograft", "scion"): "#CC79A7",
    ("incompatible_heterograft", "rootstock"): "#CC79A7",
}
_CONTROL_ORDER = {
    "homograft": 0,
    "compatible_heterograft": 1,
    "incompatible_heterograft": 2,
    "wound": 3,
    "intact": 4,
}


def _series_color(control: str, side: str, index: int) -> str:
    return _SERIES_COLORS.get((control, side)) or _OKABE_ITO[index % len(_OKABE_ITO)]


def _series_label(item: dict) -> str:
    bits = [bit for bit in (item["control"], item["side"]) if bit]
    return " · ".join(bits) if bits else "all samples"


def _single_chart(items: list[dict]) -> str:
    """Plot mean log2(CPM + 1) across measured hours for one gene in one study."""
    hours = sorted({point["hour"] for item in items for point in item["points"]})
    values = []
    for item in items:
        for point in item["points"]:
            se = point.get("se", 0.0)
            values.append(max(0.0, point["mean"] - se))
            values.append(point["mean"] + se)
    if not hours:
        return ""
    low_h, high_h = hours[0], hours[-1]
    if high_h == low_h:
        high_h = low_h + 1
    low_y, high_y = min(values), max(values)
    if high_y - low_y < 0.5:
        mid = (low_y + high_y) / 2
        low_y, high_y = max(0.0, mid - 0.5), mid + 0.5
    else:
        pad = (high_y - low_y) * 0.08
        low_y = max(0.0, low_y - pad)
        high_y = high_y + pad
    width, height = 720, 220
    left, right, top, bottom = 52, 18, 16, 36

    def x_of(hour: float) -> float:
        return left + (hour - low_h) / (high_h - low_h) * (width - left - right)

    def y_of(val: float) -> float:
        return top + (high_y - val) / (high_y - low_y) * (height - top - bottom)

    parts = [
        f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{esc(items[0]["gene"] or items[0]["locus"])} time course">'
    ]
    # Horizontal guide lines and y-axis ticks (log2(CPM + 1)).
    for tick in (low_y, (low_y + high_y) / 2, high_y):
        y = y_of(tick)
        parts.append(
            f'<line x1="{left}" y1="{y:.1f}" x2="{width - right}" y2="{y:.1f}" '
            'stroke="#e6dfd3" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{left - 6}" y="{y + 3.5:.1f}" text-anchor="end" font-size="10.5" fill="#5e584e">{tick:.1f}</text>'
        )
    parts.append(
        f'<text x="12" y="{(top + height - bottom) / 2:.1f}" text-anchor="middle" font-size="10" '
        f'fill="#5e584e" transform="rotate(-90 12 {(top + height - bottom) / 2:.1f})">log2(CPM + 1)</text>'
    )
    ordered = sorted(
        items,
        key=lambda item: (_CONTROL_ORDER.get(item["control"], 9), item["control"], item["side"]),
    )
    legend = []
    for idx, item in enumerate(ordered):
        color = _series_color(item["control"], item["side"], idx)
        label = _series_label(item)
        dash = ' stroke-dasharray="5,3"' if item["side"] == "rootstock" else ""
        pts = item["points"]
        for prev, nxt in zip(pts, pts[1:]):
            parts.append(
                f'<line x1="{x_of(prev["hour"]):.1f}" y1="{y_of(prev["mean"]):.1f}" '
                f'x2="{x_of(nxt["hour"]):.1f}" y2="{y_of(nxt["mean"]):.1f}" '
                f'stroke="{color}" stroke-width="2"{dash}/>'
            )
        for pt in pts:
            x = x_of(pt["hour"])
            y = y_of(pt["mean"])
            se = pt.get("se", 0.0)
            if se > 0:
                y_hi = y_of(pt["mean"] + se)
                y_lo = y_of(max(0.0, pt["mean"] - se))
                parts.append(
                    f'<line x1="{x:.1f}" y1="{y_hi:.1f}" x2="{x:.1f}" y2="{y_lo:.1f}" '
                    f'stroke="{color}" stroke-width="1.3" stroke-opacity="0.75"/>'
                    f'<line x1="{x - 3:.1f}" y1="{y_hi:.1f}" x2="{x + 3:.1f}" y2="{y_hi:.1f}" '
                    f'stroke="{color}" stroke-width="1.3" stroke-opacity="0.75"/>'
                    f'<line x1="{x - 3:.1f}" y1="{y_lo:.1f}" x2="{x + 3:.1f}" y2="{y_lo:.1f}" '
                    f'stroke="{color}" stroke-width="1.3" stroke-opacity="0.75"/>'
                )
            if pt["n"] >= 2:
                tip = f"{label} · {format_hour(pt['hour'])} h · log2(CPM+1) {pt['mean']:.2f} ± {se:.2f} (n={pt['n']})"
            else:
                tip = f"{label} · {format_hour(pt['hour'])} h · log2(CPM+1) {pt['mean']:.2f} (n={pt['n']})"
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}">'
                f"<title>{esc(tip)}</title></circle>"
            )
        legend.append(f'<span><i style="background:{color}"></i>{esc(label)}</span>')
    for hour in hours:
        parts.append(
            f'<text x="{x_of(hour):.1f}" y="{height - 10}" text-anchor="middle" font-size="10.5" fill="#5e584e">{esc(format_hour(hour))}</text>'
        )
    parts.append("</svg>")
    return f'<p class="legend-pills">{"".join(legend)}</p>' + "".join(parts)


def _single_species_body(series: list[dict], citations: dict[str, str], min_shared: int) -> str:
    grouped: dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
    for item in series:
        grouped[(item["orthogroup"], item["locus"], item["study"], item["species"])].append(item)
    panels = []
    table_rows = []
    for (orthogroup, locus, study, species), items in sorted(
        grouped.items(),
        key=lambda entry: ((entry[1][0]["gene"] or entry[0][1]).lower(), entry[0][1], entry[0][2], entry[0][3]),
    ):
        all_hours = sorted({pt["hour"] for item in items for pt in item["points"]})
        if len(all_hours) < 2:
            continue
        first = items[0]
        gene = first["gene"] or locus
        study_label = citations.get(study, study)
        graft = graft_label(first)
        best_pt = max(
            ((pt, item) for item in items for pt in item["points"]),
            key=lambda pair: (pair[0]["mean"], -pair[0]["hour"]),
        )
        peak_val = f"{best_pt[0]['mean']:.2f}"
        peak_h = format_hour(best_pt[0]["hour"])
        peak_label = _series_label(best_pt[1])
        hours_text = ", ".join(format_hour(h) for h in all_hours)
        table_rows.append(
            "<tr>"
            f"<td>{esc(orthogroup)}</td>"
            f"<td>{esc(gene)}<br><small>{esc(locus)}</small></td>"
            f"<td>{esc(graft)}</td>"
            f"<td>{esc(study_label)}</td>"
            f"<td>{len(items)}</td>"
            f"<td>{esc(hours_text)}</td>"
            f"<td>{peak_val} at {esc(peak_h)} h ({esc(peak_label)})</td>"
            "</tr>"
        )
        title = f"{orthogroup} · {gene}" if orthogroup else gene
        note = (
            f"{graft} ({study_label}) · {locus}. "
            f"Mean log2(CPM + 1) across replicates on measured hours {hours_text}. "
            f"Dashed lines mark rootstock-side series."
        )
        panels.append(
            '<section class="panel">'
            f"<h2>{esc(title)}</h2>"
            f'<p class="note">{esc(note)}</p>'
            f"{_single_chart(items)}</section>"
        )
    notice = (
        '<section class="panel"><p class="note">No orthogroup has two species with at least '
        f"{min_shared} hours that both studies measured, in the same control class and sampled side. "
        "Showing single-species mean log2(CPM + 1) profiles below (add a second species with overlapping "
        "hours for cross-species Spearman comparisons).</p></section>"
    )
    if not panels:
        return notice
    summary = (
        '<section class="panel"><h2>Single-species profiles</h2>'
        '<div class="scroller"><table><thead><tr>'
        "<th>Orthogroup</th><th>Gene</th><th>Graft</th><th>Study</th>"
        "<th>Series</th><th>Hours (h)</th><th>Peak log2(CPM + 1)</th>"
        f"</tr></thead><tbody>{''.join(table_rows)}</tbody></table></div></section>"
    )
    return notice + summary + "".join(panels)


def render(series: list[dict], rows: list[dict], plan: list[dict], max_gap: float, min_shared: int) -> str:
    citations = {}
    for row in plan:
        study = (row.get("study_id") or "").strip()
        if study:
            citations[study] = (row.get("citation") or "").strip() or study
    gap = format_hour(max_gap)
    lede = (
        "Shape of each characterized gene across species, for one control class and one sampled side. "
        f"Spearman uses hours both species measured, and at least {min_shared} of them. "
        f"An open circle is a straight line between neighboring samples at most {gap} hours apart. "
        "It is not in the correlation. A longer gap is left open, and no value is added outside the measured span."
    )
    footer = "Counts are not pooled across studies. The correlation is the similarity of the two shapes, not a shared fold change. Error bars show ± SE across replicates (scaled by series SD on the z-score axis)."
    if not series:
        body = (
            '<section class="panel"><p class="note">No sample has both time_value and time_unit. '
            "Use hours (h, HAG) or days (d, DAG) after grafting. A range such as 6-240 is not a sample time.</p></section>"
        )
    elif not rows:
        body = _single_species_body(series, citations, min_shared)
        footer = "Counts are not pooled across studies. Single-species panels plot mean ± SE log2(CPM + 1) across replicates."
    else:
        table_rows = []
        for item in rows:
            table_rows.append(
                "<tr>"
                f"<td>{esc(item['orthogroup'])}</td>"
                f"<td>{esc(gene_label(item['gene_a'], item['locus_a']))}</td>"
                f"<td>{esc(graft_label(item['first']))}</td>"
                f"<td>{esc(citations.get(item['study_a'], item['study_a']))}</td>"
                f"<td>{esc(gene_label(item['gene_b'], item['locus_b']))}</td>"
                f"<td>{esc(graft_label(item['second']))}</td>"
                f"<td>{esc(citations.get(item['study_b'], item['study_b']))}</td>"
                f"<td>{esc(item['control'])}</td>"
                f"<td>{esc(item.get('side') or 'all')}</td>"
                f"<td>{item['spearman']:.2f}</td>"
                f"<td>{esc(', '.join(format_hour(hour) for hour in item['shared']))}</td>"
                "</tr>"
            )
        table = (
            '<section class="panel"><h2>Shared hours</h2>'
            '<div class="scroller"><table><thead><tr>'
            "<th>Orthogroup</th><th>Gene</th><th>Graft</th><th>Study</th>"
            "<th>Gene</th><th>Graft</th><th>Study</th><th>Class</th><th>Side</th><th>Spearman</th><th>Hours</th>"
            f"</tr></thead><tbody>{''.join(table_rows)}</tbody></table></div></section>"
        )
        body = table + "".join(_panel(item, citations, max_gap) for item in rows)
    return page(
        "Time courses",
        "Time courses",
        lede,
        "timecourse",
        body,
        footer,
    )


def main() -> None:
    args = parse_args()
    counts, samples = load_counts(args.counts)
    sheet = read_tsv(args.samples)
    targets = read_tsv(args.targets)
    plan = read_tsv(args.plan) if args.plan else []
    series = profiles_from(counts, samples, sheet, targets)
    rows = comparisons_from(series, args.max_gap, args.min_shared)
    html = render(series, rows, plan, args.max_gap, max(2, args.min_shared))
    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(html)
    if args.profiles:
        write_tsv(args.profiles, profile_rows(series), PROFILE_FIELDS)
    if args.comparisons:
        write_tsv(args.comparisons, comparison_rows(rows), COMPARISON_FIELDS)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / "timecourse.html").write_text(html)
        refresh_report_nav(report)
    print(f"[expression_timecourse] {len(series)} series, {len(rows)} comparisons -> {dest}")


if __name__ == "__main__":
    main()
