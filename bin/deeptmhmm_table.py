#!/usr/bin/env python3
"""DeepTMHMM topology table.

DeepTMHMM writes predicted_topologies.3line: a header line `>id | CLASS`, the
sequence, and one topology letter per residue (S signal peptide, M membrane
helix, B beta strand, I inside, O outside). The table has one row per protein:
id, topology, and prediction (TM, SP+TM, SP, GLOB, BETA). The topology stays
in the second column, where the alignment pages read it.

Pipeline ids contain `|`, which DeepTMHMM also uses in its header, so the
proteins are sent as p1, p2, ... and the table maps them back.
"""

from __future__ import annotations

import argparse
from pathlib import Path

FIELDS = ("id", "topology", "prediction")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    clean = sub.add_parser("clean", help="FASTA for DeepTMHMM: short ids, stop codons and gaps removed")
    clean.add_argument("--fasta", required=True)
    clean.add_argument("--out", required=True)
    clean.add_argument("--ids", required=True, help="TSV of short id and pipeline id")
    table = sub.add_parser("table", help="predicted_topologies.3line to TSV")
    table.add_argument("--three-line", required=True)
    table.add_argument("--ids", required=True)
    table.add_argument("--out", required=True)
    return p.parse_args()


def clean_fasta(path: Path, out: Path, ids: Path) -> int:
    n = 0
    with path.open() as handle, out.open("w") as dest, ids.open("w") as table:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                n += 1
                dest.write(f">p{n}\n")
                table.write(f"p{n}\t{line[1:].split()[0]}\n")
            else:
                dest.write(line.replace("*", "").replace("-", "").replace(".", "").upper() + "\n")
    return n


def read_ids(path: Path) -> dict[str, str]:
    names = {}
    for line in path.read_text().splitlines():
        short, _, name = line.partition("\t")
        if short and name:
            names[short] = name
    return names


def read_three_line(path: Path, names: dict[str, str] | None = None) -> list[dict]:
    rows = []
    record: list[str] = []
    header = ""

    def flush() -> None:
        if not header:
            return
        name, _, label = header[1:].partition(" | ")
        name = name.strip().split()[0] if name.strip() else ""
        topology = record[1] if len(record) > 1 else ""
        rows.append(
            {
                "id": (names or {}).get(name, name),
                "prediction": label.strip(),
                "topology": topology,
            }
        )

    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line
            record = []
        else:
            record.append(line)
    flush()
    return [row for row in rows if row["id"] and row["topology"]]


def write_table(rows: list[dict], out: Path) -> None:
    with out.open("w") as handle:
        handle.write("\t".join(FIELDS) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[field]) for field in FIELDS) + "\n")


def main() -> None:
    args = parse_args()
    if args.command == "clean":
        n = clean_fasta(Path(args.fasta), Path(args.out), Path(args.ids))
        if n == 0:
            raise SystemExit(f"No sequences in {args.fasta}")
        print(f"[deeptmhmm] {n} proteins sent to DeepTMHMM")
        return
    names = read_ids(Path(args.ids))
    rows = read_three_line(Path(args.three_line), names)
    unknown = [row["id"] for row in rows if row["id"] not in names.values()]
    if unknown:
        raise SystemExit(f"DeepTMHMM returned ids that were not sent: {', '.join(unknown[:5])}")
    if not rows:
        raise SystemExit(f"No topologies in {args.three_line}")
    write_table(rows, Path(args.out))
    tm = sum(1 for row in rows if "M" in row["topology"])
    print(f"[deeptmhmm] {len(rows)} proteins, {tm} with a membrane helix")


if __name__ == "__main__":
    main()
