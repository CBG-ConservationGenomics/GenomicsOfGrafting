#!/usr/bin/env python3
"""Readable FASTQ files for one run.

--check-fastq FILE  Exit 0 when the file is a complete FASTQ.
--pick DIR          Print the mates STAR should read: "paired" or "single" on
                    the first line, then the comma-separated first mates, then
                    the second mates (empty for single-end).

A gzip can read all the way through and still contain a record whose
separator line is not '+'. STAR and FastQC then stop the whole run, so such a
mate is left out and the run is aligned single-end from the mate that reads.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def readable_fastq(path: Path) -> bool:
    """True when every record is four lines: @ header, sequence, + separator, quality."""
    try:
        opener = gzip.open if path.name.lower().endswith(".gz") else open
        with opener(path, "rb") as handle:
            state = 0
            sequence_length = 0
            saw_record = False
            for raw in handle:
                line = raw.rstrip(b"\r\n")
                if state == 0:
                    if not line:
                        continue
                    if line.startswith(b"\xef\xbb\xbf"):
                        line = line[3:]
                    if not line.startswith(b"@"):
                        return False
                    state = 1
                    saw_record = True
                elif state == 1:
                    sequence_length = len(line)
                    state = 2
                elif state == 2:
                    if not line.startswith(b"+"):
                        return False
                    state = 3
                else:
                    if len(line) != sequence_length:
                        return False
                    state = 0
            return saw_record and state == 0
    except (OSError, EOFError, gzip.BadGzipFile):
        return False


def _mate(path: Path) -> str:
    name = path.name
    for suffix in FASTQ_SUFFIXES:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    if name.endswith("_1"):
        return "1"
    if name.endswith("_2"):
        return "2"
    return ""


def pick_reads(directory: Path, check=readable_fastq) -> tuple[str, list[Path], list[Path]]:
    """Mode and mates for one run. Unreadable files are left out with a message."""
    files = sorted(p for p in directory.iterdir() if p.is_file() and p.name.endswith(FASTQ_SUFFIXES))
    good = []
    for path in files:
        if check(path):
            good.append(path)
        else:
            print(f"[fastq] {path} is not a readable FASTQ; leaving it out of this alignment", file=sys.stderr)
    ones = [p for p in good if _mate(p) == "1"]
    twos = [p for p in good if _mate(p) == "2"]
    singles = [p for p in good if _mate(p) == ""]
    if ones and twos:
        return "paired", ones, twos
    if ones or twos:
        had_pairs = any(_mate(p) for p in files)
        if had_pairs:
            print(f"[fastq] {directory.name}: aligning single-end; the other mate is not a readable FASTQ", file=sys.stderr)
        return "single", ones or twos, []
    return ("single", singles, []) if singles else ("", [], [])


def main() -> None:
    if len(sys.argv) == 3 and sys.argv[1] == "--check-fastq":
        raise SystemExit(0 if readable_fastq(Path(sys.argv[2])) else 1)
    if len(sys.argv) == 3 and sys.argv[1] == "--pick":
        mode, first, second = pick_reads(Path(sys.argv[2]))
        if not mode:
            raise SystemExit(f"No readable FASTQ files in {sys.argv[2]}")
        print(mode)
        print(",".join(str(p) for p in first))
        print(",".join(str(p) for p in second))
        return
    raise SystemExit("usage: expression_fastq.py --check-fastq FILE | --pick DIR")


if __name__ == "__main__":
    main()
