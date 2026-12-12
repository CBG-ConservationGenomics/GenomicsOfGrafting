#!/usr/bin/env python3
"""Exit 0 when a file is a complete FASTQ.

Salmon calls this before quantification. A gzip can read all the way through
and still contain a record whose separator line is not '+'. Salmon and FastQC
then stop the whole run.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path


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


def main() -> None:
    if len(sys.argv) != 3 or sys.argv[1] != "--check-fastq":
        raise SystemExit("usage: expression_fastq.py --check-fastq FILE")
    raise SystemExit(0 if readable_fastq(Path(sys.argv[2])) else 1)


if __name__ == "__main__":
    main()
