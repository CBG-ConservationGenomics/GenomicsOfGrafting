#!/usr/bin/env python3
"""Species ids stay in the catalog form: Ath, not Ath_clean_Ath.

OrthoFinder names each input file Ath.clean.faa and then prefixes every
sequence with that file stem. A header that already starts with Ath| becomes
Ath_clean_Ath|.... The short id is the catalog id carried through the
rest of the pipeline.
"""

from __future__ import annotations

import re

# Ath_clean_Ath, 1_Ath_clean_Ath
_DOUBLED = re.compile(r"^(?:\d+_)?(.+)_clean_\1$")
# Ath_clean, Ath.clean (dots are normalized to underscores first)
_STEM = re.compile(r"^(?:\d+_)?(.+)_clean$")


def canonical_species(label: str) -> str:
    """Return the short species id from a sequence name or a tree tip."""
    text = (label or "").strip().strip("'\"")
    if not text:
        return ""
    text = re.sub(r"\.(faa|fasta|proteins)$", "", text, flags=re.I)
    if "|" in text:
        text = text.split("|", 1)[0]
    text = text.replace(".", "_")
    doubled = _DOUBLED.match(text)
    if doubled:
        return doubled.group(1)
    stem = _STEM.match(text)
    if stem:
        return stem.group(1)
    return text


def canonical_sequence_id(seq_id: str) -> str:
    """Ath_clean_Ath|Arabidopsis_thaliana|NP_1 becomes Ath|Arabidopsis_thaliana|NP_1."""
    token = (seq_id or "").strip()
    if not token or "|" not in token:
        shortened = canonical_species(token)
        return shortened or token
    _head, rest = token.split("|", 1)
    species = canonical_species(token)
    if not species:
        return token
    return f"{species}|{rest}"
