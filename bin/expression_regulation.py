#!/usr/bin/env python3
"""Link promoter motifs to the expression response and to cis-regulatory divergence.

prepare
  1. Promoter sets for motif enrichment: genes up and down in the chosen
     DESeq2 contrasts (default incompatible_vs_compatible and
     heterograft_vs_homograft), each with a control set of unchanged genes
     matched on mean expression; and WGCNA modules whose eigengene correlates
     with the chosen control class (default incompatible_heterograft), with
     the rest of that network as control. SEA (known motifs) and STREME (de
     novo) run on each set in the Nextflow process.
  2. Transcription-factor families for every gene, from the GFF3 symbol or
     description and then shared across each orthogroup.
  3. cis / trans split for 1:1 orthologs from heterograft runs whose reads
     EAGLE-RC assigned to each partner. Inside one heterograft both partners
     share the junction, so the partner ratio there estimates the cis part;
     the ratio between the two homografts is cis + trans. Promoters of
     cis-divergent and conserved ortholog pairs are written for FIMO.

render
  Reads sea/, streme/, tomtom_streme/, and fimo.tsv and draws regulation.html:
  motif enrichment with logos, whether the binding TF family itself responds,
  the cis/trans plot, and motif gains and losses between orthologs whose
  cis effect points the same way.

Expression code here avoids numpy, pandas, scipy, and Biopython.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

from expression_common import (
    benjamini_hochberg,
    locus_key,
    mean,
    read_tsv,
    student_t_two_sided,
    variance,
    write_tsv,
)
from expression_de import size_factors
from expression_meme import (
    MOTIFS,
    ELEMENT_FAMILY,
    _db_figure,
    _safe,
    _usable,
    _write_fasta,
    consensus_matrix,
    logo_svg,
    motif_db,
    parse_tomtom_all,
    reverse_complement_matrix,
)
from expression_promoters import assembly_pairs, gff_genes, read_fasta, upstream_sequence
from expression_wgcna_compare import load_orthogroups, orthogroup_index
from gff_genes import annotation_maps, gene_maps
from write_summary_pages import esc, page, refresh_report_nav

ALPHA = 0.05
CIS_LFC = 1.0
PSEUDO_COUNT = 0.5
MIN_NORMALIZED = 10.0
UNASSIGNED_MODULES = {"grey", "gray"}
HETEROGRAFT_CLASSES = {"compatible_heterograft", "incompatible_heterograft", "heterograft"}
OKABE = {
    "cis only": "#0072B2",
    "trans only": "#D55E00",
    "cis + trans": "#CC79A7",
    "cis x trans": "#009E73",
    "conserved": "#BBBBBB",
    "ambiguous": "#E69F00",
}

# (family, symbol / motif-name pattern, description pattern). First match wins.
FAMILIES: tuple[tuple[str, str, str], ...] = (
    ("WRKY", r"^WRKY", r"\bWRKY\b"),
    ("Dof", r"^(DOF|CDF\d|OBP\d|DAG\d)", r"\bDof\b|DOF zinc finger|cycling dof"),
    ("AP2/ERF", r"^(ERF|RAP2|DREB|CBF\d|AP2|ANT$|PLT\d|AIL\d|WIN1|SHN\d|TINY|ESR\d|WRI\d|ABR1|ORA\d|CRF\d|RAV\d)",
     r"ethylene-responsive transcription factor|AP2/ERF|AP2-like|dehydration-responsive element-binding"),
    ("bZIP", r"^(BZIP|ABF\d|ABI5|GBF\d|HY5|HYH|TGA\d|AREB|DPBF|FD$|PAN$|VIP1|ATBZIP)", r"\bbZIP\b|basic leucine zipper"),
    ("bHLH", r"^(BHLH|PIF\d|MYC\d|ICE\d|SPT$|BIM\d|BEE\d|HEC\d|IND$|ALC$|FAMA|SPCH|MUTE|LHW|CIB\d|PIL\d|HBI\d|BPE)",
     r"\bbHLH\b|basic helix-loop-helix"),
    ("GARP", r"^(KAN\d|ARR\d|GLK\d|PHL\d|PHR\d|HHO\d|LUX|BOA)", r"two-component response regulator ARR|GARP|golden2|myb family transcription factor PHL"),
    ("MYB", r"^(MYB|LHY|CCA1|RVE\d|GL1|WER|TT2|PAP\d|DIV|RAD\d|EPR\d)", r"\bMYB\b|myb-related|R2R3"),
    ("NAC", r"^(NAC|ANAC|NAM$|CUC\d|ATAF\d|NST\d|SND\d|VND\d|NTL\d|NAP$|ORE1|SMB$|FEZ$|BRN\d|XND\d)", r"\bNAC\b|NAC domain"),
    ("ARF", r"^ARF\d", r"auxin response factor"),
    ("HSF", r"^HSF", r"heat stress transcription factor|heat shock factor"),
    ("TCP", r"^(TCP\d|CIN$|BRC\d|TB1)", r"\bTCP\b"),
    ("GATA", r"^GATA", r"GATA transcription factor|GATA-type|GATA zinc finger"),
    ("Homeobox", r"^(ATHB|HB\d|HAT\d|WOX\d|WUS|KNAT|BLH\d|STM$|BEL1|PHB$|PHV$|REV$|ATML1|PDF2|GL2|HDG\d|ANL2|FWA)",
     r"homeobox|homeodomain|WUSCHEL"),
    ("MADS", r"^(AGL\d|AG$|AP1$|AP3$|PI$|SEP\d|SOC1|SVP$|FLC$|SHP\d|STK$|FUL$|MAF\d|ANR1)", r"MADS-box|MADS box|agamous-like"),
    ("SBP", r"^(SPL\d|SBP)", r"squamosa promoter-binding"),
    ("LBD", r"^(LBD\d|ASL\d|AS2$)", r"LOB domain|lateral organ boundaries"),
    ("B3", r"^(ABI3|FUS3|LEC2|VAL\d|NGA\d)", r"B3 domain"),
    ("C2H2", r"^(ZAT\d|STZ|AZF\d|SUP$|ZFP\d|JKD|IDD\d)", r"C2H2|zinc finger protein ZAT"),
    ("CAMTA", r"^CAMTA", r"calmodulin-binding transcription activator"),
    ("E2F", r"^(E2F|DEL\d|DP[AB]$)", r"\bE2F\b"),
    ("Trihelix", r"^(GT-?\d|ASIL\d|PTL$)", r"trihelix"),
    ("EIN3", r"^(EIN3|EIL\d)", r"ETHYLENE INSENSITIVE 3|EIN3-like"),
    ("BES1", r"^(BES1|BZR\d|BEH\d)", r"BES1|BZR1|brassinazole-resistant"),
    ("ZF-HD", r"^(ZHD\d|ZFHD\d|MIF\d)", r"ZF-HD|zinc-finger homeodomain"),
    ("CPP", r"^(CPP\d|TSO1|SOL\d)", r"CXC domain|tesmin"),
    ("SRS", r"^(SRS\d|SHI$|STY\d|LRP1)", r"SHI-related sequence|short internodes"),
    ("GRF", r"^GRF\d", r"growth-regulating factor"),
)
_FAMILY_RE = [(name, re.compile(sym, re.I), re.compile(desc, re.I)) for name, sym, desc in FAMILIES]
_AGI = re.compile(r"^AT[1-5CM]G\d{5}", re.I)

SET_FIELDS = (
    "set_id", "label", "kind", "study_id", "species_id", "contrast", "module", "trait",
    "n_promoters", "n_control", "fasta", "control",
)
FAMILY_FIELDS = ("species_id", "gene_key", "symbol", "family", "source")
CISTRANS_FIELDS = (
    "pair_id", "study_id", "condition", "species_a", "species_b", "orthogroup", "gene_a", "gene_b", "name",
    "is_candidate", "mean_norm_a", "mean_norm_b", "parental_log2", "cis_log2", "trans_log2",
    "parental_padj", "cis_pvalue", "cis_padj", "trans_pvalue", "trans_padj", "category",
    "n_heterograft", "n_homograft_a", "n_homograft_b", "baseline", "scanned",
)
SEA_FIELDS = (
    "set_id", "study_id", "species_id", "kind", "contrast", "module", "motif", "name", "family",
    "tp", "tp_pct", "fp", "fp_pct", "enrichment", "pvalue", "qvalue",
)
TF_FIELDS = (
    "set_id", "motif", "name", "family", "species_id", "study_id", "contrast", "tf_orthologs",
    "tf_ortholog_best", "tf_ortholog_lfc", "tf_ortholog_padj", "family_tested", "family_up", "family_down",
    "family_in_module", "best_family_gene", "best_family_kme", "support",
)
TURNOVER_FIELDS = (
    "motif", "name", "family", "cis_pairs", "cis_pairs_differ", "gain_in_higher", "gain_in_lower",
    "direction_pvalue", "direction_qvalue", "conserved_pairs", "conserved_pairs_differ", "turnover_pvalue",
)
CAND_SEQ_FIELDS = (
    "seq_id", "orthogroup", "gene_label", "species_id", "gene_key", "is_candidate", "promoter_len",
)
CONSERVATION_FIELDS = (
    "orthogroup", "gene_label", "motif", "name", "family", "n_species_total", "n_species_hit",
    "conservation_frac", "in_module_enriched", "enriched_modules", "median_distance_bp",
    "best_pvalue", "best_qvalue", "species_summary",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prep = commands.add_parser("prepare")
    prep.add_argument("--de-all", required=True, help="de_results_all.tsv")
    prep.add_argument("--modules", default="")
    prep.add_argument("--traits", default="", help="wgcna_traits.tsv")
    prep.add_argument("--counts", default="")
    prep.add_argument("--samples", default="")
    prep.add_argument("--targets", default="")
    prep.add_argument("--genome", nargs="*", default=[])
    prep.add_argument("--gff", nargs="*", default=[])
    prep.add_argument("--orthogroups", nargs="*", default=[])
    prep.add_argument("--contrasts", default="incompatible_vs_compatible,heterograft_vs_homograft",
                      help="Comma-separated DESeq2 contrast labels, or 'all'")
    prep.add_argument("--trait-classes", default="incompatible_heterograft")
    prep.add_argument("--module-scope", choices=("candidates", "traits", "all"), default="candidates",
                      help="Which WGCNA modules to test: candidate-containing + trait-correlated (default), trait-correlated only, or all")
    prep.add_argument("--max-modules", type=int, default=30,
                      help="Maximum number of WGCNA modules to test with SEA and STREME")
    prep.add_argument("--padj", type=float, default=ALPHA)
    prep.add_argument("--lfc", type=float, default=1.0)
    prep.add_argument("--min-genes", type=int, default=20)
    prep.add_argument("--max-genes", type=int, default=500)
    prep.add_argument("--min-r", type=float, default=0.5)
    prep.add_argument("--upstream", type=int, default=1500)
    prep.add_argument("--max-pairs", type=int, default=3000)
    prep.add_argument("--out-dir", required=True)

    rend = commands.add_parser("render")
    rend.add_argument("--dir", required=True)
    rend.add_argument("--de-all", required=True)
    rend.add_argument("--modules", default="")
    rend.add_argument("--traits", default="")
    rend.add_argument("--motifs", default="motifs.meme", help="Merged motif file used by SEA, Tomtom and FIMO")
    rend.add_argument("--out", default="regulation.html")
    rend.add_argument("--report-dir", default="")
    return parser.parse_args()


def _float(value: object, default: float | None = None) -> float | None:
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return default
    return default if math.isnan(number) else number


# ----------------------------------------------------------------------------
# Transcription-factor families
# ----------------------------------------------------------------------------


def family_of(symbol: str = "", description: str = "") -> str:
    for name, sym_re, desc_re in _FAMILY_RE:
        if symbol and sym_re.search(symbol.strip()):
            return name
    for name, _sym_re, desc_re in _FAMILY_RE:
        if description and desc_re.search(description):
            return name
    return ""


def gene_families(annotations: dict[str, dict[str, dict]], gene_ogs: dict, copies: dict) -> list[dict]:
    """Family per gene from its symbol or description, then shared within each orthogroup."""
    rows: dict[tuple[str, str], dict] = {}
    for species, genes in annotations.items():
        for gene, info in genes.items():
            key = locus_key(gene)
            family = family_of(info.get("symbol") or "", info.get("description") or "")
            if key:
                rows[(species, key)] = {
                    "species_id": species,
                    "gene_key": key,
                    "symbol": info.get("symbol") or "",
                    "family": family,
                    "source": "annotation" if family else "",
                }
    for og, by_species in copies.items():
        votes = Counter(
            rows[(sp, key)]["family"]
            for sp, keys in by_species.items()
            for key in keys
            if (sp, key) in rows and rows[(sp, key)]["family"]
        )
        if not votes:
            continue
        family = votes.most_common(1)[0][0]
        for sp, keys in by_species.items():
            for key in keys:
                row = rows.setdefault(
                    (sp, key), {"species_id": sp, "gene_key": key, "symbol": "", "family": "", "source": ""}
                )
                if not row["family"]:
                    row["family"] = family
                    row["source"] = f"orthology ({og})"
    return [row for row in rows.values() if row["family"]]


def motif_family(name: str, symbols: dict[str, tuple[str, str]], families: dict[tuple[str, str], str]) -> str:
    """Family from a JASPAR-style TF name, or from the Arabidopsis gene when the name is an AGI code."""
    for element, family in ELEMENT_FAMILY.items():
        if name == element:
            return family
    first = re.split(r"[\s/:(]+", name.strip())[0] if name.strip() else ""
    if first in ELEMENT_FAMILY:
        return ELEMENT_FAMILY[first]
    direct = family_of(first)
    if direct:
        return direct
    hit = symbols.get(first.upper())
    if hit:
        return families.get(hit, "")
    if _AGI.match(first):
        return families.get(("Ath", locus_key(first)), "")
    return ""


# ----------------------------------------------------------------------------
# prepare: motif-enrichment sets
# ----------------------------------------------------------------------------


def _wanted(value: str, choice: str) -> bool:
    wanted = {item.strip() for item in choice.split(",") if item.strip()}
    return "all" in wanted or value in wanted


def de_sets(de: list[dict], contrasts: str, padj: float, lfc: float, max_genes: int, seed: int = 1) -> list[dict]:
    """Up, down, and expression-matched unchanged genes per study, species, and contrast."""
    grouped: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in de:
        contrast = row.get("contrast") or ""
        if _wanted(contrast, contrasts):
            grouped[(row.get("study_id") or "", row.get("species_id") or "", contrast)].append(row)
    sets = []
    rng = random.Random(seed)
    for (study, species, contrast), rows in sorted(grouped.items()):
        parsed = []
        for row in rows:
            q = _float(row.get("padj"))
            change = _float(row.get("log2_fold_change"))
            base = _float(row.get("base_mean"), 0.0) or 0.0
            if change is None:
                continue
            parsed.append((locus_key(row.get("gene_id") or ""), q, change, base))
        up = sorted([r for r in parsed if r[1] is not None and r[1] < padj and r[2] >= lfc], key=lambda r: r[1])[:max_genes]
        down = sorted([r for r in parsed if r[1] is not None and r[1] < padj and r[2] <= -lfc], key=lambda r: r[1])[:max_genes]
        unchanged = [r for r in parsed if r[1] is not None and r[1] > 0.5 and abs(r[2]) < 0.25]
        for direction, chosen in (("up", up), ("down", down)):
            control = matched_control(chosen, unchanged, rng)
            sets.append(
                {
                    "set_id": _safe(f"{study}_{species}_{contrast}_{direction}"),
                    "label": f"{study} · {species} · {contrast.replace('_', ' ')} · {direction} (padj < {padj:g}, |log2FC| ≥ {lfc:g})",
                    "kind": f"de_{direction}",
                    "study_id": study,
                    "species_id": species,
                    "contrast": contrast,
                    "module": "",
                    "trait": "",
                    "genes": [r[0] for r in chosen],
                    "control_genes": control,
                }
            )
    return sets


def matched_control(chosen: list[tuple], pool: list[tuple], rng: random.Random) -> list[str]:
    """Unchanged genes drawn to match the mean-expression deciles of the chosen genes, 3 per gene (at least 500)."""
    if not chosen or not pool:
        return []
    ordered = sorted(pool, key=lambda r: r[3])
    edges = [ordered[int(len(ordered) * k / 10)][3] for k in range(1, 10)]

    def decile(value: float) -> int:
        return sum(1 for edge in edges if value >= edge)

    bins: dict[int, list[str]] = defaultdict(list)
    for row in ordered:
        bins[decile(row[3])].append(row[0])
    for keys in bins.values():
        rng.shuffle(keys)
    wanted = Counter(decile(r[3]) for r in chosen)
    per_gene = max(3, math.ceil(500 / len(chosen)))
    used: dict[int, int] = defaultdict(int)
    out: list[str] = []
    for bin_id, n in sorted(wanted.items()):
        need = n * per_gene
        # A decile that runs short borrows from the nearest deciles.
        for step in range(10):
            for neighbor in sorted({bin_id - step, bin_id + step}):
                keys = bins.get(neighbor, [])
                take = keys[used[neighbor] : used[neighbor] + need]
                used[neighbor] += len(take)
                need -= len(take)
                out.extend(take)
                if need <= 0:
                    break
            if need <= 0:
                break
    return out


def module_sets(modules: list[dict], traits: list[dict], classes: str, min_r: float, max_genes: int, seed: int = 1) -> list[dict]:
    """Modules correlated with the chosen control class; control is the rest of that network."""
    members: dict[tuple[str, str], dict[str, list[tuple[str, float]]]] = defaultdict(lambda: defaultdict(list))
    for row in modules:
        key = (row.get("study_id") or "", row.get("species_id") or "")
        members[key][row.get("module") or ""].append((locus_key(row.get("gene_id") or ""), abs(_float(row.get("kME"), 0.0) or 0.0)))
    rng = random.Random(seed)
    sets = []
    for row in traits:
        if not _wanted(row.get("control_class") or "", classes):
            continue
        r = _float(row.get("correlation"))
        p = _float(row.get("pvalue"))
        module = row.get("module") or ""
        if r is None or p is None or abs(r) < min_r or p >= ALPHA or module in UNASSIGNED_MODULES:
            continue
        key = (row.get("study_id") or "", row.get("species_id") or "")
        genes = [g for g, _k in sorted(members[key].get(module, []), key=lambda item: -item[1])][:max_genes]
        rest = [g for mod, items in members[key].items() if mod != module for g, _k in items]
        rng.shuffle(rest)
        sets.append(
            {
                "set_id": _safe(f"{key[0]}_{key[1]}_{module}_{row.get('control_class')}"),
                "label": f"{key[0]} · {key[1]} · WGCNA module {module} (r = {r:+.2f} with {row.get('control_class')})",
                "kind": "module",
                "study_id": key[0],
                "species_id": key[1],
                "contrast": "",
                "module": module,
                "trait": f"{row.get('control_class')}:{r:.3f}",
                "genes": genes,
                "control_genes": rest[: max(3 * len(genes), 1000)],
            }
        )
    return sets


def candidate_module_sets(
    modules: list[dict],
    traits: list[dict],
    cand: dict[str, dict[str, str]],
    classes: str,
    min_r: float,
    max_genes: int,
    max_modules: int = 30,
    scope: str = "candidates",
    seed: int = 1,
) -> list[dict]:
    """WGCNA module sets for motif enrichment (control is the rest of that network)."""
    sets = module_sets(modules, traits, classes, min_r, max_genes, seed=seed)
    if scope == "traits" or not modules:
        return sets[:max_modules] if max_modules > 0 else sets
    seen = {(s["study_id"], s["species_id"], s["module"]) for s in sets}
    members: dict[tuple[str, str], dict[str, list[tuple[str, float]]]] = defaultdict(lambda: defaultdict(list))
    cand_counts: dict[tuple[str, str, str], int] = defaultdict(int)
    for row in modules:
        study = (row.get("study_id") or "").strip()
        species = (row.get("species_id") or "").strip()
        module = (row.get("module") or "").strip()
        if not module or module in UNASSIGNED_MODULES:
            continue
        key = locus_key(row.get("gene_id") or "")
        kme = abs(_float(row.get("kME"), 0.0) or 0.0)
        members[(study, species)][module].append((key, kme))
        if key in cand.get(species, {}) or row.get("is_target") == "yes":
            cand_counts[(study, species, module)] += 1
    best_trait: dict[tuple[str, str, str], tuple[float, str]] = {}
    for row in traits:
        study = (row.get("study_id") or "").strip()
        species = (row.get("species_id") or "").strip()
        module = (row.get("module") or "").strip()
        r = _float(row.get("correlation"))
        if r is None or not module:
            continue
        tkey = (study, species, module)
        if tkey not in best_trait or abs(r) > abs(best_trait[tkey][0]):
            best_trait[tkey] = (r, (row.get("control_class") or "").strip())
    rng = random.Random(seed + 1)
    extras = []
    for (study, species), by_mod in members.items():
        for module, items in by_mod.items():
            mkey = (study, species, module)
            if mkey in seen:
                continue
            n_cand = cand_counts.get(mkey, 0)
            if scope == "candidates" and n_cand == 0:
                continue
            genes = [g for g, _k in sorted(items, key=lambda item: -item[1])][:max_genes]
            rest = [g for mod, other in by_mod.items() if mod != module for g, _k in other]
            rng.shuffle(rest)
            tinfo = best_trait.get(mkey)
            bits = []
            if n_cand:
                bits.append(f"{n_cand} candidate" + ("s" if n_cand != 1 else ""))
            if tinfo and tinfo[1]:
                bits.append(f"strongest r = {tinfo[0]:+.2f} with {tinfo[1]}")
            detail = f" ({'; '.join(bits)})" if bits else ""
            extras.append(
                (
                    -n_cand,
                    -(abs(tinfo[0]) if tinfo else 0.0),
                    _safe(f"{study}_{species}_{module}"),
                    {
                        "set_id": _safe(f"{study}_{species}_{module}"),
                        "label": f"{study} · {species} · WGCNA module {module}{detail}",
                        "kind": "module",
                        "study_id": study,
                        "species_id": species,
                        "contrast": "",
                        "module": module,
                        "trait": f"{tinfo[1]}:{tinfo[0]:.3f}" if tinfo and tinfo[1] else "candidate_module",
                        "genes": genes,
                        "control_genes": rest[: max(3 * len(genes), 1000)],
                    },
                )
            )
    extras.sort(key=lambda item: (item[0], item[1], item[2]))
    combined = sets + [item[3] for item in extras]
    return combined[:max_modules] if max_modules > 0 else combined


def known_elements_meme() -> str:
    lines = ["MEME version 4", "", "ALPHABET= ACGT", "", "strands: + -", "",
             "Background letter frequencies", "A 0.25 C 0.25 G 0.25 T 0.25", ""]
    for name, sequence in MOTIFS:
        lines.append(f"MOTIF {name} {name}({ELEMENT_FAMILY.get(name, '')})")
        lines.append(f"letter-probability matrix: alength= 4 w= {len(sequence)} nsites= 100 E= 0")
        for row in consensus_matrix(sequence):
            # A small floor keeps FIMO and SEA log-odds finite.
            lines.append(" " + " ".join("0.997" if v else "0.001" for v in row))
        lines.append("")
    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------------
# prepare: cis / trans
# ----------------------------------------------------------------------------


def load_counts(path: str) -> tuple[dict[str, dict[str, float]], list[str]]:
    rows = read_tsv(path)
    if not rows:
        return {}, []
    columns = [c for c in rows[0] if c not in {"gene_id", "gene", "locus_id"}]
    table: dict[str, dict[str, float]] = {c: {} for c in columns}
    for row in rows:
        gene = locus_key(row.get("gene_id") or row.get("gene") or row.get("locus_id") or "")
        if not gene:
            continue
        for column in columns:
            value = _float(row.get(column), 0.0) or 0.0
            if value > 0:
                table[column][gene] = value
    return table, columns


def cistrans_designs(samples: list[dict], columns: set[str]) -> list[dict]:
    """Heterograft runs with both partner columns, and each partner's homografts in the same study."""
    het: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    meta: dict[tuple[str, str], dict] = {}
    homo: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for row in samples:
        sample = row.get("sample") or ""
        species = row.get("species_id") or ""
        condition = row.get("condition") or ""
        study = row.get("study_id") or ""
        if sample not in columns or not species:
            continue
        if condition in HETEROGRAFT_CLASSES and sample.endswith(f"_{species}"):
            run = sample[: -len(species) - 1]
            het[(study, run)][species] = sample
            meta[(study, run)] = {"condition": condition}
        elif condition in {"homograft", "intact"}:
            homo[(study, species, condition)].append(sample)
    designs: dict[tuple[str, str, str, str], dict] = {}
    for (study, run), partners in het.items():
        if len(partners) != 2:
            continue
        a, b = sorted(partners)
        condition = meta[(study, run)]["condition"]
        baseline = "homograft"
        homo_a, homo_b = homo.get((study, a, "homograft"), []), homo.get((study, b, "homograft"), [])
        if len(homo_a) < 2 or len(homo_b) < 2:
            baseline = "intact"
            homo_a, homo_b = homo.get((study, a, "intact"), []), homo.get((study, b, "intact"), [])
        if len(homo_a) < 2 or len(homo_b) < 2:
            continue
        design = designs.setdefault(
            (study, condition, a, b),
            {"study_id": study, "condition": condition, "species_a": a, "species_b": b,
             "het": [], "homo_a": sorted(homo_a), "homo_b": sorted(homo_b), "baseline": baseline},
        )
        design["het"].append((partners[a], partners[b]))
    return [d for d in designs.values() if len(d["het"]) >= 2]


def _one_sample(values: list[float]) -> float:
    if len(values) < 2:
        return 1.0
    sd = math.sqrt(variance(values))
    if sd == 0:
        return 0.0 if mean(values) != 0 else 1.0
    return student_t_two_sided(mean(values) / (sd / math.sqrt(len(values))), len(values) - 1)


def _sum_t(diff: float, parts: list[tuple[float, int]]) -> float:
    """Two-sided p for diff with SE from independent (variance, n) parts and Welch-Satterthwaite df."""
    terms = [(v / n, n) for v, n in parts if n >= 2]
    se2 = sum(t for t, _n in terms)
    if se2 <= 0:
        return 0.0 if diff != 0 else 1.0
    df = se2 ** 2 / sum(t ** 2 / (n - 1) for t, n in terms if t > 0) if any(t > 0 for t, _n in terms) else 1.0
    return student_t_two_sided(diff / math.sqrt(se2), df)


def category(cis_q: float, trans_q: float, parental_q: float, cis: float, trans: float) -> str:
    cis_sig, trans_sig = cis_q < ALPHA, trans_q < ALPHA
    if cis_sig and trans_sig:
        return "cis + trans" if cis * trans > 0 else ("cis x trans" if parental_q >= ALPHA else "cis + trans")
    if cis_sig:
        return "cis only"
    if trans_sig:
        return "trans only"
    return "conserved" if parental_q >= ALPHA else "ambiguous"


def cistrans(design: dict, table: dict[str, dict[str, float]], copies: dict, cand: dict[str, dict[str, str]]) -> list[dict]:
    a, b = design["species_a"], design["species_b"]
    # Median-of-ratios size factors per species, over its homografts and its partner columns in the heterografts.
    factors: dict[str, float] = {}
    for cols in (design["homo_a"] + [ca for ca, _cb in design["het"]], design["homo_b"] + [cb for _ca, cb in design["het"]]):
        genes = sorted({g for c in cols for g in table.get(c, {})})
        matrix = [[table.get(c, {}).get(g, 0.0) for c in cols] for g in genes]
        factors.update(zip(cols, size_factors(matrix) or [1.0] * len(cols)))

    def norm(column: str, gene: str) -> float:
        return table.get(column, {}).get(gene, 0.0) / (factors.get(column) or 1.0)

    rows = []
    for og, by_species in sorted(copies.items()):
        ga, gb = by_species.get(a, set()), by_species.get(b, set())
        if len(ga) != 1 or len(gb) != 1:
            continue
        gene_a, gene_b = next(iter(ga)), next(iter(gb))
        homo_a = [norm(c, gene_a) for c in design["homo_a"]]
        homo_b = [norm(c, gene_b) for c in design["homo_b"]]
        het_a = [norm(ca, gene_a) for ca, _cb in design["het"]]
        het_b = [norm(cb, gene_b) for _ca, cb in design["het"]]
        if min(mean(homo_a), mean(homo_b), mean(het_a), mean(het_b)) < MIN_NORMALIZED:
            continue
        log_a = [math.log2(v + PSEUDO_COUNT) for v in homo_a]
        log_b = [math.log2(v + PSEUDO_COUNT) for v in homo_b]
        het_ratio = [math.log2(x + PSEUDO_COUNT) - math.log2(y + PSEUDO_COUNT) for x, y in zip(het_a, het_b)]
        parental = mean(log_a) - mean(log_b)
        cis_value = mean(het_ratio)
        trans_value = parental - cis_value
        name = cand.get(a, {}).get(gene_a) or cand.get(b, {}).get(gene_b) or ""
        rows.append(
            {
                "study_id": design["study_id"],
                "condition": design["condition"],
                "species_a": a,
                "species_b": b,
                "orthogroup": og,
                "gene_a": gene_a,
                "gene_b": gene_b,
                "name": name,
                "is_candidate": "yes" if name else "no",
                "mean_norm_a": f"{mean(homo_a):.2f}",
                "mean_norm_b": f"{mean(homo_b):.2f}",
                "parental_log2": parental,
                "cis_log2": cis_value,
                "trans_log2": trans_value,
                "_parental_p": _sum_t(parental, [(variance(log_a), len(log_a)), (variance(log_b), len(log_b))]),
                "_cis_p": _one_sample(het_ratio),
                "_trans_p": _sum_t(
                    trans_value,
                    [(variance(het_ratio), len(het_ratio)), (variance(log_a), len(log_a)), (variance(log_b), len(log_b))],
                ),
                "n_heterograft": len(design["het"]),
                "n_homograft_a": len(homo_a),
                "n_homograft_b": len(homo_b),
                "baseline": design["baseline"],
            }
        )
    for field, target in (("_parental_p", "_parental_q"), ("_cis_p", "_cis_q"), ("_trans_p", "_trans_q")):
        for row, q in zip(rows, benjamini_hochberg([r[field] for r in rows])):
            row[target] = q
    for row in rows:
        row["category"] = category(row["_cis_q"], row["_trans_q"], row["_parental_q"], row["cis_log2"], row["trans_log2"])
        row["parental_padj"] = f"{row['_parental_q']:.4g}"
        row["cis_pvalue"] = f"{row['_cis_p']:.4g}"
        row["cis_padj"] = f"{row['_cis_q']:.4g}"
        row["trans_pvalue"] = f"{row['_trans_p']:.4g}"
        row["trans_padj"] = f"{row['_trans_q']:.4g}"
        for field in ("parental_log2", "cis_log2", "trans_log2"):
            row[field] = f"{row[field]:.4f}"
    return rows


# ----------------------------------------------------------------------------
# prepare
# ----------------------------------------------------------------------------


def prepare(args: argparse.Namespace) -> None:
    out = Path(args.out_dir)
    (out / "sets").mkdir(parents=True, exist_ok=True)
    notes: list[str] = []
    de = read_tsv(args.de_all)
    targets = read_tsv(args.targets) if args.targets else []
    cand: dict[str, dict[str, str]] = defaultdict(dict)
    for row in targets:
        key = locus_key(row.get("locus_id") or "")
        if key:
            cand[row.get("species_id") or ""][key] = row.get("gene") or row.get("locus_id") or ""

    sets = de_sets(de, args.contrasts, args.padj, args.lfc, args.max_genes)
    sets += candidate_module_sets(
        read_tsv(args.modules) if args.modules else [],
        read_tsv(args.traits) if args.traits else [],
        cand,
        args.trait_classes,
        args.min_r,
        args.max_genes,
        max_modules=args.max_modules,
        scope=args.module_scope,
    )
    if not any(s["kind"].startswith("de_") for s in sets):
        notes.append(f"No DESeq2 results for the contrasts {args.contrasts}. Those contrasts need samples with that control class.")
    if not any(s["kind"] == "module" for s in sets):
        if args.module_scope == "traits":
            notes.append(f"No WGCNA module correlates (|r| ≥ {args.min_r:g}, p < {ALPHA}) with {args.trait_classes}.")
        else:
            notes.append(f"No WGCNA module matched scope '{args.module_scope}' (check wgcna_modules.tsv).")

    pairs = {sp: (genome, gff) for sp, genome, gff in assembly_pairs(args.genome, args.gff) if sp}
    genomes: dict[str, dict[str, str]] = {}
    locations: dict[str, dict] = {}

    def promoter(species: str, gene: str) -> str:
        if species not in pairs:
            return ""
        if species not in genomes:
            genomes[species] = read_fasta(pairs[species][0])
            locations[species] = gff_genes(pairs[species][1])
        loc = locations[species].get(gene)
        seq = upstream_sequence(genomes[species], loc, args.upstream) if loc else ""
        return seq if _usable(seq) else ""

    rows = []
    for item in sets:
        if item["species_id"] not in pairs:
            notes.append(f"{item['label']}: no genome + GFF3 for {item['species_id']}.")
            continue
        records = [(g, s) for g in item["genes"] if (s := promoter(item["species_id"], g))]
        control = [(g, s) for g in item["control_genes"] if g not in set(item["genes"]) and (s := promoter(item["species_id"], g))]
        if len(records) < args.min_genes or len(control) < args.min_genes:
            notes.append(f"{item['label']}: {len(records)} promoters ({len(control)} control); needs {args.min_genes}.")
            continue
        _write_fasta(out / "sets" / f"{item['set_id']}.fa", records)
        _write_fasta(out / "sets" / f"{item['set_id']}.control.fa", control)
        rows.append({**{k: item[k] for k in SET_FIELDS if k in item}, "n_promoters": len(records), "n_control": len(control),
                     "fasta": f"sets/{item['set_id']}.fa", "control": f"sets/{item['set_id']}.control.fa"})
    write_tsv(out / "reg_sets.tsv", rows, SET_FIELDS)
    (out / "known_elements.meme").write_text(known_elements_meme())

    maps = gene_maps([p for p in args.gff if p])
    members, singletons, _source = load_orthogroups(args.orthogroups, [])
    gene_ogs, copies, _single = orthogroup_index(members, singletons, maps)
    annotations = {sp: {locus_key(g): info for g, info in genes.items()} for sp, genes in annotation_maps(args.gff).items()}
    write_tsv(out / "families.tsv", gene_families(annotations, gene_ogs, copies), FAMILY_FIELDS)
    symbol_rows = [
        {"species_id": sp, "gene_key": key, "symbol": info.get("symbol") or ""}
        for sp, genes in annotations.items() for key, info in genes.items() if info.get("symbol")
    ]
    write_tsv(out / "symbols.tsv", symbol_rows, ("species_id", "gene_key", "symbol"))
    og_rows = [{"orthogroup": og, "species_id": sp, "gene_key": key} for og, by in copies.items() for sp, keys in by.items() for key in keys]
    write_tsv(out / "orthogroup_genes.tsv", og_rows, ("orthogroup", "species_id", "gene_key"))

    ct_rows: list[dict] = []
    table, columns = load_counts(args.counts) if args.counts else ({}, [])
    designs = cistrans_designs(read_tsv(args.samples) if args.samples else [], set(columns))
    if not copies:
        notes.append("No orthogroup table, so the cis/trans split has no 1:1 orthologs to compare.")
    elif not designs:
        notes.append("No study has two or more heterograft runs split by EAGLE-RC plus two homografts (or intact plants) of each partner, so the cis/trans split was skipped.")
    for design in designs:
        ct_rows.extend(cistrans(design, table, copies, cand))
    rng = random.Random(1)
    cis_rows = [r for r in ct_rows if r["category"] in {"cis only", "cis + trans", "cis x trans"} and abs(float(r["cis_log2"])) >= CIS_LFC]
    conserved = [r for r in ct_rows if r["category"] == "conserved"]
    rng.shuffle(conserved)
    chosen = cis_rows[: args.max_pairs // 2]
    chosen += conserved[: max(min(200, len(conserved)), args.max_pairs - len(chosen))]
    picked = {id(r) for r in chosen}
    chosen += [r for r in ct_rows if r["is_candidate"] == "yes" and id(r) not in picked]
    records = []
    for index, row in enumerate(ct_rows, 1):
        row["pair_id"] = f"p{index}"
        row["scanned"] = "no"
    for row in chosen:
        sa, sb = promoter(row["species_a"], row["gene_a"]), promoter(row["species_b"], row["gene_b"])
        if sa and sb:
            row["scanned"] = "yes"
            records.append((f"{row['pair_id']}__A", sa))
            records.append((f"{row['pair_id']}__B", sb))
    if records:
        _write_fasta(out / "cistrans_promoters.fa", records)
    else:
        (out / "cistrans_promoters.fa").write_text("")
    write_tsv(out / "regulation_cistrans.tsv", ct_rows, CISTRANS_FIELDS)

    # Candidate genes and all orthologs across every species with a genome + GFF3,
    # scanned by FIMO to measure cross-species promoter motif conservation.
    og_labels: dict[str, str] = {}
    og_cand_keys: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in targets:
        og = (row.get("Orthogroup") or "").strip()
        sp = (row.get("species_id") or "").strip()
        key = locus_key(row.get("locus_id") or "")
        gene = (row.get("gene") or "").strip()
        if not og:
            og = f"single_{sp}_{key}" if key else ""
        if not og:
            continue
        if gene and (og not in og_labels or "(" not in og_labels[og] or sp == "Ath"):
            og_labels[og] = gene
        if sp and key:
            og_cand_keys[og].add((sp, key))
    cand_fasta: list[tuple[str, str]] = []
    cand_meta: list[dict] = []
    for og in sorted(og_cand_keys):
        by_sp: dict[str, list[str]] = defaultdict(list)
        if og in copies:
            for sp, keys in copies[og].items():
                by_sp[sp].extend(sorted(keys))
        for sp, key in sorted(og_cand_keys[og]):
            if key not in by_sp[sp]:
                by_sp[sp].insert(0, key)
        for sp in sorted(by_sp):
            if sp not in pairs:
                continue
            seen_keys: set[str] = set()
            ordered = sorted(
                by_sp[sp],
                key=lambda k: ((sp, k) not in og_cand_keys[og], k),
            )
            added = 0
            for key in ordered:
                if key in seen_keys or added >= 20:
                    continue
                seen_keys.add(key)
                seq = promoter(sp, key)
                if not seq:
                    continue
                seq_id = f"c{len(cand_fasta) + 1}"
                cand_fasta.append((seq_id, seq))
                cand_meta.append(
                    {
                        "seq_id": seq_id,
                        "orthogroup": og,
                        "gene_label": og_labels.get(og, og),
                        "species_id": sp,
                        "gene_key": key,
                        "is_candidate": "yes" if (sp, key) in og_cand_keys[og] else "no",
                        "promoter_len": len(seq),
                    }
                )
                added += 1
    if cand_fasta:
        _write_fasta(out / "candidate_promoters.fa", cand_fasta)
    else:
        (out / "candidate_promoters.fa").write_text("")
    write_tsv(out / "candidate_promoters.tsv", cand_meta, CAND_SEQ_FIELDS)

    (out / "reg_notes.txt").write_text("\n".join(notes) + ("\n" if notes else ""))
    print(f"[regulation] {len(rows)} motif sets, {len(ct_rows)} ortholog pairs in {len(designs)} cis/trans designs, "
          f"{len(records) // 2} pairs scanned, {len(cand_fasta)} candidate/ortholog promoters across "
          f"{len(og_cand_keys)} orthogroups", flush=True)


# ----------------------------------------------------------------------------
# render: parsing MEME-suite outputs
# ----------------------------------------------------------------------------


def parse_sea(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    header: list[str] = []
    rows = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if not header:
            header = [p.strip() for p in parts]
            continue
        rows.append(dict(zip(header, parts)))
    return rows


def parse_fimo(path: Path) -> dict[str, set[str]]:
    """Motif ids found in each scanned promoter (sequence name)."""
    found: dict[str, set[str]] = defaultdict(set)
    if not path.is_file():
        return found
    header: list[str] = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.strip() or (header and line.startswith("#")):
            continue
        parts = line.lstrip("#").split("\t")
        if not header:
            header = [p.strip() for p in parts]
            continue
        row = dict(zip(header, parts))
        motif, seq = row.get("motif_id") or row.get("pattern name") or "", row.get("sequence_name") or row.get("sequence name") or ""
        if motif and seq:
            found[seq].add(motif)
    return found


def parse_fimo_hits(path: Path) -> dict[str, dict[str, list[tuple[int, int, str, float, float]]]]:
    """Detailed FIMO hits: seq_id -> motif_id -> [(start, stop, strand, pvalue, qvalue), ...]."""
    hits: dict[str, dict[str, list[tuple[int, int, str, float, float]]]] = defaultdict(lambda: defaultdict(list))
    if not path.is_file():
        return hits
    header: list[str] = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.strip() or (header and line.startswith("#")):
            continue
        parts = line.lstrip("#").split("\t")
        if not header:
            header = [p.strip() for p in parts]
            continue
        row = dict(zip(header, parts))
        motif = row.get("motif_id") or row.get("pattern name") or ""
        seq = row.get("sequence_name") or row.get("sequence name") or ""
        if not motif or not seq:
            continue
        start = int(float(row.get("start") or 0))
        stop = int(float(row.get("stop") or start))
        strand = (row.get("strand") or "+").strip()
        pval = _float(row.get("p-value") or row.get("pvalue"), 1.0) or 1.0
        qval = _float(row.get("q-value") or row.get("qvalue"), 1.0) or 1.0
        hits[seq][motif].append((start, stop, strand, pval, qval))
    return hits


def motif_conservation(
    cand_seqs: list[dict],
    fimo_hits: dict[str, dict[str, list[tuple[int, int, str, float, float]]]],
    names: dict[str, str],
    fam_fn,
    sea_rows: list[dict],
    sets: list[dict],
    net: dict[tuple[str, str], dict[str, tuple[str, float]]],
    max_motifs_view: int = 40,
) -> tuple[list[dict], list[dict]]:
    """Cross-species motif conservation per candidate orthogroup.

    Returns (tsv_rows, view_groups) where view_groups feeds the interactive HTML matrix.
    """
    if not cand_seqs:
        return [], []
    # Map (study, species, module) -> set of enriched motif IDs (SEA q < ALPHA).
    set_meta = {s["set_id"]: s for s in sets}
    mod_enriched: dict[tuple[str, str, str], set[str]] = defaultdict(set)
    for row in sea_rows:
        q = _float(row.get("qvalue"), 1.0)
        if q is None or q >= ALPHA:
            continue
        sm = set_meta.get(row.get("set_id") or "")
        if sm and sm.get("kind") == "module" and sm.get("module"):
            mod_enriched[(sm.get("study_id") or "", sm.get("species_id") or "", sm["module"])].add(row["motif"])

    # Map (species, gene_key) -> set of (study, species, module).
    gene_mods: dict[tuple[str, str], set[tuple[str, str, str]]] = defaultdict(set)
    for (study, sp), by_gene in net.items():
        for gkey, (mod, _kme) in by_gene.items():
            if mod and mod not in UNASSIGNED_MODULES:
                gene_mods[(sp, gkey)].add((study, sp, mod))

    by_og: dict[str, list[dict]] = defaultdict(list)
    for row in cand_seqs:
        by_og[row["orthogroup"]].append(row)

    tsv_rows: list[dict] = []
    view_groups: list[dict] = []
    for og in sorted(by_og):
        og_seqs = by_og[og]
        gene_label = og_seqs[0].get("gene_label") or og
        species_list = sorted({r["species_id"] for r in og_seqs})
        n_total = len(species_list)
        enriched_for_og: dict[str, set[str]] = defaultdict(set)
        for r in og_seqs:
            for mkey in gene_mods.get((r["species_id"], r["gene_key"]), ()):
                for motif in mod_enriched.get(mkey, ()):
                    enriched_for_og[motif].add(f"{mkey[1]}:{mkey[2]}")

        # motif -> species -> list of (gene_key, count, min_dist, best_p, best_q)
        per_motif: dict[str, dict[str, list[tuple[str, int, int, float, float]]]] = defaultdict(lambda: defaultdict(list))
        for r in og_seqs:
            seq_id = r["seq_id"]
            plen = int(float(r.get("promoter_len") or 0))
            sp = r["species_id"]
            gkey = r["gene_key"]
            for motif, mhits in fimo_hits.get(seq_id, {}).items():
                if not mhits:
                    continue
                dists = [max(0, plen - stop) if plen > 0 else start for start, stop, _st, _p, _q in mhits]
                best_p = min(p for _s, _e, _st, p, _q in mhits)
                best_q = min(q for _s, _e, _st, _p, q in mhits)
                per_motif[motif][sp].append((gkey, len(mhits), min(dists), best_p, best_q))

        candidates = sorted(set(per_motif) | set(enriched_for_og))
        og_entries = []
        min_keep = 2 if n_total >= 2 else 1
        for motif in candidates:
            sp_map = per_motif.get(motif, {})
            n_hit = len(sp_map)
            is_enr = motif in enriched_for_og
            if not is_enr and n_hit < min_keep:
                continue
            sp_dists = []
            best_p = 1.0
            best_q = 1.0
            summary_bits = []
            cells = {}
            for sp in species_list:
                loci = sp_map.get(sp, [])
                if not loci:
                    continue
                total_hits = sum(c for _g, c, _d, _p, _q in loci)
                closest = min(d for _g, _c, d, _p, _q in loci)
                sp_p = min(p for _g, _c, _d, p, _q in loci)
                sp_q = min(q for _g, _c, _d, _p, q in loci)
                sp_dists.append(closest)
                best_p = min(best_p, sp_p)
                best_q = min(best_q, sp_q)
                summary_bits.append(f"{sp}:{total_hits}@-{closest}bp")
                loci_sorted = sorted(loci, key=lambda x: (x[3], x[2]))
                detail = "; ".join(f"{g}: {c}x, -{d}bp, p={_pfmt(p)}" for g, c, d, p, _q in loci_sorted[:6])
                if len(loci_sorted) > 6:
                    detail += f" (+{len(loci_sorted) - 6} more)"
                cells[sp] = {"n": total_hits, "d": closest, "p": _pfmt(sp_p), "tip": detail}
            sp_dists.sort()
            if sp_dists:
                mid = len(sp_dists) // 2
                med_dist = sp_dists[mid] if len(sp_dists) % 2 else round((sp_dists[mid - 1] + sp_dists[mid]) / 2)
            else:
                med_dist = ""
            mname = names.get(motif, motif)
            family = fam_fn(motif)
            enr_mods = ";".join(sorted(enriched_for_og.get(motif, ())))
            row = {
                "orthogroup": og,
                "gene_label": gene_label,
                "motif": motif,
                "name": mname,
                "family": family,
                "n_species_total": n_total,
                "n_species_hit": n_hit,
                "conservation_frac": f"{(n_hit / n_total):.3f}" if n_total else "0.000",
                "in_module_enriched": "yes" if is_enr else "no",
                "enriched_modules": enr_mods,
                "median_distance_bp": str(med_dist),
                "best_pvalue": _pfmt(best_p) if n_hit else "",
                "best_qvalue": _pfmt(best_q) if n_hit else "",
                "species_summary": ";".join(summary_bits),
            }
            og_entries.append((not is_enr, -n_hit, best_p, motif, row, cells))
        og_entries.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
        for _a, _b, _c, _d, row, _cells in og_entries:
            tsv_rows.append(row)
        if og_entries:
            n_enr = sum(1 for x in og_entries if not x[0])
            view_rows = []
            for _a, _b, _c, motif, row, cells in og_entries[:max_motifs_view]:
                view_rows.append(
                    {
                        "m": motif,
                        "name": row["name"],
                        "fam": row["family"],
                        "enr": row["in_module_enriched"] == "yes",
                        "mods": row["enriched_modules"],
                        "hit": row["n_species_hit"],
                        "tot": row["n_species_total"],
                        "med": row["median_distance_bp"],
                        "p": row["best_pvalue"],
                        "cells": cells,
                    }
                )
            view_groups.append(
                {
                    "og": og,
                    "label": gene_label,
                    "species": species_list,
                    "n_total_motifs": len(og_entries),
                    "n_enr": n_enr,
                    "rows": view_rows,
                }
            )
    view_groups.sort(key=lambda g: (-g["n_enr"], -g["n_total_motifs"], g["label"], g["og"]))
    return tsv_rows, view_groups


def binom_two_sided(k: int, n: int) -> float:
    if n == 0:
        return 1.0
    probs = [math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - n * math.log(2)) for i in range(n + 1)]
    observed = probs[k]
    return min(1.0, sum(p for p in probs if p <= observed * (1 + 1e-9)))


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    n = a + b + c + d
    row1, col1 = a + b, a + c
    if n == 0 or row1 == 0 or col1 == 0 or row1 == n or col1 == n:
        return 1.0

    def logp(k: int) -> float:
        return (math.lgamma(col1 + 1) - math.lgamma(k + 1) - math.lgamma(col1 - k + 1)
                + math.lgamma(n - col1 + 1) - math.lgamma(row1 - k + 1) - math.lgamma(n - col1 - row1 + k + 1)
                - (math.lgamma(n + 1) - math.lgamma(row1 + 1) - math.lgamma(n - row1 + 1)))

    low, high = max(0, row1 + col1 - n), min(row1, col1)
    observed = logp(a)
    return min(1.0, sum(math.exp(logp(k)) for k in range(low, high + 1) if logp(k) <= observed + 1e-9))


def turnover(ct_rows: list[dict], fimo: dict[str, set[str]]) -> list[dict]:
    """Per motif: among cis-divergent pairs, is the motif found only in the higher-expressed ortholog more often?"""
    scanned = [r for r in ct_rows if r.get("scanned") == "yes"]
    cis_rows = [r for r in scanned if r["category"] in {"cis only", "cis + trans", "cis x trans"} and abs(_float(r["cis_log2"], 0.0) or 0.0) >= CIS_LFC]
    conserved = [r for r in scanned if r["category"] == "conserved"]
    motifs = sorted({m for found in fimo.values() for m in found})
    out = []
    for motif in motifs:
        higher = lower = differ = 0
        for row in cis_rows:
            in_a, in_b = motif in fimo.get(f"{row['pair_id']}__A", ()), motif in fimo.get(f"{row['pair_id']}__B", ())
            if in_a == in_b:
                continue
            differ += 1
            a_higher = (_float(row["cis_log2"], 0.0) or 0.0) > 0
            if in_a == a_higher:
                higher += 1
            else:
                lower += 1
        cons_differ = sum(
            1 for row in conserved
            if (motif in fimo.get(f"{row['pair_id']}__A", ())) != (motif in fimo.get(f"{row['pair_id']}__B", ()))
        )
        out.append(
            {
                "motif": motif,
                "cis_pairs": len(cis_rows),
                "cis_pairs_differ": differ,
                "gain_in_higher": higher,
                "gain_in_lower": lower,
                "_direction_p": binom_two_sided(higher, higher + lower),
                "conserved_pairs": len(conserved),
                "conserved_pairs_differ": cons_differ,
                "turnover_pvalue": f"{fisher_two_sided(differ, len(cis_rows) - differ, cons_differ, len(conserved) - cons_differ):.4g}",
            }
        )
    for row, q in zip(out, benjamini_hochberg([r["_direction_p"] for r in out])):
        row["direction_pvalue"] = f"{row['_direction_p']:.4g}"
        row["direction_qvalue"] = f"{q:.4g}"
    return sorted(out, key=lambda r: (_float(r["direction_qvalue"], 1.0), -(r["gain_in_higher"] + r["gain_in_lower"])))


# ----------------------------------------------------------------------------
# render: TF support
# ----------------------------------------------------------------------------


def tf_support(
    set_row: dict,
    motif: str,
    name: str,
    family: str,
    exact_ogs: set[str],
    og_genes: dict[str, dict[str, set[str]]],
    families: dict[tuple[str, str], str],
    de_index: dict[tuple[str, str, str], dict[str, dict]],
    modules: dict[tuple[str, str], dict[str, tuple[str, float]]],
    symbols: dict[tuple[str, str], str],
) -> dict:
    species, study, contrast = set_row["species_id"], set_row["study_id"], set_row["contrast"]
    exact = sorted({g for og in exact_ogs for g in og_genes.get(og, {}).get(species, set())})
    family_genes = sorted(g for (sp, g), fam in families.items() if sp == species and fam == family) if family else []
    de_rows = de_index.get((study, species, contrast), {}) if contrast else {}

    def stats(gene: str) -> tuple[float | None, float | None]:
        row = de_rows.get(gene) or {}
        return _float(row.get("log2_fold_change")), _float(row.get("padj"))

    best_exact = min(exact, key=lambda g: (stats(g)[1] is None, stats(g)[1] or 1.0), default="")
    lfc, q = stats(best_exact) if best_exact else (None, None)
    tested = [g for g in family_genes if g in de_rows]
    up = [g for g in tested if (stats(g)[1] or 1) < ALPHA and (stats(g)[0] or 0) > 0]
    down = [g for g in tested if (stats(g)[1] or 1) < ALPHA and (stats(g)[0] or 0) < 0]
    net = modules.get((study, species), {})
    in_module = [g for g in family_genes if set_row["module"] and net.get(g, ("", 0))[0] == set_row["module"]]
    best_mod = max(in_module, key=lambda g: net[g][1], default="")
    support = []
    if q is not None and q < ALPHA:
        direction = "up" if (lfc or 0) > 0 else "down"
        same = (direction == "up") == (set_row["kind"] == "de_up")
        support.append(f"TF ortholog {direction} ({'same' if same else 'opposite'} direction as targets)")
    if up or down:
        support.append(f"{len(up)} family genes up, {len(down)} down")
    if best_mod and net[best_mod][1] >= 0.7:
        best_label = symbols.get((species, best_mod)) or best_mod
        support.append(f"{best_label} in module (kME {net[best_mod][1]:.2f})")
    label = lambda g: f"{symbols.get((species, g)) or g}"  # noqa: E731
    return {
        "set_id": set_row["set_id"],
        "motif": motif,
        "name": name,
        "family": family,
        "species_id": species,
        "study_id": study,
        "contrast": contrast,
        "tf_orthologs": ";".join(label(g) for g in exact),
        "tf_ortholog_best": label(best_exact) if best_exact else "",
        "tf_ortholog_lfc": f"{lfc:.2f}" if lfc is not None else "",
        "tf_ortholog_padj": f"{q:.3g}" if q is not None else "",
        "family_tested": len(tested),
        "family_up": ";".join(label(g) for g in up),
        "family_down": ";".join(label(g) for g in down),
        "family_in_module": len(in_module),
        "best_family_gene": label(best_mod) if best_mod else "",
        "best_family_kme": f"{net[best_mod][1]:.2f}" if best_mod else "",
        "support": "; ".join(support) if support else "no TF-level support",
    }


# ----------------------------------------------------------------------------
# render: figures
# ----------------------------------------------------------------------------


def _pfmt(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.1e}" if value < 0.001 else f"{value:.3f}"


def mini_logo(db: dict[str, dict], motif: str, title: str) -> str:
    entry = db.get(motif) or {}
    if not entry.get("matrix"):
        return ""
    return logo_svg(entry["matrix"], entry.get("nsites", 20), title, compact=True)


def scatter_svg(rows: list[dict], limit: float = 6.0, size: int = 420) -> str:
    pad = 44
    plot = size - pad - 12

    def xy(px: float, py: float) -> tuple[float, float]:
        cx = max(-limit, min(limit, px))
        cy = max(-limit, min(limit, py))
        return pad + (cx + limit) / (2 * limit) * plot, 12 + (limit - cy) / (2 * limit) * plot

    out = [f'<svg class="ct-plot" viewBox="0 0 {size} {size}" width="{size}" height="{size}" role="img" aria-label="cis versus parental log2 ratio">']
    out.append(f'<rect x="{pad}" y="12" width="{plot}" height="{plot}" fill="#fffdf8" stroke="#d8d0c2"/>')
    for tick in range(-int(limit), int(limit) + 1, 2):
        x, y = xy(tick, tick)
        out.append(f'<line x1="{x:.1f}" y1="{12 + plot}" x2="{x:.1f}" y2="{16 + plot}" stroke="#5e584e"/>'
                   f'<text x="{x:.1f}" y="{28 + plot}" font-size="10" text-anchor="middle" fill="#5e584e">{tick}</text>'
                   f'<line x1="{pad - 4}" y1="{y:.1f}" x2="{pad}" y2="{y:.1f}" stroke="#5e584e"/>'
                   f'<text x="{pad - 6}" y="{y + 3:.1f}" font-size="10" text-anchor="end" fill="#5e584e">{tick}</text>')
    x0, y0 = xy(-limit, 0)
    x1, _ = xy(limit, 0)
    out.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y0:.1f}" stroke="#8f887c" stroke-dasharray="4 3"/>')
    a, b = xy(-limit, -limit), xy(limit, limit)
    out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="#8f887c" stroke-dasharray="4 3"/>')
    out.append(f'<text x="{pad + plot / 2}" y="{size - 2}" font-size="11" text-anchor="middle" fill="#2d2a26">homografts: log2(A / B) = cis + trans</text>')
    out.append(f'<text transform="translate(12 {12 + plot / 2}) rotate(-90)" font-size="11" text-anchor="middle" fill="#2d2a26">inside heterograft: log2(A / B) = cis</text>')
    ordered = sorted(rows, key=lambda r: (r["category"] != "conserved", r["is_candidate"] == "yes"))
    for row in ordered:
        x, y = xy(_float(row["parental_log2"], 0.0) or 0.0, _float(row["cis_log2"], 0.0) or 0.0)
        color = OKABE.get(row["category"], "#999")
        r = 4.5 if row["is_candidate"] == "yes" else 2.2
        stroke = ' stroke="#111" stroke-width="1"' if row["is_candidate"] == "yes" else ""
        title = f"{row['name'] or row['gene_a']} / {row['gene_b']}: {row['category']}, cis {row['cis_log2']}, trans {row['trans_log2']}"
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" fill-opacity="0.75"{stroke}><title>{esc(title)}</title></circle>')
        if row["is_candidate"] == "yes":
            out.append(f'<text x="{x + 6:.1f}" y="{y - 5:.1f}" font-size="10" fill="#111">{esc(row["name"])}</text>')
    out.append("</svg>")
    return "".join(out)


_STYLE = """
<style>
  .reg-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 1rem; align-items: start; }
  table.homer { border-collapse: collapse; margin: 0.4rem 0 0.9rem; }
  table.homer th, table.homer td { padding: 0.3rem 0.55rem; border-bottom: 1px solid var(--line); vertical-align: middle; }
  table.homer td.name { white-space: nowrap; }
  table.homer td.name small { display: block; color: var(--muted); }
  table.homer td.num, table.homer th.num { text-align: right; font-variant-numeric: tabular-nums; }
  table.homer tr.strong td { background: #f3f8f2; }
  .mini-logo { display: block; height: 40px; width: auto; }
  .mini-logo text, .meme-logo text { font-family: "Helvetica Neue", Arial, sans-serif; }
  .db-matches { display: flex; flex-wrap: wrap; gap: 0.6rem 1rem; }
  .db-logo { margin: 0; }
  .db-logo figcaption { font-size: 0.8rem; border-bottom: 1px solid #8f887c; margin-bottom: 0.2rem; white-space: nowrap; }
  .db-logo small { display: block; color: var(--muted); font-size: 0.7rem; border-top: 1px solid #8f887c; margin-top: 0.2rem; }
  .support { font-size: 0.8rem; }
  .support.yes { color: #1d5e3a; font-weight: 600; }
  .ct-legend span { display: inline-flex; align-items: center; gap: 0.3rem; margin-right: 0.8rem; font-size: 0.8rem; }
  .ct-legend i { width: 0.75rem; height: 0.75rem; border-radius: 50%; display: inline-block; }
  .reg-notes li { color: var(--muted); font-size: 0.85rem; }
  .meme-card { background: #fffdf8; border: 1px solid var(--line); border-radius: 10px; padding: 0.6rem 0.75rem; }
  .meme-card h4 { margin: 0 0 0.2rem; font-size: 0.95rem; }
  .meme-logo { display: block; max-width: 100%; height: auto; }
  .cons-bar { display: flex; flex-wrap: wrap; gap: 0.75rem 1.25rem; align-items: center; margin: 0.4rem 0 0.8rem; }
  .cons-bar select { font: inherit; background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.35rem 0.55rem; color: var(--ink); max-width: 100%; }
  .cons-bar label { display: inline-flex; align-items: center; gap: 0.35rem; font-size: 0.88rem; color: var(--ink); }
  .cons-cell { text-align: center; font-variant-numeric: tabular-nums; font-size: 0.82rem; border-radius: 4px; padding: 0.25rem 0.4rem; }
  .cons-cell.miss { color: var(--muted); }
  .cons-cell.hit1 { background: #e3f0e5; color: #163a24; }
  .cons-cell.hit2 { background: #c1dfc7; color: #12331f; font-weight: 600; }
  .cons-cell.hit3 { background: #8fc49c; color: #0e2918; font-weight: 700; }
  .cons-badge { display: inline-block; font-size: 0.72rem; padding: 0.08rem 0.4rem; border-radius: 999px; background: #1d5e3a; color: #fff; font-weight: 600; }
</style>
"""


def render(directory: Path, de: list[dict], modules: list[dict], motif_path: Path) -> tuple[str, dict[str, list[dict]]]:
    sets = read_tsv(directory / "reg_sets.tsv")
    db = motif_db(str(motif_path)) if motif_path.is_file() else {}
    names = {motif: entry.get("name") or motif for motif, entry in db.items()}
    families = {(r["species_id"], r["gene_key"]): r["family"] for r in read_tsv(directory / "families.tsv")}
    symbol_rows = read_tsv(directory / "symbols.tsv")
    symbols = {(r["species_id"], r["gene_key"]): r["symbol"] for r in symbol_rows}
    by_symbol: dict[str, tuple[str, str]] = {}
    for r in symbol_rows:
        current = by_symbol.get(r["symbol"].upper())
        if current is None or r["species_id"] == "Ath":
            by_symbol[r["symbol"].upper()] = (r["species_id"], r["gene_key"])
    og_genes: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    gene_og: dict[tuple[str, str], set[str]] = defaultdict(set)
    for r in read_tsv(directory / "orthogroup_genes.tsv"):
        og_genes[r["orthogroup"]][r["species_id"]].add(r["gene_key"])
        gene_og[(r["species_id"], r["gene_key"])].add(r["orthogroup"])
    de_index: dict[tuple[str, str, str], dict[str, dict]] = defaultdict(dict)
    for row in de:
        de_index[(row.get("study_id") or "", row.get("species_id") or "", row.get("contrast") or "")][locus_key(row.get("gene_id") or "")] = row
    net: dict[tuple[str, str], dict[str, tuple[str, float]]] = defaultdict(dict)
    for row in modules:
        net[(row.get("study_id") or "", row.get("species_id") or "")][locus_key(row.get("gene_id") or "")] = (
            row.get("module") or "", abs(_float(row.get("kME"), 0.0) or 0.0))

    def fam(motif: str) -> str:
        return motif_family(names.get(motif, motif), by_symbol, families)

    def exact_ogs(motif: str) -> set[str]:
        first = re.split(r"[\s/:(]+", names.get(motif, motif).strip())[0].upper()
        hit = by_symbol.get(first)
        return gene_og.get(hit, set()) if hit else set()

    sea_rows: list[dict] = []
    tf_rows: list[dict] = []
    sections = []
    for item in sets:
        results = parse_sea(directory / "sea" / f"{item['set_id']}.tsv")
        enriched = []
        for row in results:
            motif = (row.get("ID") or "").strip()
            q = _float(row.get("QVALUE"))
            if not motif or q is None:
                continue
            out = {
                "set_id": item["set_id"], "study_id": item["study_id"], "species_id": item["species_id"], "kind": item["kind"],
                "contrast": item["contrast"], "module": item["module"], "motif": motif,
                "name": names.get(motif, (row.get("ALT_ID") or motif).strip()), "family": fam(motif),
                "tp": row.get("TP", ""), "tp_pct": row.get("TP%", ""), "fp": row.get("FP", ""), "fp_pct": row.get("FP%", ""),
                "enrichment": row.get("ENR_RATIO", ""), "pvalue": row.get("PVALUE", ""), "qvalue": row.get("QVALUE", ""),
            }
            sea_rows.append(out)
            if q < ALPHA:
                enriched.append(out)
                tf_rows.append(tf_support(item, motif, out["name"], out["family"], exact_ogs(motif), og_genes, families,
                                          de_index, net, symbols))
        support_by = {r["motif"]: r for r in tf_rows if r["set_id"] == item["set_id"]}
        table_rows = []
        for out in enriched[:25]:
            sup = support_by.get(out["motif"], {})
            yes = sup.get("support", "no TF-level support") != "no TF-level support"
            label = f"{out['name']}({out['family']})" if out["family"] else out["name"]
            table_rows.append(
                f'<tr class="{"strong" if yes else ""}"><td class="name">{esc(label)}<small>{esc(out["motif"])}</small></td>'
                f'<td>{mini_logo(db, out["motif"], label)}</td>'
                f'<td class="num">{esc(_pfmt(_float(out["qvalue"])))}</td>'
                f'<td class="num">{esc(out["tp"])} ({esc(out["tp_pct"])}%)</td><td class="num">{esc(out["fp_pct"])}%</td>'
                f'<td class="num">{esc(out["enrichment"])}</td>'
                f'<td class="support{" yes" if yes else ""}">{esc(sup.get("support", ""))}</td></tr>'
            )
        streme = motif_db(str(directory / "streme" / item["set_id"] / "streme.txt"))
        matches = parse_tomtom_all(directory / "tomtom_streme" / item["set_id"] / "tomtom.tsv")
        denovo = []
        for motif, entry in list(streme.items())[:5]:
            figures = "".join(_db_figure(m, db, names) for m in matches.get(motif, []))
            denovo.append(
                f'<div class="meme-card"><h4>{esc(motif)}</h4><p class="note">{entry.get("nsites", "")} sites</p>'
                f'{logo_svg(entry["matrix"], entry.get("nsites", 20), motif)}'
                + (f'<p class="note">Closest known motifs</p><div class="db-matches">{figures}</div>' if figures else "")
                + "</div>"
            )
        sections.append(
            f'<h3 id="{esc(item["set_id"])}">{esc(item["label"])}</h3>'
            f'<p class="note">{esc(item["n_promoters"])} promoters against {esc(item["n_control"])} control promoters.</p>'
            + (
                '<table class="homer"><thead><tr><th>Motif (family)</th><th>Logo</th><th class="num">q-value</th>'
                '<th class="num">Set promoters</th><th class="num">Control</th><th class="num">Enrichment</th>'
                f'<th>Does the TF family respond?</th></tr></thead><tbody>{"".join(table_rows)}</tbody></table>'
                if table_rows else '<p class="note">SEA found no known motif with q &lt; 0.05 in this set.</p>'
            )
            + (f'<h4>De novo (STREME)</h4><div class="reg-grid">{"".join(denovo)}</div>' if denovo else "")
        )

    cand_seqs = read_tsv(directory / "candidate_promoters.tsv")
    cand_fimo = parse_fimo_hits(directory / "fimo_candidates.tsv") if (directory / "fimo_candidates.tsv").is_file() else {}
    cons_rows, cons_groups = motif_conservation(cand_seqs, cand_fimo, names, fam, sea_rows, sets, net) if cand_seqs else ([], [])
    cons_html = ""
    if cons_groups:
        payload = json.dumps(cons_groups, separators=(",", ":")).replace("</", "<\\/")
        opts = "".join(
            f'<option value="{idx}">{esc(g["label"])} ({esc(g["og"])}) — '
            f'{g["n_total_motifs"]} motifs'
            + (f', {g["n_enr"]} module-enriched' if g["n_enr"] else "")
            + "</option>"
            for idx, g in enumerate(cons_groups)
        )
        cons_html = (
            '<div class="cons-bar">'
            f'<label>Candidate gene <select id="cons-select">{opts}</select></label>'
            '<label><input type="checkbox" id="cons-enr-only"> Module-enriched motifs only</label>'
            '<span class="note" id="cons-note"></span>'
            "</div>"
            '<div class="scroller"><table class="homer" id="cons-table"><thead></thead><tbody></tbody></table></div>'
            f'<script type="application/json" id="cons-data">{payload}</script>'
            "<script>(function(){"
            'const groups=JSON.parse(document.getElementById("cons-data").textContent);'
            'const sel=document.getElementById("cons-select");'
            'const chk=document.getElementById("cons-enr-only");'
            'const note=document.getElementById("cons-note");'
            'const thead=document.querySelector("#cons-table thead");'
            'const tbody=document.querySelector("#cons-table tbody");'
            'function esc(s){return String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");}'
            'function draw(){'
            'const g=groups[Number(sel.value)]||groups[0]; if(!g) return;'
            'const rows=chk.checked?g.rows.filter(r=>r.enr):g.rows;'
            'note.textContent="Showing "+rows.length+" of "+g.n_total_motifs+" motifs (top "+g.rows.length+" stored; full table in regulation_conservation.tsv).";'
            'thead.innerHTML="<tr><th>Motif (family)</th><th>Module?</th><th class=\\"num\\">Species</th><th class=\\"num\\">Median dist</th><th class=\\"num\\">Best p</th>"'
            '+g.species.map(sp=>"<th>"+esc(sp)+"</th>").join("")+"</tr>";'
            'if(!rows.length){tbody.innerHTML="<tr><td colspan=\\""+(5+g.species.length)+"\\" class=\\"note\\">No motifs match this filter for "+esc(g.label)+".</td></tr>";return;}'
            'tbody.innerHTML=rows.map(r=>{'
            'const fam=r.fam?" ("+esc(r.fam)+")":"";'
            'const badge=r.enr?"<span class=\\"cons-badge\\" title=\\""+esc(r.mods)+"\\">"+esc(r.mods)+"</span>":"<span class=\\"note\\">—</span>";'
            'const cells=g.species.map(sp=>{'
            'const c=r.cells[sp]; if(!c) return "<td class=\\"cons-cell miss\\">—</td>";'
            'const cls=c.n>=3?"hit3":(c.n===2?"hit2":"hit1");'
            'return "<td class=\\"cons-cell "+cls+"\\" title=\\""+esc(c.tip)+"\\">"+c.n+" · -"+c.d+" bp</td>";'
            '}).join("");'
            'const med=r.med!==""?"-"+esc(r.med)+" bp":"—";'
            'return "<tr class=\\""+(r.enr?"strong":"")+"\\"><td class=\\"name\\">"+esc(r.name)+fam+"<small>"+esc(r.m)+"</small></td>"'
            '+"<td>"+badge+"</td><td class=\\"num\\">"+r.hit+"/"+r.tot+"</td><td class=\\"num\\">"+med+"</td><td class=\\"num\\">"+esc(r.p)+"</td>"+cells+"</tr>";'
            '}).join("");'
            '}'
            'sel.addEventListener("change",function(){const g=groups[Number(sel.value)]; if(g) chk.checked=g.n_enr>0; draw();});'
            'chk.addEventListener("change",draw);'
            'if(groups[0]) chk.checked=groups[0].n_enr>0;'
            'draw();'
            "})();</script>"
        )

    ct_rows = read_tsv(directory / "regulation_cistrans.tsv")
    fimo = parse_fimo(directory / "fimo.tsv")
    turn = turnover(ct_rows, fimo) if fimo else []
    for row in turn:
        row["name"] = names.get(row["motif"], row["motif"])
        row["family"] = fam(row["motif"])
    ct_html = ""
    if ct_rows:
        groups: dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
        for row in ct_rows:
            groups[(row["study_id"], row["condition"], row["species_a"], row["species_b"])].append(row)
        panels = []
        for (study, condition, a, b), rows in sorted(groups.items()):
            counts = Counter(r["category"] for r in rows)
            legend = "".join(f'<span><i style="background:{c}"></i>{esc(k)} ({counts.get(k, 0)})</span>' for k, c in OKABE.items())
            cands = sorted((r for r in rows if r["is_candidate"] == "yes"), key=lambda r: r["name"])
            cand_rows = "".join(
                f'<tr><td>{esc(r["name"])}</td><td>{esc(r["gene_a"])}</td><td>{esc(r["gene_b"])}</td>'
                f'<td class="num">{esc(r["parental_log2"][:6])}</td><td class="num">{esc(r["cis_log2"][:6])}</td>'
                f'<td class="num">{esc(_pfmt(_float(r["cis_padj"])))}</td><td class="num">{esc(r["trans_log2"][:6])}</td>'
                f'<td class="num">{esc(_pfmt(_float(r["trans_padj"])))}</td><td>{esc(r["category"])}</td></tr>'
                for r in cands
            )
            panels.append(
                f'<h3>{esc(study)} · {esc(condition.replace("_", " "))} · A = {esc(a)}, B = {esc(b)}</h3>'
                f'<p class="note">{len(rows)} 1:1 ortholog pairs with a mean normalized count ≥ {MIN_NORMALIZED:g}; {rows[0]["n_heterograft"]} heterograft runs, '
                f'{rows[0]["n_homograft_a"]} + {rows[0]["n_homograft_b"]} {esc(rows[0]["baseline"])} samples.</p>'
                f'<div class="reg-grid"><div>{scatter_svg(rows)}<p class="ct-legend">{legend}</p></div>'
                + (
                    '<div class="scroller"><table class="homer"><thead><tr><th>Candidate</th><th>A gene</th><th>B gene</th>'
                    '<th class="num">Homografts</th><th class="num">cis</th><th class="num">cis q</th><th class="num">trans</th>'
                    f'<th class="num">trans q</th><th>Class</th></tr></thead><tbody>{cand_rows}</tbody></table></div>'
                    if cand_rows else '<p class="note">No characterized gene is a 1:1 ortholog pair with enough reads here.</p>'
                )
                + "</div>"
            )
        ct_html = "".join(panels)
    turn_html = ""
    if turn:
        top = [r for r in turn if r["gain_in_higher"] + r["gain_in_lower"] >= 5][:25]
        body = "".join(
            f'<tr class="{"strong" if (_float(r["direction_qvalue"], 1.0) or 1.0) < ALPHA else ""}">'
            f'<td class="name">{esc(r["name"])}{"(" + esc(r["family"]) + ")" if r["family"] else ""}<small>{esc(r["motif"])}</small></td>'
            f'<td>{mini_logo(db, r["motif"], r["name"])}</td>'
            f'<td class="num">{r["gain_in_higher"]}</td><td class="num">{r["gain_in_lower"]}</td>'
            f'<td class="num">{esc(_pfmt(_float(r["direction_qvalue"])))}</td>'
            f'<td class="num">{r["cis_pairs_differ"]}/{r["cis_pairs"]} vs {r["conserved_pairs_differ"]}/{r["conserved_pairs"]}</td>'
            f'<td class="num">{esc(_pfmt(_float(r["turnover_pvalue"])))}</td></tr>'
            for r in top
        )
        turn_html = (
            '<table class="homer"><thead><tr><th>Motif (family)</th><th>Logo</th><th class="num">Only in higher ortholog</th>'
            '<th class="num">Only in lower</th><th class="num">q (binomial)</th><th class="num">Pairs differing: cis vs conserved</th>'
            f'<th class="num">p (Fisher)</th></tr></thead><tbody>{body}</tbody></table>'
        )
    notes = [line for line in (directory / "reg_notes.txt").read_text().splitlines() if line.strip()] if (directory / "reg_notes.txt").is_file() else []
    stats = (
        '<section class="stats">'
        f'<article class="stat"><b>{len(sets)}</b><span>Promoter sets tested</span></article>'
        f'<article class="stat"><b>{len({(r["set_id"], r["motif"]) for r in sea_rows if (_float(r["qvalue"], 1.0) or 1.0) < ALPHA})}</b><span>Enriched motifs (q &lt; 0.05)</span></article>'
        f'<article class="stat"><b>{sum(1 for r in tf_rows if r["support"] != "no TF-level support")}</b><span>With TF-level support</span></article>'
        f'<article class="stat"><b>{len(cons_groups)}</b><span>Candidate orthogroups scanned</span></article>'
        f'<article class="stat"><b>{sum(1 for r in cons_rows if r["in_module_enriched"] == "yes")}</b><span>Module-enriched × conserved hits</span></article>'
        f'<article class="stat"><b>{sum(1 for r in ct_rows if r["category"] in ("cis only", "cis + trans", "cis x trans"))}</b><span>cis-divergent ortholog pairs</span></article>'
        "</section>"
    )
    body = (
        _STYLE + stats
        + (f'<section class="panel"><h2>What could not be tested</h2><ul class="reg-notes">{"".join(f"<li>{esc(n)}</li>" for n in notes)}</ul></section>' if notes else "")
        + '<section class="panel"><h2>1 · Motifs enriched in WGCNA modules and responding promoters</h2>'
        '<p class="note">SEA compares each set with its control promoters: the rest of the network for a WGCNA module, '
        "and unchanged genes matched on mean expression for a DESeq2 set. The last column asks whether the transcription-factor family that binds the motif "
        "is represented inside the module (kME ≥ 0.7) or also responds in the same contrast. Shaded rows have that support.</p>"
        + ("".join(sections) if sections else '<p class="note">No promoter set was available.</p>')
        + "</section>"
        + '<section class="panel"><h2>2 · Cross-species motif conservation per candidate gene</h2>'
        '<p class="note">FIMO (p &lt; 1e-4) scans the upstream promoter of every candidate gene and all of its orthologs across every species with a genome and GFF3. '
        "Each cell shows the total site count and closest distance upstream of the TSS; hover to inspect individual paralog loci and p-values. "
        "Green-shaded rows mark motifs that are also enriched (SEA q &lt; 0.05) in a WGCNA module containing a gene from that orthogroup.</p>"
        + (cons_html or '<p class="note">No candidate/ortholog promoter FIMO hits were available.</p>')
        + "</section>"
        + '<section class="panel"><h2>3 · cis and trans differences between graft partners</h2>'
        "<p class=\"note\">Inside a heterograft, EAGLE-RC assigns each read to one partner. Both partners share the junction, so their "
        "expression ratio there (y) estimates the part of the difference carried by each gene's own sequence (cis). The ratio between "
        "the two homografts (x) is cis + trans. Points on the diagonal are all cis; points on the horizontal line are all trans. "
        "Each species is normalized by median-of-ratios size factors over its own homograft and assigned partner reads. Scion and rootstock still contribute different tissues, so cis here "
        "includes tissue-of-origin effects.</p>"
        + (ct_html or '<p class="note">No study had the heterograft and homograft samples this needs.</p>')
        + "</section>"
        + '<section class="panel"><h2>4 · Motif gains and losses in cis-divergent orthologs</h2>'
        "<p class=\"note\">FIMO (p &lt; 1e-4) on both promoters of each cis-divergent pair (|cis| ≥ 1, q &lt; 0.05) and of conserved pairs. "
        "A motif present in only one ortholog is counted toward the higher- or lower-expressed partner in the shared graft. A motif that "
        "keeps turning up in the higher one is a candidate activator site; in the lower one, a repressor site. The last two columns ask "
        "whether the motif differs between orthologs more often in cis-divergent pairs than in conserved ones.</p>"
        + (turn_html or '<p class="note">No ortholog promoters were scanned.</p>')
        + "</section>"
    )
    html = page(
        "Regulation",
        "Promoter motifs and expression",
        "Which regulators could drive the incompatible-graft response, and which expression differences between graft partners "
        "trace back to their own promoters.",
        "regulation",
        body,
        "These are associations. A motif, its TF, and a cis difference that agree make a hypothesis for reporter or DAP-seq tests.",
    )
    for row in turn:
        row.pop("_direction_p", None)
    return html, {"sea": sea_rows, "tf": tf_rows, "turnover": turn, "conservation": cons_rows}


def main() -> None:
    args = parse_args()
    if args.command == "prepare":
        prepare(args)
        return
    directory = Path(args.dir)
    motif_path = Path(args.motifs)
    if not motif_path.is_absolute():
        motif_path = directory / motif_path
    html, tables = render(directory, read_tsv(args.de_all), read_tsv(args.modules) if args.modules else [], motif_path)
    write_tsv(directory / "regulation_sea.tsv", tables["sea"], SEA_FIELDS)
    write_tsv(directory / "regulation_tf_support.tsv", tables["tf"], TF_FIELDS)
    write_tsv(directory / "regulation_turnover.tsv", tables["turnover"], TURNOVER_FIELDS)
    write_tsv(directory / "regulation_conservation.tsv", tables["conservation"], CONSERVATION_FIELDS)
    (directory / args.out).write_text(html)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / args.out).write_text(html)
        refresh_report_nav(report)
    print(f"[regulation] {len(tables['sea'])} SEA rows, {len(tables['tf'])} enriched motifs checked for TF support, "
          f"{len(tables['conservation'])} conservation rows, {len(tables['turnover'])} motifs in the turnover test -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
