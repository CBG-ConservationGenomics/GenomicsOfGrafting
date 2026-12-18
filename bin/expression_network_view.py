#!/usr/bin/env python3
"""HTML view of the Spearman neighborhood around the characterized genes.

One study at a time. A characterized gene sits in the center and its strongest
links are drawn around it. A neighborhood view draws the characterized genes in
one connected component and the neighbors those links reach. These components
are not WGCNA modules. The page stores a capped set of the strongest links;
network_edges.tsv keeps the full table.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

from expression_common import locus_key, read_tsv
from write_summary_pages import page, refresh_report_nav


MAX_NEIGHBORS = 80
DEFAULT_LINKS = 15

_EXTRA = """
<style>
  .net-controls {
    display: flex; flex-wrap: wrap; gap: 0.85rem 1.2rem; align-items: end; margin: 0.2rem 0 0.9rem;
  }
  .net-controls label {
    display: flex; flex-direction: column; gap: 0.25rem;
    font-size: 0.75rem; letter-spacing: 0.04em; text-transform: uppercase;
    color: var(--muted); font-weight: 600;
  }
  .net-controls select, .net-controls input {
    font: inherit; text-transform: none; letter-spacing: 0; color: var(--ink); font-weight: 500;
    background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.35rem 0.5rem;
  }
  .net-controls input[type="range"] { padding: 0; accent-color: var(--green); min-width: 9rem; }
  .limit-readout { font-variant-numeric: tabular-nums; text-transform: none; letter-spacing: 0; }
  .net-stage { overflow-x: auto; }
  #net-cy { width: 100%; height: 640px; background: #fffdf8; border: 1px solid var(--line); border-radius: 10px; }
  .cy-toolbar { display: flex; flex-wrap: wrap; gap: 0.5rem 0.75rem; align-items: end; margin: 0.2rem 0 0.5rem; }
  .cy-toolbar label { display: flex; flex-direction: column; gap: 0.2rem; font-size: 0.72rem; letter-spacing: 0.04em; text-transform: uppercase; color: var(--muted); font-weight: 600; }
  .cy-toolbar select, .cy-toolbar button { font: inherit; font-size: 0.85rem; text-transform: none; letter-spacing: 0; color: var(--ink); font-weight: 500; background: var(--paper); border: 1px solid var(--line); border-radius: 8px; padding: 0.32rem 0.65rem; cursor: pointer; }
  .cy-toolbar button:hover { background: #efe9dd; }
  #net { width: 100%; height: auto; display: block; min-width: 640px; }
  #net text { font-family: "Avenir Next", "Segoe UI", sans-serif; }
  #links td.num, #links th.num { text-align: right; font-variant-numeric: tabular-nums; }
</style>
"""

_SCRIPT = r"""
<script>
(function () {
  const data = JSON.parse(document.getElementById("network-data").textContent);
  const studyBox = document.getElementById("study");
  const focusBox = document.getElementById("focus");
  const whichBox = document.getElementById("which");
  const limitBox = document.getElementById("limit");
  const limitValue = document.getElementById("limit-value");
  const summary = document.getElementById("summary");
  const cyEl = document.getElementById("net-cy");
  const cyBar = document.getElementById("net-cy-bar");
  const cyInfo = document.getElementById("net-cy-info");
  const layoutBox = document.getElementById("net-layout");
  const svg = document.getElementById("net");
  const tableBody = document.querySelector("#links tbody");
  const controls = document.querySelector(".net-controls");
  const stage = document.querySelector(".net-stage");
  const NS = "http://www.w3.org/2000/svg";
  let cy = null;
  let lastGraph = { genes: [], edges: [] };

  function study() {
    return data.studies[Number(studyBox.value)] || null;
  }

  function labelOf(node) {
    return node.name || node.id;
  }

  function fillStudies() {
    data.studies.forEach(function (item, index) {
      const option = document.createElement("option");
      option.value = String(index);
      option.textContent = item.label;
      studyBox.appendChild(option);
    });
  }

  function fillWhich() {
    const current = study();
    const previous = whichBox.value;
    whichBox.replaceChildren();
    if (!current) return;
    const choices = focusBox.value === "module" ? modulesOf(current) : current.genes;
    choices.forEach(function (item) {
      const option = document.createElement("option");
      if (focusBox.value === "module") {
        option.value = item;
        option.textContent = item;
      } else {
        option.value = item.id;
        option.textContent = labelOf(item);
      }
      whichBox.appendChild(option);
    });
    const kept = [].some.call(whichBox.options, function (option) { return option.value === previous; });
    if (kept) {
      whichBox.value = previous;
      return;
    }
    if (focusBox.value !== "gene" || !current.genes.length) return;
    const ranked = current.genes.slice().sort(function (left, right) {
      return right.links.length - left.links.length || right.degree - left.degree;
    });
    if (ranked[0].links.length) whichBox.value = ranked[0].id;
  }

  function modulesOf(current) {
    const names = [];
    current.genes.forEach(function (gene) {
      if (gene.module && names.indexOf(gene.module) < 0) names.push(gene.module);
    });
    names.sort(function (left, right) {
      const leftNumber = parseInt(left.replace(/\D/g, ""), 10);
      const rightNumber = parseInt(right.replace(/\D/g, ""), 10);
      const leftRank = isNaN(leftNumber) ? 100000 : leftNumber;
      const rightRank = isNaN(rightNumber) ? 100000 : rightNumber;
      if (leftRank !== rightRank) return leftRank - rightRank;
      return left < right ? -1 : left > right ? 1 : 0;
    });
    return names;
  }

  function selectedGenes() {
    const current = study();
    if (!current) return [];
    if (focusBox.value === "module") {
      if (!whichBox.value) return [];
      return current.genes.filter(function (gene) { return gene.module === whichBox.value; });
    }
    return current.genes.filter(function (gene) { return gene.id === whichBox.value; });
  }

  function storedMax(genes) {
    let max = 1;
    genes.forEach(function (gene) {
      if (gene.links.length > max) max = gene.links.length;
    });
    return max;
  }

  function keptEdges(genes, limit) {
    const members = {};
    genes.forEach(function (gene) { members[gene.id] = true; });
    const ranked = [];
    genes.forEach(function (gene) {
      gene.links.slice(0, limit).forEach(function (link) {
        ranked.push({ gene: gene, link: link, between: !!members[link.id] });
      });
    });
    ranked.sort(function (a, b) { return Math.abs(b.link.r) - Math.abs(a.link.r); });
    const seenNeighbor = {};
    let neighbors = 0;
    const cap = genes.length > 1 ? 40 : ranked.length;
    const kept = [];
    ranked.forEach(function (edge) {
      if (!edge.between && !seenNeighbor[edge.link.id]) {
        if (neighbors >= cap) return;
        seenNeighbor[edge.link.id] = true;
        neighbors += 1;
      }
      kept.push(edge);
    });
    const unique = [];
    const seenPair = {};
    kept.forEach(function (edge) {
      const left = edge.gene.id;
      const right = edge.link.id;
      const key = left < right ? left + "\t" + right : right + "\t" + left;
      if (seenPair[key]) return;
      seenPair[key] = true;
      unique.push(edge);
    });
    return unique;
  }

  function svgEl(name, attrs) {
    const node = document.createElementNS(NS, name);
    Object.keys(attrs).forEach(function (key) { node.setAttribute(key, attrs[key]); });
    return node;
  }

  function ring(count, index, radius, cx, cy) {
    const angle = -Math.PI / 2 + (2 * Math.PI * index) / Math.max(count, 1);
    return {
      x: cx + radius * Math.cos(angle),
      y: cy + radius * Math.sin(angle),
      angle: angle
    };
  }

  function addEdge(edge, from, to) {
    const line = svgEl("line", {
      x1: from.x.toFixed(1), y1: from.y.toFixed(1),
      x2: to.x.toFixed(1), y2: to.y.toFixed(1),
      stroke: edge.link.r < 0 ? "#8a3e2b" : "#1b4332",
      "stroke-width": (0.8 + 2.4 * Math.abs(edge.link.r)).toFixed(2),
      "stroke-opacity": (0.45 + 0.5 * Math.abs(edge.link.r)).toFixed(2)
    });
    const title = svgEl("title", {});
    title.textContent = labelOf(edge.gene) + " — " + labelOf(edge.link) + "  " + edge.link.r.toFixed(2);
    line.appendChild(title);
    svg.appendChild(line);
  }

  function addNode(node, at, characterized, onPick) {
    const radius = characterized ? 16 : 7;
    const circle = svgEl("circle", {
      cx: at.x.toFixed(1), cy: at.y.toFixed(1), r: String(radius),
      fill: characterized ? "#1b4332" : "#f4ecdc",
      stroke: characterized ? "#1b4332" : "#5e584e",
      "stroke-width": "1.25"
    });
    const title = svgEl("title", {});
    const moduleName = node.module ? " · " + node.module : "";
    title.textContent = labelOf(node) + moduleName + (node.id && node.name ? " (" + node.id + ")" : "");
    circle.appendChild(title);
    if (onPick) {
      circle.style.cursor = "pointer";
      circle.addEventListener("click", onPick);
    }
    svg.appendChild(circle);
    if (!characterized && arguments[4] === false) return;
    const place = at.angle === undefined
      ? { x: at.x, y: at.y + radius + 20, anchor: "middle" }
      : labelAnchor(at, radius + 16);
    const text = svgEl("text", {
      x: place.x.toFixed(1),
      y: place.y.toFixed(1),
      "text-anchor": place.anchor,
      "dominant-baseline": "middle",
      fill: characterized ? "#1c1915" : "#5e584e",
      "font-size": characterized ? "13" : "11",
      "font-weight": characterized ? "600" : "500"
    });
    text.textContent = shorten(labelOf(node));
    if (onPick) {
      text.style.cursor = "pointer";
      text.addEventListener("click", onPick);
    }
    svg.appendChild(text);
  }

  function labelAnchor(at, distance) {
    const cos = Math.cos(at.angle);
    const anchor = cos < -0.2 ? "end" : cos > 0.2 ? "start" : "middle";
    return {
      x: at.x + distance * cos,
      y: at.y + distance * Math.sin(at.angle),
      anchor: anchor
    };
  }

  function shorten(value) {
    return value.length > 22 ? value.slice(0, 20) + "…" : value;
  }

  function focusGene(id) {
    focusBox.value = "gene";
    fillWhich();
    whichBox.value = id;
    resetLimit();
  }

  function drawGraph(genes, edges) {
    lastGraph = { genes: genes, edges: edges };
    if (typeof window.cytoscape === "function") {
      cyEl.hidden = false;
      cyBar.hidden = false;
      svg.hidden = true;
      const nodeMap = {};
      genes.forEach(function (g) {
        nodeMap[g.id] = { id: g.id, label: shorten(labelOf(g)), full: labelOf(g), target: 1, module: g.module || "" };
      });
      edges.forEach(function (edge) {
        const lk = edge.link;
        if (!nodeMap[lk.id]) {
          nodeMap[lk.id] = { id: lk.id, label: shorten(labelOf(lk)), full: labelOf(lk), target: lk.target ? 1 : 0, module: lk.module || "" };
        }
      });
      const elements = Object.keys(nodeMap).map(function (id) { return { data: nodeMap[id] }; });
      edges.forEach(function (edge, idx) {
        elements.push({
          data: {
            id: "e" + idx,
            source: edge.gene.id,
            target: edge.link.id,
            r: edge.link.r,
            absr: Math.abs(edge.link.r),
            sign: edge.link.r < 0 ? "neg" : "pos"
          }
        });
      });
      if (cy) { cy.destroy(); cy = null; }
      cy = window.cytoscape({
        container: cyEl,
        elements: elements,
        style: [
          {
            selector: "node",
            style: {
              "background-color": "#f4ecdc",
              "border-color": "#5e584e",
              "border-width": 1.5,
              "width": 18,
              "height": 18,
              "label": "data(label)",
              "font-size": 10.5,
              "font-family": "Avenir Next, Segoe UI, sans-serif",
              "color": "#5e584e",
              "text-valign": "top",
              "text-margin-y": -4,
              "text-background-color": "#fffdf8",
              "text-background-opacity": 0.78,
              "text-background-padding": 2
            }
          },
          {
            selector: "node[target = 1]",
            style: {
              "background-color": "#1b4332",
              "border-color": "#1c1915",
              "border-width": 2,
              "width": 30,
              "height": 30,
              "color": "#1c1915",
              "font-size": 12,
              "font-weight": "bold"
            }
          },
          {
            selector: "edge",
            style: {
              "line-color": "#1b4332",
              "width": "mapData(absr, 0.5, 1, 1, 4)",
              "opacity": "mapData(absr, 0.5, 1, 0.35, 0.9)",
              "curve-style": "bezier"
            }
          },
          { selector: 'edge[sign = "neg"]', style: { "line-color": "#8a3e2b", "line-style": "dashed" } },
          { selector: ".faded", style: { "opacity": 0.12 } },
          { selector: ".hi", style: { "opacity": 1 } }
        ]
      });
      cy.on("tap", "node", function (evt) {
        const node = evt.target;
        const d = node.data();
        const hood = node.closedNeighborhood();
        cy.elements().addClass("faded").removeClass("hi");
        hood.removeClass("faded").addClass("hi");
        cyInfo.textContent = d.full + " (" + d.id + ")" + (d.module ? " · " + d.module : "") + (d.target ? " · characterized (double-click to focus)" : "");
      });
      cy.on("dbltap", "node[target = 1]", function (evt) {
        focusGene(evt.target.id());
      });
      cy.on("tap", function (evt) {
        if (evt.target === cy) {
          cy.elements().removeClass("faded hi");
          cyInfo.textContent = "Click a node to highlight its links; double-click a characterized gene to focus. Drag nodes, scroll to zoom.";
        }
      });
      runLayout();
      return;
    }
    cyEl.hidden = true;
    cyBar.hidden = true;
    cyInfo.textContent = "Cytoscape.js could not load (offline); showing static circular fallback. Full tables: network_edges.tsv and network_modules.tsv.";
    svg.hidden = false;
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    const cx = 500;
    const centerY = 350;
    const showLabels = edges.length <= 24;
    if (genes.length === 1) {
      const center = { x: cx, y: centerY };
      const spots = {};
      edges.forEach(function (edge, index) {
        spots[edge.link.id] = ring(edges.length, index, 250, cx, centerY);
      });
      edges.forEach(function (edge) { addEdge(edge, center, spots[edge.link.id]); });
      addNode(genes[0], center, true, null);
      edges.forEach(function (edge) {
        const characterized = edge.link.target;
        const pick = characterized ? function () { focusGene(edge.link.id); } : null;
        if (!characterized && !showLabels) {
          addNode(edge.link, spots[edge.link.id], false, null, false);
        } else {
          addNode(edge.link, spots[edge.link.id], characterized, pick);
        }
      });
      return;
    }
    const memberAt = {};
    genes.forEach(function (gene, index) {
      memberAt[gene.id] = ring(genes.length, index, 110, cx, centerY);
    });
    const neighborIds = [];
    edges.forEach(function (edge) {
      if (!memberAt[edge.link.id] && neighborIds.indexOf(edge.link.id) < 0) neighborIds.push(edge.link.id);
    });
    const neighborAt = {};
    neighborIds.forEach(function (id, index) {
      neighborAt[id] = ring(neighborIds.length, index, 268, cx, centerY);
    });
    edges.forEach(function (edge) {
      const from = memberAt[edge.gene.id];
      const to = memberAt[edge.link.id] || neighborAt[edge.link.id];
      if (from && to) addEdge(edge, from, to);
    });
    genes.forEach(function (gene) {
      addNode(gene, memberAt[gene.id], true, function () { focusGene(gene.id); });
    });
    neighborIds.forEach(function (id) {
      const sample = edges.find(function (edge) { return edge.link.id === id; });
      const node = sample.link;
      const pick = node.target ? function () { focusGene(node.id); } : null;
      if (!showLabels && !node.target) addNode(node, neighborAt[id], false, null, false);
      else addNode(node, neighborAt[id], !!node.target, pick);
    });
  }

  function fillTable(edges) {
    tableBody.replaceChildren();
    edges.forEach(function (edge) {
      const row = document.createElement("tr");
      [labelOf(edge.gene), labelOf(edge.link), edge.link.r.toFixed(2), edge.link.module || ""].forEach(function (value, index) {
        const cell = document.createElement("td");
        if (index === 2) cell.className = "num";
        cell.textContent = value;
        row.appendChild(cell);
      });
      tableBody.appendChild(row);
    });
  }

  function describe(genes, edges, limit) {
    const current = study();
    const experiment = current && current.label ? current.label + " · " : "";
    if (!current || !genes.length) {
      summary.textContent = focusBox.value === "module"
        ? experiment + "This study has no Spearman neighborhood with a characterized gene."
        : experiment + "No characterized gene was linked in this study.";
      return;
    }
    if (genes.length === 1) {
      const gene = genes[0];
      const total = gene.linkCount === undefined ? gene.links.length : gene.linkCount;
      const shown = Math.min(limit, gene.links.length);
      let text = experiment + labelOf(gene) + " · neighborhood " + (gene.module || "ungrouped") + " · " + shown + " of " + total + " links";
      if (total > gene.links.length) {
        text += ". This page stores the " + gene.links.length + " strongest.";
      }
      if (!gene.links.length) text = experiment + labelOf(gene) + " has no link at absolute Spearman correlation " + data.minCorrelation + ".";
      summary.textContent = text;
      svg.setAttribute("aria-label", text);
      return;
    }
    const text = experiment + whichBox.value + " · " + genes.length + " characterized genes · up to " + limit + " links each";
    summary.textContent = text;
    svg.setAttribute("aria-label", text);
  }

  function draw() {
    const genes = selectedGenes();
    const limit = Math.max(1, Number(limitBox.value) || 1);
    limitValue.textContent = String(limit);
    const edges = keptEdges(genes, limit);
    describe(genes, edges, limit);
    drawGraph(genes, edges);
    fillTable(edges);
  }

  function resetLimit() {
    const max = storedMax(selectedGenes());
    limitBox.max = String(max);
    limitBox.value = String(Math.min(data.defaultLinks, max));
    draw();
  }

  function runLayout() {
    if (!cy) return;
    const name = layoutBox.value || "cose";
    const opts = { name: name, animate: false, padding: 30 };
    if (name === "cose") {
      opts.idealEdgeLength = 95;
      opts.nodeRepulsion = 6500;
      opts.nodeOverlap = 18;
      opts.randomize = true;
    } else if (name === "concentric") {
      opts.concentric = function (n) { return n.data("target") ? 2 : 1; };
      opts.levelWidth = function () { return 1; };
      opts.minNodeSpacing = 32;
    }
    cy.layout(opts).run();
    cy.fit(undefined, 30);
  }
  function xmlEsc(s) {
    return String(s || "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  document.getElementById("net-fit").addEventListener("click", function () { if (cy) cy.fit(undefined, 30); });
  layoutBox.addEventListener("change", runLayout);
  document.getElementById("net-png").addEventListener("click", function () {
    const cur = study();
    if (!cy || !cur) return;
    const a = document.createElement("a");
    a.href = cy.png({ bg: "#fffdf8", scale: 2, full: true });
    a.download = "spearman_" + cur.id + "_" + (whichBox.value || "network") + ".png";
    a.click();
  });
  document.getElementById("net-graphml").addEventListener("click", function () {
    const cur = study();
    if (!cur) return;
    const seen = {};
    const lines = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">',
      '  <key id="label" for="node" attr.name="label" attr.type="string"/>',
      '  <key id="is_target" for="node" attr.name="is_target" attr.type="boolean"/>',
      '  <key id="neighborhood" for="node" attr.name="neighborhood" attr.type="string"/>',
      '  <key id="spearman" for="edge" attr.name="spearman" attr.type="double"/>',
      '  <graph id="' + xmlEsc(cur.id) + '" edgedefault="undirected">'
    ];
    function addN(n, isT) {
      if (seen[n.id]) return;
      seen[n.id] = true;
      lines.push('    <node id="' + xmlEsc(n.id) + '">'
        + '<data key="label">' + xmlEsc(labelOf(n)) + '</data>'
        + '<data key="is_target">' + (isT ? "true" : "false") + '</data>'
        + '<data key="neighborhood">' + xmlEsc(n.module || "") + '</data></node>');
    }
    lastGraph.genes.forEach(function (g) { addN(g, true); });
    lastGraph.edges.forEach(function (e) { addN(e.link, !!e.link.target); });
    lastGraph.edges.forEach(function (e, i) {
      lines.push('    <edge id="e' + i + '" source="' + xmlEsc(e.gene.id) + '" target="' + xmlEsc(e.link.id) + '">'
        + '<data key="spearman">' + e.link.r + '</data></edge>');
    });
    lines.push("  </graph>", "</graphml>");
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([lines.join("\n")], { type: "application/graphml+xml" }));
    a.download = "spearman_" + cur.id + "_" + (whichBox.value || "network") + ".graphml";
    a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 1000);
  });

  if (!data.studies.length) {
    controls.hidden = true;
    cyEl.hidden = true;
    cyBar.hidden = true;
    cyInfo.hidden = true;
    stage.hidden = true;
    document.getElementById("links").hidden = true;
    summary.textContent = "No coexpression edges were written. A study needs at least " + data.minSamples + " samples, and a link is kept at absolute Spearman correlation " + data.minCorrelation + ".";
    return;
  }
  fillStudies();
  fillWhich();
  studyBox.addEventListener("change", function () { fillWhich(); resetLimit(); });
  focusBox.addEventListener("change", function () { fillWhich(); resetLimit(); });
  whichBox.addEventListener("change", resetLimit);
  limitBox.addEventListener("input", draw);
  resetLimit();
})();
</script>
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--modules", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--plan", default="")
    parser.add_argument("--max-neighbors", type=int, default=MAX_NEIGHBORS)
    parser.add_argument("--min-correlation", type=float, default=0.7)
    parser.add_argument("--min-samples", type=int, default=6)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report-dir", default="", help="Curated report directory; its nav gains a Network link")
    return parser.parse_args()


def _names(targets: list[dict]) -> dict[str, str]:
    names: dict[str, str] = {}
    for row in targets:
        name = (row.get("gene") or "").strip()
        if not name:
            continue
        for field in ("locus_id", "protein_id", "sequence_id"):
            key = locus_key(row.get(field) or "")
            if key:
                names.setdefault(key, name)
    return names


def _module_sort(name: str) -> tuple[int, str]:
    digits = "".join(character for character in name if character.isdigit())
    return (int(digits) if digits else 10**9, name)


def build_studies(
    edges: list[dict],
    modules: list[dict],
    targets: list[dict],
    plan: list[dict],
    max_neighbors: int,
) -> list[dict]:
    """One entry per study and species, with the strongest links stored per gene."""
    cap = max(1, max_neighbors)
    names = _names(targets)
    membership: dict[tuple[str, str, str], dict] = {}
    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in modules:
        study_id = row.get("study_id") or ""
        species_id = row.get("species_id") or ""
        key = locus_key(row.get("gene_id") or "")
        if not key:
            continue
        membership[(study_id, species_id, key)] = row
        groups.setdefault((study_id, species_id), [])
    for row in edges:
        groups[(row.get("study_id") or "", row.get("species_id") or "")].append(row)

    plan_by = {row.get("study_id") or "": row for row in plan}
    plan_order = [row.get("study_id") or "" for row in plan if row.get("study_id")]
    ordered = sorted(
        groups,
        key=lambda item: (
            plan_order.index(item[0]) if item[0] in plan_order else len(plan_order),
            item[0],
            item[1],
        ),
    )
    studies = []
    for study_id, species_id in ordered:
        citation = (plan_by.get(study_id, {}).get("citation") or study_id or "This study").strip()
        label = f"{citation} · {species_id}" if species_id else citation
        group_edges = groups[(study_id, species_id)]
        target_keys = {
            key
            for (row_study, row_species, key), row in membership.items()
            if (row_study, row_species) == (study_id, species_id) and row.get("is_target") == "yes"
        }
        display_id: dict[str, str] = {}
        for row in modules:
            if (row.get("study_id") or "", row.get("species_id") or "") != (study_id, species_id):
                continue
            if row.get("is_target") != "yes":
                continue
            key = locus_key(row.get("gene_id") or "")
            if key:
                display_id[key] = row.get("gene_id") or key
        buckets: dict[str, list[dict]] = defaultdict(list)
        sample_count = 0
        for row in group_edges:
            left = locus_key(row.get("gene_a") or "")
            if left:
                target_keys.add(left)
                display_id.setdefault(left, row.get("gene_a") or left)
        for row in group_edges:
            left = locus_key(row.get("gene_a") or "")
            right = locus_key(row.get("gene_b") or "")
            if not left or not right:
                continue
            try:
                correlation = float(row.get("correlation") or "")
            except ValueError:
                continue
            other = membership.get((study_id, species_id, right), {})
            buckets[left].append(
                {
                    "id": row.get("gene_b") or right,
                    "name": names.get(right, ""),
                    "module": other.get("module") or "",
                    "target": right in target_keys or other.get("is_target") == "yes",
                    "r": round(correlation, 4),
                }
            )
            try:
                sample_count = int(float(row.get("n_samples") or sample_count))
            except ValueError:
                pass
        genes = []
        for key, gene_id in display_id.items():
            links = sorted(buckets.get(key, []), key=lambda item: (-abs(item["r"]), item["id"]))
            info = membership.get((study_id, species_id, key), {})
            try:
                degree = int(float(info.get("degree") or len(links)))
            except ValueError:
                degree = len(links)
            genes.append(
                {
                    "id": gene_id,
                    "name": names.get(key, ""),
                    "module": info.get("module") or "",
                    "degree": degree,
                    "linkCount": len(links),
                    "links": links[:cap],
                }
            )
        genes.sort(key=lambda item: ((item["name"] or item["id"]).lower(), item["id"]))
        studies.append(
            {
                "id": study_id,
                "species": species_id,
                "label": label,
                "n_samples": sample_count,
                "genes": genes,
            }
        )
    return studies


def _cutoff(value: float) -> str:
    text = f"{float(value):.4f}".rstrip("0").rstrip(".")
    return text or "0"


def _payload(studies: list[dict], max_neighbors: int, min_correlation: float, min_samples: int) -> dict:
    return {
        "studies": studies,
        "maxNeighbors": max(1, max_neighbors),
        "defaultLinks": min(DEFAULT_LINKS, max(1, max_neighbors)),
        "minCorrelation": _cutoff(min_correlation),
        "minSamples": str(max(1, int(min_samples))),
    }


def render(
    edges: list[dict],
    modules: list[dict],
    targets: list[dict],
    plan: list[dict],
    max_neighbors: int = MAX_NEIGHBORS,
    min_correlation: float = 0.7,
    min_samples: int = 6,
) -> str:
    cap = max(1, max_neighbors)
    built = build_studies(edges, modules, targets, plan, cap)
    edge_count = len(edges)
    gene_count = sum(len(item["genes"]) for item in built)
    module_names = {
        (item["id"], item["species"], gene["module"])
        for item in built
        for gene in item["genes"]
        if gene["module"]
    }
    stats = (
        '<section class="stats">'
        f'<div class="stat"><b>{len(built)}</b><span>Studies</span></div>'
        f'<div class="stat"><b>{gene_count}</b><span>Characterized genes</span></div>'
        f'<div class="stat"><b>{edge_count}</b><span>Edges</span></div>'
        f'<div class="stat"><b>{len(module_names)}</b><span>Neighborhoods</span></div>'
        "</section>"
    )
    blob = json.dumps(
        _payload(built, cap, min_correlation, min_samples),
        separators=(",", ":"),
    ).replace("<", r"\u003c")
    controls = """
<section class="panel">
  <div class="net-controls">
    <label>Study <select id="study"></select></label>
    <label>Focus <select id="focus"><option value="gene">Gene</option><option value="module">Neighborhood</option></select></label>
    <label>Which <select id="which"></select></label>
    <label>Strongest links <span class="limit-readout"><input id="limit" type="range" min="1" max="15" value="15"> <span id="limit-value">15</span></span></label>
  </div>
  <p class="legend-pills">
    <span><i style="background:#1b4332"></i>Positive correlation</span>
    <span><i style="background:#8a3e2b"></i>Negative correlation</span>
    <span><i style="background:#1b4332"></i>Characterized gene</span>
    <span><i style="background:#f4ecdc;box-shadow:inset 0 0 0 1px #5e584e"></i>Other gene</span>
  </p>
  <p class="note" id="summary"></p>
  <div class="cy-toolbar" id="net-cy-bar">
    <label>Layout <select id="net-layout">
      <option value="cose">Force-directed (CoSE)</option>
      <option value="concentric">Concentric (targets center)</option>
      <option value="circle">Circle</option>
      <option value="grid">Grid</option>
      <option value="breadthfirst">Breadthfirst</option>
    </select></label>
    <button type="button" id="net-fit">Fit view</button>
    <button type="button" id="net-png">Export PNG</button>
    <button type="button" id="net-graphml">Export GraphML (Cytoscape Desktop)</button>
  </div>
  <p class="note" id="net-cy-info">Click a node to highlight its links; double-click a characterized gene to focus. Drag nodes, scroll to zoom.</p>
  <div id="net-cy" role="img" aria-label="Interactive Cytoscape.js Spearman neighborhood"></div>
  <div class="net-stage"><svg id="net" viewBox="0 0 1000 700" role="img" aria-label="Coexpression neighborhood" hidden></svg></div>
  <div class="scroller"><table id="links"><thead><tr><th>Characterized gene</th><th>Neighbor</th><th class="num">Spearman</th><th>Neighborhood</th></tr></thead><tbody></tbody></table></div>
</section>
"""
    body = (
        _EXTRA
        + stats
        + controls
        + '<script src="https://cdn.jsdelivr.net/npm/cytoscape@3.30.4/dist/cytoscape.min.js"></script>'
        + '<script type="application/json" id="network-data">'
        + blob
        + "</script>"
        + _SCRIPT
    )
    cutoff = _cutoff(min_correlation)
    samples = str(max(1, int(min_samples)))
    return page(
        "Spearman network",
        "Spearman network",
        "Spearman correlation neighborhood of each characterized gene. One study and one species at a time. "
        f"A link is kept at absolute Spearman correlation {cutoff} or above, with at least {samples} samples. "
        "A neighborhood is a connected component of those links. It is not a WGCNA module. "
        "WGCNA modules are on the WGCNA page. Heatmaps are on the Expression page.",
        "network",
        body,
        f"The page stores the {cap} strongest links for each characterized gene. "
        "The full edge list is network_edges.tsv. Positive and negative Spearman correlations are drawn in different colors.",
    )


def main() -> None:
    args = parse_args()
    html = render(
        read_tsv(args.edges),
        read_tsv(args.modules),
        read_tsv(args.targets),
        read_tsv(args.plan),
        args.max_neighbors,
        args.min_correlation,
        args.min_samples,
    )
    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(html)
    if args.report_dir:
        report = Path(args.report_dir)
        report.mkdir(parents=True, exist_ok=True)
        (report / "network.html").write_text(html)
        refresh_report_nav(report)
    print(f"[expression_network_view] {dest}")


if __name__ == "__main__":
    main()
