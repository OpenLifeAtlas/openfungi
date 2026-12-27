#!/usr/bin/env python3
"""Compile OpenFungi data/ and manifest.json into static, sharded site/ assets.

Scaling architecture (for ~27,267+ NCBI fungal assemblies):
  - site/data/portal_index.json       (compact default bundle: counts, rollups, RefFungiGenomes,
                                       FungiGenomeIndex, clades tree, and 1 best representative
                                       per species in compact columnar format — ~1.5-2.5 MiB raw)
  - site/data/shards/<key>.json       (lazy-loaded per-phylum/class shards covering ALL ~27k
                                       NCBI assemblies; oversized phyla split by class)
  - site/data/openfungi_catalog.tsv.gz (downloadable full-catalog compressed TSV)
  - site/data/portal_bundle.js        (file:// <script> fallback escaping </, U+2028, U+2029)
  - site/manifest.json                (exact copy for OpenLifeAtlas polling via GitHub Pages)

Standard-library only (Python 3.10+).
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
SITE_DIR = ROOT / "site"
SITE_DATA_DIR = SITE_DIR / "data"
SHARDS_DIR = SITE_DATA_DIR / "shards"
MANIFEST_PATH = ROOT / "manifest.json"

SHARD_SPLIT_THRESHOLD = 1800
CLASS_CHUNK_THRESHOLD = 2800

COMPACT_COLS = [
    "acc",        # 0  assembly_accession
    "paired",     # 1  paired_accession (GCF_ when canonical is GCA_)
    "level",      # 2  assembly_level
    "is_ref",     # 3  1/0 NCBI reference genome
    "from_type",  # 4  1/0 from type material
    "has_ann",    # 5  1/0 annotation present
    "genes",      # 6  protein_coding_genes (int or null)
    "bioproject", # 7  bioproject
    "taxid",      # 8  ncbi taxid
    "sp_taxid",   # 9  species taxid
    "species",    # 10 species name
    "strain",     # 11 strain / isolate
    "phylum",     # 12 phylum
    "class",      # 13 class
    "order",      # 14 order
    "family",     # 15 family
    "genus",      # 16 genus
    "size_bp",    # 17 size_bp (int or null)
    "n50",        # 18 scaffold_n50 or contig_n50 (int or null)
    "gc_pct",     # 19 gc_pct (float or null)
    "date",       # 20 release_date
    "is_mag",     # 21 1/0 MAG flagged
    "tier",       # 22 triage_tier (if Stage 1 QC exists, else "")
    "c1",         # 23 Stage 1 compleasm C% (or null)
    "s1",         # 24 Stage 1 S%
    "d1",         # 25 Stage 1 D%
    "m1",         # 26 Stage 1 M%
    "c2",         # 27 Stage 2 compleasm C% (or null)
    "is_core",    # 28 1/0 in RefFungiGenomes
    "sp_asm_cnt", # 29 (for species_reps only) total assemblies for this species
]

LEVEL_RANK = {
    "Complete Genome": 4,
    "Chromosome": 3,
    "Scaffold": 2,
    "Contig": 1,
}


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def slugify(text: str) -> str:
    s = text.lower().strip()
    s = re.sub(r"[^a-z0-9]+", "_", s).strip("_")
    return s or "unassigned"


def opt_int(val: str | None) -> int | None:
    raw = (val or "").strip()
    if not raw:
        return None
    try:
        return int(float(raw))
    except ValueError:
        return None


def opt_float(val: str | None) -> float | None:
    raw = (val or "").strip()
    if not raw:
        return None
    try:
        return round(float(raw), 2)
    except ValueError:
        return None


def load_qc_tsv(path: Path) -> dict[str, dict[str, Any]]:
    if not path.exists():
        return {}
    out: dict[str, dict[str, Any]] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            acc = (row.get("assembly_accession") or "").strip()
            if not acc:
                continue
            s_pct = opt_float(row.get("compleasm_S_pct"))
            d_pct = opt_float(row.get("compleasm_D_pct"))
            c_pct = opt_float(row.get("compleasm_C_pct"))
            if c_pct is None and s_pct is not None and d_pct is not None:
                c_pct = round(s_pct + d_pct, 2)
            out[acc] = {
                "total_bp": opt_int(row.get("total_bp")),
                "scaffolds": opt_int(row.get("scaffolds")),
                "n50": opt_int(row.get("n50")),
                "l50": opt_int(row.get("l50")),
                "n90": opt_int(row.get("n90")),
                "gc_pct": opt_float(row.get("gc_pct")),
                "n_pct": opt_float(row.get("n_pct")),
                "gap_count": opt_int(row.get("gap_count")),
                "lineage": (row.get("lineage") or "").strip() or None,
                "C": c_pct,
                "S": s_pct,
                "D": d_pct,
                "F": opt_float(row.get("compleasm_F_pct")),
                "I": opt_float(row.get("compleasm_I_pct")),
                "M": opt_float(row.get("compleasm_M_pct")),
                "total_genes": opt_int(row.get("compleasm_total_genes")),
                "triage_tier": (row.get("triage_tier") or "").strip() or "",
            }
    return out


def load_genomes(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def to_compact_row(
    r: dict[str, str],
    qc1_map: dict[str, dict[str, Any]],
    qc2_map: dict[str, dict[str, Any]],
    core_accs: set[str],
    sp_asm_cnt: int = 1,
) -> list[Any]:
    acc = r["assembly_accession"].strip()
    q1 = qc1_map.get(acc)
    q2 = qc2_map.get(acc)
    n50 = (q1["n50"] if q1 and q1.get("n50") else None) or opt_int(r.get("scaffold_n50")) or opt_int(r.get("contig_n50"))
    size_bp = (q1["total_bp"] if q1 and q1.get("total_bp") else None) or opt_int(r.get("size_bp"))
    gc_pct = (q1["gc_pct"] if q1 and q1.get("gc_pct") is not None else None)
    if gc_pct is None:
        gc_pct = opt_float(r.get("gc_pct"))
    return [
        acc,
        (r.get("paired_accession") or "").strip(),
        (r.get("assembly_level") or "").strip(),
        1 if (r.get("is_reference") or "").lower() == "true" else 0,
        1 if (r.get("from_type_material") or "").lower() == "true" else 0,
        1 if (r.get("has_annotation") or "").lower() == "true" else 0,
        opt_int(r.get("protein_coding_genes")),
        (r.get("bioproject") or "").strip(),
        opt_int(r.get("taxid")),
        opt_int(r.get("species_taxid")),
        (r.get("species") or "").strip(),
        (r.get("strain_isolate") or "").strip(),
        (r.get("phylum") or "Unassigned / Incertae sedis").strip(),
        (r.get("class") or "").strip(),
        (r.get("order") or "").strip(),
        (r.get("family") or "").strip(),
        (r.get("genus") or "").strip(),
        size_bp,
        n50,
        gc_pct,
        (r.get("release_date") or "").strip(),
        1 if (r.get("is_mag") or "").lower() == "true" else 0,
        q1["triage_tier"] if q1 else "",
        q1["C"] if q1 else None,
        q1["S"] if q1 else None,
        q1["D"] if q1 else None,
        q1["M"] if q1 else None,
        q2["C"] if q2 else None,
        1 if acc in core_accs else 0,
        sp_asm_cnt,
    ]


def rep_rank(r: dict[str, str], core_accs: set[str], qc1_map: dict[str, dict[str, Any]]) -> tuple[int, int, int, int, int, int, int, str]:
    acc = r["assembly_accession"]
    return (
        1 if acc in core_accs else 0,
        1 if (r.get("is_reference") or "").lower() == "true" else 0,
        1 if acc in qc1_map else 0,
        LEVEL_RANK.get(r.get("assembly_level", ""), 0),
        1 if (r.get("has_annotation") or "").lower() == "true" else 0,
        1 if (r.get("from_type_material") or "").lower() == "true" else 0,
        opt_int(r.get("scaffold_n50")) or opt_int(r.get("contig_n50")) or 0,
        r.get("release_date", ""),
    )


def safe_js_json(text: str) -> str:
    return (
        text
        .replace("</", "<\\/")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def write_shards(
    rows: list[dict[str, str]],
    qc1_map: dict[str, dict[str, Any]],
    qc2_map: dict[str, dict[str, Any]],
    core_accs: set[str],
    sp_counts: Counter[str],
) -> tuple[list[dict[str, Any]], dict[str, list[str]]]:
    if SHARDS_DIR.exists():
        shutil.rmtree(SHARDS_DIR)
    SHARDS_DIR.mkdir(parents=True, exist_ok=True)

    by_phylum: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        phy = (r.get("phylum") or "Unassigned / Incertae sedis").strip()
        by_phylum[phy].append(r)

    shard_manifest: list[dict[str, Any]] = []
    phylum_to_shards: dict[str, list[str]] = defaultdict(list)

    for phy, phy_rows in sorted(by_phylum.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        phy_slug = slugify(phy)
        if len(phy_rows) <= SHARD_SPLIT_THRESHOLD:
            shard_id = phy_slug
            compact = [to_compact_row(r, qc1_map, qc2_map, core_accs, sp_counts[r.get("species", "")]) for r in phy_rows]
            doc = {"shard_id": shard_id, "phylum": phy, "class_name": None, "cols": COMPACT_COLS, "rows": compact}
            raw_json = json.dumps(doc, separators=(",", ":"), ensure_ascii=False)
            fpath = SHARDS_DIR / f"{shard_id}.json"
            fpath.write_text(raw_json + "\n", encoding="utf-8")
            shard_manifest.append({
                "id": shard_id,
                "phylum": phy,
                "class_name": None,
                "label": phy,
                "file": f"data/shards/{shard_id}.json",
                "assemblies": len(phy_rows),
                "species": len({r.get("species", "") for r in phy_rows if r.get("species")}),
                "bytes": fpath.stat().st_size,
            })
            phylum_to_shards[phy].append(shard_id)
        else:
            # Split oversized phylum by class (and chunk any huge class) so every shard loads fast.
            by_cls: dict[str, list[dict[str, str]]] = defaultdict(list)
            for r in phy_rows:
                cls = (r.get("class") or "Unassigned class").strip()
                by_cls[cls].append(r)
            for cls, cls_rows in sorted(by_cls.items(), key=lambda kv: (-len(kv[1]), kv[0])):
                cls_slug = slugify(cls)
                if len(cls_rows) <= CLASS_CHUNK_THRESHOLD:
                    chunks = [(f"{phy_slug}__{cls_slug}", cls, cls_rows)]
                else:
                    # Sort deterministically by species then accession and split evenly into chunks
                    cls_sorted = sorted(cls_rows, key=lambda r: (r.get("species", ""), r["assembly_accession"]))
                    chunks = []
                    n_chunks = (len(cls_sorted) + CLASS_CHUNK_THRESHOLD - 1) // CLASS_CHUNK_THRESHOLD
                    for i in range(n_chunks):
                        part = cls_sorted[i * CLASS_CHUNK_THRESHOLD : (i + 1) * CLASS_CHUNK_THRESHOLD]
                        chunks.append((f"{phy_slug}__{cls_slug}_p{i+1}", f"{cls} (part {i+1}/{n_chunks})", part))
                for shard_id, label_cls, part_rows in chunks:
                    compact = [to_compact_row(r, qc1_map, qc2_map, core_accs, sp_counts[r.get("species", "")]) for r in part_rows]
                    doc = {"shard_id": shard_id, "phylum": phy, "class_name": cls, "cols": COMPACT_COLS, "rows": compact}
                    raw_json = json.dumps(doc, separators=(",", ":"), ensure_ascii=False)
                    fpath = SHARDS_DIR / f"{shard_id}.json"
                    fpath.write_text(raw_json + "\n", encoding="utf-8")
                    shard_manifest.append({
                        "id": shard_id,
                        "phylum": phy,
                        "class_name": cls,
                        "label": f"{phy} · {label_cls}",
                        "file": f"data/shards/{shard_id}.json",
                        "assemblies": len(part_rows),
                        "species": len({r.get("species", "") for r in part_rows if r.get("species")}),
                        "bytes": fpath.stat().st_size,
                    })
                    phylum_to_shards[phy].append(shard_id)

    return shard_manifest, dict(phylum_to_shards)


def main() -> int:
    manifest = load_json(MANIFEST_PATH)
    clades_doc = load_json(DATA_DIR / "clades.json")
    genomes_gz = DATA_DIR / "genomes_all.tsv.gz"
    rows = load_genomes(genomes_gz)
    ref_genomes = load_json(DATA_DIR / "ref_genomes.json")
    literature = load_json(DATA_DIR / "literature.json")
    summary_doc = load_json(DATA_DIR / "genomes_summary.json") if (DATA_DIR / "genomes_summary.json").exists() else {}
    qc1_map = load_qc_tsv(DATA_DIR / "assembly_qc_stage1.tsv")
    qc2_map = load_qc_tsv(DATA_DIR / "assembly_qc_stage2.tsv")
    refseq_path = DATA_DIR / "refseq_catalog.json"
    refseq_catalog = load_json(refseq_path) if refseq_path.exists() else None
    refseq_by_match: dict[str, dict[str, Any]] = {}
    if refseq_catalog:
        for rs_asm in refseq_catalog.get("assemblies", []):
            for key in (
                rs_asm.get("matched_genomes_tsv_accession"),
                rs_asm.get("paired_genbank_accession"),
                rs_asm.get("refseq_accession"),
            ):
                if key:
                    refseq_by_match[key] = rs_asm

    by_acc = {r["assembly_accession"]: r for r in rows}
    core_accs = {r["insdc_accession"] for r in ref_genomes}

    # Validate cross-references strictly so zero fabricated/mismatched accessions slip in.
    for ref in ref_genomes:
        acc = ref["insdc_accession"]
        if acc not in by_acc:
            raise ValueError(f"ref_genomes.json entry {ref['id']} references accession {acc!r} not found in genomes_all.tsv.gz")
    for paper in literature:
        for acc in paper.get("assembly_accessions", []):
            if acc not in by_acc:
                raise ValueError(f"literature.json entry {paper['id']} references accession {acc!r} not found in genomes_all.tsv.gz")

    # Enrich RefFungiGenomes with live NCBI stats + any QC Stage 1/2 scores
    ref_enriched = []
    for ref in ref_genomes:
        item = dict(ref)
        r = by_acc[ref["insdc_accession"]]
        item["paired_accession"] = r.get("paired_accession") or None
        item["phylum"] = r.get("phylum") or ref.get("phylum")
        item["class_name"] = r.get("class") or ref.get("class_name")
        item["order"] = r.get("order") or ref.get("order")
        item["family"] = r.get("family") or ref.get("family")
        item["assembly_level"] = r.get("assembly_level") or ref.get("assembly_level")
        item["is_ncbi_reference"] = (r.get("is_reference") or "").lower() == "true"
        item["from_type_material"] = (r.get("from_type_material") or "").lower() == "true"
        item["has_annotation"] = (r.get("has_annotation") or "").lower() == "true"
        item["protein_coding_genes"] = opt_int(r.get("protein_coding_genes"))
        item["bioproject"] = r.get("bioproject") or None
        item["release_date"] = r.get("release_date") or None
        item["size_bp"] = opt_int(r.get("size_bp"))
        item["n50"] = opt_int(r.get("scaffold_n50")) or opt_int(r.get("contig_n50"))
        item["gc_pct"] = opt_float(r.get("gc_pct"))
        q1 = qc1_map.get(ref["insdc_accession"])
        q2 = qc2_map.get(ref["insdc_accession"])
        item["triage_tier"] = q1["triage_tier"] if q1 else "pending"
        item["qc_stage1"] = q1
        item["qc_stage2"] = q2
        if q1 and q1.get("total_bp"):
            item["size_bp"] = q1["total_bp"]
        if q1 and q1.get("n50"):
            item["n50"] = q1["n50"]
        rs_match = refseq_by_match.get(ref["insdc_accession"]) or refseq_by_match.get(item.get("paired_accession") or "")
        if rs_match:
            item["refseq"] = {
                "accession": rs_match["refseq_accession"],
                "gene_count": rs_match["gene_count"],
                "protein_count": rs_match["protein_count"],
                "genes_with_go": rs_match["genes_with_go"],
                "named_protein_count": rs_match["named_protein_count"],
                "effector_annotated_count": rs_match["effector_annotated_count"],
            }
        ref_enriched.append(item)

    # Compute 1 best representative per species for instant initial browsing (~7,600 rows)
    sp_groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    sp_counts: Counter[str] = Counter()
    for r in rows:
        sp = (r.get("species") or r["assembly_accession"]).strip()
        sp_groups[sp].append(r)
        sp_counts[sp] += 1

    species_reps = []
    for sp in sorted(sp_groups.keys()):
        best = max(sp_groups[sp], key=lambda x: rep_rank(x, core_accs, qc1_map))
        species_reps.append(to_compact_row(best, qc1_map, qc2_map, core_accs, len(sp_groups[sp])))

    # Build shards for all ~27,267+ NCBI assemblies
    shard_manifest, phylum_to_shards = write_shards(rows, qc1_map, qc2_map, core_accs, sp_counts)

    # Build phyla summary cards ordered by assembly count
    phylum_nodes = clades_doc["root"]["children"][0]["children"][0]["children"][0]["children"][0]["children"][0]["children"][0]["children"][0]["children"]
    phyla_summary = []
    for node in phylum_nodes:
        phy = node["clade_name"]
        st = node["stats"]
        phyla_summary.append({
            "name": phy,
            "common_name": node.get("common_name", ""),
            "wikidata_qid": node.get("wikidata_qid"),
            "ncbi_taxid": node.get("ncbi_taxid"),
            "summary": node.get("summary", ""),
            "assemblies": st["assemblies"],
            "species": st["species"],
            "genera": st["genera"],
            "classes": st.get("classes", 0),
            "orders": st.get("orders", 0),
            "complete": st["complete"],
            "annotated": st["annotated"],
            "reference": st["reference"],
            "shards": phylum_to_shards.get(phy, []),
        })

    level_counts = dict(Counter(r.get("assembly_level") or "Unreported" for r in rows).most_common())
    tier_counts = dict(Counter(q["triage_tier"] for q in qc1_map.values() if q.get("triage_tier")))
    top_genera = [
        {"genus": g, "assemblies": cnt}
        for g, cnt in Counter(r.get("genus", "") for r in rows if r.get("genus")).most_common(250)
    ]

    literature_sorted = sorted(literature, key=lambda x: (x.get("year", 0), x.get("id", "")), reverse=True)

    portal_index = {
        "schema_version": manifest["schema_version"],
        "generated_at": manifest.get("release", {}).get("updated_at") or manifest.get("updated_at"),
        "manifest_summary": {
            "id": manifest.get("id", manifest["atlas_id"]),
            "name": manifest.get("name", manifest["title"]),
            "tier": manifest.get("tier", 1),
            "status": manifest.get("status", "alpha"),
            "version": manifest.get("release", {}).get("version", manifest.get("version", "")),
            "updated_at": manifest.get("release", {}).get("updated_at", manifest.get("updated_at", "")),
            "updated_date": manifest.get("updated_at", ""),
            "taxonomy": manifest["taxonomy"],
            "curation": manifest.get("curation", {}),
            "child_portals": manifest.get("child_portals", []),
            "related_portals": manifest.get("related_portals", []),
            "license_data": manifest.get("release", {}).get("license_data", manifest.get("license", "CC-BY-4.0")),
            "license_code": manifest.get("release", {}).get("license_code", "MIT"),
            "urls": manifest.get("urls", {}),
            "identifiers_supported": manifest.get("identifiers_supported", []),
        },
        "counts": manifest.get("counts", {}),
        "pillars": manifest.get("pillars", {}),
        "qc": manifest.get("qc", {}),
        "baseline_comparison": {
            "baseline": summary_doc.get("baseline_2026_12_14", {}),
            "delta": summary_doc.get("delta_vs_baseline", {}),
            "snapshot_date": summary_doc.get("snapshot_date", manifest.get("updated_at")),
            "raw_gca_count": summary_doc.get("raw_gca_count"),
            "raw_gcf_count": summary_doc.get("raw_gcf_count"),
            "paired_gcf_merged": summary_doc.get("paired_gcf_merged_into_gca"),
            "refseq_only_kept": summary_doc.get("refseq_only_kept"),
        },
        "tier_counts": {
            "A_high_quality": tier_counts.get("A_high_quality", 0),
            "B_usable_draft": tier_counts.get("B_usable_draft", 0),
            "C_high_dup": tier_counts.get("C_high_dup", 0),
            "D_incomplete": tier_counts.get("D_incomplete", 0),
        },
        "level_counts": level_counts,
        "phyla_summary": phyla_summary,
        "top_genera": top_genera,
        "shard_manifest": shard_manifest,
        "compact_cols": COMPACT_COLS,
        "ref_genomes": ref_enriched,
        "species_reps": species_reps,
        "literature": literature_sorted,
        "clades": clades_doc,
        "refseq": refseq_catalog or {"totals": {"assemblies": 0}, "assemblies": []},
        "catalog_download": "data/openfungi_catalog.tsv.gz",
    }

    SITE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    index_path = SITE_DATA_DIR / "portal_index.json"
    compact_json = json.dumps(portal_index, separators=(",", ":"), ensure_ascii=False)
    index_path.write_text(compact_json + "\n", encoding="utf-8")

    # Downloadable full-catalog compressed TSV
    catalog_dst = SITE_DATA_DIR / "openfungi_catalog.tsv.gz"
    shutil.copyfile(genomes_gz, catalog_dst)

    # file:// fallback bundle escaping </, U+2028, U+2029
    credits_path = SITE_DIR / "assets" / "images" / "CREDITS.json"
    credits_data = load_json(credits_path) if credits_path.exists() else []
    bundle_path = SITE_DATA_DIR / "portal_bundle.js"
    bundle_path.write_text(
        f"window.__OPENFUNGI_PORTAL_DATA__ = {safe_js_json(compact_json)};\n"
        f"window.__OPENFUNGI_CREDITS__ = {safe_js_json(json.dumps(credits_data, separators=(',', ':'), ensure_ascii=False))};\n",
        encoding="utf-8",
    )

    shutil.copyfile(MANIFEST_PATH, SITE_DIR / "manifest.json")

    total_shard_kb = sum(s["bytes"] for s in shard_manifest) / 1024
    max_shard_kb = max((s["bytes"] for s in shard_manifest), default=0) / 1024
    rt = (refseq_catalog or {}).get("totals", {})
    print(
        f"Built site/data/portal_index.json ({index_path.stat().st_size/1024:.1f} KiB), "
        f"portal_bundle.js ({bundle_path.stat().st_size/1024:.1f} KiB), "
        f"openfungi_catalog.tsv.gz ({catalog_dst.stat().st_size/1024:.1f} KiB), "
        f"{len(shard_manifest)} shards (total {total_shard_kb:.1f} KiB, max {max_shard_kb:.1f} KiB), "
        f"and copied site/manifest.json "
        f"[{len(ref_enriched)} ref, {len(species_reps):,} species reps, {len(rows):,} total assemblies, "
        f"{rt.get('assemblies', 0)} RefSeq ({rt.get('genes', 0):,} genes, {rt.get('proteins', 0):,} proteins), "
        f"{len(literature_sorted)} lit]."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
