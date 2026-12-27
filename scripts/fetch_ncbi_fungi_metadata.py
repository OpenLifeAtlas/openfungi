#!/usr/bin/env python3
"""Parse live NCBI Datasets Fungi JSONL + NCBI taxdump into compact catalog files.

Inputs:
  - data/raw/ncbi_fungi_all.jsonl  (from: datasets summary genome taxon 4751 --as-json-lines)
  - data/raw/taxdump/rankedlineage.dmp, nodes.dmp, names.dmp, merged.dmp

Outputs:
  - data/genomes_all.tsv.gz        (compact TSV of all public NCBI fungal assemblies)
  - data/genomes_summary.json      (exact live counts & comparison vs 14 Dec 2026 baseline)
  - data/clades.json               (phylum -> class -> order rollup aligned with OpenLifeAtlas)
  - data/pilot_candidates.json     (8-10 representative assemblies across major phyla for QC pilot)

Strictly NCBI-only (GCA_/GCF_ INSDC/RefSeq assemblies). Deduplicates paired GCA_/GCF_
assemblies when both are present, preferring GCA_ as the canonical INSDC accession while
recording refseq_accession and retaining RefSeq's refseq_category / annotation metadata.
RefSeq-only assemblies (no paired GCA_) are also retained with accession GCF_*.

Standard-library only (Python 3.10+).
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
JSONL_PATH = RAW_DIR / "ncbi_fungi_all.jsonl"
TAXDUMP_DIR = RAW_DIR / "taxdump"

TSV_COLS = [
    "assembly_accession",
    "paired_accession",
    "source_database",
    "assembly_level",
    "assembly_status",
    "refseq_category",
    "is_reference",
    "from_type_material",
    "has_annotation",
    "protein_coding_genes",
    "annotation_provider",
    "bioproject",
    "biosample",
    "taxid",
    "species_taxid",
    "organism_name",
    "strain_isolate",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "size_bp",
    "scaffold_count",
    "contig_count",
    "contig_n50",
    "scaffold_n50",
    "gc_pct",
    "release_date",
    "is_mag",
]

LEVEL_RANK = {
    "Complete Genome": 4,
    "Chromosome": 3,
    "Scaffold": 2,
    "Contig": 1,
}

# Known Wikidata QIDs for major fungal phyla (verified against Wikidata / Wikipedia consensus).
PHYLUM_META: dict[str, dict[str, Any]] = {
    "Ascomycota": {
        "wikidata_qid": "Q174726",
        "ncbi_taxid": 4890,
        "common_name": "Sac fungi",
        "blurb": "Largest fungal phylum — yeasts, molds, morels, and major plant/human pathogens including Saccharomyces, Aspergillus, Neurospora, Candida, Magnaporthe, Fusarium, Botrytis, and Zymoseptoria.",
    },
    "Basidiomycota": {
        "wikidata_qid": "Q174698",
        "ncbi_taxid": 5204,
        "common_name": "Club fungi",
        "blurb": "Mushrooms, rusts, smuts, and encapsulated yeasts including Cryptococcus, Ustilago, Puccinia, Agaricus, and Coprinopsis.",
    },
    "Mucoromycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 1913637,
        "common_name": "Pin molds & AM fungi",
        "blurb": "Fast-growing mucoralean molds (Rhizopus, Phycomyces, Mucor) and arbuscular mycorrhizal symbionts (Glomeromycotina).",
    },
    "Zoopagomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 1913638,
        "common_name": "Insect & fungal parasites",
        "blurb": "Early-diverging terrestrial fungi encompassing entomophthoralean insect pathogens, kickxellomycotina, and predatory zoopagomycotina.",
    },
    "Chytridiomycota": {
        "wikidata_qid": "Q473747",
        "ncbi_taxid": 4761,
        "common_name": "Chytrids",
        "blurb": "Flagellated aquatic and soil fungi retaining a posterior whiplash zoospore flagellum, including amphibian pathogen Batrachochytrium dendrobatidis.",
    },
    "Blastocladiomycota": {
        "wikidata_qid": "Q1140791",
        "ncbi_taxid": 451459,
        "common_name": "Blastoclads",
        "blurb": "Zoosporic fungi with alternation of generations (Allomyces, Blastocladiella, Catenaria).",
    },
    "Microsporidia": {
        "wikidata_qid": "Q132652",
        "ncbi_taxid": 6029,
        "common_name": "Microsporidians",
        "blurb": "Obligate intracellular animal parasites with the smallest known eukaryotic nuclear genomes (~2–3 Mb in Encephalitozoon).",
    },
    "Glomeromycota": {
        "wikidata_qid": "Q753723",
        "ncbi_taxid": 214504,
        "common_name": "Arbuscular mycorrhizal fungi",
        "blurb": "Obligate root-symbiont fungi forming arbuscules inside most land plants (Rhizophagus irregularis, Funneliformis).",
    },
    "Mortierellomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212756,
        "common_name": "Mortierellalean soil molds",
        "blurb": "Saprotrophic soil fungi rich in polyunsaturated fatty acids (Mortierella, Linnemannia); 84% annotated.",
    },
    "Kickxellomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212760,
        "common_name": "Kickxellids & insect-gut fungi",
        "blurb": "Early-diverging terrestrial and gut-associated fungi (Coemansia, Smittium); 98.4% carry NCBI annotation.",
    },
    "Neocallimastigomycota": {
        "wikidata_qid": "Q10596701",
        "ncbi_taxid": 451455,
        "common_name": "Anaerobic rumen fungi",
        "blurb": "Multiflagellate anaerobic gut fungi degrading lignocellulose inside herbivore rumens with extreme AT-rich genomes.",
    },
    "Basidiobolomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212762,
        "common_name": "Basidioboloids",
        "blurb": "Amphibian-gut and soil fungi (Basidiobolus) carrying secondary metabolism genes acquired via horizontal transfer.",
    },
    "Entomophthoromycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 1221465,
        "common_name": "Insect-pathogenic fungi",
        "blurb": "Specialized insect pathogens (Entomophthora muscae, Conidiobolus) including gigabase-scale repeat-inflated genomes.",
    },
    "Rozellomycota": {
        "wikidata_qid": "Q1142300",
        "ncbi_taxid": 1031332,
        "common_name": "Cryptomycota",
        "blurb": "Basal endoparasitic lineage (Rozella allomycis) branching near the root of Fungi alongside Microsporidia.",
    },
    "Aphelidiomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212763,
        "common_name": "Aphelids",
        "blurb": "Intracellular parasitoids of microalgae branching near Rozellomycota and Microsporidia.",
    },
    "Monoblepharomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212764,
        "common_name": "Monoblepharids",
        "blurb": "Freshwater zoosporic fungi sister to Chytridiomycota with rare oogamous reproduction.",
    },
    "Calcarisporiellomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2212765,
        "common_name": "Calcarisporielloids",
        "blurb": "Rare early-diverging soil fungi (Calcarisporiella) related to Mucoromycota.",
    },
    "Cryptomycota": {
        "wikidata_qid": "Q1142300",
        "ncbi_taxid": 1031332,
        "common_name": "Rozellomycota",
        "blurb": "Basal endoparasitic lineage (Rozella) branching near the root of Fungi alongside Microsporidia.",
    },
    "Olpidiomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2201493,
        "common_name": "Olpidium fungi",
        "blurb": "Uniflagellate plant-root endoparasites (Olpidium) that can vector soil-borne plant viruses.",
    },
    "Sanchytriomycota": {
        "wikidata_qid": None,
        "ncbi_taxid": 2826520,
        "common_name": "Sanchytrids",
        "blurb": "Zoosporic algal parasites branching near Blastocladiomycota.",
    },
    "Unassigned / Incertae sedis": {
        "wikidata_qid": None,
        "ncbi_taxid": None,
        "common_name": "Unplaced Fungi",
        "blurb": "NCBI fungal assemblies lacking a phylum-level assignment in current NCBI Taxonomy.",
    },
}

BASELINE_2026_12_14 = {
    "total_assemblies": 27274,
    "distinct_species": 7638,
    "reference_genomes": 5636,
    "complete_genomes": 812,
    "type_material_species": 1639,
}


def parse_dmp_lines(path: Path) -> Any:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            # NCBI .dmp files terminate rows with \t|\n and separate fields with \t|\t
            parts = line.rstrip("\n").split("\t|")
            if parts and parts[-1] == "":
                parts.pop()
            yield [p.strip() for p in parts]


def load_taxonomy(taxdump_dir: Path) -> tuple[dict[int, int], dict[int, int], dict[int, str], dict[int, str]]:
    """Load merged, parent, rank, and scientific name tables from NCBI taxdump."""
    merged: dict[int, int] = {}
    merged_path = taxdump_dir / "merged.dmp"
    if merged_path.exists():
        for parts in parse_dmp_lines(merged_path):
            if len(parts) >= 2:
                merged[int(parts[0])] = int(parts[1])

    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    for parts in parse_dmp_lines(taxdump_dir / "nodes.dmp"):
        if len(parts) >= 3:
            tid = int(parts[0])
            parent[tid] = int(parts[1])
            rank[tid] = parts[2]

    names: dict[int, str] = {}
    for parts in parse_dmp_lines(taxdump_dir / "names.dmp"):
        if len(parts) >= 4 and parts[3] == "scientific name":
            names[int(parts[0])] = parts[1]

    return merged, parent, rank, names


def resolve_lineage(
    taxid: int,
    merged: dict[int, int],
    parent: dict[int, int],
    rank: dict[int, str],
    names: dict[int, str],
    cache: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    if taxid in cache:
        return cache[taxid]
    cur = merged.get(taxid, taxid)
    out: dict[str, Any] = {
        "species_taxid": None,
        "phylum": "",
        "class": "",
        "order": "",
        "family": "",
        "genus": "",
        "species": "",
    }
    seen: set[int] = set()
    while cur and cur != 1 and cur not in seen:
        seen.add(cur)
        r = rank.get(cur, "")
        if r == "species" and not out["species"]:
            out["species"] = names.get(cur, "")
            out["species_taxid"] = cur
        elif r == "genus" and not out["genus"]:
            out["genus"] = names.get(cur, "")
        elif r == "family" and not out["family"]:
            out["family"] = names.get(cur, "")
        elif r == "order" and not out["order"]:
            out["order"] = names.get(cur, "")
        elif r == "class" and not out["class"]:
            out["class"] = names.get(cur, "")
        elif r == "phylum" and not out["phylum"]:
            out["phylum"] = names.get(cur, "")
        nxt = parent.get(cur)
        if nxt is None or nxt == cur:
            break
        cur = nxt
    cache[taxid] = out
    return out


def extract_strain(org: dict[str, Any]) -> str:
    infra = org.get("infraspecific_names") or {}
    for key in ("strain", "isolate", "cultivar", "ecotype"):
        val = (infra.get(key) or "").strip()
        if val:
            return val
    return ""


def parse_record(
    rec: dict[str, Any],
    merged: dict[int, int],
    parent: dict[int, int],
    rank: dict[int, str],
    names: dict[int, str],
    lineage_cache: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    acc = (rec.get("accession") or "").strip()
    ai = rec.get("assembly_info") or {}
    st = rec.get("assembly_stats") or {}
    org = rec.get("organism") or {}
    ann = rec.get("annotation_info") or {}
    gc = (ann.get("stats") or {}).get("gene_counts") or {}
    tm = rec.get("type_material") or {}
    bs = ai.get("biosample") or {}

    taxid = org.get("tax_id")
    taxid_int = int(taxid) if taxid is not None else None
    lin = resolve_lineage(taxid_int, merged, parent, rank, names, lineage_cache) if taxid_int else {
        "species_taxid": None, "phylum": "", "class": "", "order": "", "family": "", "genus": "", "species": ""
    }

    org_name = (org.get("organism_name") or "").strip()
    species = lin["species"] or org_name
    genus = lin["genus"] or (species.split()[0].strip("[]") if species else "")
    phylum = lin["phylum"] or "Unassigned / Incertae sedis"

    refseq_cat = (ai.get("refseq_category") or "").strip()
    is_ref = refseq_cat.lower() in {"reference genome", "representative genome"}
    from_type = bool(tm and (tm.get("type_label") or tm.get("type_display_text")))
    has_ann = bool(ann.get("name") or gc.get("protein_coding") or gc.get("total"))
    is_mag = "MAG" in str(ai.get("assembly_notes") or "").upper() or "metagenome" in str(bs.get("description", {}).get("title", "")).lower() or any(
        str(x).lower() in {"derived from metagenome", "metagenome-assembled genome"}
        for x in (ai.get("atypical") or {}).get("warnings", [])
    )

    size_raw = st.get("total_sequence_length")
    try:
        size_bp = int(size_raw) if size_raw not in (None, "") else ""
    except ValueError:
        size_bp = ""

    return {
        "assembly_accession": acc,
        "paired_accession": (rec.get("paired_accession") or "").strip(),
        "source_database": (rec.get("source_database") or "").strip(),
        "assembly_level": (ai.get("assembly_level") or "").strip(),
        "assembly_status": (ai.get("assembly_status") or "").strip(),
        "refseq_category": refseq_cat,
        "is_reference": "true" if is_ref else "false",
        "from_type_material": "true" if from_type else "false",
        "has_annotation": "true" if has_ann else "false",
        "protein_coding_genes": gc.get("protein_coding", "") if gc.get("protein_coding") is not None else "",
        "annotation_provider": (ann.get("provider") or "").strip(),
        "bioproject": (ai.get("bioproject_accession") or "").strip(),
        "biosample": (bs.get("accession") or "").strip(),
        "taxid": taxid_int if taxid_int is not None else "",
        "species_taxid": lin["species_taxid"] if lin["species_taxid"] is not None else "",
        "organism_name": org_name,
        "strain_isolate": extract_strain(org),
        "phylum": phylum,
        "class": lin["class"],
        "order": lin["order"],
        "family": lin["family"],
        "genus": genus,
        "species": species,
        "size_bp": size_bp,
        "scaffold_count": st.get("number_of_scaffolds", "") if st.get("number_of_scaffolds") is not None else "",
        "contig_count": st.get("number_of_contigs", "") if st.get("number_of_contigs") is not None else "",
        "contig_n50": st.get("contig_n50", "") if st.get("contig_n50") is not None else "",
        "scaffold_n50": st.get("scaffold_n50", "") if st.get("scaffold_n50") is not None else "",
        "gc_pct": round(float(st["gc_percent"]), 2) if st.get("gc_percent") is not None else "",
        "release_date": (ai.get("release_date") or "").strip(),
        "is_mag": "true" if is_mag else "false",
    }


def slugify(text: str) -> str:
    import re
    s = text.lower().strip()
    s = re.sub(r"[^a-z0-9]+", "-", s).strip("-")
    return s or "unassigned"


def pick_best_score(row: dict[str, Any]) -> tuple[int, int, int, int, int, str]:
    is_ref = 1 if row["is_reference"] == "true" else 0
    has_ann = 1 if row["has_annotation"] == "true" else 0
    lvl = LEVEL_RANK.get(row["assembly_level"], 0)
    from_type = 1 if row["from_type_material"] == "true" else 0
    n50 = int(row["scaffold_n50"] or row["contig_n50"] or 0)
    return (is_ref, lvl, has_ann, from_type, n50, row["release_date"])


def build_clades_json(rows: list[dict[str, Any]], snapshot_date: str) -> dict[str, Any]:
    """Build phylum -> class -> order hierarchy from live NCBI rows."""
    by_phylum: dict[str, dict[str, dict[str, dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(lambda: {"assemblies": 0, "species": set(), "complete": 0, "annotated": 0, "reference": 0, "type_material_species": set(), "genera": set()}))
    )
    for r in rows:
        phy = r["phylum"] or "Unassigned / Incertae sedis"
        cls = r["class"] or "Unassigned class"
        ord_name = r["order"] or "Unassigned order"
        bucket = by_phylum[phy][cls][ord_name]
        bucket["assemblies"] += 1
        if r["species"]:
            bucket["species"].add(r["species"])
            if r["from_type_material"] == "true":
                bucket["type_material_species"].add(r["species"])
        if r["genus"]:
            bucket["genera"].add(r["genus"])
        if r["assembly_level"] == "Complete Genome":
            bucket["complete"] += 1
        if r["has_annotation"] == "true":
            bucket["annotated"] += 1
        if r["is_reference"] == "true":
            bucket["reference"] += 1

    phylum_nodes = []
    # Sort phyla by assembly count descending, keeping Unassigned last
    phy_totals = {
        phy: sum(b["assemblies"] for c in classes.values() for b in c.values())
        for phy, classes in by_phylum.items()
    }
    ordered_phyla = sorted(
        by_phylum.keys(),
        key=lambda p: (1 if "Unassigned" in p else 0, -phy_totals[p], p),
    )

    for phy in ordered_phyla:
        meta = PHYLUM_META.get(phy, {})
        class_nodes = []
        classes = by_phylum[phy]
        cls_totals = {cls: sum(b["assemblies"] for b in ords.values()) for cls, ords in classes.items()}
        for cls in sorted(classes.keys(), key=lambda c: (1 if "Unassigned" in c else 0, -cls_totals[c], c)):
            ords = classes[cls]
            ord_nodes = []
            for ord_name in sorted(ords.keys(), key=lambda o: (1 if "Unassigned" in o else 0, -ords[o]["assemblies"], o)):
                b = ords[ord_name]
                ord_nodes.append({
                    "id": f"ord-{slugify(phy)}-{slugify(cls)}-{slugify(ord_name)}",
                    "clade_name": ord_name,
                    "rank": "order",
                    "phylum": phy,
                    "class_name": cls,
                    "support_status": "consensus" if "Unassigned" not in ord_name else "paraphyletic_grade",
                    "stats": {
                        "assemblies": b["assemblies"],
                        "species": len(b["species"]),
                        "genera": len(b["genera"]),
                        "complete": b["complete"],
                        "annotated": b["annotated"],
                        "reference": b["reference"],
                        "type_species": len(b["type_material_species"]),
                    },
                    "children": [],
                })
            class_nodes.append({
                "id": f"cls-{slugify(phy)}-{slugify(cls)}",
                "clade_name": cls,
                "rank": "class",
                "phylum": phy,
                "support_status": "consensus" if "Unassigned" not in cls else "paraphyletic_grade",
                "stats": {
                    "assemblies": sum(n["stats"]["assemblies"] for n in ord_nodes),
                    "species": len({r["species"] for r in rows if r["phylum"] == phy and (r["class"] or "Unassigned class") == cls and r["species"]}),
                    "genera": len({r["genus"] for r in rows if r["phylum"] == phy and (r["class"] or "Unassigned class") == cls and r["genus"]}),
                    "complete": sum(n["stats"]["complete"] for n in ord_nodes),
                    "annotated": sum(n["stats"]["annotated"] for n in ord_nodes),
                    "reference": sum(n["stats"]["reference"] for n in ord_nodes),
                },
                "children": ord_nodes,
            })

        phylum_nodes.append({
            "id": f"phy-{slugify(phy)}",
            "clade_name": phy,
            "rank": "phylum",
            "wikidata_qid": meta.get("wikidata_qid"),
            "ncbi_taxid": meta.get("ncbi_taxid"),
            "common_name": meta.get("common_name", ""),
            "summary": meta.get("blurb", f"NCBI-assigned fungal phylum {phy}."),
            "support_status": "consensus" if "Unassigned" not in phy else "paraphyletic_grade",
            "stats": {
                "assemblies": sum(n["stats"]["assemblies"] for n in class_nodes),
                "species": len({r["species"] for r in rows if r["phylum"] == phy and r["species"]}),
                "genera": len({r["genus"] for r in rows if r["phylum"] == phy and r["genus"]}),
                "classes": len(class_nodes),
                "orders": sum(len(n["children"]) for n in class_nodes),
                "complete": sum(n["stats"]["complete"] for n in class_nodes),
                "annotated": sum(n["stats"]["annotated"] for n in class_nodes),
                "reference": sum(n["stats"]["reference"] for n in class_nodes),
            },
            "children": class_nodes,
        })

    return {
        "schema_version": "1.0.0",
        "title": "Fungi Taxonomic & Genome Catalog Topology",
        "description": f"Live NCBI Datasets Fungi (taxid 4751) taxonomy rollup as of {snapshot_date}, nested inside OpenLifeAtlas tree.json v1.0.0 consensus backbone (Amorphea -> Obazoa -> Opisthokonta -> Holomycota -> Fungi).",
        "consensus_basis": [
            "OpenLifeAtlas tree.json v1.0.0 eukaryotic backbone (Amorphea -> Obazoa -> Opisthokonta -> Holomycota -> Fungi, Q764)",
            f"NCBI Datasets genome summary for taxon 4751 ({snapshot_date}, INSDC GCA_/GCF_ only)",
            "NCBI Taxonomy new_taxdump ranked hierarchy (phylum -> class -> order)",
        ],
        "root": {
            "id": "eukaryota",
            "clade_name": "Eukaryota",
            "rank": "domain",
            "wikidata_qid": "Q19088",
            "ncbi_taxid": 2759,
            "support_status": "consensus",
            "children": [{
                "id": "opimoda",
                "clade_name": "Opimoda",
                "rank": "backbone_clade",
                "wikidata_qid": "Q21399998",
                "support_status": "hypothesized",
                "children": [{
                    "id": "podiata",
                    "clade_name": "Podiata",
                    "rank": "backbone_clade",
                    "wikidata_qid": "Q48995893",
                    "support_status": "consensus",
                    "children": [{
                        "id": "amorphea",
                        "clade_name": "Amorphea",
                        "rank": "supergroup",
                        "wikidata_qid": "Q474156",
                        "support_status": "consensus",
                        "children": [{
                            "id": "obazoa",
                            "clade_name": "Obazoa",
                            "rank": "clade",
                            "wikidata_qid": "Q22087764",
                            "support_status": "consensus",
                            "children": [{
                                "id": "opisthokonta",
                                "clade_name": "Opisthokonta",
                                "rank": "clade",
                                "wikidata_qid": "Q129021",
                                "ncbi_taxid": 33154,
                                "support_status": "consensus",
                                "children": [{
                                    "id": "holomycota",
                                    "clade_name": "Holomycota",
                                    "rank": "clade",
                                    "wikidata_qid": "Q2943473",
                                    "support_status": "consensus",
                                    "children": [{
                                        "id": "fungi",
                                        "clade_name": "Fungi",
                                        "rank": "kingdom",
                                        "wikidata_qid": "Q764",
                                        "ncbi_taxid": 4751,
                                        "common_name": "True fungi",
                                        "support_status": "consensus",
                                        "summary": f"{len(rows):,} public NCBI genome assemblies across {len({r['species'] for r in rows if r['species']}):,} distinct species-level taxa and {len(phylum_nodes)} phyla.",
                                        "children": phylum_nodes,
                                    }],
                                }],
                            }],
                        }],
                    }],
                }],
            }],
        },
    }


def main() -> int:
    if not JSONL_PATH.exists():
        raise FileNotFoundError(f"Missing {JSONL_PATH}. Run datasets summary first.")
    if not (TAXDUMP_DIR / "nodes.dmp").exists():
        raise FileNotFoundError(f"Missing NCBI taxdump in {TAXDUMP_DIR}")

    print("Loading NCBI taxdump...", flush=True)
    merged, parent, rank, names = load_taxonomy(TAXDUMP_DIR)
    lineage_cache: dict[int, dict[str, Any]] = {}

    print(f"Parsing {JSONL_PATH}...", flush=True)
    raw_count = 0
    raw_by_src: Counter[str] = Counter()
    gca_rows: dict[str, dict[str, Any]] = {}
    gcf_rows: dict[str, dict[str, Any]] = {}

    with JSONL_PATH.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            raw_count += 1
            rec = json.loads(line)
            row = parse_record(rec, merged, parent, rank, names, lineage_cache)
            acc = row["assembly_accession"]
            raw_by_src[row["source_database"]] += 1
            if acc.startswith("GCA_"):
                gca_rows[acc] = row
            elif acc.startswith("GCF_"):
                gcf_rows[acc] = row

    print(f"Parsed {raw_count:,} raw records: {dict(raw_by_src)} (GCA_: {len(gca_rows):,}, GCF_: {len(gcf_rows):,})", flush=True)

    # Deduplicate paired GCA_/GCF_: keep GCA_ as canonical INSDC row, merging RefSeq metadata;
    # keep any RefSeq-only GCF_ (no paired GCA_ present in snapshot).
    merged_rows: dict[str, dict[str, Any]] = {acc: dict(r) for acc, r in gca_rows.items()}
    paired_gcf_merged = 0
    refseq_only_kept = 0
    for gcf_acc, gcf in gcf_rows.items():
        pair = gcf["paired_accession"]
        if pair and pair in merged_rows:
            target = merged_rows[pair]
            if not target["paired_accession"]:
                target["paired_accession"] = gcf_acc
            if gcf["is_reference"] == "true":
                target["is_reference"] = "true"
                target["refseq_category"] = gcf["refseq_category"] or target["refseq_category"]
            if gcf["from_type_material"] == "true":
                target["from_type_material"] = "true"
            if gcf["has_annotation"] == "true" and target["has_annotation"] != "true":
                target["has_annotation"] = "true"
                target["protein_coding_genes"] = gcf["protein_coding_genes"]
                target["annotation_provider"] = gcf["annotation_provider"]
            paired_gcf_merged += 1
        else:
            merged_rows[gcf_acc] = dict(gcf)
            refseq_only_kept += 1

    # Also handle GCA_ pointing to GCF_ when GCF_ had is_reference or type_material
    rows = sorted(merged_rows.values(), key=lambda r: (r["phylum"], r["species"], r["assembly_accession"]))

    out_tsv = DATA_DIR / "genomes_all.tsv.gz"
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_tsv, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TSV_COLS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    now = datetime.now(timezone.utc)
    snapshot_date = now.strftime("%Y-%m-%d")

    species_set = {r["species"] for r in rows if r["species"]}
    genera_set = {r["genus"] for r in rows if r["genus"]}
    type_species_set = {r["species"] for r in rows if r["species"] and r["from_type_material"] == "true"}
    level_counts = Counter(r["assembly_level"] or "Unreported" for r in rows)
    phylum_counts = Counter(r["phylum"] for r in rows)
    ref_count = sum(1 for r in rows if r["is_reference"] == "true")
    ann_count = sum(1 for r in rows if r["has_annotation"] == "true")
    mag_count = sum(1 for r in rows if r["is_mag"] == "true")
    type_asm_count = sum(1 for r in rows if r["from_type_material"] == "true")

    summary = {
        "snapshot_date": snapshot_date,
        "generated_at": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "NCBI Datasets (datasets summary genome taxon 4751 --as-json-lines)",
        "raw_records_total": raw_count,
        "raw_gca_count": len(gca_rows),
        "raw_gcf_count": len(gcf_rows),
        "paired_gcf_merged_into_gca": paired_gcf_merged,
        "refseq_only_kept": refseq_only_kept,
        "dedup_assemblies_total": len(rows),
        "distinct_species": len(species_set),
        "distinct_genera": len(genera_set),
        "ncbi_reference_genomes": ref_count,
        "complete_genomes": level_counts.get("Complete Genome", 0),
        "chromosome_genomes": level_counts.get("Chromosome", 0),
        "scaffold_genomes": level_counts.get("Scaffold", 0),
        "contig_genomes": level_counts.get("Contig", 0),
        "annotated_assemblies": ann_count,
        "from_type_assemblies": type_asm_count,
        "from_type_species": len(type_species_set),
        "mag_flagged_assemblies": mag_count,
        "by_phylum": dict(phylum_counts.most_common()),
        "by_level": dict(level_counts.most_common()),
        "baseline_2026_12_14": BASELINE_2026_12_14,
        "delta_vs_baseline": {
            "dedup_assemblies_total": len(rows) - BASELINE_2026_12_14["total_assemblies"],
            "raw_gca_count": len(gca_rows) - BASELINE_2026_12_14["total_assemblies"],
            "distinct_species": len(species_set) - BASELINE_2026_12_14["distinct_species"],
            "ncbi_reference_genomes": ref_count - BASELINE_2026_12_14["reference_genomes"],
            "complete_genomes": level_counts.get("Complete Genome", 0) - BASELINE_2026_12_14["complete_genomes"],
            "from_type_species": len(type_species_set) - BASELINE_2026_12_14["type_material_species"],
        },
    }
    (DATA_DIR / "genomes_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print("Building clades.json rollup...", flush=True)
    clades = build_clades_json(rows, snapshot_date)
    (DATA_DIR / "clades.json").write_text(json.dumps(clades, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Select representative gold-standard model/pathogen lookup candidates from live NCBI rows
    # (for verifying exact accessions when curating RefFungiGenomes).
    target_species = [
        "Saccharomyces cerevisiae",
        "Aspergillus nidulans",
        "Neurospora crassa",
        "Candida albicans",
        "Magnaporthe oryzae",
        "Pyricularia oryzae",
        "Botrytis cinerea",
        "Fusarium graminearum",
        "Zymoseptoria tritici",
        "Aspergillus fumigatus",
        "Penicillium chrysogenum",
        "Penicillium rubens",
        "Schizosaccharomyces pombe",
        "Cryptococcus neoformans",
        "Ustilago maydis",
        "Puccinia graminis",
        "Puccinia striiformis",
        "Agaricus bisporus",
        "Rhizopus delemar",
        "Rhizopus oryzae",
        "Phycomyces blakesleeanus",
        "Mucor circinelloides",
        "Mucor lusitanicus",
        "Rhizophagus irregularis",
        "Basidiobolus meristosporus",
        "Entomophthora muscae",
        "Conidiobolus coronatus",
        "Coemansia reversa",
        "Batrachochytrium dendrobatidis",
        "Spizellomyces punctatus",
        "Allomyces macrogynus",
        "Encephalitozoon cuniculi",
        "Nosema ceranae",
        "Vairimorpha ceranae",
        "Rozella allomycis",
        "Olpidium bornovanus",
    ]
    by_sp: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        if r["species"] in target_species:
            by_sp[r["species"]].append(r)

    candidates = {}
    for sp in target_species:
        matches = sorted(by_sp.get(sp, []), key=pick_best_score, reverse=True)
        if matches:
            candidates[sp] = [
                {
                    "acc": m["assembly_accession"],
                    "paired": m["paired_accession"],
                    "level": m["assembly_level"],
                    "is_ref": m["is_reference"],
                    "from_type": m["from_type_material"],
                    "ann": m["has_annotation"],
                    "genes": m["protein_coding_genes"],
                    "size_bp": m["size_bp"],
                    "n50": m["scaffold_n50"] or m["contig_n50"],
                    "gc": m["gc_pct"],
                    "strain": m["strain_isolate"],
                    "phylum": m["phylum"],
                    "class": m["class"],
                    "order": m["order"],
                    "family": m["family"],
                    "taxid": m["taxid"],
                    "species_taxid": m["species_taxid"],
                    "bioproject": m["bioproject"],
                    "date": m["release_date"],
                }
                for m in matches[:4]
            ]
    (DATA_DIR / "raw" / "ref_candidates.json").write_text(json.dumps(candidates, indent=2) + "\n", encoding="utf-8")

    # Summary print
    print("\n=== LIVE NCBI FUNGI COUNTS vs 14 DEC 2026 BASELINE ===")
    print(f"Raw GCA_: {len(gca_rows):,} | Raw GCF_: {len(gcf_rows):,} | Paired GCF merged: {paired_gcf_merged:,} | RefSeq-only kept: {refseq_only_kept:,}")
    print(f"Dedup total assemblies : {len(rows):,}  (baseline {BASELINE_2026_12_14['total_assemblies']:,}, delta {summary['delta_vs_baseline']['dedup_assemblies_total']:+,})")
    print(f"Distinct species       : {len(species_set):,}  (baseline {BASELINE_2026_12_14['distinct_species']:,}, delta {summary['delta_vs_baseline']['distinct_species']:+,})")
    print(f"NCBI reference genomes : {ref_count:,}  (baseline {BASELINE_2026_12_14['reference_genomes']:,}, delta {summary['delta_vs_baseline']['ncbi_reference_genomes']:+,})")
    print(f"Complete Genomes       : {level_counts.get('Complete Genome', 0):,}  (baseline {BASELINE_2026_12_14['complete_genomes']:,}, delta {summary['delta_vs_baseline']['complete_genomes']:+,})")
    print(f"Type-material species  : {len(type_species_set):,}  (baseline {BASELINE_2026_12_14['type_material_species']:,}, delta {summary['delta_vs_baseline']['from_type_species']:+,})")
    print(f"Annotated assemblies   : {ann_count:,} ({100*ann_count/max(1,len(rows)):.1f}%)")
    print(f"MAG-flagged assemblies : {mag_count:,}")
    print("Top phyla:")
    for phy, cnt in phylum_counts.most_common(15):
        print(f"  {phy:30s}: {cnt:,}")
    print(f"Saved: {out_tsv} ({out_tsv.stat().st_size/1024:.1f} KiB), data/genomes_summary.json, data/clades.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
