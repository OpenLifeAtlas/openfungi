# OpenFungi

Tier 1 taxonomic genome portal for **Fungi** (`Q764`, `Amorphea → Obazoa → Opisthokonta → Holomycota → Fungi`) within the [**OpenLifeAtlas**](https://github.com/OpenLifeAtlas) federated portal ecosystem.

Static-first **Python stdlib + vanilla HTML/CSS/JS** with no Node.js / npm build step.

## Scope (v0.1)

- **NCBI-only source**: Public nuclear genome assemblies retrieved via NCBI Datasets (`datasets summary genome taxon 4751 --as-json-lines`, `GCA_`/`GCF_` INSDC/RefSeq only). External non-NCBI archives (e.g., MycoCosm, Zenodo, GWH) are deferred past v0.1.
- **Two-Pillar Living-Evidence Model (NO Preprint Radar)**:
  1. **RefFungiGenomes** (`data/ref_genomes.json`): Curated gold-standard representative fungal species spanning major phyla (*Ascomycota*, *Basidiomycota*, *Mucoromycota*, *Zoopagomycota*, *Chytridiomycota*, *Blastocladiomycota*, *Microsporidia*, *Cryptomycota*).
  2. **FungiGenomeIndex** (`data/literature.json`): Peer-reviewed landmark fungal genome and pangenome publications with Crossref-verified DOIs, linked assembly accessions, updates, and errata notes.
- **Selective Tier 2 bridges**: Placeholder outgoing links to **OpenEffectors** and **OpenPlantNLR** are attached only to plant-pathogenic fungi (not forced onto yeasts, saprotrophs, or animal pathogens).

## Scaling Architecture

To avoid shipping a monolithic 30–40 MB JSON payload on initial load:
- `site/data/portal_index.json` stays compact (~1.5–2.5 MiB raw), holding summary counts, `clades` rollups (`phylum → class → order`), `RefFungiGenomes`, `FungiGenomeIndex`, and **one best/reference representative per species**.
- `site/data/shards/*.json` lazy-loads the full ~27k NCBI catalog by phylum (with oversized phyla split by class/chunk).
- `site/data/openfungi_catalog.tsv.gz` provides a direct full-catalog download.
- `site/data/portal_bundle.js` provides a `file://` fallback loaded only when `location.protocol === "file:"` or `fetch` fails.

## Tiered QC Status

Do **not** download all ~27,273 fungal FASTAs in v0.1:
1. Metadata for all **27,273** deduplicated NCBI assemblies (`7,638` species, `5,638` NCBI refs, `812` Complete Genomes, `1,983` type-material species) is indexed in `data/genomes_all.tsv.gz` + `data/clades.json`.
2. **22 / 22 `RefFungiGenomes`** scored on **`fungi_odb12`** (`n = 1,122` markers, `compleasm 0.2.10`, 8 threads, 0 errors, total `3h 45m` for 21 newly downloaded + cached *A. nidulans*) in `data/assembly_qc_stage1.tsv` (`qc/assembly_qc.jsonl`).
   - Core filamentous Dikarya & *Mucoromycota* references reach `93–99.8%` completeness (*N. crassa* `99.8%`, *B. cinerea* `99.7%`, *F. graminearum* `99.3%`, *Z. tritici* `99.2%`, *P. oryzae* `99.2%`, *A. nidulans* `98.8%`, *A. fumigatus* `98.8%`, *P. blakesleeanus* `98.2%`, *M. maydis* `97.0%`, *C. neoformans* `96.9%`).
   - Biologically driven outliers on generic `fungi_odb12`: *R. delemar* (`C:97.7%, D:21.5%`, ancestral WGD), *A. macrogynus* (`C:82.1%, D:47.2%`, polyploid/dup), *S. cerevisiae* (`75.3%`), *C. albicans* (`80.8%`), *S. pombe* (`84.9%`), *R. allomycis* (`59.3%`), and *E. cuniculi* (`12.7%`, extreme genome compaction).
3. **Wave 1 (`812` Complete Genomes)** and **Wave 2** (type-material species / NCBI refs) remain optional follow-ups (note: Wave 1 is ~22.5 Gb total, ~95–115 hrs single-machine local at 8 threads).

## Local Build & Preview

```bash
# 1. Refresh metadata & clade rollup (requires data/raw/ncbi_fungi_all.jsonl + taxdump)
python3 scripts/fetch_ncbi_fungi_metadata.py

# 2. Sync manifest counts and compile sharded static site
python3 scripts/update_manifest.py && python3 scripts/build_site.py

# 3. Validate against OpenLifeAtlas Draft 2020-12 manifest schema
uv run /Users/kamouns/Desktop/Antigravissimo/OpenLifeAtlas/scripts/validate.py manifest.json site/manifest.json

# 4. Preview locally
python3 -m http.server 8766 -d site
```

## Licenses

- **Data & curated records**: `CC-BY-4.0`
- **Code & build scripts**: `MIT`
- **Historical plates**: Public domain (Wikimedia Commons — see `site/assets/images/CREDITS.json`)
