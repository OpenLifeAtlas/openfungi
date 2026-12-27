/* OpenFungi — Specimen monograph frontend (vanilla ES2020, zero build step, sharded lazy-loading) */
(() => {
  "use strict";

  const state = {
    data: null,
    credits: [],
    colIdx: {},
    refByAcc: new Map(),
    loadedShards: new Map(), // shard_id -> decoded row objects[]
    loadingShards: new Set(),
    speciesRows: [],
    view: "overview",
    genomeSub: "ref", // "ref" | "species" | "all"
    query: "",
    taxidFilter: "",
    checksumFilter: "",
    phylumFilter: "all",
    orderFilter: "",
    classFilter: "",
    statusFilter: "all",
    levelFilter: "all",
    sortBy: "default",
    refFlagOnly: false,
    typeFlagOnly: false,
    annFlagOnly: false,
    hideMag: false,
    page: 1,
    pageSize: 50,
    expandedNodes: new Set(),
    lastFocused: null,
    lastFilteredCatalog: [],
  };

  const BACKBONE_EXPAND = new Set([
    "eukaryota",
    "opimoda",
    "podiata",
    "amorphea",
    "obazoa",
    "opisthokonta",
    "holomycota",
    "fungi",
  ]);

  const TIER_META = {
    A_high_quality: { short: "Tier A", label: "Tier A · High quality", cls: "badge-tier-a" },
    B_usable_draft: { short: "Tier B", label: "Tier B · Usable draft", cls: "badge-tier-b" },
    C_high_dup: { short: "Tier C · dup", label: "Tier C · High dup (D≥20%)", cls: "badge-tier-c" },
    D_incomplete: { short: "Tier D · inc", label: "Tier D · Incomplete (C<90%)", cls: "badge-tier-d" },
    pending: { short: "Pending QC", label: "Queued for Wave 1 QC", cls: "badge-placeholder" },
  };

  function esc(value) {
    return String(value ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function norm(value) {
    return String(value ?? "").toLowerCase();
  }

  function fmtSizeMb(bp) {
    if (bp == null || bp === 0) return "—";
    if (bp >= 1e9) return `${(bp / 1e9).toFixed(2)} Gb`;
    return `${(bp / 1e6).toFixed(1)} Mb`;
  }

  function fmtN50(bp) {
    if (bp == null || bp === 0) return "—";
    if (bp >= 1e6) return `${(bp / 1e6).toFixed(2)} Mb`;
    if (bp >= 1e3) return `${(bp / 1e3).toFixed(1)} kb`;
    return `${bp} bp`;
  }

  function tierBadge(tier) {
    const meta = TIER_META[tier] || TIER_META.pending;
    return `<span class="badge ${meta.cls}">${esc(meta.short)}</span>`;
  }

  function statusBadge(status) {
    if (status === "human_verified") return `<span class="badge badge-verified">Human-verified</span>`;
    if (status === "ai_extracted") return `<span class="badge badge-ai">AI-extracted</span>`;
    return `<span class="badge badge-placeholder">${esc(status || "Unreviewed")}</span>`;
  }

  function safeExternalUrl(url) {
    if (!url || typeof url !== "string") return "";
    if (url.startsWith("https://") || url.startsWith("http://")) return url;
    return "";
  }

  function ncbiAssemblyUrl(acc) {
    if (!acc || (!acc.startsWith("GCA_") && !acc.startsWith("GCF_"))) return "";
    return `https://www.ncbi.nlm.nih.gov/datasets/genome/${encodeURIComponent(acc)}/`;
  }

  function doiUrl(doi) {
    if (!doi) return "";
    return `https://doi.org/${encodeURIComponent(doi)}`;
  }

  function decodeRow(arr) {
    const ci = state.colIdx;
    return {
      acc: arr[ci.acc],
      paired: arr[ci.paired] || "",
      level: arr[ci.level] || "",
      is_ref: Boolean(arr[ci.is_ref]),
      from_type: Boolean(arr[ci.from_type]),
      has_ann: Boolean(arr[ci.has_ann]),
      genes: arr[ci.genes],
      bioproject: arr[ci.bioproject] || "",
      taxid: arr[ci.taxid],
      sp_taxid: arr[ci.sp_taxid],
      species: arr[ci.species] || "",
      strain: arr[ci.strain] || "",
      phylum: arr[ci.phylum] || "Unassigned / Incertae sedis",
      class_name: arr[ci.class] || "",
      order: arr[ci.order] || "",
      family: arr[ci.family] || "",
      genus: arr[ci.genus] || "",
      size_bp: arr[ci.size_bp],
      n50: arr[ci.n50],
      gc_pct: arr[ci.gc_pct],
      date: arr[ci.date] || "",
      is_mag: Boolean(arr[ci.is_mag]),
      tier: arr[ci.tier] || "",
      c1: arr[ci.c1],
      s1: arr[ci.s1],
      d1: arr[ci.d1],
      m1: arr[ci.m1],
      c2: arr[ci.c2],
      is_core: Boolean(arr[ci.is_core]),
      sp_asm_cnt: arr[ci.sp_asm_cnt] || 1,
    };
  }

  function readUrlParams() {
    const params = new URLSearchParams(window.location.search);
    const q = (params.get("q") || "").trim();
    const taxid = (params.get("taxid") || "").trim();
    const checksum = (params.get("checksum") || "").trim();
    const tab = (params.get("tab") || "").trim();
    const phylum = (params.get("phylum") || "").trim();
    const order = (params.get("order") || "").trim();
    const cls = (params.get("class") || "").trim();
    const level = (params.get("level") || "").trim();
    const sort = (params.get("sort") || "").trim();

    if (q) state.query = q;
    if (taxid) state.taxidFilter = taxid;
    if (checksum) state.checksumFilter = checksum;
    if (phylum) state.phylumFilter = phylum;
    if (order) state.orderFilter = order;
    if (cls) state.classFilter = cls;
    if (level) state.levelFilter = level;
    if (sort) state.sortBy = sort;
    if (params.get("ref") === "1") state.refFlagOnly = true;
    if (params.get("type") === "1") state.typeFlagOnly = true;
    if (params.get("annotated") === "1") state.annFlagOnly = true;
    if (params.get("nomag") === "1") state.hideMag = true;

    if (tab === "overview") state.view = "overview";
    else if (tab === "ref") { state.view = "genomes"; state.genomeSub = "ref"; }
    else if (tab === "species") { state.view = "genomes"; state.genomeSub = "species"; }
    else if (tab === "all" || tab === "genomes") { state.view = "genomes"; state.genomeSub = "all"; }
    else if (tab === "lit" || tab === "tree") state.view = tab;
    else if (q || taxid || checksum || phylum || order || cls || level) {
      state.view = "genomes";
      state.genomeSub = "species";
    }
  }

  function syncUrlParams() {
    const params = new URLSearchParams();
    if (state.query) params.set("q", state.query);
    if (state.taxidFilter) params.set("taxid", state.taxidFilter);
    if (state.checksumFilter) params.set("checksum", state.checksumFilter);
    if (state.phylumFilter !== "all") params.set("phylum", state.phylumFilter);
    if (state.orderFilter) params.set("order", state.orderFilter);
    if (state.classFilter) params.set("class", state.classFilter);
    if (state.levelFilter !== "all") params.set("level", state.levelFilter);
    if (state.sortBy !== "default") params.set("sort", state.sortBy);
    if (state.refFlagOnly) params.set("ref", "1");
    if (state.typeFlagOnly) params.set("type", "1");
    if (state.annFlagOnly) params.set("annotated", "1");
    if (state.hideMag) params.set("nomag", "1");
    if (state.view === "genomes") params.set("tab", state.genomeSub);
    else if (state.view !== "overview") params.set("tab", state.view);

    const qs = params.toString();
    const next = `${window.location.pathname}${qs ? `?${qs}` : ""}${window.location.hash}`;
    try {
      window.history.replaceState(null, "", next);
    } catch (_) {
      // Ignore SecurityError when opened directly via file:// in Safari/WebKit.
    }
  }

  function resetGenomeFilters() {
    state.query = "";
    state.taxidFilter = "";
    state.checksumFilter = "";
    state.phylumFilter = "all";
    state.orderFilter = "";
    state.classFilter = "";
    state.statusFilter = "all";
    state.levelFilter = "all";
    state.sortBy = "default";
    state.refFlagOnly = false;
    state.typeFlagOnly = false;
    state.annFlagOnly = false;
    state.hideMag = false;
    state.page = 1;
  }

  function matchesQuery(haystack, q) {
    if (!q) return true;
    const tokens = norm(q).split(/\s+/).filter(Boolean);
    const text = norm(haystack);
    return tokens.every((tok) => text.includes(tok));
  }

  function shardMetaById(id) {
    return (state.data.shard_manifest || []).find((s) => s.id === id) || null;
  }

  async function loadShard(shardId) {
    if (state.loadedShards.has(shardId)) return state.loadedShards.get(shardId);
    const meta = shardMetaById(shardId);
    if (!meta) return [];
    if (window.location.protocol === "file:") {
      updateShardStatus("Shards require HTTP fetch (run: python3 -m http.server 8766 -d site). Species / Reference works offline.");
      return [];
    }
    state.loadingShards.add(shardId);
    updateShardStatus(`Loading shard: ${meta.label} (${meta.assemblies.toLocaleString()} assemblies)...`);
    try {
      const resp = await fetch(`./${meta.file}`);
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      const doc = await resp.json();
      const rows = (doc.rows || []).map(decodeRow);
      state.loadedShards.set(shardId, rows);
      return rows;
    } catch (err) {
      updateShardStatus(`Could not load ${meta.file}: ${err.message}. Serve via http.server to browse shards.`);
      return [];
    } finally {
      state.loadingShards.delete(shardId);
    }
  }

  async function ensurePhylumShardsLoaded(phylum) {
    if (phylum === "all") return;
    const pMeta = (state.data.phyla_summary || []).find((p) => p.name === phylum);
    if (!pMeta) return;
    const missing = (pMeta.shards || []).filter((id) => !state.loadedShards.has(id));
    if (!missing.length) return;
    for (const sid of missing) {
      await loadShard(sid);
    }
    renderAll();
  }

  async function loadAllShards() {
    const manifest = state.data.shard_manifest || [];
    const missing = manifest.filter((s) => !state.loadedShards.has(s.id));
    if (!missing.length) {
      updateShardStatus(`All ${manifest.length} shards loaded (${getLoadedAllRows().length.toLocaleString()} assemblies in memory).`);
      return;
    }
    if (window.location.protocol === "file:") {
      updateShardStatus("Cannot lazy-load shards over file:// — serve locally with python3 -m http.server 8766 -d site.");
      return;
    }
    const btn = document.getElementById("load-all-shards-btn");
    btn.disabled = true;
    let done = manifest.length - missing.length;
    // Fetch in gentle batches of 4
    for (let i = 0; i < missing.length; i += 4) {
      const batch = missing.slice(i, i + 4);
      await Promise.all(batch.map((s) => loadShard(s.id)));
      done += batch.length;
      updateShardStatus(`Loading shards: ${done} / ${manifest.length} (${getLoadedAllRows().length.toLocaleString()} assemblies loaded)...`);
    }
    btn.disabled = false;
    renderAll();
  }

  function getLoadedAllRows() {
    const out = [];
    for (const rows of state.loadedShards.values()) {
      for (let i = 0; i < rows.length; i += 1) out.push(rows[i]);
    }
    return out;
  }

  function updateShardStatus(overrideMsg = "") {
    const el = document.getElementById("shard-status");
    if (!el || !state.data) return;
    if (overrideMsg) {
      el.textContent = overrideMsg;
      return;
    }
    const totalShards = (state.data.shard_manifest || []).length;
    const loadedCount = state.loadedShards.size;
    const loadedRows = getLoadedAllRows().length;
    const totalAsm = state.data.counts?.assemblies || 0;
    if (loadedCount === 0) {
      el.textContent = `0 of ${totalShards} shards loaded. Choose a phylum chip or shard below (total ${totalAsm.toLocaleString()} NCBI assemblies).`;
    } else if (loadedCount < totalShards) {
      el.textContent = `${loadedCount} of ${totalShards} shards loaded (${loadedRows.toLocaleString()} of ${totalAsm.toLocaleString()} assemblies in memory).`;
    } else {
      el.textContent = `All ${totalShards} shards loaded (${loadedRows.toLocaleString()} NCBI assemblies in memory).`;
    }
  }

  function filterRefRows() {
    return (state.data.ref_genomes || []).filter((ref) => {
      if (state.phylumFilter !== "all" && ref.phylum !== state.phylumFilter) return false;
      if (state.statusFilter !== "all" && ref.curation_status !== state.statusFilter) return false;
      if (state.orderFilter && ref.order !== state.orderFilter) return false;
      if (state.classFilter && ref.class_name !== state.classFilter) return false;
      if (state.taxidFilter) {
        const tids = [ref.ncbi_taxid, ref.ncbi_taxid_strain].filter((v) => v != null).map(String);
        if (!tids.includes(state.taxidFilter)) return false;
      }
      if (state.checksumFilter && !norm(ref.sha256_protein_example).includes(norm(state.checksumFilter))) return false;
      const bridges = ref.tier2_bridges
        ? Object.values(ref.tier2_bridges).map((b) => `${b.portal} ${b.label} ${(b.highlights || []).join(" ")}`).join(" ")
        : "";
      const hay = [
        ref.species, ref.species_alias, ref.common_name, ref.strain_isolate, ref.phylum, ref.class_name,
        ref.order, ref.family, ref.wikidata_qid, ref.ncbi_taxid, ref.insdc_accession, ref.paired_accession,
        ref.bioproject, ref.assembly_level, ref.lifestyle, (ref.primary_hosts || []).join(" "),
        ref.reference_paper_doi, ref.selection_rationale, bridges,
      ].join(" ");
      return matchesQuery(hay, state.query);
    });
  }

  function filterCatalogRows(sourceRows) {
    const out = sourceRows.filter((r) => {
      if (state.phylumFilter !== "all" && r.phylum !== state.phylumFilter) return false;
      if (state.classFilter && r.class_name !== state.classFilter) return false;
      if (state.orderFilter && r.order !== state.orderFilter) return false;
      if (state.levelFilter !== "all" && (r.level || "Unreported") !== state.levelFilter) return false;
      if (state.refFlagOnly && !r.is_ref) return false;
      if (state.typeFlagOnly && !r.from_type) return false;
      if (state.annFlagOnly && !r.has_ann) return false;
      if (state.hideMag && r.is_mag) return false;
      if (state.taxidFilter) {
        if (String(r.taxid ?? "") !== state.taxidFilter && String(r.sp_taxid ?? "") !== state.taxidFilter) return false;
      }
      if (state.checksumFilter) return false; // SHA-256 populated post-FASTA ingestion
      if (state.query) {
        const hay = `${r.species} ${r.genus} ${r.phylum} ${r.class_name} ${r.order} ${r.family} ${r.strain} ${r.acc} ${r.paired} ${r.bioproject} ${r.taxid ?? ""} ${r.sp_taxid ?? ""} ${r.level} ${r.is_core ? "RefFungiGenomes" : ""}`;
        if (!matchesQuery(hay, state.query)) return false;
      }
      return true;
    });

    if (state.sortBy === "n50_desc") return [...out].sort((a, b) => (b.n50 ?? -1) - (a.n50 ?? -1));
    if (state.sortBy === "size_desc") return [...out].sort((a, b) => (b.size_bp ?? -1) - (a.size_bp ?? -1));
    if (state.sortBy === "size_asc") return [...out].sort((a, b) => (a.size_bp ?? 1e15) - (b.size_bp ?? 1e15));
    if (state.sortBy === "date_desc") return [...out].sort((a, b) => String(b.date).localeCompare(String(a.date)));
    return out;
  }

  function renderOverview() {
    const c = state.data.counts;
    const pctAnn = c.assemblies ? ((100 * c.annotated_assemblies) / c.assemblies).toFixed(1) : "0.0";

    document.getElementById("ov-assemblies").textContent = (c.assemblies ?? 0).toLocaleString();
    document.getElementById("ov-species").textContent = (c.species ?? 0).toLocaleString();
    document.getElementById("ov-complete").textContent = (c.complete_genomes ?? 0).toLocaleString();
    document.getElementById("ov-type-sp").textContent = (c.type_material_species ?? 0).toLocaleString();

    document.getElementById("hl-total").textContent = (c.assemblies ?? 0).toLocaleString();
    const bc = state.data.baseline_comparison || {};
    document.getElementById("hl-total-desc").textContent =
      `${(bc.raw_gca_count ?? c.assemblies).toLocaleString()} GenBank GCA_ + ${(bc.raw_gcf_count ?? 0).toLocaleString()} RefSeq GCF_ records (${(bc.paired_gcf_merged ?? 0).toLocaleString()} paired merged, ${(bc.refseq_only_kept ?? 0).toLocaleString()} RefSeq-only kept); ${(c.ncbi_reference_genomes ?? 0).toLocaleString()} NCBI reference genomes.`;

    document.getElementById("hl-complete").textContent = (c.complete_genomes ?? 0).toLocaleString();
    document.getElementById("hl-complete-desc").textContent =
      `Wave 1 QC target pairs ${c.complete_genomes?.toLocaleString() ?? 0} Complete Genomes with ${c.reference_genomes ?? 0} RefFungiGenomes (${c.qc_wave1_target?.toLocaleString() ?? 0} unique assemblies) using compleasm 0.2.10.`;

    document.getElementById("hl-ann").textContent = `${pctAnn}%`;
    document.getElementById("hl-ann-desc").textContent =
      `${(c.annotated_assemblies ?? 0).toLocaleString()} of ${(c.assemblies ?? 0).toLocaleString()} assemblies carry NCBI annotation metadata, and ${(c.type_material_species ?? 0).toLocaleString()} species include type-material assemblies.`;

    document.getElementById("hl-ref").textContent = `${c.reference_genomes ?? 0}`;
    document.getElementById("hl-ref-desc").textContent =
      `Gold-standard representative species across ${c.clade_phyla ?? 0} fungal phyla, with selective OpenEffectors / OpenPlantNLR bridges only for plant pathogens.`;

    document.getElementById("hero-open-species").textContent = `Explore ${(c.species ?? 0).toLocaleString()} species`;
    document.getElementById("hero-open-ref").textContent = `RefFungiGenomes (${c.reference_genomes ?? 0})`;
    document.getElementById("cg-fungi-stats").textContent = `Q764 · ${(c.assemblies ?? 0).toLocaleString()} asm · ${(c.species ?? 0).toLocaleString()} sp`;

    document.getElementById("ink-count-ref").textContent = c.reference_genomes ?? 0;
    document.getElementById("ink-count-all").textContent = (c.assemblies ?? 0).toLocaleString();
    document.getElementById("ink-count-lit").textContent = c.literature_papers ?? 0;

    // Phylum cards
    const grid = document.getElementById("phyla-grid");
    grid.innerHTML = (state.data.phyla_summary || [])
      .map((p) => {
        const qid = p.wikidata_qid ? ` · ${p.wikidata_qid}` : "";
        const metaText = `${p.species.toLocaleString()} sp · ${p.complete} complete · ${p.annotated.toLocaleString()} ann`;
        return `<article class="phylum-card">
          <div>
            <div class="phylum-card-head">
              <h3>${esc(p.name)}</h3>
              <span class="phylum-card-count">${p.assemblies.toLocaleString()} asm</span>
            </div>
            <p>${esc(p.summary)}</p>
          </div>
          <div class="phylum-card-meta">
            <span>${esc(metaText)}${esc(qid)}</span>
            <button type="button" class="highlight-action" style="margin:0;" data-open-phylum="${esc(p.name)}">View ${p.assemblies.toLocaleString()}</button>
          </div>
        </article>`;
      })
      .join("");

    grid.querySelectorAll("[data-open-phylum]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const phy = btn.getAttribute("data-open-phylum");
        resetGenomeFilters();
        state.phylumFilter = phy;
        state.view = "genomes";
        state.genomeSub = "all";
        renderAll();
        window.scrollTo({ top: 0, behavior: "instant" });
        await ensurePhylumShardsLoaded(phy);
      });
    });

    const cl = document.getElementById("credits-list");
    if (state.credits.length) {
      cl.innerHTML = state.credits
        .map((cr) => {
          const cleanTitle = cr.commons_title.replace(/^File:/, "").replace(/\.[^.]+$/, "");
          const artist = cr.artist ? ` — ${cr.artist}` : "";
          return `<li><a href="${esc(safeExternalUrl(cr.commons_url))}" target="_blank" rel="noopener noreferrer">${esc(cleanTitle)}</a> (${esc(cr.license)})${esc(artist)}</li>`;
        })
        .join("");
    }
  }

  function renderHeaderFooter() {
    const ms = state.data.manifest_summary;
    const c = state.data.counts;
    document.getElementById("nav-count-genomes").textContent = (c.assemblies ?? 0).toLocaleString();
    document.getElementById("nav-count-lit").textContent = c.literature_papers ?? 0;
    document.getElementById("nav-count-tree").textContent = c.clade_phyla ?? 0;

    document.getElementById("footer-schema").textContent = `v${state.data.schema_version}`;
    document.getElementById("footer-version").textContent = ms.version || "—";
    document.getElementById("footer-updated").textContent = ms.updated_at || "—";
    document.getElementById("footer-licenses").textContent = `Data ${ms.license_data} / Code ${ms.license_code}`;
  }

  function populateFacetDropdowns() {
    document.getElementById("level-filter").innerHTML =
      `<option value="all">All levels</option>` +
      Object.entries(state.data.level_counts || {})
        .map(([lvl, cnt]) => `<option value="${esc(lvl)}">${esc(lvl)} (${cnt.toLocaleString()})</option>`)
        .join("");

    document.getElementById("shard-select").innerHTML =
      (state.data.shard_manifest || [])
        .map((s) => `<option value="${esc(s.id)}">${esc(s.label)} (${s.assemblies.toLocaleString()} · ${(s.bytes / 1024).toFixed(0)} KiB)</option>`)
        .join("");
  }

  function renderPhylumChips() {
    const topPhyla = (state.data.phyla_summary || []).slice(0, 10).map((p) => p.name);
    const list = ["all", ...topPhyla];
    if (state.phylumFilter !== "all" && !list.includes(state.phylumFilter)) list.push(state.phylumFilter);
    document.getElementById("phylum-filters").innerHTML = list
      .map((phy) => {
        const label = phy === "all" ? "All phyla" : phy;
        const active = state.phylumFilter === phy ? " active" : "";
        return `<button type="button" class="order-chip${active}" data-phylum="${esc(phy)}" aria-pressed="${state.phylumFilter === phy}">${esc(label)}</button>`;
      })
      .join("");
  }

  function renderRefTable(rows) {
    const tbody = document.getElementById("ref-tbody");
    const empty = document.getElementById("ref-empty");
    const scoredCount = rows.filter((r) => r.qc_stage1).length;
    document.getElementById("ref-summary").textContent =
      `Showing ${rows.length} of ${(state.data.ref_genomes || []).length} gold-standard references across ${new Set(rows.map((r) => r.phylum)).size} phyla (${scoredCount}/${rows.length} compleasm pilot-scored).`;

    if (!rows.length) {
      tbody.innerHTML = "";
      empty.hidden = false;
      return;
    }
    empty.hidden = true;

    tbody.innerHTML = rows
      .map((ref, idx) => {
        const acc = ref.insdc_accession;
        const q1 = ref.qc_stage1;
        const q2 = ref.qc_stage2;
        const bridges = [];
        if (ref.tier2_bridges?.openeffectors) {
          bridges.push(`<a class="bridge-chip" href="${esc(safeExternalUrl(ref.tier2_bridges.openeffectors.url))}" target="_blank" rel="noopener noreferrer">OpenEffectors</a>`);
        }
        if (ref.tier2_bridges?.openplantnlr) {
          bridges.push(`<a class="bridge-chip" href="${esc(safeExternalUrl(ref.tier2_bridges.openplantnlr.url))}" target="_blank" rel="noopener noreferrer">OpenPlantNLR</a>`);
        }
        const idLines = [
          ref.wikidata_qid
            ? `<a href="https://www.wikidata.org/wiki/${esc(ref.wikidata_qid)}" target="_blank" rel="noopener noreferrer">${esc(ref.wikidata_qid)}</a>`
            : `<span class="opt-note">QID pending</span>`,
          ref.ncbi_taxid != null ? `<span>taxid:${esc(ref.ncbi_taxid)}</span>` : `<span class="opt-note">taxid omitted</span>`,
        ];
        const sizeCell = `<span class="mono">${fmtSizeMb(ref.size_bp)}</span><span class="cell-sub mono">N50 ${fmtN50(ref.n50)}${ref.gc_pct != null ? ` · ${ref.gc_pct.toFixed(1)}% GC` : ""}</span>`;
        const buscoCell = q1
          ? `<div class="badge-stack" style="margin-bottom:3px;">${tierBadge(ref.triage_tier)}</div>` +
            `<span class="busco-line">${esc(q1.lineage || "s1")}: C${q1.C?.toFixed(1) ?? "—"}% D${q1.D?.toFixed(1) ?? "—"}%</span>` +
            (q2 ? `<span class="busco-s2">${esc(q2.lineage || "s2")}: C${q2.C?.toFixed(1) ?? "—"}%</span>` : "")
          : tierBadge("pending");

        const aliasNote = ref.species_alias ? ` · syn. ${ref.species_alias}` : "";
        return `<tr data-ref-idx="${idx}">
          <td><button type="button" class="species-btn">${esc(ref.species)}</button><span class="cell-sub">${esc(ref.strain_isolate || "—")}${esc(aliasNote)}</span></td>
          <td><span class="badge badge-order">${esc(ref.phylum)}</span><span class="cell-sub">${esc(ref.order || ref.class_name || "")}</span></td>
          <td><a class="mono" href="${esc(ncbiAssemblyUrl(acc))}" target="_blank" rel="noopener noreferrer">${esc(acc)}</a><span class="cell-sub">${esc(ref.assembly_level || "")}</span></td>
          <td class="num">${sizeCell}</td>
          <td>${buscoCell}</td>
          <td><div class="id-stack">${idLines.join("")}</div></td>
          <td><div class="badge-stack">${statusBadge(ref.curation_status)}</div></td>
          <td><div class="bridge-links">${bridges.join("") || `<span class="cell-sub">—</span>`}</div></td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-ref-idx]").forEach((tr) => {
      tr.addEventListener("click", (evt) => {
        if (evt.target.closest("a")) return;
        const ref = rows[Number(tr.getAttribute("data-ref-idx"))];
        openRefDrawer(ref, evt.target);
      });
    });
  }

  function renderCatalogTable(rows) {
    state.lastFilteredCatalog = rows;
    const isAll = state.genomeSub === "all";
    document.getElementById("catalog-heading").textContent = isAll ? "All NCBI Assemblies (sharded)" : "Species representatives (1 best per species)";

    const spCount = new Set(rows.map((r) => r.species)).size;
    const annCount = rows.filter((r) => r.has_ann).length;
    const refCount = rows.filter((r) => r.is_ref).length;
    const denom = isAll ? getLoadedAllRows().length : state.speciesRows.length;
    document.getElementById("catalog-summary").textContent = isAll && denom === 0
      ? "No shards loaded yet. Pick a phylum chip or click Load shard / Load all shards above."
      : `Showing ${rows.length.toLocaleString()} of ${denom.toLocaleString()} loaded rows (${spCount.toLocaleString()} species, ${refCount.toLocaleString()} NCBI ref, ${annCount.toLocaleString()} annotated).`;

    const tbody = document.getElementById("catalog-tbody");
    const empty = document.getElementById("catalog-empty");
    const pagBar = document.getElementById("catalog-pagination");

    if (!rows.length) {
      tbody.innerHTML = "";
      empty.hidden = false;
      empty.textContent = isAll && denom === 0
        ? "Select a phylum chip above or load a shard to browse individual NCBI assemblies."
        : "No assemblies match the current search and filters.";
      pagBar.hidden = true;
      return;
    }
    empty.hidden = true;

    const totalPages = Math.max(1, Math.ceil(rows.length / state.pageSize));
    if (state.page > totalPages) state.page = totalPages;
    const start = (state.page - 1) * state.pageSize;
    const slice = rows.slice(start, start + state.pageSize);

    tbody.innerHTML = slice
      .map((r, i) => {
        const idx = start + i;
        const flags = [];
        if (r.is_core) flags.push(`<span class="badge badge-verified">Core</span>`);
        if (r.is_ref) flags.push(`<span class="badge badge-insdc">Ref</span>`);
        if (r.from_type) flags.push(`<span class="badge badge-type">Type</span>`);
        if (r.is_mag) flags.push(`<span class="badge badge-placeholder">MAG</span>`);
        const spCntNote = !isAll && r.sp_asm_cnt > 1 ? ` · ${r.sp_asm_cnt.toLocaleString()} asm` : "";
        const qcHtml = r.tier
          ? `${tierBadge(r.tier)}<span class="busco-line">C:${r.c1?.toFixed(1) ?? "—"}% D:${r.d1?.toFixed(1) ?? "—"}%</span>`
          : r.has_ann
          ? `<span class="badge badge-tier-a">Annotated</span>${r.genes ? `<span class="cell-sub mono">${Number(r.genes).toLocaleString()} genes</span>` : ""}`
          : `<span class="cell-sub">Unannotated</span>`;
        return `<tr data-cat-idx="${idx}">
          <td><button type="button" class="species-btn">${esc(r.species)}</button><span class="cell-sub">${esc(r.strain || "—")}${esc(spCntNote)}</span></td>
          <td><span class="badge badge-order">${esc(r.phylum)}</span><span class="cell-sub">${esc(r.order || r.class_name || "—")}</span></td>
          <td><a class="mono" href="${esc(ncbiAssemblyUrl(r.acc))}" target="_blank" rel="noopener noreferrer">${esc(r.acc)}</a>${r.bioproject ? `<span class="cell-sub mono">${esc(r.bioproject)}</span>` : ""}</td>
          <td class="num"><span class="mono">${fmtSizeMb(r.size_bp)}</span><span class="cell-sub mono">N50 ${fmtN50(r.n50)}${r.gc_pct != null ? ` · ${r.gc_pct.toFixed(1)}%` : ""}</span></td>
          <td><div class="badge-stack">${flags.join("")}</div><span class="cell-sub">${esc(r.level || "Unreported")}</span></td>
          <td>${qcHtml}</td>
          <td class="mono" style="font-size:0.78rem;white-space:nowrap;">${esc(r.date || "—")}</td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-cat-idx]").forEach((tr) => {
      tr.addEventListener("click", (evt) => {
        if (evt.target.closest("a")) return;
        const row = rows[Number(tr.getAttribute("data-cat-idx"))];
        openCatalogDrawer(row, evt.target);
      });
    });

    pagBar.hidden = rows.length <= state.pageSize;
    document.getElementById("pagination-info").textContent = `Rows ${(start + 1).toLocaleString()}–${Math.min(start + state.pageSize, rows.length).toLocaleString()} of ${rows.length.toLocaleString()} (page ${state.page} of ${totalPages})`;
    document.getElementById("page-prev").disabled = state.page <= 1;
    document.getElementById("page-next").disabled = state.page >= totalPages;
  }

  function renderLiterature(items) {
    const list = document.getElementById("lit-list");
    const empty = document.getElementById("lit-empty");
    const errataTotal = items.reduce((sum, item) => sum + (item.updates_and_errata?.length || 0), 0);
    document.getElementById("lit-summary").textContent =
      `Showing ${items.length} peer-reviewed landmark genome and pangenome papers (${errataTotal} tracked update/errata note${errataTotal === 1 ? "" : "s"}). No preprint radar in v0.1.`;
    if (!items.length) {
      list.innerHTML = "";
      empty.hidden = false;
      return;
    }
    empty.hidden = true;
    list.innerHTML = items
      .map((item, idx) => {
        const updates = item.updates_and_errata || [];
        const errataBadge = updates.length ? `<span class="badge badge-errata">${updates.length} update${updates.length === 1 ? "" : "s"} / errata</span>` : "";
        const errataHtml = updates.length
          ? `<div class="errata-box">${updates.map((u) => `<div><strong>${esc(u.date)} (${esc(u.kind.replace(/_/g, " "))}):</strong> ${esc(u.note)}</div>`).join("")}</div>`
          : "";
        const doiLink = `<a class="mono" href="${esc(doiUrl(item.doi))}" target="_blank" rel="noopener noreferrer">${esc(item.doi)}</a>`;
        const accChips = (item.assembly_accessions || [])
          .map((acc) => `<a class="mono" href="${esc(ncbiAssemblyUrl(acc))}" target="_blank" rel="noopener noreferrer">${esc(acc)}</a>`)
          .join(", ");
        return `<article class="entry-row">
          <div class="entry-top"><div class="entry-badges"><span class="badge badge-order">${esc(item.phylum)}</span>${item.record_type ? `<span class="badge badge-insdc">${esc(item.record_type.replace(/_/g, " "))}</span>` : ""}${statusBadge(item.curation_status)}${errataBadge}</div><span class="entry-date">${esc(item.year)}</span></div>
          <button type="button" class="entry-title-btn" data-open-lit="${idx}">${esc(item.title)}</button>
          <p class="entry-meta">${esc(item.authors)} — <em>${esc(item.journal)}</em> ${esc(item.volume_pages || "")}</p>
          <p class="entry-summary">${esc(item.summary)}</p>
          ${errataHtml}
          <div class="entry-footer"><span class="species-tag">${esc((item.species || []).join(", "))}</span><span>DOI: ${doiLink}</span><span>Assembly: ${accChips || "—"}</span></div>
        </article>`;
      })
      .join("");
    list.querySelectorAll("[data-open-lit]").forEach((btn) => {
      btn.addEventListener("click", () => openLiteratureDrawer(items[Number(btn.getAttribute("data-open-lit"))], btn));
    });
  }

  function renderTreeNode(node) {
    const hasChildren = Array.isArray(node.children) && node.children.length > 0;
    const isExpanded = state.expandedNodes.has(node.id);
    const rank = node.rank;
    const toggleHtml = hasChildren
      ? `<button type="button" class="tree-toggle" data-toggle-node="${esc(node.id)}" aria-expanded="${isExpanded}" aria-label="${isExpanded ? "Collapse" : "Expand"} ${esc(node.clade_name)}">${isExpanded ? "−" : "+"}</button>`
      : `<span class="tree-spacer" aria-hidden="true"></span>`;
    let nameHtml = `<span class="tree-name">${esc(node.clade_name)}</span>`;
    if (rank === "phylum") {
      nameHtml = `<button type="button" class="tree-name-btn tree-name" data-tree-phylum="${esc(node.clade_name)}">${esc(node.clade_name)}</button>`;
    } else if (rank === "class") {
      nameHtml = `<button type="button" class="tree-name-btn tree-name" data-tree-phylum="${esc(node.phylum || "")}" data-tree-class="${esc(node.clade_name)}">${esc(node.clade_name)}</button>`;
    } else if (rank === "order") {
      nameHtml = `<button type="button" class="tree-name-btn tree-name" data-tree-phylum="${esc(node.phylum || "")}" data-tree-order="${esc(node.clade_name)}">${esc(node.clade_name)}</button>`;
    }
    const idParts = [];
    if (node.wikidata_qid) idParts.push(`<a href="https://www.wikidata.org/wiki/${esc(node.wikidata_qid)}" target="_blank" rel="noopener noreferrer">${esc(node.wikidata_qid)}</a>`);
    if (node.ncbi_taxid != null) idParts.push(`<span>taxid:${esc(node.ncbi_taxid)}</span>`);
    const st = node.stats || {};
    const statParts = [];
    if (st.assemblies != null) statParts.push(`${st.assemblies.toLocaleString()} asm`);
    if (st.species != null) statParts.push(`${st.species.toLocaleString()} sp`);
    if (st.complete) statParts.push(`${st.complete.toLocaleString()} complete`);
    if (st.annotated) statParts.push(`${st.annotated.toLocaleString()} ann`);
    const supportBadge = node.support_status && node.support_status !== "consensus" ? `<span class="badge badge-placeholder">${esc(node.support_status.replace(/_/g, " "))}</span>` : "";
    const noteHtml = (rank === "phylum" || node.id === "fungi") && node.summary ? `<p class="tree-note">${esc(node.summary)}</p>` : "";
    const childrenHtml = hasChildren && isExpanded ? `<ul class="tree-list" role="group">${node.children.map(renderTreeNode).join("")}</ul>` : "";
    return `<li role="treeitem" aria-expanded="${hasChildren ? String(isExpanded) : undefined}">
      <div class="tree-node-row">${toggleHtml}${nameHtml}<span class="tree-rank">${esc(rank.replace(/_/g, " "))}</span>${supportBadge}<span class="tree-ids">${idParts.join(" · ")}</span><span class="tree-stats">${esc(statParts.join(" · "))}</span></div>
      ${noteHtml}${childrenHtml}
    </li>`;
  }

  function renderTree() {
    const container = document.getElementById("clade-tree");
    container.innerHTML = `<ul class="tree-list">${renderTreeNode(state.data.clades.root)}</ul>`;
    document.getElementById("tree-basis").innerHTML =
      `<strong>Consensus basis:</strong><ul>${(state.data.clades.consensus_basis || []).map((l) => `<li>${esc(l)}</li>`).join("")}</ul>`;

    container.querySelectorAll("[data-toggle-node]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const id = btn.getAttribute("data-toggle-node");
        if (state.expandedNodes.has(id)) state.expandedNodes.delete(id);
        else state.expandedNodes.add(id);
        renderTree();
      });
    });
    container.querySelectorAll("[data-tree-phylum]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        resetGenomeFilters();
        state.phylumFilter = btn.getAttribute("data-tree-phylum") || "all";
        state.classFilter = btn.getAttribute("data-tree-class") || "";
        state.orderFilter = btn.getAttribute("data-tree-order") || "";
        state.view = "genomes";
        state.genomeSub = "species";
        renderAll();
        window.scrollTo({ top: 0, behavior: "instant" });
      });
    });
  }

  function collectAllNodeIds(node, acc = []) {
    if (node.children?.length) {
      acc.push(node.id);
      node.children.forEach((child) => collectAllNodeIds(child, acc));
    }
    return acc;
  }

  function openDrawer(kicker, title, bodyHtml, triggerEl) {
    state.lastFocused = triggerEl || document.activeElement;
    document.getElementById("drawer-kicker").textContent = kicker;
    document.getElementById("drawer-title").textContent = title;
    document.getElementById("drawer-body").innerHTML = bodyHtml;
    document.getElementById("drawer-backdrop").hidden = false;
    document.getElementById("detail-drawer").hidden = false;
    document.getElementById("drawer-close").focus();
  }

  function closeDrawer() {
    document.getElementById("drawer-backdrop").hidden = true;
    document.getElementById("detail-drawer").hidden = true;
    if (state.lastFocused && typeof state.lastFocused.focus === "function") state.lastFocused.focus();
  }

  function openRefDrawer(ref, triggerEl) {
    const q1 = ref.qc_stage1;
    const q2 = ref.qc_stage2;
    const qcHtml = q1
      ? `<dl class="kv-list">
          <dt>Triage tier</dt><dd>${tierBadge(ref.triage_tier)}</dd>
          <dt>Stage 1 (${esc(q1.lineage || "s1")})</dt><dd class="mono">C:${q1.C?.toFixed(2)}% [S:${q1.S?.toFixed(2)} D:${q1.D?.toFixed(2)} F:${q1.F?.toFixed(2)} M:${q1.M?.toFixed(2)}]</dd>
          ${q2 ? `<dt>Stage 2 (${esc(q2.lineage || "s2")})</dt><dd class="mono" style="color:var(--color-tier-a-fg);">C:${q2.C?.toFixed(2)}% [S:${q2.S?.toFixed(2)} D:${q2.D?.toFixed(2)} F:${q2.F?.toFixed(2)} M:${q2.M?.toFixed(2)}]</dd>` : ""}
          <dt>N50 / L50</dt><dd class="mono">${fmtN50(q1.n50)} / ${q1.l50 ?? "—"}</dd>
          <dt>GC% / N%</dt><dd class="mono">${q1.gc_pct?.toFixed(2) ?? "—"}% / ${q1.n_pct?.toFixed(3) ?? "—"}%</dd>
        </dl>`
      : `<p style="font-size:0.86rem;color:var(--color-muted);">Pending Wave 1 <code>compleasm</code> scoring (pilot benchmark runs on a representative subset first).</p>`;

    let bridgesHtml = `<p style="font-size:0.85rem;color:var(--color-muted);">No plant-pathogen Tier 2 bridges attached (kept selective for plant-pathogenic fungi only).</p>`;
    if (ref.tier2_bridges && Object.keys(ref.tier2_bridges).length) {
      bridgesHtml = Object.values(ref.tier2_bridges).map((b) => {
        const hi = (b.highlights || []).map((h) => `<li>${esc(h)}</li>`).join("");
        return `<div class="bridge-card"><div class="bridge-card-title"><span>${esc(b.portal)}</span><span class="badge badge-placeholder">${esc(b.status)} bridge</span></div><div><a href="${esc(safeExternalUrl(b.url))}" target="_blank" rel="noopener noreferrer">${esc(b.label)}</a></div>${hi ? `<ul>${hi}</ul>` : ""}</div>`;
      }).join("");
    }

    const html = `
      <div class="drawer-section"><div class="badge-stack">${tierBadge(ref.triage_tier)}${statusBadge(ref.curation_status)}<span class="badge badge-order">${esc(ref.phylum)}</span><span class="badge badge-order">${esc(ref.order || ref.class_name || "")}</span></div></div>
      <div class="drawer-section"><h3>Assembly metadata</h3><dl class="kv-list">
        <dt>Accession</dt><dd class="mono"><a href="${esc(ncbiAssemblyUrl(ref.insdc_accession))}" target="_blank" rel="noopener noreferrer">${esc(ref.insdc_accession)}</a>${ref.paired_accession ? ` (paired ${esc(ref.paired_accession)})` : ""}</dd>
        <dt>Level</dt><dd>${esc(ref.assembly_level || "—")}</dd>
        <dt>Genome size / N50</dt><dd class="mono">${fmtSizeMb(ref.size_bp)} / ${fmtN50(ref.n50)}</dd>
        <dt>Protein-coding genes</dt><dd class="mono">${ref.protein_coding_genes != null ? ref.protein_coding_genes.toLocaleString() : "—"}</dd>
        <dt>BioProject</dt><dd class="mono">${ref.bioproject ? `<a href="https://www.ncbi.nlm.nih.gov/bioproject/${esc(ref.bioproject)}" target="_blank" rel="noopener noreferrer">${esc(ref.bioproject)}</a>` : "—"}</dd>
        <dt>Wikidata QID</dt><dd class="mono">${ref.wikidata_qid ? `<a href="https://www.wikidata.org/wiki/${esc(ref.wikidata_qid)}" target="_blank" rel="noopener noreferrer">${esc(ref.wikidata_qid)}</a>` : "Pending"}</dd>
        <dt>NCBI TaxID (opt.)</dt><dd class="mono">${ref.ncbi_taxid ?? "—"}${ref.ncbi_taxid_strain ? ` (strain ${ref.ncbi_taxid_strain})` : ""}</dd>
        <dt>Lifestyle</dt><dd>${esc(ref.lifestyle || "—")}</dd>
        ${ref.reference_paper_doi ? `<dt>Primary paper</dt><dd class="mono"><a href="${esc(doiUrl(ref.reference_paper_doi))}" target="_blank" rel="noopener noreferrer">${esc(ref.reference_paper_doi)}</a></dd>` : ""}
      </dl></div>
      <div class="drawer-section"><h3>Completeness &amp; QC</h3>${qcHtml}</div>
      <div class="drawer-section"><h3>Tier 2 outgoing bridges</h3>${bridgesHtml}</div>
      ${ref.selection_rationale ? `<div class="drawer-section"><h3>Selection rationale</h3><p style="font-size:0.86rem;color:var(--color-ink-2);">${esc(ref.selection_rationale)}</p></div>` : ""}
    `;
    openDrawer("RefFungiGenomes record", `${ref.species} (${ref.strain_isolate || "ref"})`, html, triggerEl);
  }

  function openCatalogDrawer(r, triggerEl) {
    const core = state.refByAcc.get(r.acc);
    if (core) {
      openRefDrawer(core, triggerEl);
      return;
    }
    const html = `
      <div class="drawer-section"><div class="badge-stack">${r.is_ref ? `<span class="badge badge-insdc">NCBI Ref</span>` : ""}${r.from_type ? `<span class="badge badge-type">Type material</span>` : ""}${r.tier ? tierBadge(r.tier) : ""}<span class="badge badge-order">${esc(r.phylum)}</span></div></div>
      <div class="drawer-section"><h3>NCBI assembly record</h3><dl class="kv-list">
        <dt>Accession</dt><dd class="mono"><a href="${esc(ncbiAssemblyUrl(r.acc))}" target="_blank" rel="noopener noreferrer">${esc(r.acc)}</a>${r.paired ? ` (paired ${esc(r.paired)})` : ""}</dd>
        <dt>Species / Strain</dt><dd><span class="italic">${esc(r.species)}</span> — ${esc(r.strain || "—")}</dd>
        <dt>Taxonomy</dt><dd>${esc([r.phylum, r.class_name, r.order, r.family].filter(Boolean).join(" › "))}</dd>
        <dt>Level</dt><dd>${esc(r.level || "Unreported")}</dd>
        <dt>Size / N50 / GC%</dt><dd class="mono">${fmtSizeMb(r.size_bp)} / ${fmtN50(r.n50)} / ${r.gc_pct != null ? `${r.gc_pct.toFixed(1)}%` : "—"}</dd>
        <dt>Gene models</dt><dd>${r.has_ann ? `Yes${r.genes ? ` (${Number(r.genes).toLocaleString()} protein-coding)` : ""}` : "None reported"}</dd>
        <dt>BioProject</dt><dd class="mono">${r.bioproject ? `<a href="https://www.ncbi.nlm.nih.gov/bioproject/${esc(r.bioproject)}" target="_blank" rel="noopener noreferrer">${esc(r.bioproject)}</a>` : "—"}</dd>
        <dt>NCBI TaxID (opt.)</dt><dd class="mono">${r.taxid ?? "—"}${r.sp_taxid && r.sp_taxid !== r.taxid ? ` (species ${r.sp_taxid})` : ""}</dd>
        <dt>Release date</dt><dd class="mono">${esc(r.date || "—")}</dd>
      </dl></div>
      <div class="drawer-section"><h3>QC status</h3><p style="font-size:0.86rem;color:var(--color-ink-2);">${r.tier ? `Scored: ${esc(r.tier)} (C:${r.c1?.toFixed(2)}% S:${r.s1?.toFixed(2)}% D:${r.d1?.toFixed(2)}% M:${r.m1?.toFixed(2)}%)` : "Not yet downloaded — Wave 1 prioritizes RefFungiGenomes and Complete Genomes."}</p></div>
    `;
    openDrawer("NCBI Datasets Fungi record", `${r.species} (${r.acc})`, html, triggerEl);
  }

  function openLiteratureDrawer(item, triggerEl) {
    const updatesHtml = (item.updates_and_errata || []).length
      ? item.updates_and_errata.map((u) => `<div class="errata-box" style="margin:0 0 6px;"><strong>${esc(u.date)} (${esc(u.kind.replace(/_/g, " "))}):</strong> ${esc(u.note)}</div>`).join("")
      : `<p style="font-size:0.86rem;color:var(--color-muted);">No errata or assembly updates recorded.</p>`;
    const html = `
      <div class="drawer-section"><div class="badge-stack">${statusBadge(item.curation_status)}<span class="badge badge-order">${esc(item.phylum)}</span></div></div>
      <div class="drawer-section"><h3>Citation &amp; identifiers</h3><dl class="kv-list">
        <dt>Authors</dt><dd>${esc(item.authors)}</dd>
        <dt>Journal</dt><dd><em>${esc(item.journal)}</em> ${esc(item.volume_pages || "")} (${esc(item.year)})</dd>
        <dt>DOI</dt><dd class="mono"><a href="${esc(doiUrl(item.doi))}" target="_blank" rel="noopener noreferrer">${esc(item.doi)}</a></dd>
        <dt>Species</dt><dd class="italic">${esc((item.species || []).join(", "))}</dd>
        <dt>Assemblies</dt><dd class="mono">${esc((item.assembly_accessions || []).join(", ") || "—")}</dd>
      </dl></div>
      <div class="drawer-section"><h3>Summary</h3><p style="font-size:0.88rem;color:var(--color-ink-2);">${esc(item.summary)}</p></div>
      <div class="drawer-section"><h3>Updates &amp; errata</h3>${updatesHtml}</div>
    `;
    openDrawer("FungiGenomeIndex record", item.title, html, triggerEl);
  }

  function exportFilteredTsv() {
    const cols = ["acc", "paired", "species", "strain", "phylum", "class_name", "order", "family", "genus", "level", "is_ref", "from_type", "has_ann", "genes", "size_bp", "n50", "gc_pct", "bioproject", "taxid", "sp_taxid", "date", "tier", "c1", "d1", "c2"];
    const clean = (v) => String(v ?? "").replace(/[\t\r\n]+/g, " ");
    const lines = [cols.join("\t")].concat(state.lastFilteredCatalog.map((r) => cols.map((k) => clean(r[k])).join("\t")));
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `openfungi_filtered_${state.lastFilteredCatalog.length}.tsv`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  function renderViews() {
    document.querySelectorAll(".nav-tab").forEach((btn) => {
      const id = btn.getAttribute("data-view");
      const active = id === state.view;
      btn.setAttribute("aria-selected", String(active));
      btn.setAttribute("tabindex", active ? "0" : "-1");
      document.getElementById(`view-${id}`).hidden = !active;
    });

    const isRef = state.genomeSub === "ref";
    const isAll = state.genomeSub === "all";
    document.getElementById("sub-ref").setAttribute("aria-pressed", String(isRef));
    document.getElementById("sub-species").setAttribute("aria-pressed", String(state.genomeSub === "species"));
    document.getElementById("sub-all").setAttribute("aria-pressed", String(isAll));

    document.getElementById("panel-ref").hidden = !isRef;
    document.getElementById("panel-catalog").hidden = isRef;
    document.getElementById("shard-bar").hidden = !isAll;

    document.getElementById("status-filter-wrap").hidden = !isRef;
    document.getElementById("level-filter-wrap").hidden = isRef;
    document.getElementById("sort-select-wrap").hidden = isRef;
    document.getElementById("ref-flag-wrap").hidden = isRef;
    document.getElementById("type-flag-wrap").hidden = isRef;
    document.getElementById("ann-flag-wrap").hidden = isRef;
    document.getElementById("hide-mag-wrap").hidden = isRef;
    updateShardStatus();
  }

  function renderAll() {
    const searchInput = document.getElementById("global-search");
    if (searchInput.value !== state.query) searchInput.value = state.query;
    const hasSearch = Boolean(state.query);
    document.getElementById("search-clear").hidden = !hasSearch;
    document.getElementById("search-kbd").hidden = hasSearch;

    const hasAnyFilter =
      hasSearch || Boolean(state.taxidFilter) || Boolean(state.checksumFilter) ||
      state.phylumFilter !== "all" || Boolean(state.orderFilter) || Boolean(state.classFilter) ||
      state.statusFilter !== "all" || state.levelFilter !== "all" || state.sortBy !== "default" ||
      state.refFlagOnly || state.typeFlagOnly || state.annFlagOnly || state.hideMag;
    document.getElementById("reset-filters").hidden = !hasAnyFilter;

    const paramBanner = document.getElementById("active-param-banner");
    const extras = [];
    if (state.taxidFilter) extras.push(`NCBI TaxID: ${state.taxidFilter}`);
    if (state.checksumFilter) extras.push(`SHA-256: ${state.checksumFilter}`);
    if (state.classFilter) extras.push(`Class: ${state.classFilter}`);
    if (state.orderFilter) extras.push(`Order: ${state.orderFilter}`);
    paramBanner.hidden = !extras.length;
    if (extras.length) paramBanner.textContent = `Active filter — ${extras.join(" · ")}`;

    document.getElementById("status-filter").value = state.statusFilter;
    document.getElementById("level-filter").value = state.levelFilter;
    document.getElementById("sort-select").value = state.sortBy;
    document.getElementById("toggle-ref-flag").checked = state.refFlagOnly;
    document.getElementById("toggle-type-flag").checked = state.typeFlagOnly;
    document.getElementById("toggle-ann-flag").checked = state.annFlagOnly;
    document.getElementById("toggle-hide-mag").checked = state.hideMag;

    renderPhylumChips();

    const refRows = filterRefRows();
    const spFiltered = filterCatalogRows(state.speciesRows);
    const allFiltered = filterCatalogRows(getLoadedAllRows());

    document.getElementById("count-sub-ref").textContent = refRows.length;
    document.getElementById("count-sub-species").textContent = spFiltered.length.toLocaleString();
    document.getElementById("count-sub-all").textContent = getLoadedAllRows().length > 0
      ? allFiltered.length.toLocaleString()
      : (state.data.counts?.assemblies ?? 0).toLocaleString();

    renderRefTable(refRows);
    if (state.genomeSub === "species") renderCatalogTable(spFiltered);
    else if (state.genomeSub === "all") renderCatalogTable(allFiltered);
    renderLiterature(state.data.literature || []);
    renderTree();
    renderOverview();
    renderViews();
    syncUrlParams();
  }

  function handleJump(target) {
    resetGenomeFilters();
    if (target === "complete") {
      state.view = "genomes"; state.genomeSub = "species"; state.levelFilter = "Complete Genome";
    } else if (target === "type") {
      state.view = "genomes"; state.genomeSub = "species"; state.typeFlagOnly = true;
    } else if (target === "ref") {
      state.view = "genomes"; state.genomeSub = "ref";
    } else if (target === "species") {
      state.view = "genomes"; state.genomeSub = "species";
    } else {
      state.view = "genomes"; state.genomeSub = "all";
    }
    renderAll();
    window.scrollTo({ top: 0, behavior: "instant" });
  }

  function wireEvents() {
    document.getElementById("brand-home").addEventListener("click", () => {
      state.view = "overview";
      renderViews();
      syncUrlParams();
      window.scrollTo({ top: 0, behavior: "instant" });
    });

    document.getElementById("hero-open-species").addEventListener("click", () => handleJump("species"));
    document.getElementById("hero-open-ref").addEventListener("click", () => handleJump("ref"));
    document.getElementById("jump-species-btn").addEventListener("click", () => handleJump("species"));

    document.querySelectorAll("[data-jump]").forEach((el) => {
      el.addEventListener("click", () => handleJump(el.getAttribute("data-jump")));
    });
    document.querySelectorAll("[data-open-view]").forEach((el) => {
      el.addEventListener("click", () => {
        state.view = el.getAttribute("data-open-view");
        renderViews();
        syncUrlParams();
        window.scrollTo({ top: 0, behavior: "instant" });
      });
    });

    document.querySelectorAll(".nav-tab").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.view = btn.getAttribute("data-view");
        renderViews();
        syncUrlParams();
        window.scrollTo({ top: 0, behavior: "instant" });
      });
    });

    document.getElementById("sub-ref").addEventListener("click", () => { state.genomeSub = "ref"; renderAll(); });
    document.getElementById("sub-species").addEventListener("click", () => { state.genomeSub = "species"; state.page = 1; renderAll(); });
    document.getElementById("sub-all").addEventListener("click", () => { state.genomeSub = "all"; state.page = 1; renderAll(); });

    document.getElementById("load-shard-btn").addEventListener("click", async () => {
      const sid = document.getElementById("shard-select").value;
      if (sid) {
        await loadShard(sid);
        renderAll();
      }
    });
    document.getElementById("load-all-shards-btn").addEventListener("click", loadAllShards);

    const searchInput = document.getElementById("global-search");
    searchInput.addEventListener("input", () => { state.query = searchInput.value; state.page = 1; renderAll(); });
    document.getElementById("search-clear").addEventListener("click", () => { state.query = ""; state.page = 1; searchInput.focus(); renderAll(); });
    document.getElementById("reset-filters").addEventListener("click", () => { resetGenomeFilters(); renderAll(); });

    document.querySelectorAll(".example-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        state.query = chip.getAttribute("data-query") || "";
        state.page = 1;
        renderAll();
      });
    });

    document.getElementById("phylum-filters").addEventListener("click", async (evt) => {
      const btn = evt.target.closest("[data-phylum]");
      if (!btn) return;
      state.phylumFilter = btn.getAttribute("data-phylum");
      state.classFilter = "";
      state.orderFilter = "";
      state.page = 1;
      renderAll();
      if (state.genomeSub === "all" && state.phylumFilter !== "all") {
        await ensurePhylumShardsLoaded(state.phylumFilter);
      }
    });

    document.getElementById("status-filter").addEventListener("change", (e) => { state.statusFilter = e.target.value; renderAll(); });
    document.getElementById("level-filter").addEventListener("change", (e) => { state.levelFilter = e.target.value; state.page = 1; renderAll(); });
    document.getElementById("sort-select").addEventListener("change", (e) => { state.sortBy = e.target.value; state.page = 1; renderAll(); });
    document.getElementById("toggle-ref-flag").addEventListener("change", (e) => { state.refFlagOnly = e.target.checked; state.page = 1; renderAll(); });
    document.getElementById("toggle-type-flag").addEventListener("change", (e) => { state.typeFlagOnly = e.target.checked; state.page = 1; renderAll(); });
    document.getElementById("toggle-ann-flag").addEventListener("change", (e) => { state.annFlagOnly = e.target.checked; state.page = 1; renderAll(); });
    document.getElementById("toggle-hide-mag").addEventListener("change", (e) => { state.hideMag = e.target.checked; state.page = 1; renderAll(); });

    document.getElementById("page-size-select").addEventListener("change", (e) => {
      state.pageSize = Number(e.target.value) || 50;
      state.page = 1;
      renderCatalogTable(state.lastFilteredCatalog);
    });
    document.getElementById("page-prev").addEventListener("click", () => {
      if (state.page > 1) {
        state.page -= 1;
        renderCatalogTable(state.lastFilteredCatalog);
        document.getElementById("panel-catalog").scrollIntoView({ behavior: "smooth", block: "start" });
      }
    });
    document.getElementById("page-next").addEventListener("click", () => {
      const totalPages = Math.max(1, Math.ceil(state.lastFilteredCatalog.length / state.pageSize));
      if (state.page < totalPages) {
        state.page += 1;
        renderCatalogTable(state.lastFilteredCatalog);
        document.getElementById("panel-catalog").scrollIntoView({ behavior: "smooth", block: "start" });
      }
    });
    document.getElementById("export-tsv-btn").addEventListener("click", exportFilteredTsv);

    document.getElementById("tree-expand-all").addEventListener("click", () => {
      state.expandedNodes = new Set(collectAllNodeIds(state.data.clades.root));
      renderTree();
    });
    document.getElementById("tree-collapse-phyla").addEventListener("click", () => {
      state.expandedNodes = new Set(BACKBONE_EXPAND);
      renderTree();
    });

    document.getElementById("drawer-close").addEventListener("click", closeDrawer);
    document.getElementById("drawer-backdrop").addEventListener("click", closeDrawer);
    document.addEventListener("keydown", (evt) => {
      if (evt.key === "Escape" && !document.getElementById("detail-drawer").hidden) {
        closeDrawer();
      } else if (
        evt.key === "/" &&
        state.view === "genomes" &&
        document.getElementById("detail-drawer").hidden &&
        !["INPUT", "TEXTAREA", "SELECT"].includes(document.activeElement?.tagName)
      ) {
        evt.preventDefault();
        searchInput.focus();
      }
    });
  }

  function loadScriptBundle() {
    if (window.__OPENFUNGI_PORTAL_DATA__) {
      return Promise.resolve({
        data: window.__OPENFUNGI_PORTAL_DATA__,
        credits: window.__OPENFUNGI_CREDITS__ || [],
      });
    }
    return new Promise((resolve, reject) => {
      const script = document.createElement("script");
      script.src = "./data/portal_bundle.js";
      script.async = true;
      script.onload = () => {
        if (window.__OPENFUNGI_PORTAL_DATA__) {
          resolve({
            data: window.__OPENFUNGI_PORTAL_DATA__,
            credits: window.__OPENFUNGI_CREDITS__ || [],
          });
        } else {
          reject(new Error("portal_bundle.js loaded without portal data"));
        }
      };
      script.onerror = () => reject(new Error("Could not load data/portal_bundle.js"));
      document.head.appendChild(script);
    });
  }

  async function init() {
    readUrlParams();
    try {
      let data = null;
      let credits = [];
      if (window.location.protocol === "file:") {
        const bundled = await loadScriptBundle();
        data = bundled.data;
        credits = bundled.credits;
      } else {
        try {
          const [resp, credResp] = await Promise.all([
            fetch("./data/portal_index.json", { cache: "no-store" }),
            fetch("./assets/images/CREDITS.json", { cache: "no-store" }).catch(() => null),
          ]);
          if (!resp.ok) throw new Error(`HTTP ${resp.status} while loading data/portal_index.json`);
          data = await resp.json();
          if (credResp && credResp.ok) credits = await credResp.json();
        } catch (fetchErr) {
          const bundled = await loadScriptBundle().catch(() => { throw fetchErr; });
          data = bundled.data;
          credits = bundled.credits;
        }
      }
      state.data = data;
      state.credits = credits;
      state.colIdx = {};
      (data.compact_cols || []).forEach((col, i) => { state.colIdx[col] = i; });
      state.speciesRows = (data.species_reps || []).map(decodeRow);
      state.refByAcc = new Map((data.ref_genomes || []).map((r) => [r.insdc_accession, r]));
      state.expandedNodes = new Set(BACKBONE_EXPAND);
      renderHeaderFooter();
      populateFacetDropdowns();
      wireEvents();
      renderAll();
    } catch (err) {
      const box = document.getElementById("load-error");
      box.hidden = false;
      box.textContent = `Could not load portal data (${err.message}). Run "python3 scripts/build_site.py" and serve locally with "python3 -m http.server 8766 -d site".`;
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
