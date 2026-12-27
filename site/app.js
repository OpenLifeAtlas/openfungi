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
    // RefSeq Genes & Proteins state
    refseqByAcc: new Map(),
    refseqByMatch: new Map(),
    genesScope: "GCF_000002495.2",
    genesQuery: "",
    genesBiotype: "all",
    genesStrand: "all",
    genesSort: "locus",
    genesGoOnly: false,
    genesSymbolOnly: false,
    genesPage: 1,
    genesPageSize: 50,
    genesCache: new Map(),
    genesLoading: false,
    genesError: "",
    genesFiltered: [],
    proteinsScope: "GCF_000002495.2",
    proteinsQuery: "",
    proteinsClass: "all",
    proteinsLen: "all",
    proteinsSort: "acc",
    proteinsGoOnly: false,
    proteinsPage: 1,
    proteinsPageSize: 50,
    proteinsCache: new Map(),
    proteinsLoading: false,
    proteinsError: "",
    proteinsFiltered: [],
    seqCache: new Map(), // gcf -> Map<protein_acc, { header, seq }>
  };

  const EFFECTOR_RE = /\b(avr\w*|effector|cerato-platanin|lysm|nep1|nlp|necrosis-inducing|ecp\d+|six\d+|hydrophobin)\b/i;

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

  function fmtCompactCount(n) {
    if (n == null) return "0";
    if (n >= 1e6) return `${(n / 1e6).toFixed(1)}M`;
    if (n >= 1e3) return `${Math.round(n / 1e3)}k`;
    return String(n);
  }

  function fmtBp(bp) {
    if (bp == null || bp === 0) return "—";
    if (bp >= 1e6) return `${(bp / 1e6).toFixed(2)} Mb`;
    if (bp >= 1e3) return `${(bp / 1e3).toFixed(2)} kb`;
    return `${bp.toLocaleString()} bp`;
  }

  function fmtBytes(bytes) {
    if (!bytes) return "";
    if (bytes >= 1024 * 1024) return `${(bytes / (1024 * 1024)).toFixed(1)} MB`;
    if (bytes >= 1024) return `${Math.round(bytes / 1024)} KB`;
    return `${bytes} B`;
  }

  function wrapFasta(seq, width = 60) {
    const out = [];
    for (let i = 0; i < seq.length; i += width) out.push(seq.slice(i, i + width));
    return out.join("\n");
  }

  function ncbiGeneUrl(geneId) {
    if (!geneId) return "";
    return `https://www.ncbi.nlm.nih.gov/gene/${encodeURIComponent(geneId)}`;
  }

  function ncbiProteinUrl(acc) {
    if (!acc) return "";
    return `https://www.ncbi.nlm.nih.gov/protein/${encodeURIComponent(acc)}`;
  }

  function ncbiIpgUrl(acc) {
    if (!acc) return "";
    return `https://www.ncbi.nlm.nih.gov/ipg/?term=${encodeURIComponent(acc)}`;
  }

  function ncbiRefseqAssemblyUrl(acc) {
    if (!acc || !acc.startsWith("GCF_")) return "";
    return `https://www.ncbi.nlm.nih.gov/datasets/genome/${encodeURIComponent(acc)}/`;
  }

  function quickGoUrl(goId) {
    return `https://www.ebi.ac.uk/QuickGO/term/${encodeURIComponent(goId)}`;
  }

  async function fetchMaybeGzText(url) {
    const resp = await fetch(url, { cache: "no-store" });
    if (!resp.ok) throw new Error(`HTTP ${resp.status} while loading ${url}`);
    const buf = new Uint8Array(await resp.arrayBuffer());
    const isGz = buf.length >= 2 && buf[0] === 0x1f && buf[1] === 0x8b;
    if (isGz) {
      if (typeof DecompressionStream !== "function") {
        throw new Error("Your browser lacks DecompressionStream('gzip') needed to read compressed RefSeq shards.");
      }
      const stream = new Blob([buf]).stream().pipeThrough(new DecompressionStream("gzip"));
      return await new Response(stream).text();
    }
    return new TextDecoder("utf-8").decode(buf);
  }

  function fallbackCopy(text) {
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.style.position = "fixed";
    ta.style.left = "-9999px";
    document.body.appendChild(ta);
    ta.select();
    try { document.execCommand("copy"); } catch (_) {}
    ta.remove();
  }

  function copyText(text, btn, doneLabel = "Copied") {
    const orig = btn ? btn.textContent : "";
    const finish = () => {
      if (btn) {
        btn.textContent = doneLabel;
        setTimeout(() => { btn.textContent = orig; }, 1400);
      }
    };
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(finish).catch(() => {
        fallbackCopy(text);
        finish();
      });
    } else {
      fallbackCopy(text);
      finish();
    }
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
    const refseq = (params.get("refseq") || "").trim();
    const biotype = (params.get("biotype") || "").trim();

    if (q) state.query = q;
    if (taxid) state.taxidFilter = taxid;
    if (checksum) state.checksumFilter = checksum;
    if (phylum) state.phylumFilter = phylum;
    if (order) state.orderFilter = order;
    if (cls) state.classFilter = cls;
    if (level) state.levelFilter = level;
    if (sort) state.sortBy = sort;
    if (biotype) state.genesBiotype = biotype;
    if (params.get("ref") === "1") state.refFlagOnly = true;
    if (params.get("type") === "1") state.typeFlagOnly = true;
    if (params.get("annotated") === "1") state.annFlagOnly = true;
    if (params.get("nomag") === "1") state.hideMag = true;

    if (tab === "overview") state.view = "overview";
    else if (tab === "genes") {
      state.view = "genes";
      if (q) state.genesQuery = q;
      if (refseq) state.genesScope = refseq;
    } else if (tab === "proteins") {
      state.view = "proteins";
      if (q) state.proteinsQuery = q;
      if (refseq) state.proteinsScope = refseq;
    } else if (tab === "ref") { state.view = "genomes"; state.genomeSub = "ref"; }
    else if (tab === "species") { state.view = "genomes"; state.genomeSub = "species"; }
    else if (tab === "all" || tab === "genomes") { state.view = "genomes"; state.genomeSub = "all"; }
    else if (tab === "lit" || tab === "tree") state.view = tab;
    else if (checksum) {
      state.view = "proteins";
      state.proteinsScope = refseq || "all";
    } else if (q || taxid || phylum || order || cls || level) {
      state.view = "genomes";
      state.genomeSub = "species";
    }
  }

  function syncUrlParams() {
    const params = new URLSearchParams();
    if (state.view === "genes") {
      params.set("tab", "genes");
      if (state.genesScope) params.set("refseq", state.genesScope);
      if (state.genesQuery) params.set("q", state.genesQuery);
      if (state.genesBiotype !== "all") params.set("biotype", state.genesBiotype);
    } else if (state.view === "proteins") {
      params.set("tab", "proteins");
      if (state.proteinsScope) params.set("refseq", state.proteinsScope);
      if (state.proteinsQuery) params.set("q", state.proteinsQuery);
      if (state.checksumFilter) params.set("checksum", state.checksumFilter);
    } else {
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
    }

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

    const rt = state.data.refseq?.totals || {};
    document.getElementById("ink-count-ref").textContent = c.reference_genomes ?? 0;
    document.getElementById("ink-count-all").textContent = (c.assemblies ?? 0).toLocaleString();
    document.getElementById("ink-count-genes").textContent = (rt.genes ?? 0).toLocaleString();
    document.getElementById("ink-count-proteins").textContent = (rt.proteins ?? 0).toLocaleString();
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
    const rt = state.data.refseq?.totals || {};
    document.getElementById("nav-count-genomes").textContent = (c.assemblies ?? 0).toLocaleString();
    document.getElementById("nav-count-genes").textContent = fmtCompactCount(rt.genes ?? c.refseq_genes ?? 0);
    document.getElementById("nav-count-proteins").textContent = fmtCompactCount(rt.proteins ?? c.refseq_proteins ?? 0);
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

    const rsMatch = state.refseqByMatch.get(ref.insdc_accession) || state.refseqByMatch.get(ref.paired_accession || "") || null;
    const rsSectionHtml = rsMatch
      ? `<div class="drawer-section"><h3>RefSeq sequences (${esc(rsMatch.refseq_accession)})</h3>
          <p style="font-size:0.86rem;color:var(--color-ink-2);margin-bottom:8px;">${rsMatch.gene_count.toLocaleString()} genes (${rsMatch.genes_with_go.toLocaleString()} GO-annotated) · ${rsMatch.protein_count.toLocaleString()} proteins (${rsMatch.named_protein_count.toLocaleString()} named, ${rsMatch.effector_annotated_count} effector-annotated).</p>
          <div class="drawer-actions-row">
            <button type="button" class="btn btn--primary btn--sm" data-rdrawer-genes="${esc(rsMatch.refseq_accession)}">Browse RefSeq genes</button>
            <button type="button" class="btn btn--secondary btn--sm" data-rdrawer-prots="${esc(rsMatch.refseq_accession)}">Browse RefSeq proteins</button>
          </div>
        </div>`
      : "";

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
      ${rsSectionHtml}
      <div class="drawer-section"><h3>Completeness &amp; QC</h3>${qcHtml}</div>
      <div class="drawer-section"><h3>Tier 2 outgoing bridges</h3>${bridgesHtml}</div>
      ${ref.selection_rationale ? `<div class="drawer-section"><h3>Selection rationale</h3><p style="font-size:0.86rem;color:var(--color-ink-2);">${esc(ref.selection_rationale)}</p></div>` : ""}
    `;
    openDrawer("RefFungiGenomes record", `${ref.species} (${ref.strain_isolate || "ref"})`, html, triggerEl);
    if (rsMatch) {
      const body = document.getElementById("drawer-body");
      const gBtn = body.querySelector("[data-rdrawer-genes]");
      if (gBtn) gBtn.addEventListener("click", () => { closeDrawer(); openGenesFor(rsMatch.refseq_accession, ""); });
      const pBtn = body.querySelector("[data-rdrawer-prots]");
      if (pBtn) pBtn.addEventListener("click", () => { closeDrawer(); openProteinsFor(rsMatch.refseq_accession, "", false); });
    }
  }

  function openCatalogDrawer(r, triggerEl) {
    const core = state.refByAcc.get(r.acc);
    if (core) {
      openRefDrawer(core, triggerEl);
      return;
    }
    const rsMatch = state.refseqByMatch.get(r.acc) || state.refseqByMatch.get(r.paired || "") || null;
    const rsSectionHtml = rsMatch
      ? `<div class="drawer-section"><h3>RefSeq sequences (${esc(rsMatch.refseq_accession)})</h3>
          <p style="font-size:0.86rem;color:var(--color-ink-2);margin-bottom:8px;">${rsMatch.gene_count.toLocaleString()} genes (${rsMatch.genes_with_go.toLocaleString()} GO-annotated) · ${rsMatch.protein_count.toLocaleString()} proteins.</p>
          <div class="drawer-actions-row">
            <button type="button" class="btn btn--primary btn--sm" data-cdrawer-genes="${esc(rsMatch.refseq_accession)}">Browse RefSeq genes</button>
            <button type="button" class="btn btn--secondary btn--sm" data-cdrawer-prots="${esc(rsMatch.refseq_accession)}">Browse RefSeq proteins</button>
          </div>
        </div>`
      : "";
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
      ${rsSectionHtml}
      <div class="drawer-section"><h3>QC status</h3><p style="font-size:0.86rem;color:var(--color-ink-2);">${r.tier ? `Scored: ${esc(r.tier)} (C:${r.c1?.toFixed(2)}% S:${r.s1?.toFixed(2)}% D:${r.d1?.toFixed(2)}% M:${r.m1?.toFixed(2)}%)` : "Not yet downloaded — Wave 1 prioritizes RefFungiGenomes and Complete Genomes."}</p></div>
    `;
    openDrawer("NCBI Datasets Fungi record", `${r.species} (${r.acc})`, html, triggerEl);
    if (rsMatch) {
      const body = document.getElementById("drawer-body");
      const gBtn = body.querySelector("[data-cdrawer-genes]");
      if (gBtn) gBtn.addEventListener("click", () => { closeDrawer(); openGenesFor(rsMatch.refseq_accession, ""); });
      const pBtn = body.querySelector("[data-cdrawer-prots]");
      if (pBtn) pBtn.addEventListener("click", () => { closeDrawer(); openProteinsFor(rsMatch.refseq_accession, "", false); });
    }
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

  // =========================================================================
  // REFSEQ GENES & PROTEINS (Sharded lazy loading + live FASTA viewer)
  // =========================================================================

  function getRefseqAssemblies() {
    return state.data?.refseq?.assemblies || [];
  }

  function renderRefseqStrip(containerId, activeScope, mode, onPick) {
    const el = document.getElementById(containerId);
    if (!el) return;
    const asms = getRefseqAssemblies();
    const totals = state.data?.refseq?.totals || {};
    const totalCount = mode === "genes" ? (totals.genes ?? 0) : (totals.proteins ?? 0);
    const allActive = activeScope === "all";
    const allCard = `<button type="button" class="refseq-card${allActive ? " active" : ""}" data-rs-scope="all">
      <div class="refseq-card-top">
        <span class="refseq-card-species refseq-card-all">All ${asms.length} RefSeq assemblies</span>
        <span class="refseq-card-count">${totalCount.toLocaleString()}</span>
      </div>
      <div class="refseq-card-meta"><span>Cross-species search (${totals.phyla ?? 9} phyla)</span></div>
      <div class="refseq-card-sub">${mode === "genes" ? `${(totals.genes_with_go ?? 0).toLocaleString()} GO-annotated genes · ${fmtBytes(totals.genes_shards_bytes)}` : `${(totals.effector_annotated_proteins ?? 0).toLocaleString()} effector-annotated · ${fmtBytes(totals.proteins_shards_bytes)}`}</div>
    </button>`;

    const cards = asms
      .map((a) => {
        const active = activeScope === a.refseq_accession;
        const cnt = mode === "genes" ? a.gene_count : a.protein_count;
        const coreTag = a.is_reference_genome ? ` · Core` : ` · ${a.phylum}`;
        const sub =
          mode === "genes"
            ? `${a.biotypes?.protein_coding?.toLocaleString() ?? 0} coding · ${(a.genes_with_go ?? 0).toLocaleString()} GO`
            : `${(a.named_protein_count ?? 0).toLocaleString()} named · ${(a.effector_annotated_count ?? 0).toLocaleString()} eff`;
        return `<button type="button" class="refseq-card${active ? " active" : ""}" data-rs-scope="${esc(a.refseq_accession)}">
          <div class="refseq-card-top">
            <span class="refseq-card-species">${esc(a.species)}</span>
            <span class="refseq-card-count">${cnt.toLocaleString()}</span>
          </div>
          <div class="refseq-card-meta"><span>${esc(a.refseq_accession)}</span><span>${esc(a.strain || a.assembly_level || "")}${esc(coreTag)}</span></div>
          <div class="refseq-card-sub">${esc(sub)}</div>
        </button>`;
      })
      .join("");

    el.innerHTML = cards + allCard;
    el.querySelectorAll("[data-rs-scope]").forEach((btn) => {
      btn.addEventListener("click", () => onPick(btn.getAttribute("data-rs-scope")));
    });
  }

  function renderRefseqFtpBar(containerId, activeScope) {
    const el = document.getElementById(containerId);
    if (!el) return;
    const asms = getRefseqAssemblies();
    const totals = state.data?.refseq?.totals || {};
    const totalNcbi = totals.total_ncbi_refseq_assemblies ?? 728;
    if (activeScope === "all") {
      el.innerHTML = `<strong>Scope:</strong> All ${asms.length} bundled RefSeq Fungi assemblies across ${totals.phyla ?? 9}/9 RefSeq phyla (${(totals.genes ?? 0).toLocaleString()} genes, ${(totals.proteins ?? 0).toLocaleString()} proteins, ${(totals.go_term_assignments ?? 0).toLocaleString()} GO assignments) — scoped from ${totalNcbi.toLocaleString()} total NCBI fungal RefSeqs to stay well under GitHub Pages' 1 GB limit. Select an individual assembly above for direct GFF3, CDS, RNA, and protein FASTA links.`;
      return;
    }
    const a = state.refseqByAcc.get(activeScope);
    if (!a) {
      el.innerHTML = "";
      return;
    }
    const files = a.ftp_files || {};
    const links = [];
    if (a.shards?.protein_faa_path) {
      links.push(`<a href="${esc(a.shards.protein_faa_path)}" download="${esc(a.refseq_accession)}_protein.faa.gz">Protein FAA (${fmtBytes(a.shards.protein_faa_bytes)})</a>`);
    }
    const labels = [
      ["genomic.gff.gz", "GFF3"],
      ["cds_from_genomic.fna.gz", "CDS FNA"],
      ["rna.fna.gz", "RNA FNA"],
      ["feature_table.txt.gz", "Feature Table"],
      ["gene_ontology.gaf.gz", "GO GAF"],
    ];
    labels.forEach(([key, lbl]) => {
      if (files[key]?.url) {
        links.push(`<a href="${esc(safeExternalUrl(files[key].url))}" target="_blank" rel="noopener noreferrer">${lbl} (${fmtBytes(files[key].bytes)})</a>`);
      }
    });
    if (a.ftp_url) {
      links.push(`<a href="${esc(safeExternalUrl(a.ftp_url))}" target="_blank" rel="noopener noreferrer">NCBI FTP</a>`);
    }
    const pairedGca = a.matched_genomes_tsv_accession || a.paired_genbank_accession || "";
    const pairedNote = pairedGca
      ? ` · Paired: <button type="button" class="inline-link-btn mono" data-ftp-open-gca="${esc(pairedGca)}">${esc(pairedGca)}</button>`
      : "";
    el.innerHTML = `<strong>${esc(a.species)}</strong> (${esc(a.phylum)} · ${esc(a.refseq_accession)}${a.annotation_release_date ? `, rel. ${esc(a.annotation_release_date)}` : ""}${pairedNote}) — ${links.join(" · ")}`;
    el.querySelectorAll("[data-ftp-open-gca]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const gca = btn.getAttribute("data-ftp-open-gca");
        const core = state.refByAcc.get(gca);
        if (core) { openRefDrawer(core, btn); return; }
        const rep = state.speciesRows.find((x) => x.acc === gca);
        if (rep) { openCatalogDrawer(rep, btn); return; }
        window.open(ncbiAssemblyUrl(gca), "_blank", "noopener,noreferrer");
      });
    });
  }

  async function ensureGenesLoaded(scope) {
    if (window.location.protocol === "file:") {
      state.genesError = "Compressed RefSeq shards cannot be fetched over file:// due to browser CORS policy. Run \"python3 -m http.server 8766 -d site\" and open http://localhost:8766/?tab=genes.";
      renderGenesView();
      return;
    }
    const asms = scope === "all" ? getRefseqAssemblies() : [state.refseqByAcc.get(scope)].filter(Boolean);
    const missing = asms.filter((a) => !state.genesCache.has(a.refseq_accession));
    if (!missing.length) {
      state.genesError = "";
      renderGenesView();
      return;
    }
    state.genesLoading = true;
    state.genesError = "";
    renderGenesStatus(`Loading ${missing.length === 1 ? `${missing[0].species} (${missing[0].refseq_accession})` : `${missing.length} RefSeq gene shards`}...`, false);
    try {
      for (let i = 0; i < missing.length; i += 6) {
        const batch = missing.slice(i, i + 6);
        await Promise.all(
          batch.map(async (a) => {
            const text = await fetchMaybeGzText(a.shards.genes_path);
            const payload = JSON.parse(text);
            const enriched = payload.rows.map((r) => ({
              refseq: a.refseq_accession,
              species: a.species,
              strain: a.strain,
              phylum: a.phylum,
              order: a.order,
              gene_id: r[0],
              locus_tag: r[1],
              symbol: r[2],
              biotype: r[3],
              chrom: r[4],
              genomic_acc: r[5],
              start: r[6],
              end: r[7],
              strand: r[8],
              length_bp: r[9],
              exons: r[10],
              name: r[11],
              rna_acc: r[12],
              protein_acc: r[13],
              go_count: r[14],
              go_ids: r[15],
              partial: r[16],
              isoforms: r[17],
              _hay: `${r[0]} ${r[1]} ${r[2]} ${r[3]} ${r[4]} ${r[5]} ${r[11]} ${r[12]} ${r[13]} ${r[15]} ${a.species} ${a.phylum} ${a.refseq_accession}`.toLowerCase(),
            }));
            state.genesCache.set(a.refseq_accession, enriched);
          })
        );
        if (missing.length > 6) {
          renderGenesStatus(`Loading RefSeq gene shards: ${Math.min(i + 6, missing.length)} / ${missing.length}...`, false);
        }
      }
    } catch (err) {
      state.genesError = `Failed loading RefSeq gene data: ${err.message}`;
    } finally {
      state.genesLoading = false;
      renderGenesView();
    }
  }

  async function ensureProteinsLoaded(scope) {
    if (window.location.protocol === "file:") {
      state.proteinsError = "Compressed RefSeq shards cannot be fetched over file:// due to browser CORS policy. Run \"python3 -m http.server 8766 -d site\" and open http://localhost:8766/?tab=proteins.";
      renderProteinsView();
      return;
    }
    const asms = scope === "all" ? getRefseqAssemblies() : [state.refseqByAcc.get(scope)].filter(Boolean);
    const missing = asms.filter((a) => !state.proteinsCache.has(a.refseq_accession));
    if (!missing.length) {
      state.proteinsError = "";
      renderProteinsView();
      return;
    }
    state.proteinsLoading = true;
    state.proteinsError = "";
    renderProteinsStatus(`Loading ${missing.length === 1 ? `${missing[0].species} (${missing[0].refseq_accession})` : `${missing.length} RefSeq protein shards`}...`, false);
    try {
      for (let i = 0; i < missing.length; i += 6) {
        const batch = missing.slice(i, i + 6);
        await Promise.all(
          batch.map(async (a) => {
            const text = await fetchMaybeGzText(a.shards.proteins_path);
            const payload = JSON.parse(text);
            const enriched = payload.rows.map((r) => ({
              refseq: a.refseq_accession,
              species: a.species,
              strain: a.strain,
              phylum: a.phylum,
              order: a.order,
              protein_acc: r[0],
              gene_id: r[1],
              locus_tag: r[2],
              rna_acc: r[3],
              length_aa: r[4],
              mw_kda: r[5],
              sha256: r[6],
              product: r[7],
              is_hypothetical: r[8],
              go_count: r[9],
              go_ids: r[10],
              partial: r[11],
              is_effector: EFFECTOR_RE.test(r[7] || ""),
              _hay: `${r[0]} ${r[1]} ${r[2]} ${r[3]} ${r[6]} ${r[7]} ${r[10]} ${a.species} ${a.phylum} ${a.refseq_accession}`.toLowerCase(),
            }));
            state.proteinsCache.set(a.refseq_accession, enriched);
          })
        );
        if (missing.length > 6) {
          renderProteinsStatus(`Loading RefSeq protein shards: ${Math.min(i + 6, missing.length)} / ${missing.length}...`, false);
        }
      }
    } catch (err) {
      state.proteinsError = `Failed loading RefSeq protein data: ${err.message}`;
    } finally {
      state.proteinsLoading = false;
      renderProteinsView();
    }
  }

  async function ensureSeqMapLoaded(gcf) {
    if (state.seqCache.has(gcf)) return state.seqCache.get(gcf);
    const a = state.refseqByAcc.get(gcf);
    if (!a || !a.shards?.protein_faa_path) throw new Error(`No protein FASTA bundled for ${gcf}`);
    const text = await fetchMaybeGzText(a.shards.protein_faa_path);
    const map = new Map();
    let curAcc = null;
    let curHeader = "";
    let chunks = [];
    const flush = () => {
      if (curAcc) {
        map.set(curAcc, { header: curHeader, seq: chunks.join("") });
        curAcc = null;
        chunks = [];
      }
    };
    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i].trim();
      if (!line) continue;
      if (line.charCodeAt(0) === 62) {
        flush();
        curHeader = line.slice(1);
        curAcc = curHeader.split(/\s+/, 1)[0];
      } else {
        chunks.push(line);
      }
    }
    flush();
    state.seqCache.set(gcf, map);
    return map;
  }

  function renderGenesStatus(msg, isError) {
    const box = document.getElementById("genes-status");
    if (!box) return;
    if (!msg) {
      box.hidden = true;
      return;
    }
    box.hidden = false;
    box.className = isError ? "status-banner is-error" : "status-banner";
    box.textContent = msg;
  }

  function renderProteinsStatus(msg, isError) {
    const box = document.getElementById("proteins-status");
    if (!box) return;
    if (!msg) {
      box.hidden = true;
      return;
    }
    box.hidden = false;
    box.className = isError ? "status-banner is-error" : "status-banner";
    box.textContent = msg;
  }

  function getLoadedGenes(scope) {
    if (scope === "all") {
      const out = [];
      for (const a of getRefseqAssemblies()) {
        const arr = state.genesCache.get(a.refseq_accession);
        if (arr) for (let i = 0; i < arr.length; i++) out.push(arr[i]);
      }
      return out;
    }
    return state.genesCache.get(scope) || [];
  }

  function getLoadedProteins(scope) {
    if (scope === "all") {
      const out = [];
      for (const a of getRefseqAssemblies()) {
        const arr = state.proteinsCache.get(a.refseq_accession);
        if (arr) for (let i = 0; i < arr.length; i++) out.push(arr[i]);
      }
      return out;
    }
    return state.proteinsCache.get(scope) || [];
  }

  function populateGenesBiotypes() {
    const sel = document.getElementById("genes-biotype-filter");
    if (!sel) return;
    const totals = state.data?.refseq?.totals?.biotypes || {};
    sel.innerHTML =
      `<option value="all">All biotypes</option>` +
      Object.entries(totals)
        .map(([k, cnt]) => `<option value="${esc(k)}">${esc(k)} (${cnt.toLocaleString()})</option>`)
        .join("");
    sel.value = state.genesBiotype;
  }

  function renderGenesView() {
    const rt = state.data?.refseq?.totals || {};
    const nAsm = rt.assemblies ?? 0;
    const totalNcbi = rt.total_ncbi_refseq_assemblies ?? 728;
    document.getElementById("genes-subtitle").textContent =
      `${(rt.genes ?? 0).toLocaleString()} nuclear genes across ${nAsm} curated NCBI RefSeq Fungi assemblies (${rt.phyla ?? 9}/9 RefSeq phyla; ${(rt.protein_coding_genes ?? 0).toLocaleString()} protein-coding, ${(rt.genes_with_go ?? 0).toLocaleString()} with GO; scoped from ${totalNcbi.toLocaleString()} total fungal RefSeqs).`;

    renderRefseqStrip("genes-assembly-strip", state.genesScope, "genes", (scope) => {
      state.genesScope = scope;
      state.genesPage = 1;
      syncUrlParams();
      ensureGenesLoaded(scope);
    });
    renderRefseqFtpBar("genes-ftp-bar", state.genesScope);

    const loadAllBtn = document.getElementById("genes-load-all-btn");
    loadAllBtn.textContent = state.genesScope === "all" ? `Showing all ${nAsm} assemblies` : `Load all ${nAsm} assemblies`;
    loadAllBtn.disabled = state.genesScope === "all" && !state.genesLoading;

    const searchInput = document.getElementById("genes-search");
    if (searchInput.value !== state.genesQuery) searchInput.value = state.genesQuery;
    document.getElementById("genes-search-clear").hidden = !state.genesQuery;
    document.getElementById("genes-search-kbd").hidden = Boolean(state.genesQuery);
    document.getElementById("genes-biotype-filter").value = state.genesBiotype;
    document.getElementById("genes-strand-filter").value = state.genesStrand;
    document.getElementById("genes-sort-select").value = state.genesSort;
    document.getElementById("genes-toggle-go").checked = state.genesGoOnly;
    document.getElementById("genes-toggle-symbol").checked = state.genesSymbolOnly;
    document.getElementById("genes-page-size").value = String(state.genesPageSize);
    document.getElementById("genes-reset-filters").hidden = !(
      state.genesQuery || state.genesBiotype !== "all" || state.genesStrand !== "all" ||
      state.genesSort !== "locus" || state.genesGoOnly || state.genesSymbolOnly
    );

    if (state.genesError) {
      renderGenesStatus(state.genesError, true);
      document.getElementById("genes-tbody").innerHTML = "";
      document.getElementById("genes-pagination").hidden = true;
      document.getElementById("genes-empty").hidden = true;
      return;
    }
    if (state.genesLoading) return;
    renderGenesStatus("", false);

    const pool = getLoadedGenes(state.genesScope);
    const tokens = norm(state.genesQuery).split(/\s+/).filter(Boolean);
    const filtered = pool.filter((g) => {
      if (state.genesBiotype !== "all" && g.biotype !== state.genesBiotype) return false;
      if (state.genesStrand !== "all" && g.strand !== state.genesStrand) return false;
      if (state.genesGoOnly && !g.go_count) return false;
      if (state.genesSymbolOnly && !g.symbol) return false;
      if (tokens.length && !tokens.every((t) => g._hay.includes(t))) return false;
      return true;
    });

    if (state.genesSort === "len_desc") filtered.sort((a, b) => b.length_bp - a.length_bp);
    else if (state.genesSort === "len_asc") filtered.sort((a, b) => a.length_bp - b.length_bp);
    else if (state.genesSort === "exons_desc") filtered.sort((a, b) => b.exons - a.exons);
    else if (state.genesSort === "go_desc") filtered.sort((a, b) => b.go_count - a.go_count);
    else if (state.genesSort === "name_asc") filtered.sort((a, b) => (a.name || a.locus_tag).localeCompare(b.name || b.locus_tag));

    state.genesFiltered = filtered;
    const scopeLabel = state.genesScope === "all" ? `all ${nAsm} RefSeq assemblies` : `${state.refseqByAcc.get(state.genesScope)?.species || state.genesScope} (${state.genesScope})`;
    document.getElementById("genes-summary").textContent =
      `Showing ${filtered.length.toLocaleString()} of ${pool.length.toLocaleString()} loaded genes in ${scopeLabel}.`;

    const tbody = document.getElementById("genes-tbody");
    const empty = document.getElementById("genes-empty");
    const pagBar = document.getElementById("genes-pagination");
    if (!filtered.length) {
      tbody.innerHTML = "";
      empty.hidden = false;
      pagBar.hidden = true;
      return;
    }
    empty.hidden = true;

    const totalPages = Math.max(1, Math.ceil(filtered.length / state.genesPageSize));
    if (state.genesPage > totalPages) state.genesPage = totalPages;
    const start = (state.genesPage - 1) * state.genesPageSize;
    const slice = filtered.slice(start, start + state.genesPageSize);

    tbody.innerHTML = slice
      .map((g, i) => {
        const idx = start + i;
        const loc = g.chrom ? `${g.chrom} (${g.genomic_acc})` : g.genomic_acc;
        const symBadge = g.symbol ? ` <span class="badge badge-symbol">${esc(g.symbol)}</span>` : "";
        const partialBadge = g.partial ? ` <span class="badge badge-placeholder">partial</span>` : "";
        const goChip = g.go_count ? ` <span class="badge badge-go">${g.go_count} GO</span>` : "";
        const protCell = g.protein_acc
          ? `<button type="button" class="inline-link-btn mono" data-gene-to-prot="${esc(g.protein_acc)}" data-gene-refseq="${esc(g.refseq)}">${esc(g.protein_acc)}</button>` +
            (g.isoforms > 1 ? ` <span class="badge badge-order">${g.isoforms} iso</span>` : "") +
            (g.rna_acc ? `<span class="cell-sub mono">${esc(g.rna_acc)}</span>` : "")
          : g.rna_acc
          ? `<span class="mono">${esc(g.rna_acc)}</span>`
          : `<span class="cell-sub">—</span>`;
        return `<tr data-gene-idx="${idx}">
          <td><button type="button" class="inline-link-btn mono" style="font-weight:600;">${esc(g.locus_tag || g.gene_id)}</button>${symBadge}<span class="cell-sub mono">GeneID:${esc(g.gene_id)}</span></td>
          <td><span class="italic">${esc(g.species)}</span><span class="cell-sub mono">${esc(g.refseq)}</span></td>
          <td><span class="badge badge-order">${esc(g.biotype)}</span>${partialBadge}</td>
          <td><span class="mono">${esc(loc)}</span><span class="cell-sub mono">${g.start.toLocaleString()}–${g.end.toLocaleString()} (${esc(g.strand)})</span></td>
          <td class="num"><span class="mono">${fmtBp(g.length_bp)}</span><span class="cell-sub mono">${g.exons ? `${g.exons} exon${g.exons === 1 ? "" : "s"}` : "—"}</span></td>
          <td>${esc(g.name || "—")}${goChip}</td>
          <td>${protCell}</td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-gene-idx]").forEach((tr) => {
      tr.addEventListener("click", (evt) => {
        const protBtn = evt.target.closest("[data-gene-to-prot]");
        if (protBtn) {
          openProteinsFor(protBtn.getAttribute("data-gene-refseq"), protBtn.getAttribute("data-gene-to-prot"), true);
          return;
        }
        if (evt.target.closest("a")) return;
        const g = filtered[Number(tr.getAttribute("data-gene-idx"))];
        openGeneDrawer(g, evt.target);
      });
    });

    pagBar.hidden = filtered.length <= state.genesPageSize;
    document.getElementById("genes-pagination-info").textContent =
      `Rows ${(start + 1).toLocaleString()}–${Math.min(start + state.genesPageSize, filtered.length).toLocaleString()} of ${filtered.length.toLocaleString()} (page ${state.genesPage} of ${totalPages})`;
    document.getElementById("genes-page-prev").disabled = state.genesPage <= 1;
    document.getElementById("genes-page-next").disabled = state.genesPage >= totalPages;
  }

  function renderProteinsView() {
    const rt = state.data?.refseq?.totals || {};
    const nAsm = rt.assemblies ?? 0;
    document.getElementById("proteins-subtitle").textContent =
      `${(rt.proteins ?? 0).toLocaleString()} predicted RefSeq proteins across ${nAsm} curated Fungi assemblies (${rt.phyla ?? 9}/9 RefSeq phyla; ${(rt.named_proteins ?? 0).toLocaleString()} named, ${(rt.effector_annotated_proteins ?? 0).toLocaleString()} effector-annotated) — live FASTA viewer & SHA-256 checksums.`;

    renderRefseqStrip("proteins-assembly-strip", state.proteinsScope, "proteins", (scope) => {
      state.proteinsScope = scope;
      state.proteinsPage = 1;
      syncUrlParams();
      ensureProteinsLoaded(scope);
    });
    renderRefseqFtpBar("proteins-ftp-bar", state.proteinsScope);

    const loadAllBtn = document.getElementById("proteins-load-all-btn");
    loadAllBtn.textContent = state.proteinsScope === "all" ? `Showing all ${nAsm} assemblies` : `Load all ${nAsm} assemblies`;
    loadAllBtn.disabled = state.proteinsScope === "all" && !state.proteinsLoading;

    const searchInput = document.getElementById("proteins-search");
    if (searchInput.value !== state.proteinsQuery) searchInput.value = state.proteinsQuery;
    document.getElementById("proteins-search-clear").hidden = !state.proteinsQuery;
    document.getElementById("proteins-search-kbd").hidden = Boolean(state.proteinsQuery);
    document.getElementById("proteins-class-filter").value = state.proteinsClass;
    document.getElementById("proteins-len-filter").value = state.proteinsLen;
    document.getElementById("proteins-sort-select").value = state.proteinsSort;
    document.getElementById("proteins-toggle-go").checked = state.proteinsGoOnly;
    document.getElementById("proteins-page-size").value = String(state.proteinsPageSize);
    document.getElementById("proteins-reset-filters").hidden = !(
      state.proteinsQuery || state.checksumFilter || state.proteinsClass !== "all" ||
      state.proteinsLen !== "all" || state.proteinsSort !== "acc" || state.proteinsGoOnly
    );

    const paramBanner = document.getElementById("proteins-param-banner");
    paramBanner.hidden = !state.checksumFilter;
    if (state.checksumFilter) paramBanner.textContent = `Active federated SHA-256 checksum filter: ${state.checksumFilter}`;

    if (state.proteinsError) {
      renderProteinsStatus(state.proteinsError, true);
      document.getElementById("proteins-tbody").innerHTML = "";
      document.getElementById("proteins-pagination").hidden = true;
      document.getElementById("proteins-empty").hidden = true;
      return;
    }
    if (state.proteinsLoading) return;
    renderProteinsStatus("", false);

    const pool = getLoadedProteins(state.proteinsScope);
    const tokens = norm(state.proteinsQuery).split(/\s+/).filter(Boolean);
    const cksumTarget = norm(state.checksumFilter);
    const filtered = pool.filter((p) => {
      if (cksumTarget && !p.sha256.includes(cksumTarget)) return false;
      if (state.proteinsClass === "named" && p.is_hypothetical) return false;
      if (state.proteinsClass === "hypothetical" && !p.is_hypothetical) return false;
      if (state.proteinsClass === "effector" && !p.is_effector) return false;
      if (state.proteinsLen === "short" && p.length_aa >= 150) return false;
      if (state.proteinsLen === "medium" && (p.length_aa < 150 || p.length_aa > 400)) return false;
      if (state.proteinsLen === "long" && (p.length_aa <= 400 || p.length_aa > 1000)) return false;
      if (state.proteinsLen === "xlarge" && p.length_aa <= 1000) return false;
      if (state.proteinsGoOnly && !p.go_count) return false;
      if (tokens.length && !tokens.every((t) => p._hay.includes(t))) return false;
      return true;
    });

    if (state.proteinsSort === "len_desc") filtered.sort((a, b) => b.length_aa - a.length_aa);
    else if (state.proteinsSort === "len_asc") filtered.sort((a, b) => a.length_aa - b.length_aa);
    else if (state.proteinsSort === "go_desc") filtered.sort((a, b) => b.go_count - a.go_count);
    else if (state.proteinsSort === "product_asc") filtered.sort((a, b) => (a.product || "").localeCompare(b.product || ""));

    state.proteinsFiltered = filtered;
    const scopeLabel = state.proteinsScope === "all" ? `all ${nAsm} RefSeq assemblies` : `${state.refseqByAcc.get(state.proteinsScope)?.species || state.proteinsScope} (${state.proteinsScope})`;
    document.getElementById("proteins-summary").textContent =
      `Showing ${filtered.length.toLocaleString()} of ${pool.length.toLocaleString()} loaded proteins in ${scopeLabel}. Click any row to view its FASTA sequence.`;

    const faaBtn = document.getElementById("proteins-export-faa-btn");
    faaBtn.disabled = filtered.length === 0;
    faaBtn.title = filtered.length > 5000 ? "Exports up to the first 5,000 matching sequences (or download the full .faa.gz from the bar above)." : "Download FASTA of matching proteins";

    const tbody = document.getElementById("proteins-tbody");
    const empty = document.getElementById("proteins-empty");
    const pagBar = document.getElementById("proteins-pagination");
    if (!filtered.length) {
      tbody.innerHTML = "";
      empty.hidden = false;
      pagBar.hidden = true;
      return;
    }
    empty.hidden = true;

    const totalPages = Math.max(1, Math.ceil(filtered.length / state.proteinsPageSize));
    if (state.proteinsPage > totalPages) state.proteinsPage = totalPages;
    const start = (state.proteinsPage - 1) * state.proteinsPageSize;
    const slice = filtered.slice(start, start + state.proteinsPageSize);

    tbody.innerHTML = slice
      .map((p, i) => {
        const idx = start + i;
        const effBadge = p.is_effector ? ` <span class="badge badge-effector">effector</span>` : "";
        const goChip = p.go_count ? ` <span class="badge badge-go">${p.go_count} GO</span>` : "";
        const locusBtn = p.locus_tag
          ? `<button type="button" class="inline-link-btn mono" data-prot-to-gene="${esc(p.locus_tag)}" data-prot-refseq="${esc(p.refseq)}">${esc(p.locus_tag)}</button>`
          : `<span class="mono">${esc(p.gene_id || "—")}</span>`;
        return `<tr data-prot-idx="${idx}">
          <td><button type="button" class="inline-link-btn mono" style="font-weight:600;">${esc(p.protein_acc)}</button>${p.rna_acc ? `<span class="cell-sub mono">${esc(p.rna_acc)}</span>` : ""}</td>
          <td><span class="italic">${esc(p.species)}</span><span class="cell-sub mono">${esc(p.refseq)}</span></td>
          <td>${locusBtn}<span class="cell-sub mono">GeneID:${esc(p.gene_id || "—")}</span></td>
          <td class="num"><span class="mono">${p.length_aa.toLocaleString()} aa</span><span class="cell-sub mono">${p.mw_kda.toFixed(1)} kDa</span></td>
          <td>${esc(p.product || "—")}${effBadge}${goChip}</td>
          <td><button type="button" class="sha-chip" data-copy-sha="${esc(p.sha256)}" title="${esc(p.sha256)} — click to copy full SHA-256">${esc(p.sha256.slice(0, 12))}…</button></td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-prot-idx]").forEach((tr) => {
      tr.addEventListener("click", (evt) => {
        const copyBtn = evt.target.closest("[data-copy-sha]");
        if (copyBtn) {
          evt.stopPropagation();
          copyText(copyBtn.getAttribute("data-copy-sha"), copyBtn, "Copied!");
          return;
        }
        const geneBtn = evt.target.closest("[data-prot-to-gene]");
        if (geneBtn) {
          evt.stopPropagation();
          openGenesFor(geneBtn.getAttribute("data-prot-refseq"), geneBtn.getAttribute("data-prot-to-gene"));
          return;
        }
        if (evt.target.closest("a")) return;
        const p = filtered[Number(tr.getAttribute("data-prot-idx"))];
        openProteinDrawer(p, evt.target);
      });
    });

    pagBar.hidden = filtered.length <= state.proteinsPageSize;
    document.getElementById("proteins-pagination-info").textContent =
      `Rows ${(start + 1).toLocaleString()}–${Math.min(start + state.proteinsPageSize, filtered.length).toLocaleString()} of ${filtered.length.toLocaleString()} (page ${state.proteinsPage} of ${totalPages})`;
    document.getElementById("proteins-page-prev").disabled = state.proteinsPage <= 1;
    document.getElementById("proteins-page-next").disabled = state.proteinsPage >= totalPages;
  }

  function openGeneDrawer(g, triggerEl) {
    const a = state.refseqByAcc.get(g.refseq);
    const pairedGca = a?.matched_genomes_tsv_accession || a?.paired_genbank_accession || "";
    const coreRef = pairedGca ? state.refByAcc.get(pairedGca) : null;
    const oeBridge = coreRef?.tier2_bridges?.openeffectors?.url || "";
    const goList = g.go_ids ? g.go_ids.split("|").filter(Boolean) : [];
    const goHtml = goList.length
      ? `<div class="go-chip-list">${goList.map((id) => `<a class="go-chip" href="${esc(quickGoUrl(id))}" target="_blank" rel="noopener noreferrer">${esc(id)}</a>`).join("")}</div>`
      : `<p style="font-size:0.84rem;color:var(--color-muted);">No RefSeq GO terms assigned in GAF.</p>`;
    const html = `
      <div class="drawer-section"><div class="badge-stack">
        <span class="badge badge-order">${esc(g.biotype)}</span>
        ${g.symbol ? `<span class="badge badge-symbol">${esc(g.symbol)}</span>` : ""}
        ${g.partial ? `<span class="badge badge-placeholder">partial</span>` : ""}
        <span class="badge badge-order">${esc(g.phylum)}</span>
        ${g.order ? `<span class="badge badge-order">${esc(g.order)}</span>` : ""}
        ${g.isoforms > 1 ? `<span class="badge badge-tier-b">${g.isoforms} isoforms</span>` : ""}
      </div></div>
      <div class="drawer-section"><h3>Product &amp; genomic coordinates</h3>
        <p style="font-size:0.9rem;color:var(--color-ink);margin-bottom:10px;">${esc(g.name || "Unnamed locus")}</p>
        <dl class="kv-list">
          <dt>Species</dt><dd><span class="italic">${esc(g.species)}</span>${g.strain ? ` (${esc(g.strain)})` : ""}</dd>
          <dt>Sequence</dt><dd class="mono">${g.chrom ? `${esc(g.chrom)} · ` : ""}${esc(g.genomic_acc)}</dd>
          <dt>Coordinates</dt><dd class="mono">${g.start.toLocaleString()}–${g.end.toLocaleString()} (strand ${esc(g.strand)})</dd>
          <dt>Length / Exons</dt><dd class="mono">${g.length_bp.toLocaleString()} bp · ${g.exons ? `${g.exons} exon${g.exons === 1 ? "" : "s"}` : "—"}</dd>
        </dl>
      </div>
      <div class="drawer-section"><h3>Identifiers &amp; linked sequences</h3>
        <dl class="kv-list">
          <dt>NCBI GeneID</dt><dd class="mono"><a href="${esc(ncbiGeneUrl(g.gene_id))}" target="_blank" rel="noopener noreferrer">${esc(g.gene_id)}</a></dd>
          <dt>Locus tag</dt><dd class="mono">${esc(g.locus_tag || "—")}</dd>
          <dt>Primary RNA</dt><dd class="mono">${g.rna_acc ? `<a href="https://www.ncbi.nlm.nih.gov/nuccore/${esc(g.rna_acc)}" target="_blank" rel="noopener noreferrer">${esc(g.rna_acc)}</a>` : "—"}</dd>
          <dt>Primary protein</dt><dd class="mono">${g.protein_acc ? `<a href="${esc(ncbiProteinUrl(g.protein_acc))}" target="_blank" rel="noopener noreferrer">${esc(g.protein_acc)}</a>` : "—"}</dd>
          <dt>RefSeq assembly</dt><dd class="mono"><a href="${esc(ncbiRefseqAssemblyUrl(g.refseq))}" target="_blank" rel="noopener noreferrer">${esc(g.refseq)}</a></dd>
          ${pairedGca ? `<dt>Paired GenBank</dt><dd class="mono"><button type="button" class="inline-link-btn mono" data-gdrawer-gca="${esc(pairedGca)}">${esc(pairedGca)}</button></dd>` : ""}
        </dl>
        <div class="drawer-actions-row">
          ${g.protein_acc ? `<button type="button" class="btn btn--primary btn--sm" data-gdrawer-prot="${esc(g.protein_acc)}">View protein FASTA</button>` : ""}
          ${g.isoforms > 1 && g.locus_tag ? `<button type="button" class="btn btn--secondary btn--sm" data-gdrawer-iso="${esc(g.locus_tag)}">All ${g.isoforms} isoforms</button>` : ""}
          ${oeBridge ? `<a class="btn btn--secondary btn--sm" href="${esc(safeExternalUrl(oeBridge))}" target="_blank" rel="noopener noreferrer">OpenEffectors</a>` : ""}
        </div>
      </div>
      <div class="drawer-section"><h3>Gene Ontology (${goList.length})</h3>${goHtml}</div>
    `;
    openDrawer("RefSeq gene record", `${g.locus_tag || g.gene_id}${g.symbol ? ` (${g.symbol})` : ""}`, html, triggerEl);
    const body = document.getElementById("drawer-body");
    const pBtn = body.querySelector("[data-gdrawer-prot]");
    if (pBtn) pBtn.addEventListener("click", () => {
      closeDrawer();
      openProteinsFor(g.refseq, pBtn.getAttribute("data-gdrawer-prot"), true);
    });
    const iBtn = body.querySelector("[data-gdrawer-iso]");
    if (iBtn) iBtn.addEventListener("click", () => {
      closeDrawer();
      openProteinsFor(g.refseq, iBtn.getAttribute("data-gdrawer-iso"), false);
    });
    const gcaBtn = body.querySelector("[data-gdrawer-gca]");
    if (gcaBtn) gcaBtn.addEventListener("click", () => {
      if (coreRef) { openRefDrawer(coreRef, gcaBtn); return; }
      const rep = state.speciesRows.find((x) => x.acc === pairedGca);
      if (rep) { openCatalogDrawer(rep, gcaBtn); return; }
      window.open(ncbiAssemblyUrl(pairedGca), "_blank", "noopener,noreferrer");
    });
  }

  function openProteinDrawer(p, triggerEl) {
    const a = state.refseqByAcc.get(p.refseq);
    const pairedGca = a?.matched_genomes_tsv_accession || a?.paired_genbank_accession || "";
    const coreRef = pairedGca ? state.refByAcc.get(pairedGca) : null;
    const oeBridge = coreRef?.tier2_bridges?.openeffectors?.url || "";
    const goList = p.go_ids ? p.go_ids.split("|").filter(Boolean) : [];
    const goHtml = goList.length
      ? `<div class="go-chip-list">${goList.map((id) => `<a class="go-chip" href="${esc(quickGoUrl(id))}" target="_blank" rel="noopener noreferrer">${esc(id)}</a>`).join("")}</div>`
      : `<p style="font-size:0.84rem;color:var(--color-muted);">No RefSeq GO terms assigned in GAF.</p>`;
    const html = `
      <div class="drawer-section"><div class="badge-stack">
        <span class="badge badge-go">RefSeq</span>
        <span class="badge badge-order">${esc(p.phylum)}</span>
        ${p.order ? `<span class="badge badge-order">${esc(p.order)}</span>` : ""}
        ${p.is_effector ? `<span class="badge badge-effector">effector-annotated</span>` : ""}
        ${p.is_hypothetical ? `<span class="badge badge-placeholder">hypothetical / uncharacterized</span>` : ""}
        ${p.partial ? `<span class="badge badge-placeholder">partial</span>` : ""}
      </div></div>
      <div class="drawer-section"><h3>Amino acid sequence (FASTA)</h3>
        <div class="fasta-actions">
          <button type="button" class="btn btn--primary btn--sm" id="pdrawer-copy-fasta" disabled>Copy FASTA</button>
          <button type="button" class="btn btn--secondary btn--sm" id="pdrawer-copy-seq" disabled>Copy sequence</button>
          <button type="button" class="btn btn--secondary btn--sm" id="pdrawer-dl-fasta" disabled>Download .faa</button>
        </div>
        <pre class="fasta-box" id="pdrawer-fasta-box">Loading sequence from ${esc(p.refseq)} protein FASTA...</pre>
      </div>
      <div class="drawer-section"><h3>Properties &amp; checksum</h3>
        <dl class="kv-list">
          <dt>Product</dt><dd>${esc(p.product || "—")}</dd>
          <dt>Species</dt><dd><span class="italic">${esc(p.species)}</span>${p.strain ? ` (${esc(p.strain)})` : ""}</dd>
          <dt>Length / MW</dt><dd class="mono">${p.length_aa.toLocaleString()} aa · ${p.mw_kda.toFixed(2)} kDa</dd>
          <dt>SHA-256</dt><dd class="mono" style="font-size:0.75rem;word-break:break-all;">${esc(p.sha256)} <button type="button" class="sha-chip" id="pdrawer-copy-sha">Copy</button></dd>
        </dl>
        <p style="font-size:0.76rem;color:var(--color-muted);margin-top:6px;">${esc(state.data?.refseq?.checksum_spec || "SHA-256 of uppercase amino acid sequence without whitespace or trailing '*'.")}</p>
      </div>
      <div class="drawer-section"><h3>Identifiers &amp; links</h3>
        <dl class="kv-list">
          <dt>NCBI Protein</dt><dd class="mono"><a href="${esc(ncbiProteinUrl(p.protein_acc))}" target="_blank" rel="noopener noreferrer">${esc(p.protein_acc)}</a> · <a href="${esc(ncbiIpgUrl(p.protein_acc))}" target="_blank" rel="noopener noreferrer">IPG</a></dd>
          <dt>Transcript</dt><dd class="mono">${p.rna_acc ? `<a href="https://www.ncbi.nlm.nih.gov/nuccore/${esc(p.rna_acc)}" target="_blank" rel="noopener noreferrer">${esc(p.rna_acc)}</a>` : "—"}</dd>
          <dt>Locus / GeneID</dt><dd class="mono">${p.locus_tag ? `<button type="button" class="inline-link-btn mono" id="pdrawer-to-gene">${esc(p.locus_tag)}</button>` : "—"} · <a href="${esc(ncbiGeneUrl(p.gene_id))}" target="_blank" rel="noopener noreferrer">GeneID:${esc(p.gene_id || "—")}</a></dd>
          <dt>RefSeq assembly</dt><dd class="mono"><a href="${esc(ncbiRefseqAssemblyUrl(p.refseq))}" target="_blank" rel="noopener noreferrer">${esc(p.refseq)}</a>${a?.ftp_files?.["cds_from_genomic.fna.gz"] ? ` · <a href="${esc(safeExternalUrl(a.ftp_files["cds_from_genomic.fna.gz"].url))}" target="_blank" rel="noopener noreferrer">CDS FASTA</a>` : ""}</dd>
        </dl>
        ${oeBridge ? `<div class="drawer-actions-row"><a class="btn btn--secondary btn--sm" href="${esc(safeExternalUrl(oeBridge))}" target="_blank" rel="noopener noreferrer">OpenEffectors</a></div>` : ""}
      </div>
      <div class="drawer-section"><h3>Gene Ontology (${goList.length})</h3>${goHtml}</div>
    `;
    openDrawer("RefSeq protein record", p.protein_acc, html, triggerEl);

    const copyShaBtn = document.getElementById("pdrawer-copy-sha");
    if (copyShaBtn) copyShaBtn.addEventListener("click", () => copyText(p.sha256, copyShaBtn, "Copied!"));
    const toGeneBtn = document.getElementById("pdrawer-to-gene");
    if (toGeneBtn) toGeneBtn.addEventListener("click", () => {
      closeDrawer();
      openGenesFor(p.refseq, p.locus_tag);
    });

    const box = document.getElementById("pdrawer-fasta-box");
    const copyFastaBtn = document.getElementById("pdrawer-copy-fasta");
    const copySeqBtn = document.getElementById("pdrawer-copy-seq");
    const dlBtn = document.getElementById("pdrawer-dl-fasta");

    ensureSeqMapLoaded(p.refseq)
      .then((map) => {
        if (document.getElementById("pdrawer-fasta-box") !== box) return;
        const entry = map.get(p.protein_acc);
        if (!entry) {
          box.textContent = `Sequence for ${p.protein_acc} was not found inside ${p.refseq}.faa.gz.`;
          return;
        }
        const fastaStr = `>${entry.header}\n${wrapFasta(entry.seq, 60)}\n`;
        box.textContent = fastaStr;
        copyFastaBtn.disabled = false;
        copySeqBtn.disabled = false;
        dlBtn.disabled = false;
        copyFastaBtn.addEventListener("click", () => copyText(fastaStr, copyFastaBtn, "Copied FASTA"));
        copySeqBtn.addEventListener("click", () => copyText(entry.seq, copySeqBtn, "Copied seq"));
        dlBtn.addEventListener("click", () => {
          const blob = new Blob([fastaStr], { type: "text/plain;charset=utf-8" });
          const link = document.createElement("a");
          link.href = URL.createObjectURL(blob);
          link.download = `${p.protein_acc}.faa`;
          link.click();
          setTimeout(() => URL.revokeObjectURL(link.href), 1000);
        });
      })
      .catch((err) => {
        if (document.getElementById("pdrawer-fasta-box") === box) {
          box.textContent = `Could not load sequence (${err.message}).`;
        }
      });
  }

  function openGenesFor(refseqAcc, query) {
    state.view = "genes";
    state.genesScope = refseqAcc;
    state.genesQuery = query || "";
    state.genesBiotype = "all";
    state.genesStrand = "all";
    state.genesGoOnly = false;
    state.genesSymbolOnly = false;
    state.genesPage = 1;
    renderViews();
    syncUrlParams();
    ensureGenesLoaded(refseqAcc);
    window.scrollTo({ top: 0, behavior: "instant" });
  }

  function openProteinsFor(refseqAcc, query, autoOpenExact = false) {
    state.view = "proteins";
    state.proteinsScope = refseqAcc;
    state.proteinsQuery = query || "";
    state.checksumFilter = "";
    state.proteinsClass = "all";
    state.proteinsLen = "all";
    state.proteinsGoOnly = false;
    state.proteinsPage = 1;
    renderViews();
    syncUrlParams();
    ensureProteinsLoaded(refseqAcc).then(() => {
      if (autoOpenExact && query) {
        const hit = getLoadedProteins(refseqAcc).find((p) => p.protein_acc === query);
        if (hit) openProteinDrawer(hit, null);
      }
    });
    window.scrollTo({ top: 0, behavior: "instant" });
  }

  function exportFilteredGenesTsv() {
    const cols = ["refseq", "species", "strain", "phylum", "order", "gene_id", "locus_tag", "symbol", "biotype", "chrom", "genomic_acc", "start", "end", "strand", "length_bp", "exons", "name", "rna_acc", "protein_acc", "isoforms", "go_count", "go_ids", "partial"];
    const clean = (v) => String(v ?? "").replace(/[\t\r\n]+/g, " ");
    const lines = [cols.join("\t")].concat(state.genesFiltered.map((r) => cols.map((k) => clean(r[k])).join("\t")));
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `openfungi_refseq_genes_${state.genesScope}_${state.genesFiltered.length}.tsv`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  function exportFilteredProteinsTsv() {
    const cols = ["refseq", "species", "strain", "phylum", "order", "protein_acc", "rna_acc", "gene_id", "locus_tag", "length_aa", "mw_kda", "sha256", "product", "is_hypothetical", "is_effector", "go_count", "go_ids", "partial"];
    const clean = (v) => String(v ?? "").replace(/[\t\r\n]+/g, " ");
    const lines = [cols.join("\t")].concat(state.proteinsFiltered.map((r) => cols.map((k) => clean(r[k])).join("\t")));
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `openfungi_refseq_proteins_${state.proteinsScope}_${state.proteinsFiltered.length}.tsv`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }

  async function exportFilteredProteinsFasta() {
    const subset = state.proteinsFiltered.slice(0, 5000);
    if (!subset.length) return;
    const btn = document.getElementById("proteins-export-faa-btn");
    const orig = btn.textContent;
    btn.disabled = true;
    btn.textContent = "Building FASTA...";
    try {
      const gcfs = [...new Set(subset.map((p) => p.refseq))];
      await Promise.all(gcfs.map((gcf) => ensureSeqMapLoaded(gcf)));
      const chunks = [];
      for (const p of subset) {
        const entry = state.seqCache.get(p.refseq)?.get(p.protein_acc);
        if (entry) chunks.push(`>${entry.header}\n${wrapFasta(entry.seq, 60)}\n`);
      }
      const blob = new Blob(chunks, { type: "text/plain;charset=utf-8" });
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = `openfungi_refseq_proteins_${state.proteinsScope}_${chunks.length}.faa`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    } catch (err) {
      renderProteinsStatus(`Could not build FASTA export: ${err.message}`, true);
    } finally {
      btn.textContent = orig;
      btn.disabled = false;
    }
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
        const v = el.getAttribute("data-open-view");
        state.view = v;
        renderViews();
        syncUrlParams();
        if (v === "genes") ensureGenesLoaded(state.genesScope);
        if (v === "proteins") ensureProteinsLoaded(state.proteinsScope);
        window.scrollTo({ top: 0, behavior: "instant" });
      });
    });

    document.querySelectorAll(".nav-tab").forEach((btn) => {
      btn.addEventListener("click", () => {
        const v = btn.getAttribute("data-view");
        state.view = v;
        renderViews();
        syncUrlParams();
        if (v === "genes") ensureGenesLoaded(state.genesScope);
        if (v === "proteins") ensureProteinsLoaded(state.proteinsScope);
        window.scrollTo({ top: 0, behavior: "instant" });
      });
      btn.addEventListener("keydown", (evt) => {
        const tabs = Array.from(document.querySelectorAll(".nav-tab"));
        const idx = tabs.indexOf(btn);
        let nextIdx = -1;
        if (evt.key === "ArrowRight") nextIdx = (idx + 1) % tabs.length;
        if (evt.key === "ArrowLeft") nextIdx = (idx - 1 + tabs.length) % tabs.length;
        if (nextIdx >= 0) {
          evt.preventDefault();
          tabs[nextIdx].focus();
          const v = tabs[nextIdx].getAttribute("data-view");
          state.view = v;
          renderViews();
          syncUrlParams();
          if (v === "genes") ensureGenesLoaded(state.genesScope);
          if (v === "proteins") ensureProteinsLoaded(state.proteinsScope);
        }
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

    // Genes tab controls
    let genesDebounce = null;
    const genesSearch = document.getElementById("genes-search");
    genesSearch.addEventListener("input", () => {
      state.genesQuery = genesSearch.value;
      state.genesPage = 1;
      clearTimeout(genesDebounce);
      genesDebounce = setTimeout(() => { renderGenesView(); syncUrlParams(); }, 90);
    });
    document.getElementById("genes-search-clear").addEventListener("click", () => {
      state.genesQuery = "";
      state.genesPage = 1;
      genesSearch.focus();
      renderGenesView();
      syncUrlParams();
    });
    document.getElementById("genes-reset-filters").addEventListener("click", () => {
      state.genesQuery = "";
      state.genesBiotype = "all";
      state.genesStrand = "all";
      state.genesSort = "locus";
      state.genesGoOnly = false;
      state.genesSymbolOnly = false;
      state.genesPage = 1;
      renderGenesView();
      syncUrlParams();
    });
    document.getElementById("genes-load-all-btn").addEventListener("click", () => {
      state.genesScope = "all";
      state.genesPage = 1;
      syncUrlParams();
      ensureGenesLoaded("all");
    });
    document.getElementById("genes-export-tsv-btn").addEventListener("click", exportFilteredGenesTsv);
    document.getElementById("genes-biotype-filter").addEventListener("change", (e) => { state.genesBiotype = e.target.value; state.genesPage = 1; renderGenesView(); syncUrlParams(); });
    document.getElementById("genes-strand-filter").addEventListener("change", (e) => { state.genesStrand = e.target.value; state.genesPage = 1; renderGenesView(); });
    document.getElementById("genes-sort-select").addEventListener("change", (e) => { state.genesSort = e.target.value; state.genesPage = 1; renderGenesView(); });
    document.getElementById("genes-toggle-go").addEventListener("change", (e) => { state.genesGoOnly = e.target.checked; state.genesPage = 1; renderGenesView(); });
    document.getElementById("genes-toggle-symbol").addEventListener("change", (e) => { state.genesSymbolOnly = e.target.checked; state.genesPage = 1; renderGenesView(); });
    document.getElementById("genes-page-size").addEventListener("change", (e) => { state.genesPageSize = Number(e.target.value) || 50; state.genesPage = 1; renderGenesView(); });
    document.getElementById("genes-page-prev").addEventListener("click", () => {
      if (state.genesPage > 1) { state.genesPage -= 1; renderGenesView(); document.getElementById("genes-table").scrollIntoView({ behavior: "smooth", block: "start" }); }
    });
    document.getElementById("genes-page-next").addEventListener("click", () => {
      const totalPages = Math.max(1, Math.ceil(state.genesFiltered.length / state.genesPageSize));
      if (state.genesPage < totalPages) { state.genesPage += 1; renderGenesView(); document.getElementById("genes-table").scrollIntoView({ behavior: "smooth", block: "start" }); }
    });
    document.querySelectorAll("[data-genes-q], [data-genes-biotype]").forEach((chip) => {
      chip.addEventListener("click", () => {
        const asm = chip.getAttribute("data-genes-asm");
        if (asm) state.genesScope = asm;
        if (chip.hasAttribute("data-genes-biotype")) {
          state.genesQuery = "";
          state.genesBiotype = chip.getAttribute("data-genes-biotype") || "all";
        } else {
          state.genesBiotype = "all";
          state.genesQuery = chip.getAttribute("data-genes-q") || "";
        }
        state.genesPage = 1;
        syncUrlParams();
        ensureGenesLoaded(state.genesScope);
      });
    });

    // Proteins tab controls
    let protsDebounce = null;
    const protsSearch = document.getElementById("proteins-search");
    protsSearch.addEventListener("input", () => {
      state.proteinsQuery = protsSearch.value;
      state.proteinsPage = 1;
      clearTimeout(protsDebounce);
      protsDebounce = setTimeout(() => { renderProteinsView(); syncUrlParams(); }, 90);
    });
    document.getElementById("proteins-search-clear").addEventListener("click", () => {
      state.proteinsQuery = "";
      state.proteinsPage = 1;
      protsSearch.focus();
      renderProteinsView();
      syncUrlParams();
    });
    document.getElementById("proteins-reset-filters").addEventListener("click", () => {
      state.proteinsQuery = "";
      state.checksumFilter = "";
      state.proteinsClass = "all";
      state.proteinsLen = "all";
      state.proteinsSort = "acc";
      state.proteinsGoOnly = false;
      state.proteinsPage = 1;
      renderProteinsView();
      syncUrlParams();
    });
    document.getElementById("proteins-load-all-btn").addEventListener("click", () => {
      state.proteinsScope = "all";
      state.proteinsPage = 1;
      syncUrlParams();
      ensureProteinsLoaded("all");
    });
    document.getElementById("proteins-export-tsv-btn").addEventListener("click", exportFilteredProteinsTsv);
    document.getElementById("proteins-export-faa-btn").addEventListener("click", exportFilteredProteinsFasta);
    document.getElementById("proteins-class-filter").addEventListener("change", (e) => { state.proteinsClass = e.target.value; state.proteinsPage = 1; renderProteinsView(); });
    document.getElementById("proteins-len-filter").addEventListener("change", (e) => { state.proteinsLen = e.target.value; state.proteinsPage = 1; renderProteinsView(); });
    document.getElementById("proteins-sort-select").addEventListener("change", (e) => { state.proteinsSort = e.target.value; state.proteinsPage = 1; renderProteinsView(); });
    document.getElementById("proteins-toggle-go").addEventListener("change", (e) => { state.proteinsGoOnly = e.target.checked; state.proteinsPage = 1; renderProteinsView(); });
    document.getElementById("proteins-page-size").addEventListener("change", (e) => { state.proteinsPageSize = Number(e.target.value) || 50; state.proteinsPage = 1; renderProteinsView(); });
    document.getElementById("proteins-page-prev").addEventListener("click", () => {
      if (state.proteinsPage > 1) { state.proteinsPage -= 1; renderProteinsView(); document.getElementById("proteins-table").scrollIntoView({ behavior: "smooth", block: "start" }); }
    });
    document.getElementById("proteins-page-next").addEventListener("click", () => {
      const totalPages = Math.max(1, Math.ceil(state.proteinsFiltered.length / state.proteinsPageSize));
      if (state.proteinsPage < totalPages) { state.proteinsPage += 1; renderProteinsView(); document.getElementById("proteins-table").scrollIntoView({ behavior: "smooth", block: "start" }); }
    });
    document.querySelectorAll("[data-prots-q]").forEach((chip) => {
      chip.addEventListener("click", () => {
        const asm = chip.getAttribute("data-prots-asm");
        if (asm) state.proteinsScope = asm;
        state.proteinsQuery = chip.getAttribute("data-prots-q") || "";
        state.checksumFilter = "";
        state.proteinsPage = 1;
        syncUrlParams();
        ensureProteinsLoaded(state.proteinsScope);
      });
    });

    document.addEventListener("keydown", (evt) => {
      if (evt.key === "Escape" && !document.getElementById("detail-drawer").hidden) {
        closeDrawer();
      } else if (
        evt.key === "/" &&
        ["genomes", "genes", "proteins"].includes(state.view) &&
        document.getElementById("detail-drawer").hidden &&
        !["INPUT", "TEXTAREA", "SELECT"].includes(document.activeElement?.tagName)
      ) {
        evt.preventDefault();
        if (state.view === "genes") genesSearch.focus();
        else if (state.view === "proteins") protsSearch.focus();
        else searchInput.focus();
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
      state.refseqByAcc = new Map((data.refseq?.assemblies || []).map((a) => [a.refseq_accession, a]));
      state.refseqByMatch = new Map();
      for (const a of data.refseq?.assemblies || []) {
        if (a.matched_genomes_tsv_accession) state.refseqByMatch.set(a.matched_genomes_tsv_accession, a);
        if (a.paired_genbank_accession) state.refseqByMatch.set(a.paired_genbank_accession, a);
        if (a.refseq_accession) state.refseqByMatch.set(a.refseq_accession, a);
      }
      if (!state.refseqByAcc.has(state.genesScope) && state.genesScope !== "all") {
        state.genesScope = (data.refseq?.assemblies || [])[0]?.refseq_accession || "all";
      }
      if (!state.refseqByAcc.has(state.proteinsScope) && state.proteinsScope !== "all") {
        state.proteinsScope = (data.refseq?.assemblies || [])[0]?.refseq_accession || "all";
      }
      state.expandedNodes = new Set(BACKBONE_EXPAND);
      renderHeaderFooter();
      populateFacetDropdowns();
      populateGenesBiotypes();
      wireEvents();
      renderAll();
      renderGenesView();
      renderProteinsView();
      if (state.view === "genes") ensureGenesLoaded(state.genesScope);
      if (state.view === "proteins") ensureProteinsLoaded(state.proteinsScope);
    } catch (err) {
      const box = document.getElementById("load-error");
      box.hidden = false;
      box.textContent = `Could not load portal data (${err.message}). Run "python3 scripts/build_site.py" and serve locally with "python3 -m http.server 8766 -d site".`;
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
