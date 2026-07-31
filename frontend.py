"""Embedded single-page frontend for the Protein Mutation Visualizer.

Kept as one module-level string so FastAPI can serve it directly without a
template engine. Extracted from main.py to separate the UI from the API and
analysis/data logic."""

INDEX_HTML = """
<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MutationViz 3D &mdash; Cancer Mutation Structure Explorer</title>
<script src="https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.37/dist/ngl.js"></script>
<style>
/* Default: a refined, professional slate/steel dark theme. */
:root {
  --bg:#171c24; --panel:#1f2630; --panel2:#28313d; --border:#33404e;
  --text:#eaeff5; --muted:#9aa7b5; --accent:#3fb6c2; --accent2:#8a7cf0;
  --accent-ink:#04222a; --hot:#e5666b; --warn:#e0a53a; --ok:#48b98a;
  --viewer-bg:#0b0f16;
}
/* Alternate: the deeper near-black "dark mode" (toggle in Actions). */
body.theme-dark {
  --bg:#0d1117; --panel:#161b22; --panel2:#1c2330; --border:#2b3441;
  --text:#e6edf3; --muted:#8b98a5; --accent:#39d0d8; --accent2:#a371f7;
  --accent-ink:#03222b; --hot:#ff5c5c; --warn:#f0b429; --ok:#4ac97e;
  --viewer-bg:#05070a;
}
* { box-sizing:border-box; }
body {
  margin:0; background:var(--bg); color:var(--text);
  font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
  height:100vh; overflow:hidden;
}
.mono { font-family:"SF Mono",ui-monospace,"Cascadia Code",Menlo,Consolas,monospace; }
button { font-family:inherit; }
/* Keyboard accessibility: a clear, consistent focus ring on all interactive
   elements (previously only the search box had any focus styling). */
a:focus-visible, button:focus-visible, input:focus-visible {
  outline:2px solid var(--accent); outline-offset:2px; border-radius:6px;
}

/* ---------- Top bar ---------- */
.topbar {
  display:flex; align-items:center; gap:16px; height:56px; padding:0 16px;
  background:linear-gradient(90deg,#111722,#161b22); border-bottom:1px solid var(--border);
}
.brand { display:flex; align-items:center; gap:10px; font-weight:700; letter-spacing:0.3px; }
.brand .logo {
  width:30px; height:30px; border-radius:7px;
  background:linear-gradient(135deg,var(--accent),var(--accent2));
  display:flex; align-items:center; justify-content:center; font-size:16px;
}
.brand small { display:block; font-size:10px; letter-spacing:1.5px; color:var(--muted); font-weight:600; text-transform:uppercase; }
.search { display:flex; align-items:center; gap:6px; flex:0 0 auto; }
.search input {
  background:var(--panel2); border:1px solid var(--border); color:var(--text);
  padding:8px 12px; border-radius:7px; font-size:14px; width:230px; outline:none;
}
.search input:focus { border-color:var(--accent); }
.search .load {
  background:var(--accent); color:var(--accent-ink); border:none; padding:8px 16px;
  border-radius:7px; font-weight:700; cursor:pointer; font-size:12px; letter-spacing:0.5px;
}
.search .load:hover { filter:brightness(1.1); }
.examples { display:flex; gap:6px; }
.chip {
  background:var(--panel2); border:1px solid var(--border); color:var(--muted);
  padding:5px 10px; border-radius:6px; cursor:pointer; font-size:12px; font-weight:600;
}
.chip:hover { color:var(--text); border-color:var(--accent); }
.status { margin-left:auto; display:flex; align-items:center; gap:8px; font-size:12px; color:var(--muted); }
.ghlink {
  display:flex; align-items:center; gap:6px; text-decoration:none;
  background:var(--panel2); border:1px solid var(--border); color:var(--muted);
  padding:6px 11px; border-radius:7px; font-size:12px; font-weight:600;
}
.ghlink:hover { color:var(--text); border-color:var(--accent); }
.ghlink svg { width:15px; height:15px; fill:currentColor; }
.dot { width:9px; height:9px; border-radius:50%; background:var(--muted); }
.dot.ok { background:var(--ok); box-shadow:0 0 8px var(--ok); }
.dot.busy { background:var(--warn); box-shadow:0 0 8px var(--warn); }
.dot.err { background:var(--hot); box-shadow:0 0 8px var(--hot); }

/* ---------- Layout ---------- */
.layout { display:grid; grid-template-columns:240px 1fr 46%; height:calc(100vh - 56px); }
.col { overflow-y:auto; height:100%; }
.col::-webkit-scrollbar { width:9px; }
.col::-webkit-scrollbar-thumb { background:#2b3441; border-radius:5px; }
.sidebar { background:var(--panel); border-right:1px solid var(--border); padding:14px; }
.center { background:var(--bg); border-right:1px solid var(--border); }
.viewer-col { position:relative; background:var(--viewer-bg); display:flex; flex-direction:column; }

.grp { margin-bottom:18px; }
.grp-title { font-size:10px; letter-spacing:1.5px; text-transform:uppercase; color:var(--muted); margin-bottom:8px; font-weight:700; }
.btn-grid { display:grid; grid-template-columns:1fr 1fr; gap:6px; }
.opt {
  background:var(--panel2); border:1px solid var(--border); color:var(--text);
  padding:8px 6px; border-radius:6px; cursor:pointer; font-size:12px; text-align:center;
}
.opt:hover { border-color:var(--accent); }
.opt.active { background:var(--accent); color:var(--accent-ink); border-color:var(--accent); font-weight:700; }
.act {
  display:block; width:100%; margin-bottom:6px; text-align:left;
  background:var(--panel2); border:1px solid var(--border); color:var(--text);
  padding:8px 10px; border-radius:6px; cursor:pointer; font-size:12px;
}
.act:hover { border-color:var(--accent); }
.act.active { border-color:var(--accent2); color:#fff; }

.stats { display:grid; grid-template-columns:1fr 1fr; gap:8px; }
.stat { background:var(--panel2); border:1px solid var(--border); border-radius:7px; padding:8px 10px; }
.stat .v { font-size:18px; font-weight:700; color:var(--accent); }
.stat .k { font-size:10px; letter-spacing:1px; text-transform:uppercase; color:var(--muted); }

/* ---------- Tabs ---------- */
.tabs { display:flex; gap:2px; padding:10px 14px 0; border-bottom:1px solid var(--border); position:sticky; top:0; background:var(--bg); z-index:5; flex-wrap:wrap; }
.tab {
  background:none; border:none; color:var(--muted); padding:8px 12px; cursor:pointer;
  font-size:12px; font-weight:600; border-bottom:2px solid transparent;
}
.tab:hover { color:var(--text); }
.tab.active { color:var(--accent); border-bottom-color:var(--accent); }
.tab-body { padding:16px; display:none; }
.tab-body.active { display:block; }

.row { display:flex; padding:7px 0; border-bottom:1px solid var(--border); font-size:13px; }
.row .k { width:130px; color:var(--muted); flex:0 0 130px; }
.row .val { flex:1; color:var(--text); word-break:break-word; }
.card-title { font-size:12px; letter-spacing:1px; text-transform:uppercase; color:var(--accent); margin:18px 0 8px; font-weight:700; }
.note { font-size:12px; color:var(--muted); line-height:1.5; }
.tagrow { display:flex; flex-wrap:wrap; gap:6px; }
.tag { background:var(--panel2); border:1px solid var(--border); color:var(--muted); padding:3px 8px; border-radius:12px; font-size:11px; }
.warnbox { background:rgba(240,180,41,0.12); border:1px solid var(--warn); color:#f7d774; padding:10px; border-radius:7px; font-size:12px; margin-top:10px; }

/* confidence bins bar */
.confbar { display:flex; height:22px; border-radius:5px; overflow:hidden; margin:6px 0; }
.confbar span { display:block; }
.legend { display:flex; gap:14px; flex-wrap:wrap; font-size:11px; color:var(--muted); }
.legend i { display:inline-block; width:10px; height:10px; border-radius:2px; margin-right:4px; vertical-align:middle; }

/* mutations */
.mutation { cursor:pointer; padding:10px; border:1px solid var(--border); border-radius:7px; margin-bottom:6px; background:var(--panel); }
.mutation:hover { border-color:var(--accent); }
.mutation.in-pocket { border-left:3px solid var(--accent2); }
.mutation .name { font-weight:700; font-size:14px; }
.mutation .details { font-size:12px; color:var(--muted); margin-top:4px; line-height:1.5; }
.mutation .conf { display:inline-block; padding:2px 7px; border-radius:4px; font-size:11px; margin-left:6px; }
.conf-high { background:rgba(74,201,126,0.18); color:var(--ok); }
.conf-med { background:rgba(240,180,41,0.18); color:var(--warn); }
.conf-low { background:rgba(255,92,92,0.18); color:var(--hot); }
.map-badge { display:inline-block; padding:2px 6px; border-radius:4px; font-size:10px; margin-left:6px; vertical-align:middle; }
.map-remap { background:rgba(57,208,216,0.18); color:var(--accent); }
.map-unmapped { background:rgba(255,92,92,0.18); color:var(--hot); }
.map-unver { background:var(--panel2); color:var(--muted); }

/* pockets */
#pocketResults { margin:12px 0; font-size:13px; }
.pocket-verdict { padding:11px; border-radius:7px; margin-bottom:10px; line-height:1.5; font-size:13px; border:1px solid var(--border); }
.pocket-verdict.found { background:rgba(163,113,247,0.12); border-color:var(--accent2); color:#d7c6f7; }
.pocket-verdict.none { background:rgba(57,208,216,0.10); border-color:var(--accent); color:#aee9ec; }
.pocket-verdict.warn { background:rgba(240,180,41,0.12); border-color:var(--warn); color:#f7d774; }
.pocket-card { background:var(--panel); border:1px solid var(--border); border-radius:7px; padding:10px; margin-bottom:8px; font-size:12px; line-height:1.6; }
.pocket-card .pk-title { font-weight:700; color:var(--accent2); margin-bottom:3px; }
.spinner { font-size:13px; color:var(--accent); }
.inline-btn { background:var(--panel2); border:1px solid var(--border); color:var(--text); padding:5px 10px; border-radius:6px; cursor:pointer; font-size:12px; }
.inline-btn:hover { border-color:var(--accent); }
.primary { background:var(--accent2); color:#fff; border:none; padding:9px 14px; border-radius:7px; cursor:pointer; font-weight:700; font-size:13px; }
.primary:hover { filter:brightness(1.1); }
.primary:disabled { opacity:0.5; cursor:not-allowed; }
input.num { background:var(--panel2); border:1px solid var(--border); color:var(--text); border-radius:6px; padding:6px; width:56px; }

/* downloads */
.download-grid { display:grid; grid-template-columns:1fr 1fr; gap:8px; }
.download-grid button { background:var(--panel2); border:1px solid var(--border); color:var(--text); padding:10px; border-radius:7px; cursor:pointer; font-size:12px; text-align:left; }
.download-grid button:hover { border-color:var(--accent); }
.download-grid button.bundle { background:rgba(163,113,247,0.15); border-color:var(--accent2); color:#d7c6f7; font-weight:700; }

/* publications */
.pub { padding:10px 0; border-bottom:1px solid var(--border); font-size:12px; }
.pub .t { color:var(--text); font-weight:600; line-height:1.4; }
.pub .m { color:var(--muted); margin-top:3px; }
.pub a { color:var(--accent); text-decoration:none; }
.pub a:hover { text-decoration:underline; }

/* viewer overlay + sequence */
#viewport { width:100%; flex:1 1 auto; min-height:0; }
.viewer-title {
  position:absolute; top:12px; left:14px; z-index:6; pointer-events:none;
  background:rgba(5,7,10,0.6); border:1px solid var(--border); border-radius:8px; padding:8px 12px;
}
.viewer-title .g { font-size:18px; font-weight:700; }
.viewer-title .s { font-size:11px; color:var(--muted); }
.fs-float {
  position:absolute; top:12px; right:14px; z-index:6;
  background:rgba(5,7,10,0.6); border:1px solid var(--border); color:var(--text);
  width:34px; height:34px; border-radius:8px; cursor:pointer; font-size:16px; line-height:1;
}
.fs-float:hover { border-color:var(--accent); color:var(--accent); }
/* When the viewer column is fullscreen, let the viewport fill it. */
#viewerCol:fullscreen { width:100vw; height:100vh; }
#viewerCol:-webkit-full-screen { width:100vw; height:100vh; }
.seq-panel { flex:0 0 32%; border-top:1px solid var(--border); background:var(--panel); display:flex; flex-direction:column; min-height:0; }
.seq-head { display:flex; align-items:center; justify-content:space-between; gap:8px; padding:8px 12px; border-bottom:1px solid var(--border); font-size:11px; letter-spacing:1px; text-transform:uppercase; color:var(--muted); }
.seq-head .seq-actions { display:flex; align-items:center; gap:6px; }
.seq-toggle { background:var(--panel2); border:1px solid var(--border); color:var(--muted); width:28px; height:26px; border-radius:6px; cursor:pointer; font-size:14px; line-height:1; }
.seq-toggle:hover { color:var(--text); border-color:var(--accent); }
.seq-body { flex:1; overflow:auto; padding:10px 12px; font-family:"SF Mono",ui-monospace,Menlo,Consolas,monospace; font-size:12px; line-height:1.9; letter-spacing:1px; word-break:break-all; }
.seq-mut { background:var(--hot); color:#fff; border-radius:2px; cursor:pointer; padding:0 1px; }
.seq-pocket { outline:2px solid var(--accent2); border-radius:2px; }
.seq-legend { font-size:10px; color:var(--muted); padding:4px 12px; }
/* Collapsed: the sequence panel shrinks to just its header, giving the height
   back to the 3D viewer. */
.viewer-col.seq-min .seq-panel { flex:0 0 auto; }
.viewer-col.seq-min .seq-body, .viewer-col.seq-min .seq-legend { display:none; }
.empty { color:var(--muted); font-size:13px; padding:20px; text-align:center; }

/* ---------- Responsive: stack the three columns on tablets/phones ---------- */
@media (max-width: 860px) {
  body { height:auto; overflow-y:auto; }
  .topbar { height:auto; flex-wrap:wrap; padding:10px 12px; gap:10px 12px; }
  .search { flex:1 1 100%; order:5; }
  .search input { flex:1 1 auto; width:auto; }
  .examples { order:6; width:100%; flex-wrap:wrap; }
  .layout { grid-template-columns:1fr; height:auto; }
  .col { height:auto; overflow:visible; }
  .sidebar { border-right:none; border-bottom:1px solid var(--border); }
  .center { border-right:none; border-bottom:1px solid var(--border); }
  .tabs { position:static; }
  /* Give the viewer a real height so the flex viewport/sequence still size. */
  .viewer-col { height:78vh; }
  .btn-grid { grid-template-columns:repeat(3,1fr); }
}
@media (max-width: 520px) {
  .btn-grid { grid-template-columns:1fr 1fr; }
  .download-grid, .stats { grid-template-columns:1fr; }
  .row { flex-wrap:wrap; }
  .row .k { flex:0 0 100px; width:100px; }
  .viewer-col { height:70vh; }
}
</style>
</head>
<body>
<div class="topbar">
  <div class="brand">
    <div class="logo">&#129516;</div>
    <div>MutationViz 3D<small>Cancer Mutation Structure Explorer</small></div>
  </div>
  <div class="search">
    <input id="gene" value="TP53" placeholder="Gene symbol (e.g. TP53, KRAS)"
           onkeydown="if(event.key==='Enter')loadGene()">
    <button class="load" onclick="loadGene()">LOAD</button>
  </div>
  <div class="examples" id="examples"></div>
  <div class="status"><span class="dot" id="statusDot"></span><span id="statusText">Ready</span></div>
  <a class="ghlink" href="https://github.com/VineethChandrapu/protein-viz" target="_blank" rel="noopener noreferrer" title="View source code on GitHub">
    <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.01 8.01 0 0 0 16 8c0-4.42-3.58-8-8-8Z"/></svg>
    Source
  </a>
</div>

<div class="layout">
  <!-- LEFT: controls -->
  <div class="col sidebar">
    <div class="grp">
      <div class="grp-title">Render Style</div>
      <div class="btn-grid" id="styleGrid"></div>
    </div>
    <div class="grp">
      <div class="grp-title">Color Scheme</div>
      <div class="btn-grid" id="colorGrid"></div>
    </div>
    <div class="grp">
      <div class="grp-title">Actions</div>
      <button class="act" onclick="resetView()">Reset View</button>
      <button class="act" id="spinBtn" onclick="toggleSpin()">Start Auto-Spin</button>
      <button class="act" id="surfaceBtn" onclick="toggleSurface()">Show Reachable Surface</button>
      <button class="act" onclick="toggleBackground()">Toggle Viewer Background</button>
      <button class="act" id="themeBtn" onclick="toggleTheme()">Switch to Dark Mode</button>
      <button class="act" id="fsBtn" onclick="toggleFullscreen()">Fullscreen Viewer</button>
      <button class="act" onclick="exportImage()">Export PNG</button>
    </div>
    <div class="grp">
      <div class="grp-title">Live Stats</div>
      <div class="stats">
        <div class="stat"><div class="v" id="statAtoms">-</div><div class="k">Atoms</div></div>
        <div class="stat"><div class="v" id="statResidues">-</div><div class="k">Residues</div></div>
        <div class="stat"><div class="v" id="statChains">-</div><div class="k">Chains</div></div>
        <div class="stat"><div class="v" id="statMutations">-</div><div class="k">Mutations</div></div>
      </div>
    </div>
  </div>

  <!-- CENTER: tabbed data -->
  <div class="col center">
    <div class="tabs" id="tabs">
      <button class="tab active" data-tab="overview" onclick="switchTab('overview')">Overview</button>
      <button class="tab" data-tab="biology" onclick="switchTab('biology')">Biology</button>
      <button class="tab" data-tab="structure" onclick="switchTab('structure')">Structure</button>
      <button class="tab" data-tab="mutations" onclick="switchTab('mutations')">Mutations</button>
      <button class="tab" data-tab="pockets" onclick="switchTab('pockets')">Pockets</button>
      <button class="tab" data-tab="publications" onclick="switchTab('publications')">Publications</button>
      <button class="tab" data-tab="downloads" onclick="switchTab('downloads')">Downloads</button>
    </div>

    <div class="tab-body active" id="tab-overview"><div class="empty">Loading&hellip;</div></div>
    <div class="tab-body" id="tab-biology"></div>
    <div class="tab-body" id="tab-structure"></div>

    <div class="tab-body" id="tab-mutations">
      <div id="mutSummary" class="note" style="margin-bottom:10px;"></div>
      <div id="mutations"></div>
    </div>

    <div class="tab-body" id="tab-pockets">
      <div class="card-title">Mutation Pocket Detection</div>
      <p class="note">Finds compact 3D clusters of recurrently-mutated residues and assigns a
      confidence via a prevalence-weighted Monte-Carlo permutation test. Not run automatically.</p>
      <div style="display:flex;align-items:center;gap:10px;margin:10px 0;">
        <button class="primary" id="pocketBtn" onclick="findPockets()">Find Mutation Pockets</button>
        <label class="note">Contact radius
          <input id="epsInput" class="num" type="number" value="10" min="4" max="25" step="1"> &#8491;</label>
      </div>
      <div id="pocketResults"></div>
      <div class="card-title" style="margin-top:22px;">Method Validation</div>
      <p class="note">Benchmarks pocket detection against independently-established cancer hotspots
      (cancerhotspots.org / 3dhotspots.org). Runs live over a driver-gene panel.</p>
      <button class="inline-btn" id="benchBtn" onclick="runBenchmark()">Run Hotspot Benchmark</button>
      <div id="benchResults" style="font-size:12px;margin-top:10px;"></div>
    </div>

    <div class="tab-body" id="tab-publications"></div>

    <div class="tab-body" id="tab-downloads">
      <div class="card-title">One-Click Data Downloads</div>
      <p class="note">Every consolidated artifact is individually downloadable.</p>
      <div class="download-grid" id="downloads">
        <button onclick="dl('structure_pdb')">Structure (PDB)</button>
        <button onclick="dl('sequence_fasta')">Sequence (FASTA)</button>
        <button onclick="dl('mutations_csv')">Mutations (CSV)</button>
        <button onclick="dl('domains_csv')">Domains (CSV)</button>
        <button onclick="dl('plddt_csv')">pLDDT (CSV)</button>
        <button onclick="dl('uniprot_json')">UniProt (JSON)</button>
        <button class="bundle" onclick="dl('bundle_json')">Full bundle (JSON)</button>
      </div>
    </div>
  </div>

  <!-- RIGHT: 3D viewer + sequence -->
  <div class="viewer-col" id="viewerCol">
    <div class="viewer-title">
      <div class="g" id="vTitle">&mdash;</div>
      <div class="s" id="vSub">Load a gene to begin</div>
    </div>
    <button class="fs-float" id="fsFloat" onclick="toggleFullscreen()" title="Toggle fullscreen" aria-label="Toggle fullscreen viewer">&#9974;</button>
    <div id="viewport"></div>
    <div class="seq-panel">
      <div class="seq-head">
        <span>Amino Acid Sequence</span>
        <div class="seq-actions">
          <button class="inline-btn" onclick="copyFasta()">Copy FASTA</button>
          <button class="seq-toggle" id="seqToggle" onclick="toggleSeq()" title="Minimize sequence panel" aria-label="Minimize sequence panel" aria-expanded="true">&#9662;</button>
        </div>
      </div>
      <div class="seq-body mono" id="seqBody"><div class="empty">&mdash;</div></div>
      <div class="seq-legend"><span class="seq-mut">&nbsp;A&nbsp;</span> mutated residue &bull;
        <span style="outline:2px solid var(--accent2);border-radius:2px;">&nbsp;A&nbsp;</span> in significant pocket &bull; click a residue to zoom</div>
    </div>
  </div>
</div>

<script>
let stage = new NGL.Stage("viewport", {backgroundColor: "#0b0f16", preserveDrawingBuffer: true});
let structureComp = null;
let currentData = null;
let showingSurface = false;
let spinning = false;
let darkBg = true;
let pocketPositions = [];
let currentStyle = "cartoon";
let currentColor = "chainid";

const POCKET_COLORS = ["#a371f7", "#39d0d8", "#f0b429", "#4ac97e", "#ff5c5c", "#ff8c00"];
const EXAMPLES = ["TP53", "KRAS", "EGFR", "BRAF", "PIK3CA", "PTEN"];
const STYLES = [
  {id:"cartoon", label:"Cartoon"}, {id:"surface", label:"Surface"},
  {id:"ball+stick", label:"Ball+Stick"}, {id:"spacefill", label:"Spacefill"},
  {id:"backbone", label:"Backbone"}, {id:"licorice", label:"Licorice"}
];
const COLORS = [
  {id:"chainid", label:"Chain"}, {id:"sstruc", label:"Sec. Struct"},
  {id:"hydrophobicity", label:"Hydrophobic"}, {id:"bfactor", label:"pLDDT"},
  {id:"residueindex", label:"Residue #"}, {id:"resname", label:"Residue"}
];

window.addEventListener("resize", () => stage.handleResize());

function toggleFullscreen() {
  const el = document.getElementById("viewerCol");
  const isFs = document.fullscreenElement || document.webkitFullscreenElement;
  if (!isFs) {
    const req = el.requestFullscreen || el.webkitRequestFullscreen || el.msRequestFullscreen;
    if (req) req.call(el);
    else alert("Fullscreen is not supported by this browser.");
  } else {
    const exit = document.exitFullscreen || document.webkitExitFullscreen || document.msExitFullscreen;
    if (exit) exit.call(document);
  }
}

function onFullscreenChange() {
  const fs = !!(document.fullscreenElement || document.webkitFullscreenElement);
  const label = fs ? "Exit Fullscreen" : "Fullscreen Viewer";
  const btn = document.getElementById("fsBtn");
  if (btn) { btn.textContent = label; btn.classList.toggle("active", fs); }
  const fl = document.getElementById("fsFloat");
  if (fl) fl.innerHTML = fs ? "&#10006;" : "&#9974;";
  // NGL needs a resize once the element has taken its new size.
  setTimeout(() => { if (stage) stage.handleResize(); }, 120);
}
document.addEventListener("fullscreenchange", onFullscreenChange);
document.addEventListener("webkitfullscreenchange", onFullscreenChange);

function setStatus(state, text) {
  const dot = document.getElementById("statusDot");
  dot.className = "dot" + (state ? " " + state : "");
  document.getElementById("statusText").textContent = text;
}

function buildControls() {
  document.getElementById("examples").innerHTML = EXAMPLES.map(g =>
    `<span class="chip" onclick="quickLoad('${g}')">${g}</span>`).join("");
  document.getElementById("styleGrid").innerHTML = STYLES.map(s =>
    `<button class="opt${s.id===currentStyle?' active':''}" data-style="${s.id}" onclick="setStyle('${s.id}')">${s.label}</button>`).join("");
  document.getElementById("colorGrid").innerHTML = COLORS.map(c =>
    `<button class="opt${c.id===currentColor?' active':''}" data-color="${c.id}" onclick="setColor('${c.id}')">${c.label}</button>`).join("");
}

function quickLoad(g) { document.getElementById("gene").value = g; loadGene(); }

function switchTab(name) {
  document.querySelectorAll(".tab").forEach(t => t.classList.toggle("active", t.dataset.tab === name));
  document.querySelectorAll(".tab-body").forEach(b => b.classList.toggle("active", b.id === "tab-" + name));
}

function setStyle(id) {
  currentStyle = id;
  document.querySelectorAll("[data-style]").forEach(b => b.classList.toggle("active", b.dataset.style === id));
  renderBaseRepresentation();
}

function setColor(id) {
  currentColor = id;
  document.querySelectorAll("[data-color]").forEach(b => b.classList.toggle("active", b.dataset.color === id));
  renderBaseRepresentation();
}

function resetView() { if (stage) stage.autoView(600); }

function toggleSpin() {
  spinning = !spinning;
  stage.setSpin(spinning);
  document.getElementById("spinBtn").textContent = spinning ? "Stop Auto-Spin" : "Start Auto-Spin";
  document.getElementById("spinBtn").classList.toggle("active", spinning);
}

function viewerDarkColor() {
  return getComputedStyle(document.body).getPropertyValue("--viewer-bg").trim() || "#0b0f16";
}

function toggleBackground() {
  darkBg = !darkBg;
  stage.setParameters({ backgroundColor: darkBg ? viewerDarkColor() : "#ffffff" });
}

// Keep the 3D canvas background in sync with the active theme (only while it is
// in its dark state; a user-chosen white background is left alone).
function applyViewerBg() {
  if (stage && darkBg) stage.setParameters({ backgroundColor: viewerDarkColor() });
}

function toggleTheme() {
  const dark = document.body.classList.toggle("theme-dark");
  const btn = document.getElementById("themeBtn");
  if (btn) btn.textContent = dark ? "Switch to Professional" : "Switch to Dark Mode";
  try { localStorage.setItem("mv-theme", dark ? "dark" : "pro"); } catch (_) {}
  applyViewerBg();
}

function initTheme() {
  let saved = null;
  try { saved = localStorage.getItem("mv-theme"); } catch (_) {}
  if (saved === "dark") document.body.classList.add("theme-dark");
  const btn = document.getElementById("themeBtn");
  if (btn) btn.textContent =
    document.body.classList.contains("theme-dark") ? "Switch to Professional" : "Switch to Dark Mode";
  applyViewerBg();
}

// Collapse/expand the amino-acid sequence panel, handing its height back to the
// 3D viewer when minimized.
function toggleSeq() {
  const col = document.getElementById("viewerCol");
  const min = col.classList.toggle("seq-min");
  const btn = document.getElementById("seqToggle");
  if (btn) {
    btn.innerHTML = min ? "&#9652;" : "&#9662;";
    btn.title = min ? "Expand sequence panel" : "Minimize sequence panel";
    btn.setAttribute("aria-label", btn.title);
    btn.setAttribute("aria-expanded", (!min).toString());
  }
  setTimeout(() => { if (stage) stage.handleResize(); }, 60);
}

function mutationColor(m) {
  return m.selection_intensity > 10 ? "#ff3333"
       : m.selection_intensity > 5 ? "#ff8c00"
       : "#ffd700";
}

function baseColorParams() {
  if (currentColor === "bfactor") return { colorScheme: "bfactor", colorScale: "RdYlGn" };
  return { colorScheme: currentColor };
}

function renderBaseRepresentation() {
  if (!structureComp) return;
  structureComp.removeAllRepresentations();
  structureComp.addRepresentation(currentStyle, baseColorParams());
  if (currentData) {
    currentData.mutations.forEach(m => {
      structureComp.addRepresentation("spacefill", {
        sele: m.position.toString(), color: mutationColor(m), radius: 1.5
      });
    });
  }
  pocketPositions.forEach((positions, idx) => {
    const color = POCKET_COLORS[idx % POCKET_COLORS.length];
    positions.forEach(p => {
      structureComp.addRepresentation("spacefill", { sele: p.toString(), color: color, radius: 2.1 });
    });
  });
  if (showingSurface) {
    structureComp.addRepresentation("surface", {
      surfaceType: "av", opacity: 0.22, color: "#88aacc", side: "front"
    });
  }
}

function toggleSurface() {
  if (!structureComp) { alert("Load a gene first."); return; }
  showingSurface = !showingSurface;
  document.getElementById("surfaceBtn").classList.toggle("active", showingSurface);
  renderBaseRepresentation();
}

function fmtMass(da) {
  if (!da) return "N/A";
  return (da / 1000).toFixed(1) + " kDa";
}

function renderOverview() {
  const d = currentData, meta = d.metadata;
  document.getElementById("tab-overview").innerHTML = `
    <div class="card-title">Identity</div>
    <div class="row"><div class="k">Gene</div><div class="val">${d.gene}</div></div>
    <div class="row"><div class="k">Protein</div><div class="val">${d.protein_name || "N/A"}</div></div>
    <div class="row"><div class="k">UniProt</div><div class="val"><a class="pub" href="https://www.uniprot.org/uniprotkb/${d.uniprot_id}" target="_blank" style="color:var(--accent);text-decoration:none;">${d.uniprot_id}</a></div></div>
    <div class="row"><div class="k">Organism</div><div class="val">${d.organism || "N/A"}${meta.taxon_id ? " (NCBI:" + meta.taxon_id + ")" : ""}</div></div>
    <div class="row"><div class="k">Length</div><div class="val">${d.sequence_length || "N/A"} aa</div></div>
    <div class="row"><div class="k">Mol. weight</div><div class="val">${fmtMass(meta.mass_da)}</div></div>
    <div class="row"><div class="k">Mutations</div><div class="val">${d.mutations.length} (${meta.mutation_source})</div></div>
    <div class="row"><div class="k">Domains</div><div class="val">${d.domains.length} annotated</div></div>
    <div class="card-title">Data Provenance</div>
    <p class="note">
      Structure: ${meta.structure_source}<br>
      Method: ${meta.structure_method}<br>
      Mutations: ${meta.mutation_source}<br>
      Domains/sequence: ${meta.domain_source}<br>
      Assembled: ${meta.timestamp ? meta.timestamp.replace("T", " ").slice(0, 19) + " UTC" : "N/A"}
    </p>`;
}

function renderBiology() {
  const d = currentData, meta = d.metadata;
  let html = `<div class="card-title">Function</div>
    <p class="note">${meta.function || "No functional annotation available from UniProt."}</p>`;
  if (meta.keywords && meta.keywords.length) {
    html += `<div class="card-title">Keywords</div><div class="tagrow">` +
      meta.keywords.map(k => `<span class="tag">${k}</span>`).join("") + `</div>`;
  }
  html += `<div class="card-title">Domains &amp; Regions (UniProt)</div>`;
  if (d.domains.length) {
    html += d.domains.map(dm =>
      `<div class="row"><div class="k">${dm.start}&ndash;${dm.end}</div><div class="val">${dm.name} <span class="note">(${dm.type})</span></div></div>`).join("");
  } else {
    html += `<p class="note">No domain/region/motif features annotated.</p>`;
  }
  document.getElementById("tab-biology").innerHTML = html;
}

function renderStructure() {
  const d = currentData, meta = d.metadata;
  const sq = d.structure_quality;
  const bins = meta.confidence_bins;
  let html = `<div class="warnbox">This is an <strong>AlphaFold2 computational prediction</strong>,
    not an experimentally-determined structure. Interpret with the per-residue pLDDT confidence below.</div>`;
  html += `<div class="card-title">Model Confidence (pLDDT)</div>`;
  if (sq) {
    html += `<div class="row"><div class="k">Mean pLDDT</div><div class="val">${sq.average.toFixed(1)} / 100</div></div>
      <div class="row"><div class="k">Range</div><div class="val">${sq.min.toFixed(0)} &ndash; ${sq.max.toFixed(0)}</div></div>
      <div class="row"><div class="k">Modeled residues</div><div class="val">${sq.residues}</div></div>`;
    if (bins) {
      const tot = bins.very_high + bins.confident + bins.low + bins.very_low || 1;
      const pct = v => (100 * v / tot).toFixed(1) + "%";
      const w = v => (100 * v / tot) + "%";
      html += `<div class="confbar">
        <span style="width:${w(bins.very_high)};background:#0053d6" title="Very high >90"></span>
        <span style="width:${w(bins.confident)};background:#65cbf3" title="Confident 70-90"></span>
        <span style="width:${w(bins.low)};background:#ffdb13" title="Low 50-70"></span>
        <span style="width:${w(bins.very_low)};background:#ff7d45" title="Very low <50"></span>
      </div>
      <div class="legend">
        <span><i style="background:#0053d6"></i>Very high &gt;90 (${pct(bins.very_high)})</span>
        <span><i style="background:#65cbf3"></i>Confident 70&ndash;90 (${pct(bins.confident)})</span>
        <span><i style="background:#ffdb13"></i>Low 50&ndash;70 (${pct(bins.low)})</span>
        <span><i style="background:#ff7d45"></i>Very low &lt;50 (${pct(bins.very_low)})</span>
      </div>`;
    }
  } else {
    html += `<p class="note">No pLDDT data available.</p>`;
  }
  const st = meta.structure_stats;
  if (st) {
    html += `<div class="card-title">Composition</div>
      <div class="row"><div class="k">Atoms</div><div class="val">${st.atoms.toLocaleString()}</div></div>
      <div class="row"><div class="k">Residues</div><div class="val">${st.residues.toLocaleString()}</div></div>
      <div class="row"><div class="k">Chains</div><div class="val">${st.chains}</div></div>`;
  }
  const cov = meta.structure_coverage;
  if (cov && cov.truncated) {
    html += `<div class="warnbox">Partial structure: residues ${cov.modeled_min}&ndash;${cov.modeled_max}
      of ${cov.sequence_length} are modeled (AlphaFold fragment F1). Mutations beyond ${cov.modeled_max}
      are not mapped to 3D.</div>`;
  }
  const comp = meta.aa_composition;
  if (comp && comp.length) {
    html += `<div class="card-title">Amino Acid Composition (top 8)</div><div class="tagrow">` +
      comp.slice(0, 8).map(c => `<span class="tag">${c.aa} ${c.percent}%</span>`).join("") + `</div>`;
  }
  document.getElementById("tab-structure").innerHTML = html;
}

function renderPublications() {
  const pubs = (currentData.metadata.publications) || [];
  if (!pubs.length) {
    document.getElementById("tab-publications").innerHTML = `<div class="empty">No linked publications found in the UniProt entry.</div>`;
    return;
  }
  document.getElementById("tab-publications").innerHTML =
    `<div class="card-title">Literature (${pubs.length}) &mdash; from UniProt</div>` +
    pubs.map(p => {
      const authors = (p.authors || []).join(", ") + (p.author_overflow ? " et al." : "");
      const link = p.pmid ? ` &bull; <a href="https://pubmed.ncbi.nlm.nih.gov/${p.pmid}" target="_blank">PMID ${p.pmid}</a>` : "";
      return `<div class="pub"><div class="t">${p.title}</div>
        <div class="m">${authors}${p.journal ? " &bull; " + p.journal : ""}${p.date ? " (" + p.date + ")" : ""}${link}</div></div>`;
    }).join("");
}

function renderSequence() {
  const seq = currentData.sequence;
  const body = document.getElementById("seqBody");
  if (!seq) { body.innerHTML = `<div class="empty">No sequence available.</div>`; return; }
  const mutSet = new Set(currentData.mutations.map(m => m.position));
  const pocketSet = new Set();
  pocketPositions.forEach(list => list.forEach(p => pocketSet.add(p)));
  let html = "";
  let plain = "";
  const flush = () => { if (plain) { html += plain; plain = ""; } };
  for (let i = 0; i < seq.length; i++) {
    const pos = i + 1;
    if (mutSet.has(pos) || pocketSet.has(pos)) {
      flush();
      const cls = "seq-mut" + (pocketSet.has(pos) ? " seq-pocket" : "");
      html += `<span class="${cls}" onclick="zoomTo(${pos})" title="Residue ${seq[i]}${pos}">${seq[i]}</span>`;
    } else {
      plain += seq[i];
    }
  }
  flush();
  body.innerHTML = html;
}

function copyFasta() {
  if (!currentData || !currentData.sequence) { alert("Load a gene first."); return; }
  const d = currentData;
  const seq = d.sequence.match(/.{1,60}/g).join("\\n");
  const fasta = `>${d.uniprot_id}|${d.gene} ${d.protein_name || ""}\\n${seq}`;
  navigator.clipboard.writeText(fasta).then(
    () => setStatus("ok", "FASTA copied to clipboard"),
    () => alert("Copy failed."));
}

async function loadGene() {
  const gene = document.getElementById("gene").value.toUpperCase().trim();
  if (!gene) return;
  setStatus("busy", "Fetching " + gene + "\\u2026");
  document.getElementById("pocketResults").innerHTML = "";
  document.getElementById("benchResults").innerHTML = "";
  pocketPositions = [];

  try {
    const res = await fetch(`/visualize/${gene}`);
    if (!res.ok) {
      let msg = "Gene not found. Enter a valid gene symbol (e.g. TP53, BRCA1, IDH1).";
      try { const e = await res.json(); if (e.detail) msg = e.detail; } catch (_) {}
      setStatus("err", "Not found");
      alert(msg);
      return;
    }

    currentData = await res.json();

    document.getElementById("vTitle").textContent = currentData.gene;
    document.getElementById("vSub").textContent =
      (currentData.protein_name || currentData.uniprot_id) + " \\u2022 AlphaFold2 prediction";
    document.getElementById("statMutations").textContent = currentData.mutations.length;
    const st = currentData.metadata.structure_stats;
    document.getElementById("statAtoms").textContent = st ? st.atoms.toLocaleString() : "-";
    document.getElementById("statResidues").textContent = st ? st.residues.toLocaleString() : "-";
    document.getElementById("statChains").textContent = st ? st.chains : "-";

    renderOverview();
    renderBiology();
    renderStructure();
    renderPublications();
    renderMutationList();
    renderSequence();

    stage.removeAllComponents();
    structureComp = null;
    showingSurface = false;
    document.getElementById("surfaceBtn").classList.remove("active");

    stage.loadFile(`/api/structure/${currentData.pdb_file}`, { ext: "pdb" })
      .then(comp => {
        structureComp = comp;
        renderBaseRepresentation();
        stage.autoView();
        setStatus("ok", currentData.gene + " loaded");
      })
      .catch(err => {
        console.error("Structure load error:", err);
        setStatus("err", "Structure error");
        alert("Error loading 3D structure. Structure may not be available.");
      });
  } catch (err) {
    console.error("Load error:", err);
    setStatus("err", "Load error");
    alert("Error loading gene data: " + err.message);
  }
}

function renderMutationList() {
    const mapInfo = currentData.metadata.residue_mapping;
    let summary = "";
    if (mapInfo && mapInfo.total > 0) {
        const validated = mapInfo.canonical_match + mapInfo.remapped;
        summary = `Validated to canonical sequence: <strong>${validated}/${mapInfo.total}</strong>` +
            (mapInfo.remapped ? ` &bull; ${mapInfo.remapped} remapped` : "") +
            (mapInfo.unmapped ? ` &bull; ${mapInfo.unmapped} unmapped` : "") +
            (mapInfo.unverifiable ? ` &bull; ${mapInfo.unverifiable} unverifiable` : "");
    }
    if (!currentData.mutations.length) {
        summary += (summary ? "<br>" : "") + "No mutation data for this gene (structure shown only).";
    }
    document.getElementById("mutSummary").innerHTML = summary;
    const inPocket = new Set();
    pocketPositions.forEach(list => list.forEach(p => inPocket.add(p)));
    document.getElementById("mutations").innerHTML =
        currentData.mutations.map(m => {
            let confBadge = '';
            if (m.structure_confidence !== null && m.structure_confidence !== undefined) {
                const conf = m.structure_confidence;
                const badge = conf > 70 ? 'high' : conf > 50 ? 'med' : 'low';
                confBadge = `<span class="conf conf-${badge}">${conf.toFixed(0)}</span>`;
            }
            const pocketClass = inPocket.has(m.position) ? " in-pocket" : "";
            let mapBadge = "";
            const st = m.mapping_status || "";
            if (st.startsWith("remapped")) {
                mapBadge = `<span class="map-badge map-remap" title="Remapped from source position ${m.original_position} to canonical ${m.position}">remapped ${m.original_position}&rarr;${m.position}</span>`;
            } else if (st === "unmapped") {
                mapBadge = `<span class="map-badge map-unmapped" title="Wild-type residue did not match any isoform; position not trusted">unmapped</span>`;
            } else if (st === "unverifiable") {
                mapBadge = `<span class="map-badge map-unver" title="Non-missense / non-standard change; WT residue cannot be verified">unverified</span>`;
            }
            let freqLine;
            if (m.frequency !== null && m.frequency !== undefined) {
                const pct = (m.frequency * 100);
                const lo = (m.frequency_ci_low * 100);
                const hi = (m.frequency_ci_high * 100);
                freqLine = `Frequency: ${pct.toFixed(2)}% (95% CI ${lo.toFixed(2)}-${hi.toFixed(2)}%, n=${m.cohort_size})`;
            } else {
                freqLine = `Recurrence: n=${m.prevalence} (illustrative; no cohort denominator)`;
            }
            return `
                <div class="mutation${pocketClass}" onclick="zoomTo(${m.position})">
                    <div class="name">${m.mutation}${confBadge}${mapBadge}</div>
                    <div class="details">
                        Pos ${m.position} &bull; ${m.domain}<br>
                        ${m.impact} &bull; n=${m.prevalence}<br>
                        ${freqLine}
                    </div>
                </div>
            `;
        }).join("");
}

function zoomTo(position) {
    if (structureComp) structureComp.autoView(position.toString(), 500);
}

async function findPockets() {
    if (!currentData) { alert("Load a gene first."); return; }
    const btn = document.getElementById("pocketBtn");
    const eps = document.getElementById("epsInput").value || 10;
    btn.disabled = true;
    document.getElementById("pocketResults").innerHTML =
        '<div class="spinner">Clustering (sequence-gap + pLDDT + compactness filters) and running prevalence-weighted Monte Carlo test...</div>';

    try {
        const res = await fetch(`/api/pockets/${currentData.gene}?eps=${eps}`);
        const data = await res.json();
        if (!res.ok) {
            document.getElementById("pocketResults").innerHTML =
                `<div class="pocket-verdict warn">${data.detail || 'Analysis failed.'}</div>`;
            return;
        }
        renderPockets(data);
    } catch (err) {
        document.getElementById("pocketResults").innerHTML =
            `<div class="pocket-verdict warn">Error: ${err.message}</div>`;
    } finally {
        btn.disabled = false;
    }
}

function renderPockets(data) {
    pocketPositions = [];
    let cls = data.significant ? "found" : "none";
    if (data.status === "insufficient_data" || data.status === "error") cls = "warn";

    let html = `<div class="pocket-verdict ${cls}">${data.verdict}</div>`;

    if (data.clusters && data.clusters.length > 0) {
        data.clusters.forEach((c, idx) => {
            if (c.significant) pocketPositions.push(c.positions);
            const color = POCKET_COLORS[idx % POCKET_COLORS.length];
            const tag = c.significant ? "Significant" : "Not significant";
            const reach = c.surface_accessible
                ? `Reachable surface pocket (${Math.round(c.exposed_fraction * 100)}% exposed)`
                : `Mostly buried (${Math.round(c.exposed_fraction * 100)}% exposed)`;
            html += `
                <div class="pocket-card" style="border-left:4px solid ${color};">
                    <div class="pk-title">Pocket ${c.id} - ${c.size} residues (${tag})</div>
                    Center residue ~${c.center_residue} &bull; radius ${c.radius_angstrom} A &bull; Rg ${c.radius_of_gyration} A<br>
                    Mean pairwise dist: ${c.mean_pairwise_distance} A &bull; total recurrence: ${c.total_prevalence}<br>
                    ${reach}<br>
                    Confidence: <strong>${c.confidence_pct}%</strong> (p=${c.p_value})<br>
                    Residues: ${c.members.map(m => m.mutation + (m.reachable ? "" : "*")).join(", ")}
                    <br><span style="font-size:11px;color:#95a5a6;">* = buried residue</span>
                    <br><button style="margin-top:5px;font-size:12px;" onclick="zoomToPocket(${idx})">Zoom to pocket</button>
                </div>`;
        });
    }
    document.getElementById("pocketResults").innerHTML = html;
    renderBaseRepresentation();
    renderMutationList();
    renderSequence();
}

function zoomToPocket(idx) {
    if (!structureComp || !pocketPositions[idx]) return;
    const sele = pocketPositions[idx].join(" or ");
    structureComp.autoView(sele, 800);
}

async function runBenchmark() {
    const btn = document.getElementById("benchBtn");
    btn.disabled = true;
    const out = document.getElementById("benchResults");
    out.innerHTML = '<div class="spinner">Running validation over the driver-gene panel (this hits live data for several genes and may take a minute)...</div>';
    try {
        const res = await fetch(`/api/benchmark?iterations=400`);
        const data = await res.json();
        if (!res.ok) { out.innerHTML = `<div class="pocket-verdict warn">${data.detail || 'Benchmark failed.'}</div>`; return; }
        const s = data.summary;
        let html = `<div class="pocket-verdict ${s.detection_rate >= 0.5 ? 'found' : 'none'}">` +
            `Recovered known hotspots in <strong>${s.cluster_genes_passed}/${s.cluster_genes_evaluated}</strong> ` +
            `cluster genes (rate ${s.detection_rate}); mean recall ${s.mean_hotspot_recall}.</div>`;
        html += '<table style="width:100%;border-collapse:collapse;font-size:12px;">' +
            '<tr style="text-align:left;border-bottom:1px solid #ccc;"><th>Gene</th><th>Sig</th><th>Recall</th><th>Verdict</th></tr>';
        data.genes.forEach(g => {
            if (g.error) { html += `<tr><td>${g.gene}</td><td colspan="3">error</td></tr>`; return; }
            const rc = g.recall === null ? "-" : g.recall.toFixed(2);
            const short = g.verdict.split(":")[0];
            html += `<tr title="${g.verdict.replace(/"/g,'')}"><td>${g.gene}</td>` +
                `<td>${g.significant ? "yes" : "no"}</td><td>${rc}</td><td>${short}</td></tr>`;
        });
        html += '</table>';
        html += `<div style="font-size:10px;color:#95a5a6;margin-top:4px;">${data.reference}</div>`;
        out.innerHTML = html;
    } catch (err) {
        out.innerHTML = `<div class="pocket-verdict warn">Error: ${err.message}</div>`;
    } finally {
        btn.disabled = false;
    }
}

function dl(key) {
    if (!currentData || !currentData.downloads || !currentData.downloads[key]) {
        alert("Load a gene first to download data.");
        return;
    }
    const a = document.createElement('a');
    a.href = currentData.downloads[key];
    a.download = '';
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
}

function triggerDownload(url, filename, revoke) {
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    if (revoke) URL.revokeObjectURL(url);
}

function exportImage() {
    if (!stage || !structureComp) { alert("Load a gene first."); return; }
    const filename = (currentData ? currentData.gene : "structure") + "_view.png";
    setStatus("busy", "Capturing image\\u2026");

    // Primary: read the viewer's WebGL canvas directly so the PNG is exactly
    // what is currently on screen. We render synchronously first and use
    // toDataURL (synchronous) to grab the pixels before the buffer is cleared.
    try {
        if (stage.viewer && typeof stage.viewer.render === "function") stage.viewer.render();
        const canvas = (stage.viewer && stage.viewer.renderer && stage.viewer.renderer.domElement)
            || document.querySelector("#viewport canvas");
        if (canvas) {
            const url = canvas.toDataURL("image/png");
            if (url && url.length > 2000) {   // guard against a blank/empty capture
                triggerDownload(url, filename, false);
                setStatus("ok", "Image saved");
                return;
            }
        }
    } catch (e) {
        console.warn("Direct canvas capture failed, falling back to NGL:", e);
    }

    // Fallback: NGL's own offscreen high-res renderer.
    stage.makeImage({ factor: 2, antialias: true, trim: false, transparent: false })
        .then(blob => {
            triggerDownload(URL.createObjectURL(blob), filename, true);
            setStatus("ok", "Image saved");
        })
        .catch(err => {
            console.error("Image export error:", err);
            setStatus("err", "Export failed");
            alert("Export failed: " + err.message);
        });
}

window.onload = () => { initTheme(); buildControls(); loadGene(); };
</script>
</body>
</html>
"""
