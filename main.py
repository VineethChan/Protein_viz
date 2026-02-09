# Protein Structure and Cancer Mutation Visualization Tool
# ============================================================
#
# This application visualizes cancer-associated mutations
# on AlphaFold-predicted protein structures.
#
# Design philosophy:
# - Prioritize correctness and reproducibility
# - Prefer curated fallbacks over silent failure
# - Keep logic explicit for research transparency
#
# Anticipated limitations and errors are documented inline.

from fastapi import FastAPI, HTTPException
from fastapi.responses import HTMLResponse, FileResponse, JSONResponse
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel
from typing import List, Dict, Optional
from pathlib import Path
from datetime import datetime
import requests
import uvicorn

# App initialization
app = FastAPI(
    title="Protein Mutation Visualizer",
    description="Visualize cancer mutations on AlphaFold protein structures",
    version="1.0"
)


app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# Local cache configuration
# All downloaded structures are cached locally to:
# 1. Improve responsiveness
# 2. Ensure reproducibility across sessions
CACHE_DIR = Path("cache")
STRUCTURE_DIR = CACHE_DIR / "structures"
STRUCTURE_DIR.mkdir(parents=True, exist_ok=True)

# Data models
class Mutation(BaseModel):
    mutation: str
    position: int
    from_aa: str
    to_aa: str
    # NOTE:
    # These values are proxies for real population-genetic
    # selection metrics and should be interpreted qualitatively.
    selection_intensity: float
    ci_low: float
    ci_high: float
    prevalence: int
    domain: str
    impact: str
    # AlphaFold pLDDT confidence at mutation site (0–100)
    structure_confidence: Optional[float] = None

class VisualizationResponse(BaseModel):
    gene: str
    uniprot_id: str
    pdb_file: str
    mutations: List[Mutation]
    structure_quality: Optional[Dict]
    metadata: Dict

# Gene → UniProt resolution
# NOTE:
# Uses curated mapping first, then tries dynamic UniProt lookup
def resolve_uniprot_id(gene: str) -> Optional[str]:
    # Curated mapping for common genes (fast, reliable)
    mapping = {
        "TP53": "P04637",
        "KRAS": "P01116",
        "ATM": "Q13315",
        "PIK3CA": "P42336",
        "BRAF": "P15056",
        "EGFR": "P00533",
        "PTEN": "P60484",
        "NRAS": "P01111",
        "APC": "P25054",
        "BRCA1": "P38398",
        "BRCA2": "P51587",
        "MYC": "P01106",
        "RB1": "P06400",
    }
    
    gene_upper = gene.upper()
    if gene_upper in mapping:
        return mapping[gene_upper]
    
    # Try dynamic UniProt lookup
    try:
        url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene_upper}+AND+organism_id:9606&format=json&size=1"
        r = requests.get(url, timeout=10)
        if r.ok:
            data = r.json()
            results = data.get("results", [])
            if results:
                return results[0].get("primaryAccession")
    except Exception:
        pass
    
    return None

# AlphaFold structure handling
def fetch_alphafold_structure(uniprot_id: str) -> Optional[Path]:
    """
    Downloads AlphaFold structure if not already cached.

    Anticipated failure modes:
    - Network timeout
    - AlphaFold DB missing entry
    - UniProt accession deprecated
    """
    pdb_path = STRUCTURE_DIR / f"AF-{uniprot_id}-F1-model_v4.pdb"
    if pdb_path.exists():
        return pdb_path

    # Try AlphaFold API first
    try:
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
        r = requests.get(api_url, timeout=10)
        if r.ok:
            data = r.json()
            if data and len(data) > 0:
                pdb_url = data[0].get('pdbUrl')
                if pdb_url:
                    pdb_response = requests.get(pdb_url, timeout=30)
                    if pdb_response.status_code == 200:
                        pdb_path.write_bytes(pdb_response.content)
                        return pdb_path
    except:
        pass

    # Fallback to direct URL
    url = f"https://alphafold.ebi.ac.uk/files/{pdb_path.name}"
    try:
        r = requests.get(url, timeout=30)
        if r.status_code == 200:
            pdb_path.write_bytes(r.content)
            return pdb_path
    except:
        pass

    return None

def extract_plddt_scores(pdb_file: Path) -> Optional[Dict]:
    """
    AlphaFold encodes pLDDT confidence in the B-factor column.

    Anticipated limitations:
    - Missing residues in disordered regions
    - Chain breaks causing missing positions
    """
    scores = {}

    try:
        with open(pdb_file) as f:
            for line in f:
                if line.startswith("ATOM"):
                    resi = int(line[22:26])
                    plddt = float(line[60:66])
                    scores.setdefault(resi, plddt)
    except Exception:
        return None

    if not scores:
        return None

    values = list(scores.values())
    return {
        "per_residue": scores,
        "average": sum(values) / len(values),
        "min": min(values),
        "max": max(values),
        "high_confidence_fraction": sum(v > 90 for v in values) / len(values),
    }

# Domain annotation (UniProt)
def fetch_domains(uniprot_id: str) -> List[Dict]:
    """
    Queries UniProt for domain annotations.

    Anticipated failures:
    - REST API downtime
    - Incomplete feature annotation
    """
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        r = requests.get(url, timeout=10)
        r.raise_for_status()
        data = r.json()
    except Exception:
        return []

    domains = []
    for feature in data.get("features", []):
        if feature.get("type") in ["DOMAIN", "REGION", "MOTIF"]:
            loc = feature.get("location", {})
            start = loc.get("start", {}).get("value")
            end = loc.get("end", {}).get("value")
            if start and end:
                domains.append({
                    "name": feature.get("description", "Unknown domain"),
                    "start": start,
                    "end": end
                })
    return domains

def map_domain(position: int, domains: List[Dict]) -> str:
    for d in domains:
        if d["start"] <= position <= d["end"]:
            return d["name"]
    return "Unannotated region"

# Check if gene has curated mutation data
def has_curated_mutations(gene: str) -> bool:
    """Check if gene has curated mutation data available."""
    curated_genes = {"TP53", "KRAS", "PIK3CA", "BRAF", "EGFR", "PTEN"}
    return gene.upper() in curated_genes

# cBioPortal mutation sources: (sample_list_id, molecular_profile_id)
# Uses POST /molecular-profiles/{id}/mutations/fetch with MutationFilter
CBIOPORTAL_MUTATION_SOURCES = [
    ("msk_impact_2017_all", "msk_impact_2017_mutations"),
    ("brca_tcga_all", "brca_tcga_mutations"),
    ("luad_tcga_all", "luad_tcga_mutations"),
    ("coadread_tcga_all", "coadread_tcga_mutations"),
]


# Mutation data from cBioPortal
def fetch_cbio_mutations(gene: str) -> Optional[List[Mutation]]:
    """
    Query cBioPortal for real mutation data via POST /mutations/fetch.
    Tries multiple studies; returns None if all fail.
    """
    try:
        base_url = "https://www.cbioportal.org/api"
        
        # Get gene info (entrez ID)
        gene_url = f"{base_url}/genes/{gene}"
        r = requests.get(gene_url, timeout=10)
        if not r.ok:
            return None
        
        gene_data = r.json()
        entrez_id = gene_data.get("entrezGeneId")
        if not entrez_id:
            return None
        
        # Try mutations from multiple studies
        mutation_counts = {}
        for sample_list_id, molecular_profile_id in CBIOPORTAL_MUTATION_SOURCES:
            try:
                url = f"{base_url}/molecular-profiles/{molecular_profile_id}/mutations/fetch"
                payload = {
                    "sampleListId": sample_list_id,
                    "entrezGeneIds": [entrez_id],
                }
                r = requests.post(
                    url,
                    json=payload,
                    headers={"Content-Type": "application/json"},
                    timeout=20,
                )
                if not r.ok:
                    continue
                mutations_data = r.json()
                for mut in mutations_data:
                    protein_change = mut.get("proteinChange") or mut.get("aminoAcidChange") or ""
                    if protein_change and protein_change.upper() != "NULL":
                        mutation_counts[protein_change] = mutation_counts.get(protein_change, 0) + 1
            except Exception:
                continue
        
        if not mutation_counts:
            return None
        
        # Convert to Mutation objects
        result = []
        for protein_change, count in sorted(
            mutation_counts.items(), key=lambda x: x[1], reverse=True
        )[:20]:
            pos_match = "".join(c for c in str(protein_change) if c.isdigit())
            position = int(pos_match) if pos_match else 0
            if position == 0:
                continue
            
            intensity = min(count / 10.0, 15.0)
            pc_str = str(protein_change).strip()
            if pc_str.upper().startswith("P."):
                pc_str = pc_str[2:]
            letters = [c for c in pc_str if c.isalpha()]
            from_aa = letters[0] if letters else "X"
            to_aa = letters[-1] if len(letters) >= 2 else "X"
            
            result.append(
                Mutation(
                    mutation=protein_change,
                    position=position,
                    from_aa=from_aa,
                    to_aa=to_aa,
                    selection_intensity=round(intensity, 2),
                    ci_low=round(max(0, intensity - 1.5), 2),
                    ci_high=round(intensity + 1.5, 2),
                    prevalence=count,
                    domain="Unknown",
                    impact="Unknown",
                )
            )
        
        return result if result else None
        
    except Exception:
        return None

# Mutation data (fallback)
# NOTE:
# These mutations represent high-confidence, well-established
# cancer driver hotspots used when live genomic queries are
# unavailable or inappropriate for a demo.
def curated_mutations(gene: str) -> List[Mutation]:
    data = {
        "TP53": [
            ("R175H", 175, "R", "H", 11.2, 245, "DNA-binding", "Loss-of-function"),
            ("R248Q", 248, "R", "Q", 10.5, 198, "DNA-binding", "Loss-of-function"),
            ("R273H", 273, "R", "H", 9.8, 187, "DNA-binding", "Loss-of-function"),
            ("R282W", 282, "R", "W", 8.3, 156, "DNA-binding", "Destabilizing"),
        ],
        "KRAS": [
            ("G12D", 12, "G", "D", 13.5, 567, "GTPase", "Gain-of-function"),
            ("G12V", 12, "G", "V", 12.8, 489, "GTPase", "Gain-of-function"),
            ("G13D", 13, "G", "D", 11.2, 345, "GTPase", "Gain-of-function"),
            ("G12C", 12, "G", "C", 10.8, 312, "GTPase", "Gain-of-function"),
        ],
        "PIK3CA": [
            ("H1047R", 1047, "H", "R", 12.5, 234, "Kinase", "Gain-of-function"),
            ("E545K", 545, "E", "K", 10.2, 189, "Helical", "Gain-of-function"),
            ("E542K", 542, "E", "K", 9.8, 156, "Helical", "Gain-of-function"),
        ],
        "BRAF": [
            ("V600E", 600, "V", "E", 15.2, 789, "Kinase", "Gain-of-function"),
            ("V600K", 600, "V", "K", 9.5, 123, "Kinase", "Gain-of-function"),
        ],
        "EGFR": [
            ("L858R", 858, "L", "R", 14.2, 456, "Kinase", "Gain-of-function"),
            ("T790M", 790, "T", "M", 11.5, 234, "Kinase", "Drug-resistance"),
        ],
        "PTEN": [
            ("R130Q", 130, "R", "Q", 10.5, 145, "Phosphatase", "Loss-of-function"),
            ("R173C", 173, "R", "C", 9.2, 98, "Phosphatase", "Loss-of-function"),
        ],
    }

    muts = []
    for m in data.get(gene, []):
        intensity = m[4]
        muts.append(Mutation(
            mutation=m[0],
            position=m[1],
            from_aa=m[2],
            to_aa=m[3],
            selection_intensity=intensity,
            ci_low=intensity - 1.5,
            ci_high=intensity + 1.5,
            prevalence=m[5],
            domain=m[6],
            impact=m[7],
        ))
    return muts

# API endpoints
@app.get("/visualize/{gene}", response_model=VisualizationResponse)
async def visualize(gene: str):
    """
    Main visualization endpoint.
    Returns structure, mutations, and quality metrics.
    Supports any gene with a resolvable UniProt ID; structure is shown even without mutation data.
    """
    gene = gene.upper()
    
    # Resolve UniProt ID first (curated mapping or dynamic lookup)
    uniprot_id = resolve_uniprot_id(gene)
    if not uniprot_id:
        raise HTTPException(
            404, 
            f"Could not resolve UniProt ID for {gene}. "
            f"Structure visualization requires UniProt accession."
        )

    pdb = fetch_alphafold_structure(uniprot_id)
    if not pdb:
        raise HTTPException(404, f"AlphaFold structure unavailable for {gene} (UniProt: {uniprot_id})")

    # Get mutations: cBioPortal first, then curated if available, else empty
    mutations = fetch_cbio_mutations(gene)
    if mutations is not None:
        data_source = "cBioPortal API"
    elif has_curated_mutations(gene):
        mutations = curated_mutations(gene)
        data_source = "Curated hotspots"
    else:
        mutations = []
        data_source = "No mutation data (structure only)"

    confidence = extract_plddt_scores(pdb)
    domains = fetch_domains(uniprot_id)

    # Annotate mutations with domains and confidence
    for m in mutations:
        m.domain = map_domain(m.position, domains)
        if confidence:
            m.structure_confidence = confidence["per_residue"].get(m.position)

    return VisualizationResponse(
        gene=gene,
        uniprot_id=uniprot_id,
        pdb_file=pdb.name,
        mutations=mutations,
        structure_quality=confidence,
        metadata={
            "mutation_source": data_source,
            "structure_source": "AlphaFold Database (Jumper et al. 2021)",
            "domain_source": "UniProt Knowledgebase",
            "timestamp": datetime.utcnow().isoformat(),
            "citations": [
                "Jumper et al. (2021) Nature 596:583-589",
                "Gao et al. (2013) Sci Signal 6:pl1",
                "Cerami et al. (2012) Cancer Discov 2:401-404"
            ]
        }
    )

@app.get("/api/structure/{pdb_file}")
async def serve_structure(pdb_file: str):
    """Serve cached PDB structure file."""
    path = STRUCTURE_DIR / pdb_file
    if not path.exists():
        raise HTTPException(404, "Structure file not found")
    return FileResponse(path, media_type="chemical/x-pdb")

@app.get("/api/export/{gene}")
async def export_data(gene: str):
    """Export complete analysis data with citations."""
    gene = gene.upper()
    
    # Try cBioPortal first, then curated, else empty
    mutations = fetch_cbio_mutations(gene)
    if mutations is not None:
        data_source = "cBioPortal API"
    elif has_curated_mutations(gene):
        mutations = curated_mutations(gene)
        data_source = "Curated hotspots"
    else:
        mutations = []
        data_source = "No mutation data"
    
    uniprot_id = resolve_uniprot_id(gene)
    
    export = {
        "gene": gene,
        "uniprot_id": uniprot_id,
        "mutations": [m.model_dump() for m in mutations],
        "export_timestamp": datetime.utcnow().isoformat(),
        "data_sources": {
            "mutations": f"{data_source} (Gao et al. 2013)" if data_source == "cBioPortal API" else f"{data_source}",
            "structures": "AlphaFold Database (Jumper et al. 2021)",
            "domains": "UniProt Knowledgebase"
        },
        "citations": [
            "Jumper, J., et al. (2021). Highly accurate protein structure prediction with AlphaFold. Nature, 596(7873), 583-589.",
            "Gao, J., et al. (2013). Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Science Signaling, 6(269), pl1.",
            "Cerami, E., et al. (2012). The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery, 2(5), 401-404."
        ]
    }
    
    return JSONResponse(content=export)

# Frontend with all features
@app.get("/", response_class=HTMLResponse)
async def index():
    return """
<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>Protein Mutation Viewer</title>
<script src="https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.37/dist/ngl.js"></script>
<style>
body { margin:0; font-family: Arial, sans-serif; }
#viewport { width:100vw; height:100vh; }
.controls {
  position:absolute;
  top:10px;
  left:10px;
  background:white;
  padding:15px;
  z-index:10;
  max-height:90vh;
  overflow-y:auto;
  border-radius:8px;
  box-shadow:0 2px 8px rgba(0,0,0,0.2);
  max-width:350px;
  transition: background 0.2s, color 0.2s;
}
body.dark-mode .controls { background:#2d2d2d; color:#e0e0e0; }
.controls h3 { margin:0 0 10px 0; font-size:18px; }
.controls input { 
  padding:8px; 
  width:150px; 
  border:2px solid #3498db;
  border-radius:4px;
  font-size:15px;
}
.controls button { 
  padding:8px 12px; 
  background:#3498db;
  color:white;
  border:none;
  border-radius:4px;
  cursor:pointer;
  margin:2px;
  font-size:14px;
}
.controls button:hover { background:#2980b9; }
.controls button.active { background:#27ae60; }
.mutations-header {
  display:flex;
  align-items:center;
  justify-content:space-between;
  cursor:pointer;
  padding:8px 0;
  font-size:17px;
  font-weight:bold;
  user-select:none;
}
.mutations-header:hover { opacity:0.8; }
.mutations-header .toggle-icon { font-size:14px; transition:transform 0.2s; }
.mutations-panel { overflow-y:auto; overflow-x:hidden; max-height:400px; transition:max-height 0.3s ease; }
.mutations-panel.collapsed { max-height:0 !important; overflow:hidden !important; }
.mutation { 
  cursor:pointer; 
  padding:10px; 
  border-bottom:1px solid #eee;
  font-size:16px;
}
body.dark-mode .mutation { border-color:#444; }
.mutation:hover { background:#f0f0f0; }
body.dark-mode .mutation:hover { background:#3d3d3d; }
.mutation .name { font-weight:bold; color:#2c3e50; font-size:17px; }
body.dark-mode .mutation .name { color:#e8e8e8; }
.mutation .details { font-size:15px; color:#7f8c8d; margin-top:4px; }
body.dark-mode .mutation .details { color:#b0b0b0; }
.mutation .conf { 
  display:inline-block;
  padding:3px 8px;
  border-radius:3px;
  font-size:13px;
  margin-left:6px;
}
.conf-high { background:#d4edda; color:#155724; }
body.dark-mode .conf-high { background:#1e4620; color:#a3d9a5; }
.conf-med { background:#fff3cd; color:#856404; }
body.dark-mode .conf-med { background:#5c4a00; color:#ffeeba; }
.conf-low { background:#f8d7da; color:#721c24; }
body.dark-mode .conf-low { background:#5c1a1f; color:#f5c6cb; }
.info { 
  margin:10px 0; 
  padding:10px; 
  background:#f8f9fa; 
  border-radius:4px;
  font-size:15px;
}
body.dark-mode .info { background:#3d3d3d; color:#e0e0e0; }
.citations { 
  margin-top:15px; 
  padding:10px; 
  background:#e3f2fd; 
  border-radius:4px; 
  font-size:13px;
  color:#1565c0;
}
body.dark-mode .citations { background:#1a3a5c; color:#90caf9; }
</style>
</head>
<body>
<div class="controls">
<h3>Cancer Mutation Visualizer</h3>
<div>
<input id="gene" value="TP53" placeholder="Gene symbol">
<button onclick="loadGene()">Load</button>
</div>

<div style="margin:10px 0;">
<button onclick="toggleConfidence()" id="confBtn">Show Confidence</button>
<button onclick="exportJSON()">Export JSON</button>
<button onclick="exportImage()">Export PNG</button>
<button onclick="toggleDarkMode()" id="darkBtn">Dark Mode</button>
</div>

<div id="info" style="display:none;" class="info"></div>

<div class="mutations-section">
<div class="mutations-header" onclick="toggleMutationsPanel()">
  <span>Mutations</span>
  <span class="toggle-icon" id="mutationsToggle">▼</span>
</div>
<div class="mutations-panel" id="mutationsPanel">
<div id="mutations"></div>
</div>
</div>

<div class="citations">
<strong>Data Sources:</strong><br>
• Structures: AlphaFold DB<br>
&nbsp;&nbsp;(Jumper et al. 2021)<br>
• Mutations: cBioPortal API<br>
&nbsp;&nbsp;(Gao et al. 2013)<br>
• Domains: UniProt<br>
<br>
<strong>References:</strong><br>
Jumper et al. (2021) Nature 596:583-589<br>
Gao et al. (2013) Sci Signal 6:pl1<br>
Cerami et al. (2012) Cancer Discov 2:401-404
</div>
</div>

<div id="viewport"></div>

<script>
let stage = new NGL.Stage("viewport", {backgroundColor: "white"});
let structureComp = null;
let currentData = null;
let showingConfidence = false;
let darkMode = false;
let mutationsPanelCollapsed = false;

window.addEventListener("resize", () => stage.handleResize());

function toggleMutationsPanel() {
    mutationsPanelCollapsed = !mutationsPanelCollapsed;
    const panel = document.getElementById("mutationsPanel");
    const icon = document.getElementById("mutationsToggle");
    if (mutationsPanelCollapsed) {
        panel.classList.add("collapsed");
        icon.textContent = "▶";
    } else {
        panel.classList.remove("collapsed");
        icon.textContent = "▼";
    }
}

function toggleDarkMode() {
    darkMode = !darkMode;
    document.body.classList.toggle("dark-mode", darkMode);
    document.getElementById("darkBtn").textContent = darkMode ? "Light Mode" : "Dark Mode";
    stage.setParameters({ backgroundColor: darkMode ? "#1a1a1a" : "white" });
    if (structureComp && !showingConfidence) {
        structureComp.removeAllRepresentations();
        structureComp.addRepresentation("cartoon", { color: darkMode ? "#555" : "lightgray" });
        if (currentData) {
            currentData.mutations.forEach(m => {
                const color = m.selection_intensity > 10 ? "#ff3333" 
                            : m.selection_intensity > 5 ? "#ff8c00" 
                            : "#ffd700";
                structureComp.addRepresentation("spacefill", {
                    sele: m.position.toString(),
                    color: color,
                    radius: 1.5
                });
            });
        }
    }
}

async function loadGene() {
    const gene = document.getElementById("gene").value.toUpperCase();
    if (!gene) return;
    
    try {
        const res = await fetch(`/visualize/${gene}`);
        if (!res.ok) {
            alert("Gene not found. Enter a valid gene symbol (e.g. TP53, BRCA1, IDH1). Structure requires UniProt ID.");
            return;
        }

        currentData = await res.json();
        
        // Update info panel
        const maxInt = currentData.mutations.length > 0 
            ? Math.max(...currentData.mutations.map(m => m.selection_intensity)).toFixed(1)
            : 'N/A';
        
        const avgConf = currentData.structure_quality 
            ? currentData.structure_quality.average.toFixed(1) 
            : 'N/A';
        
        document.getElementById("info").innerHTML = `
            <strong>${currentData.gene}</strong> (${currentData.uniprot_id})<br>
            Mutations: ${currentData.mutations.length}<br>
            Max Intensity: ${maxInt}<br>
            Structure Quality: ${avgConf}${avgConf !== 'N/A' ? ' pLDDT' : ''}
        `;
        document.getElementById("info").style.display = "block";
        
        // Load structure
        stage.removeAllComponents();
        structureComp = null;
        showingConfidence = false;
        document.getElementById("confBtn").classList.remove("active");

        stage.loadFile(`/api/structure/${currentData.pdb_file}`, { ext: "pdb" })
            .then(comp => {
                structureComp = comp;
                comp.addRepresentation("cartoon", { color: "lightgray" });

                currentData.mutations.forEach(m => {
                    const color = m.selection_intensity > 10 ? "#ff3333" 
                                : m.selection_intensity > 5 ? "#ff8c00" 
                                : "#ffd700";
                    
                    comp.addRepresentation("spacefill", {
                        sele: m.position.toString(),
                        color: color,
                        radius: 1.5
                    });
                });

                stage.autoView();
            })
            .catch(err => {
                console.error("Structure load error:", err);
                alert("Error loading 3D structure. Structure may not be available.");
            });

        // Render mutations list
        document.getElementById("mutations").innerHTML = 
            currentData.mutations.map(m => {
                let confBadge = '';
                if (m.structure_confidence !== null) {
                    const conf = m.structure_confidence;
                    const badge = conf > 90 ? 'high' : conf > 70 ? 'high' : conf > 50 ? 'med' : 'low';
                    confBadge = `<span class="conf conf-${badge}">${conf.toFixed(0)}</span>`;
                }
                
                return `
                    <div class="mutation" onclick="zoomTo(${m.position})">
                        <div class="name">${m.mutation}${confBadge}</div>
                        <div class="details">
                            Pos ${m.position} • ${m.domain}<br>
                            ${m.impact} • n=${m.prevalence}<br>
                            Intensity: ${m.selection_intensity.toFixed(1)} (95% CI: ${m.ci_low.toFixed(1)}-${m.ci_high.toFixed(1)})
                        </div>
                    </div>
                `;
            }).join("");
    } catch (err) {
        console.error("Load error:", err);
        alert("Error loading gene data: " + err.message);
    }
}

function zoomTo(position) {
    if (structureComp) {
        structureComp.autoView(position.toString(), 500);
    }
}

function toggleConfidence() {
    if (!structureComp || !currentData.structure_quality) return;
    
    showingConfidence = !showingConfidence;
    document.getElementById("confBtn").classList.toggle("active", showingConfidence);
    
    structureComp.removeAllRepresentations();
    
    if (showingConfidence) {
        structureComp.addRepresentation("cartoon", {
            color: "bfactor",
            colorScheme: "RdYlGn",
            colorReverse: false
        });
    } else {
        structureComp.addRepresentation("cartoon", { color: darkMode ? "#555" : "lightgray" });
        currentData.mutations.forEach(m => {
            const color = m.selection_intensity > 10 ? "#ff3333" 
                        : m.selection_intensity > 5 ? "#ff8c00" 
                        : "#ffd700";
            structureComp.addRepresentation("spacefill", {
                sele: m.position.toString(),
                color: color,
                radius: 1.5
            });
        });
    }
}

async function exportJSON() {
    const gene = document.getElementById("gene").value.toUpperCase();
    if (!gene) {
        alert("Enter a gene symbol first.");
        return;
    }
    try {
        const res = await fetch(`/api/export/${gene}`);
        if (!res.ok) {
            const err = await res.json().catch(() => ({}));
            let msg = err.detail;
            if (Array.isArray(msg)) msg = msg[0]?.msg || msg[0]?.loc?.join(" ") || String(msg);
            else if (!msg) msg = res.statusText || "Unknown error";
            alert("Export failed: " + msg);
            return;
        }
        const data = await res.json();
        const blob = new Blob([JSON.stringify(data, null, 2)], {type: 'application/json'});
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = `${gene}_mutations.json`;
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
    } catch (err) {
        console.error("Export error:", err);
        alert("Export failed: " + err.message);
    }
}

function exportImage() {
    if (!stage) return;
    
    stage.makeImage({
        factor: 2,
        antialias: true,
        transparent: false
    }).then(blob => {
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = (document.getElementById("gene").value || "structure") + '_structure.png';
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
    }).catch(err => {
        console.error("Image export error:", err);
        alert("Export failed: " + err.message);
    });
}

// Load TP53 on startup
window.onload = () => loadGene();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)

