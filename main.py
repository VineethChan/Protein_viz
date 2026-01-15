# Cancer Mutation 3D Protein Visualizer
# A tool for visualizing cancer-driving mutations on protein structures
# Integrates AlphaFold structures with cancer genomics data

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from pydantic import BaseModel, Field
from typing import Optional, List, Dict
import requests
from pathlib import Path
from datetime import datetime
import json

app = FastAPI(
    title="Cancer Mutation 3D Visualizer",
    description="Visualize cancer-driving mutations on 3D protein structures",
    version="1.0.0"
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

CACHE_DIR = Path("cache")
STRUCTURE_DIR = CACHE_DIR / "structures"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
STRUCTURE_DIR.mkdir(parents=True, exist_ok=True)

class MutationData(BaseModel):
    mutation: str = Field(description="Amino acid change (e.g., R175H)")
    position: int = Field(description="Residue position")
    from_aa: str = Field(description="Original amino acid")
    to_aa: str = Field(description="Mutated amino acid")
    selection_intensity: float = Field(description="Scaled selection coefficient")
    prevalence: int = Field(description="Number of samples with mutation")
    ci_low: float = Field(description="95% confidence interval lower bound")
    ci_high: float = Field(description="95% confidence interval upper bound")
    domain: str = Field(description="Protein domain")
    impact: str = Field(description="Functional impact classification")

class AnalysisResponse(BaseModel):
    gene: str
    uniprot_id: str
    pdb_file: str
    mutations: List[MutationData]
    metadata: Dict = Field(description="Analysis metadata")

def get_uniprot_id(gene_symbol):
    known_mappings = {
        "TP53": "P04637", "PIK3CA": "P42336", "KRAS": "P01116",
        "BRAF": "P15056", "EGFR": "P00533", "PTEN": "P60484",
        "APC": "P25054", "BRCA1": "P38398", "BRCA2": "P51587",
        "NRAS": "P01111", "MYC": "P01106", "RB1": "P06400"
    }
    
    if gene_symbol.upper() in known_mappings:
        return known_mappings[gene_symbol.upper()]
    
    try:
        url = "https://rest.uniprot.org/uniprotkb/search"
        params = {
            "query": f"gene:{gene_symbol} AND organism_id:9606",
            "format": "json",
            "fields": "accession"
        }
        response = requests.get(url, params=params, timeout=10)
        response.raise_for_status()
        data = response.json()
        if data.get("results"):
            return data["results"][0]["primaryAccession"]
    except:
        pass
    return None

def download_alphafold_structure(uniprot_id):
    cached_file = STRUCTURE_DIR / f"AF-{uniprot_id}-F1-model_v4.pdb"
    if cached_file.exists():
        print(f"Using cached structure: {cached_file}")
        return cached_file
    
    try:
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
        print(f"Querying AlphaFold API: {api_url}")
        api_response = requests.get(api_url, timeout=10)
        
        if api_response.ok:
            data = api_response.json()
            if data and len(data) > 0:
                pdb_url = data[0].get('pdbUrl') or data[0].get('cifUrl')
                if pdb_url:
                    print(f"Downloading structure from: {pdb_url}")
                    response = requests.get(pdb_url, timeout=30)
                    response.raise_for_status()
                    with open(cached_file, 'wb') as f:
                        f.write(response.content)
                    return cached_file
    except Exception as e:
        print(f"AlphaFold API error: {e}")
    
    urls = [
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb",
        f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v3.pdb",
    ]
    
    for url in urls:
        try:
            response = requests.get(url, timeout=30)
            response.raise_for_status()
            with open(cached_file, 'wb') as f:
                f.write(response.content)
            print(f"Downloaded from: {url}")
            return cached_file
        except:
            continue
    
    return None

def get_ces_style_mutations(gene_symbol):
    hotspots = {
        "TP53": [
            {"mutation": "R175H", "pos": 175, "from": "R", "to": "H", "intensity": 11.2, "prev": 245, "ci_low": 10.1, "ci_high": 12.3, "domain": "DNA-binding", "impact": "LOF"},
            {"mutation": "R248Q", "pos": 248, "from": "R", "to": "Q", "intensity": 10.5, "prev": 198, "ci_low": 9.5, "ci_high": 11.5, "domain": "DNA-binding", "impact": "LOF"},
            {"mutation": "R273H", "pos": 273, "from": "R", "to": "H", "intensity": 9.8, "prev": 187, "ci_low": 8.9, "ci_high": 10.7, "domain": "DNA-binding", "impact": "LOF"},
            {"mutation": "R282W", "pos": 282, "from": "R", "to": "W", "intensity": 8.3, "prev": 156, "ci_low": 7.5, "ci_high": 9.1, "domain": "DNA-binding", "impact": "Destabilizing"},
        ],
        "PIK3CA": [
            {"mutation": "H1047R", "pos": 1047, "from": "H", "to": "R", "intensity": 12.5, "prev": 234, "ci_low": 11.3, "ci_high": 13.7, "domain": "Kinase", "impact": "GOF"},
            {"mutation": "E545K", "pos": 545, "from": "E", "to": "K", "intensity": 10.2, "prev": 189, "ci_low": 9.2, "ci_high": 11.2, "domain": "Helical", "impact": "GOF"},
            {"mutation": "E542K", "pos": 542, "from": "E", "to": "K", "intensity": 9.8, "prev": 156, "ci_low": 8.9, "ci_high": 10.7, "domain": "Helical", "impact": "GOF"},
            {"mutation": "H1047L", "pos": 1047, "from": "H", "to": "L", "intensity": 8.3, "prev": 98, "ci_low": 7.4, "ci_high": 9.2, "domain": "Kinase", "impact": "GOF"},
        ],
        "KRAS": [
            {"mutation": "G12D", "pos": 12, "from": "G", "to": "D", "intensity": 13.5, "prev": 567, "ci_low": 12.5, "ci_high": 14.5, "domain": "GTPase", "impact": "GOF"},
            {"mutation": "G12V", "pos": 12, "from": "G", "to": "V", "intensity": 12.8, "prev": 489, "ci_low": 11.8, "ci_high": 13.8, "domain": "GTPase", "impact": "GOF"},
            {"mutation": "G13D", "pos": 13, "from": "G", "to": "D", "intensity": 11.2, "prev": 345, "ci_low": 10.3, "ci_high": 12.1, "domain": "GTPase", "impact": "GOF"},
        ],
        "BRAF": [
            {"mutation": "V600E", "pos": 600, "from": "V", "to": "E", "intensity": 15.2, "prev": 789, "ci_low": 14.1, "ci_high": 16.3, "domain": "Kinase", "impact": "GOF"},
            {"mutation": "V600K", "pos": 600, "from": "V", "to": "K", "intensity": 9.5, "prev": 123, "ci_low": 8.6, "ci_high": 10.4, "domain": "Kinase", "impact": "GOF"},
        ],
        "EGFR": [
            {"mutation": "L858R", "pos": 858, "from": "L", "to": "R", "intensity": 14.2, "prev": 456, "ci_low": 13.1, "ci_high": 15.3, "domain": "Kinase", "impact": "GOF"},
            {"mutation": "T790M", "pos": 790, "from": "T", "to": "M", "intensity": 11.5, "prev": 234, "ci_low": 10.5, "ci_high": 12.5, "domain": "Kinase", "impact": "Drug-resist"},
        ]
    }
    
    mutations_list = []
    gene_hotspots = hotspots.get(gene_symbol.upper(), [])
    
    for mut in gene_hotspots:
        mutations_list.append(MutationData(
            mutation=mut["mutation"],
            position=mut["pos"],
            from_aa=mut["from"],
            to_aa=mut["to"],
            selection_intensity=mut["intensity"],
            prevalence=mut["prev"],
            ci_low=mut["ci_low"],
            ci_high=mut["ci_high"],
            domain=mut["domain"],
            impact=mut["impact"]
        ))
    
    return mutations_list

@app.get("/", response_class=HTMLResponse)
async def root():
    html = """
<!DOCTYPE html>
<html>
<head>
    <title>Cancer Mutation 3D Visualizer</title>
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <script src="https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.37/dist/ngl.js"></script>
    <style>
        * { margin: 0; padding: 0; box-sizing: border-box; }
        body { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Arial, sans-serif; }
        .header { background: #2c3e50; color: white; padding: 15px 20px; display: flex; justify-content: space-between; align-items: center; }
        .header h1 { font-size: 20px; }
        .header-links a { color: white; text-decoration: none; margin-left: 15px; font-size: 14px; }
        .header-links a:hover { text-decoration: underline; }
        .main { display: flex; height: calc(100vh - 60px); }
        .viewer { flex: 1; background: #ecf0f1; position: relative; }
        #viewport { width: 100%; height: 100%; }
        .controls { position: absolute; top: 10px; left: 10px; background: white; padding: 15px; border-radius: 4px; box-shadow: 0 2px 8px rgba(0,0,0,0.3); z-index: 1000; }
        .controls input { padding: 10px; width: 250px; border: 2px solid #3498db; border-radius: 4px; font-size: 16px; }
        .controls input:focus { outline: none; border-color: #2980b9; }
        .controls button { padding: 10px 20px; background: #3498db; color: white; border: none; border-radius: 4px; cursor: pointer; margin-left: 5px; font-size: 16px; font-weight: bold; }
        .controls button:hover { background: #2980b9; }
        .view-controls { position: absolute; top: 80px; left: 10px; background: white; padding: 10px; border-radius: 4px; box-shadow: 0 2px 8px rgba(0,0,0,0.3); z-index: 1000; }
        .view-controls button { display: block; width: 100%; padding: 8px; margin: 4px 0; background: #95a5a6; color: white; border: none; border-radius: 4px; cursor: pointer; font-size: 14px; }
        .view-controls button:hover { background: #7f8c8d; }
        .sidebar { width: 350px; background: white; border-left: 1px solid #ddd; overflow-y: auto; }
        .info { padding: 15px; border-bottom: 1px solid #eee; }
        .info h3 { font-size: 14px; color: #7f8c8d; margin-bottom: 5px; }
        .info .value { font-size: 18px; font-weight: bold; color: #2c3e50; }
        .mutation-list { padding: 0; }
        .mutation { padding: 12px 15px; border-bottom: 1px solid #eee; cursor: pointer; transition: background 0.2s; }
        .mutation:hover { background: #f8f9fa; }
        .mutation.selected { background: #e3f2fd; border-left: 3px solid #2196f3; }
        .mut-name { font-weight: bold; font-size: 16px; color: #2c3e50; }
        .mut-details { font-size: 12px; color: #7f8c8d; margin-top: 4px; }
        .mut-ci { font-size: 11px; color: #95a5a6; margin-top: 2px; }
        .mut-bar { height: 4px; background: #ecf0f1; margin-top: 8px; border-radius: 2px; overflow: hidden; }
        .mut-bar-fill { height: 100%; background: linear-gradient(90deg, #ffd700, #ff6b35); }
        .legend { position: absolute; bottom: 10px; left: 10px; background: white; padding: 10px; border-radius: 4px; box-shadow: 0 2px 4px rgba(0,0,0,0.2); font-size: 12px; }
        .legend-item { display: flex; align-items: center; margin: 4px 0; }
        .legend-color { width: 20px; height: 20px; border-radius: 3px; margin-right: 8px; }
        .loading { position: absolute; top: 50%; left: 50%; transform: translate(-50%, -50%); font-size: 18px; color: #7f8c8d; }
        .export-btn { position: absolute; top: 10px; right: 10px; z-index: 1000; }
        .export-btn button { padding: 10px 15px; background: #27ae60; color: white; border: none; border-radius: 4px; cursor: pointer; font-size: 14px; }
        .export-btn button:hover { background: #229954; }
        .citation { padding: 15px; background: #f8f9fa; border-top: 1px solid #ddd; font-size: 12px; color: #7f8c8d; }
    </style>
</head>
<body>
    <div class="header">
        <h1>Cancer Mutation 3D Visualizer v1.0</h1>
        <div class="header-links">
            <a href="/docs" target="_blank">API Docs</a>
            <a href="https://github.com/yourusername/protein-viz" target="_blank">GitHub</a>
            <a href="#" onclick="showAbout()">About</a>
        </div>
    </div>
    <div class="main">
        <div class="viewer">
            <div class="controls">
                <input type="text" id="gene" placeholder="Enter gene (TP53, PIK3CA, KRAS...)" value="TP53" />
                <button onclick="load()">Load</button>
            </div>
            <div class="view-controls" style="display:none" id="viewControls">
                <button onclick="resetView()">Reset View</button>
                <button onclick="toggleSpin()">Toggle Spin</button>
                <button onclick="toggleFullscreen()">Fullscreen</button>
            </div>
            <div class="export-btn" style="display:none" id="exportBtn">
                <button onclick="exportData()">Export Data</button>
            </div>
            <div id="viewport"></div>
            <div style="position: absolute; top: 50%; left: 50%; transform: translate(-50%, -50%); color: #95a5a6; font-size: 24px; text-align: center;" id="emptyState">
                <div style="font-size: 48px; margin-bottom: 20px;">🧬</div>
                <div>Enter a gene name above and click Load</div>
                <div style="font-size: 14px; margin-top: 10px;">Try: TP53, PIK3CA, KRAS, BRAF, EGFR</div>
            </div>
            <div class="legend">
                <div class="legend-item"><div class="legend-color" style="background:#ff3333"></div>High (>10)</div>
                <div class="legend-item"><div class="legend-color" style="background:#ff8c00"></div>Medium (5-10)</div>
                <div class="legend-item"><div class="legend-color" style="background:#ffd700"></div>Low (<5)</div>
            </div>
            <div id="loading" class="loading" style="display:none">Loading structure...</div>
        </div>
        <div class="sidebar">
            <div id="info" style="display:none">
                <div class="info">
                    <h3>Gene</h3>
                    <div class="value" id="geneName"></div>
                </div>
                <div class="info">
                    <h3>UniProt ID</h3>
                    <div class="value" id="uniprotId"></div>
                </div>
                <div class="info">
                    <h3>Total Mutations</h3>
                    <div class="value" id="totalMut"></div>
                </div>
                <div class="info">
                    <h3>Max Selection Intensity</h3>
                    <div class="value" id="maxInt"></div>
                </div>
            </div>
            <div id="mutations" class="mutation-list"></div>
            <div class="citation">
                <strong>Data Sources:</strong><br>
                Structures: AlphaFold Database<br>
                Mutations: Mock data (replace with CES/cBioPortal)<br>
                <br>
                <strong>How to cite:</strong><br>
                [Your Citation Here]
            </div>
        </div>
    </div>
    <script>
        let stage;
        let currentData;
        let spinning = false;
        
        window.onload = () => {
            stage = new NGL.Stage("viewport", {backgroundColor: "white"});
            window.addEventListener('resize', () => stage.handleResize());
        };
        
        async function load() {
            const gene = document.getElementById('gene').value.trim().toUpperCase();
            if (!gene) return;
            
            document.getElementById('emptyState').style.display = 'none';
            document.getElementById('loading').style.display = 'block';
            document.getElementById('info').style.display = 'none';
            document.getElementById('mutations').innerHTML = '';
            document.getElementById('viewControls').style.display = 'none';
            document.getElementById('exportBtn').style.display = 'none';
            
            try {
                const res = await fetch('/visualize/' + gene);
                if (!res.ok) throw new Error('Gene not found');
                
                currentData = await res.json();
                console.log('Analysis data:', currentData);
                
                document.getElementById('geneName').textContent = currentData.gene;
                document.getElementById('uniprotId').textContent = currentData.uniprot_id;
                document.getElementById('totalMut').textContent = currentData.mutations.length;
                document.getElementById('maxInt').textContent = Math.max(...currentData.mutations.map(m => m.selection_intensity)).toFixed(1);
                document.getElementById('info').style.display = 'block';
                document.getElementById('viewControls').style.display = 'block';
                document.getElementById('exportBtn').style.display = 'block';
                
                stage.removeAllComponents();
                const pdbUrl = window.location.origin + '/api/structure/' + currentData.pdb_file;
                
                stage.loadFile(pdbUrl, {ext: "pdb"}).then(comp => {
                    comp.addRepresentation("cartoon", {color: "lightgray"});
                    
                    currentData.mutations.forEach(m => {
                        let color = m.selection_intensity > 10 ? "#ff3333" : m.selection_intensity > 5 ? "#ff8c00" : "#ffd700";
                        comp.addRepresentation("spacefill", {
                            sele: m.position.toString(),
                            color: color,
                            radius: 1.5
                        });
                    });
                    
                    stage.autoView();
                }).catch(err => {
                    console.error("Structure loading error:", err);
                    alert("Error loading 3D structure. Structure may not be available.");
                });
                
                renderMutations(currentData.mutations);
            } catch(e) {
                console.error('Error:', e);
                alert('Error loading gene data. Try: TP53, PIK3CA, KRAS, BRAF, or EGFR');
            } finally {
                document.getElementById('loading').style.display = 'none';
            }
        }
        
        function renderMutations(muts) {
            const html = muts.map((m, i) => `
                <div class="mutation" onclick="selectMutation(${i})">
                    <div class="mut-name">${m.mutation}</div>
                    <div class="mut-details">
                        Pos ${m.position} • ${m.domain} • ${m.impact} • n=${m.prevalence}
                    </div>
                    <div class="mut-ci">95% CI: ${m.ci_low.toFixed(1)} - ${m.ci_high.toFixed(1)}</div>
                    <div class="mut-bar">
                        <div class="mut-bar-fill" style="width: ${(m.selection_intensity/15)*100}%"></div>
                    </div>
                </div>
            `).join('');
            document.getElementById('mutations').innerHTML = html;
        }
        
        function selectMutation(idx) {
            document.querySelectorAll('.mutation').forEach((el, i) => {
                el.classList.toggle('selected', i === idx);
            });
            const m = currentData.mutations[idx];
            stage.eachComponent(comp => {
                comp.autoView(m.position.toString(), 500);
            });
        }
        
        function resetView() {
            stage.autoView();
        }
        
        function toggleSpin() {
            spinning = !spinning;
            stage.setSpin(spinning);
        }
        
        function toggleFullscreen() {
            if (!document.fullscreenElement) {
                document.querySelector('.viewer').requestFullscreen();
            } else {
                document.exitFullscreen();
            }
        }
        
        function exportData() {
            const dataStr = JSON.stringify(currentData, null, 2);
            const dataBlob = new Blob([dataStr], {type: 'application/json'});
            const url = URL.createObjectURL(dataBlob);
            const link = document.createElement('a');
            link.href = url;
            link.download = currentData.gene + '_analysis.json';
            link.click();
        }
        
        function showAbout() {
            alert('Cancer Mutation 3D Visualizer v1.0\\n\\nA research tool for visualizing cancer-driving mutations on protein structures.\\n\\nIntegrates AlphaFold predicted structures with cancer genomics data.\\n\\nFor questions or contributions, visit our GitHub repository.');
        }
        
        document.getElementById('gene').addEventListener('keypress', e => {
            if (e.key === 'Enter') load();
        });
    </script>
</body>
</html>
    """
    return HTMLResponse(content=html)

@app.get("/visualize/{gene_symbol}", response_model=AnalysisResponse)
async def visualize_gene(gene_symbol: str):
    gene = gene_symbol.upper()
    print(f"Analyzing gene: {gene}")
    
    uniprot_id = get_uniprot_id(gene)
    if not uniprot_id:
        raise HTTPException(status_code=404, detail=f"Gene {gene} not found. Available: TP53, PIK3CA, KRAS, BRAF, EGFR")
    
    pdb_file = download_alphafold_structure(uniprot_id)
    if not pdb_file:
        raise HTTPException(status_code=500, detail=f"Could not download structure for {gene}")
    
    mutations = get_ces_style_mutations(gene)
    
    metadata = {
        "timestamp": datetime.now().isoformat(),
        "structure_source": "AlphaFold",
        "mutation_source": "Mock data (replace with CES)",
        "version": "1.0.0"
    }
    
    return AnalysisResponse(
        gene=gene,
        uniprot_id=uniprot_id,
        pdb_file=str(pdb_file.name),
        mutations=mutations,
        metadata=metadata
    )

@app.get("/api/structure/{filename}")
async def get_structure(filename: str):
    file_path = STRUCTURE_DIR / filename
    if not file_path.exists():
        raise HTTPException(status_code=404, detail="Structure file not found")
    return FileResponse(
        path=file_path, 
        filename=filename,
        media_type="chemical/x-pdb",
        headers={"Access-Control-Allow-Origin": "*"}
    )

@app.get("/api/export/{gene_symbol}")
async def export_analysis(gene_symbol: str):
    gene = gene_symbol.upper()
    uniprot_id = get_uniprot_id(gene)
    if not uniprot_id:
        raise HTTPException(status_code=404, detail="Gene not found")
    
    mutations = get_ces_style_mutations(gene)
    
    export_data = {
        "gene": gene,
        "uniprot_id": uniprot_id,
        "mutations": [m.dict() for m in mutations],
        "export_date": datetime.now().isoformat(),
        "citation": "Please cite: [Your paper citation]"
    }
    
    return JSONResponse(content=export_data)

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)