# Cancer Mutation 3D Protein Visualizer
# Similar to R code that visualizes protein structures with mutation data

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from pydantic import BaseModel
from typing import Optional, List
import requests
import os
from pathlib import Path

# Initialize FastAPI app
app = FastAPI()

# Allow cross-origin requests so web browsers can access this API
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# Create directories for cached structures
CACHE_DIR = Path("cache")
STRUCTURE_DIR = CACHE_DIR / "structures"

CACHE_DIR.mkdir(parents=True, exist_ok=True)
STRUCTURE_DIR.mkdir(parents=True, exist_ok=True)

# Define what data looks like when sending requests
class GeneRequest(BaseModel):
    gene_symbol: str
    cancer_type: Optional[str] = "pan-cancer"
    
# Define what each mutation looks like
class MutationData(BaseModel):
    mutation: str
    position: int
    from_aa: str
    to_aa: str
    intensity: float
    prevalence: int
    domain: str
    impact: str

# Define what the complete response looks like
class AnalysisResponse(BaseModel):
    gene: str
    uniprot_id: str
    pdb_file: str
    mutations: List[MutationData]
    total_mutations: int
    hotspots: int

# Function to get UniProt ID for a human gene
# Similar to get_uniprot_id() in R code
def get_uniprot_id(gene_symbol):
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
    return None

# Function to download AlphaFold structure
# Similar to download_alphafold_pdb() in R code
def download_alphafold_structure(uniprot_id):
    # Check if we already downloaded this structure
    cached_file = STRUCTURE_DIR / f"AF-{uniprot_id}-F1-model_v4.pdb"
    
    if cached_file.exists():
        return cached_file
    
    # Download from AlphaFold Database
    url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    
    # Save the file
    with open(cached_file, 'wb') as f:
        f.write(response.content)
    
    return cached_file

# Function to get mutation data for a gene
# This returns mock data similar to CES analysis results
# In production, replace with real cBioPortal or COSMIC data
def get_mock_mutations(gene_symbol):
    # Mutation hotspots for common cancer genes
    # Format similar to CES output: mutation, position, intensity, prevalence
    hotspots = {
        "TP53": [
            {"mutation": "R175H", "pos": 175, "from": "R", "to": "H", "intensity": 11.2, "prev": 245, "domain": "DNA-binding", "impact": "Loss-of-function"},
            {"mutation": "R248Q", "pos": 248, "from": "R", "to": "Q", "intensity": 10.5, "prev": 198, "domain": "DNA-binding", "impact": "Loss-of-function"},
            {"mutation": "R273H", "pos": 273, "from": "R", "to": "H", "intensity": 9.8, "prev": 187, "domain": "DNA-binding", "impact": "Loss-of-function"},
            {"mutation": "R282W", "pos": 282, "from": "R", "to": "W", "intensity": 8.3, "prev": 156, "domain": "DNA-binding", "impact": "Destabilizing"},
        ],
        "PIK3CA": [
            {"mutation": "H1047R", "pos": 1047, "from": "H", "to": "R", "intensity": 12.5, "prev": 234, "domain": "Kinase", "impact": "Activating"},
            {"mutation": "E545K", "pos": 545, "from": "E", "to": "K", "intensity": 10.2, "prev": 189, "domain": "Helical", "impact": "Activating"},
            {"mutation": "E542K", "pos": 542, "from": "E", "to": "K", "intensity": 9.8, "prev": 156, "domain": "Helical", "impact": "Activating"},
            {"mutation": "H1047L", "pos": 1047, "from": "H", "to": "L", "intensity": 8.3, "prev": 98, "domain": "Kinase", "impact": "Activating"},
        ],
        "KRAS": [
            {"mutation": "G12D", "pos": 12, "from": "G", "to": "D", "intensity": 13.5, "prev": 567, "domain": "GTPase", "impact": "Activating"},
            {"mutation": "G12V", "pos": 12, "from": "G", "to": "V", "intensity": 12.8, "prev": 489, "domain": "GTPase", "impact": "Activating"},
            {"mutation": "G13D", "pos": 13, "from": "G", "to": "D", "intensity": 11.2, "prev": 345, "domain": "GTPase", "impact": "Activating"},
        ],
        "BRAF": [
            {"mutation": "V600E", "pos": 600, "from": "V", "to": "E", "intensity": 15.2, "prev": 789, "domain": "Kinase", "impact": "Activating"},
            {"mutation": "V600K", "pos": 600, "from": "V", "to": "K", "intensity": 9.5, "prev": 123, "domain": "Kinase", "impact": "Activating"},
        ],
        "EGFR": [
            {"mutation": "L858R", "pos": 858, "from": "L", "to": "R", "intensity": 14.2, "prev": 456, "domain": "Kinase", "impact": "Activating"},
            {"mutation": "T790M", "pos": 790, "from": "T", "to": "M", "intensity": 11.5, "prev": 234, "domain": "Kinase", "impact": "Drug-resistance"},
        ]
    }
    
    mutations_list = []
    gene_hotspots = hotspots.get(gene_symbol.upper(), [])
    
    # Convert each mutation to proper format
    for mut in gene_hotspots:
        mutations_list.append(MutationData(
            mutation=mut["mutation"],
            position=mut["pos"],
            from_aa=mut["from"],
            to_aa=mut["to"],
            intensity=mut["intensity"],
            prevalence=mut["prev"],
            domain=mut["domain"],
            impact=mut["impact"]
        ))
    
    return mutations_list

# Health check endpoint
@app.get("/")
async def root():
    return {"status": "online"}

# Main analysis endpoint
# Combines structure download and mutation data
# Similar to get_and_download_structure() in R code
@app.post("/api/analyze", response_model=AnalysisResponse)
async def analyze_gene(request: GeneRequest):
    gene = request.gene_symbol.upper()
    
    # Step 1: Get UniProt ID from gene symbol
    uniprot_id = get_uniprot_id(gene)
    if not uniprot_id:
        raise HTTPException(status_code=404, detail=f"Gene {gene} not found")
    
    # Step 2: Download AlphaFold structure
    pdb_file = download_alphafold_structure(uniprot_id)
    if not pdb_file:
        raise HTTPException(status_code=404, detail=f"Structure not found")
    
    # Step 3: Get mutation data
    mutations = get_mock_mutations(gene)
    
    # Step 4: Count hotspots (mutations with high selection intensity)
    hotspots = 0
    for m in mutations:
        if m.intensity > 10:
            hotspots = hotspots + 1
    
    # Return all the data
    return AnalysisResponse(
        gene=gene,
        uniprot_id=uniprot_id,
        pdb_file=str(pdb_file.name),
        mutations=mutations,
        total_mutations=len(mutations),
        hotspots=hotspots
    )

# Endpoint to download the PDB structure file
# Similar to accessing the downloaded PDB in R
@app.get("/api/structure/{filename}")
async def get_structure(filename: str):
    file_path = STRUCTURE_DIR / filename
    
    if not file_path.exists():
        raise HTTPException(status_code=404, detail="File not found")
    
    return FileResponse(path=file_path, filename=filename)

# Run the server
# Similar to running R script - this starts the API
if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)