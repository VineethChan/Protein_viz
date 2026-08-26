# Protein Structure and Cancer Mutation Visualization Tool
# ============================================================
#
# This module is the web/assembly layer: it wires the data sources
# (``datasources``) and the numeric analysis (``analysis``) together into a
# single cached per-gene object (``build_gene_data``) and exposes the FastAPI
# application, its routes, and the one-click downloads.
#
# The lower layers are split out for clarity and testability:
#   - config.py       tunable constants
#   - models.py       Pydantic models + the GeneData container
#   - datasources.py  UniProt / AlphaFold / cBioPortal fetch + parse + remap
#   - analysis.py     Wilson CI, clustering, mutation-pocket detection
#   - frontend.py     the single-page UI
import csv
import io
import json
from datetime import datetime, timezone
from threading import Lock
from typing import Dict, Optional

import uvicorn
from fastapi import FastAPI, HTTPException, Query
from fastapi.concurrency import run_in_threadpool
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, HTMLResponse, Response

from analysis import find_mutation_pockets
from config import (
    APP_VERSION,
    BENCHMARK_ITERATIONS,
    GENE_PATTERN,
    POCKET_EPS,
    POCKET_ITERATIONS,
    POCKET_MIN_CLUSTER_SIZE,
    POCKET_MIN_PLDDT,
    POCKET_RG_MAX,
    POCKET_SEQ_GAP,
)
from datasources import (
    STRUCTURE_DIR,
    amino_acid_composition,
    curated_mutations,
    extract_plddt_scores,
    fetch_alphafold_structure,
    fetch_cbio_mutations,
    fetch_uniprot_entry,
    has_curated_mutations,
    map_domain,
    parse_structure_stats,
    parse_uniprot_entry,
    remap_mutations,
    resolve_uniprot_id,
)
from frontend import INDEX_HTML
from models import Domain, GeneData, VisualizationResponse

DATA_CITATIONS = [
    "Jumper et al. (2021), Nature 596:583-589. doi:10.1038/s41586-021-03819-2",
    "Varadi et al. (2024), Nucleic Acids Research 52:D368-D375. doi:10.1093/nar/gkad1011",
    (
        "Cerami et al. (2012), Cancer Discovery 2:401-404. "
        "doi:10.1158/2159-8290.CD-12-0095"
    ),
    "Gao et al. (2013), Science Signaling 6:pl1. doi:10.1126/scisignal.2004088",
    (
        "The UniProt Consortium (2023), Nucleic Acids Research 51:D523-D531. "
        "doi:10.1093/nar/gkac1052"
    ),
    "Zehir et al. (2017), Nature Medicine 23:703-713. doi:10.1038/nm.4333",
    "TCGA Network (2012), Nature 490:61-70. doi:10.1038/nature11412",
    "TCGA Research Network (2014), Nature 511:543-550. doi:10.1038/nature13385",
    "TCGA Network (2012), Nature 487:330-337. doi:10.1038/nature11252",
    (
        "Wilson (1927), Journal of the American Statistical Association "
        "22:209-212. doi:10.1080/01621459.1927.10502953"
    ),
]

# App initialization
app = FastAPI(
    title="Protein Mutation Visualizer",
    description="Consolidate and visualize cancer mutations on AlphaFold protein structures",
    version=APP_VERSION,
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# In-memory cache of fully assembled per-gene data. Keyed by upper-case gene
# symbol. Guarded by a lock because FastAPI may serve requests concurrently.
_GENE_CACHE: Dict[str, "GeneData"] = {}
_GENE_CACHE_LOCK = Lock()


# ---------------------------------------------------------------------------
# Consolidated per-gene data assembly (single source of truth + cache)
# ---------------------------------------------------------------------------
def build_gene_data(gene: str, force: bool = False) -> GeneData:
    """Assemble (and cache) all data for a gene. Raises HTTPException on
    unrecoverable failures so callers can surface a clean error."""
    gene = gene.strip().upper()
    if not gene or not GENE_PATTERN.match(gene):
        raise HTTPException(
            400,
            "Invalid gene symbol. Use 1-20 alphanumeric characters (e.g. TP53, BRCA1).",
        )

    if not force:
        with _GENE_CACHE_LOCK:
            cached = _GENE_CACHE.get(gene)
        if cached is not None:
            return cached

    uniprot_id = resolve_uniprot_id(gene)
    if not uniprot_id:
        raise HTTPException(
            404,
            f"Could not resolve UniProt ID for {gene}. "
            "Structure visualization requires a UniProt accession.",
        )

    pdb = fetch_alphafold_structure(uniprot_id)
    if not pdb:
        raise HTTPException(
            404, f"AlphaFold structure unavailable for {gene} (UniProt: {uniprot_id})"
        )

    entry = fetch_uniprot_entry(uniprot_id)
    parsed = parse_uniprot_entry(entry)
    domains = parsed["domains"]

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
    structure_stats = parse_structure_stats(pdb)

    # AlphaFold serves proteins >2700 aa as overlapping fragments; we fetch only
    # fragment F1, so for very long proteins the model covers a prefix of the
    # sequence. Detect the modelled residue range so we can warn the user and
    # explain why C-terminal mutations may be unmapped.
    seq_len = parsed["sequence_length"]
    coverage = None
    if confidence and confidence.get("per_residue"):
        modeled = confidence["per_residue"].keys()
        modeled_min, modeled_max = min(modeled), max(modeled)
        truncated = bool(seq_len and modeled_max < seq_len)
        coverage = {
            "modeled_min": modeled_min,
            "modeled_max": modeled_max,
            "modeled_residues": len(confidence["per_residue"]),
            "sequence_length": seq_len,
            "truncated": truncated,
            "note": (
                f"AlphaFold fragment F1 models residues {modeled_min}-{modeled_max} "
                f"of {seq_len}; mutations beyond {modeled_max} are not mapped."
                if truncated
                else "Full-length structure."
            ),
        }

    # Reconcile mutation positions with the UniProt canonical sequence BEFORE
    # annotating with domains/confidence, so every downstream use (3D mapping,
    # domain assignment, pocket analysis) operates on validated coordinates.
    mapping_summary = remap_mutations(mutations, parsed["sequence"], uniprot_id)

    for m in mutations:
        m.domain = map_domain(m.position, domains)
        if confidence:
            m.structure_confidence = confidence["per_residue"].get(m.position)

    data = GeneData(
        gene=gene,
        uniprot_id=uniprot_id,
        protein_name=parsed["protein_name"],
        organism=parsed["organism"],
        taxon_id=parsed["taxon_id"],
        gene_name=parsed["gene_name"],
        sequence=parsed["sequence"],
        sequence_length=parsed["sequence_length"],
        mass_da=parsed["mass_da"],
        function=parsed["function"],
        keywords=parsed["keywords"],
        publications=parsed["publications"],
        pdb_path=pdb,
        pdb_file=pdb.name,
        mutations=mutations,
        domains=domains,
        plddt=confidence,
        structure_stats=structure_stats,
        aa_composition=amino_acid_composition(parsed["sequence"]),
        uniprot_entry=entry,
        data_source=data_source,
        mapping_summary=mapping_summary,
        coverage=coverage,
        built_at=datetime.now(timezone.utc).isoformat(),
    )

    with _GENE_CACHE_LOCK:
        _GENE_CACHE[gene] = data
    return data


def _download_links(gene: str) -> Dict[str, str]:
    return {
        "structure_pdb": f"/download/{gene}/structure.pdb",
        "sequence_fasta": f"/download/{gene}/sequence.fasta",
        "mutations_csv": f"/download/{gene}/mutations.csv",
        "domains_csv": f"/download/{gene}/domains.csv",
        "plddt_csv": f"/download/{gene}/plddt.csv",
        "uniprot_json": f"/download/{gene}/uniprot.json",
        "bundle_json": f"/download/{gene}/bundle.json",
    }


def _structure_quality_summary(plddt: Optional[Dict]) -> Optional[Dict]:
    """Trim the heavy per-residue map out of the API response payload."""
    if not plddt:
        return None
    return {
        "average": plddt["average"],
        "min": plddt["min"],
        "max": plddt["max"],
        "residues": plddt["residues"],
        "high_confidence_fraction": plddt["high_confidence_fraction"],
    }


# ===========================================================================
# API endpoints
# ===========================================================================
@app.get("/health")
async def health():
    """Lightweight liveness/version check for uptime monitors and Render.

    Deliberately does no network or disk work so it stays cheap to poll.
    """
    return {"status": "ok", "version": APP_VERSION}


@app.get("/visualize/{gene}", response_model=VisualizationResponse)
async def visualize(gene: str):
    """Main visualization endpoint: structure + mutations + quality + domains.

    Mutation pocket analysis is intentionally NOT run here - it is a separate,
    user-triggered endpoint (see /api/pockets/{gene}).
    """
    data = await run_in_threadpool(build_gene_data, gene)
    return VisualizationResponse(
        gene=data.gene,
        uniprot_id=data.uniprot_id,
        protein_name=data.protein_name,
        organism=data.organism,
        sequence_length=data.sequence_length,
        sequence=data.sequence,
        pdb_file=data.pdb_file,
        mutations=data.mutations,
        domains=[Domain(**d) for d in data.domains],
        structure_quality=_structure_quality_summary(data.plddt),
        downloads=_download_links(data.gene),
        metadata={
            "mutation_source": data.data_source,
            "structure_source": "AlphaFold Protein Structure Database (current API model)",
            "structure_method": "AlphaFold2 computational prediction (not experimental)",
            "domain_source": "UniProt Knowledgebase",
            "gene_name": getattr(data, "gene_name", None),
            "taxon_id": getattr(data, "taxon_id", None),
            "mass_da": getattr(data, "mass_da", None),
            "function": getattr(data, "function", None),
            "keywords": getattr(data, "keywords", None),
            "publications": getattr(data, "publications", None),
            "structure_stats": getattr(data, "structure_stats", None),
            "confidence_bins": (data.plddt or {}).get("confidence_bins") if data.plddt else None,
            "aa_composition": getattr(data, "aa_composition", None),
            "residue_mapping": getattr(data, "mapping_summary", None),
            "structure_coverage": getattr(data, "coverage", None),
            "timestamp": data.built_at,
            "citations": DATA_CITATIONS,
        },
    )


@app.get("/api/pockets/{gene}")
async def mutation_pockets(
    gene: str,
    eps: float = Query(POCKET_EPS, ge=4.0, le=25.0, description="Contact distance threshold (Angstrom)"),
    min_cluster_size: int = Query(POCKET_MIN_CLUSTER_SIZE, ge=2, le=10),
    iterations: int = Query(POCKET_ITERATIONS, ge=100, le=5000),
    seq_gap: int = Query(POCKET_SEQ_GAP, ge=0, le=20, description="Min sequence separation to count as a 3D contact (#1)"),
    min_plddt: float = Query(POCKET_MIN_PLDDT, ge=0.0, le=100.0, description="Exclude residues below this AlphaFold pLDDT (#3)"),
    rg_max: float = Query(POCKET_RG_MAX, ge=4.0, le=40.0, description="Max radius of gyration for a compact pocket (#5)"),
):
    """User-triggered mutation-pocket detection with a permutation p-value.

    Not called automatically on gene lookup.
    """
    data = await run_in_threadpool(build_gene_data, gene)
    return await run_in_threadpool(
        find_mutation_pockets,
        data,
        eps=eps,
        min_cluster_size=min_cluster_size,
        iterations=iterations,
        seq_gap=seq_gap,
        min_plddt=min_plddt,
        rg_max=rg_max,
    )


@app.get("/api/benchmark")
async def benchmark(
    genes: Optional[str] = Query(
        None, description="Comma-separated genes; default = full reference panel"
    ),
    iterations: int = Query(BENCHMARK_ITERATIONS, ge=100, le=5000),
):
    """Reference-set check: does pocket detection recover published hotspots?

    Runs the live tool over a panel of driver genes and reports detection rate
    and hotspot recall. This is not formal clinical validation. Imported lazily
    to avoid a circular import.
    """
    import benchmark as bench

    gene_list = (
        [g.strip().upper() for g in genes.split(",") if g.strip()] if genes else None
    )
    return await run_in_threadpool(bench.run_benchmark, gene_list, iterations)


@app.get("/api/structure/{pdb_file}")
async def serve_structure(pdb_file: str):
    """Serve a cached PDB structure file (used by the in-browser 3D viewer)."""
    path = (STRUCTURE_DIR / pdb_file).resolve()
    try:
        path.relative_to(STRUCTURE_DIR.resolve())
    except ValueError:
        raise HTTPException(404, "Structure file not found")
    if not path.is_file():
        raise HTTPException(404, "Structure file not found")
    return FileResponse(path, media_type="chemical/x-pdb")


# ---------------------------------------------------------------------------
# One-click downloads: every consolidated artifact, individually downloadable
# ---------------------------------------------------------------------------
def _attachment(content: bytes, filename: str, media_type: str) -> Response:
    return Response(
        content=content,
        media_type=media_type,
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


@app.get("/download/{gene}/structure.pdb")
async def download_structure(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    return _attachment(
        data.pdb_path.read_bytes(),
        f"{data.gene}_{data.uniprot_id}_AlphaFold.pdb",
        "chemical/x-pdb",
    )


@app.get("/download/{gene}/sequence.fasta")
async def download_sequence(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    if not data.sequence:
        raise HTTPException(404, f"No sequence available for {data.gene}.")
    header = (
        f">{data.uniprot_id}|{data.gene} {data.protein_name or ''} "
        f"OS={data.organism or 'Homo sapiens'}"
    ).strip()
    seq = data.sequence
    wrapped = "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60))
    fasta = f"{header}\n{wrapped}\n"
    return _attachment(fasta.encode(), f"{data.gene}_{data.uniprot_id}.fasta", "text/plain")


@app.get("/download/{gene}/mutations.csv")
async def download_mutations(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(
        [
            "mutation",
            "canonical_position",
            "original_position",
            "from_aa",
            "to_aa",
            "wt_match",
            "mapping_status",
            "prevalence_count",
            "cohort_size",
            "frequency",
            "frequency_ci_low",
            "frequency_ci_high",
            "recurrence_score_heuristic",
            "domain",
            "impact",
            "structure_confidence_plddt",
        ]
    )
    for m in data.mutations:
        writer.writerow(
            [
                m.mutation,
                m.position,
                "" if m.original_position is None else m.original_position,
                m.from_aa,
                m.to_aa,
                "" if m.wt_match is None else m.wt_match,
                m.mapping_status,
                m.prevalence,
                "" if m.cohort_size is None else m.cohort_size,
                "" if m.frequency is None else m.frequency,
                "" if m.frequency_ci_low is None else m.frequency_ci_low,
                "" if m.frequency_ci_high is None else m.frequency_ci_high,
                m.selection_intensity,
                m.domain,
                m.impact,
                "" if m.structure_confidence is None else round(m.structure_confidence, 2),
            ]
        )
    return _attachment(buf.getvalue().encode(), f"{data.gene}_mutations.csv", "text/csv")


@app.get("/download/{gene}/domains.csv")
async def download_domains(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["name", "type", "start", "end", "length"])
    for d in data.domains:
        writer.writerow([d["name"], d.get("type", ""), d["start"], d["end"], d["end"] - d["start"] + 1])
    return _attachment(buf.getvalue().encode(), f"{data.gene}_domains.csv", "text/csv")


@app.get("/download/{gene}/plddt.csv")
async def download_plddt(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    if not data.plddt:
        raise HTTPException(404, f"No pLDDT confidence data for {data.gene}.")
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["residue", "plddt"])
    for resi in sorted(data.plddt["per_residue"].keys()):
        writer.writerow([resi, round(data.plddt["per_residue"][resi], 2)])
    return _attachment(buf.getvalue().encode(), f"{data.gene}_plddt.csv", "text/csv")


@app.get("/download/{gene}/uniprot.json")
async def download_uniprot(gene: str):
    data = await run_in_threadpool(build_gene_data, gene)
    if not data.uniprot_entry:
        raise HTTPException(404, f"No UniProt entry cached for {data.gene}.")
    return _attachment(
        json.dumps(data.uniprot_entry, indent=2).encode(),
        f"{data.gene}_{data.uniprot_id}_uniprot.json",
        "application/json",
    )


@app.get("/download/{gene}/bundle.json")
async def download_bundle(gene: str):
    """Consolidated bundle of everything in a single JSON file."""
    data = await run_in_threadpool(build_gene_data, gene)
    bundle = {
        "gene": data.gene,
        "uniprot_id": data.uniprot_id,
        "protein_name": data.protein_name,
        "gene_name": getattr(data, "gene_name", None),
        "organism": data.organism,
        "taxon_id": getattr(data, "taxon_id", None),
        "sequence_length": data.sequence_length,
        "mass_da": getattr(data, "mass_da", None),
        "function": getattr(data, "function", None),
        "keywords": getattr(data, "keywords", None),
        "publications": getattr(data, "publications", None),
        "sequence": data.sequence,
        "structure_file": data.pdb_file,
        "structure_method": "AlphaFold2 computational prediction (not experimental)",
        "structure_stats": getattr(data, "structure_stats", None),
        "aa_composition": getattr(data, "aa_composition", None),
        "mutation_source": data.data_source,
        "residue_mapping": getattr(data, "mapping_summary", None),
        "structure_coverage": getattr(data, "coverage", None),
        "mutations": [m.model_dump() for m in data.mutations],
        "domains": data.domains,
        "structure_quality": _structure_quality_summary(data.plddt),
        "generated_at": data.built_at,
        "citations": DATA_CITATIONS,
    }
    return _attachment(
        json.dumps(bundle, indent=2).encode(),
        f"{data.gene}_consolidated_data.json",
        "application/json",
    )


@app.get("/", response_class=HTMLResponse)
async def index():
    return INDEX_HTML


if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)
