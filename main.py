# Protein Structure and Cancer Mutation Visualization Tool
# ============================================================
#
# This application visualizes cancer-associated mutations
# on AlphaFold-predicted protein structures and consolidates
# protein data pulled from public databases (UniProt, AlphaFold,
# cBioPortal) into individually downloadable files.
#
# Design philosophy:
# - Prioritize correctness and reproducibility
# - Make every piece of consolidated data downloadable in one click
# - Keep logic explicit for research transparency
#
# Anticipated limitations and errors are documented inline.

import csv
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from threading import Lock
from typing import Dict, List, Optional, Tuple

import requests
from fastapi import FastAPI, HTTPException, Query
from fastapi.concurrency import run_in_threadpool
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, HTMLResponse, Response
from pydantic import BaseModel
from requests.adapters import HTTPAdapter

try:
    from urllib3.util.retry import Retry
except Exception:  # pragma: no cover - fallback for older urllib3 bundling
    from requests.packages.urllib3.util.retry import Retry

import numpy as np
import uvicorn

from frontend import INDEX_HTML

APP_VERSION = "2.1.0"

# ---------------------------------------------------------------------------
# Configuration constants
# ---------------------------------------------------------------------------
# Grouped here so behaviour is tunable in one place rather than via magic
# numbers scattered through the code.

# Gene symbol: alphanumeric, common separators, 1-20 chars (e.g. BRCA1, HOXA1)
GENE_PATTERN = re.compile(r"^[A-Za-z0-9_\-]{1,20}$")

# HTTP layer
HTTP_RETRY_TOTAL = 4              # retry attempts for transient failures
HTTP_BACKOFF_FACTOR = 0.6        # exponential backoff between retries (seconds)
HTTP_POOL_SIZE = 20              # connection-pool size for keep-alive reuse
HTTP_TIMEOUT = 15                # default request timeout (seconds)
STRUCTURE_TIMEOUT = 45           # larger timeout for PDB file downloads
CBIO_POST_TIMEOUT = 30           # cBioPortal bulk mutation fetch timeout

# Mutation data
MAX_MUTATIONS = 40               # cap on mutations returned per gene (by recurrence)
WILSON_Z_95 = 1.96               # z-score for a 95% Wilson confidence interval

# Pocket detection defaults (shared by find_mutation_pockets and the API layer)
POCKET_EPS = 10.0                # contact distance threshold (Angstrom)
POCKET_MIN_CLUSTER_SIZE = 3      # minimum residues to call a pocket
POCKET_ITERATIONS = 1000         # Monte-Carlo permutations for significance
POCKET_ALPHA = 0.05              # significance threshold
POCKET_SEQ_GAP = 4               # min sequence separation to count as a 3D contact
POCKET_MIN_PLDDT = 50.0          # exclude residues below this AlphaFold pLDDT
POCKET_RG_MAX = 12.0             # max radius of gyration for a compact pocket
POCKET_EXPOSURE_RADIUS = 10.0    # radius for the contact-number exposure proxy
POCKET_BURIED_CONTACTS = 16      # contact count above which a residue is "buried"
POCKET_MC_SEED = 20240529        # fixed RNG seed -> reproducible p-values
BENCHMARK_ITERATIONS = 500       # default Monte-Carlo iterations for the benchmark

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

# ---------------------------------------------------------------------------
# Reliable HTTP layer
# ---------------------------------------------------------------------------
# A single shared session with connection pooling and automatic retries makes
# data pulls both faster (keep-alive) and more reliable (transient 5xx / rate
# limit responses are retried with exponential backoff instead of failing).

def _build_session() -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=HTTP_RETRY_TOTAL,
        connect=HTTP_RETRY_TOTAL,
        read=HTTP_RETRY_TOTAL,
        backoff_factor=HTTP_BACKOFF_FACTOR,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "POST"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(
        max_retries=retry, pool_connections=HTTP_POOL_SIZE, pool_maxsize=HTTP_POOL_SIZE
    )
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update(
        {"User-Agent": f"ProteinMutationVisualizer/{APP_VERSION} (research tool)"}
    )
    return session


SESSION = _build_session()

# Local cache configuration
# All downloaded artifacts are cached locally to:
# 1. Improve responsiveness
# 2. Ensure reproducibility across sessions
# 3. Avoid hammering upstream APIs
CACHE_DIR = Path("cache")
STRUCTURE_DIR = CACHE_DIR / "structures"
UNIPROT_DIR = CACHE_DIR / "uniprot"
STRUCTURE_DIR.mkdir(parents=True, exist_ok=True)
UNIPROT_DIR.mkdir(parents=True, exist_ok=True)

# In-memory cache of fully assembled per-gene data. Keyed by upper-case gene
# symbol. Guarded by a lock because FastAPI may serve requests concurrently.
_GENE_CACHE: Dict[str, "GeneData"] = {}
_GENE_CACHE_LOCK = Lock()


# ---------------------------------------------------------------------------
# Data models
# ---------------------------------------------------------------------------
class Mutation(BaseModel):
    mutation: str
    position: int
    from_aa: str
    to_aa: str
    # NOTE: ``selection_intensity`` is a coarse heuristic derived from recurrence,
    # kept only as a colour/sort scale. It is NOT a real selection metric - use
    # ``frequency`` and its Wilson CI for any quantitative interpretation.
    selection_intensity: float
    prevalence: int
    domain: str
    impact: str
    # Real per-sample observed mutation frequency in the queried cohort, with a
    # Wilson 95% binomial confidence interval. ``None`` for curated literature
    # hotspots (no defined denominator).
    frequency: Optional[float] = None
    frequency_ci_low: Optional[float] = None
    frequency_ci_high: Optional[float] = None
    cohort_size: Optional[int] = None
    # AlphaFold pLDDT confidence at mutation site (0-100)
    structure_confidence: Optional[float] = None
    # Isoform / residue-numbering reconciliation against the UniProt canonical
    # sequence. ``position`` always refers to the CANONICAL sequence after
    # remapping; ``original_position`` preserves the source (transcript) number.
    original_position: Optional[int] = None
    mapping_status: str = "unknown"  # canonical_match | remapped:<acc> | unmapped | unverifiable | no_sequence
    wt_match: Optional[bool] = None  # True if the wild-type residue is confirmed


class Domain(BaseModel):
    name: str
    start: int
    end: int
    type: str


class VisualizationResponse(BaseModel):
    gene: str
    uniprot_id: str
    protein_name: Optional[str] = None
    organism: Optional[str] = None
    sequence_length: Optional[int] = None
    sequence: Optional[str] = None
    pdb_file: str
    mutations: List[Mutation]
    domains: List[Domain]
    structure_quality: Optional[Dict]
    downloads: Dict[str, str]
    metadata: Dict


# ---------------------------------------------------------------------------
# UniProt: gene resolution + single consolidated entry fetch
# ---------------------------------------------------------------------------
# Curated mapping for common genes (fast, reliable, avoids a network round trip)
CURATED_UNIPROT = {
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


def resolve_uniprot_id(gene: str) -> Optional[str]:
    """Resolve a gene symbol to a reviewed (Swiss-Prot) human UniProt accession.

    Uses the curated mapping first, then falls back to the UniProt search API
    preferring reviewed entries.
    """
    gene_upper = gene.upper()
    if gene_upper in CURATED_UNIPROT:
        return CURATED_UNIPROT[gene_upper]

    try:
        url = (
            "https://rest.uniprot.org/uniprotkb/search"
            f"?query=gene_exact:{gene_upper}+AND+organism_id:9606+AND+reviewed:true"
            "&format=json&size=1&fields=accession"
        )
        r = SESSION.get(url, timeout=HTTP_TIMEOUT)
        if r.ok:
            results = r.json().get("results", [])
            if results:
                return results[0].get("primaryAccession")
        # Fall back to a looser search if the reviewed-only query found nothing
        url = (
            "https://rest.uniprot.org/uniprotkb/search"
            f"?query=gene:{gene_upper}+AND+organism_id:9606"
            "&format=json&size=1&fields=accession"
        )
        r = SESSION.get(url, timeout=HTTP_TIMEOUT)
        if r.ok:
            results = r.json().get("results", [])
            if results:
                return results[0].get("primaryAccession")
    except Exception:
        pass

    return None


def fetch_uniprot_entry(uniprot_id: str) -> Optional[Dict]:
    """Fetch (and disk-cache) the full UniProt entry JSON.

    A single entry contains the sequence, feature/domain annotations, protein
    name and organism, so one request supplies most of what we need.
    """
    cache_file = UNIPROT_DIR / f"{uniprot_id}.json"
    if cache_file.exists():
        try:
            return json.loads(cache_file.read_text())
        except Exception:
            pass  # corrupt cache; re-fetch below

    try:
        url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
        r = SESSION.get(url, timeout=HTTP_TIMEOUT)
        r.raise_for_status()
        data = r.json()
        cache_file.write_text(json.dumps(data))
        return data
    except Exception:
        return None


def parse_uniprot_entry(entry: Optional[Dict]) -> Dict:
    """Extract the fields we use from a UniProt entry JSON."""
    out = {
        "protein_name": None,
        "organism": None,
        "taxon_id": None,
        "gene_name": None,
        "sequence": None,
        "sequence_length": None,
        "mass_da": None,
        "function": None,
        "keywords": [],
        "publications": [],
        "domains": [],
    }
    if not entry:
        return out

    try:
        desc = entry.get("proteinDescription", {})
        rec = desc.get("recommendedName") or {}
        out["protein_name"] = (rec.get("fullName") or {}).get("value")
    except Exception:
        pass

    try:
        org = entry.get("organism", {})
        out["organism"] = org.get("scientificName")
        out["taxon_id"] = org.get("taxonId")
    except Exception:
        pass

    try:
        genes = entry.get("genes", [])
        if genes:
            out["gene_name"] = (genes[0].get("geneName") or {}).get("value")
    except Exception:
        pass

    seq = entry.get("sequence", {})
    out["sequence"] = seq.get("value")
    out["sequence_length"] = seq.get("length")
    out["mass_da"] = seq.get("molWeight")

    # Functional summary (first FUNCTION comment).
    try:
        for c in entry.get("comments", []):
            if c.get("commentType") == "FUNCTION":
                texts = c.get("texts", [])
                if texts:
                    out["function"] = texts[0].get("value")
                break
    except Exception:
        pass

    # Keywords (biological process / molecular function tags).
    try:
        out["keywords"] = [
            k.get("name") for k in entry.get("keywords", []) if k.get("name")
        ][:20]
    except Exception:
        pass

    # Literature references with resolvable PubMed IDs (real, citeable sources).
    try:
        pubs = []
        for ref in entry.get("references", []):
            cit = ref.get("citation", {})
            title = cit.get("title")
            if not title:
                continue
            pmid = None
            for x in cit.get("citationCrossReferences", []):
                if x.get("database") == "PubMed":
                    pmid = x.get("id")
                    break
            authors = cit.get("authors", []) or []
            pubs.append(
                {
                    "title": title,
                    "authors": authors[:6],
                    "author_overflow": max(0, len(authors) - 6),
                    "journal": cit.get("journal"),
                    "date": cit.get("publicationDate"),
                    "pmid": pmid,
                }
            )
        out["publications"] = pubs[:25]
    except Exception:
        pass

    domains = []
    for feature in entry.get("features", []):
        if feature.get("type") in ("Domain", "Region", "Motif", "DOMAIN", "REGION", "MOTIF"):
            loc = feature.get("location", {})
            start = (loc.get("start") or {}).get("value")
            end = (loc.get("end") or {}).get("value")
            if start and end:
                domains.append(
                    {
                        "name": feature.get("description", "Unnamed feature"),
                        "start": int(start),
                        "end": int(end),
                        "type": feature.get("type", "Region").title(),
                    }
                )
    out["domains"] = domains
    return out


def map_domain(position: int, domains: List[Dict]) -> str:
    for d in domains:
        if d["start"] <= position <= d["end"]:
            return d["name"]
    return "Unannotated region"


# ---------------------------------------------------------------------------
# Isoform / residue-numbering reconciliation
# ---------------------------------------------------------------------------
# cBioPortal reports protein changes against a particular transcript/isoform,
# while the AlphaFold model and the domain annotations we use follow the UniProt
# CANONICAL sequence. When those differ, a position like "175" can refer to a
# different residue in each numbering scheme, silently mapping a mutation onto
# the wrong residue of the 3D structure. We therefore (a) verify the wild-type
# residue at every position against the canonical sequence and (b) when it does
# not match, look for the source isoform and remap the position to canonical
# coordinates via local sequence-context anchoring.
_STD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def fetch_uniprot_isoforms(uniprot_id: str) -> List[Tuple[str, str]]:
    """Fetch (and disk-cache) all isoform sequences for an accession.

    Returns a list of (isoform_accession, sequence). Includes the canonical
    sequence. Used only as a fallback when canonical validation fails, so the
    extra request is avoided for the common (all-match) case.
    """
    cache_file = UNIPROT_DIR / f"{uniprot_id}_isoforms.fasta"
    text = None
    if cache_file.exists():
        try:
            text = cache_file.read_text()
        except Exception:
            text = None
    if text is None:
        try:
            url = (
                f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
                "?includeIsoform=true"
            )
            r = SESSION.get(url, timeout=HTTP_TIMEOUT)
            r.raise_for_status()
            text = r.text
            cache_file.write_text(text)
        except Exception:
            return []

    isoforms: List[Tuple[str, str]] = []
    acc = None
    seq_parts: List[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc is not None:
                isoforms.append((acc, "".join(seq_parts)))
            parts = line[1:].split("|")
            acc = parts[1] if len(parts) >= 2 else line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line.strip())
    if acc is not None:
        isoforms.append((acc, "".join(seq_parts)))
    return isoforms


def _anchor_map(src_seq: str, pos: int, canonical_seq: str, from_aa: str) -> Optional[int]:
    """Map ``pos`` (1-based, in ``src_seq``) onto ``canonical_seq`` using the
    unique local sequence context around the position.

    Isoforms differ by block insertions/deletions, so the residues flanking a
    position are usually identical in both sequences except right at an
    indel boundary. We find the flanking window's unique location in the
    canonical sequence and read off the corresponding position.
    """
    p0 = pos - 1
    if p0 < 0 or p0 >= len(src_seq):
        return None
    for flank in (12, 8, 5):
        left = max(0, p0 - flank)
        right = min(len(src_seq), p0 + flank + 1)
        window = src_seq[left:right]
        if len(window) < 3:
            continue
        anchor = p0 - left
        first = canonical_seq.find(window)
        if first == -1:
            continue
        if canonical_seq.find(window, first + 1) != -1:
            continue  # ambiguous: window occurs more than once
        mapped = first + anchor + 1
        if 1 <= mapped <= len(canonical_seq) and canonical_seq[mapped - 1] == from_aa:
            return mapped
    return None


def remap_mutations(
    mutations: List["Mutation"], canonical_seq: Optional[str], uniprot_id: str
) -> Dict:
    """Validate and, where needed, remap every mutation onto the UniProt
    canonical sequence in place. Returns a summary of the outcome.

    Sets, per mutation: ``mapping_status``, ``wt_match`` and (if moved)
    ``original_position`` while updating ``position`` to canonical coordinates.
    """
    summary = {
        "total": len(mutations),
        "canonical_match": 0,
        "remapped": 0,
        "unmapped": 0,
        "unverifiable": 0,
        "no_sequence": 0,
    }
    if not canonical_seq:
        for m in mutations:
            m.mapping_status = "no_sequence"
            m.wt_match = None
        summary["no_sequence"] = len(mutations)
        return summary

    L = len(canonical_seq)
    isoforms: Optional[List[Tuple[str, str]]] = None  # fetched lazily

    for m in mutations:
        from_aa = (m.from_aa or "").upper()
        if from_aa not in _STD_AA or m.position < 1:
            # Truncating/splice/odd nomenclature: cannot verify a WT residue.
            m.mapping_status = "unverifiable"
            m.wt_match = None
            summary["unverifiable"] += 1
            continue

        if m.position <= L and canonical_seq[m.position - 1] == from_aa:
            m.mapping_status = "canonical_match"
            m.wt_match = True
            summary["canonical_match"] += 1
            continue

        # Wild-type mismatch -> try to remap from a matching isoform.
        if isoforms is None:
            isoforms = fetch_uniprot_isoforms(uniprot_id) or []

        mapped = None
        source_acc = None
        for acc, seq in isoforms:
            if seq == canonical_seq:
                continue  # canonical already failed above
            if m.position <= len(seq) and seq[m.position - 1] == from_aa:
                cand = _anchor_map(seq, m.position, canonical_seq, from_aa)
                if cand is not None:
                    mapped = cand
                    source_acc = acc
                    break

        if mapped is not None:
            m.original_position = m.position
            m.position = mapped
            m.mapping_status = f"remapped:{source_acc}"
            m.wt_match = True
            summary["remapped"] += 1
        else:
            m.mapping_status = "unmapped"
            m.wt_match = False
            summary["unmapped"] += 1

    return summary


# ---------------------------------------------------------------------------
# AlphaFold structure handling
# ---------------------------------------------------------------------------
def fetch_alphafold_structure(uniprot_id: str) -> Optional[Path]:
    """Download the AlphaFold structure if not already cached.

    Anticipated failure modes:
    - Network timeout (mitigated by retrying session)
    - AlphaFold DB missing entry
    - UniProt accession deprecated
    """
    pdb_path = STRUCTURE_DIR / f"AF-{uniprot_id}-F1-model_v4.pdb"
    if pdb_path.exists() and pdb_path.stat().st_size > 0:
        return pdb_path

    # Try the AlphaFold prediction API first (returns a direct pdbUrl).
    try:
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
        r = SESSION.get(api_url, timeout=HTTP_TIMEOUT)
        if r.ok:
            data = r.json()
            if data:
                pdb_url = data[0].get("pdbUrl")
                if pdb_url:
                    pdb_response = SESSION.get(pdb_url, timeout=STRUCTURE_TIMEOUT)
                    if pdb_response.status_code == 200 and pdb_response.content:
                        pdb_path.write_bytes(pdb_response.content)
                        return pdb_path
    except Exception:
        pass

    # Fallback to the conventional direct file URL.
    try:
        url = f"https://alphafold.ebi.ac.uk/files/{pdb_path.name}"
        r = SESSION.get(url, timeout=STRUCTURE_TIMEOUT)
        if r.status_code == 200 and r.content:
            pdb_path.write_bytes(r.content)
            return pdb_path
    except Exception:
        pass

    return None


def extract_plddt_scores(pdb_file: Path) -> Optional[Dict]:
    """AlphaFold encodes pLDDT confidence in the B-factor column.

    Returns per-residue scores plus summary statistics.
    """
    scores: Dict[int, float] = {}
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
    n = len(values)
    # AlphaFold's standard pLDDT confidence bands (EBI/DeepMind convention).
    very_high = sum(v > 90 for v in values)
    confident = sum(70 < v <= 90 for v in values)
    low = sum(50 < v <= 70 for v in values)
    very_low = sum(v <= 50 for v in values)
    return {
        "per_residue": scores,
        "average": sum(values) / n,
        "min": min(values),
        "max": max(values),
        "residues": n,
        "high_confidence_fraction": very_high / n,
        "confidence_bins": {
            "very_high": very_high,   # pLDDT > 90
            "confident": confident,   # 70-90
            "low": low,               # 50-70
            "very_low": very_low,     # <= 50
        },
    }


def parse_structure_stats(pdb_file: Path) -> Dict:
    """Count atoms, residues, chains and heteroatoms in a PDB file.

    Used for the 'Live stats' / composition panel. AlphaFold models are a
    single predicted chain, but we count generically so the numbers are always
    read from the actual file rather than assumed.
    """
    atoms = 0
    hetatms = 0
    chains = set()
    residues = set()
    try:
        with open(pdb_file) as f:
            for line in f:
                if line.startswith("ATOM"):
                    atoms += 1
                    chain = line[21:22].strip() or "A"
                    chains.add(chain)
                    residues.add((chain, line[22:26].strip()))
                elif line.startswith("HETATM"):
                    hetatms += 1
    except Exception:
        return {"atoms": 0, "residues": 0, "chains": 0, "hetatms": 0}
    return {
        "atoms": atoms,
        "residues": len(residues),
        "chains": len(chains),
        "hetatms": hetatms,
    }


def amino_acid_composition(sequence: Optional[str]) -> List[Dict]:
    """Per-residue-type composition of the canonical sequence (count + percent),
    sorted most-frequent first. Purely derived from the sequence, no network."""
    if not sequence:
        return []
    total = len(sequence)
    counts: Dict[str, int] = {}
    for ch in sequence.upper():
        counts[ch] = counts.get(ch, 0) + 1
    return [
        {"aa": aa, "count": c, "percent": round(100.0 * c / total, 1)}
        for aa, c in sorted(counts.items(), key=lambda x: x[1], reverse=True)
    ]


def parse_ca_coordinates(pdb_file: Path) -> Dict[int, Tuple[float, float, float]]:
    """Return a {residue_number: (x, y, z)} map of C-alpha atom coordinates.

    C-alpha atoms give one representative point per residue, which is what we
    use for spatial clustering of mutations.
    """
    coords: Dict[int, Tuple[float, float, float]] = {}
    try:
        with open(pdb_file) as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    resi = int(line[22:26])
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coords.setdefault(resi, (x, y, z))
    except Exception:
        return {}
    return coords


# ---------------------------------------------------------------------------
# Mutation data (cBioPortal live + curated fallback)
# ---------------------------------------------------------------------------
def wilson_ci(k: int, n: int, z: float = WILSON_Z_95) -> Tuple[float, float]:
    """Wilson score 95% confidence interval for a binomial proportion k/n.

    Preferred over the naive normal approximation because it is well-behaved for
    small counts and proportions near 0 - exactly the regime of rare cancer
    mutation frequencies. Returns (low, high) as fractions in [0, 1].
    """
    if n <= 0:
        return (0.0, 0.0)
    phat = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (phat + z2 / (2 * n)) / denom
    margin = (z * ((phat * (1 - phat) / n + z2 / (4 * n * n)) ** 0.5)) / denom
    return (max(0.0, center - margin), min(1.0, center + margin))


# cBioPortal mutation sources: (sample_list_id, molecular_profile_id)
CBIOPORTAL_MUTATION_SOURCES = [
    ("msk_impact_2017_all", "msk_impact_2017_mutations"),
    ("brca_tcga_all", "brca_tcga_mutations"),
    ("luad_tcga_all", "luad_tcga_mutations"),
    ("coadread_tcga_all", "coadread_tcga_mutations"),
]


def fetch_cbio_mutations(gene: str) -> Optional[List[Mutation]]:
    """Query cBioPortal for real mutation data; returns None if all fail."""
    try:
        base_url = "https://www.cbioportal.org/api"

        gene_url = f"{base_url}/genes/{gene}"
        r = SESSION.get(gene_url, timeout=HTTP_TIMEOUT)
        if not r.ok:
            return None
        entrez_id = r.json().get("entrezGeneId")
        if not entrez_id:
            return None

        mutation_counts: Dict[str, int] = {}
        total_samples = 0  # pooled denominator across the studies we actually use
        for sample_list_id, molecular_profile_id in CBIOPORTAL_MUTATION_SOURCES:
            try:
                # Cohort size for this study (denominator for the frequency).
                sc = SESSION.get(f"{base_url}/sample-lists/{sample_list_id}", timeout=HTTP_TIMEOUT)
                sample_count = sc.json().get("sampleCount") if sc.ok else None
                if not sample_count:
                    # Without a denominator we cannot compute an honest
                    # frequency, so skip this study entirely (keep numerator and
                    # denominator consistent).
                    continue

                url = f"{base_url}/molecular-profiles/{molecular_profile_id}/mutations/fetch"
                payload = {"sampleListId": sample_list_id, "entrezGeneIds": [entrez_id]}
                r = SESSION.post(
                    url,
                    json=payload,
                    headers={"Content-Type": "application/json"},
                    timeout=CBIO_POST_TIMEOUT,
                )
                if not r.ok:
                    continue

                total_samples += sample_count
                for mut in r.json():
                    protein_change = (
                        mut.get("proteinChange") or mut.get("aminoAcidChange") or ""
                    )
                    if protein_change and protein_change.upper() != "NULL":
                        mutation_counts[protein_change] = (
                            mutation_counts.get(protein_change, 0) + 1
                        )
            except Exception:
                continue

        if not mutation_counts or total_samples <= 0:
            return None

        result: List[Mutation] = []
        for protein_change, count in sorted(
            mutation_counts.items(), key=lambda x: x[1], reverse=True
        )[:MAX_MUTATIONS]:
            pos_match = "".join(c for c in str(protein_change) if c.isdigit())
            position = int(pos_match) if pos_match else 0
            if position == 0:
                continue

            # Real observed per-sample frequency + Wilson 95% CI.
            frequency = count / total_samples
            ci_lo, ci_hi = wilson_ci(count, total_samples)

            # Heuristic colour/sort scale only (NOT a selection metric).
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
                    prevalence=count,
                    domain="Unknown",
                    impact="Unknown",
                    frequency=round(frequency, 6),
                    frequency_ci_low=round(ci_lo, 6),
                    frequency_ci_high=round(ci_hi, 6),
                    cohort_size=total_samples,
                )
            )

        return result or None
    except Exception:
        return None


def has_curated_mutations(gene: str) -> bool:
    return gene.upper() in {"TP53", "KRAS", "PIK3CA", "BRAF", "EGFR", "PTEN"}


def curated_mutations(gene: str) -> List[Mutation]:
    """High-confidence, well-established cancer driver hotspots."""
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
        muts.append(
            Mutation(
                mutation=m[0],
                position=m[1],
                from_aa=m[2],
                to_aa=m[3],
                selection_intensity=intensity,
                prevalence=m[5],
                domain=m[6],
                impact=m[7],
            )
        )
    return muts


# ---------------------------------------------------------------------------
# Consolidated per-gene data assembly (single source of truth + cache)
# ---------------------------------------------------------------------------
class GeneData:
    """Everything we know about a gene, assembled once and reused for the
    visualization response, every download, and the pocket analysis."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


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


# ---------------------------------------------------------------------------
# Mutation pocket / cluster detection
# ---------------------------------------------------------------------------
def _single_linkage_clusters(
    point_indices, coords_arr: np.ndarray, eps: float, residue_numbers=None, seq_gap=0
):
    """Group point indices into clusters where any pair within ``eps`` Angstroms
    is connected (single-linkage via union-find). Returns a list of lists of the
    supplied indices.

    If ``residue_numbers`` and ``seq_gap`` are supplied, two residues are only
    treated as a spatial contact when they are separated by more than ``seq_gap``
    positions in sequence. This removes the trivial case where backbone-adjacent
    residues (~3.8 A apart by construction) "cluster" merely because they are
    neighbours in the chain rather than forming a genuine 3D (tertiary) pocket.
    """
    idx = list(point_indices)
    n = len(idx)
    if n == 0:
        return []
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    pts = coords_arr[idx]  # (n, 3)
    resn = None
    if residue_numbers is not None and seq_gap > 0:
        resn = [int(residue_numbers[i]) for i in idx]
    for i in range(n):
        d = np.sqrt(((pts[i] - pts) ** 2).sum(axis=1))
        for j in range(i + 1, n):
            if d[j] <= eps:
                if resn is not None and abs(resn[i] - resn[j]) <= seq_gap:
                    continue  # sequence-adjacent: not a tertiary contact (#1)
                union(i, j)

    groups: Dict[int, List[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(idx[i])
    return list(groups.values())


def _radius_of_gyration(pts: np.ndarray) -> float:
    """Compactness measure: RMS distance of points from their centroid.
    Small = globular/compact (pocket-like); large = elongated/diffuse (#5)."""
    if len(pts) < 2:
        return 0.0
    centroid = pts.mean(axis=0)
    return float(np.sqrt(((pts - centroid) ** 2).sum(axis=1).mean()))


def compute_contact_numbers(coords_arr: np.ndarray, radius: float = 10.0) -> np.ndarray:
    """Burial proxy: number of C-alpha neighbours within ``radius`` of each
    residue. Buried core residues have many neighbours; surface-exposed
    ("reachable") residues have few. A lightweight, dependency-free stand-in for
    solvent-accessible surface area used to flag which areas are reachable."""
    n = len(coords_arr)
    counts = np.zeros(n, dtype=int)
    for i in range(n):
        d = np.sqrt(((coords_arr[i] - coords_arr) ** 2).sum(axis=1))
        counts[i] = int(np.sum(d <= radius)) - 1  # exclude self
    return counts


def find_mutation_pockets(
    data: GeneData,
    eps: float = POCKET_EPS,
    min_cluster_size: int = POCKET_MIN_CLUSTER_SIZE,
    iterations: int = POCKET_ITERATIONS,
    alpha: float = POCKET_ALPHA,
    seq_gap: int = POCKET_SEQ_GAP,
    min_plddt: float = POCKET_MIN_PLDDT,
    rg_max: float = POCKET_RG_MAX,
    exposure_radius: float = POCKET_EXPOSURE_RADIUS,
    buried_contacts: int = POCKET_BURIED_CONTACTS,
) -> Dict:
    """Detect compact spatial clusters ("pockets") of mutated residues and
    assign a confidence via a prevalence-weighted Monte-Carlo permutation test.

    Refinements over a naive proximity test:
      #1 Sequence-gap filter: backbone-adjacent residues do not count as a
         contact, so only genuine *tertiary* (3D) clustering is detected.
      #3 pLDDT filter: residues whose AlphaFold confidence is below ``min_plddt``
         are excluded - their coordinates are unreliable.
      #5 Compactness filter: a single-linkage cluster is kept only if its radius
         of gyration is <= ``rg_max``, rejecting elongated/chained groups.
      #7 Prevalence weighting: the test statistic is the summed mutation
         recurrence (prevalence) within a cluster, not just the residue count,
         so recurrent hotspots drive significance.

    Also reports, for each pocket, whether it is surface-*reachable* using a
    coarse contact-number exposure proxy (no SASA dependency).
    """
    coords = parse_ca_coordinates(data.pdb_path)
    base = {
        "gene": data.gene,
        "eps_angstrom": eps,
        "min_cluster_size": min_cluster_size,
        "iterations": iterations,
        "alpha": alpha,
        "seq_gap": seq_gap,
        "min_plddt": min_plddt,
        "rg_max": rg_max,
        "exposure_radius": exposure_radius,
        "clusters": [],
        "significant": False,
    }

    if not coords:
        base["verdict"] = "Could not read structure coordinates; analysis unavailable."
        base["status"] = "error"
        return base

    # Contact numbers (burial / reachability) are computed over EVERY residue,
    # since a residue's neighbours include the whole fold, not just the pool.
    all_residues = sorted(coords.keys())
    full_arr = np.array([coords[r] for r in all_residues], dtype=float)
    full_idx = {r: i for i, r in enumerate(all_residues)}
    contact_numbers = compute_contact_numbers(full_arr, radius=exposure_radius)

    def is_reachable(residue: int) -> bool:
        return bool(contact_numbers[full_idx[residue]] <= buried_contacts)

    # Clustering pool: only residues with reliable coordinates (#3).
    plddt = data.plddt["per_residue"] if data.plddt else None
    if plddt is not None:
        pool_residues = [r for r in all_residues if plddt.get(r, 0.0) >= min_plddt]
    else:
        pool_residues = list(all_residues)

    residue_list = pool_residues
    coords_arr = np.array([coords[r] for r in residue_list], dtype=float)
    residue_numbers = np.array(residue_list, dtype=int)
    resi_to_idx = {r: i for i, r in enumerate(residue_list)}

    # Aggregate mutations by position (only those on reliable, modelled residues).
    # Only mutations whose wild-type residue is confirmed against the canonical
    # sequence (canonical_match or successfully remapped) are trusted for 3D
    # analysis - unvalidated positions could point at the wrong residue.
    mut_by_pos: Dict[int, List[Mutation]] = {}
    excluded_mut_lowconf = 0
    excluded_mut_unmodelled = 0
    excluded_mut_unvalidated = 0
    for m in data.mutations:
        if not getattr(m, "wt_match", None):
            excluded_mut_unvalidated += 1
            continue
        if m.position in resi_to_idx:
            mut_by_pos.setdefault(m.position, []).append(m)
        elif m.position in full_idx:
            excluded_mut_lowconf += 1
        else:
            excluded_mut_unmodelled += 1

    present_positions = sorted(mut_by_pos.keys())
    n = len(present_positions)
    base["n_mutations_total"] = len(data.mutations)
    base["n_mutations_in_structure"] = n
    base["n_excluded_low_confidence"] = excluded_mut_lowconf
    base["n_excluded_unmodelled"] = excluded_mut_unmodelled
    base["n_excluded_unvalidated"] = excluded_mut_unvalidated

    if n < min_cluster_size:
        base["status"] = "insufficient_data"
        base["verdict"] = (
            f"Only {n} mutation(s) map onto reliable structure (pLDDT >= "
            f"{min_plddt:.0f}) - need at least {min_cluster_size} to define a "
            "pocket. No pocket analysis possible."
        )
        return base

    weights = np.array(
        [sum(mt.prevalence for mt in mut_by_pos[p]) for p in present_positions],
        dtype=float,
    )
    observed_indices = [resi_to_idx[p] for p in present_positions]
    weight_of_index = {resi_to_idx[p]: weights[k] for k, p in enumerate(present_positions)}

    def qualifying(indices, weight_map):
        """Compact, sequence-distal clusters as (group, rg, total_weight)."""
        groups = _single_linkage_clusters(
            indices, coords_arr, eps, residue_numbers=residue_numbers, seq_gap=seq_gap
        )
        out = []
        for g in groups:
            if len(g) < min_cluster_size:
                continue
            rg = _radius_of_gyration(coords_arr[g])
            if rg > rg_max:  # reject elongated/chained groups (#5)
                continue
            tw = float(sum(weight_map[i] for i in g))
            out.append((g, rg, tw))
        return out

    observed = qualifying(observed_indices, weight_of_index)
    observed_stat = max((tw for _, _, tw in observed), default=0.0)
    observed_max_size = max((len(g) for g, _, _ in observed), default=0)

    # Prevalence-weighted Monte-Carlo null (#7): place the same prevalence-
    # weighted mutations at random reliable positions and recompute the statistic.
    rng = np.random.default_rng(POCKET_MC_SEED)
    pool_indices = np.arange(len(residue_list))
    null_stat = np.zeros(iterations)
    for k in range(iterations):
        samp = rng.choice(pool_indices, size=n, replace=False)
        wmap = {int(samp[t]): weights[t] for t in range(n)}
        quals = qualifying(samp.tolist(), wmap)
        null_stat[k] = max((tw for _, _, tw in quals), default=0.0)

    def p_for_weight(w: float) -> float:
        return float((np.sum(null_stat >= w) + 1) / (iterations + 1))

    # Detailed per-pocket report, strongest (highest recurrence) first.
    clusters_out = []
    observed.sort(key=lambda t: t[2], reverse=True)
    for ci, (group, rg, tw) in enumerate(observed, start=1):
        positions = [residue_list[i] for i in group]
        pts = coords_arr[group]
        centroid = pts.mean(axis=0)
        d_to_centroid = np.sqrt(((pts - centroid) ** 2).sum(axis=1))
        radius = float(d_to_centroid.max())
        center_residue = int(positions[int(np.argmin(d_to_centroid))])
        if len(group) > 1:
            dd = [
                float(np.linalg.norm(pts[a] - pts[b]))
                for a in range(len(group))
                for b in range(a + 1, len(group))
            ]
            mean_pairwise = sum(dd) / len(dd)
        else:
            mean_pairwise = 0.0

        members = []
        reachable_count = 0
        for pos in positions:
            reach = is_reachable(pos)
            if reach:
                reachable_count += 1
            for mt in mut_by_pos[pos]:
                members.append({
                    "mutation": mt.mutation,
                    "position": mt.position,
                    "prevalence": mt.prevalence,
                    "impact": mt.impact,
                    "domain": mt.domain,
                    "reachable": reach,
                })
        exposed_fraction = reachable_count / len(positions)
        p_val = p_for_weight(tw)
        clusters_out.append({
            "id": ci,
            "size": len(group),
            "positions": positions,
            "center_residue": center_residue,
            "radius_angstrom": round(radius, 2),
            "radius_of_gyration": round(rg, 2),
            "mean_pairwise_distance": round(mean_pairwise, 2),
            "total_prevalence": int(tw),
            "exposed_fraction": round(exposed_fraction, 2),
            "surface_accessible": exposed_fraction >= 0.5,
            "p_value": round(p_val, 4),
            "confidence_pct": round((1 - p_val) * 100, 1),
            "significant": p_val <= alpha,
            "members": sorted(members, key=lambda x: x["position"]),
        })

    overall_p = p_for_weight(observed_stat) if observed_stat > 0 else 1.0
    significant_clusters = [c for c in clusters_out if c["significant"]]
    is_significant = bool(significant_clusters)

    base["clusters"] = clusters_out
    base["observed_max_cluster_size"] = int(observed_max_size)
    base["null_mean_max_weight"] = round(float(null_stat.mean()), 2)
    base["p_value"] = round(overall_p, 4)
    base["significant"] = is_significant
    base["status"] = "ok"

    if is_significant:
        best = significant_clusters[0]
        base["confidence_pct"] = best["confidence_pct"]
        reach_txt = (
            "surface-reachable" if best["surface_accessible"]
            else "mostly buried (less accessible)"
        )
        base["verdict"] = (
            f"{len(significant_clusters)} significant mutation pocket(s) detected. "
            f"Top pocket: {best['size']} residues, total recurrence "
            f"{best['total_prevalence']}, Rg {best['radius_of_gyration']} A "
            f"(p={best['p_value']}, {best['confidence_pct']}% confidence) - "
            f"{reach_txt}. Tertiary clustering this strong is unlikely by chance."
        )
    else:
        # Confident negative: observed clustering is within the random range.
        no_pocket_conf = round(min(overall_p, 1.0) * 100, 1)
        base["confidence_pct"] = no_pocket_conf
        base["verdict"] = (
            "No statistically significant mutation pockets found. After removing "
            "sequence-adjacent and low-confidence residues, the observed "
            "prevalence-weighted clustering is consistent with random placement "
            f"(p={round(overall_p, 4)}). We are ~{no_pocket_conf}% confident the "
            "mutations are not spatially enriched into a compact pocket."
        )

    return base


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
            "structure_source": "AlphaFold Database (Jumper et al. 2021)",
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
            "citations": [
                "Jumper et al. (2021) Nature 596:583-589",
                "Gao et al. (2013) Sci Signal 6:pl1",
                "Cerami et al. (2012) Cancer Discov 2:401-404",
            ],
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
    """User-triggered mutation pocket / cluster detection with a confidence
    level. Not called automatically on gene lookup."""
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
        None, description="Comma-separated genes; default = full validation panel"
    ),
    iterations: int = Query(BENCHMARK_ITERATIONS, ge=100, le=5000),
):
    """Validation benchmark: does pocket detection recover independently
    established cancer hotspots (cancerhotspots.org / 3dhotspots.org)?

    Runs the live tool over a panel of driver genes and reports detection rate
    and hotspot recall. Imported lazily to avoid a circular import.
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
        "citations": [
            "Jumper et al. (2021) Nature 596:583-589",
            "Gao et al. (2013) Sci Signal 6:pl1",
            "Cerami et al. (2012) Cancer Discov 2:401-404",
            "UniProt Consortium (2023) Nucleic Acids Res 51:D523-D531",
        ],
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
