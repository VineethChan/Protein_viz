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

from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import HTMLResponse, FileResponse, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.concurrency import run_in_threadpool
from pydantic import BaseModel
from typing import List, Dict, Optional, Tuple
from pathlib import Path
from datetime import datetime
from threading import Lock
import io
import csv
import json
import re
import requests
from requests.adapters import HTTPAdapter

try:
    from urllib3.util.retry import Retry
except Exception:  # pragma: no cover - fallback for older urllib3 bundling
    from requests.packages.urllib3.util.retry import Retry

import numpy as np
import uvicorn

# Gene symbol: alphanumeric, common separators, 1-20 chars (e.g. BRCA1, HOXA1)
GENE_PATTERN = re.compile(r"^[A-Za-z0-9_\-]{1,20}$")

# App initialization
app = FastAPI(
    title="Protein Mutation Visualizer",
    description="Consolidate and visualize cancer mutations on AlphaFold protein structures",
    version="2.0",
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
        total=4,
        connect=4,
        read=4,
        backoff_factor=0.6,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "POST"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=20, pool_maxsize=20)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update(
        {"User-Agent": "ProteinMutationVisualizer/2.0 (research tool)"}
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
        r = SESSION.get(url, timeout=15)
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
        r = SESSION.get(url, timeout=15)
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
        r = SESSION.get(url, timeout=15)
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
        "sequence": None,
        "sequence_length": None,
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
        out["organism"] = entry.get("organism", {}).get("scientificName")
    except Exception:
        pass

    seq = entry.get("sequence", {})
    out["sequence"] = seq.get("value")
    out["sequence_length"] = seq.get("length")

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
            r = SESSION.get(url, timeout=15)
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
        r = SESSION.get(api_url, timeout=15)
        if r.ok:
            data = r.json()
            if data:
                pdb_url = data[0].get("pdbUrl")
                if pdb_url:
                    pdb_response = SESSION.get(pdb_url, timeout=45)
                    if pdb_response.status_code == 200 and pdb_response.content:
                        pdb_path.write_bytes(pdb_response.content)
                        return pdb_path
    except Exception:
        pass

    # Fallback to the conventional direct file URL.
    try:
        url = f"https://alphafold.ebi.ac.uk/files/{pdb_path.name}"
        r = SESSION.get(url, timeout=45)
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
    return {
        "per_residue": scores,
        "average": sum(values) / len(values),
        "min": min(values),
        "max": max(values),
        "residues": len(values),
        "high_confidence_fraction": sum(v > 90 for v in values) / len(values),
    }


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
def wilson_ci(k: int, n: int, z: float = 1.96) -> Tuple[float, float]:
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
        r = SESSION.get(gene_url, timeout=15)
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
                sc = SESSION.get(f"{base_url}/sample-lists/{sample_list_id}", timeout=15)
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
                    timeout=30,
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
        )[:40]:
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
        sequence=parsed["sequence"],
        sequence_length=parsed["sequence_length"],
        pdb_path=pdb,
        pdb_file=pdb.name,
        mutations=mutations,
        domains=domains,
        plddt=confidence,
        uniprot_entry=entry,
        data_source=data_source,
        mapping_summary=mapping_summary,
        coverage=coverage,
        built_at=datetime.utcnow().isoformat(),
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
    eps: float = 10.0,
    min_cluster_size: int = 3,
    iterations: int = 1000,
    alpha: float = 0.05,
    seq_gap: int = 4,
    min_plddt: float = 50.0,
    rg_max: float = 12.0,
    exposure_radius: float = 10.0,
    buried_contacts: int = 16,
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
    rng = np.random.default_rng(20240529)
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
        pdb_file=data.pdb_file,
        mutations=data.mutations,
        domains=[Domain(**d) for d in data.domains],
        structure_quality=_structure_quality_summary(data.plddt),
        downloads=_download_links(data.gene),
        metadata={
            "mutation_source": data.data_source,
            "structure_source": "AlphaFold Database (Jumper et al. 2021)",
            "domain_source": "UniProt Knowledgebase",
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
    eps: float = Query(10.0, ge=4.0, le=25.0, description="Contact distance threshold (Angstrom)"),
    min_cluster_size: int = Query(3, ge=2, le=10),
    iterations: int = Query(1000, ge=100, le=5000),
    seq_gap: int = Query(4, ge=0, le=20, description="Min sequence separation to count as a 3D contact (#1)"),
    min_plddt: float = Query(50.0, ge=0.0, le=100.0, description="Exclude residues below this AlphaFold pLDDT (#3)"),
    rg_max: float = Query(12.0, ge=4.0, le=40.0, description="Max radius of gyration for a compact pocket (#5)"),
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
    iterations: int = Query(500, ge=100, le=5000),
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
        "organism": data.organism,
        "sequence_length": data.sequence_length,
        "sequence": data.sequence,
        "structure_file": data.pdb_file,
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


# Frontend
INDEX_HTML = """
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
  max-height:94vh;
  overflow-y:auto;
  border-radius:8px;
  box-shadow:0 2px 8px rgba(0,0,0,0.2);
  max-width:360px;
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
.controls button.pocket-btn { background:#8e44ad; }
.controls button.pocket-btn:hover { background:#7d3c98; }
.section-label { font-size:12px; text-transform:uppercase; letter-spacing:0.5px; color:#95a5a6; margin:12px 0 4px; }
.download-grid { display:flex; flex-wrap:wrap; gap:4px; }
.download-grid button { background:#16a085; font-size:12px; padding:6px 9px; }
.download-grid button:hover { background:#138d75; }
.download-grid button.bundle { background:#e67e22; }
.download-grid button.bundle:hover { background:#ca6f1e; }
.collapsible-header {
  display:flex;
  align-items:center;
  justify-content:space-between;
  cursor:pointer;
  padding:8px 0;
  font-size:17px;
  font-weight:bold;
  user-select:none;
}
.collapsible-header:hover { opacity:0.8; }
.collapsible-header .toggle-icon { font-size:14px; transition:transform 0.2s; }
.panel { overflow-y:auto; overflow-x:hidden; max-height:360px; transition:max-height 0.3s ease; }
.panel.collapsed { max-height:0 !important; overflow:hidden !important; }
.mutation {
  cursor:pointer;
  padding:10px;
  border-bottom:1px solid #eee;
  font-size:16px;
}
body.dark-mode .mutation { border-color:#444; }
.mutation:hover { background:#f0f0f0; }
body.dark-mode .mutation:hover { background:#3d3d3d; }
.mutation.in-pocket { border-left:4px solid #8e44ad; }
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
.map-badge {
  display:inline-block;
  padding:2px 6px;
  border-radius:3px;
  font-size:11px;
  margin-left:6px;
  vertical-align:middle;
}
.map-remap { background:#d1ecf1; color:#0c5460; }
body.dark-mode .map-remap { background:#0c3a44; color:#a8dbe4; }
.map-unmapped { background:#f8d7da; color:#721c24; }
body.dark-mode .map-unmapped { background:#5c1a1f; color:#f5c6cb; }
.map-unver { background:#e2e3e5; color:#383d41; }
body.dark-mode .map-unver { background:#3a3a3a; color:#c8c8c8; }
.info {
  margin:10px 0;
  padding:10px;
  background:#f8f9fa;
  border-radius:4px;
  font-size:15px;
}
body.dark-mode .info { background:#3d3d3d; color:#e0e0e0; }
#pocketResults { margin:8px 0; font-size:14px; }
.pocket-verdict {
  padding:10px;
  border-radius:4px;
  margin-bottom:8px;
  line-height:1.4;
}
.pocket-verdict.found { background:#ede7f6; border-left:4px solid #8e44ad; color:#4a235a; }
.pocket-verdict.none { background:#eaf2f8; border-left:4px solid #2980b9; color:#1b4f72; }
.pocket-verdict.warn { background:#fef9e7; border-left:4px solid #f1c40f; color:#7d6608; }
body.dark-mode .pocket-verdict.found { background:#3a2a4a; color:#d7bde2; }
body.dark-mode .pocket-verdict.none { background:#1a3a5c; color:#aed6f1; }
body.dark-mode .pocket-verdict.warn { background:#4a4012; color:#f9e79f; }
.pocket-card {
  background:#f4ecf7;
  border-radius:4px;
  padding:8px;
  margin-bottom:6px;
  font-size:13px;
}
body.dark-mode .pocket-card { background:#352a40; }
.pocket-card .pk-title { font-weight:bold; color:#6c3483; }
body.dark-mode .pocket-card .pk-title { color:#d2b4de; }
.spinner { font-size:13px; color:#8e44ad; }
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
<button onclick="toggleSurface()" id="surfaceBtn">Show Reachable Surface</button>
<button onclick="exportImage()">Export PNG</button>
<button onclick="toggleDarkMode()" id="darkBtn">Dark Mode</button>
</div>

<div id="info" style="display:none;" class="info"></div>

<div class="section-label">Mutation Pocket Detection</div>
<div>
<button class="pocket-btn" id="pocketBtn" onclick="findPockets()">Find Mutation Pockets</button>
<label style="font-size:12px;">radius
<input id="epsInput" type="number" value="10" min="4" max="25" step="1" style="width:46px;padding:4px;border-width:1px;">A</label>
</div>
<div id="pocketResults"></div>

<div class="section-label">Method Validation</div>
<div>
<button id="benchBtn" onclick="runBenchmark()" style="background:#34495e;">Run Hotspot Benchmark</button>
</div>
<div id="benchResults" style="font-size:12px;margin-top:6px;"></div>

<div class="section-label">Download Data (one click)</div>
<div class="download-grid" id="downloads">
<button onclick="dl('structure_pdb')">Structure (PDB)</button>
<button onclick="dl('sequence_fasta')">Sequence (FASTA)</button>
<button onclick="dl('mutations_csv')">Mutations (CSV)</button>
<button onclick="dl('domains_csv')">Domains (CSV)</button>
<button onclick="dl('plddt_csv')">pLDDT (CSV)</button>
<button onclick="dl('uniprot_json')">UniProt (JSON)</button>
<button class="bundle" onclick="dl('bundle_json')">Full bundle (JSON)</button>
</div>

<div class="collapsible-header" onclick="togglePanel('mutationsPanel','mutationsToggle')">
  <span>Mutations</span>
  <span class="toggle-icon" id="mutationsToggle">v</span>
</div>
<div class="panel" id="mutationsPanel">
<div id="mutations"></div>
</div>

<div class="citations">
<strong>Data Sources:</strong><br>
- Structures: AlphaFold DB (Jumper et al. 2021)<br>
- Mutations: cBioPortal API (Gao et al. 2013)<br>
- Domains/Sequence: UniProt<br>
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
let showingSurface = false;
let darkMode = false;
let pocketPositions = [];

const POCKET_COLORS = ["#8e44ad", "#16a085", "#e67e22", "#2980b9", "#c0392b", "#d35400"];

window.addEventListener("resize", () => stage.handleResize());

function togglePanel(panelId, iconId) {
    const panel = document.getElementById(panelId);
    const icon = document.getElementById(iconId);
    const collapsed = panel.classList.toggle("collapsed");
    icon.textContent = collapsed ? ">" : "v";
}

function toggleDarkMode() {
    darkMode = !darkMode;
    document.body.classList.toggle("dark-mode", darkMode);
    document.getElementById("darkBtn").textContent = darkMode ? "Light Mode" : "Dark Mode";
    stage.setParameters({ backgroundColor: darkMode ? "#1a1a1a" : "white" });
    if (structureComp && !showingConfidence) renderBaseRepresentation();
}

function mutationColor(m) {
    return m.selection_intensity > 10 ? "#ff3333"
         : m.selection_intensity > 5 ? "#ff8c00"
         : "#ffd700";
}

function renderBaseRepresentation() {
    if (!structureComp) return;
    structureComp.removeAllRepresentations();
    structureComp.addRepresentation("cartoon", { color: darkMode ? "#555" : "lightgray" });
    if (currentData) {
        currentData.mutations.forEach(m => {
            structureComp.addRepresentation("spacefill", {
                sele: m.position.toString(),
                color: mutationColor(m),
                radius: 1.5
            });
        });
    }
    // Re-apply pocket highlights if any are active.
    pocketPositions.forEach((positions, idx) => {
        const color = POCKET_COLORS[idx % POCKET_COLORS.length];
        positions.forEach(p => {
            structureComp.addRepresentation("spacefill", {
                sele: p.toString(), color: color, radius: 2.1
            });
        });
    });
    // Re-apply the solvent-accessible ("reachable") surface if toggled on.
    if (showingSurface) {
        structureComp.addRepresentation("surface", {
            surfaceType: "av",
            opacity: 0.25,
            color: darkMode ? "#7fa6d6" : "#88aacc",
            side: "front"
        });
    }
}

function toggleSurface() {
    if (!structureComp) { alert("Load a gene first."); return; }
    showingSurface = !showingSurface;
    document.getElementById("surfaceBtn").classList.toggle("active", showingSurface);
    // Surface only makes sense over the plain cartoon view, not the
    // bfactor-confidence view, so drop confidence mode if it was on.
    showingConfidence = false;
    document.getElementById("confBtn").classList.remove("active");
    renderBaseRepresentation();
}

async function loadGene() {
    const gene = document.getElementById("gene").value.toUpperCase().trim();
    if (!gene) return;
    document.getElementById("pocketResults").innerHTML = "";
    pocketPositions = [];

    try {
        const res = await fetch(`/visualize/${gene}`);
        if (!res.ok) {
            let msg = "Gene not found. Enter a valid gene symbol (e.g. TP53, BRCA1, IDH1).";
            try { const e = await res.json(); if (e.detail) msg = e.detail; } catch (_) {}
            alert(msg);
            return;
        }

        currentData = await res.json();

        const maxInt = currentData.mutations.length > 0
            ? Math.max(...currentData.mutations.map(m => m.selection_intensity)).toFixed(1)
            : 'N/A';
        const avgConf = currentData.structure_quality
            ? currentData.structure_quality.average.toFixed(1)
            : 'N/A';

        const mapInfo = currentData.metadata.residue_mapping;
        let mapLine = "";
        if (mapInfo && mapInfo.total > 0) {
            const validated = mapInfo.canonical_match + mapInfo.remapped;
            mapLine = `Validated to canonical: ${validated}/${mapInfo.total}` +
                (mapInfo.remapped ? ` (${mapInfo.remapped} remapped)` : "") +
                (mapInfo.unmapped ? ` &bull; ${mapInfo.unmapped} unmapped` : "") + "<br>";
        }

        const cov = currentData.metadata.structure_coverage;
        let covLine = "";
        if (cov && cov.truncated) {
            covLine = `<div style="margin-top:6px;padding:6px;border-radius:4px;background:#fff3cd;color:#856404;font-size:12px;">` +
                `Partial structure: residues ${cov.modeled_min}-${cov.modeled_max} of ${cov.sequence_length} ` +
                `(AlphaFold fragment F1). Mutations beyond ${cov.modeled_max} are not mapped to 3D.</div>`;
        }

        document.getElementById("info").innerHTML = `
            <strong>${currentData.gene}</strong> (${currentData.uniprot_id})<br>
            ${currentData.protein_name ? currentData.protein_name + "<br>" : ""}
            Length: ${currentData.sequence_length || 'N/A'} aa &bull; Domains: ${currentData.domains.length}<br>
            Mutations: ${currentData.mutations.length} &bull; Max recurrence score: ${maxInt} (heuristic)<br>
            ${mapLine}
            Structure quality: ${avgConf}${avgConf !== 'N/A' ? ' pLDDT' : ''}<br>
            <span style="font-size:12px;color:#7f8c8d;">Source: ${currentData.metadata.mutation_source}</span>
            ${covLine}
        `;
        document.getElementById("info").style.display = "block";

        stage.removeAllComponents();
        structureComp = null;
        showingConfidence = false;
        showingSurface = false;
        document.getElementById("confBtn").classList.remove("active");
        document.getElementById("surfaceBtn").classList.remove("active");

        stage.loadFile(`/api/structure/${currentData.pdb_file}`, { ext: "pdb" })
            .then(comp => {
                structureComp = comp;
                renderBaseRepresentation();
                stage.autoView();
            })
            .catch(err => {
                console.error("Structure load error:", err);
                alert("Error loading 3D structure. Structure may not be available.");
            });

        renderMutationList();
    } catch (err) {
        console.error("Load error:", err);
        alert("Error loading gene data: " + err.message);
    }
}

function renderMutationList() {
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

function toggleConfidence() {
    if (!structureComp || !currentData.structure_quality) return;
    showingConfidence = !showingConfidence;
    document.getElementById("confBtn").classList.toggle("active", showingConfidence);

    if (showingConfidence) {
        showingSurface = false;
        document.getElementById("surfaceBtn").classList.remove("active");
        structureComp.removeAllRepresentations();
        structureComp.addRepresentation("cartoon", {
            color: "bfactor", colorScheme: "RdYlGn", colorReverse: false
        });
    } else {
        renderBaseRepresentation();
    }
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

function exportImage() {
    if (!stage) return;
    stage.makeImage({ factor: 2, antialias: true, transparent: false }).then(blob => {
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = (currentData ? currentData.gene : "structure") + '_structure.png';
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
    }).catch(err => {
        console.error("Image export error:", err);
        alert("Export failed: " + err.message);
    });
}

window.onload = () => loadGene();
</script>
</body>
</html>
"""


@app.get("/", response_class=HTMLResponse)
async def index():
    return INDEX_HTML


if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)
