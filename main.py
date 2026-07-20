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


# Frontend
INDEX_HTML = """
<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MutationViz 3D &mdash; Cancer Mutation Structure Explorer</title>
<script src="https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.37/dist/ngl.js"></script>
<style>
:root {
  --bg:#0d1117; --panel:#161b22; --panel2:#1c2330; --border:#2b3441;
  --text:#e6edf3; --muted:#8b98a5; --accent:#39d0d8; --accent2:#a371f7;
  --hot:#ff5c5c; --warn:#f0b429; --ok:#4ac97e;
}
* { box-sizing:border-box; }
body {
  margin:0; background:var(--bg); color:var(--text);
  font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
  height:100vh; overflow:hidden;
}
.mono { font-family:"SF Mono",ui-monospace,"Cascadia Code",Menlo,Consolas,monospace; }
button { font-family:inherit; }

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
.brand small { display:block; font-size:9px; letter-spacing:1.5px; color:var(--muted); font-weight:600; text-transform:uppercase; }
.search { display:flex; align-items:center; gap:6px; flex:0 0 auto; }
.search input {
  background:var(--panel2); border:1px solid var(--border); color:var(--text);
  padding:8px 12px; border-radius:7px; font-size:14px; width:230px; outline:none;
}
.search input:focus { border-color:var(--accent); }
.search .load {
  background:var(--accent); color:#03222b; border:none; padding:8px 16px;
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
.viewer-col { position:relative; background:#05070a; }

.grp { margin-bottom:18px; }
.grp-title { font-size:10px; letter-spacing:1.5px; text-transform:uppercase; color:var(--muted); margin-bottom:8px; font-weight:700; }
.btn-grid { display:grid; grid-template-columns:1fr 1fr; gap:6px; }
.opt {
  background:var(--panel2); border:1px solid var(--border); color:var(--text);
  padding:8px 6px; border-radius:6px; cursor:pointer; font-size:12px; text-align:center;
}
.opt:hover { border-color:var(--accent); }
.opt.active { background:var(--accent); color:#03222b; border-color:var(--accent); font-weight:700; }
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
.stat .k { font-size:9px; letter-spacing:1px; text-transform:uppercase; color:var(--muted); }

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
#viewport { width:100%; height:70%; }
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
.seq-panel { height:30%; border-top:1px solid var(--border); background:var(--panel); display:flex; flex-direction:column; }
.seq-head { display:flex; align-items:center; justify-content:space-between; padding:8px 12px; border-bottom:1px solid var(--border); font-size:11px; letter-spacing:1px; text-transform:uppercase; color:var(--muted); }
.seq-body { flex:1; overflow:auto; padding:10px 12px; font-family:"SF Mono",ui-monospace,Menlo,Consolas,monospace; font-size:12px; line-height:1.9; letter-spacing:1px; word-break:break-all; }
.seq-mut { background:var(--hot); color:#fff; border-radius:2px; cursor:pointer; padding:0 1px; }
.seq-pocket { outline:2px solid var(--accent2); border-radius:2px; }
.seq-legend { font-size:10px; color:var(--muted); padding:4px 12px; }
.empty { color:var(--muted); font-size:13px; padding:20px; text-align:center; }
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
      <button class="act" onclick="toggleBackground()">Toggle Background</button>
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
    <button class="fs-float" id="fsFloat" onclick="toggleFullscreen()" title="Toggle fullscreen">&#9974;</button>
    <div id="viewport"></div>
    <div class="seq-panel">
      <div class="seq-head">
        <span>Amino Acid Sequence</span>
        <button class="inline-btn" onclick="copyFasta()">Copy FASTA</button>
      </div>
      <div class="seq-body mono" id="seqBody"><div class="empty">&mdash;</div></div>
      <div class="seq-legend"><span class="seq-mut">&nbsp;A&nbsp;</span> mutated residue &bull;
        <span style="outline:2px solid var(--accent2);border-radius:2px;">&nbsp;A&nbsp;</span> in significant pocket &bull; click a residue to zoom</div>
    </div>
  </div>
</div>

<script>
let stage = new NGL.Stage("viewport", {backgroundColor: "#05070a", preserveDrawingBuffer: true});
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

function toggleBackground() {
  darkBg = !darkBg;
  stage.setParameters({ backgroundColor: darkBg ? "#05070a" : "#ffffff" });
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

window.onload = () => { buildControls(); loadGene(); };
</script>
</body>
</html>
"""


@app.get("/", response_class=HTMLResponse)
async def index():
    return INDEX_HTML


if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)
