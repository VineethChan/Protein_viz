"""External data sources: UniProt, AlphaFold and cBioPortal.

Owns the shared retrying HTTP session, the on-disk cache, all network fetches
and their parsers, and the isoform/residue reconciliation. Everything here is
about *getting and normalising data*; the web layer (``main``) and the numeric
analysis (``analysis``) build on top of it.
"""
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from urllib.parse import urlparse

import requests
from requests.adapters import HTTPAdapter

try:
    from urllib3.util.retry import Retry
except Exception:  # pragma: no cover - fallback for older urllib3 bundling
    from requests.packages.urllib3.util.retry import Retry

from analysis import wilson_ci
from config import (
    APP_VERSION,
    CBIO_POST_TIMEOUT,
    HTTP_BACKOFF_FACTOR,
    HTTP_POOL_SIZE,
    HTTP_RETRY_TOTAL,
    HTTP_TIMEOUT,
    MAX_MUTATIONS,
    STRUCTURE_TIMEOUT,
)
from models import Mutation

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
    """Download the current AlphaFold DB structure and cache its real filename.

    Anticipated failure modes:
    - Network timeout (mitigated by retrying session)
    - AlphaFold DB missing entry
    - UniProt accession deprecated
    """
    # Ask the API for the current, versioned URL instead of hard-coding a
    # release. AlphaFold DB currently versions filenames (for example, v6), and
    # the API is the supported way to discover the latest available model.
    try:
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
        r = SESSION.get(api_url, timeout=HTTP_TIMEOUT)
        if r.ok:
            records = r.json()
            if records:
                canonical = next(
                    (
                        item
                        for item in records
                        if item.get("uniprotAccession") == uniprot_id
                        and item.get("modelEntityId") == f"AF-{uniprot_id}-F1"
                    ),
                    records[0],
                )
                pdb_url = canonical.get("pdbUrl")
                if pdb_url:
                    filename = Path(urlparse(pdb_url).path).name
                    pdb_path = STRUCTURE_DIR / filename
                    if pdb_path.exists() and pdb_path.stat().st_size > 0:
                        return pdb_path
                    pdb_response = SESSION.get(pdb_url, timeout=STRUCTURE_TIMEOUT)
                    if pdb_response.status_code == 200 and pdb_response.content:
                        pdb_path.write_bytes(pdb_response.content)
                        return pdb_path
    except Exception:
        pass

    # If metadata lookup is unavailable, use any versioned model already cached.
    cached = [path for path in STRUCTURE_DIR.glob(f"AF-{uniprot_id}-F1-model_v*.pdb")]
    cached = [path for path in cached if path.stat().st_size > 0]
    if cached:
        return max(cached, key=lambda path: int(path.stem.rsplit("_v", 1)[-1]))

    # Last-resort historical v4 direct URL. This preserves degraded operation
    # during a temporary metadata-API outage; normal retrieval is version-neutral.
    pdb_path = STRUCTURE_DIR / f"AF-{uniprot_id}-F1-model_v4.pdb"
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


# ---------------------------------------------------------------------------
# Mutation data (cBioPortal live + curated fallback)
# ---------------------------------------------------------------------------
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

        mutation_samples: Dict[str, set] = {}
        mutation_rows_without_sample: Dict[str, int] = {}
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
                        sample_id = mut.get("sampleId") or mut.get("uniqueSampleKey")
                        if sample_id:
                            # Prefix by study/sample-list so equal local sample
                            # IDs in different cohorts cannot collide.
                            mutation_samples.setdefault(protein_change, set()).add(
                                f"{sample_list_id}:{sample_id}"
                            )
                        else:
                            # Older/atypical responses without a sample key
                            # cannot be deduplicated; retain those records rather
                            # than silently discarding observed mutations.
                            mutation_rows_without_sample[protein_change] = (
                                mutation_rows_without_sample.get(protein_change, 0) + 1
                            )
            except Exception:
                continue

        mutation_counts = {
            change: len(mutation_samples.get(change, set()))
            + mutation_rows_without_sample.get(change, 0)
            for change in mutation_samples.keys() | mutation_rows_without_sample.keys()
        }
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
