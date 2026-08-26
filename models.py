"""Pydantic response/data models and the in-memory GeneData container.

Kept separate from the data-fetching and analysis logic so both can import the
shared types without pulling in network or numeric dependencies.
"""
from typing import Dict, List, Optional

from pydantic import BaseModel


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


class GeneData:
    """Everything we know about a gene, assembled once and reused for the
    visualization response, every download, and the pocket analysis."""

    def __init__(self, **kw):
        self.__dict__.update(kw)
