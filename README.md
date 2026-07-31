# Protein Mutation Visualizer

[![CI](https://github.com/VineethChandrapu/protein-viz/actions/workflows/ci.yml/badge.svg)](https://github.com/VineethChandrapu/protein-viz/actions/workflows/ci.yml)

**Live demo:** https://protein-viz.onrender.com

A web tool that consolidates a human gene's protein data from public databases
(UniProt, AlphaFold, cBioPortal) into one page and set of downloadable files,
maps cancer mutations onto the 3D structure, and runs an on-demand statistical
test for spatial "pockets" of recurrent mutations. Every piece of displayed
data is individually downloadable, and the pocket detector is validated against
independently-established cancer hotspots.

> The 3D model is an **AlphaFold2 prediction**, not an experimental structure,
> and cancer-mutation frequencies use a **pooled** cohort denominator. See
> [Limitations](#limitations) and [METHODS.md](METHODS.md) for the full picture.

## Project layout

```
main.py         FastAPI app: API routes, data-source clients, analysis logic
frontend.py     The single-page UI (one HTML/JS string served at "/")
benchmark.py    Validation harness: pocket detection vs. known hotspots
tests/          pytest suite for the analysis, parsing and stats functions
Dockerfile      Container build (used by Render)
pyproject.toml  Packaging, dependency and tool (pytest/ruff/mypy) config
```

The UI is kept in `frontend.py`, separate from the API and analysis code in
`main.py`, so the two can be read and changed independently.

Full methodology — how every derived number is computed, plus assumptions and
limitations — is in [METHODS.md](METHODS.md).

## Running locally

```bash
pip install -r requirements.txt
uvicorn main:app --reload        # then open http://localhost:8000
```

Once running:

- `http://localhost:8000/` &mdash; the research workspace UI
- `http://localhost:8000/docs` &mdash; interactive OpenAPI (Swagger) docs for every endpoint
- `http://localhost:8000/health` &mdash; liveness/version probe (`{"status":"ok","version":...}`)

## Development

```bash
pip install -e ".[dev]"          # pytest + ruff + mypy
pytest                           # run the test suite
ruff check main.py benchmark.py tests
```

Continuous integration (GitHub Actions, `.github/workflows/ci.yml`) runs the
linter and the full test suite on every push and pull request.

## Data Sources

This tool integrates multiple data sources:

### Cancer Mutations
- **Primary source:** cBioPortal API (Gao et al. 2013, Cerami et al. 2012)
- **Studies:** counts and sample-size denominators are pooled across several
  cohorts (MSK-IMPACT 2017 plus TCGA breast, lung-adenocarcinoma and
  colorectal), so the reported frequency uses a real pooled denominator
- **Fallback:** Curated cancer hotspots from literature (illustrative
  recurrence only; no cohort denominator)

### Protein Structures
- **Source:** AlphaFold Database v4 (Jumper et al. 2021)
- **Quality metrics:** Per-residue confidence (pLDDT) scores
- **Coverage:** All human proteins with UniProt IDs

### Domain Annotations
- **Source:** UniProt Knowledgebase (UniProt Consortium 2023)
- **Features:** DOMAIN, REGION, and MOTIF annotations
- **Real-time:** Fetched via UniProt REST API

## Features

- Real cancer mutation data from cBioPortal
- AlphaFold structure quality metrics (pLDDT)
- Protein domain annotations from UniProt
- Interactive 3D visualization with NGL Viewer
- Click mutations (or sequence residues) to zoom and explore
- Export publication-quality images (high-res PNG)
- Structure confidence visualization

### Research workspace UI
A three-column molecular-explorer layout (top search bar with quick-load driver
genes, left control rail, tabbed data panel, and a 3D viewer with a live
sequence track):
- **Render styles** &ndash; cartoon, surface, ball-and-stick, spacefill,
  backbone and licorice (NGL representations).
- **Color schemes** &ndash; by chain, secondary structure, hydrophobicity,
  pLDDT (B-factor), residue index, or residue type.
- **Structure actions** &ndash; reset view, auto-spin, toggle background,
  export PNG, download PDB, and a translucent reachable-surface overlay.
- **Live stats** &ndash; atom / residue / chain counts read directly from the
  PDB, plus the mutation count.
- **Tabbed data panel:**
  - *Overview* &ndash; identity (gene, protein, UniProt link, organism + NCBI
    taxon, length, molecular weight) and full data provenance.
  - *Biology* &ndash; UniProt function summary, keywords, and the annotated
    domain/region/motif table.
  - *Structure* &ndash; an explicit note that the model is an **AlphaFold2
    prediction (not experimental)**, the pLDDT confidence breakdown across
    AlphaFold's four standard bands, composition counts, coverage warnings, and
    amino-acid composition.
  - *Mutations*, *Pockets*, *Publications*, *Downloads* (see below).
- **Sequence viewer** &ndash; the canonical sequence with mutated residues
  highlighted (and pocket members outlined), click-to-zoom, and one-click
  copy-to-FASTA.
- **Publications** &ndash; the literature references linked in the UniProt
  entry, with resolvable PubMed links (no fabricated citations).

### Data integrity & honest statistics
- **Real per-sample frequency** with a **Wilson score 95% confidence interval**
  computed from the actual cohort denominator (sample-list counts), replacing
  the previous fabricated values. Curated literature hotspots are clearly
  labelled as illustrative (no cohort denominator).
- **Isoform / residue-numbering reconciliation:** every mutation's wild-type
  residue is validated against the UniProt canonical sequence; mismatches are
  remapped via isoform sequence-context anchoring, and unverifiable positions
  are flagged. Only validated positions are used for 3D analysis.
- **AlphaFold coverage check:** detects when only fragment F1 is modelled (long
  proteins) and warns which residues fall outside the structure.

### Reliability & efficiency
- Shared HTTP session with connection pooling and automatic retries
  (exponential backoff on 429/5xx) for all UniProt / AlphaFold / cBioPortal pulls
- Blocking network + CPU work (data assembly, Monte-Carlo pocket test) is
  offloaded to a worker threadpool so it never blocks the async event loop
- Disk + in-memory caching so each gene's data is assembled once and reused
- A single consolidated UniProt entry fetch supplies sequence, domains, protein
  name and organism (fewer round trips)

### One-click data downloads
Every piece of consolidated data is individually downloadable:
- `Structure (PDB)` &ndash; AlphaFold model
- `Sequence (FASTA)` &ndash; UniProt canonical sequence
- `Mutations (CSV)` &ndash; canonical & original positions, mapping status,
  prevalence, pooled cohort size, frequency + Wilson 95% CI, domain, pLDDT
- `Domains (CSV)` &ndash; UniProt domain/region/motif annotations
- `pLDDT (CSV)` &ndash; per-residue structure confidence
- `UniProt (JSON)` &ndash; full raw UniProt entry
- `Full bundle (JSON)` &ndash; everything in one consolidated file

### Mutation pocket detection
A user-triggered **Find Mutation Pockets** button (not run automatically on
lookup) detects compact 3D clusters of mutated residues. Each Ca coordinate is
taken from the AlphaFold model, residues are single-linkage clustered at a
user-adjustable distance threshold (default 10 A), and a **prevalence-weighted
Monte-Carlo permutation test** assigns each pocket a p-value and confidence
level. It reports either significant pocket(s), **or** confidently states that
no significant pocket was found.

Refinements that improve correctness:
- **Sequence-gap filter** &ndash; backbone-adjacent residues (~3.8 A apart by
  construction) are not counted as a contact, so only genuine *tertiary*
  clustering is reported, not trivial sequence-local runs.
- **pLDDT filter** &ndash; residues below an AlphaFold confidence cutoff
  (default 50) are excluded because their coordinates are unreliable.
- **Compactness filter** &ndash; clusters whose radius of gyration exceeds a
  threshold are rejected, removing elongated/chained groups that aren't
  pocket-like.
- **Prevalence weighting** &ndash; the test statistic is summed mutation
  recurrence within a cluster, so recurrent hotspots (not just residue counts)
  drive significance.

### Reachable-surface view
A **Show Reachable Surface** toggle renders the solvent-accessible surface so
you can see which regions are physically reachable from outside the protein.
Each detected pocket is also labelled *surface-reachable* or *mostly buried*
using a lightweight C-alpha contact-number exposure proxy.

### Validation benchmark
The method is validated against independently-established cancer hotspots from
**cancerhotspots.org** (Chang et al. 2016) and **3dhotspots.org** (Gao et al.
2017), rather than relying on plausibility. `benchmark.py` runs the live tool
over a panel of driver genes (KRAS, NRAS, PIK3CA, TP53, EGFR, PTEN, and the
single-residue controls BRAF/IDH1) and reports, per gene:

- **detection** &ndash; whether a statistically significant pocket was found,
- **hotspot recall** &ndash; the fraction of known hotspot residues present in
  the retrieved data that were captured inside a significant pocket (i.e.
  agreement with the published hotspot set).

Genes dominated by a single hotspot residue (BRAF V600, IDH1 R132) are labelled
`single` so the benchmark does not penalise the method for correctly *not*
manufacturing a multi-residue pocket from one site.

Run it from the command line:

```bash
python benchmark.py            # full panel
python benchmark.py KRAS,TP53  # selected genes
```

or via the API / UI:

```
GET /api/benchmark              # JSON report
```

(The **Run Hotspot Benchmark** button in the UI calls the same endpoint.)

## Design decisions

Notes on choices where a reasonable alternative exists:

- **AlphaFold structures instead of experimental PDB structures.** AlphaFold
  gives full-proteome coverage (every human gene has a model, many lack an
  experimental structure) and a uniform per-residue confidence metric (pLDDT)
  that is comparable across proteins. AlphaFold models are also keyed directly
  by UniProt accession, so once a gene is resolved to a UniProt ID the correct
  structure follows without a separate lookup.
- **UniProt for gene resolution instead of the PDB.** UniProt's API makes it
  straightforward to pull the correct reviewed human entry for a gene symbol;
  resolving the right human structure directly from the PDB is more error-prone.
- **Pooled cross-cohort mutation frequency.** Counts and sample-size
  denominators are summed across the queried cohorts to produce one frequency
  with a real denominator. This trades per-study granularity for a single,
  larger-sample estimate; the pooled cohort size is reported alongside every
  frequency so the denominator is explicit.

## Limitations

Stated plainly so results are interpreted correctly (details in
[METHODS.md](METHODS.md)):

- **Predicted, not experimental, structures.** All models are AlphaFold2
  predictions. Per-residue reliability varies; low-pLDDT residues are excluded
  from pocket analysis, and mutations on them are not mapped to 3D.
- **Partial structures for long proteins.** Only AlphaFold fragment `F1` is
  fetched, so proteins longer than ~2700 residues are modeled from the
  N-terminus onward; residues beyond the modeled range are not placed in 3D.
- **Pooled mutation frequency.** Frequencies pool counts and sample sizes
  across several cohorts assaying different gene panels/populations, so they
  approximate rather than measure a cohort-specific rate. The pooled cohort
  size is always shown. Curated fallback hotspots have no denominator.
- **Reachability is a geometric proxy**, not true solvent-accessible surface
  area — a coarse buried/exposed indicator, not a quantitative measurement.
- **The benchmark shows recovery of known biology**, not a formal
  sensitivity/specificity study; recall is bounded by what cBioPortal returns
  per gene at run time.

## Citations

If you use this tool in your research, please cite:

**This tool:**
Vineeth Chandrapu (2026). Cancer Mutation 3D Protein Visualizer. 
doi:10.5281/zenodo.XXXXXXX

**Data sources:**
- Jumper et al. (2021) Nature 596:583-589
- Gao et al. (2013) Sci Signal 6:pl1
- Cerami et al. (2012) Cancer Discov 2:401-404
- UniProt Consortium (2023) Nucleic Acids Res 51:D523-D531