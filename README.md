# Protein Mutation Visualizer

[![CI](https://github.com/VineethChandrapu/protein-viz/actions/workflows/ci.yml/badge.svg)](https://github.com/VineethChandrapu/protein-viz/actions/workflows/ci.yml)

**Live demo:** https://protein-viz.onrender.com

A web tool that consolidates a human gene's protein data from public databases
(UniProt, AlphaFold, cBioPortal) into one page and set of downloadable files,
maps cancer mutations onto the 3D structure, and runs an on-demand statistical
test for spatial "pockets" of recurrent mutations. Every piece of displayed
data is individually downloadable, and a reference-set recovery check compares
the pocket detector with independently published cancer hotspots.

> The 3D model is an **AlphaFold2 prediction**, not an experimental structure,
> and cancer-mutation frequencies use a **pooled** cohort denominator. See
> [Limitations](#limitations) and [METHODS.md](METHODS.md) for the full picture.

## Project layout

```
main.py         FastAPI app: routes, per-gene assembly (build_gene_data), downloads
config.py       Tunable constants (HTTP, pocket-detection and benchmark defaults)
models.py       Pydantic response models + the GeneData container
datasources.py  UniProt / AlphaFold / cBioPortal fetch, parse and isoform remap
analysis.py     Wilson CI, spatial clustering, mutation-pocket detection
frontend.py     The single-page UI (one HTML/JS string served at "/")
benchmark.py    Reference-set recovery check against published hotspots
tests/          pytest unit, algorithm-integration and API endpoint tests
Dockerfile      Container build (used by Render)
pyproject.toml  Packaging, dependency and tool (pytest/ruff/mypy) config
```

### Why the functions are separated

The modules follow a one-way dependency structure:

- `config.py` and `models.py` contain shared definitions and do not perform
  network or analysis work. This keeps them safe to import from any layer.
- `datasources.py` isolates APIs, retries, caching, parsing and residue
  reconciliation. Upstream API changes can therefore be handled without
  changing the statistical method or HTTP routes.
- `analysis.py` contains the numerical method and depends only on configuration
  and data models—not FastAPI or live network calls. This makes the scientific
  logic directly testable on synthetic structures.
- `main.py` is the composition layer: it assembles a `GeneData` object once,
  serves API routes and produces downloads. It does not duplicate fetching or
  analysis logic.
- `frontend.py` keeps the browser UI independent from backend implementation,
  while `benchmark.py` exercises the same public assembly and analysis
  functions used by the application.

This separation reduces circular dependencies, makes failures easier to locate,
allows unit tests to target one responsibility at a time, and prevents UI or
API changes from silently altering the scientific algorithm.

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
ruff check main.py config.py models.py datasources.py analysis.py benchmark.py tests
```

Continuous integration (GitHub Actions, `.github/workflows/ci.yml`) runs the
linter and the full test suite on every push and pull request.

## Data Sources

This tool integrates multiple data sources:

### Cancer Mutations
- **Primary source:** cBioPortal REST API (Cerami et al. 2012; Gao et al. 2013)
- **Configured studies:** `msk_impact_2017`, `brca_tcga`, `luad_tcga` and
  `coadread_tcga`. Unique mutated-sample counts (deduplicated within each
  protein change and study) and sample-list sizes are pooled across whichever
  of these four requests succeed; the response reports that pooled denominator
  rather than a cohort-specific rate.
- **Fallback:** Curated cancer hotspots from literature (illustrative
  recurrence only; no cohort denominator) when all configured cBioPortal
  mutation queries fail or return no records.

### Protein Structures
- **Source:** AlphaFold Protein Structure Database (Jumper et al. 2021; Varadi
  et al. 2024). The program asks the AlphaFold API for the current versioned
  PDB URL and caches that file; historical v4 direct download is only a
  last-resort fallback during metadata-API failure.
- **Quality metrics:** Per-residue pLDDT stored in the PDB B-factor field.
- **Coverage:** Reviewed human UniProt entries for which AlphaFold DB returns a
  model. Availability is checked at request time and is not guaranteed.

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
- Export the current 3D canvas view as PNG (with NGL high-resolution fallback)
- Structure confidence visualization

### Research workspace UI
A three-column molecular-explorer layout (top search bar with quick-load driver
genes, left control rail, tabbed data panel, and a 3D viewer with a live
sequence track):
- **Render styles** &ndash; ribbon, surface, ball-and-stick, spacefill,
  backbone and licorice. The interface uses the clearer label **Ribbon** for
  NGL's internally named `cartoon` representation, which traces the protein
  backbone and emphasizes secondary structure.
- **Color schemes** &ndash; by chain, secondary structure, hydrophobicity,
  pLDDT (B-factor), residue index, or residue type.
- **Structure actions** &ndash; reset view, auto-spin, toggle background,
  fullscreen, export PNG, and a translucent molecular-surface overlay. PDB
  download remains available in the Downloads tab.
- **Display themes** &ndash; a professional slate theme and a persisted
  near-black dark mode.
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
  copy-to-FASTA. The panel can be minimized to give the 3D viewer more space.
- **Responsive layout** &ndash; desktop columns stack into a touch-usable
  tablet/phone layout with keyboard focus indicators on interactive controls.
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
Monte-Carlo permutation test** assigns each pocket a p-value. It reports either
significant pocket(s) or that the observed clustering did not reach the
configured significance threshold. A non-significant result is not presented
as proof that no biological pocket exists.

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
A **Show Reachable Surface** toggle renders NGL's translucent molecular-surface
representation as visual context. Separately, each detected pocket is labelled
*surface-reachable* or *mostly buried* using a lightweight C-alpha
contact-number exposure proxy. That label is not a solvent-accessible surface
area (SASA) calculation.

### Reference-set recovery check
`benchmark.py` checks recovery of a manually curated, non-exhaustive set of
published cancer hotspots from **cancerhotspots.org** (Chang et al. 2016) and
**3dhotspots.org** (Gao et al. 2017). It runs the live tool over a panel of
driver genes (KRAS, NRAS, PIK3CA, TP53, EGFR, PTEN, and the single-residue
controls BRAF/IDH1) and reports, per gene:

- **detection** &ndash; whether a statistically significant pocket was found,
- **hotspot recall** &ndash; the fraction of known hotspot residues present in
  the retrieved data that were captured inside a significant pocket (i.e.
  agreement with the published hotspot set).

Genes dominated by a single hotspot residue (BRAF V600, IDH1 R132) are labelled
`single` so the benchmark does not penalise the method for correctly *not*
manufacturing a multi-residue pocket from one site.

This is a biological sanity check, not an independent test set, formal
sensitivity/specificity estimate, clinical validation or claim of novel
hotspot discovery.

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
  provides broad reference-proteome coverage—often including proteins without
  an experimental structure—and a uniform per-residue confidence metric
  (pLDDT). AlphaFold DB models are keyed directly by UniProt accession, so a
  resolved UniProt ID can be checked through one consistent structure API.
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
- **The benchmark is a reference-set recovery check**, not an independent test
  set, formal sensitivity/specificity study or clinical validation. The
  reference residues are manually curated and recall is bounded by what
  cBioPortal returns per gene at run time.
- **Cached data are snapshots.** The first successful upstream response is
  reused from local disk/in-memory cache; it is not automatically refreshed
  when UniProt, AlphaFold DB or cBioPortal changes.

## Citations

The former placeholder Zenodo DOI has been removed: no archived release DOI is
currently assigned. Until one exists, cite the software by author, title,
version, repository URL and access date:

- Chandrapu V. (2026). *Protein Mutation Visualizer*, version 2.1.0.
  https://github.com/VineethChandrapu/protein-viz

Primary resources and software:

- Jumper J et al. (2021). Highly accurate protein structure prediction with
  AlphaFold. *Nature* 596:583–589.
  [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
- Varadi M et al. (2024). AlphaFold Protein Structure Database in 2024:
  providing structure coverage for over 214 million protein sequences.
  *Nucleic Acids Research* 52(D1):D368–D375.
  [doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)
- The UniProt Consortium (2023). UniProt: the Universal Protein Knowledgebase
  in 2023. *Nucleic Acids Research* 51(D1):D523–D531.
  [doi:10.1093/nar/gkac1052](https://doi.org/10.1093/nar/gkac1052)
- Cerami E et al. (2012). The cBio Cancer Genomics Portal: an open platform for
  exploring multidimensional cancer genomics data. *Cancer Discovery*
  2(5):401–404.
  [doi:10.1158/2159-8290.CD-12-0095](https://doi.org/10.1158/2159-8290.CD-12-0095)
- Gao J et al. (2013). Integrative analysis of complex cancer genomics and
  clinical profiles using the cBioPortal. *Science Signaling* 6(269):pl1.
  [doi:10.1126/scisignal.2004088](https://doi.org/10.1126/scisignal.2004088)
- Rose AS et al. (2018). NGL viewer: web-based molecular graphics for large
  complexes. *Bioinformatics* 34(21):3755–3758.
  [doi:10.1093/bioinformatics/bty419](https://doi.org/10.1093/bioinformatics/bty419)

Configured cohort publications:

- Zehir A et al. (2017). Mutational landscape of metastatic cancer revealed
  from prospective clinical sequencing of 10,000 patients. *Nature Medicine*
  23(6):703–713. [doi:10.1038/nm.4333](https://doi.org/10.1038/nm.4333)
- The Cancer Genome Atlas Network (2012). Comprehensive molecular portraits of
  human breast tumours. *Nature* 490:61–70.
  [doi:10.1038/nature11412](https://doi.org/10.1038/nature11412)
- The Cancer Genome Atlas Research Network (2014). Comprehensive molecular
  profiling of lung adenocarcinoma. *Nature* 511:543–550.
  [doi:10.1038/nature13385](https://doi.org/10.1038/nature13385)
- The Cancer Genome Atlas Network (2012). Comprehensive molecular
  characterization of human colon and rectal cancer. *Nature* 487:330–337.
  [doi:10.1038/nature11252](https://doi.org/10.1038/nature11252)

Benchmark and statistical methods:

- Chang MT et al. (2016). Identifying recurrent mutations in cancer reveals
  widespread lineage diversity and mutational specificity. *Nature
  Biotechnology* 34(2):155–163.
  [doi:10.1038/nbt.3391](https://doi.org/10.1038/nbt.3391)
- Gao J et al. (2017). 3D clusters of somatic mutations in cancer reveal
  numerous rare mutations as functional targets. *Genome Medicine* 9:4.
  [doi:10.1186/s13073-016-0393-x](https://doi.org/10.1186/s13073-016-0393-x)
- Wilson EB (1927). Probable inference, the law of succession, and statistical
  inference. *Journal of the American Statistical Association* 22(158):209–212.
  [doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)
- Phipson B, Smyth GK (2010). Permutation p-values should never be zero:
  calculating exact p-values when permutations are randomly drawn.
  *Statistical Applications in Genetics and Molecular Biology* 9(1), Article
  39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)