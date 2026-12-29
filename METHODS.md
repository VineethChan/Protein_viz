# Methods

This document describes exactly how the tool assembles data and computes every
derived number, including assumptions and limitations. It is written to be
read alongside the data-access code in `datasources.py`, the statistical and
structural methods in `analysis.py`, and the API/assembly layer in `main.py`.

## 1. Data assembly

For a gene symbol, the tool:

1. Resolves the symbol to a **reviewed human UniProt accession** (a small
   curated map for common genes, otherwise the UniProt search API restricted to
   `organism_id:9606 AND reviewed:true`).
2. Fetches the **UniProt entry** (sequence, protein/gene names, organism,
   molecular weight, function, keywords, domain/region/motif features, and
   literature references).
3. Queries the **AlphaFold Protein Structure Database API** and downloads the
   current versioned PDB URL for the canonical `F1` model. A historical v4
   direct URL is retained only as a last-resort fallback if metadata lookup
   fails and no versioned structure is cached.
4. Fetches **somatic mutation counts** from cBioPortal.

Successful network artifacts are cached on disk (`cache/`) and assembled
per-gene once in memory, so repeated views in the same deployment do not re-hit
the APIs. These are local snapshots, not immutable source releases; the cache
does not automatically refresh when an upstream database changes.

## 2. Residue / isoform reconciliation

cBioPortal reports protein changes against a transcript/isoform, while the
AlphaFold model and UniProt domains follow the UniProt **canonical** sequence.
A position like "175" can therefore refer to different residues in the two
numbering schemes.

For every mutation the tool:

- **Validates the wild-type residue** against the canonical sequence. A match
  is labelled `canonical_match`.
- On a mismatch, it fetches the isoform sequences and, for any isoform whose
  residue at that position matches the reported wild type, **remaps** the
  position to canonical coordinates using unique local sequence context
  (`_anchor_map`: a flanking window of 12/8/5 residues that must occur exactly
  once in the canonical sequence). Success is labelled `remapped:<accession>`
  and preserves the original position.
- Non-standard or non-missense changes (e.g. truncations) are
  `unverifiable`; positions that cannot be reconciled are `unmapped`.

**Only mutations with a confirmed wild-type residue (`canonical_match` or
`remapped`) are used for 3D analysis.** Unvalidated positions are excluded so a
mutation is never mapped onto the wrong residue of the structure.

## 3. Mutation frequency and confidence interval

For cBioPortal data the tool sums, across the queried studies, the number of
unique samples in which a given protein change occurs (numerator, deduplicated
by study + sample identifier) and the study sample-list sizes (denominator).
The reported **frequency** is `count / pooled_samples`, with a **Wilson score
95% confidence interval**. Wilson is used instead of the normal approximation
because it is well-behaved for the small counts and near-zero proportions
typical of rare cancer mutations.

**Earlier versions.** Before 2 June 2026, the app showed an "intensity" score
with a 95% confidence interval that was not calculated from data. Curated
mutations used fixed scores and intervals written into the code. For cBioPortal
mutations, added in January 2026, the score was the mutation count divided by 10
(capped at 15) and the interval was that score plus or minus 1.5. The current
version replaces those intervals with the frequency and Wilson interval above.

**Caveat — pooled denominator.** Pooling trades per-study granularity for a
single larger-sample estimate. Studies assay different gene panels and
populations, so the pooled frequency is an approximation, not a
cohort-specific rate. The pooled cohort size is reported alongside every
frequency so the denominator is explicit. Curated literature hotspots
(the fallback when cBioPortal returns nothing) have **no denominator** and are
labelled as illustrative recurrence only.

The `selection_intensity` field is a coarse recurrence-derived heuristic used
only as a colour/sort scale; it is not a selection metric.

## 4. Mutation-pocket detection

Goal: decide whether validated mutated residues are **spatially clustered into
a compact 3D pocket** more than expected by chance, and report a permutation
p-value. Run only on request.

### Inputs and filters

- **Coordinates**: one C-alpha atom per residue from the AlphaFold PDB.
- **pLDDT filter**: residues below `POCKET_MIN_PLDDT` (default 50) are removed
  from the analysis pool because their coordinates are unreliable.
- **Sequence-gap filter**: two residues count as a spatial contact only if they
  are more than `POCKET_SEQ_GAP` (default 4) positions apart in sequence. This
  removes trivial clustering of backbone-adjacent residues (~3.8 A apart by
  construction) so only genuine tertiary contacts are used.
- **Compactness filter**: a candidate cluster is kept only if its radius of
  gyration is <= `POCKET_RG_MAX` (default 12 A), rejecting elongated/chained
  groups that are not pocket-like.

### Clustering and statistic

Residues within `eps` (default 10 A, subject to the sequence-gap rule) are
grouped by **single-linkage clustering** (union-find). Each qualifying cluster
(>= `POCKET_MIN_CLUSTER_SIZE`, default 3 residues, passing the Rg filter) is
scored by its **total prevalence** — the summed recurrence of the mutations it
contains. The **test statistic** is the maximum cluster total-prevalence.

Prevalence weighting means recurrent hotspots, not just residue counts, drive
significance.

### Null model and p-value

The null is a **prevalence-weighted Monte-Carlo permutation test**: the same
number of mutated positions, carrying the same prevalence weights, are placed
at random reliable (pLDDT-passing) residues, and the statistic is recomputed.
This is repeated `iterations` times (default 1000) with a **fixed RNG seed**
(`POCKET_MC_SEED`) so p-values are reproducible.

The p-value uses the Monte-Carlo permutation estimator with a +1 correction
(Phipson and Smyth 2010):

```
p = (#{null statistic >= observed} + 1) / (iterations + 1)
```

A cluster is **significant** when `p <= alpha` (default 0.05).

**Multiple-testing note.** The statistic is the *maximum* cluster weight, so the
top pocket's p-value already accounts for having scanned all clusters (a
max-statistic controls the family-wise error for "is there any pocket?").
Per-cluster p-values for secondary clusters are computed against the same
max-weight null distribution, which is **conservative** for those secondary
clusters (their individual weights are compared to the distribution of the
maximum). This is intentional: it avoids over-calling weak secondary clusters.

### Non-significant result

When no cluster is significant, the tool does not merely say "nothing found" —
it reports the overall permutation p-value and states that the data provide
insufficient evidence of spatial enrichment. A p-value is not the posterior
probability that the null hypothesis is true, so the tool does **not** convert a
large p-value into a percentage "confidence" that no biological pocket exists.

## 5. Surface reachability (exposure proxy)

Each pocket is labelled *surface-reachable* or *mostly buried* using a
lightweight **C-alpha contact-number** proxy: for each residue, the number of
other C-alpha atoms within `POCKET_EXPOSURE_RADIUS` (default 10 A). Buried core
residues have many neighbours; surface residues have few. A residue is treated
as reachable when its contact number is `<= POCKET_BURIED_CONTACTS` (default
16), and a pocket is called surface-accessible when at least half its residues
are reachable.

**Limitations vs. real SASA.** This is a geometric approximation, **not**
solvent-accessible surface area. It ignores side-chain atoms, atom radii, the
solvent probe, and any bound ligands or cofactors. The contact-number cutoff is
a heuristic, not a physical threshold, so the reachable/buried label should be
read as a coarse indicator, not a quantitative accessibility measurement. A
future version could replace it with true SASA (e.g. via `freesasa`) computed
over all atoms; the current proxy is dependency-free and adequate for flagging
obviously surface vs. obviously buried pockets.

## 6. Structure confidence and coverage

AlphaFold stores per-residue **pLDDT** confidence in the PDB B-factor column.
The tool summarizes it in AlphaFold's four standard bands: very high (>90),
confident (70-90), low (50-70), very low (<=50).

AlphaFold serves proteins longer than ~2700 residues as overlapping fragments;
the tool fetches only fragment `F1`. For long proteins the model therefore
covers a prefix of the sequence. The modeled residue range is detected and
surfaced, and mutations beyond it are reported as unmapped to 3D.

The model is an **AlphaFold2 computational prediction, not an experimental
structure**, and is labelled as such throughout the UI.

## 7. Reference-set recovery check

`benchmark.py` checks recovery of a manually curated, non-exhaustive reference
set drawn from **cancerhotspots.org** (Chang et al. 2016) and
**3dhotspots.org** (Gao et al. 2017). For a panel of driver genes
(KRAS, NRAS, PIK3CA, TP53, EGFR, PTEN, and the single-residue controls BRAF and
IDH1) it reports:

- **detection** — whether a statistically significant pocket was found;
- **hotspot recall** — the fraction of known hotspot residues present in the
  retrieved data that were captured inside a significant pocket.

Genes dominated by a single hotspot residue (BRAF V600, IDH1 R132) are labelled
`single` and are not penalised for correctly not manufacturing a multi-residue
pocket from one site.

This is a biological sanity check, not an independent test set, formal
sensitivity/specificity study, clinical validation or claim that the method
discovers novel functional sites. Recall is bounded by the manually selected
reference residues and by what the live cBioPortal query returns at run time.

## 8. Reproducibility

- On-disk snapshot caching of successful fetched artifacts and in-memory
  per-gene assembly.
- A fixed Monte-Carlo seed for pocket p-values.
- A UTC build timestamp recorded with each assembled gene and included in the
  downloadable bundle.

## 9. Data sources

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

## 10. Software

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

### Features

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
  - *Mutations*, *Pockets*, *Publications*, *Downloads*.
- **Sequence viewer** &ndash; the canonical sequence with mutated residues
  highlighted (and pocket members outlined), click-to-zoom, and one-click
  copy-to-FASTA. The panel can be minimized to give the 3D viewer more space.
- **Responsive layout** &ndash; desktop columns stack into a touch-usable
  tablet/phone layout with keyboard focus indicators on interactive controls.
- **Publications** &ndash; the literature references linked in the UniProt
  entry, with resolvable PubMed links (no fabricated citations).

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

### Reachable-surface view
A **Show Reachable Surface** toggle renders NGL's translucent molecular-surface
representation as visual context. Separately, each detected pocket is labelled
*surface-reachable* or *mostly buried* using a lightweight C-alpha
contact-number exposure proxy. That label is not a solvent-accessible surface
area (SASA) calculation.

### Running and testing

```bash
pip install -r requirements.txt
uvicorn main:app --reload        # then open http://localhost:8000
```

Once running:

- `http://localhost:8000/` &mdash; the research workspace UI
- `http://localhost:8000/docs` &mdash; interactive OpenAPI (Swagger) docs for every endpoint
- `http://localhost:8000/health` &mdash; liveness/version probe (`{"status":"ok","version":...}`)

```bash
pip install -e ".[dev]"          # pytest + ruff + mypy
pytest                           # run the test suite
ruff check main.py config.py models.py datasources.py analysis.py benchmark.py tests
```

Continuous integration (GitHub Actions, `.github/workflows/ci.yml`) runs the
linter and the full test suite on every push and pull request.

Run the recovery check from the command line:

```bash
python benchmark.py            # full panel
python benchmark.py KRAS,TP53  # selected genes
```

or via the API / UI:

```
GET /api/benchmark              # JSON report
```

(The **Run Hotspot Benchmark** button in the UI calls the same endpoint.)

## 11. Design decisions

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

## 12. Limitations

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
  https://github.com/VineethChan/Protein_viz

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
