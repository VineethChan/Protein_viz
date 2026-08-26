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
**3dhotspots.org** (Gao et al. 2017). For a panel of driver genes it reports:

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

## 9. References

Complete bibliographic entries and DOI links for AlphaFold/AlphaFold DB,
UniProt, cBioPortal, the four configured cohorts, NGL, the hotspot reference
resources, Wilson intervals and the permutation p-value correction are listed
in the [README citations section](README.md#citations).
