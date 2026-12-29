# Protein Mutation Visualizer

[![CI](https://github.com/VineethChan/Protein_viz/actions/workflows/ci.yml/badge.svg)](https://github.com/VineethChan/Protein_viz/actions/workflows/ci.yml)

A web app that takes a human gene symbol, maps its known cancer mutations onto the predicted 3D protein structure, and tests whether they cluster in space. Vineeth Chandrapu started it as a research project in November 2025 and now works on it as a personal project. The original commits run from December 2025 to August 2026. [Live demo](https://protein-viz.onrender.com).

1. `datasources.py` finds the gene's reviewed UniProt entry, downloads its AlphaFold model and pulls mutation counts from four cBioPortal studies. It checks each mutation against the UniProt sequence and remaps those numbered on another isoform.
2. `analysis.py` computes mutation frequencies with Wilson 95% intervals. On request, it groups mutated residues within 10 Å by single-linkage clustering and scores the clusters with a 1,000-round permutation test.
3. `main.py` serves the results through FastAPI, and `frontend.py` draws them in the browser with NGL Viewer. The structure, sequence, mutations and other data can all be downloaded.

`benchmark.py` checks whether the clustering recovers published cancer hotspots. The structures are AlphaFold2 predictions, and frequencies pool several cohorts, so they aren't rates for any one study.

To run it: `pip install -r requirements.txt`, then `uvicorn main:app --reload`.

[METHODS.md](METHODS.md) has the full method, limitations and citations.
