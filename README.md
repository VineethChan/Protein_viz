## Data Sources

This tool integrates multiple data sources:

### Cancer Mutations
- **Primary source:** cBioPortal API (Gao et al. 2013, Cerami et al. 2012)
- **Study:** MSKCC IMPACT 2017 (10,000+ samples)
- **Fallback:** Curated cancer hotspots from literature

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
- Click mutations to zoom and explore
- Export publication-quality images (high-res PNG)
- Export data with citations (JSON format)
- Structure confidence visualization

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