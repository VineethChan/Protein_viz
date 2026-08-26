"""Central configuration constants for the Protein Mutation Visualizer.

Grouped here so behaviour is tunable in one place rather than via magic numbers
scattered across the code. Kept dependency-free (stdlib only) so every other
module can import it without creating cycles.
"""
import re

APP_VERSION = "2.1.0"

# Gene symbol: alphanumeric, common separators, 1-20 chars (e.g. BRCA1, HOXA1)
GENE_PATTERN = re.compile(r"^[A-Za-z0-9_\-]{1,20}$")

# HTTP layer
HTTP_RETRY_TOTAL = 4              # retry attempts for transient failures
HTTP_BACKOFF_FACTOR = 0.6        # exponential backoff between retries (seconds)
HTTP_POOL_SIZE = 20              # connection-pool size for keep-alive reuse
HTTP_TIMEOUT = 15                # default request timeout (seconds)
STRUCTURE_TIMEOUT = 45           # larger timeout for PDB file downloads
CBIO_POST_TIMEOUT = 30           # cBioPortal bulk mutation fetch timeout

# Mutation data
MAX_MUTATIONS = 40               # cap on mutations returned per gene (by recurrence)
WILSON_Z_95 = 1.96               # z-score for a 95% Wilson confidence interval

# Pocket detection defaults (shared by find_mutation_pockets and the API layer)
POCKET_EPS = 10.0                # contact distance threshold (Angstrom)
POCKET_MIN_CLUSTER_SIZE = 3      # minimum residues to call a pocket
POCKET_ITERATIONS = 1000         # Monte-Carlo permutations for significance
POCKET_ALPHA = 0.05              # significance threshold
POCKET_SEQ_GAP = 4               # min sequence separation to count as a 3D contact
POCKET_MIN_PLDDT = 50.0          # exclude residues below this AlphaFold pLDDT
POCKET_RG_MAX = 12.0             # max radius of gyration for a compact pocket
POCKET_EXPOSURE_RADIUS = 10.0    # radius for the contact-number exposure proxy
POCKET_BURIED_CONTACTS = 16      # contact count above which a residue is "buried"
POCKET_MC_SEED = 20240529        # fixed RNG seed -> reproducible p-values
BENCHMARK_ITERATIONS = 500       # default Monte-Carlo iterations for the benchmark
