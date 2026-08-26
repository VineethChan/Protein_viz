"""Statistics and structural analysis.

Contains the pure numeric/algorithmic core: the Wilson confidence interval, the
C-alpha coordinate reader, the spatial-clustering primitives, and the
mutation-pocket detector with its prevalence-weighted Monte-Carlo permutation
test. Depends only on ``config`` and ``models`` so it stays free of any network
or web-framework code and can be unit-tested in isolation.
"""
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from config import (
    POCKET_ALPHA,
    POCKET_BURIED_CONTACTS,
    POCKET_EPS,
    POCKET_EXPOSURE_RADIUS,
    POCKET_ITERATIONS,
    POCKET_MC_SEED,
    POCKET_MIN_CLUSTER_SIZE,
    POCKET_MIN_PLDDT,
    POCKET_RG_MAX,
    POCKET_SEQ_GAP,
    WILSON_Z_95,
)
from models import GeneData, Mutation


def wilson_ci(k: int, n: int, z: float = WILSON_Z_95) -> Tuple[float, float]:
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
    eps: float = POCKET_EPS,
    min_cluster_size: int = POCKET_MIN_CLUSTER_SIZE,
    iterations: int = POCKET_ITERATIONS,
    alpha: float = POCKET_ALPHA,
    seq_gap: int = POCKET_SEQ_GAP,
    min_plddt: float = POCKET_MIN_PLDDT,
    rg_max: float = POCKET_RG_MAX,
    exposure_radius: float = POCKET_EXPOSURE_RADIUS,
    buried_contacts: int = POCKET_BURIED_CONTACTS,
) -> Dict:
    """Detect compact spatial clusters ("pockets") of mutated residues and
    assess significance via a prevalence-weighted Monte-Carlo permutation test.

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
        "method_citation": (
            "Phipson and Smyth (2010), Statistical Applications in Genetics "
            "and Molecular Biology 9(1):39. doi:10.2202/1544-6115.1585"
        ),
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
    rng = np.random.default_rng(POCKET_MC_SEED)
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
        reach_txt = (
            "surface-reachable" if best["surface_accessible"]
            else "mostly buried (less accessible)"
        )
        base["verdict"] = (
            f"{len(significant_clusters)} significant mutation pocket(s) detected. "
            f"Top pocket: {best['size']} residues, total recurrence "
            f"{best['total_prevalence']}, Rg {best['radius_of_gyration']} A "
            f"(permutation p={best['p_value']}) - "
            f"{reach_txt}. Tertiary clustering this strong is unlikely by chance."
        )
    else:
        # A non-significant result is not evidence that the null is true. Report
        # the p-value directly instead of converting it into a false "confidence."
        base["verdict"] = (
            "No statistically significant mutation pockets found. After removing "
            "sequence-adjacent and low-confidence residues, the observed "
            "prevalence-weighted clustering is consistent with random placement "
            f"(permutation p={round(overall_p, 4)}). This is insufficient evidence "
            "of spatial enrichment; it does not prove that no biological pocket exists."
        )

    return base
