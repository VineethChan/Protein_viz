"""Integration tests for the pocket detector on synthetic structures.

The Monte-Carlo test uses a fixed RNG seed inside ``find_mutation_pockets``,
so these assertions are deterministic.
"""
from analysis import find_mutation_pockets
from models import GeneData, Mutation


def _mut(resi, prevalence=50):
    return Mutation(
        mutation=f"A{resi}V",
        position=resi,
        from_aa="A",
        to_aa="V",
        selection_intensity=5.0,
        prevalence=prevalence,
        domain="X",
        impact="missense",
        wt_match=True,
    )


def _gene_data(make_pdb, residues, mutations, name="TEST"):
    pdb = make_pdb(residues)
    plddt = {"per_residue": {resi: plddt for (resi, _, _, _, plddt) in residues}}
    return GeneData(gene=name, pdb_path=pdb, mutations=mutations, plddt=plddt)


# Five residues tightly co-located in space but far apart in sequence (a genuine
# tertiary pocket), embedded in 55 dispersed background residues.
CLUSTER = {5: (0, 0, 0), 20: (3, 0, 0), 35: (0, 3, 0), 50: (3, 3, 0), 58: (1.5, 1.5, 3)}


def _panel_residues():
    residues = []
    for i in range(1, 61):
        if i in CLUSTER:
            x, y, z = CLUSTER[i]
        else:
            x, y, z = i * 15.0, -80.0, 0.0  # dispersed, >10 A from everything
        residues.append((i, float(x), float(y), float(z), 95.0))
    return residues


def test_detects_significant_tertiary_pocket(make_pdb):
    residues = _panel_residues()
    muts = [_mut(resi) for resi in CLUSTER]
    data = _gene_data(make_pdb, residues, muts)

    result = find_mutation_pockets(data, eps=10.0, iterations=200)

    assert result["status"] == "ok"
    assert result["significant"] is True
    assert any(c["significant"] for c in result["clusters"])
    top = result["clusters"][0]
    assert top["size"] == 5
    assert set(top["positions"]) == set(CLUSTER)
    assert 0.0 <= top["p_value"] <= 0.05


def test_insufficient_data_when_too_few_mutations(make_pdb):
    residues = _panel_residues()
    muts = [_mut(5), _mut(20)]  # only 2, below min_cluster_size=3
    data = _gene_data(make_pdb, residues, muts)

    result = find_mutation_pockets(data, eps=10.0, iterations=100)
    assert result["status"] == "insufficient_data"
    assert result["significant"] is False


def test_low_plddt_mutations_excluded(make_pdb):
    # Same geometry, but the clustered residues are low-confidence and must be
    # filtered out of the analysis pool (min_plddt default 50).
    residues = []
    for i in range(1, 61):
        if i in CLUSTER:
            x, y, z = CLUSTER[i]
            plddt = 20.0
        else:
            x, y, z = i * 15.0, -80.0, 0.0
            plddt = 95.0
        residues.append((i, float(x), float(y), float(z), plddt))
    muts = [_mut(resi) for resi in CLUSTER]
    data = _gene_data(make_pdb, residues, muts)

    result = find_mutation_pockets(data, eps=10.0, iterations=100)
    # All clustered mutations sit on low-pLDDT residues -> excluded -> not enough
    # reliable mutations remain to define a pocket.
    assert result["status"] == "insufficient_data"
    assert result["n_excluded_low_confidence"] == len(CLUSTER)


def test_unvalidated_mutations_excluded(make_pdb):
    residues = _panel_residues()
    muts = [_mut(resi) for resi in CLUSTER]
    for m in muts:
        m.wt_match = False  # none pass wild-type validation
    data = _gene_data(make_pdb, residues, muts)

    result = find_mutation_pockets(data, eps=10.0, iterations=100)
    assert result["status"] == "insufficient_data"
    assert result["n_excluded_unvalidated"] == len(CLUSTER)
