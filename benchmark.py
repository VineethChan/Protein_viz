# Reference-set recovery harness for the mutation-pocket detector
# ============================================================
#
# Purpose: check whether the spatial pocket detector recovers a manually curated
# reference set of independently published cancer hotspots. This is a biological
# sanity check, not a formal sensitivity/specificity or clinical validation.
#
# Reference residues are drawn from two widely cited public hotspot resources:
#   - cancerhotspots.org (Chang et al. 2016; doi:10.1038/nbt.3391)
#   - 3dhotspots.org (Gao et al. 2017; doi:10.1186/s13073-016-0393-x)
#
# For each gene we run the live tool (build_gene_data + find_mutation_pockets)
# and measure:
#   - detection:   did we report a statistically significant pocket?
#   - recall:      what fraction of the known hotspot residues that are present
#                  in the retrieved data were captured inside a significant
#                  pocket? (== agreement with the published hotspot set)
#
# Some driver genes (BRAF V600, IDH1 R132) are dominated by a SINGLE hotspot
# residue and therefore are *not expected* to form a multi-residue tertiary
# pocket. They are labelled "single" so the report does not unfairly penalise
# the method for correctly not over-calling a one-residue site.

from typing import Dict, List, Optional

from config import BENCHMARK_ITERATIONS

# Known recurrent missense hotspot residues (canonical UniProt numbering).
# "expectation": "cluster" -> multiple co-localised hotspots, a pocket is
# expected; "single" -> one dominant residue, a multi-residue pocket is not.
KNOWN_HOTSPOTS: Dict[str, Dict] = {
    "KRAS": {
        "positions": [12, 13, 61, 117, 146],
        "expectation": "cluster",
        "note": "residues lining the GTP/GDP nucleotide-binding pocket",
    },
    "NRAS": {
        "positions": [12, 13, 61],
        "expectation": "cluster",
        "note": "RAS nucleotide-binding hotspots",
    },
    "PIK3CA": {
        "positions": [88, 118, 345, 420, 542, 545, 546, 1043, 1047],
        "expectation": "cluster",
        "note": "helical (E542/E545) and kinase (H1047) domain hotspots",
    },
    "TP53": {
        "positions": [175, 220, 245, 248, 249, 273, 282],
        "expectation": "cluster",
        "note": "DNA-binding domain structural and contact hotspots",
    },
    "EGFR": {
        "positions": [719, 790, 858, 861],
        "expectation": "cluster",
        "note": "tyrosine-kinase domain hotspots",
    },
    "BRAF": {
        "positions": [600],
        "expectation": "single",
        "note": "single dominant activating residue (V600)",
    },
    "IDH1": {
        "positions": [132],
        "expectation": "single",
        "note": "single dominant residue (R132)",
    },
    "PTEN": {
        "positions": [130, 173, 233],
        "expectation": "cluster",
        "note": "phosphatase domain hotspots (often dispersed/truncating)",
    },
}

REFERENCE = (
    "Manually curated reference set: cancerhotspots.org (Chang et al. 2016, "
    "doi:10.1038/nbt.3391) and 3dhotspots.org (Gao et al. 2017, "
    "doi:10.1186/s13073-016-0393-x). Not a formal clinical validation."
)


def score_gene(
    gene: str,
    spec: Dict,
    pocket_result: Dict,
    validated_positions: List[int],
) -> Dict:
    """Pure scoring function (no I/O) so it can be unit-tested in isolation.

    ``validated_positions`` is the list of mutation positions that passed
    wild-type/isoform validation (i.e. the data actually analysed).
    """
    hotspots = set(spec["positions"])
    vpos = set(validated_positions)
    observed = sorted(hotspots & vpos)  # known hotspots actually in our data

    significant = bool(pocket_result.get("significant", False))
    sig_clusters = 0
    pocket_positions = set()
    for c in pocket_result.get("clusters", []):
        if c.get("significant"):
            sig_clusters += 1
            pocket_positions |= set(c.get("positions", []))

    recovered = sorted(set(observed) & pocket_positions)
    recall = (len(recovered) / len(observed)) if observed else None

    expectation = spec.get("expectation", "cluster")
    if expectation == "cluster":
        if not observed:
            verdict = "inconclusive: no known hotspots present in retrieved data"
        elif significant and recovered:
            verdict = "PASS: significant pocket recovers known hotspot(s)"
        elif significant and not recovered:
            verdict = "PARTIAL: significant pocket, but not at known hotspots"
        else:
            verdict = "MISS: no significant pocket detected"
    elif expectation == "single":
        # Specificity-style check: a one-residue hotspot should NOT manufacture
        # a large multi-residue pocket. We just report what happened.
        present = "present" if observed else "absent"
        verdict = (
            f"INFO: single-residue hotspot ({present} in data); "
            "multi-residue pocket not expected"
        )
    else:
        verdict = "INFO"

    return {
        "gene": gene,
        "expectation": expectation,
        "note": spec.get("note", ""),
        "known_hotspots": sorted(hotspots),
        "observed_hotspots": observed,
        "recovered_hotspots": recovered,
        "recall": None if recall is None else round(recall, 3),
        "significant": significant,
        "n_significant_clusters": sig_clusters,
        "pocket_residue_count": len(pocket_positions),
        "p_value": pocket_result.get("p_value"),
        "verdict": verdict,
    }


def summarize(results: List[Dict]) -> Dict:
    """Aggregate metrics over the 'cluster' genes that had usable data."""
    cluster = [
        r for r in results
        if r.get("expectation") == "cluster" and r.get("observed_hotspots")
    ]
    detected = [r for r in cluster if r["verdict"].startswith("PASS")]
    recalls = [r["recall"] for r in cluster if r.get("recall") is not None]
    return {
        "cluster_genes_evaluated": len(cluster),
        "cluster_genes_passed": len(detected),
        "detection_rate": round(len(detected) / len(cluster), 3) if cluster else None,
        "mean_hotspot_recall": round(sum(recalls) / len(recalls), 3) if recalls else None,
    }


def run_benchmark(
    genes: Optional[List[str]] = None, iterations: int = BENCHMARK_ITERATIONS
) -> Dict:
    """Run the live tool over the benchmark panel and score each gene.

    Imports the tool lazily to avoid a circular import with ``main``.
    """
    from analysis import find_mutation_pockets
    from main import build_gene_data

    panel = genes or list(KNOWN_HOTSPOTS.keys())
    results: List[Dict] = []
    for gene in panel:
        spec = KNOWN_HOTSPOTS.get(gene)
        if spec is None:
            results.append({"gene": gene, "error": "no ground-truth hotspots defined"})
            continue
        try:
            data = build_gene_data(gene)
            pr = find_mutation_pockets(data, iterations=iterations)
            validated = [
                m.position for m in data.mutations if getattr(m, "wt_match", None)
            ]
            res = score_gene(gene, spec, pr, validated)
            res["data_source"] = getattr(data, "data_source", None)
            res["mutations_analysed"] = len(data.mutations)
        except Exception as exc:  # keep the panel running on per-gene failure
            res = {"gene": gene, "error": str(exc)}
        results.append(res)

    return {
        "reference": REFERENCE,
        "iterations": iterations,
        "genes": results,
        "summary": summarize(results),
    }


def format_report(report: Dict) -> str:
    """Render the benchmark report as a readable text table."""
    lines = []
    lines.append("=" * 78)
    lines.append("MUTATION POCKET DETECTION - REFERENCE-SET RECOVERY CHECK")
    lines.append(report["reference"])
    lines.append(f"Monte-Carlo iterations: {report['iterations']}")
    lines.append("=" * 78)
    header = f"{'GENE':<8}{'EXP':<9}{'SIG':<5}{'RECALL':<8}{'VERDICT'}"
    lines.append(header)
    lines.append("-" * 78)
    for r in report["genes"]:
        if "error" in r:
            lines.append(f"{r['gene']:<8}{'-':<9}{'-':<5}{'-':<8}ERROR: {r['error']}")
            continue
        recall = "n/a" if r["recall"] is None else f"{r['recall']:.2f}"
        sig = "yes" if r["significant"] else "no"
        lines.append(
            f"{r['gene']:<8}{r['expectation']:<9}{sig:<5}{recall:<8}{r['verdict']}"
        )
        if r.get("observed_hotspots") is not None:
            lines.append(
                f"        observed hotspots {r['observed_hotspots']} | "
                f"recovered {r['recovered_hotspots']} | "
                f"source {r.get('data_source')}"
            )
    lines.append("-" * 78)
    s = report["summary"]
    lines.append(
        f"SUMMARY: detection {s['cluster_genes_passed']}/{s['cluster_genes_evaluated']} "
        f"(rate {s['detection_rate']}), mean hotspot recall {s['mean_hotspot_recall']}"
    )
    lines.append("=" * 78)
    return "\n".join(lines)


if __name__ == "__main__":
    import sys

    sel = None
    if len(sys.argv) > 1:
        sel = [g.strip().upper() for g in sys.argv[1].split(",") if g.strip()]
    rep = run_benchmark(sel)
    print(format_report(rep))
