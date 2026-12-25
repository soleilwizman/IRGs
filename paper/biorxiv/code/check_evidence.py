"""Verify the catalogue subsets, Table 1, site permutations and Figure 4C."""
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median
import csv
import json

import numpy as np


def table(name):
    with open(name) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load(name):
    return json.loads(Path(name).read_text())


def check_catalogue():
    loci = table("results/defense2/loci.tsv")
    assert Counter(r["type"] for r in loci) == {"D":118, "E":102, "T":5, "Q":1}
    selected = {r["gene"]: r["type"] for r in loci
                if int(r["n_reps_genus"]) >= 5 and int(r["n_matched"]) >= 3}
    assert len(selected) == 178 and list(selected.values()).count("D") == 82
    neighbors = table("results/defense2/partner_families.tsv")
    partners = [r for r in neighbors if r["n_genera"] == "21"]
    assert len({r["family_rep"] for r in partners}) == 1
    assert len({r["genus"] for r in partners}) == 21
    assert len({r["irg_gene"] for r in partners}) == len(partners) == 35
    assert all(selected[r["irg_gene"]] == "D" and r["same_strand"] == "True" for r in partners)
    assert Counter(abs(int(r["offset"])) for r in partners) == {1:34, 3:1}
    assert median(int(r["length"]) for r in partners) == 216
    folds = load("results/defense6/partners_struct.json")
    assert {r["partner"].split("|", 1)[1] for r in folds} == {r["member"] for r in partners}
    assert Counter(r["best_ref"] for r in folds) == {
        "DynA_bsub":23, "IRGC_human":10, "Irga6_mouse":1, "Irgm1_mouse":1}
    prep = load("data/defense6/prep_log.json")
    assert prep["no_gtpase_domain"]["PARTNER"] == 1
    tree = load("results/defense6/tree_readout.json")
    assert tree["n_tips"]["PARTNER"] == 34
    tips = {r["source_id"] for r in table("data/defense6/labels.tsv") if r["label"] == "BIRG"}
    linked = [r for r in loci if r["gene"] in tips]
    assert len(linked) == 222 and sum(r["irg_def"] == "True" for r in linked) == 34
    tm = [r for r in table("results/defense6/tm_scores.tsv") if r["protein"].startswith("BIRG|")]
    animal = {"IRGC_human", "Irga6_mouse", "Irgb6_mouse", "Irgm1_mouse", "IRGM_human"}
    other = set(tm[0]) - animal - {"protein","length","plddt"}
    best = lambda keys: [max(float(r[k]) for k in keys) for r in tm]
    a, b = best(animal), best(other)
    assert len(tm) == 255 and len(other) == 10 and all(x > y for x,y in zip(a,b))
    assert round(median(a),2) == .85 and round(median(b),2) == .42
    screen = load("data/defense7/power.json")
    assert [screen[k] for k in ("genomes_called","species","irg_genomes","irg_species")] == [9338,2200,17,11]
    print("Catalogue subsets, structural scores, short partners and tree coverage checked.")


def ranks(values):
    # Each site is ranked against all remaining members of its matched set.
    ordered = np.sort(values)
    lo = np.searchsorted(ordered, values, side="left")
    hi = np.searchsorted(ordered, values, side="right")
    return (lo + hi - 1) / (2 * (len(values) - 1))


def check_sites():
    available = table("data/defense8/species.tsv")
    assert len(available) == 14 and sum(int(r["genomes"]) for r in available) == 8545
    assert sum(int(r["irg_neg"]) == 0 for r in available) == 3
    species = sorted((r for r in table("species.tsv") if r["status"]=="qualifies"),
                     key=lambda r: r["species"])
    groups = load("results/defense8/locus.json")["units"]
    names = [r["species"] for r in species]
    assert len(names) == 9 and sorted(sum(groups, [])) == names and len(groups) == 7
    weights = np.array([1 / (len(groups) * next(len(g) for g in groups if sp in g)) for sp in names])
    focal, controls, pools, rounded_pools = [], [], [], []
    for row in species:
        name = row["species"][3:].replace(" ", "_")
        sites = table(f"results/defense8/spots_{name}.tsv")
        assert sites[0]["is_irg_spot"] == "1" and len(sites)-1 == int(row["n_controls"])
        assert sites[0]["n_inf"] == row["irg_spot_informative"] and sites[0]["d"] == row["irg_spot_d"]
        # At these denominators d rounded to four places uniquely determines the count.
        n = np.array([int(s["n_inf"]) for s in sites])
        d = np.array([float(s["d"]) for s in sites])
        assert all((n > 0) & (n < 10000))
        exact = np.rint(n*d)/n
        assert np.all(np.abs(exact-d) <= .00005000001)
        focal.append(exact[0])
        controls.append(exact[1:].mean())
        pools.append(ranks(exact))
        rounded_pools.append(ranks(d))  # The grouped sensitivity check used the saved site tables.
        assert abs(pools[-1][0] - float(row["u"])) <= .00005000001
    ratio = mean(focal) / mean(controls)
    assert round(ratio,3) == 2.634
    for source, w, expected in [(pools, np.ones(9)/9, .8741), (rounded_pools, weights, .8974)]:
        observed = np.dot(w, [p[0] for p in source])
        assert round(observed,4) == expected
        rng = np.random.default_rng(20261223)
        hits = sum(np.dot(w, [p[rng.integers(len(p))] for p in source]) >= observed - 1e-12
                   for _ in range(10000))
        assert hits == 0
        print(f"Site rank {observed:.4f}, {hits} of 10000 null draws at least as high.")
    print(f"Species-weighted occupancy ratio {ratio:.3f}.")


def check_pairs():
    ties, wins = [], []
    counts = Counter()
    for path in sorted(Path(".").glob("pair_*.csv")):
        by_site = defaultdict(list)
        with path.open() as stream:
            for species, site, a, b, _, _, x, y in csv.reader(stream):
                assert float(a) == float(b)
                delta = float(x) - float(y)
                counts["pairs"] += 1
                counts["ties"] += delta == 0
                by_site[site].append(delta)
        counts["sites"] += len(by_site)
        ties.append(mean(mean(x == 0 for x in xs) for xs in by_site.values()))
        wins.append(mean(mean(1 if x > 0 else 0 if x < 0 else .5 for x in xs)
                         for xs in by_site.values()))
    assert len(ties) == 9 and counts == {"sites":194,"pairs":2746,"ties":2365}
    assert round(mean(ties)*100,1) == 94.0 and round(mean(wins),3) == .504
    print(f"Paired comparison: 2365/2746 raw ties, weighted ties {mean(ties):.1%}, score {mean(wins):.3f}.")


if __name__ == "__main__":
    check_catalogue()
    check_sites()
    check_pairs()
