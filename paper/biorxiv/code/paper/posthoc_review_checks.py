"""Post hoc checks added in the pre-submission review (2026-12-24). Reads results/ only.

Run from the repository root:  python -I paper/posthoc_review_checks.py
Prints: pooled vs genus-averaged enrichment, hotspot sensitivity to the choice of
control spots, and mean hotspot score by IRG type.
"""
import bisect, csv, math, random, statistics as st
from collections import defaultdict


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def neighbour():
    rows = [r for r in read("results/defense2/loci.tsv")
            if r["n_matched"] and int(r["n_matched"]) >= 3 and int(r["n_reps_genus"]) >= 5]
    for label, keep in (("all", None), ("Asp", "D"), ("Glu", "E")):
        sub = [r for r in rows if keep is None or r["type"] == keep]
        irg = sum(r["irg_def"] == "True" for r in sub) / len(sub)
        matched = (sum(float(r["matched_def_rate"]) * int(r["n_matched"]) for r in sub)
                   / sum(int(r["n_matched"]) for r in sub))
        print(f"pooled {label}: {irg:.3f} vs {matched:.3f}, ratio {irg / matched:.2f}, loci {len(sub)}")


SPECIES = [r for r in read("results/defense8/species.tsv") if r["status"] == "qualifies"]


def spots(species):
    name = species[3:].replace(" ", "_")
    rows = read(f"results/defense8/spots_{name}.tsv")
    focal = next(r for r in rows if r["is_irg_spot"] == "1")
    eligible = [r for r in rows if r["is_irg_spot"] == "0"
                and int(r["n_inf"]) >= 0.5 * int(focal["n_inf"])]
    return focal, eligible


def window(width_a, factor_m):
    def pick(eligible, a, m):
        return [r for r in eligible if abs(float(r["a"]) - a) <= width_a + 1e-9
                and m / factor_m - 1e-9 <= float(r["m"]) <= m * factor_m]
    return pick


def nearest(k):
    def pick(eligible, a, m):
        def distance(r):
            return (((float(r["a"]) - a) / 0.15) ** 2
                    + (math.log((float(r["m"]) + 0.05) / (m + 0.05)) / math.log(2)) ** 2)
        return sorted(eligible, key=distance)[:k]
    return pick


def hotspot(pick, label, draws=10000):
    scores, focal_d, control_d, pools, sizes = [], [], [], [], []
    for s in SPECIES:
        focal, eligible = spots(s["species"])
        d, a, m = float(focal["d"]), float(focal["a"]), float(focal["m"])
        controls = [float(r["d"]) for r in pick(eligible, a, m)]
        if not controls:
            continue
        scores.append((sum(c < d for c in controls) + 0.5 * sum(c == d for c in controls)) / len(controls))
        focal_d.append(d)
        control_d.append(st.mean(controls))
        pools.append(sorted(controls + [d]))
        sizes.append(len(controls))
    observed = st.mean(scores)
    rng = random.Random(3)
    hits = 0
    for _ in range(draws):
        total = 0.0
        for pool in pools:
            value = pool[rng.randrange(len(pool))]
            low, high = bisect.bisect_left(pool, value), bisect.bisect_right(pool, value)
            total += (low + 0.5 * (high - low - 1)) / (len(pool) - 1)
        hits += total / len(pools) >= observed - 1e-12
    print(f"{label}: species {len(scores)}, U {observed:.3f}, p {(1 + hits) / (draws + 1):.4f}, "
          f"occupancy ratio {st.mean(focal_d) / st.mean(control_d):.2f}, fewest controls {min(sizes)}")


def by_type():
    types = {r["species"]: r["type"] for r in read("results/defense7/r1_loci.tsv")}
    for r in read("results/defense2/loci.tsv"):
        if r["assembly"].endswith("958453765.1"):
            types["s__Phascolarctobacterium_A succinatutens_B"] = r["type"]
    for label, code in (("Asp", "D"), ("Glu", "E")):
        values = [float(s["u"]) for s in SPECIES if types.get(s["species"]) == code]
        print(f"hotspot mean u, {label}-type species: {st.mean(values):.2f} ({len(values)} species)")


if __name__ == "__main__":
    neighbour()
    for wa in (0.15, 0.10, 0.05):
        for fm in (2, 1.5, 1.25):
            hotspot(window(wa, fm), f"window a±{wa} m×{fm}")
    for k in (10, 20, 50):
        hotspot(nearest(k), f"nearest {k} controls")
    by_type()
