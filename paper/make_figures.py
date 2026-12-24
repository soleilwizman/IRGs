"""Figures for the preprint draft (bacterial IRG-like GTPases in defense hotspots).

Reads only committed result tables; writes paper/figures/fig{1,2,3}.{png,pdf}.
Run from the repo root:  python -I paper/make_figures.py
"""
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

ACCENT = "#2563c9"   # one accent: the IRG
DARK = "#4a4a4a"     # reference marks, known defense genes
MID = "#8c8c8c"
LIGHT = "#c8c8c8"    # other genes
TEXT = "#1a1a1a"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
    "axes.labelsize": 8, "axes.edgecolor": MID, "axes.linewidth": 0.6,
    "xtick.color": DARK, "ytick.color": DARK, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 300, "pdf.fonttype": 42,
})


def panel(ax, letter):
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=11,
            fontweight="bold", ha="right", va="bottom", color=TEXT)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


# ---------- Figure 1: catalogue and structure ----------
def fig1():
    with open(ROOT / "data/full_sets/irg.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 255, len(rows)
    phyla = Counter(r["phylum"] for r in rows)
    genomes = len({r["genome"] for r in rows})
    genera = len({r["genus"] for r in rows})

    with open(ROOT / "results/defense6/tm_scores.tsv") as f:
        tm = [r for r in csv.DictReader(f, delimiter="\t") if r["protein"].startswith("BIRG|")]
    assert len(tm) == 255, len(tm)
    animal = ["IRGC_human", "Irga6_mouse", "Irgb6_mouse", "Irgm1_mouse", "IRGM_human"]
    other = [k for k in tm[0] if k not in animal + ["protein", "length", "plddt"]]
    best_animal = [max(float(r[k]) for k in animal) for r in tm]
    best_other = [max(float(r[k]) for k in other) for r in tm]
    med = lambda v: sorted(v)[len(v) // 2] if len(v) % 2 else sum(sorted(v)[len(v) // 2 - 1:len(v) // 2 + 1]) / 2

    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1, 1.15], "wspace": 0.55})

    items = sorted(phyla.items(), key=lambda kv: kv[1])
    names = [k for k, _ in items]
    vals = [v for _, v in items]
    a.barh(range(len(names)), vals, color=ACCENT, height=0.62)
    for i, v in enumerate(vals):
        a.text(v + 1.5, i, str(v), va="center", fontsize=7, color=TEXT)
    a.set_yticks(range(len(names)))
    a.set_yticklabels(names, fontsize=7)
    a.set_xlabel("Bacterial IRGs")
    a.set_xlim(0, max(vals) * 1.15)
    a.tick_params(axis="y", length=0)
    a.set_title(f"{len(rows)} IRGs in {genomes} genomes, {genera} genera, {len(phyla)} phyla",
                loc="left", fontsize=8.5, color=TEXT)
    panel(a, "A")

    bins = [x / 50 for x in range(15, 51)]
    b.hist(best_other, bins=bins, color=LIGHT, label="Best other\nGTPase family")
    b.hist(best_animal, bins=bins, color=ACCENT, label="Best animal IRG")
    ma, mo = med(best_animal), med(best_other)
    ymax = b.get_ylim()[1]
    for m, c, lab in ((ma, ACCENT, f"median {ma:.2f}"), (mo, DARK, f"median {mo:.2f}")):
        b.axvline(m, color=c, lw=0.8, ls=(0, (3, 2)))
        b.text(m + 0.01, ymax * 0.93, lab, color=TEXT, fontsize=7)
    b.set_xlabel("TM-score of ESMFold model to reference\n(normalised by bacterial protein length)")
    b.set_ylabel("Bacterial IRGs")
    b.set_xlim(0.3, 1.0)
    b.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0.25, 0.78))
    b.set_title("Every bacterial IRG matches an animal IRG best", loc="left", fontsize=8.5, color=TEXT)
    panel(b, "B")
    save(fig, "fig1")
    return dict(phyla=len(phyla), median_animal=round(ma, 3), median_other=round(mo, 3))


# ---------- Figure 2: neighbour enrichment ----------
def fig2():
    s1 = json.load(open(ROOT / "results/defense2/readout.json"))
    d3 = json.load(open(ROOT / "results/defense3/readout.json"))
    part = json.load(open(ROOT / "results/defense7/partner.json"))["primary"]

    # Values recorded in the pre-registration documents (A14, A16); read from readouts where keyed.
    rows = [
        ("All loci (primary)", s1["bar1"]["R"], part["ANY"]["ci95"], True),
        ("Asp-type IRGs", s1["reported"]["asp_type"]["R"], None, False),
        ("Glu-type IRGs", s1["reported"]["glu_type"]["R"], None, False),
        ("PADLOC candidates counted", s1["reported"]["secondary_definition"]["R"], None, False),
        ("Matched on accessory neighbours", 2.37, None, False),
        ("Also matched on mobile elements", 2.15, None, False),
        ("DefenseFinder only", 2.86, None, False),
        ("PADLOC only", 3.19, None, False),
        ("No restriction\u2013modification", 3.10, None, False),
        ("No type I restriction\u2013modification", 2.77, None, False),
        ("Loci with all 20 neighbours", 2.47, None, False),
        ("Lowest leave-one-phylum-out", 2.12, None, False),
        ("\u00b15-gene window", 3.09, None, False),
        ("Against rare GTPases", 1.88, None, False),
    ]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.9})
    y = list(range(len(rows)))[::-1]
    for yi, (lab, r, ci, primary) in zip(y, rows):
        if ci:
            a.plot(ci, [yi, yi], color=ACCENT, lw=1.2, solid_capstyle="butt")
        a.plot(r, yi, "o", ms=5.5 if primary else 4.2, color=ACCENT if primary else DARK,
               mec="white", mew=0.6, zorder=3)
        a.text(5.35, yi, f"{r:.2f}", va="center", ha="right", fontsize=7, color=TEXT)
    a.axvline(1, color=MID, lw=0.7)
    a.axvline(2, color=MID, lw=0.7, ls=(0, (3, 2)))
    a.text(0.97, len(rows) - 0.35, "no enrichment", fontsize=6.5, color=DARK, ha="right")
    a.text(2.03, len(rows) - 0.35, "pre-specified bar", fontsize=6.5, color=DARK)
    a.set_yticks(y)
    a.set_yticklabels([r[0] for r in rows], fontsize=7)
    a.tick_params(axis="y", length=0)
    a.set_xlim(0, 5.4)
    a.spines["left"].set_visible(False)  # the "no enrichment" label would cross it
    a.set_ylim(-0.7, len(rows) + 0.4)
    a.set_xlabel("R, defense-linked IRG loci \u00f7 matched genes")
    a.set_title("IRG loci are defense-linked 2.9\u00d7 as often as matched genes", loc="left", fontsize=8.5, color=TEXT)
    panel(a, "A")

    cls = [("CRISPR-Cas", part["CR"]), ("Restriction\u2013\nmodification", part["RM"]), ("Other defense", part["OTHER"])]
    for i, (lab, c) in enumerate(cls):
        lo, hi = c["ci95"]
        b.plot([lo, hi], [i, i], color=DARK, lw=1.2, solid_capstyle="butt")
        b.plot(c["R"], i, "o", ms=5, color=DARK, mec="white", mew=0.6, zorder=3, clip_on=False)
    b.axvline(1, color=MID, lw=0.7)
    b.set_yticks(range(len(cls)))
    b.set_yticklabels([f"{c[0]}\n{c[1]['irg_loci_with']} of 178 IRG loci" for c in cls], fontsize=7)
    b.tick_params(axis="y", length=0)
    b.set_xlim(0, 7.3)
    b.set_ylim(-0.5, len(cls) - 0.1)
    b.invert_yaxis()
    q = part["Q"]
    b.set_xlabel("R with 95% genus-bootstrap interval")
    r2 = lambda x: f"{int(x * 100 + 0.5) / 100:.2f}"
    b.set_title("No detectable preference for\nCRISPR or restriction", loc="left", fontsize=8.5, color=TEXT)
    # Below the axis label, so no reference line runs through it.
    b.text(0.0, -0.16, f"Ratio, CRISPR or restriction : other = {r2(q['Q'])}\n(95% interval {q['ci95'][0]:.1f}\u2013{q['ci95'][1]:.1f})",
           transform=b.transAxes, ha="left", va="top", fontsize=6.8, color=TEXT)
    panel(b, "B")
    save(fig, "fig2")


# ---------- Figure 3: hotspot ----------
def gene(ax, x, y, w, label, color, txt="white", h=0.5):
    ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                fc=color, ec="none"))
    ax.text(x + w / 2, y, label, ha="center", va="center", fontsize=7, color=txt)


def fig3():
    chk = json.load(open(ROOT / "results/defense8/checks.json"))
    sp = chk["species"]
    rare = chk["summary"]["rare_nondefense_u_mean_by_species"]
    pos = chk["summary"]["positive_control_rare_defense_u_mean"]
    loc = json.load(open(ROOT / "results/defense8/locus.json"))
    readout = json.load(open(ROOT / "results/defense8/readout.json"))

    fig = plt.figure(figsize=(7.2, 4.6))
    a = fig.add_axes([0.03, 0.58, 0.94, 0.36])
    b = fig.add_axes([0.24, 0.07, 0.72, 0.36])
    fig.text(0.01, 0.97, "A", fontsize=11, fontweight="bold", color=TEXT, va="top")
    fig.text(0.01, 0.53, "B", fontsize=11, fontweight="bold", color=TEXT, va="top")

    # A: schematic (illustrative, not data)
    a.set_xlim(0, 10)
    a.set_ylim(-0.2, 3.4)
    a.axis("off")
    tracks = [
        ("Strain with IRG", [("IRG", ACCENT, "white", 1.6)]),
        ("Strain without IRG", [("another defense system", DARK, "white", 2.6)]),
        ("Strain without IRG", []),
    ]
    for k, (lab, genes) in enumerate(tracks):
        y = 2.7 - k * 1.0
        a.text(0.0, y, lab, va="center", fontsize=7.5, color=TEXT)
        a.plot([2.2, 9.6], [y, y], color=LIGHT, lw=1, zorder=0)
        gene(a, 2.4, y, 1.3, "core A", LIGHT, TEXT)
        gene(a, 8.1, y, 1.3, "core B", LIGHT, TEXT)
        x = 3.9
        for g, c, t, w in genes:
            gene(a, x, y, w, g, c, t)
            x += w + 0.15
        if not genes:
            a.text(5.9, y, " empty ", ha="center", va="center", fontsize=6.5, color=DARK, backgroundcolor="white")
    a.annotate("", xy=(3.85, 3.25), xytext=(8.05, 3.25),
               arrowprops=dict(arrowstyle="<->", color=DARK, lw=0.7))
    a.text(5.95, 3.33, "the IRG spot, between the same two core genes", ha="center", va="bottom",
           fontsize=7, color=TEXT)
    a.text(0.0, -0.1, "Schematic. d = share of strains without the IRG that carry a defense gene in the spot; "
           "each species' IRG spot is ranked against matched spots (u).", fontsize=6.8, color=DARK)

    # B: per-species u
    pairs = {"s__Aeromonas dhakensis": "\u2020", "s__Aeromonas hydrophila": "\u2020",
             "s__Aeromonas rivipollensis": "\u2021", "s__Aeromonas veronii": "\u2021"}
    names = sorted(sp, key=lambda s: sp[s]["irg_u"])
    for i, s in enumerate(names):
        b.plot([rare[s], pos[s]], [i, i], color=LIGHT, lw=0.8, zorder=1)
        b.plot(rare[s], i, "o", ms=4.5, mfc="white", mec=MID, mew=0.9, zorder=2)
        b.plot(pos[s], i, "D", ms=4, color=DARK, mec="white", mew=0.5, zorder=2)
        b.plot(sp[s]["irg_u"], i, "o", ms=6, color=ACCENT, mec="white", mew=0.6, zorder=3)
    labels = []
    for s in names:
        g, e = s[3:].split(" ", 1)
        labels.append(f"{g[:2]}. {e}{' ' + pairs[s] if s in pairs else ''}")
    b.set_yticks(range(len(names)))
    b.set_yticklabels(labels, fontsize=7, style="italic")
    b.tick_params(axis="y", length=0)
    b.axvline(0.5, color=MID, lw=0.7)
    b.text(0.505, len(names) - 0.45, "like controls", fontsize=6.5, color=DARK)
    b.set_xlim(0.45, 1.02)
    b.set_ylim(-0.6, len(names) - 0.2)
    b.set_xlabel("u, percentile of defense occupancy among matched spots")
    U = readout.get("U", readout.get("primary", {}).get("U"))
    Uu = loc.get("U_units")
    title = f"IRG spots rank like spots of rare defense genes (U = {U:.3f}, p = 0.0001)"
    b.set_title(title, loc="left", fontsize=8.5, color=TEXT)
    h = [plt.Line2D([], [], ls="", marker="o", ms=6, color=ACCENT, mec="white", label="IRG spot"),
         plt.Line2D([], [], ls="", marker="D", ms=4, color=DARK, mec="white", label="Rare defense genes (mean)"),
         plt.Line2D([], [], ls="", marker="o", ms=4.5, mfc="white", mec=MID, label="Rare other genes (mean)")]
    fig.legend(handles=h, frameon=False, fontsize=7, loc="center", ncol=3, bbox_to_anchor=(0.6, 0.505))
    save(fig, "fig3")
    return dict(U=U, U_units=Uu)


if __name__ == "__main__":
    print(fig1())
    fig2()
    print(fig3())
