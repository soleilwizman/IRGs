# P4b — residue 106 re-test with a switch I anchor (amendment A12)

Written 2026-12-22. The user approved it ("OK", 2026-12-22). Nothing has yet been read at any of the
new positions. No GPU is used: the test reuses the Evo 2 fast-pass scores
(results/full/merged/fastpass.npz). The recorded P4 verdict (FAIL, opposite direction) stays as written.
P4b is reported beside it.

**Why.** A11b found that the MAFFT alignment misplaces switch I in most control families. The
controls' conserved Thr lands in the Irga6 T108 column, not T102. Era's structure (7C1O) confirms
this. So P4 compared IRG residue 106 with control positions that are probably not equivalent. P4b
anchors on the one residue that should line up: the switch I Thr. Irga6 T102 sits 2.6–3.6 Å from
the nucleotide in every Irga6 structure, and E106 is that Thr + 4 (Irga6 numbering, no gaps).

**What I already know.**
- The residue letters that the A11 superposition paired with E106 in families F01, F02, F10 and F13.
  They are disclosed in A11b and are not used here.
- Which column the conserved Thr falls in for each family (A11b table). I have not looked at the
  residue at Thr + 4 in any control.

## Control side: finding each control's switch I Thr

The controls are the 189 P4 controls and their families (data/r106/controls.tsv, MMseqs2 30%/80%).

**P-loop Lys.** This is the control's residue in the full_all.aln column of Irga6 K82. If it is not a
Lys, the control is "unanchored".

**Route 1, structure (any family).**
- *Candidate structures.* Local BLAST+ of the family representative against pdb_seqres, keeping up
  to 500 hits. A hit qualifies under the A11 thresholds (E ≤ 1e-10, identity ≥ 25%).
- *What the structure must contain.* The same chain must hold a Mg²⁺ ion and a GTP-state nucleotide:
  GTP, GNP, GCP or GSP, or GDP with AlF₄⁻/AlF₃/BeF₃⁻.
- *The Thr.* A Thr whose OG1 lies ≤ 2.6 Å from that Mg. It must sit 10–50 residues after the
  chain's P-loop Lys (the chain residue BLAST pairs with the representative's P-loop Lys).
- *Which structure.* The highest-scoring qualifying hit, taking the first chain that meets these conditions.
- *Transfer.* The structure's Thr goes to the representative through the BLAST alignment, and the
  representative's residue there must be Thr. It then goes to each member through a MAFFT (--auto)
  alignment of the family, and the member's residue there must be Thr. A member that fails either
  check is "unanchored".

**Route 2, sequence (families of ≥ 3 members with no Route 1 structure).**
- *Candidates.* Columns of the family MAFFT alignment where at least 80% of members have Thr, and
  where the representative's residue sits 15–30 residues after its P-loop Lys.
- *Choice.* The candidate with the highest share of Thr. A tie goes to the one closest to
  Lys + 20, the Irga6 spacing. No candidate means the family is unresolved.
- *Members.* A member's switch I Thr is its residue in that column, which must be Thr; otherwise
  the member is "unanchored".

**Route 2 is used only if it passes validation.** Route 2 is first run on the Route 1 families whose
structural Thr lies 15–30 residues after the Lys. It is used for the other families only if it picks
the structural Thr in at least two thirds of those families, with at least 2 families to judge.
Otherwise the Route 2 families are reported as unresolved.

Families of 1–2 members with no Route 1 structure are unresolved.

**The 106 equivalent** is the control's own residue at switch I Thr + 4.

## IRG side

Unchanged from P4: the residue in the full_irg.aln column of Irga6 106, scored as in analyze_full.py.
As a description only, I report how many IRGs have a Thr 4 residues before it.

## Tests and decisions

**P4b (planned, primary).**
- *Measure.* Evo 2 certainty percentile within each gene at the IRG's residue 106 and at the
  control's 106 equivalent. Genus-pooled as in P4, using the genus median.
- *Test.* One-sided Mann–Whitney, IRG above control.
- *Verdicts.* "PASS" if p < 0.01, P4's threshold. "FAIL, opposite direction" if the control median is
  higher than the IRG median. "FAIL, no clear difference" otherwise.
- *Minimum size.* At least 30 control genera anchored, the A6 rule. Otherwise "too few anchored
  controls to test".
- *Multiple testing.* The Holm family is unchanged; P4b replaces nothing in it, and its p-value is
  reported raw.

**Residue identity (planned, secondary; this is the conjecture's outgroup claim).** Share of
anchored controls with Asp or Glu at the 106 equivalent:
- ≤ 20%: "consistent with the conjecture". An acidic residue there is rare outside IRGs in our
  controls.
- ≥ 50%: "against the conjecture".
- Otherwise "mixed".

**Reported with both.**
- How many controls and genera were anchored, by family and route.
- How often the 106 equivalent is the same residue as P4's MAFFT 106 residue.
- Both readouts without the translation GTPases (F01 EF-Tu, F02 CysN/EF-1α), labelled exploratory.
