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

## Results (added 2026-12-22, after the readout)

**Disclosed before the readout.**
- *F06 (IRG relatives).* Route 2 anchored them on a Thr 19 residues after the P-loop Lys. A Thr 15
  residues after it sits in an R-T-G-V stretch that resembles Irga6's K-T-G-V. Under that
  alternative, the 106 equivalent would be the anchored Thr itself, which I saw while checking anchors.
  The pre-registered choice was kept.
- *EF-Tu (F01).* Anchored on the Thr of its R-G-I-T switch I. This is Thr62 in the Mg-bound
  structure 8QHC, which lies 32 residues after the Lys; this EF-Tu has a shorter loop than E. coli's.

**Anchoring** (results/p4b/anchor_stdout.txt, families.json).
- *Route 1 (structure):* 15 families. Examples: F01 EF-Tu (8QHC), F02 CysN via EF-Tu (1EFT),
  F03 and F10 via Era (7C1O, Thr38), F12 FeoB (3SS8, Thr35).
- *Route 2 (sequence):* checked against F03, F10 and F12. It agreed in F10 and F12. In F03 it chose
  the Thr one residue before the structural one, from a Thr-Thr pair. That is 2 of 3, which meets the
  rule, so Route 2 was used for F04, F06–F09, F11 and F13.
- *Unresolved:* F05 (YchF-like; its nucleotide is ATP, so it has no GTP-state structure) and
  10 single-member families.
- *Total:* 167 of 189 controls anchored, in 75 genera.

**P4b (planned): PASS.** IRG residue 106 sits at the 66th percentile (105 genera), against the 35th
at the controls' 106 equivalent (75 genera). One-sided p = 1.1 × 10⁻⁴.

**Residue identity (planned): consistent with the conjecture.** 6 of 167 anchored controls (3.6%)
have Asp or Glu at Thr + 4: 4 in F04, 1 in F09, 1 in F10. In none of the 167 is the anchored position
the same residue as the MAFFT 106 residue P4 used.

**Exploratory checks.**
- *Without EF-Tu and CysN/EF-1α:* IRG 66th vs controls 48th (81 controls, 39 genera), p = 0.094.
  That is "no clear difference", so the PASS leans on EF-Tu. EF-Tu's Thr + 4 is a variable Ser/Ala at
  the 24th percentile.
- *The IRG side is not measured the same way.* Only 7 of 226 IRGs have a Thr 4 residues before
  residue 106. In the IRG alignment, the residue in the Irga6 T102 column is Val in 153 of 225 and
  Thr in 47. Residue 106 follows it by 4 (100 IRGs) or 5 (125) residues, about 19–20 residues after
  the P-loop Lys; in Irga6 it is 24. So the IRGs' acidic residue is located by alignment to Irga6,
  while the controls' position is located by their Thr. The two are not the same landmark.
- *Offset sensitivity (acidic share in anchored controls):*

  | Offset | Thr + 2 | Thr + 3 | Thr + 4 | Thr + 5 | Thr + 6 |
  |---|---|---|---|---|---|
  | Acidic | 54/167 | 0 | 6 | 20 | 0 |

  At the offsets that match the IRGs' spacing (+4 and +5), acidic residues stay at or below 12%.

**Reading.** On a fair anchor, controls almost never carry an acidic residue where Irga6 has E106.
That reverses the earlier 116/189 figure, which came from the misaligned column, and supports the
conjecture's outgroup claim. The planned Evo 2 test now passes. However, it depends on EF-Tu, and the
IRG and control positions are not found by the same landmark. It is a supporting result, not a
decisive one.
