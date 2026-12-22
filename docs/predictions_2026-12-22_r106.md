# Residue 106 structural check — amendment A11

Written 2026-12-22, before any control was mapped onto a structure. The user approved the check
("yes", 2026-12-22). No GPU. Nothing here changes a recorded verdict.

**Why.** The conjecture says none of its 37 outgroup GTPases has Asp or Glu at the position of
Irga6 E106. In our P4 control set (189 related GTPases), the residue in the MAFFT column of Irga6 106
is Asp in 116 (exploratory readout). A sequence alignment across GTPase families is least reliable in
loops, and E106 sits in switch I, which is unresolved in PDB 1TQ4 (the structure used so far). This
check asks whether the controls' Asp sits at the structurally equivalent position.

**Irga6 references.** PDB 1TPZ chain A (GDP, 2.0 Å) and 1TQ2 chain A (GMPPNP, 2.7 Å): the best-resolved
structure in each nucleotide state with residues 98–112 resolved.

**Families.** MMseqs2 `easy-cluster --min-seq-id 0.3 -c 0.8 --cov-mode 0` on the 189 P4 controls.
Families are taken in decreasing size until at least 90% of controls are covered; the rest are
reported as unresolved.

**One structure per family.** Representative = MMseqs centroid. NCBI BLAST (blastp) against the PDB:
the best hit with E ≤ 1e-10 and ≥ 25% identity whose alignment covers the representative's residues in
the MAFFT columns of Irga6 98–112 and whose structure has those residues resolved. If none, the
AlphaFold DB model of the best Swiss-Prot hit under the same thresholds. If none, unresolved.

**Superposition.** TM-align of the family structure's GTPase domain (the representative's MMR_HSR1
envelope ± 10 residues, mapped through BLAST) onto the Irga6 GTPase domain (residues 60–260), for each
reference. The structural equivalent of E106 is the residue TM-align pairs with E106 at Cα–Cα ≤ 3.5 Å;
otherwise "no equivalent". Sanity check: P-loop Lys (Irga6 K82) and switch I Thr (T102) must pair with
a Lys and a Thr in the family structure, or the family is reported as "superposition unreliable".

**Mapping.** Structure residue → representative (BLAST alignment) → each family member (MAFFT
alignment of the family). Each control's residue at that position is read.

**Readout.** Share of resolved controls with Asp or Glu at the structural equivalent of Irga6 106,
per reference. Fixed decision:
- *Discrepancy stands*: ≥ 50% in both references. An acidic residue at 106 is then not unique to IRGs
  in our control set.
- *Alignment artifact*: ≤ 20% in both references. The 116 of 189 came from misalignment.
- *Partial*: anything else.

**Exploratory.** The identity of each family's structure (PDB title or Swiss-Prot name). P4 re-read
at the structural positions using the existing Evo 2 fast-pass scores (no new scoring); the planned
P4 verdict stays as recorded.
