# Residue 106 check — outcome of A11 and exploratory follow-up A11b

Written 2026-12-22, after the A11 mapping ran and before any of the A11b numbers below were computed.

## A11 outcome (as pre-registered)

**Undetermined.** Families F01–F13 cover 91% of the 189 P4 controls. Seven of them (130 controls) got
a structure, and every one failed the sanity check. Irga6 K82 paired with a Lys in all of them, but
Irga6 T102 (the switch I Thr) never paired with a Thr. Instead it paired with Gln (EF-Tu, 6GFU),
Ile (Era, 7C1O) or Val (AFDB P07776). For EF-1α/CysN (4CXH), MnmE (3GEH), YchF (1JAL) and FeoB (2WJH)
it had no partner. The other six families (59 controls) got no structure under the A11 thresholds.
No control was resolved, so the fixed decision rule has nothing to judge. The code first printed
"partial", the catch-all case; it now prints "undetermined".

**Deviation.** NCBI web BLAST sat in the queue for more than 10 minutes. I used BLAST+ 2.17.0 locally
instead, against the wwPDB pdb_seqres file (downloaded 2026-12-22, 1,131,319 protein chains) and
UniProt Swiss-Prot (downloaded 2026-12-22). The thresholds are those of A11.

**Why the sanity check fails.** T102 is the switch I Thr: it sits 2.6–2.9 Å from the GMPPNP in
Irga6 1TQ6 and 5FPH. The control structures are in other nucleotide states or have no nucleotide,
and switch I changes shape with the nucleotide. EF-Tu's switch I is the textbook case. The two
domains also superpose only loosely (TM-score 0.31–0.52). So switch I cannot be compared across
these structures residue by residue.

**Disclosure.** While debugging I saw the residue paired with E106 for four families:

| Family | Structure | Residue paired with E106 (1TPZ / 1TQ2) | Distance (Å) |
|---|---|---|---|
| F01 | 6GFU | Ala / Ala | 9.7 / 6.0 |
| F02 | 4CXH | Gly / Glu | 2.7 / 1.5 |
| F10 | 7C1O | Ala / Gly | 5.9 / 4.2 |
| F13 | AFDB P07776 | Arg / Arg | 1.3 / 2.9 |

None of the four families passed the sanity check, so none of these counts. Since I have seen them,
I will not write a new structural rule tuned to rescue the check. A11 stays undetermined.

## A11b — exploratory, labelled as such

**What the BLAST step showed.** The P4 control set is mostly translation and housekeeping GTPases:

| Family | Controls | Top hit | Identity |
|---|---|---|---|
| F01 | 63 | EF-Tu | 84% |
| F02 | 23 | CysN / EF-1α | 31–50% |
| F03 | 22 | MnmE / HydF-like | 36–44% |
| F05 | 12 | YchF | 34% |
| F10 | 4 | Era | — |
| F12 | 3 | FeoB | — |

F05 is YchF-like but escaped the A6 YchF exclusion. Only F06 (11 controls) hits an immunity-related
GTPase (8JQZ, 23%; mouse Irg GTPase 10 in Swiss-Prot). In plan terms these are all valid controls,
since they are related GTPases. But a third of the set is a single essential, very conserved protein.

**Questions.** These use only existing numbers: no new scoring, no GPU.
1. For each family, which residue sits in the MAFFT column of Irga6 106, and what is the Evo 2
   percentile there? The percentile is the genus median, computed exactly as in P4.
2. Re-run P4 without the translation and housekeeping families F01 (EF-Tu), F02 (CysN/EF-1α) and
   F05 (YchF-like). The test is the same: genus-pooled one-sided Mann–Whitney, IRG above controls.
3. Run the same P4 comparison on F06 alone (the IRG relatives), if it covers ≥ 3 genera.

**How I will read them.**
- Suppose IRG 106 still falls below the remaining controls in question 2 (control median above the
  IRG median). Then P4's opposite-direction result is not an artefact of EF-Tu dominance.
- If the direction flips (IRG median above the control median), P4's failure came from the make-up
  of the control set. P4 would then need to be repeated with a balanced control set.
- If the medians differ by less than 10 percentile points, the result is called "no clear difference".
- Whatever happens, the recorded P4 verdict (FAIL, opposite direction) stays as it is. These are
  descriptive follow-ups.
