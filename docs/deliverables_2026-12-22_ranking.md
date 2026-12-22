# Ranked IRG loci and wet-lab shortlist — amendment A10

Written 2026-12-22, before the ranked table was built and before any culture-collection record
was fetched. The user approved building both ("ok", 2026-12-22). No GPU. The plan asks for "a
ranked table of IRG loci by defense signal, with host species and whether the host grows in the
lab" and "a wet-lab shortlist", naming *Vibrio parahaemolyticus* as a natural first candidate.
This is a ranking for follow-up, not a test: no p-values, no pass rule.

## A10a. Ranked table

**Loci.** The 226 IRG loci of Experiment 2a (A9a), plus the *V. parahaemolyticus* CDC_K4557 IRG
(WP_020838810.1, GCF_000430425.1; the pilot gene). That genome is not a GTDB representative, so
it was not in 2a; its IRG window is built and annotated exactly as in A9a (same scripts, tool
versions and databases) and it is marked as outside the scored set.

**Order.** Sorted by, in turn:
1. Defense fraction of the 20 neighbours (A9a's measure), high first.
2. Number of distinct defense systems among the neighbours (DefenseFinder systems plus PADLOC
   systems other than `DMS_other`), high first.
3. Mobile fraction of the neighbours, high first.
4. Full neighbourhood (20 neighbours) before windows cut by a contig end.

**Host and lab status.** Host names from GTDB r232 metadata (GTDB species; NCBI organism name and
strain). Lab status, from GTDB r232 metadata and the genome's NCBI BioSample record:
- *Can be ordered*: the assembly is from type material, or the BioSample lists a strain held by a
  public culture collection (ATCC, DSM, JCM, NBRC, LMG, NCTC, CCUG, CIP, KCTC, NCIMB, NRRL, CECT,
  VKM, BCRC, CGMCC, MCCC, KACC, ICMP, NCCB, PCC, CCAP, UTEX, IAM, IFO, NIES, BCCM, CCM, CFBP).
- *Isolated, not in a public collection*: the genome is not marked as derived from a metagenome,
  environmental sample or single cell, and no collection record is found.
- *Never grown*: the genome is marked as derived from a metagenome, environmental sample or
  single cell.

**Columns.** Rank, genus, GTDB species, NCBI organism and strain, IRG type (Asp or Glu), whether
the gene is complete, defense fraction, systems found, mobile mark, contig length, lab status.

## A10b. Wet-lab shortlist

Rules, applied in order:
1. At least one defense gene among the IRG's 20 neighbours.
2. Lab status *can be ordered*.
3. The IRG gene is complete (not cut at either end).
4. At most one locus per genus: the highest ranked.
5. The top 5 by rank.
6. *V. parahaemolyticus* CDC_K4557 is added as the plan's named candidate, whatever its
   neighbourhood shows; its result is reported as it comes out.

If fewer than 5 loci pass rules 1–4, the shortlist lists those that do, then the best
*isolated, not in a public collection* loci, marked as such.

Not part of the rule: whether phages or genetic tools are known for a host. Any such note added
afterwards is labelled as added and cites its source.
