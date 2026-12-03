Dear Editors,

We submit "Auditable protein-surface learning: a negative-design ladder, structure-identity collapse, and a lightweight replication pipeline" for consideration as an Original Paper in Bioinformatics.

Geometric deep learning on protein molecular surfaces is an established field, but its published numbers are rarely accompanied by the one thing that makes them interpretable: the negative-sampling scheme they were measured against. This paper is a replication and audit study of protein-surface interface learning, and it makes three contributions:

1. A **negative-design ladder**: the same encoder moves from 0.988 to 0.511 AUROC across five negative-sampling designs, establishing that interface-specificity claims require at least the wrong-partner rung.

2. **Structure-identity collapse, caught**: our own strongest results (test AUROC up to 0.987) were invalidated by a pre-registered three-gate audit — an encoder trained with wrong-partner negatives scored below chance on same-structure controls while same-structure non-contacts embedded closer than true contacts. The gates are released as reusable artefacts; a second artefact (AUROC 1.00 from an asymmetric evaluation) was caught by the same infrastructure.

3. **A controlled representation comparison**: same architecture, negative design, and split — surface descriptors outperform centroid residue features by +0.44 AUROC, with ablations isolating geometric position as the dominant channel. A two-stage pipeline (localisation 0.949; partner ranking 0.818) mirrors the localise-then-rank division of the original MaSIF design at a small fraction of its engineering cost.

We position this as an audit-methodology paper, not a state-of-the-art claim: every number regenerates from deposited per-run JSON artifacts and pre-registered freeze files, negative results are reported with identified causes, and single-run limitations are stated explicitly.

For transparency: an unrelated manuscript on a different topic (evidence standards for computation-only studies) is under review at the journal; the present paper shares no data, conclusions, or text with it.

We suggest three reviewer profiles by domain rather than by name, and defer to the editors' judgement: (i) an author of protein-surface geometric-learning work; (ii) a benchmark-integrity or docking-benchmark maintainer; (iii) a reproducibility/ML-audit researcher.

Thank you for your consideration.

Sincerely,
Genlin Jiao
Independent Researcher (formerly Shenzhen Fairy Lake Botanical Garden, retired)
jiaogenlin@szbg.ac.cn
