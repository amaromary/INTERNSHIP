## Project Overview
Long Interspersed Element-1 (**LINE-1** or **L1**) retrotransposons comprise approximately 17% of the human genome. While epigenetic silencing represses LINE-1 elements in non-transformed somatic tissues, widespread epigenetic derepression in malignancies—such as **cutaneous melanoma**—promotes the transcription and aberrant splicing of retrotransposons into adjacent host gene exons. These **LINE-1 chimeric transcripts** generate novel protein isoforms, induce premature termination via alternative polyadenylation, or perturb functional protein domains.
This repository provides an end-to-end, reproducible computational framework to:
1. **Benchmark Detection Algorithms:** Quantitatively evaluate the sensitivity, structural class recall, and false-positive baseline of state-of-the-art chimeric discovery tools (**FREDY** vs. **TEProf2**) using synthetic ground-truth and negative-control RNA-seq simulations.
2. **Profile Real Melanoma Cohorts:** Perform exploratory data analysis (EDA) and cross-tool comparisons across both **Paired-End** ($N=19$, GSE144293) and **Single-End** ($N=21$, GSE91065) primary melanoma RNA-seq transcriptomes.
3. **Isolate High-Confidence Drivers:** Filter major chimeric isoforms ($\Psi \ge 0.50$, expression $\ge 100\text{ TPM/FPKM}$) and uncover cross-cohort conserved retrotransposon fusions targeting cancer-critical pathways.
---
