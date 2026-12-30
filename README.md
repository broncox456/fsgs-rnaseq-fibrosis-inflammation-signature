# FSGS glomerular transcriptomics: differential expression and case heterogeneity

**Cristian Arias Ramírez, MD, MSc | Precision nephrology and bioinformatics**

The project separates two questions: which glomerular transcripts differ between FSGS and living donor controls, and whether the FSGS cases alone show a reproducible molecular subgroup structure. The two analyses must not be conflated.

![Case-only PCA and clustering stability](results/revision/case_only_pca.png)

## Revised findings

| Analysis | Finding |
| --- | --- |
| Primary RNA-seq cohort | NEPTUNE-related public glomerular counts GSE254957/GSE197307: 93 FSGS cases and 8 living transplant donors. DESeq2 on integer counts with an explicit expression filter; 22,990 genes with valid FDR, 2,402 at FDR <0.05 and absolute log2FC ≥1. |
| External glomerular replication | ERCB GSE104948: 18 strictly labelled FSGS and 21 living donors; mixed FSGS/MCD excluded. Batch-adjusted limma. 1,940 discovery DE genes mapped uniquely to Entrez; 1,168 available, 929 (79.5%) agreed in direction and 541 (46.3% of comparable genes) also met targeted BH FDR ≤0.05. Cross-platform Spearman rho 0.211. |
| Case-only clustering | Two clusters among the 93 cases (42/51), silhouette 0.18; k=3 and k=4 silhouettes 0.17 and 0.14. This is weak separation, not demonstrated biological subtypes. |
| Sensitivity | Median ARI 0.89 (5th–95th percentiles 0.41–1.00) in 100 case subsamples. Feature-count sensitivity was inconsistent: ARI 0.13 for 250 and 0.96 for 1,000 variable features compared with 500. |

The strongest result is independently corroborated disease-associated transcription, not the subgrouping. Cluster labels are sensitive to feature count and should not be described as robust clinical phenotypes or as evidence of disease progression. No outcome follow-up, histologic severity, response or independent subgroup validation is available here.

## Reproduce

    Rscript revision/fsgs_models.R data/processed/fsgs_counts_final.csv data/metadata/fsgs_metadata_final.csv
    Rscript revision/external_ercb.R PATH_TO_GPL22945_MATRIX.txt.gz PATH_TO_GPL24120_MATRIX.txt.gz
    python tests/verify_revision.py

[Protocol and source references](revision/METHODS.md)

- [Disease-control model](results/revision/fsgs_control_deseq2.tsv)
- [External replication](results/revision/ercb_signature_replication.tsv)
- [External summary](results/revision/external_summary.tsv)
- [Case-only cluster quality](results/revision/case_only_cluster_quality.tsv)
- [Subsample stability](results/revision/case_only_stability.tsv)
- [Feature-count sensitivity](results/revision/case_only_feature_sensitivity.tsv)

Historical results and scripts remain in the repository, but the current interpretation and primary results are in results/revision. The discovery cohort is markedly imbalanced, lacks verified age/sex and clinical longitudinal variables, and uses living donor controls whose sampling differs from patient biopsies. The European cohort represents independent molecular corroboration across networks; it is not clinical biomarker validation. Cross-network participant identity cannot be independently checked from de-identified deposits. No new participant records are distributed.

[Research portfolio](https://github.com/broncox456) · [ORCID](https://orcid.org/0009-0009-7503-222X)
