# Oral obeldesivir protects nonhuman primates from lethal Ebola disease caused by Bundibugyo virus: Nanostring and LEGENDplex analyses

> Manuscript in preparation.

## Nanostring methods
Total RNA was extracted from blood inactivated in AVL and used to quantify 770 immune-associated mRNAs via the Nanostring nCounter NHP Immunology v2 panel (Bruker #115000276). mRNAs were quantified with the nCounter SPRINT; **raw data were deposited in NCBI GEO ([GSE349524](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE349524))**. Raw RCC files generated for this study and raw RCC files from NCBI GEO [GSE336667](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE336667) were imported into [nSolver v4.0](https://nanostring.com/products/ncounter-analysis-system/ncounter-analysis-solutions/), and a background-thresholded count matrix was generated using the default parameters. **Code is available in [`nanostring.r`](nanostring.r), and outputs are available in [`nanostring/`](nanostring)**. 

## LEGENDplex methods
Circulating proteins in gamma-irradiated plasma were quantified using [LEGENDplex bead-based immunoassays](https://www.biolegend.com/en-us/immunoassays/legendplex) (Biolegend). Raw `.fcs` files were imported into [Qognit cloud-based Data Analysis Software](https://www.biolegend.com/en-us/immunoassays/legendplex/support/software) (BioLegend) which determined concentrations of experimental samples via 5-parameter logistic regression curve-fitting to each assay standard curve. **Code is available in [`legendplex.r`](legendplex.r), and outputs are available in [`legendplex/`](legendplex)**

## Analyses
Differential expression analyses were performed with [`limma v3.68.4`](https://doi.org/10.1093/nar/gkv007) in R v4.6.1. Other statistical comparisons were performed with [`rstatix v1.1.0`](https://rpkgs.datanovia.com/rstatix/). Batch effect was regressed with `limma`'s `removeBatchEffect` function.
1. **Disease stage assignment:** mRNA count and protein abundance matrices were clustered with [`NBClust v3.0.1`](http://www.jstatsoft.org/v61/i06/). Cluster assignments were used to determine disease stages for each dataset. 
1. **Longitudinal:** `~Batch+Stage` Samples were segregated by treatment-outcome group, binned by disease stage, and compared to all pre-challenge baseline samples available. For example, Obeldesivir-early samples were compared to all baseline samples.
2. **Between treatment-outcome groups:** `~Batch+Group+Stage+Group:Stage` Post-challenge disease stages were compared between treatment-outcome groups (i.e., obeldesivir vs. succumbing controls and obeldesivir vs. surviving controls), controlling for differences from baseline.
