# IMED

IMED is a statistical framework to perform Integrative Mutation and Expression analysis for Driver detection.

## Requirements:
The statistical computing software R (tested with 4.2.0) and the following R packages are required:
* [data.table](https://CRAN.R-project.org/package=data.table) (tested with 1.17.0)
* [optparse](https://CRAN.R-project.org/package=optparse) (tested with 1.7.5)
* [gtools](https://CRAN.R-project.org/package=gtools) (tested with 3.9.5)
* [Biostrings](https://bioconductor.org/packages//release/bioc/html/Biostrings.html) (tested with 2.66.0)
* [dndscv](https://github.com/im3sanger/dndscv) (tested with 0.0.1.0)

## Step1. Running dNdScv derives gene-level driver signal which will be incorporated as priors for IMED

```         
Rscript run_dndscv.R \
--mutations=MUTATIONS_FILE \
--refcds=REFCDS_FILE \
--outdir=OUTDIR
```

where the inputs are

-   `MUTATIONS_FILE` (required): Full path to the somatic mutations file. A text file with a header line (**subject_id**: subject ID; **chr**: chromosome; **pos**: position of the mutation; **ref**: reference allele; **alt**: alternative allele; **gene**: gene name; **t_depth**: read depth of the mutation; **t_ref_count**: reference allele reads count; **t_alt_count**: alternative allele reads count). All columns are required. GRCh38 genome build should be used to match the pre-computed RefCDS file by dNdScv.
-   `REFCDS_FILE` (required): Full path to the pre-computed RefCDS file by dNdScv. Sample file `example/RefCDS_human_GRCh38_GencodeV18_recommended.rda` for human GRCh38 genome assembly is provided, which can be downloaded from [here](https://github.com/im3sanger/dndscv_data/tree/master/data).
-   `OUTDIR` (required): Directory of the output files.

### A concrete example

```         
cd IMED

Rscript run_dndscv.R \
--mutations=example/mutations.txt \
--refcds=example/RefCDS_human_GRCh38_GencodeV18_recommended.rda \
--outdir=example
```

### Output

Output dNdScv result (`OUTDIR/dndscv_result.txt`): A text file with gene-level driver signal (**pallsubs_cv**: p-value integrating all mutation types without indels; **qallsubs_cv**: q-value integrating all mutation types without indels; **pglobal_cv**: p-value integrating all mutation types with indels; **qglobal_cv**: q-value integrating all mutation types with indels).

## Step2. Running IMED derives mutation-specific posterior probabilities of driver status

``` 
Rscript run_IMED.R \
--mutations=MUTATIONS_FILE \
--expr=EXPR_FILE \
--dndscv_result=DNDSCV_RESULT_FILE \
--outdir=OUTDIR \
--p_early1=P_EARLY1 \
--p_early2=P_EARLY2 \
--p_early3=P_EARLY3 \
--p_dm1=P_DM1 \
--p_dm2=P_DM2 \
--p_dm3=P_DM3 \
--sigma2_dm=SIGMA2_DM \
--sigma2_pm=SIGMA2_PM \
--sigma2_e=SIGMA2_E \
--alpha=DIRICHLET_PAR \
--n_impsampling=N_IMPSAMPLING \
--n_mcmc=N_MCMC \
--n_burnin=N_BURNIN \
--n_chain=N_CHAIN 
```

where the inputs are

-   `MUTATIONS_FILE` (required): Full path to the somatic mutations file, which should be exactly the same input file for `run_dndscv.R`. 
-   `EXPR_FILE` (required): Full path to the gene expression data (e.g., TPM) file. A text file with a header line (the first column **gene**: gene name; the subsequent columns: subject IDs).
-   `DNDSCV_RESULT_FILE` (required): Full path to the dNdScv result file, output file for `run_dndscv.R`. 
-   `OUTDIR` (required): Directory of the output files.
-   `P_EARLY1` (optional): Prior probability for a mutation with q_dndscv <= 0.05 being early mutation. Default is 1.
-   `P_EARLY2` (optional): Prior probability for a mutation with q_dndscv > 0.05 and p_dndscv <= 0.05 being early mutation. Default is 0.5.
-   `P_EARLY3` (optional): Prior probability for a mutation with p_dndscv > 0.05 being early mutation. Default is 0.05.
-   `P_DM1` (optional): Prior probability for an early mutation with q_dndscv <= 0.05 being driver mutation. Default is 1.
-   `P_DM2` (optional): Prior probability for an early mutation with q_dndscv > 0.05 and p_dndscv <= 0.05 being driver mutation. Default is 0.5.
-   `P_DM3` (optional): Prior probability for an early mutation with p_dndscv > 0.05 being driver mutation. Default is 0.05.
-   `SIGMA2_DM` (optional): Hyperparameter controlling the driver mutation effect size. Default is 25.
-   `SIGMA2_PM` (optional): Hyperparameter controlling the passenger mutation effect size. Default is 1.
-   `SIGMA2_E` (optional): Variance of non-genetic effect, which is approximately 1 because expression has been normalized. Default is 1.
-   `DIRICHLET_PAR` (optional): Parameters of Dirichlet prior distribution for subject-specific cell-type proportions. Default is 1,1,1.
-   `N_IMPSAMPLING` (optional): Number of random samples in importance sampling when updating subject-specific cell-type proportions. Default is 100.
-   `N_MCMC` (optional): Number of iterations in MCMC sampling. Default is 500.
-   `N_BURNIN` (optional): Number of burnin samples in MCMC sampling. Default is 100.
-   `N_CHAIN` (optional): Number of independent chains in MCMC sampling. Default is 2.

### A concrete example

```         
cd IMED

Rscript run_IMED.R \
--mutations=example/mutations.txt \
--expr=example/expr.txt \
--dndscv_result=example/dndscv_result.txt \
--outdir=example
```

### Output

Output IMED result (`OUTDIR/IMED_result.txt`): A text file with a header line (**chr**: chromosome; **pos**: position of the mutation; **ref**: reference allele; **alt**: alternative allele; **gene**: gene name; **PP_driver**: posterior probability being driver mutation; **PP_early**: posterior probability being early mutation).

# Citation
If you use the software of IMED, please cite: 

The dNdScv-informed prior is adapted from `dNdScv`, see Martincorena I, et al. [Universal Patterns of Selection in Cancer and Somatic Tissues](https://www.cell.com/cell/fulltext/S0092-8674(17)31136-4). Cell (2017).
