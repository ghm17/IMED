# Simulate data

``` 
Rscript simulate_data.R \
--geneinfo=GENEINFO_FILE \
--cds=CDS_FILE \
--mut_nonsyn=MUT_NONSYN_FILE \
--refcds=REFCDS_FILE \
--outdir=OUTDIR \
--n_sub=N_SUB \
--n_dg=N_DG \
--lambda=LAMBDA \
--n_mut=N_MUT \
--prop_coding=PROP_CODING \
--sigma2_dm=SIGMA2_DM \
--sigma2_pm=SIGMA2_PM \
--p_early=P_EARLY \
--alpha=ALPHA \
--t_depth=T_DEPTH
```

where the inputs are

-   `GENEINFO_FILE` (required): Full path to the gene information file. A text file with a header line (**gene**: gene name; **chrom**: chromosome; **cds_length**: length of coding sequence). Sample file `simulation/geneinfo_chr1.txt` for human GRCh38 genome assembly is provided.
-   `CDS_FILE` (required): Full path to the coding sequence intervals file. A text file with a header line (**gene**: gene name; **chrom**: chromosome; **minbp**: start position of the exon; **maxbp**: end position of the exon). Sample file `simulation/cds_chr1.txt` for human GRCh38 genome assembly is provided.
-   `MUT_NONSYN_FILE` (required): Full path to the possible non-synonymous mutations file. A text file with a header line (**chr**: chromosome; **pos**: position of the mutation; **ref**: reference allele; **alt**: alternative allele; **gene**: gene name; **impact**: impact of the mutation). Sample file `simulation/mut_nonsyn_chr1.txt` for human GRCh38 genome assembly is provided.
-   `REFCDS_FILE` (required): Full path to the pre-computed RefCDS file by dNdScv. Sample file `simulation/RefCDS_human_GRCh38_GencodeV18_recommended.rda` for human GRCh38 genome assembly is provided, which can be downloaded from [here](https://github.com/im3sanger/dndscv_data/tree/master/data).
-   `OUTDIR` (required): Directory of the output files.
-   `N_SUB` (optional): Number of subjects. Default is 100.
-   `N_DG` (optional): Number of driver genes. Default is 20.
-   `LAMBDA` (optional): Poisson distribution rate which characterizes the mean number of driver mutations in each subject. Default is 1.
-   `N_MUT` (optional): Number of somatic mutations per subject. Default is 20.
-   `PROP_CODING` (optional): Proportion of somatic mutations that are within coding sequences. Default is 1.
-   `SIGMA2_DM` (optional): Variance of driver mutation effect. Default is 25.
-   `SIGMA2_PM` (optional): Variance of passenger mutation effect. Default is 1.
-   `P_EARLY` (optional): Proportion of somatic mutations that show up in early cancer cells. Default is 0.1.
-   `ALPHA` (optional): Parameters of Dirichlet prior distribution for subject-specific cell-type proportions. Default is 1,1,1.
-   `T_DEPTH` (optional): Sequencing depth for tumor sample. Default is 100.

### A concrete example

```         
cd IMED/simulation

Rscript simulate_data.R \
--geneinfo=geneinfo_chr1.txt \
--cds=cds_chr1.txt \
--mut_nonsyn=mut_nonsyn_chr1.txt \
--refcds=RefCDS_human_GRCh38_GencodeV18_recommended.rda \
--outdir=./
```

### Output
Somatic mutations file: `OUTDIR/mutations.txt`. 
Gene expression data file: `OUTDIR/expr.txt`. 
Subject-specific cell-type proportions file: `OUTDIR/Lambda.txt`. 
Driver genes file: `OUTDIR/dg.txt`. 
