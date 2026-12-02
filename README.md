# Candida-albicans-GWAS
### **Assessing SNP Data in PLINK v1.9 (https://www.cog-genomics.org/plink/)**

 1. Scan unfiltered PLINK files to assess for MAF, LD, Missing Data, and Violations of Hardy-Weinberg Equilibrium. These distributions help infrom downstream filtering. 
 
          ./plink --bfile PRE_FILTER_557 --hardy --freq --het --missing --out pre_filter_stats
          
          ./plink --bfile PRE_FILTER_557 --r2 --ld-window 1000 --ld-window-kb 500 --ld-window-r2 0.2 --out ld_unfiltered_557

 2. Filter PLINK files for assessing population structure with PCA: Independent positions with high-quality sites

        ./plink --bfile merged --maf 0.05 --hwe 1e-8 --geno 0.1 --mind 0.1 --indep-pairwise 50 5 0.2 --make-bed --out PC_QC1_IN 
        
                #--maf 0.05: Filters out SNPs with a Minor Allele Frequency (MAF) below 0.05, ensuring that only more common variants are included.​
                #--hwe 1e-8: Excludes SNPs that deviate from Hardy-Weinberg Equilibrium (HWE) with a p-value less than 1×10^8​
                #--geno 0.1: Removes SNPs with a missing genotype rate above 10% (i.e., SNPs missing in more than 10% of samples).​
                #--mind 0.1: Excludes samples with more than 10% missing genotypes.​
                #--indep-pairwise 50 5 0.2: Performs linkage disequilibrium (LD) pruning, removing SNPs with a pairwise R² greater than 0.2 within a 
                     window of 50 SNPs, shifting by 5 SNPs each time. This reduces redundancy by removing highly correlated SNPs.​

__________________________________________________________________________

### **Assessing Population Structure in GCTA v. 1.94.1 (https://yanglab.westlake.edu.cn/software/gcta/#Overview)**

1. Create a Genetic Relationship Matrix (GRM) between pairs of individuals from a set of SNPs and save the lower triangle elements of the GRM. This will be a covariate in the MLMA

        ./gcta-1.94.1 --bfile INFILE_QC1 --make-grm --out INFILE1_QC1_GRM
        
2. Extract PCs from GRM - we included two as any more overcorrected from population structure (affected lambda). Would recommend trialing how many to include alongside lambba. These will become covariates to the MLMA. 

       ./gcta-1.94.1 --grm INFILE1_QC1_GRM --pca 2 --out 2_PCS
        
__________________________________________________________________________
### **Mixed linear model based association analysis (MLMA) in GCTA v. 1.94.1**

1. Create a filtered SNP set for GWAS (allow for more SNPs than in PCA)

        ./plink --bfile PRE_FILTER_557 --maf 0.05 --hwe 1e-6 --geno 0.1 --indep-pairwise 50 5 0.2 --make-bed --out GWAS_QC_IN
        
2.  Run LOCO-MLMA for each phenotype (stored as a txt file), only Tolerance is shown here.

    `./gcta-1.94.1 --mlma-loco --bfile GWAS_QC_IN --pheno PHENOTYPE_TOLERANCE.txt --qcovar 2_PCS.eigenvec --grm INFILE1_QC1_GRM --out LOCO_MLMA_TOL --thread-num 10`

5. Calculating lambda - in R (make sure you headers include P for p-value)

`gwas <- gwas_summary stats`
  
Convert p-values to chi-square statistics (1 df)
`chisq <- qchisq(1 - gwas$P, df = 1)`

Median of observed chi-square
`median_obs <- median(chisq, na.rm = TRUE)`

Expected median of chi-square with 1 df
`median_exp <- qchisq(0.5, df = 1)`

Dispaly Lambda (genomic inflation factor)
```
lambda <- median_obs / median_exp
lambda
```

6. Calculating alpha - null simulations to set p-value threshold

prepare null simulation phenotypes for tolerance in R (was having trouble with awk x1000)

```
phenotype <- read.table("PHENOTYPE_HETERO.txt", header=FALSE)

for (i in 1:1000) {
  permuted <- phenotype
  permuted$V3 <- sample(phenotype$V3)
  write.table(permuted, paste0("permuted_phenotype_", i, ".txt"), row.names=FALSE, col.names=FALSE, quote=FALSE, sep="\t")
}
```

Run GWAS 1000 times in GCTA using these data to create a null distribution, this will take time if run locally

```
for i in {1..1000}; do
echo "Running GWAS for permutation $i"
if [ -f permuted_phenotype_$i.txt ]; then
./gcta-1.94.1 --mlma-loco --bfile GWAS_IN_TEST --pheno permuted_phenotype_$i.txt --qcovar 2_PCS.eigenvec --grm GRM --out het_perm_$i --thread-num 10
else
  echo "File permuted_phenotype_$i.txt not found, skipping."
fi
done
```

extract lowest p-value for each simulation

```
for i in {1..1000}; do
awk 'NR > 1 {print $9}' het_perm_$i.loco.mlma | sort -g | head -n 1 >> min_pvalues_het.txt
done
```

Calculate the 5th Percentile (aka your alpha threshold)
`sort -g min_pvalues_het.txt | awk 'NR==int(0.05*1000)`

________________________________________________________________

### **Estimating heritability and pair-wise genetic correlation between phenotypes**

1. Univariate GREML analysis

`./gcta-1.94.1  --reml --grm GRM  --pheno PHENOTYPE_RESISTANCE.txt --qcovar 2_pcs.eigenvec --out RMEL_RES`
`./gcta-1.94.1  --reml --grm GRM  --pheno PHENOTYPE_HETERO.txt --qcovar 2_pcs.eigenvec --out RMEL_HET`
`./gcta-1.94.1  --reml --grm GRM  --pheno PHENOTYPE_TOLERANCE.txt --qcovar 2_pcs.eigenvec --out RMEL_TOL`


2. Bivariate GREML analysis

`./gcta-1.94.1  --reml-bivar --grm GRM  --pheno PHENO_RES_TOL.txt --qcovar 2_pcs.eigenvec --out BIGRMEL_RES_TOL`
`./gcta-1.94.1  --reml-bivar --grm GRM  --pheno PHENO_RES_HET.txt --qcovar 2_pcs.eigenvec --out BIGRMEL_RES_HET`
`./gcta-1.94.1  --reml-bivar --grm GRM  --pheno PHENO_TOL_HET.txt --qcovar 2_pcs.eigenvec --out BIGRMEL_HET_TOL`

________________________________________________________________

### **Corrected Phylogenetic Generalized Least Square (PGLS) Regression in R (using Caper Package)**

`run_pair <- function(y, x, dat, tree, id = "Isolate", transform = c("scale", "rank")) {
  transform <- match.arg(transform)
  f_tr <- if (transform == "rank") function(v) as.numeric(scale(rank(v))) else function(v) as.numeric(scale(v))
  d <- dat[complete.cases(dat[, c(y, x)]), ]
  d[[y]] <- f_tr(d[[y]]); d[[x]] <- f_tr(d[[x]])
  tr <- keep.tip(tree, d[[id]])
  assign("d_tmp", d, envir = .GlobalEnv)
  assign("tr_tmp", tr, envir = .GlobalEnv)
  cd <- comparative.data(tr_tmp, d_tmp, names.col = "Isolate", vcv = TRUE)
  assign("cd_tmp", cd, envir = .GlobalEnv)
  f <- as.formula(paste(y, "~", x))
  m <- pgls(f, data = cd_tmp, lambda = "ML")
  s <- summary(m)
  data.frame(Response = y, Predictor = x, n = nrow(d),
             Slope = coef(s)[2,1], SE = coef(s)[2,2], P = coef(s)[2,4],
             Lambda = m$param["lambda"],
             r_OLS = cor(d[[y]], d[[x]]),
             P_OLS = coef(summary(lm(f, data = d)))[2,4])
}`

