suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(gtools)))
suppressWarnings(suppressMessages(library(optparse)))
option_list = list(
  make_option('--mutations', action = 'store', default = NA, type = 'character'),
  make_option('--expr', action = 'store', default = NA, type = 'character'),
  make_option('--dndscv_result', action = 'store', default = NA, type = 'character'),
  make_option('--outdir', action = 'store', default = NA, type = 'character'),
  make_option('--p_early1', action = 'store', default = 1, type = 'numeric'),
  make_option('--p_early2', action = 'store', default = 0.5, type = 'numeric'),
  make_option('--p_early3', action = 'store', default = 0.05, type = 'numeric'),
  make_option('--p_dm1', action = 'store', default = 1, type = 'numeric'),
  make_option('--p_dm2', action = 'store', default = 0.5, type = 'numeric'),
  make_option('--p_dm3', action = 'store', default = 0.05, type = 'numeric'),
  make_option('--sigma2_dm', action = 'store', default = 25, type = 'numeric'),
  make_option('--sigma2_pm', action = 'store', default = 1, type = 'numeric'),
  make_option('--sigma2_e', action = 'store', default = 1, type = 'numeric'),
  make_option('--alpha', action = 'store', default = '1,1,1', type = 'character'),
  make_option('--n_impsampling', action = 'store', default = 100, type = 'integer'),
  make_option('--n_mcmc', action = 'store', default = 500, type = 'integer'),
  make_option('--n_burnin', action = 'store', default = 100, type = 'integer'),
  make_option('--n_chain', action = 'store', default = 2, type = 'integer')
)

### mutations is the full path to the somatic mutations file
### expr is the full path to the gene expression data file
### dndscv_result is the full path to the dNdScv result file
### outdir is the directory of the output files
### p_early1 is prior probability for a mutation with q_dndscv <= 0.05 being early mutation 
### p_early2 is prior probability for a mutation with q_dndscv > 0.05 and p_dndscv <= 0.05 being early mutation 
### p_early3 is prior probability for a mutation with p_dndscv > 0.05 being early mutation
### p_dm1 is prior probability for an early mutation with q_dndscv <= 0.05 being driver mutation 
### p_dm2 is prior probability for an early mutation with q_dndscv > 0.05 and p_dndscv <= 0.05 being driver mutation 
### p_dm3 is prior probability for an early mutation with p_dndscv > 0.05 being driver mutation
### sigma2_dm is the hyperparameter controlling the driver mutation effect size
### sigma2_pm is the hyperparameter controlling the passenger mutation effect size
### sigma2_e is the variance of non-genetic effect, which is approximately 1 because expression has been normalized
### alpha are the parameters of Dirichlet prior distribution for subject-specific cell-type proportions
### n_impsampling is the number of random samples in importance sampling when updating subject-specific cell-type proportions
### n_mcmc is the number of iterations in MCMC sampling
### n_burnin is the number of burnin samples in MCMC sampling
### n_chain is the number of independent chains in MCMC sampling
opt = parse_args(OptionParser(option_list=option_list))
mutations = data.frame(fread(opt$mutations))
expr = data.frame(fread(opt$expr))
dndscv_result = data.frame(fread(opt$dndscv_result))
outdir = opt$outdir
p_early1 = opt$p_early1
p_early2 = opt$p_early2
p_early3 = opt$p_early3
p_dm1 = opt$p_dm1
p_dm2 = opt$p_dm2
p_dm3 = opt$p_dm3
sigma2_dm = opt$sigma2_dm
sigma2_pm = opt$sigma2_pm
sigma2_e = opt$sigma2_e
alpha = as.numeric(strsplit(opt$alpha, ',')[[1]])
n_impsampling = opt$n_impsampling
n_mcmc = opt$n_mcmc
n_burnin = opt$n_burnin
n_chain = opt$n_chain



### preprocessing
gene_info = data.frame(expr$gene)
colnames(gene_info) = 'gene'
expr$gene = NULL
Subject_ID = colnames(expr)
expr = as.matrix(expr)

mutations$variant = paste0(mutations$chr, '_', mutations$pos, '_', mutations$ref, '_', mutations$alt, '_', mutations$gene)
mutations$gene = factor(mutations$gene, levels = gene_info$gene)
mutations = mutations[order(mutations$gene), ]
mutations$subject_id = factor(mutations$subject_id, levels = Subject_ID)
mutations = mutations[order(mutations$subject_id), ]
ind = mutations$t_ref_count == 0
mutations$t_ref_count[ind] = 1
mutations$t_alt_count[ind] = mutations$t_alt_count[ind] - 1

VARIANTS = unique(mutations[, c('chr', 'pos', 'ref', 'alt', 'gene', 'variant')])
gene_info$variant_ind = ''
for(k in 1:nrow(gene_info)){
  variant_ind = which(VARIANTS$gene == gene_info$gene[k])
  gene_info$variant_ind[k] = paste0(variant_ind, collapse = ',')
}
ind = gene_info$variant_ind != ''
gene_info = gene_info[ind, ]
expr = expr[ind, ]

### normalizing gene expression
epsilon = 0.001
for(k in 1:nrow(gene_info)){
  carrier = unique(mutations$subject_id[mutations$gene == gene_info$gene[k]])
  carrier_ind = which(Subject_ID %in% carrier)
  expr[k, ] = (expr[k, ] - mean(expr[k, -carrier_ind]))/(sd(expr[k, -carrier_ind]) + epsilon)
}

dndscv_result$p = dndscv_result$pallsubs_cv
dndscv_result$q = dndscv_result$qallsubs_cv
if('qglobal_cv' %in% names(dndscv_result)){
  dndscv_result$p = dndscv_result$pglobal_cv
  dndscv_result$q = dndscv_result$qglobal_cv
}
gene_info$group = 3
gene_info$p_early = p_early3
gene_info$p_dm = p_dm3
gene_info$group[gene_info$gene %in% dndscv_result$gene_name[dndscv_result$q <= 0.05]] = 1
gene_info$group[gene_info$gene %in% dndscv_result$gene_name[dndscv_result$q > 0.05 & dndscv_result$p <= 0.05]] = 2
gene_info$p_early[gene_info$group == 1] = p_early1
gene_info$p_early[gene_info$group == 2] = p_early2
gene_info$p_dm[gene_info$group == 1] = p_dm1
gene_info$p_dm[gene_info$group == 2] = p_dm2

mutations$prior_dm = mutations$prior_early = 0
mutations$prior_early[mutations$gene %in% gene_info$gene[gene_info$group == 1]] = p_early1
mutations$prior_early[mutations$gene %in% gene_info$gene[gene_info$group == 2]] = p_early2
mutations$prior_early[mutations$gene %in% gene_info$gene[gene_info$group == 3]] = p_early3
mutations$prior_dm[mutations$gene %in% gene_info$gene[gene_info$group == 1]] = p_dm1
mutations$prior_dm[mutations$gene %in% gene_info$gene[gene_info$group == 2]] = p_dm2
mutations$prior_dm[mutations$gene %in% gene_info$gene[gene_info$group == 3]] = p_dm3

mutations$prob_driver = mutations$driver = mutations$prob_early = mutations$early = mutations$Y = 0
mutations_sam = list()
LOGCOMB = rep(0, length(Subject_ID))
for(i in 1:length(Subject_ID)){
  ind = mutations$subject_id == Subject_ID[i]
  maf = mutations[ind, ]
  maf$Y = 0
  for(j in 1:nrow(maf)){
    maf$Y[j] = expr[gene_info$gene == maf$gene[j], i]
    LOGCOMB[i] = LOGCOMB[i] + lchoose(maf$t_depth[j], maf$t_alt_count[j])
  }
  ### initialization
  maf$early = 0
  maf$prob_early = maf$prior_early
  maf$early = rbinom(rep(1, nrow(maf)), size = 1, maf$prob_early)
  maf$driver = 0
  maf$prob_driver = maf$prior_dm * maf$early
  maf$driver = rbinom(rep(1, nrow(maf)), size = 1, maf$prob_driver)
  
  mutations_sam[[i]] = list(maf = maf, ind = ind)
  mutations[ind, ] = maf
}
Lambda = rdirichlet(length(Subject_ID), alpha)



update_early = function(maf, lambda, sigma2_dm, sigma2_pm, sigma2_e){
  sigma2_beta = rep(sigma2_pm, nrow(maf))
  sigma2_beta[maf$driver == 1] = sigma2_dm
  
  for(j in 1:nrow(maf)){
    if(maf$driver[j] == 1){
      maf$prob_early[j] = 1
    }else{
      logratio = log((1 - maf$prior_early[j])/maf$prior_early[j]/(1 - maf$prior_dm[j]))
      a = maf$t_alt_count[j]
      b = maf$t_depth[j]
      logratio = logratio + a*log(lambda[3]/(lambda[2] + lambda[3])) + (b - a)*log((2 - lambda[3])/(2 - lambda[2] - lambda[3]))
      
      sigma2_1 = (lambda[2] + lambda[3])^2 * sigma2_beta[j] + sigma2_e
      sigma2_0 = lambda[3]^2 * sigma2_beta[j] + sigma2_e
      logratio = logratio + log(sigma2_1)/2 - log(sigma2_0)/2 + maf$Y[j]^2/2 * (1/sigma2_1 - 1/sigma2_0)
      
      maf$prob_early[j] = 1/(1 + exp(logratio))
    }
  }
  
  maf$early = rbinom(rep(1, nrow(maf)), size = 1, maf$prob_early)
  return(maf)
}

update_driver = function(maf, lambda, sigma2_dm, sigma2_pm, sigma2_e){
  I_tilde = rep(0, nrow(maf))
  I_tilde[maf$early == 1] = 1
  
  for(j in 1:nrow(maf)){
    if(maf$early[j] == 0){
      maf$prob_driver[j] = 0
    }else{
      logratio = log((1 - maf$prior_dm[j])/maf$prior_dm[j])
      sigma2_1 = (lambda[2]*I_tilde[j] + lambda[3])^2 * sigma2_dm + sigma2_e
      sigma2_0 = (lambda[2]*I_tilde[j] + lambda[3])^2 * sigma2_pm + sigma2_e
      logratio = logratio + log(sigma2_1)/2 - log(sigma2_0)/2 + maf$Y[j]^2/2 * (1/sigma2_1 - 1/sigma2_0)
      
      maf$prob_driver[j] = 1/(1 + exp(logratio))
    }
  }
  maf$driver = rbinom(rep(1, nrow(maf)), size = 1, maf$prob_driver)
  return(maf)
}

update_mixing_parameters = function(maf, lambda, sigma2_dm, sigma2_pm, sigma2_e, alpha, n_impsampling){
  maf$sigma2_beta = sigma2_pm
  maf$sigma2_beta[maf$driver == 1] = sigma2_dm
  maf$sigma2 = 0
  A = maf$t_alt_count
  B = maf$t_depth
  lambda_impsampling = rdirichlet(n_impsampling, alpha)
  logp = rep(0, n_impsampling)
  for(s in 1:n_impsampling){
    lambda = lambda_impsampling[s, ]
    
    p = lambda[3]/2 + lambda[2]/2 * maf$early
    logp1 = LOGCOMB[i] + sum(A*log(p) + (B - A)*log(1 - p))
    
    maf$sigma2 = (lambda[3] + lambda[2] * maf$early)^2 * maf$sigma2_beta + sigma2_e
    logp2 = sum(-log(2*pi*maf$sigma2)/2 - maf$Y^2/(2*maf$sigma2))
    
    logp[s] = logp1 + logp2
  }
  
  logp = logp - max(logp)
  p = exp(logp)
  p = p/sum(p)
  ind = sample(1:n_impsampling, 1, prob = p)
  lambda = lambda_impsampling[ind, ]
  
  return(lambda)
}

run_mcmc = function(mutations, mutations_sam, Lambda, sigma2_dm, sigma2_pm, sigma2_e, alpha, n_impsampling, n_mcmc){
  early_ind_mcmc = prob_early_mcmc = driver_ind_mcmc = prob_driver_mcmc = matrix(0, nrow = nrow(mutations), ncol = n_mcmc)
  Lambda_mcmc = matrix(0, nrow = 3*nrow(Lambda), ncol = n_mcmc)
  
  for(iter in 1:n_mcmc){
    print(paste0('iter = ', iter))
    for(i in 1:nrow(Lambda)){
      mutations_sam[[i]]$maf = update_early(mutations_sam[[i]]$maf, Lambda[i, ], sigma2_dm, sigma2_pm, sigma2_e)
      mutations_sam[[i]]$maf = update_driver(mutations_sam[[i]]$maf, Lambda[i, ], sigma2_dm, sigma2_pm, sigma2_e)
      Lambda[i, ] = update_mixing_parameters(mutations_sam[[i]]$maf, Lambda[i, ], sigma2_dm, sigma2_pm, sigma2_e, alpha, n_impsampling)
      mutations[mutations_sam[[i]]$ind, ] = mutations_sam[[i]]$maf
    }
    early_ind_mcmc[mutations$early == 1, iter] = 1
    prob_early_mcmc[, iter] = mutations$prob_early
    driver_ind_mcmc[mutations$driver == 1, iter] = 1
    prob_driver_mcmc[, iter] = mutations$prob_driver
    Lambda_mcmc[, iter] = c(Lambda)
  }
  
  return(list(mutations = mutations, early_ind_mcmc = early_ind_mcmc, prob_early_mcmc = prob_early_mcmc, driver_ind_mcmc = driver_ind_mcmc, prob_driver_mcmc = prob_driver_mcmc, Lambda_mcmc = Lambda_mcmc))
}

### initialization
prob_early_mean = prob_driver_mean = matrix(0, nrow = nrow(mutations), ncol = n_chain)
Lambda_mean = matrix(0, nrow = length(Subject_ID) * 3, ncol = n_chain)
for(chain in 1:n_chain){
  print(paste0('Running MCMC chain ', chain))
  result = run_mcmc(mutations, mutations_sam, Lambda, sigma2_dm, sigma2_pm, sigma2_e, alpha, n_impsampling, n_mcmc)
  prob_driver_mean[, chain] = apply(result$driver_ind_mcmc[, -c(1:n_burnin)], 1, mean)
  prob_early_mean[, chain] = apply(result$early_ind_mcmc[, -c(1:n_burnin)], 1, mean)
  Lambda_mean[, chain] = apply(result$Lambda_mcmc[, -c(1:n_burnin)], 1, mean)
}
prob_driver_mean = apply(prob_driver_mean, 1, mean)
prob_early_mean = apply(prob_early_mean, 1, mean)
Lambda_mean = apply(Lambda_mean, 1, mean)
Lambda_mean = matrix(Lambda_mean, ncol = 3, byrow = F)


mutations$PP_driver = prob_driver_mean
mutations$PP_early = prob_early_mean

tmp_driver = aggregate(PP_driver ~ variant, mutations, mean)
tmp_driver = tmp_driver[match(VARIANTS$variant, tmp_driver$variant), ]
tmp_early = aggregate(PP_early ~ variant, mutations, mean)
tmp_early = tmp_early[match(VARIANTS$variant, tmp_early$variant), ]
VARIANTS$PP_driver = tmp_driver$PP_driver
VARIANTS$PP_early = tmp_early$PP_early
VARIANTS = VARIANTS[, c('chr', 'pos', 'ref', 'alt', 'gene', 'PP_driver', 'PP_early')]
VARIANTS = VARIANTS[order(VARIANTS$pos), ]
VARIANTS = VARIANTS[order(VARIANTS$chr), ]
VARIANTS = VARIANTS[order(VARIANTS$PP_driver, decreasing = T), ]
write.table(VARIANTS, paste0(outdir, '/IMED_result.txt'), row.names = F, col.names = T, quote = F, sep = '\t')

