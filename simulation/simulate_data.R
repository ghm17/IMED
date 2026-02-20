suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(gtools)))
suppressWarnings(suppressMessages(library(dndscv)))
suppressWarnings(suppressMessages(library(Biostrings)))

options(stringsAsFactors = F)
option_list = list(
  make_option('--geneinfo', action = 'store', default = NA, type = 'character'),
  make_option('--cds', action = 'store', default = NA, type = 'character'),
  make_option('--mut_nonsyn', action = 'store', default = NA, type = 'character'),
  make_option('--refcds', action = 'store', default = NA, type = 'character'),
  make_option('--outdir', action = 'store', default = NA, type = 'character'),
  make_option('--n_sub', action = 'store', default = 100, type = 'integer'),
  make_option('--n_dg', action = 'store', default = 20, type = 'integer'),
  make_option('--lambda', action = 'store', default = 1, type = 'numeric'),
  make_option('--n_mut', action = 'store', default = 20, type = 'integer'),
  make_option('--prop_coding', action = 'store', default = 1, type = 'numeric'),
  make_option('--sigma2_dm', action = 'store', default = 25, type = 'numeric'),
  make_option('--sigma2_pm', action = 'store', default = 1, type = 'numeric'),
  make_option('--p_early', action = 'store', default = 0.1, type = 'numeric'),
  make_option('--alpha', action = 'store', default = '1,1,1', type = 'character'),
  make_option('--t_depth', action = 'store', default = 100, type = 'integer')
)

### geneinfo is the full path to the gene information file
### cds is the full path to the coding sequence intervals file
### mut_nonsyn is the full path to the possible non-synonymous mutations file
### refcds is the full path to the pre-computed RefCDS file by dNdScv
### outdir is the directory of the output files
### n_sub is the number of subjects
### n_dg is the number of driver genes
### lambda is the Poisson distribution rate which characterizes the mean number of driver mutations in each subject
### n_mut is the number of somatic mutations per subject
### prop_coding is the proportion of somatic mutations that are within coding sequences
### sigma2_dm is the variance of driver mutation effect
### sigma2_pm is the variance of passenger mutation effect
### p_early is the proportion of somatic mutations that show up in early cancer cells
### alpha are the parameters of Dirichlet prior distribution for subject-specific cell-type proportions
### t_depth is the sequencing depth for tumor sample
opt = parse_args(OptionParser(option_list=option_list))
info = data.frame(fread(opt$geneinfo))
intervals_cds = data.frame(fread(opt$cds))
dm_background = data.frame(fread(opt$mut_nonsyn))
refcds_rda = opt$refcds
outdir = opt$outdir
n_sub = opt$n_sub
n_dg = opt$n_dg
lambda = opt$lambda
n_mut = opt$n_mut
prop_coding = opt$prop_coding
sigma2_dm = opt$sigma2_dm
sigma2_pm = opt$sigma2_pm
p_early = opt$p_early
alpha = as.numeric(strsplit(opt$alpha, ',')[[1]])
t_depth = opt$t_depth



n_gene = nrow(info)
Lambda = rdirichlet(n_sub, alpha)
ind_dg = sort(sample(1:n_gene, n_dg, replace = F))
DG = info[ind_dg, ]
dm_background = dm_background[dm_background$gene %in% DG$gene, ]

N_DM = rpois(n_sub, lambda)
N_EARLY = rbinom(n_sub, n_mut, p_early)
for(i in 1:n_sub){
  N_EARLY[i] = max(N_EARLY[i], N_DM[i])
}
mutations = data.frame(matrix(0, nrow = n_sub * n_mut, ncol = 8))
colnames(mutations) = c('subject_id', 'gene', 'mut_id', 't_depth', 't_ref_count', 't_alt_count', 'is_dm', 'is_early')
for(i in 1:n_sub){
  lambda1 = Lambda[i, 1]
  lambda2 = Lambda[i, 2]
  lambda3 = Lambda[i, 3]
  ind = ((i - 1)*n_mut + 1):(i*n_mut)
  n_dm = N_DM[i]
  n_early = N_EARLY[i]
  mutations_sub = data.frame(matrix(0, nrow = n_mut, ncol = 8))
  colnames(mutations_sub) = c('subject_id', 'gene', 'mut_id', 't_depth', 't_ref_count', 't_alt_count', 'is_dm', 'is_early')
  mutations_sub$subject_id = i
  gene_dm = sort(sample(ind_dg, size = n_dm, replace = T, prob = info$cds_length[ind_dg]))
  gene_pm = sort(sample(1:n_gene, size = n_mut - n_dm, replace = T, prob = info$cds_length))
  if(n_dm > 0){
    mut_ind_dm = rep(0, n_dm)
    for(j in 1:n_dm){
      mut_ind_dm[j] = paste0('DM_gene', gene_dm[j], '_mut', sample(1:info$cds_length[gene_dm[j]], 1))
    }
  }
  mut_ind_pm = rep(0, n_mut - n_dm)
  for(j in 1:(n_mut - n_dm)){
    mut_ind_pm[j] = paste0('PM_gene', gene_pm[j], '_mut', sample(1:info$cds_length[gene_pm[j]], 1))
  }
  mutations_sub$gene = c(gene_dm, gene_pm)
  mutations_sub$t_depth = t_depth
  if(n_dm > 0){
    mutations_sub$mut_id = c(mut_ind_dm, mut_ind_pm)
    mutations_sub$is_dm[1:n_dm] = 1
    mutations_sub$is_early[1:n_dm] = 1
  }
  if(n_dm == 0){
    mutations_sub$mut_id = mut_ind_pm
  }
  ind_pm_early = sort(sample((n_dm + 1):n_mut, n_early - n_dm, replace = F))
  mutations_sub$is_early[ind_pm_early] = 1
  mutations_sub$t_alt_count[mutations_sub$is_early == 1] = rbinom(n_early, t_depth, (lambda2 + lambda3)/2)
  mutations_sub$t_alt_count[mutations_sub$is_early == 0] = rbinom(n_mut - n_early, t_depth, lambda3/2)
  mutations_sub$t_ref_count = mutations_sub$t_depth - mutations_sub$t_alt_count
  mutations[ind, ] = mutations_sub
}
mutations = mutations[order(mutations$mut_id), ]
mutations = mutations[order(mutations$gene), ]
unique_indices = !duplicated(mutations$mut_id)
mutations$mut_id = cumsum(unique_indices)
mutations$gene = info$gene[mutations$gene]
mutations$alt = mutations$ref = mutations$pos = mutations$chr = 0
ind_dm = mutations$is_dm == 1
ind_pm = mutations$is_dm == 0
mutations_dm = mutations[ind_dm, ]
mutations_pm = mutations[ind_pm, ]
for(k in 1:n_dg){
  dm_background1 = dm_background[dm_background$gene == DG$gene[k], ]
  ind = mutations_dm$gene == DG$gene[k]
  if(sum(ind) > 0){
    mut_id1 = as.integer(factor(mutations_dm$mut_id[ind]))
    ind1 = sample(1:nrow(dm_background1))[mut_id1]
    mutations_dm[ind, c('chr', 'pos', 'ref', 'alt')] = dm_background1[ind1, c('chr', 'pos', 'ref', 'alt')]
  }
}
mutations[ind_dm, ] = mutations_dm

load(refcds_rda)
GENE_name = sapply(RefCDS, function(x){x[[1]]})
for(k in 1:n_gene){
  ind = mutations_pm$gene == info$gene[k]
  if(sum(ind) > 0){
    mut_random = data.frame(matrix(0, nrow = sum(ind), ncol = 4))
    colnames(mut_random) = c('chr', 'pos', 'ref', 'alt')
    intervals_cds1 = intervals_cds[intervals_cds$gene == info$gene[k], ]
    bp = unlist(mapply(`:`, intervals_cds1$minbp, intervals_cds1$maxbp))
    mut_random$chr = info$chrom[k]
    g = which(GENE_name == info$gene[k])
    seq_cds = RefCDS[[g]]$seq_cds
    strand = RefCDS[[g]]$strand
    if(strand == 1){
      seq_cds = as.character(seq_cds)
      seq_cds = strsplit(seq_cds, split = '')[[1]]
    }
    if(strand == -1){
      seq_cds = as.character(complement(seq_cds))
      seq_cds = rev(strsplit(seq_cds, split = '')[[1]])
    }
    mut_id1 = as.integer(factor(mutations_pm$mut_id[ind]))
    ind1 = sample(1:length(bp))[mut_id1]
    mut_random$pos = bp[ind1]
    mut_random$ref = seq_cds[ind1]
    mutations_pm[ind, c('chr', 'pos', 'ref', 'alt')] = mut_random
  }
}
mut = sapply(mutations_pm$ref[!duplicated(mutations_pm$mut_id)], function(b){sample(setdiff(c('A', 'C', 'G', 'T'), b), 1)})
mut_id1 = as.integer(factor(mutations_pm$mut_id))
mutations_pm$alt = mut[mut_id1]
mutations[ind_pm, ] = mutations_pm
mutations$is_coding = 0
N = max(mutations$mut_id)
is_coding = rbinom(N, 1, prop_coding)
mutations$is_coding[mutations$mut_id %in% which(is_coding == 1)] = 1

ind0 = c(which(unique_indices), nrow(mutations) + 1)
snp_gene_pair = unique(mutations[, c('gene', 'mut_id', 'is_dm')])
snp_gene_pair$n_carrier = 0
snp_gene_pair$carrier_ind = ''
for(j in 1:nrow(snp_gene_pair)){
  carrier_id = mutations$subject_id[ind0[j]:(ind0[j + 1] - 1)]
  snp_gene_pair$n_carrier[j] = length(carrier_id)
  snp_gene_pair$carrier_ind[j] = paste0(carrier_id, collapse = ',')
}

RNA = matrix(rnorm(n_sub * n_gene), nrow = n_gene, ncol = n_sub)
Beta = rnorm(nrow(snp_gene_pair), mean = 0, sd = sqrt(sigma2_pm))
Beta[snp_gene_pair$is_dm == 1] = rnorm(sum(snp_gene_pair$is_dm == 1), mean = 0, sd = sqrt(sigma2_dm))
for(k in 1:n_gene){
  mut_id = which(snp_gene_pair$gene == info$gene[k])
  for(j in mut_id){
    carrier_id = mutations$subject_id[ind0[j]:(ind0[j + 1] - 1)]
    is_early = mutations$is_early[ind0[j]:(ind0[j + 1] - 1)]
    RNA[k, carrier_id] = RNA[k, carrier_id] + Beta[j] * (Lambda[carrier_id, 3] + is_early * Lambda[carrier_id, 2])
  }
  RNA[k, ] = (RNA[k, ] - mean(RNA[k, ]))/sd(RNA[k, ])
}



Lambda = data.frame(Lambda)
Lambda = cbind(paste0('SUB_', 1:n_sub), Lambda)
colnames(Lambda) = c('subject_id', 'prop_normal', 'prop_early_cancer', 'prop_late_cancer')
write.table(Lambda, paste0(outdir, '/Lambda.txt'), row.names = F, col.names = T, quote = F, sep = '\t')
write.table(DG$gene, paste0(outdir, '/dg.txt'), row.names = F, col.names = F, quote = F, sep = '\t')
mutations = mutations[, c('subject_id', 'chr', 'pos', 'ref', 'alt', 'gene', 't_depth', 't_ref_count', 't_alt_count')]
mutations = mutations[order(mutations$subject_id), ]
mutations$subject_id = paste0('SUB_', mutations$subject_id)
mutations = mutations[order(mutations$pos), ]
mutations = mutations[order(mutations$chr), ]
mutations = mutations[order(mutations$subject_id), ]
write.table(mutations, paste0(outdir, '/mutations.txt'), row.names = F, col.names = T, quote = F, sep = '\t')
RNA = data.frame(RNA)
RNA = cbind(info$gene, RNA)
colnames(RNA) = c('gene', paste0('SUB_', 1:n_sub))
write.table(RNA, paste0(outdir, '/expr.txt'), row.names = F, col.names = T, quote = F, sep = '\t')


