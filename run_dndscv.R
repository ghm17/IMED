suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(optparse)))
suppressWarnings(suppressMessages(library(dndscv)))

options(stringsAsFactors = F)
option_list = list(
  make_option('--mutations', action = 'store', default = NA, type = 'character'),
  make_option('--refcds', action = 'store', default = NA, type = 'character'),
  make_option('--outdir', action = 'store', default = NA, type = 'character')
)

### mutations is the full path to the somatic mutations file
### refcds is the full path to the pre-computed RefCDS file by dNdScv
### outdir is the directory of the output files
opt = parse_args(OptionParser(option_list=option_list))
mutations = data.frame(fread(opt$mutations))
refcds_rda = opt$refcds
outdir = opt$outdir


mutations = mutations[, c('subject_id', 'chr', 'pos', 'ref', 'alt', 'gene')]
colnames(mutations) = c('sampleID', 'chr', 'pos', 'ref', 'mut', 'gene')
mutations1 = mutations[, 1:5]
dndsout = dndscv(mutations1, refdb = refcds_rda, cv = 'hg19_hg38_epigenome_pcawg')
result = dndsout$sel_cv
write.table(result, paste0(outdir, '/dndscv_result.txt'), row.names = F, col.names = T, quote = F, sep = '\t')
