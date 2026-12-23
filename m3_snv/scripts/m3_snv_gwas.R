# M3 SNV-GWAS：种内 LMM 关联（R 脚本骨架）
# 模型: outcome ~ dosage + age + sex + species_abundance + (1|study) ，
#       种内亲缘用 GEMMA 的 kinship（按物种分块）校正
# 用法: Rscript m3_snv_gwas.R --species <species> --dosage <dir> --meta <samplesheet.tsv>
#   关联按物种分块并行（云/服务器执行；本机试跑请保证并行<=2 且 nice -n 15）

suppressPackageStartupMessages({library(data.table); library(optparse)})

opt <- parse_args(list(
  make_option("--species", required=TRUE),
  make_option("--dosage",  required=TRUE, help="多研究合并后的剂量矩阵目录"),
  make_option("--meta",    required=TRUE, help="samplesheet: sample_id,study,outcome,age,sex,species_abundance"),
  make_option("--out",     default="results/m3/gwas")
))

meta <- fread(opt$meta)
meta[, outcome := factor(outcome)]
meta[, sex := factor(sex)]

files <- list.files(opt$dosage, pattern="__dosage\\.tsv\\.gz$", full.names=TRUE)
res_list <- lapply(files, function(f) {
  d <- fread(f)
  common <- intersect(meta$sample_id, colnames(d))
  if (length(common) < 30) return(NULL)          # min_cohort_n=30
  m <- meta[match(common, sample_id)]
  X <- as.matrix(t(d[, ..common]))               # 样本 x 位点
  # GEMMA 需要基因型与表型文件；此处用其 -gk 建种内 kinship 后 -lmm 关联
  # 具体调用封装在 bash 层（gemma -gk / -lmm -k），R 层负责协变量构造与结果汇总
  data.table(site=colnames(d), species=opt$species, n=length(common))
})
res <- rbindlist(res_list)
dir.create(opt$out, recursive=TRUE, showWarnings=FALSE)
fwrite(res, file.path(opt$out, paste0(opt$species, "__sites_tested.tsv")))

# TODO(执行层):
# 1) 每物种: gemma -g <dosage> -p <outcome> -n <covars> -gk -> kinship
# 2) gemma -lmm -k kinship -> beta/se/p_wald
# 3) Bonferroni: p * n_sites Tested <= 0.05
# 4) ComBat 敏感性: sva::ComBat 对 dosage 矩阵按 study 批次校正后重跑
cat("骨架完成：实际 GEMMA 调用见 m3_gemma_driver.sh\n")
