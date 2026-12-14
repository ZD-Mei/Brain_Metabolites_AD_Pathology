# =============================================================================
# run_demo.R
#
# Runs the core analyses of the study on the SIMULATED demo data produced by
# demo/simulate_demo_data.R. Each section uses the same models, covariates and
# functions as the corresponding script in the repository:
#
#   Section 1  Association/brain_mets_AD.R            (linear regression + BH-FDR)
#   Section 2  MR/mr_ad2mets_1sample.R                (one-sample MR, AD -> metabolite)
#   Section 3  MR/mr_mets2ad_1sample.R                (one-sample MR, metabolite -> AD)
#   Section 4  Mediation/mediation_framework_sample_code.R  (CMAverse)
#   Section 5  coloc/coloc_sample_code.R              (mQTL-eQTL colocalisation)
#
# Usage (from the repository root):
#   Rscript demo/simulate_demo_data.R
#   Rscript demo/run_demo.R
# Results are written to demo/results/ and can be compared with
# demo/expected_outpout/.
# =============================================================================

t0 <- Sys.time()
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(data.table)
  library(AER)
  library(CMAverse)
  library(coloc)
})
select <- dplyr::select

demo_dir <- "demo"
out_dir  <- file.path(demo_dir, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(demo_dir, "data", "dat_combine_all.RData"))
mets_list <- readLines(file.path(demo_dir, "lists", "ad_path_mets_list.txt"))

# -----------------------------------------------------------------------------
# 1. Brain metabolites and AD pathology / cognitive decline
# -----------------------------------------------------------------------------
cat("\n[1/5] Association analysis ...\n")
outcome_con <- c("amylsqrt", "tangsqrt", "cogng_demog_slope")
adj_vars    <- c("cogng_demog_slope")

re_brain_con <- expand_grid(com_id = brain_targeted_list,
                            outcome = outcome_con) %>%
  pmap_dfr(function(com_id, outcome) {
    covs <- if (com_id %in% adj_vars) "+age_death+pmi" else
      "+age_death+msex+educ+pmi"
    fit <- lm(as.formula(paste0(outcome, "~", com_id, covs)), data = dat_all)
    cf  <- coef(summary(fit))[2, c(1, 2, 4)]
    tibble(com_id, outcome, Beta = cf[1], SE = cf[2], P = cf[3])
  }) %>%
  inner_join(brain_targeted_info, by = "com_id") %>%
  group_by(outcome) %>%
  mutate(fdr = p.adjust(P, method = "BH")) %>%
  ungroup()

fwrite(re_brain_con, file.path(out_dir, "1_association_brain_mets_outcome.csv"))
print(table(outcome = re_brain_con$outcome, FDR_lt_0.05 = re_brain_con$fdr < 0.05))

# -----------------------------------------------------------------------------
# Shared data for the one-sample MR analyses
# -----------------------------------------------------------------------------
dat_pc <- fread(file.path(demo_dir, "gwas", "pc_meta_data.txt"),
                colClasses = c(FID = "character", IID = "character")) %>%
  mutate(FID = 0, IID = paste0(IID, "_", IID),
         BU = as.integer(rawdata_source == "BU"),
         Broad = as.integer(rawdata_source == "BROAD")) %>%
  select(FID, IID, PC1:PC4, BU, Broad)

dat_pheno <- dat_brain %>%
  mutate(FID = 0, IID = paste0(projid, "_", projid)) %>%
  select(FID, IID, age_death, msex, pmi, amylsqrt, tangsqrt,
         cogng_demog_slope, brain1_com1:brain1_com177)

covs <- "age_death + msex + pmi + PC1 + PC2 + PC3 + PC4 + BU + Broad"

run_ivreg <- function(y, x, ivs, data) {
  f   <- as.formula(paste0(y, " ~ ", x, " + ", covs, " | ",
                           paste(ivs, collapse = " + "), " + ", covs))
  fit <- ivreg(f, data = data)
  s   <- summary(fit, diagnostics = TRUE)
  weak <- grep("Weak", rownames(s$diagnostics))
  tibble(Beta = coef(s)[2, 1], SE = coef(s)[2, 2], P_val = coef(s)[2, 4],
         F_statistic = s$diagnostics[weak, "statistic"],
         F_statistic_pval = s$diagnostics[weak, "p-value"])
}

# -----------------------------------------------------------------------------
# 2. One-sample MR: AD pathology -> metabolites
# -----------------------------------------------------------------------------
cat("\n[2/5] One-sample MR, AD pathology -> metabolites ...\n")
dat_iv_ad <- fread(file.path(demo_dir, "gwas", "ad_sig_snps.raw")) %>%
  select(IID, `17:8833591_C`, `19:45411941_T`)
colnames(dat_iv_ad) <- gsub(":", "_", colnames(dat_iv_ad))
colnames(dat_iv_ad)[2:3] <- paste0("SNP.", colnames(dat_iv_ad)[2:3])

dat_com_ad <- dat_pc %>%
  left_join(dat_iv_ad, by = "IID") %>%
  inner_join(dat_pheno, by = c("FID", "IID"))

re_ad2mets <- bind_rows(
  map_dfr(mets_list, ~ run_ivreg(.x, "tangsqrt",
                                 c("SNP.19_45411941_T", "SNP.17_8833591_C"),
                                 dat_com_ad) %>%
            mutate(com_id = .x, exposure = "tangles", .before = 1)),
  map_dfr(mets_list, ~ run_ivreg(.x, "amylsqrt", "SNP.19_45411941_T",
                                 dat_com_ad) %>%
            mutate(com_id = .x, exposure = "amyloid", .before = 1))
) %>%
  left_join(brain_targeted_info, by = "com_id") %>%
  arrange(exposure, P_val)

fwrite(re_ad2mets, file.path(out_dir, "2_mr_ad_to_mets_1sample.csv"))
print(head(as.data.frame(re_ad2mets[, 1:6]), 6), digits = 3)

# -----------------------------------------------------------------------------
# 3. One-sample MR: metabolites -> AD pathology / cognitive decline
# -----------------------------------------------------------------------------
cat("\n[3/5] One-sample MR, metabolites -> AD outcomes ...\n")
dat_iv_met <- fread(file.path(demo_dir, "gwas", "mets_sig_snps.raw")) %>%
  select(-c(FID, PAT, MAT, SEX, PHENOTYPE))
colnames(dat_iv_met) <- gsub(":", "_", colnames(dat_iv_met))
colnames(dat_iv_met)[-1] <- paste0("SNP.", colnames(dat_iv_met)[-1])
colnames(dat_iv_met) <- gsub("_[^_]+$", "", colnames(dat_iv_met))

dat_com_met <- dat_pc %>%
  left_join(dat_iv_met, by = "IID") %>%
  inner_join(dat_pheno, by = c("FID", "IID"))

clump <- fread(file.path(demo_dir, "gwas", "mets_clumped_instruments.csv"))

re_mets2ad <- map_dfr(unique(clump$com_id), function(met) {
  cl   <- clump[com_id == met]
  snps <- paste0("SNP.", cl$chr.exposure, "_", cl$pos.exposure)
  map_dfr(c(amyloid = "amylsqrt", tangles = "tangsqrt",
            cognitive = "cogng_demog_slope"),
          ~ run_ivreg(.x, met, snps, dat_com_met), .id = "outcome") %>%
    mutate(com_id = met, nsnps = length(snps),
           snpIDs = paste(cl$SNP, collapse = ";"), .before = 1)
})

fwrite(re_mets2ad, file.path(out_dir, "3_mr_mets_to_ad_1sample.csv"))
print(as.data.frame(re_mets2ad[, c("com_id", "outcome", "Beta", "SE",
                                   "P_val", "F_statistic")]), digits = 3)

# -----------------------------------------------------------------------------
# 4. Mediation (CMAverse, regression-based approach)
# -----------------------------------------------------------------------------
cat("\n[4/5] Mediation analysis (CMAverse) ...\n")
dat_brain_med <- dat_all %>% filter(!is.na(brain1_com1))

run_cmest_analysis <- function(exposure, mediator, outcome, yreg = "linear") {
  covs_med <- c("age_death", "msex", "educ", "pmi")
  d <- dat_brain_med %>%
    select(all_of(c(exposure, mediator, outcome, covs_med))) %>%
    drop_na()
  a0 <- mean(d[[exposure]]); a1 <- a0 + sd(d[[exposure]])
  set.seed(123)
  est <- cmest(data = d, model = "rb",
               exposure = exposure, mediator = mediator, outcome = outcome,
               basec = covs_med, EMint = FALSE,
               mreg = list("linear"), yreg = yreg,
               multimp = FALSE, astar = a0, a = a1,
               mval = list(mean(d[[mediator]])),
               estimation = "paramfunc", inference = "delta")
  tibble(exposure, mediator, outcome, n = nrow(d),
         effect = names(est$effect.pe), Estimate = est$effect.pe,
         SE = est$effect.se, CI.low = est$effect.ci.low,
         CI.high = est$effect.ci.high, P.val = est$effect.pval)
}

com_id <- "brain1_com2"
analysis_configs <- tibble(
  exposure = c(com_id, com_id, com_id, "amylsqrt", "amylsqrt", "tangsqrt"),
  mediator = c("amylsqrt", "amylsqrt", "tangsqrt", com_id, com_id, com_id),
  outcome  = c("tangsqrt", "cogng_demog_slope", "cogng_demog_slope",
               "tangsqrt", "cogng_demog_slope", "cogng_demog_slope")
)
re_med <- pmap_dfr(analysis_configs, run_cmest_analysis)
fwrite(re_med, file.path(out_dir, paste0("4_mediation_", com_id, ".csv")))
print(as.data.frame(re_med %>% filter(effect %in% c("tnie", "pnde", "pm")) %>%
                      select(exposure, mediator, outcome, effect, Estimate, P.val)),
      digits = 3)

# -----------------------------------------------------------------------------
# 5. mQTL-eQTL colocalisation
# -----------------------------------------------------------------------------
cat("\n[5/5] Colocalisation (coloc.abf) ...\n")
re_mqtl <- fread(file.path(demo_dir, "for_coloc", "chr11_brain1_com6.csv"))
load(file.path(demo_dir, "for_coloc", "demo_eqtl.RData"))

re_coloc <- map_dfr(unique(re_eqtl_filtered$celltype_gene), function(cell_gene) {
  merged <- re_mqtl %>%
    inner_join(re_eqtl_filtered %>% filter(celltype_gene == cell_gene),
               by = c("SNP" = "snps", "ID", "A1.ref", "A2.ref", "CHR", "BP")) %>%
    mutate(beta = ifelse(ALLELE1 != ALT, -beta, beta))   # harmonise alleles
  d1 <- list(snp = merged$SNP, position = merged$GENPOS, beta = merged$BETA,
             varbeta = merged$SE^2, type = "quant", sdY = 1)
  d2 <- list(snp = merged$SNP, position = merged$BP, beta = merged$beta,
             varbeta = merged$se^2, type = "quant", sdY = 1)
  # coloc.abf prints posterior summaries and warns when a dataset has no
  # signal (expected for Neuron_GENEC); both are silenced to keep output tidy
  invisible(capture.output(res <- suppressWarnings(suppressMessages(
    coloc.abf(dataset1 = d1, dataset2 = d2)))))
  top <- res$results[which.max(res$results$SNP.PP.H4), ]
  as_tibble(as.list(res$summary)) %>%
    mutate(met_snp = "chr11_brain1_com6", celltype_gene = cell_gene,
           snp_max_pp = top$snp, max_pp_val = top$SNP.PP.H4, .before = 1)
})
fwrite(re_coloc, file.path(out_dir, "5_coloc_mqtl_eqtl.csv"))
print(as.data.frame(re_coloc %>% select(celltype_gene, nsnps, PP.H3.abf,
                                        PP.H4.abf, snp_max_pp)), digits = 3)

cat("\nDemo finished in", round(as.numeric(difftime(Sys.time(), t0,
                                                     units = "secs")), 1),
    "seconds. Results written to", out_dir, "\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

