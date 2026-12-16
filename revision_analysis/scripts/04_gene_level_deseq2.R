# Gene-level test of a sex difference in the response to vaccination (DESeq2, one model per arm).
#
# Tests, for each gene, whether the change from D0 to D1 differs between females and males.
#
# Model, fitted separately in SI and LI on all three vaccinations (user-supplied design matrix):
#   counts ~ participant                 blocking factor: D1 is compared with D0 within each participant
#          + vaccination [T2, T3]        D0 level of the second and third vaccination vs the first
#          + female : vaccination : D1   D1 vs D0 change in females, per vaccination
#          + male   : vaccination : D1   D1 vs D0 change in males, per vaccination
# Sex difference = female change minus male change (log2 fold change), per vaccination, tested
# with a Wald test on the contrast female_Tk - male_Tk. Sex itself is constant within a participant
# and is absorbed by the participant terms.
#
# Genes: at least 10 reads in at least half of the female and half of the male samples of the arm
# (15,507 genes in SI, 15,681 in LI). BH correction over genes within each estimate.
#
# Inputs:  results/prepared/counts_raw_HD.csv.gz, analysis_samples_vaccination.csv
# Outputs: results/gene_level_deseq2/gene_level_results.csv.gz (all genes, all estimates),
#          gene_level_summary.csv (genes at FDR < 0.05), design_and_session.txt
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))
suppressPackageStartupMessages({
  library(DESeq2)
  library(BiocParallel)
  library(data.table)
})
register(MulticoreParam(as.integer(Sys.getenv("THREADS", "16"))))
OD <- res_dir("gene_level_deseq2")

cnt <- fread(file.path(PREP, "counts_raw_HD.csv.gz"), data.table = FALSE)
rownames(cnt) <- cnt$gene; cnt <- as.matrix(cnt[, -1])
meta <- read.csv(file.path(PREP, "analysis_samples_vaccination.csv"), row.names = 1)

design_matrix <- function(m) {
  subj <- model.matrix(~ 0 + factor(Subject), m)
  colnames(subj) <- paste0("participant_", sort(unique(m$Subject)))
  D1 <- as.numeric(m$Day == "D1"); fem <- as.numeric(m$Sex == "Female")
  cols <- list(base_T2 = as.numeric(m$Vaccination == "T2"),
               base_T3 = as.numeric(m$Vaccination == "T3"))
  for (v in c("T1", "T2", "T3")) {
    cols[[paste0("female_", v)]] <- fem * (m$Vaccination == v) * D1
    cols[[paste0("male_", v)]] <- (1 - fem) * (m$Vaccination == v) * D1
  }
  mm <- cbind(subj, do.call(cbind, cols))
  stopifnot(qr(mm)$rank == ncol(mm))
  mm
}

tidy <- function(r, arm, vac, what) {
  d <- as.data.frame(r)
  data.frame(gene = rownames(d), arm = arm, vaccination = vac, estimate = what,
             baseMean = d$baseMean, log2FC = d$log2FoldChange, SE = d$lfcSE,
             CI_low = d$log2FoldChange - 1.96 * d$lfcSE, CI_high = d$log2FoldChange + 1.96 * d$lfcSE,
             pvalue = d$pvalue, padj = d$padj)
}

out <- list(); summ <- list()
for (arm in c("SI", "LI")) {
  m <- meta[meta$Interval == arm, ]
  cm <- cnt[, rownames(m)]
  keep <- Reduce(`&`, lapply(c("Female", "Male"), function(s)
    rowMeans(cm[, m$Sex == s] >= 10) >= 0.5))
  cm <- cm[keep, ]
  message(arm, ": ", nrow(cm), " genes, ", ncol(cm), " samples")
  mm <- design_matrix(m)
  dds <- DESeqDataSetFromMatrix(cm, m, ~ 1)
  dds <- DESeq(dds, full = mm, betaPrior = FALSE, parallel = TRUE, quiet = TRUE)
  rn <- resultsNames(dds)
  for (v in c("T1", "T2", "T3")) {
    fe <- paste0("female_", v); ma <- paste0("male_", v)
    w <- setNames(numeric(length(rn)), rn); w[fe] <- 1; w[ma] <- -1
    res <- rbind(tidy(results(dds, name = fe), arm, v, "female_D1_vs_D0"),
                 tidy(results(dds, name = ma), arm, v, "male_D1_vs_D0"),
                 tidy(results(dds, contrast = w), arm, v, "sex_difference_F_minus_M"))
    out[[paste(arm, v)]] <- res
    for (e in unique(res$estimate)) {
      d <- res[res$estimate == e, ]
      summ[[paste(arm, v, e)]] <- data.frame(
        arm = arm, vaccination = v, estimate = e,
        n_female = length(unique(m$Subject[m$Sex == "Female"])),
        n_male = length(unique(m$Subject[m$Sex == "Male"])), n_genes_tested = nrow(d),
        n_FDR05 = sum(d$padj < 0.05, na.rm = TRUE),
        n_FDR05_up = sum(d$padj < 0.05 & d$log2FC > 0, na.rm = TRUE),
        n_FDR05_down = sum(d$padj < 0.05 & d$log2FC < 0, na.rm = TRUE),
        n_FDR10 = sum(d$padj < 0.10, na.rm = TRUE),
        median_SE = median(d$SE, na.rm = TRUE))
    }
  }
  message("  done")
}
res <- do.call(rbind, out)
write.csv(res, gzfile(file.path(OD, "gene_level_results.csv.gz")), row.names = FALSE)
S <- do.call(rbind, summ); rownames(S) <- NULL
write.csv(S, file.path(OD, "gene_level_summary.csv"), row.names = FALSE)
print(S[S$estimate == "sex_difference_F_minus_M", ])
writeLines(c("Design columns (SI):",
             paste(colnames(design_matrix(meta[meta$Interval == "SI", ])), collapse = ", "),
             "", capture.output(sessionInfo())), file.path(OD, "design_and_session.txt"))
