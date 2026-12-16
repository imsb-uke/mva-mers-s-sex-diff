# WGCNA: multiple-testing correction of the module-trait correlations and robustness of the
# networks to individual participants.
#
# Input: WGCNA input and module assignments of the networks of original_analysis/
# (original_analysis/results/wgcna). SI has modules M1 to M20 and LI M1 to M24, from
# 10 participants x 8 visits per arm (unsigned network, minimum module size 30, merge height
# 0.25). Module codes M1 to Mk number the module colours in alphabetical order.
#
#  1. Recompute the eigengenes and module-trait correlations and compare them with the saved ones.
#  2. BH-FDR over the module x trait matrix of Figure 7A (12 traits: T1 to T3 x D0/D1 x
#     female/male, without the placebo visit), per arm.
#  3. Leave one participant out: the network is rebuilt without each participant (same parameters
#     and soft-threshold power). Each module is matched to the module of the rebuilt network with
#     the highest Jaccard index.
#
# Outputs: results/wgcna_robustness/ (module_trait_with_FDR.csv, loso_jaccard_per_subject_<ARM>.csv,
#          loso_module_reconstruction_jaccard.csv, check_recomputed_vs_saved.csv)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))
suppressPackageStartupMessages({
  library(WGCNA)
  library(parallel)
})
set.seed(42)
cor <- WGCNA::cor
allowWGCNAThreads(4)
od <- res_dir("wgcna_robustness")
WD <- WGCNA_ORIG

PUB_TRAITS <- list(  # 12 trait columns of Figure 7A -> sample time point
  SI = c(V1D0 = "V1D0", V1D1 = "V1D1", V2D0 = "V2D0", V2D1 = "V2D1", V3D0 = "V4D0", V3D1 = "V4D1"),
  LI = c(V1D0 = "V1D0", V1D1 = "V1D1", V2D0 = "V3D0", V2D1 = "V3D1", V3D0 = "V4D0", V3D1 = "V4D1"))

net_params <- function(datExpr, power) blockwiseModules(
  datExpr, power = power, TOMType = "unsigned", minModuleSize = 30, reassignThreshold = 0,
  mergeCutHeight = 0.25, numericLabels = TRUE, pamRespectsDendro = FALSE, verbose = 0)

jaccard_match <- function(orig, new) {
  # orig, new: named vectors gene -> module. Returns the highest Jaccard index of each module of orig.
  mods <- setdiff(unique(orig), "grey")
  sapply(mods, function(m) {
    g <- names(orig)[orig == m]
    best <- 0
    for (n in setdiff(unique(new), c("grey", 0))) {
      h <- names(new)[new == n]
      best <- max(best, length(intersect(g, h)) / length(union(g, h)))
    }
    best
  })
}

all_fdr <- list(); all_loso_mod <- list(); checks <- list()

for (arm in c("SI", "LI")) {
  # read.csv with check.names = TRUE, as in the network construction
  datExpr <- read.csv(file.path(WD, sprintf("counts_%s.csv", arm)), row.names = 1)
  md <- read.csv(file.path(WD, sprintf("metadata_%s.csv", arm)), row.names = 1)
  datExpr <- datExpr[rownames(md), ]
  ma <- read.csv(file.path(WD, sprintf("wgcna_results_%s/%s_module_assignments.csv", arm, arm)),
                 row.names = 1)
  colors <- setNames(ma$module, ma$gene)
  stopifnot(identical(names(colors), colnames(datExpr)))
  cmap <- setNames(paste0("M", seq_along(sort(unique(colors)))), sort(unique(colors)))

  # 1. eigengenes and module-trait correlations
  MEs <- moduleEigengenes(datExpr, colors)$eigengenes
  colnames(MEs) <- cmap[sub("^ME", "", colnames(MEs))]
  tp <- md$Timepoint                                     # e.g. "V1D0_Female"
  traits <- model.matrix(~ tp - 1); colnames(traits) <- sub("^tp", "", colnames(traits))
  mtc <- cor(MEs, traits, use = "p")
  saved <- read.csv(file.path(WD, sprintf("wgcna_results_%s/%s_moduleTraitCor.csv", arm, arm)),
                    row.names = 1)
  rownames(saved) <- cmap[sub("^ME", "", rownames(saved))]
  colnames(saved) <- sub("^timepoint", "", colnames(saved))
  checks[[arm]] <- data.frame(arm = arm, max_abs_diff_cor_vs_saved =
                                max(abs(mtc[rownames(saved), colnames(saved)] - as.matrix(saved))))

  # 2. BH-FDR over the module-trait matrix of Figure 7A (grey = unassigned genes, excluded)
  pub_cols <- unlist(lapply(names(PUB_TRAITS[[arm]]), function(k)
    paste0(PUB_TRAITS[[arm]][[k]], c("_Female", "_Male"))))
  pub_lab <- unlist(lapply(names(PUB_TRAITS[[arm]]), function(k) paste0(k, c("_Female", "_Male"))))
  mods <- setdiff(colnames(MEs), cmap[["grey"]])
  r <- mtc[mods, pub_cols]; p <- corPvalueStudent(r, nrow(datExpr))
  fdr <- matrix(p.adjust(p, "BH"), nrow(p), dimnames = dimnames(p))
  long <- data.frame(arm = arm, module = rep(mods, times = length(pub_cols)),
                     trait = rep(pub_lab, each = length(mods)),
                     original_trait = rep(pub_cols, each = length(mods)),
                     r = as.vector(r), p = as.vector(p), p_BH_matrix = as.vector(fdr))
  all_fdr[[arm]] <- long

  # 3. network rebuilt without each participant
  subjects <- unique(md$Subject)
  sft <- read.csv(file.path(WD, sprintf("wgcna_results_%s/%s_soft_threshold_analysis.csv", arm, arm)))
  power <- sft$Power[which(sft$SFT.R.sq >= 0.85)[1]]
  if (is.na(power)) power <- 6
  full <- net_params(as.matrix(datExpr), power)
  full_col <- setNames(labels2colors(full$colors), colnames(datExpr))
  full_j <- jaccard_match(colors, full_col)
  cache <- file.path(od, sprintf("cache_loso_networks_%s.rds", arm))
  if (file.exists(cache)) {
    lm <- readRDS(cache)
  } else {
    lm <- mclapply(subjects, function(s) {
      k <- md$Subject != s
      n <- net_params(as.matrix(datExpr[k, ]), power)
      jaccard_match(colors, setNames(labels2colors(n$colors), colnames(datExpr)))
    }, mc.cores = as.integer(Sys.getenv("THREADS", "10")))
    saveRDS(lm, cache)
  }
  jm <- do.call(cbind, lm); colnames(jm) <- paste0("LOSO_", subjects)
  write.csv(data.frame(module = cmap[rownames(jm)], jm, check.names = FALSE),
            file.path(od, sprintf("loso_jaccard_per_subject_%s.csv", arm)), row.names = FALSE)
  mod_df <- data.frame(arm = arm, module = cmap[rownames(jm)], colour = rownames(jm),
                       n_genes = as.integer(table(colors)[rownames(jm)]),
                       power = power, jaccard_full_rerun = full_j[rownames(jm)],
                       jaccard_LOSO_median = apply(jm, 1, median),
                       jaccard_LOSO_min = apply(jm, 1, min),
                       n_LOSO_jaccard_ge_0.5 = rowSums(jm >= 0.5), n_LOSO = ncol(jm))
  all_loso_mod[[arm]] <- mod_df
  message(arm, " done")
}

fdr <- do.call(rbind, all_fdr)
write.csv(fdr, file.path(od, "module_trait_with_FDR.csv"), row.names = FALSE)
mod <- do.call(rbind, all_loso_mod)
write.csv(mod, file.path(od, "loso_module_reconstruction_jaccard.csv"), row.names = FALSE)
write.csv(do.call(rbind, checks), file.path(od, "check_recomputed_vs_saved.csv"), row.names = FALSE)

cat("\nchecks\n"); print(do.call(rbind, checks))
cat("\nnominal p<0.05 cells:", sum(fdr$p < 0.05), " BH<0.05:", sum(fdr$p_BH_matrix < 0.05), "\n")
print(table(fdr$arm, fdr$p_BH_matrix < 0.05))
print(mod)
