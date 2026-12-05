# =============================================================================
# 00_common.R -- settings and helpers shared by scripts 02-04.
# =============================================================================

suppressPackageStartupMessages({
  library(mia)
  library(TreeSummarizedExperiment)
  library(vegan)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

NPERM    <- 9999    # permutations for db-RDA, PERMANOVA, PERMDISP, envfit
PREV_DAA <- 0.25    # prevalence filter, per-taxon testing only
Q_THRESH <- 0.10    # FDR threshold for calling a taxon a hit
COVARS   <- "age"   # adjustment set

FIG <- "outputs/figures"
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

TSE_PATH <- "data/derived/tse_tp1.rds"

FS_BASE <- 14; FS_ANNOT <- 4.2; FS_TAXON <- 11; FS_ARROW <- 3.8; FS_TAG <- 18

theme_pub <- theme_classic(base_size = FS_BASE) +
  theme(panel.grid.major = element_line(colour = "grey93"),
        panel.grid.minor = element_blank())

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

UNKNOWN <- function(x) is.na(x) | x == "" | x == "Unclassified"

taxon_labels <- function(x, rank, unique = TRUE) {
  rd    <- as.data.frame(rowData(x))
  chain <- c("Species", "Genus", "Family", "Order", "Class", "Phylum", "Domain")
  chain <- intersect(chain[which(chain == rank):length(chain)], colnames(rd))
  lab   <- as.character(rd[[rank]])
  for (i in which(UNKNOWN(lab))) {
    lab[i] <- rownames(x)[i]
    for (r in chain[-1]) {
      v <- as.character(rd[[r]][i])
      if (!UNKNOWN(v)) {
        lab[i] <- sprintf("%s (unclassified %s)", v, tolower(rank)); break
      }
    }
  }
  if (unique) make.unique(lab) else lab
}

agglomerate_merged <- function(x, rank) {
  a <- agglomerateByRank(x, rank = rank, update.tree = FALSE)
  m <- rowsum(as.matrix(assay(a, "counts")),
              group = taxon_labels(a, rank, unique = FALSE), reorder = FALSE)
  if (nrow(m) < nrow(a))
    warning(sprintf("%s: %d row(s) merged -- taxonomy is not internally consistent",
                    rank, nrow(a) - nrow(m)))
  TreeSummarizedExperiment(assays = list(counts = m), colData = colData(a))
}

run_maaslin <- function(tse, rank, exposure, meta, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)   # maaslin3's own
  tx <- subsetByPrevalent(agglomerate_merged(tse, rank), prevalence = PREV_DAA,
                          detection = 0, assay.type = "counts")
  ids  <- sprintf("F%04d", seq_len(nrow(tx)))
  lab  <- setNames(rownames(tx), ids)
  feat <- t(as.matrix(assay(tx, "counts")))
  colnames(feat) <- ids
  stopifnot(identical(rownames(feat), rownames(meta)))

  fit <- maaslin3::maaslin3(
    input_data = feat, input_metadata = meta, output = outdir,
    formula = paste("~", exposure, "+", paste(COVARS, collapse = " + ")),
    normalization = "TSS", transform = "LOG",
    median_comparison_abundance  = FALSE,   # test against 0, not the median coef
    median_comparison_prevalence = FALSE,
    augment = TRUE, standardize = TRUE, cores = 1,
    plot_summary_plot = FALSE, plot_associations = FALSE, verbosity = "WARN")

  fit$fit_data_abundance$results %>%
    filter(metadata == exposure, is.na(error) | error == "") %>%
    mutate(taxon = unname(lab[feature])) %>%
    filter(!is.na(taxon), is.finite(coef), !is.na(pval_individual)) %>%
    mutate(qval   = p.adjust(pval_individual, "fdr"),
           ci_lwr = coef - qt(0.975, N) * stderr,
           ci_upr = coef + qt(0.975, N) * stderr) %>%
    arrange(pval_individual) %>%
    transmute(taxon, coef, ci_lwr, ci_upr, qval)
}

SIG_LV  <- c("q < 0.10", "q < 0.25", "n.s.")
SIG_PAL <- setNames(c("#b2182b", "#ef8a62", "grey60"), SIG_LV)

forest <- function(d, xlab = "log2FC", ntop = 15) {
  dd <- head(d, ntop) %>%
    mutate(taxon = factor(taxon, levels = rev(taxon)),
           sig = factor(ifelse(qval < Q_THRESH, SIG_LV[1],
                        ifelse(qval < 0.25, SIG_LV[2], SIG_LV[3])), levels = SIG_LV))

  miss <- setdiff(SIG_LV, as.character(unique(dd$sig)))
  pad  <- if (length(miss)) transform(dd[rep(1, length(miss)), ],
                                      sig = factor(miss, levels = SIG_LV)) else dd[0, ]
  ggplot(dd, aes(coef, taxon, colour = sig)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
    geom_pointrange(aes(xmin = ci_lwr, xmax = ci_upr), linewidth = 0.5, size = 0.4,
                    show.legend = FALSE) +
    geom_point(data = rbind(dd, pad), alpha = 0, show.legend = TRUE) +
    scale_colour_manual(values = SIG_PAL, name = NULL, drop = FALSE, limits = SIG_LV) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.6))) +
    labs(x = xlab, y = NULL) +
    theme_pub +
    theme(axis.text.y = element_text(face = "italic", size = FS_TAXON),
          legend.position = "bottom")
}

compose4 <- function(pA, pB, pC, pD) {
  wrap_plots(free(pA, type = "label", side = "l"),
             free(pB + theme(legend.position = "right"), type = "label", side = "l"),
             pC + theme(legend.position = "none"),
             pD,
             design = "AABB\nCCDD", heights = c(1, 1.35)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = FS_TAG))
}
