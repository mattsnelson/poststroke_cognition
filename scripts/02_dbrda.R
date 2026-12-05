
source(file.path("scripts", "00_common.R"))
suppressPackageStartupMessages(library(tidyr))
set.seed(2026)

NA_THRESH  <- 0.10   # drop candidates with >10% missing
VAR_THRESH <- 0.01   # drop near-zero-variance candidates
COR_THRESH <- 0.80   # collinearity threshold, forward-selection set only
PIN        <- 0.05   # ordiR2step entry criterion

# =============================================================================
# 1. Cohort and feature table
# =============================================================================

tse <- readRDS(TSE_PATH)
cd0 <- as.data.frame(colData(tse))
tse <- tse[, complete.cases(cd0[, c("bl_Dietaryfibreg_prop", "bl_adas_cog",
                                    "bl_age", "sex", "bmi", "bl_energykcal")])]

counts <- assay(agglomerate_merged(tse, "Genus"), "counts")
spec   <- t(sweep(counts, 2, colSums(counts), "/"))   # samples x genera
stopifnot(all(abs(rowSums(spec) - 1) < 1e-9))
D <- vegan::vegdist(spec, method = "bray")

cat(sprintf("Cohort: %d samples x %d genera\n", nrow(spec), ncol(spec)))

# =============================================================================
# 2. Candidate variables
# =============================================================================

CAND_NUM <- c(
  "bl_Dietaryfibreg_prop",
  "bl_adas_cog", "tmt_b_time",
  "dob_age", "bmi", "bl_education_years",
  "bl_energykcal", "bl_Proteing_prop", "bl_Totalfatg_prop",
  "bl_Totalsaturatedfatg_prop", "bl_Addedsugarsg_prop",
  "bl_Availablecarbohydrateswithsu_prop", "bl_Alcoholg_prop",
  "bl_totalomega3",
  "brain_volume", "Lesion_Volume")
CAND_FAC <- c(
  "sex", "bl_apoe_carrier", "bl_smoking_cat",
  "bl_diabetes_dx", "bl_hypertension", "bl_heart_attack", "bl_stroke",
  "int_group", "recruit_site")

LABELS <- c(
  bl_Dietaryfibreg_prop = "Fibre",   bl_adas_cog = "ADAS_Cog", tmt_b_time = "TMT_B",
  dob_age = "Age",                   bmi = "BMI",              bl_education_years = "Education",
  bl_energykcal = "Energy",          bl_Proteing_prop = "Protein",
  bl_Totalfatg_prop = "Total_fat",   bl_Totalsaturatedfatg_prop = "Sat_fat",
  bl_Addedsugarsg_prop = "Added_sugar",
  bl_Availablecarbohydrateswithsu_prop = "Carbohydrate",
  bl_Alcoholg_prop = "Alcohol",      bl_totalomega3 = "Omega3",
  brain_volume = "Brain_volume",     Lesion_Volume = "Lesion_volume",
  sex = "Sex",                       bl_apoe_carrier = "APOE",  bl_smoking_cat = "Smoking",
  bl_diabetes_dx = "Diabetes",       bl_hypertension = "Hypertension",
  bl_heart_attack = "Heart_attack",  bl_stroke = "Stroke",
  int_group = "Study_arm",           recruit_site = "Site")

cd   <- as.data.frame(colData(tse))
meta <- cd[, c(CAND_NUM, CAND_FAC)]
for (f in CAND_FAC) meta[[f]] <- factor(as.character(meta[[f]]))
colnames(meta) <- unname(LABELS[colnames(meta)])
rownames(meta) <- rownames(cd)
stopifnot(identical(rownames(spec), rownames(meta)))

# =============================================================================
# 3. Pre-filters
# =============================================================================


# (a) missingness
na_frac <- sapply(meta, function(x) mean(is.na(x)))
drop_na <- names(na_frac)[na_frac > NA_THRESH]

# (b) near-zero variance
spread <- sapply(meta, function(x) {
  x <- x[!is.na(x)]
  if (is.numeric(x)) {
    s <- sd(x); s / max(abs(mean(x)), s, .Machine$double.eps * 100)
  } else {
    tb <- table(x); if (length(tb) < 2) 0 else min(tb) / sum(tb)
  }
})
drop_var <- setdiff(names(spread)[spread < VAR_THRESH], drop_na)
meta_uni <- meta[, setdiff(colnames(meta), c(drop_na, drop_var)), drop = FALSE]

# (c) collinearity
num_cols <- names(which(sapply(meta_uni, is.numeric)))
cor_mat  <- abs(cor(meta_uni[, num_cols, drop = FALSE], use = "pairwise.complete.obs"))
drop_cor <- character(0); lost_to <- character(0)
for (i in seq_along(num_cols)) {
  vi <- num_cols[i]
  if (vi %in% drop_cor) next
  for (j in seq_along(num_cols)[-seq_len(i)]) {
    vj <- num_cols[j]
    if (vj %in% drop_cor) next
    if (!is.na(cor_mat[vi, vj]) && cor_mat[vi, vj] > COR_THRESH) {
      drop_cor <- c(drop_cor, vj); lost_to <- c(lost_to, vi)
    }
  }
}
meta_fwd <- meta_uni[, setdiff(colnames(meta_uni), drop_cor), drop = FALSE]

cat(sprintf("Dropped: %s (missing), %s (near-constant), %s (collinear)\n",
            paste(c(drop_na, "-")[1], collapse = ", "),
            paste(c(drop_var, "-")[1], collapse = ", "),
            paste(c(drop_cor, "-"), collapse = ", ")))

# =============================================================================
# 4. Univariate db-RDA -- individual effect size per candidate
# =============================================================================

uni <- do.call(rbind, lapply(colnames(meta_uni), function(v) {
  x    <- meta_uni[[v]]
  keep <- !is.na(x)                                   # dbrda has no na.action
  mod  <- vegan::dbrda(as.dist(as.matrix(D)[keep, keep]) ~ x,
                       data = data.frame(x = x[keep]))
  an   <- anova.cca(mod, permutations = NPERM)
  data.frame(variable = v, R2_adj = RsquareAdj(mod)$adj.r.squared,
             p_value = an$`Pr(>F)`[1])
}))
uni$q_value <- p.adjust(uni$p_value, method = "BH")
uni <- uni[order(uni$q_value, -uni$R2_adj), ]

sig <- uni$variable[!is.na(uni$q_value) & uni$q_value < Q_THRESH]
cat(sprintf("Pass q < %.2f: %s\n", Q_THRESH, paste(sig, collapse = ", ")))

# =============================================================================
# 5. Forward stepwise selection -- the non-redundant set
# =============================================================================


fs_vars <- intersect(sig, colnames(meta_fwd))
fs_meta <- na.exclude(meta_fwd[, fs_vars, drop = FALSE])
fs_D    <- as.dist(as.matrix(D)[rownames(fs_meta), rownames(fs_meta)])

step_res <- ordiR2step(vegan::dbrda(fs_D ~ 1, data = fs_meta),
                       scope = formula(vegan::dbrda(fs_D ~ ., data = fs_meta)),
                       data = fs_meta, direction = "forward", Pin = PIN,
                       R2scope = TRUE, permutations = NPERM, trace = FALSE)

fwd <- as.data.frame(step_res$anova)
rownames(fwd) <- gsub("^\\+ ", "", rownames(fwd))
fwd$variable  <- rownames(fwd)
fwd <- fwd[fwd$variable != "<All variables>", ]
fwd <- data.frame(variable         = fwd$variable,
                  individual_R2adj = uni$R2_adj[match(fwd$variable, uni$variable)],
                  cumulative_R2adj = fwd$R2.adj)

cat(sprintf("Forward-selected: %s | cumulative adjusted R2 = %.1f%%\n",
            paste(fwd$variable, collapse = " + "), 100 * max(fwd$cumulative_R2adj)))

# =============================================================================
# 6. Panel A -- individual vs cumulative adjusted R2
# =============================================================================

pA <- fwd %>%
  pivot_longer(c(individual_R2adj, cumulative_R2adj),
               names_to = "type", values_to = "R2adj") %>%
  mutate(type     = factor(type, levels = c("individual_R2adj", "cumulative_R2adj")),
         variable = factor(variable, levels = rev(fwd$variable))) %>%
  ggplot(aes(100 * R2adj, variable, fill = type)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  scale_fill_manual(values = c(individual_R2adj = "#cbd5e1",
                               cumulative_R2adj = "#31587a"), name = NULL,
                    labels = c(individual_R2adj = "individual (univariate)",
                               cumulative_R2adj = "cumulative (forward-selected)")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Adjusted R² (%)", y = NULL) +
  theme_classic(base_size = FS_BASE) +
  theme(legend.position = "bottom",
        panel.grid.major.x = element_line(colour = "grey92"))

# =============================================================================
# 7. Panel B -- PCoA with envfit vectors for the selected set
# =============================================================================

pcoa <- cmdscale(D, k = 2, eig = TRUE)
pct  <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])
pts  <- data.frame(A1 = pcoa$points[, 1], A2 = pcoa$points[, 2])

arrow_vars <- fwd$variable[sapply(meta_fwd[fwd$variable], is.numeric)]
ef  <- vegan::envfit(pcoa$points ~ ., data = meta_fwd[, arrow_vars, drop = FALSE],
                     permutations = NPERM, na.rm = TRUE)
arr <- as.data.frame(scores(ef, display = "vectors"))
colnames(arr) <- c("A1", "A2")
arr$variable <- rownames(arr)

# Scale arrows to ~72% of the point cloud
sc <- 0.72 * max(abs(c(pts$A1, pts$A2))) / max(sqrt(arr$A1^2 + arr$A2^2))
arr$A1s <- arr$A1 * sc; arr$A2s <- arr$A2 * sc

pB <- ggplot(pts, aes(A1, A2)) +
  geom_hline(yintercept = 0, colour = "grey92", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey92", linewidth = 0.3) +
  geom_point(size = 2, colour = "#31587a", alpha = 0.8) +
  geom_segment(data = arr, aes(x = 0, y = 0, xend = A1s, yend = A2s),
               arrow = arrow(length = unit(0.18, "cm")),
               colour = "grey20", linewidth = 0.45, inherit.aes = FALSE) +
  ggrepel::geom_text_repel(data = arr, aes(A1s, A2s, label = variable),
                           inherit.aes = FALSE, size = FS_ARROW, colour = "grey15",
                           seed = 1, min.segment.length = 0,
                           box.padding = 0.4, max.overlaps = Inf) +
  scale_x_continuous(expand = expansion(mult = 0.18)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pct[1]), y = sprintf("PCoA2 (%.1f%%)", pct[2])) +
  theme_classic(base_size = FS_BASE) +
  theme(panel.grid = element_blank())

# =============================================================================
# 8. Composite
# =============================================================================

fig <- (pA | pB) + plot_layout(widths = c(1, 1.15)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = FS_TAG))
ggsave(file.path(FIG, "Figure5_dbrda.png"), fig, width = 11, height = 4.8, dpi = 300)

cat(sprintf("-> %s\n", file.path(FIG, "Figure5_dbrda.png")))
