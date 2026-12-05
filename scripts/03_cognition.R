
source(file.path("scripts", "00_common.R"))
suppressPackageStartupMessages(library(readxl))
set.seed(2026)

XLSX <- "data-raw/ADAS-CogandTMT-B Blinded.xlsx"
ML   <- "outputs/maaslin3"
if (!file.exists(XLSX)) stop("Missing input file: ", XLSX)

# =============================================================================
# 1. Cohort
# =============================================================================

tse <- readRDS(TSE_PATH)
adas <- as.data.frame(read_excel(XLSX, sheet = "ADAS-Cog BLINDED"))
colData(tse)$adas_cog <- adas$ADAS_TOTAL_SCORE.TP1[
  match(as.character(colData(tse)$pid), as.character(adas$pid))]
colData(tse)$age <- colData(tse)$dob_age     # per-sample age; bl_age is diet-only

both <- !is.na(colData(tse)$bl_adas_cog) & !is.na(colData(tse)$adas_cog)
stopifnot(all(abs(colData(tse)$adas_cog[both] - colData(tse)$bl_adas_cog[both]) < 1e-6))

tse <- tse[, complete.cases(as.data.frame(colData(tse))[, c("adas_cog", COVARS)])]
stopifnot(!any(duplicated(colData(tse)$pid)))   # one baseline sample per person
cd <- as.data.frame(colData(tse))

cat(sprintf("N = %d; ADAS-Cog median %.1f (range %.0f-%.0f), SD %.2f\n",
            ncol(tse), median(cd$adas_cog), min(cd$adas_cog), max(cd$adas_cog),
            sd(cd$adas_cog)))

counts <- assay(agglomerate_merged(tse, "Genus"), "counts")
spec   <- t(sweep(counts, 2, colSums(counts), "/"))
stopifnot(identical(rownames(spec), rownames(cd)))

# =============================================================================
# 2. Alpha diversity -- Shannon, on the genus table
# =============================================================================

alpha <- data.frame(adas_cog = cd$adas_cog, age = cd$age,
                    shannon = vegan::diversity(spec, index = "shannon"))

a_rho <- suppressWarnings(cor.test(alpha$shannon, alpha$adas_cog, method = "spearman"))
a_mod <- lm(reformulate(c("z", COVARS), "adas_cog"),
            data = transform(alpha, z = as.numeric(scale(shannon))))
a_est <- summary(a_mod)$coefficients["z", ]

cat(sprintf("Shannon: rho = %+.2f (p = %.3f); adjusted %+.2f ADAS points per SD [%+.2f, %+.2f], p = %.4f\n",
            a_rho$estimate, a_rho$p.value, a_est["Estimate"],
            confint(a_mod)["z", 1], confint(a_mod)["z", 2], a_est["Pr(>|t|)"]))

# =============================================================================
# 3. Beta diversity -- Bray-Curtis
# =============================================================================

D <- vegan::vegdist(spec, method = "bray")
alpha$adas_z <- as.numeric(scale(alpha$adas_cog))

pm_crude <- vegan::adonis2(D ~ adas_z, data = alpha, permutations = NPERM)
pm <- vegan::adonis2(reformulate(c(COVARS, "adas_z"), "D"), data = alpha,
                     by = "margin", permutations = NPERM)
b_r2 <- pm["adas_z", "R2"]; b_p <- pm["adas_z", "Pr(>F)"]

tert <- cut(alpha$adas_cog, quantile(alpha$adas_cog, c(0, 1/3, 2/3, 1)),
            include.lowest = TRUE, labels = c("best", "middle", "worst"))
disp_p <- anova(vegan::betadisper(D, group = tert))$`Pr(>F)`[1]

pcoa <- cmdscale(D, k = 2, eig = TRUE)
pct  <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])

cat(sprintf("PERMANOVA crude: R2 = %.2f%%, p = %.4f | age-adjusted (marginal): R2 = %.2f%%, p = %.4f | PERMDISP p = %.3f\n",
            100 * pm_crude$R2[1], pm_crude$`Pr(>F)`[1], 100 * b_r2, b_p, disp_p))

# =============================================================================
# 4. Differential abundance -- MaAsLin3 at Genus and Species
# =============================================================================

mlmeta <- cd[, c("adas_cog", COVARS), drop = FALSE]
daa <- lapply(c("Genus", "Species"), function(rk)
  run_maaslin(tse, rk, "adas_cog", mlmeta, file.path(ML, paste0("cognition_", tolower(rk)))))
names(daa) <- c("Genus", "Species")

for (rk in names(daa))
  cat(sprintf("MaAsLin3 %-7s: %d of %d tested at q < %.2f\n",
              rk, sum(daa[[rk]]$qval < Q_THRESH), nrow(daa[[rk]]), Q_THRESH))

# =============================================================================
# 5. Figure
# =============================================================================

pA <- ggplot(alpha, aes(shannon, adas_cog)) +
  geom_point(size = 2.2, colour = "#31587a", alpha = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = "#31587a", fill = "#31587a", alpha = 0.12, linewidth = 0.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = FS_ANNOT,
           colour = "grey30", lineheight = 1.05,
           label = sprintf("rho = %+.2f, %s\nadjusted %s", a_rho$estimate,
                           fmt_p(a_rho$p.value), fmt_p(a_est["Pr(>|t|)"]))) +
  labs(x = "Shannon diversity", y = "ADAS-Cog") +
  # Headroom so the two-line annotation does not sit on the topmost points.
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  theme_pub

pB <- ggplot(data.frame(A1 = pcoa$points[, 1], A2 = pcoa$points[, 2],
                        ADAS = alpha$adas_cog), aes(A1, A2, colour = ADAS)) +
  geom_point(size = 2.6) +
  scale_colour_viridis_c(option = "C", name = "ADAS-Cog") +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.7, size = FS_ANNOT,
           colour = "grey30",
           label = sprintf("adjusted R² = %.1f%%, %s", 100 * b_r2, fmt_p(b_p))) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pct[1]), y = sprintf("PCoA2 (%.1f%%)", pct[2])) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  theme_pub + theme(panel.grid = element_blank())

fig <- compose4(pA, pB, forest(daa$Genus), forest(daa$Species))
ggsave(file.path(FIG, "Figure4_cognition.png"), fig, width = 13, height = 10, dpi = 300)

cat(sprintf("-> %s\n", file.path(FIG, "Figure4_cognition.png")))
