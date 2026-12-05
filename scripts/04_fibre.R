
source(file.path("scripts", "00_common.R"))
set.seed(2026)

ML <- "outputs/maaslin3"

# =============================================================================
# 1. Cohort
# =============================================================================

tse <- readRDS(TSE_PATH)
colData(tse)$fibre <- colData(tse)$bl_Dietaryfibreg_prop   # g/day, despite the name
colData(tse)$age   <- colData(tse)$dob_age                 # per-sample age

tse <- tse[, complete.cases(as.data.frame(colData(tse))[, c("fibre", COVARS)])]
stopifnot(!any(duplicated(colData(tse)$pid)))   # one baseline sample per person
cd <- as.data.frame(colData(tse))

cat(sprintf("N = %d; fibre median %.1f g/day (range %.1f-%.1f), SD %.2f\n",
            ncol(tse), median(cd$fibre), min(cd$fibre), max(cd$fibre), sd(cd$fibre)))

counts <- assay(agglomerate_merged(tse, "Genus"), "counts")
spec   <- t(sweep(counts, 2, colSums(counts), "/"))
stopifnot(identical(rownames(spec), rownames(cd)))

# =============================================================================
# 2. Alpha diversity -- Shannon, on the genus table
# =============================================================================

alpha <- data.frame(fibre = cd$fibre, age = cd$age,
                    shannon = vegan::diversity(spec, index = "shannon"))

a_rho <- suppressWarnings(cor.test(alpha$fibre, alpha$shannon, method = "spearman"))
a_mod <- lm(reformulate(c("fibre", COVARS), "z"),
            data = transform(alpha, z = as.numeric(scale(shannon))))
a_est <- summary(a_mod)$coefficients["fibre", ]

cat(sprintf("Shannon: rho = %+.2f (p = %.3f); adjusted %+.4f SD per g/day, p = %.4f\n",
            a_rho$estimate, a_rho$p.value, a_est["Estimate"], a_est["Pr(>|t|)"]))

# =============================================================================
# 3. Beta diversity -- Bray-Curtis
# =============================================================================

D <- vegan::vegdist(spec, method = "bray")
alpha$fibre_z <- as.numeric(scale(alpha$fibre))

pm_crude <- vegan::adonis2(D ~ fibre_z, data = alpha, permutations = NPERM)
pm <- vegan::adonis2(reformulate(c(COVARS, "fibre_z"), "D"), data = alpha,
                     by = "margin", permutations = NPERM)
b_r2 <- pm["fibre_z", "R2"]; b_p <- pm["fibre_z", "Pr(>F)"]

tert <- cut(alpha$fibre, quantile(alpha$fibre, c(0, 1/3, 2/3, 1)),
            include.lowest = TRUE, labels = c("low", "mid", "high"))
disp_p <- anova(vegan::betadisper(D, group = tert))$`Pr(>F)`[1]

pcoa <- cmdscale(D, k = 2, eig = TRUE)
pct  <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])

cat(sprintf("PERMANOVA crude: R2 = %.2f%%, p = %.4f | age-adjusted (marginal): R2 = %.2f%%, p = %.4f | PERMDISP p = %.3f\n",
            100 * pm_crude$R2[1], pm_crude$`Pr(>F)`[1], 100 * b_r2, b_p, disp_p))

# =============================================================================
# 4. Differential abundance -- MaAsLin3 at Genus and Species
# =============================================================================

mlmeta <- cd[, c("fibre", COVARS), drop = FALSE]
daa <- lapply(c("Genus", "Species"), function(rk)
  run_maaslin(tse, rk, "fibre", mlmeta, file.path(ML, paste0("fibre_", tolower(rk)))))
names(daa) <- c("Genus", "Species")

for (rk in names(daa))
  cat(sprintf("MaAsLin3 %-7s: %d of %d tested at q < %.2f\n",
              rk, sum(daa[[rk]]$qval < Q_THRESH), nrow(daa[[rk]]), Q_THRESH))

# =============================================================================
# 5. Figure
# =============================================================================

pA <- ggplot(alpha, aes(fibre, shannon)) +
  geom_point(size = 2.2, colour = "#31587a", alpha = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = "#31587a", fill = "#31587a", alpha = 0.12, linewidth = 0.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = FS_ANNOT,
           colour = "grey30", lineheight = 1.05,
           label = sprintf("rho = %+.2f, %s\nadjusted %s", a_rho$estimate,
                           fmt_p(a_rho$p.value), fmt_p(a_est["Pr(>|t|)"]))) +
  labs(x = "Dietary fibre (g/day)", y = "Shannon diversity") +

  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  theme_pub

pB <- ggplot(data.frame(A1 = pcoa$points[, 1], A2 = pcoa$points[, 2],
                        Fibre = alpha$fibre), aes(A1, A2, colour = Fibre)) +
  geom_point(size = 2.6) +
  scale_colour_viridis_c(option = "D", name = "Fibre\n(g/day)") +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.7, size = FS_ANNOT,
           colour = "grey30",
           label = sprintf("adjusted R² = %.1f%%, %s", 100 * b_r2, fmt_p(b_p))) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pct[1]), y = sprintf("PCoA2 (%.1f%%)", pct[2])) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  theme_pub + theme(panel.grid = element_blank())

fig <- compose4(pA, pB, forest(daa$Genus), forest(daa$Species))
ggsave(file.path(FIG, "Figure3_fibre.png"), fig, width = 13, height = 10, dpi = 300)

cat(sprintf("-> %s\n", file.path(FIG, "Figure3_fibre.png")))
