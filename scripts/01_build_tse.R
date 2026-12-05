source(file.path("scripts", "00_common.R"))   # for TSE_PATH
suppressPackageStartupMessages({
  library(S4Vectors)
  library(readxl)
})

BIOM <- file.path("data-raw", "AGRF_CAGRF25070042-1_PacBio", "Analysis", "results",
                  "feature-table-tax_vsearch.biom")
CSV  <- file.path("data-raw", "Files used for MicrobiomeAnalyst",
                  "Age, BMI, Sex Data for FM_16072025_blinded.csv")
XLSX <- file.path("data", "zodiac_dietary_baseline_data.xlsx")
for (f in c(BIOM, CSV, XLSX)) if (!file.exists(f)) stop("Missing input file: ", f)

RANKS <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# ---- 1. Feature table + taxonomy -------------------------------------------
tse <- importBIOM(BIOM)

rd <- rowData(tse)
colnames(rd)[match(paste0("taxonomy", seq_along(RANKS)), colnames(rd))] <- RANKS
for (r in RANKS) {
  x <- sub("^[a-z]__", "", trimws(as.character(rd[[r]])))   # drop GTDB prefixes
  x[x %in% c("", "NA", "Unclassified")] <- NA
  rd[[r]] <- x
}

una <- !is.na(rd$Domain) & rd$Domain == "Unassigned"
for (r in RANKS) rd[[r]][una] <- NA
rowData(tse) <- rd
stopifnot(identical(taxonomyRanks(tse), RANKS))

# ---- 2. Metadata ------------------------------------------------------------
meta <- read.csv(CSV, check.names = FALSE, stringsAsFactors = FALSE)
for (cn in c("bmi", "Lesion_Volume", "tmt_b_time"))        # 1e6 = missing sentinel
  if (cn %in% names(meta)) meta[[cn]][meta[[cn]] == 1e6] <- NA

diet <- as.data.frame(read_excel(XLSX, sheet = "Data"))
dv   <- setdiff(names(diet), "pid")
names(diet)[match(dv, names(diet))] <- paste0("bl_", dv)

cmb <- merge(meta, diet, by = "pid", all.x = TRUE, sort = FALSE)
cmb <- cmb[match(colnames(tse), cmb[["Sample Name"]]), , drop = FALSE]
stopifnot(identical(cmb[["Sample Name"]], colnames(tse)))  # match by name
rownames(cmb) <- colnames(tse)
colData(tse) <- as(cmb, "DataFrame")

# ---- 3. Baseline subset -----------------------------------------------------
tse1 <- tse[, colData(tse)[["Time Point"]] == "baseline"]
tse1 <- tse1[rowSums(assay(tse1, "counts")) > 0, ]         # drop all-zero features

dir.create(dirname(TSE_PATH), recursive = TRUE, showWarnings = FALSE)
saveRDS(tse1, TSE_PATH)

cat(sprintf("%s: %d features x %d baseline samples (%.1f%% of ASVs have a genus)\n",
            TSE_PATH, nrow(tse1), ncol(tse1), 100 * mean(!is.na(rowData(tse1)$Genus))))
