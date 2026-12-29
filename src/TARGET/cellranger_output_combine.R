# ============================================================
# COMBINE CELLRANGER METRICS SUMMARY FILES
# All 8 samples: CD_4, CHX_2, DEX_3, DM_1, CD_X, CHX_X, DEX_X, DM_X
# Output: one Excel file with all samples combined
# ============================================================

library(openxlsx)

# ============================================================
# SETTINGS
# ============================================================
setwd("~/Library/CloudStorage/OneDrive-UniversityofCalifornia,Davis/Work/Targe_SCRna_Seq/cellranger_output")

samples <- c("CD_4", "CHX_2", "DEX_3", "DM_1",
             "CD_X", "CHX_X", "DEX_X", "DM_X")

OUT <- "~/Library/CloudStorage/OneDrive-UniversityofCalifornia,Davis/Work/Targe_SCRna_Seq/cellranger_output"

# ============================================================
# Read and combine all metrics files
# ============================================================
cat("=== Reading metrics summary files ===\n")

all_metrics <- lapply(samples, function(s) {
  fname <- paste0(s, "_metrics_summary.csv")
  
  # Check file exists
  if (!file.exists(fname)) {
    cat("  WARNING: File not found —", fname, "\n")
    return(NULL)
  }
  
  # Check file is not empty
  if (file.size(fname) == 0) {
    cat("  WARNING: File is empty —", fname, "\n")
    return(NULL)
  }
  
  # Check file has at least 2 lines (header + data row)
  lines <- readLines(fname, warn = FALSE)
  if (length(lines) < 2) {
    cat("  WARNING: File has no data rows —", fname, "\n")
    return(NULL)
  }
  
  df <- read.csv(fname, check.names = FALSE)
  df <- cbind(Sample = s, df)  # add sample name as first column
  cat("  Read:", fname, "\n")
  return(df)
})

# Remove any NULLs (missing or empty files)
all_metrics <- Filter(Negate(is.null), all_metrics)

if (length(all_metrics) == 0) {
  stop("No valid metrics files found — check your file names and paths!")
}

# Combine all into one data frame
combined <- do.call(rbind, all_metrics)
rownames(combined) <- NULL

cat("\nCombined:", nrow(combined), "samples x", ncol(combined), "columns\n")

# ============================================================
# Save to Excel
# ============================================================
cat("\n=== Saving Excel file ===\n")

wb <- createWorkbook()
addWorksheet(wb, "All_Samples")
writeData(wb, "All_Samples", combined)

# NLP7b and NLP7a as separate sheets
nlp7b_samples <- c("CD_4", "CHX_2", "DEX_3", "DM_1")
nlp7a_samples <- c("CD_X", "CHX_X", "DEX_X", "DM_X")

addWorksheet(wb, "NLP7b")
writeData(wb, "NLP7b", combined[combined$Sample %in% nlp7b_samples, ])

addWorksheet(wb, "NLP7a")
writeData(wb, "NLP7a", combined[combined$Sample %in% nlp7a_samples, ])

out_file <- file.path(OUT, "CellRanger_Metrics_All_Samples.xlsx")
saveWorkbook(wb, out_file, overwrite = TRUE)

cat("Saved:", out_file, "\n")
cat("\n=== Done! ===\n")

# Print summary to console
cat("\n=== Preview ===\n")
print(combined[, 1:6])