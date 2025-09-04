# Sorry, the file I previously submitted was empty by mistake.
# This is the corrected submission with the full working code.

input_dir  <- "Raw_Data"
output_dir <- "Results"

if (!dir.exists(input_dir)) stop("Please create Raw_Data/ and put DEGs CSVs there.")
if (!dir.exists(output_dir)) dir.create(output_dir, showWarnings = FALSE)

files_to_process <- c("DEGs_Data_1.csv", "DEGs_Data_2.csv")

classify_gene <- function(logFC, padj) {
  if (is.na(padj)) padj <- 1
  if (!is.na(logFC) && logFC > 1 && padj < 0.05) {
    return("Upregulated")
  } else if (!is.na(logFC) && logFC < -1 && padj < 0.05) {
    return("Downregulated")
  } else {
    return("Not_Significant")
  }
}

normalize_degs_cols <- function(df) {
  nms <- names(df)
  nms_low <- tolower(nms)
  nms_low <- sub("^gene[_ ]?id$|^geneid$|^gene.id$", "gene_id", nms_low)
  nms_low <- sub("^log2fc$|^logfc$|^log_?fc$|^log2_fold_change$", "logfc", nms_low)
  nms_low <- sub("^adjp$|^padj$|^adj_p$|^p_adj$|^p.adjust$", "padj", nms_low)
  names(df) <- nms_low
  return(df)
}

result_list <- list()

for (fname in files_to_process) {
  message("Processing: ", fname)
  in_path <- file.path(input_dir, fname)
  if (!file.exists(in_path)) {
    stop("File not found: ", in_path, "\nPut the CSV in Raw_Data/ or check the name.")
  }
  
  dat <- read.csv(in_path, header = TRUE, stringsAsFactors = FALSE)
  dat <- normalize_degs_cols(dat)
  
  required <- c("gene_id", "logfc", "padj")
  if (!all(required %in% names(dat))) {
    stop("Missing required columns in ", fname, ". Found: ", paste(names(dat), collapse=", "),
         "\nExpected gene_id, logFC (or logfc), padj.")
  }
  
  dat$logfc <- as.numeric(dat$logfc)
  dat$padj  <- as.numeric(dat$padj)
  
  dat$padj[is.na(dat$padj)] <- 1
  
  dat$status <- mapply(classify_gene, dat$logfc, dat$padj)
  
  out_path <- file.path(output_dir, paste0("Processed_", fname))
  write.csv(dat, out_path, row.names = FALSE)
  message("Saved processed file to: ", out_path)
  
  message("Summary counts for ", fname, ":")
  print(table(dat$status))
  message("Count padj < 0.05: ", sum(dat$padj < 0.05, na.rm = TRUE))
  
  result_list[[fname]] <- dat
}

message("All files processed ✔")
