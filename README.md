# TMP_calculator
RNA-seq TPM Calculator for EMT studies. Convert raw counts to TPM values, annotate genes with lengths and names, and generate ready-to-use expression matrices for downstream analysis.

# =====================================
# RNA-seq TPM Conversion Pipeline (EMT)
# =====================================

# 1️⃣ Load libraries
library(dplyr)
library(tibble)
library(readr)
library(rtracklayer)

# 2️⃣ Set working directory
setwd("~/Desktop/Last/d19")   # change to your folder

# 3️⃣ Load counts matrix
# counts.tsv format: first column = gene_id, others = samples
counts <- read.table("counts.tsv", header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, row.names = 1)

# Keep gene_id as a column
counts <- rownames_to_column(counts, var = "gene_id")

# Clean Ensembl gene IDs (remove version numbers like .1, .2, …)
counts$gene_id <- sub("\\..*", "", counts$gene_id)

# 4️⃣ Select EMT samples of interest
selected_srr <- c("SRR20078508", "SRR20078509",
                  "SRR20078506", "SRR20078507")

counts_selected <- counts[, c("gene_id",
                              colnames(counts)[grepl(paste0(selected_srr, collapse="|"),
                                                     colnames(counts))])]

# Rename columns to label epithelial vs mesenchymal
colnames(counts_selected)[4:5] <- paste0(colnames(counts_selected)[4:5], ".Epi")
colnames(counts_selected)[2:3] <- paste0(colnames(counts_selected)[2:3], ".Mes")

# 5️⃣ Load GTF annotation & calculate gene lengths
gtf_file <- "~/Desktop/Mus_musculus.GRCm39.115.gtf"
gtf_data <- import(gtf_file)
gtf_df <- as.data.frame(gtf_data)

# Filter only "gene" entries
genes <- gtf_df[gtf_df$type == "gene", ]
genes$gene_length <- genes$end - genes$start + 1

gene_lengths <- genes %>%
     dplyr::select(gene_id, gene_name, gene_length) %>%
     mutate(gene_id = sub("\\..*", "", gene_id))   # clean Ensembl IDs

# 6️⃣ Keep only common genes between counts and GTF
common_genes <- intersect(counts_selected$gene_id, gene_lengths$gene_id)

counts_selected <- counts_selected[counts_selected$gene_id %in% common_genes, ]
gene_lengths    <- gene_lengths[gene_lengths$gene_id %in% common_genes, ]

# Ensure order matches
counts_selected <- counts_selected[match(common_genes, counts_selected$gene_id), ]
gene_lengths    <- gene_lengths[match(common_genes, gene_lengths$gene_id), ]

# 7️⃣ TPM calculation
counts_to_tpm <- function(counts, gene_length) {
     stopifnot(nrow(counts) == length(gene_length))
     rpk <- sweep(counts, 1, gene_length / 1000, "/")   # reads per kilobase
     scaling_factor <- colSums(rpk) / 1e6               # per million scaling
     tpm <- sweep(rpk, 2, scaling_factor, "/")
     return(tpm)
}

expr_mat <- as.matrix(counts_selected[, -1])          # drop gene_id col
rownames(expr_mat) <- counts_selected$gene_id         # set rownames

tpm <- counts_to_tpm(expr_mat, gene_lengths$gene_length)

# 8️⃣ Create final TPM dataframe
tpm_df <- as.data.frame(tpm) %>%
     rownames_to_column("gene_id") %>%
     left_join(gene_lengths, by = "gene_id") %>%
     relocate(gene_id, gene_name, gene_length)

# 9️⃣ Save TPM results
setwd("~/Desktop/Last/tpm")  # make folder if missing
write.csv(tpm_df, "data15_tpm.csv", row.names = FALSE)

# ✅ Done! TPM matrix saved with gene_id, gene_name, gene_length, and TPM columns
