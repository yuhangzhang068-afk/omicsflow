# Gene-level counts from salmon transcript quantifications (tximport, lengthScaledTPM).
# Usage: Rscript --vanilla tximport_genes.R samples.tsv tx2gene.tsv outdir [r_library]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 4 && dir.exists(args[[4]])) .libPaths(c(args[[4]], .libPaths()))
suppressPackageStartupMessages(library(tximport))
samples <- read.delim(args[[1]], check.names = FALSE, colClasses = "character")
tx2gene <- read.delim(args[[2]], check.names = FALSE, colClasses = "character", quote = "")
files <- setNames(samples$quant, samples$sample)
tx <- read.delim(files[[1]])$Name
missing <- sum(!tx %in% tx2gene$transcript_id)
if (missing == length(tx)) stop("no salmon transcript name is present in the annotation")
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                countsFromAbundance = "lengthScaledTPM")
names_by_gene <- tx2gene$gene_name[match(rownames(txi$counts), tx2gene$gene_id)]
write_matrix <- function(m, path, digits) {
  out <- data.frame(gene_id = rownames(m), gene_name = names_by_gene,
                    format(round(m, digits), scientific = FALSE, trim = TRUE), check.names = FALSE)
  write.table(out, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_matrix(txi$counts, file.path(args[[3]], "salmon.merged.gene_counts_length_scaled.tsv"), 3)
write_matrix(txi$abundance, file.path(args[[3]], "gene_tpm.tsv"), 4)
writeLines(sprintf('{"tximport": "%s", "transcripts": %d, "transcripts_without_gene": %d, "genes": %d}',
                   as.character(packageVersion("tximport")), length(tx), missing, nrow(txi$counts)),
           file.path(args[[3]], "summary.json"))
