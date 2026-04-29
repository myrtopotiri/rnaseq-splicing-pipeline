# ---- packages ----
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(tidyr)
  library(rtracklayer)
})

# ---- inputs ----
rpg_dir  <- "./" #"./ReadsPerGene"
gtf_path <- "gencode.v49.annotation.gtf.gz"

paths <- list.files(rpg_dir, pattern = "ReadsPerGene\\.out\\.tab$", full.names = TRUE)
stopifnot(length(paths) > 0)

# sample IDs from filenames; edit the regex to match your naming if needed
sample_id <- basename(paths) |>
  sub("_?ReadsPerGene.*", "", x = _)

# ---- helper: read one STAR ReadsPerGene and return the chosen strand column ----
read_star_rpg <- function(f, sid) {
  # STAR columns: gene_id, unstranded, first-strand, second-strand
  x <- read_tsv(f, col_names = c("gene_id","unstranded","FS","RS"),
                col_types = cols(
                  gene_id = col_character(),
                  unstranded = col_double(),
                  FS = col_double(),
                  RS = col_double()
                ))
  # drop STAR summary rows
  x <- filter(x, !startsWith(gene_id, "N_"))
  
  # auto-pick strandedness by which strand sums higher
  sFS <- sum(x$FS, na.rm = TRUE)
  sRS <- sum(x$RS, na.rm = TRUE)
  
  chosen <- if (sRS > sFS) "RS" else "FS"  # many reverse-strand libs -> RS
  tibble(gene_id = x$gene_id, !!sid := x[[chosen]])
}

# ---- read all samples with per-sample strand choice ----
counts_list <- map2(paths, sample_id, read_star_rpg)
counts <- Reduce(function(x, y) dplyr::full_join(x, y, by = "gene_id"),
                 counts_list)
counts <- dplyr::arrange(counts, gene_id)

# make sure counts are integers (STAR outputs integers)
counts[,-1] <- lapply(counts[,-1], function(x) as.integer(round(x)))
head(counts)

# ========== change the col names
# function to keep the middle chunk
keep_middle <- function(x) sub("^.*?_(.*)_[^_]*$", "\\1", x, perl = TRUE)

# apply to your counts matrix (first col = gene_id, keep as-is)
old <- colnames(counts)[-1]
new <- keep_middle(old)

# ensure uniqueness just in case multiple columns collapse to the same name
new <- make.unique(new, sep = "_")

colnames(counts) <- c("gene_id", new)
