library(stringr)
library(dplyr)
library(ggplot2)

# 1. Load VAST-TOOLS output

read_psi <- function(path){
  df <- read.delim(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  colnames(df) <- gsub("_1", "", colnames(df))  
  return(df)
}

INCLUSION_ilets <- read_psi(".../INCLUSION_LEVELS_FULL-hg38-39.tab")
INCLUSION_PANC  <- read_psi(".../INCLUSION_LEVELS_FULL-hg38-28.tab")
INCLUSION_Chan  <- read_psi(".../INCLUSION_LEVELS_FULL-hg38-33.tab")

sample_info <- read.delim(".../sample_info.txt", header=TRUE, sep="\t")

# 2. Merge all tables from different analyses
table_all <- cbind(
  INCLUSION_Chan,
  INCLUSION_ilets[,7:ncol(INCLUSION_ilets)],
  INCLUSION_PANC[,7:ncol(INCLUSION_PANC)]
)

meta_cols  <- table_all[,1:6]
value_cols <- table_all[,7:ncol(table_all)]

# 3. Separate values from quality columns

Qcols   <- grep("\\.Q$", colnames(value_cols))
qualMat <- value_cols[, Qcols]      # quality strings
psiMat  <- value_cols[, -Qcols]     # PSI numeric values

# 4. Define NA types based on quality

Ns_mat <- t(apply(qualMat, 1, function(x) str_count(x, "N,")))

correctedPsi <- psiMat

# mark new NA types
correctedPsi[Ns_mat == 2] <- "NAnew2"
correctedPsi[Ns_mat == 3] <- "NAnew3"

# preserve original NA from PSI
correctedPsi[is.na(psiMat)] <- "NAold"

fullNAS <- cbind(meta_cols, correctedPsi)

# 5. Filter problems with IR events

irs      <- fullNAS$COMPLEX == "IR"
qualIR   <- na.omit(qualMat[irs,])
psiIR    <- na.omit(correctedPsi[irs,])

# Extract p-value from quality string
pval <- apply(qualIR, 2, function(x){
  as.numeric(str_match(
    matrix(unlist(strsplit(x, ",")), ncol=7, byrow=TRUE)[,5],
    "(.*)@")[,2])
})

pval_adj <- apply(pval, 2, p.adjust)

# Mark significant IR as NAI
pval_adj[pval_adj < 0.05] <- "NAI"
NAI_index <- which(str_count(pval_adj, "NAI") != 0, arr.ind = TRUE)

psiIR[NAI_index] <- "NAI"

# Replace IR rows back into full matrix
correctedPsi[match(rownames(psiIR), rownames(correctedPsi)),] <- psiIR
fullNASIR <- cbind(meta_cols, correctedPsi)

# 6. NA summary per sample

NA_old <- colSums(fullNASIR[,7:ncol(fullNASIR)] == "NAold")
NA_new <- colSums(fullNASIR[,7:ncol(fullNASIR)] == "NAnew2")
NA_I   <- colSums(fullNASIR[,7:ncol(fullNASIR)] == "NAI")

NA_summary <- data.frame(
  Run     = colnames(fullNASIR)[7:ncol(fullNASIR)],
  NA_sum  = NA_old + NA_new + NA_I,
  NA_old,
  NA_new,
  NA_I
)

# 7. Visualize NA distribution

ggplot(NA_summary, aes(x=reorder(Run, -NA_sum), y=NA_sum)) +
  geom_point(size=2) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=90)) +
  ggtitle("Total NA per sample")

# 8. NA calculation per event & Filtering

NA_event <- rowSums(fullNASIR == "NAnew2") +
            rowSums(fullNASIR == "NAold") +
            rowSums(fullNASIR == "NAI")

fullNASIR$NArowsTotal <- NA_event

## Keep events with < 70 NA values (half of the RNAseq samples analyzed)
PSI_filtered <- fullNASIR[fullNASIR$NArowsTotal < 70,]

PSI_filtered <- PSI_filtered[PSI_filtered$LENGTH > 0, ] # remove duplicated events 

## Compute RANGE across samples (max-min PSI per event)
rownames(PSI_filtered) <- PSI_filtered$EVENT
PSI_filtered$RANGE <- rowMaxs(X, na.rm=TRUE) - rowMins(X, na.rm=TRUE)
PSI_sort  <- PSI_filtered[order(PSI_filtered$RANGE, decreasing=TRUE), ]
psi_top <- PSI_sort[1:5000, ]  # top 5000 most variable events
