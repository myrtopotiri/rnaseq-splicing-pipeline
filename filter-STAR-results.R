seqdata<- read.delim("counts.tsv",dec = ",",header = TRUE,sep = "\t",stringsAsFactors = FALSE)# read the table with this prefix

# Read the sample information into R
sampleinfo <-read.delim("Sample_info.txt")
sampleinfo

countdata <- seqdata
# start from seqdata
countdata <- as.data.frame(seqdata, stringsAsFactors = FALSE)  # <- ensure base data.frame

# make rownames from gene_id (robust to duplicates)
rownames(countdata) <- make.unique(as.character(countdata$gene_id))
# drop the gene_id column
countdata$gene_id <- NULL

# Obtain CPMs (Counts Per Million)
myCPM <- cpm(countdata)
# Have a look at the output
head(myCPM)
# Which values in myCPM are greater than 0.5?
thresh <- myCPM > 0.5
# This produces a logical matrix with TRUEs and FALSEs
head(thresh)
# Summary of how many TRUEs there are in each row
table(rowSums(thresh))
# have at least 2 TRUES in each row of thresh
keep <- rowSums(thresh) >= 2
# Subset the rows of countdata to keep the more highly expressed genes
counts.keep <- countdata[keep,]
summary(keep)
dim(counts.keep) 

dgeObj <- DGEList(counts.keep)
# have a look at dgeObj
dgeObj
# See what slots are stored in dgeObj
names(dgeObj)
# Library size information is stored in the samples slot
dgeObj$samples
dgeObj$samples$lib.size

# Get log2 counts per million
logcounts <- cpm(dgeObj,log=TRUE)

# estimate the variance for each row in the logcounts matrix
var_genes <- apply(logcounts, 1, var)
head(var_genes)

# Get the gene names for the top 1000 most variable genes
select_var <- names(sort(var_genes, decreasing=TRUE))[1:1000]
head(select_var)

logcounts$Var <- var_genes[[1]]

summary(is.na(logcounts)) #make sure its mapped in all samples
var_genes <- as.data.frame(var_genes)
logcounts <- as.data.frame(logcounts)
rownames(var_genes)==rownames(logcounts)

logcounts$Var <- var_genes[[1]]

logvalues <- logcounts[order(logcounts$Var,decreasing = T),] #order

logvalues_top=logvalues[1:1000,] #select top changing
