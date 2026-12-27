## Table S21 of the paper: METABRIC by the number of genes
## Recomputes the numbers of the table from the public data in data/ (see README.md).
##   Rscript run.R          (about 2 minutes)
source(file.path(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE))), "..", "code", "R", "common.R"))
source(file.path(CODE, "R", "applications.R"))

save_csv(do.call(rbind, lapply(c(5, 50, 100, 200, 500, 1000), metabric_row)), "t1_data_metabric_genes.csv")
compare_csv("t1_data_metabric_genes.csv", by = "genes")
finish()
