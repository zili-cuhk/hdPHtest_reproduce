## METABRIC (cBioPortal study brca_metabric): complete cases; time to death from breast cancer in years, other deaths censored.
## Covariates: age, tumour size, grade, number of positive lymph nodes, oestrogen receptor status (immunohistochemistry) and the
## p_genes genes with the largest variance.  expr_top4000.csv is written by extract_expression.py.
metabric_data <- function(dir, p_genes = 1000) {
  rd <- function(f) read.delim(file.path(dir, f), comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  P <- rd("data_clinical_patient.txt"); C <- rd("data_clinical_sample.txt")
  E <- read.csv(file.path(dir, "expr_top4000.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  G <- t(as.matrix(E[, -1])); colnames(G) <- E$gene
  P <- P[match(rownames(G), P$PATIENT_ID), ]; C <- C[match(rownames(G), C$SAMPLE_ID), ]
  stopifnot(all(P$PATIENT_ID == rownames(G)), all(C$PATIENT_ID == rownames(G)))
  num <- function(x) suppressWarnings(as.numeric(x))
  ev <- ifelse(P$VITAL_STATUS == "Died of Disease", 1, ifelse(P$VITAL_STATUS %in% c("Living", "Died of Other Causes"), 0, NA))
  er <- ifelse(grepl("^Pos", P$ER_IHC), 1, ifelse(P$ER_IHC == "Negative", 0, NA)); stopifnot(any(er %in% 1))
  cl <- data.frame(Age = num(P$AGE_AT_DIAGNOSIS), Size = num(C$TUMOR_SIZE), Grade = num(C$GRADE), Nodes = num(P$LYMPH_NODES_EXAMINED_POSITIVE), ER = er)
  Y <- num(P$OS_MONTHS) / 12; k <- complete.cases(cl) & !is.na(ev) & !is.na(Y) & Y > 0
  G <- G[k, ]; top <- order(-apply(G, 2, var))[seq_len(p_genes)]
  list(X = scale(cbind(as.matrix(cl[k, ]), G[, top])), Y = Y[k], d = ev[k], other = sum(P$VITAL_STATUS[k] == "Died of Other Causes"))
}
