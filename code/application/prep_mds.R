## Myelodysplastic syndromes: cohort of the International Working Group for Prognosis in MDS (Bernard et al. 2022, NEJM Evidence),
## cBioPortal study mds_iwg_2022.  Patients with an IPSS-M score, known age and positive survival time.
## Outcome: overall survival from sampling (months in the source, years here).
## min_n: smallest number of carriers of a binary covariate; products: add products of two mutation indicators.
mds_data <- function(dir, min_n = 30, products = TRUE) {
  rd <- function(f) read.delim(file.path(dir, f), comment.char = "#", na.strings = c("", "NA"), stringsAsFactors = FALSE, quote = "")
  P <- rd("data_clinical_patient.txt"); S <- rd("data_clinical_sample.txt")
  S <- S[match(P$PATIENT_ID, S$PATIENT_ID), ]; stopifnot(all(S$PATIENT_ID == P$PATIENT_ID))

  ## patients
  flow <- c(all = nrow(P))
  k <- !is.na(S$IPSSM_SCORE);                                                  flow["IPSS-M available"] <- sum(k)
  k <- k & !is.na(P$OS_MONTHS) & !is.na(P$OS_STATUS) & !is.na(P$AGE);          flow["survival and age known"] <- sum(k)
  k <- k & P$OS_MONTHS > 0;                                                    flow["positive survival time"] <- sum(k)
  P <- P[k, ]; S <- S[k, ]; id <- S$SAMPLE_ID

  ## putative driver mutations; TP53 multi-hit: two or more mutations, or one mutation and del / cnLOH / iso(17q) at the locus
  M <- rd("data_mutations.txt"); M <- M[M$Tumor_Sample_Barcode %in% id & M$cbp_driver == "Putative_Driver", ]
  G <- as.data.frame.matrix((table(factor(M$Tumor_Sample_Barcode, levels = id), M$Hugo_Symbol) > 0) + 0)
  nt <- table(factor(M$Tumor_Sample_Barcode[M$Hugo_Symbol == "TP53"], levels = id))
  multi <- (nt >= 2) | (nt >= 1 & S$CHR_TP53_LOCUS %in% c("del", "cnloh", "iso17q"))
  G$TP53 <- NULL; G$TP53_multi <- as.numeric(multi); G$TP53_mono <- as.numeric(nt == 1 & !multi)
  G$FLT3 <- pmax(if (is.null(G$FLT3)) 0 else G$FLT3, as.numeric(S$FLT3_ITD)); G$MLL_PTD <- as.numeric(S$MLL_PTD)

  ## cytogenetic lesions, read from the karyotype
  y <- tolower(gsub(" ", "", S$CYTOGENETICS)); h <- function(p) as.numeric(!is.na(y) & grepl(p, y, perl = TRUE))
  C <- data.frame(del5q = h("del\\(5\\)\\(q"), minus7 = h("(^|[,/])-7($|[,/\\[\\?])"), del7q = h("del\\(7\\)\\(q"),
                  plus8 = h("(^|[,/])\\+8($|[,/\\[x\\?])"), del20q = h("del\\(20\\)\\(q"), minusY = h("(^|[,/])-y($|[,/\\[\\?])"),
                  del11q = h("del\\(11\\)\\(q"), del12p = h("del\\(12\\)\\(p"),
                  chr17p = h("(^|[,/])-17($|[,/\\[])|del\\(17\\)\\(p|i\\(17\\)|iso17q"),
                  plus21 = h("(^|[,/])\\+21($|[,/\\[x])"), plus19 = h("(^|[,/])\\+19($|[,/\\[x])"),
                  complex = as.numeric(S$COMPLEX_KARYOTYPE == "complex"), karyotype_text_missing = as.numeric(is.na(y)))
  O <- data.frame(Male = as.numeric(P$SEX == "Male"), secondary_MDS = as.numeric(S$MDS_TYPE %in% "s_t_MDS"),
                  CMML_or_MPN = as.numeric(S$WHO_2016 %in% c("CMML", "MDS/MPN-RS-T", "MDS/MPN-U", "aCML")))
  N <- data.frame(Age = P$AGE, BM_blasts = S$BM_BLAST, Hb = S$HB, logPlatelets = log(S$PLT), logANC = log(pmax(S$ANC, 0.1)))
  A <- assemble_covariates(N, O, C, G, min_n, products)
  c(A, list(Y = P$OS_MONTHS / 12, d = as.numeric(grepl("^1", P$OS_STATUS)), flow = flow, ipssm = S$IPSSM_SCORE, ipssm_cat = S$IPSSM))
}

## Common to both cohorts: keep binary covariates with at least min_n carriers, add products of mutation indicators, winsorize the
## continuous covariates at the 1st and 99th percentiles, replace missing values by the mean.
assemble_covariates <- function(N, O, C, G, min_n, products, extra = NULL) {
  common <- function(z) z[, colSums(z, na.rm = TRUE) >= min_n, drop = FALSE]
  P <- list(); g <- names(G)
  if (products) {
    for (i in seq_len(length(g) - 1)) for (j in (i + 1):length(g)) {
      x <- G[[i]] * G[[j]]; if (sum(x, na.rm = TRUE) >= min_n) P[[paste(g[i], g[j], sep = ":")]] <- x
    }
    P <- c(P, extra)
  }
  L <- list("clinical, continuous" = N, "clinical, binary" = common(O), cytogenetic = common(C), mutation = common(G))
  if (length(P)) L[["gene-gene product"]] <- common(as.data.frame(P, check.names = FALSE))
  X <- as.matrix(do.call(cbind, unname(L))); group <- rep(names(L), vapply(L, ncol, 1L)); miss <- colSums(is.na(X))
  k <- group == "clinical, continuous"
  X[, k] <- apply(X[, k], 2, function(x) { q <- quantile(x, c(.01, .99), na.rm = TRUE); pmin(pmax(x, q[1]), q[2]) })
  X <- apply(X, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
  list(X = X, group = group, miss = miss)
}
