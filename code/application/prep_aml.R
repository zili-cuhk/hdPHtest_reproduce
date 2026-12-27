## Acute myeloid leukaemia: knowledge bank of Gerstung et al. (2017, Nature Genetics), folder data/ of github.com/gerstung-lab/AML-multistage.
## Covariates as defined by the authors (doc/SupplementaryMethodsCode.R there): driver mutations, cytogenetic lesions, clinical and
## demographic variables, trial, randomized treatment and products of mutations.  Transplantation is left out: it happens during follow-up.
## Outcome: overall survival from diagnosis (days in the source, years here).
aml_data <- function(dir, min_n = 30, products = TRUE) {
  e <- new.env(); load(file.path(dir, "AMLSG_Clinical_Anon.RData"), e); d <- e$clinicalData; id <- as.character(d$PDID)
  M <- read.delim(file.path(dir, "AMLSG_Genetic.txt"), stringsAsFactors = FALSE, strip.white = TRUE); M <- M[M$SAMPLE_NAME %in% id, ]

  ## mutations
  ok <- M$Result %in% c("ONCOGENIC", "POSSIBLE") & M$FINAL_CALL == "OK"
  G <- as.data.frame.matrix((table(factor(M$SAMPLE_NAME[ok], levels = id), M$GENE[ok]) > 0) + 0)
  hit <- function(gene, pat) id %in% M$SAMPLE_NAME[M$GENE == gene & grepl(pat, M$AA_CHANGE)]
  G$CEBPA <- G$FLT3 <- G$IDH2 <- NULL
  G$CEBPA_mono <- d$CEBPA == 1; G$CEBPA_bi <- d$CEBPA == 2
  G$FLT3_ITD <- d$FLT3_ITD != 0; G$FLT3_TKD <- d$FLT3_TKD != 0; G$FLT3_other <- d$FLT3_other != 0
  G$IDH2_p172 <- hit("IDH2", "172"); G$IDH2_p140 <- hit("IDH2", "140"); G$NPM1 <- d$NPM1

  ## cytogenetic lesions, clinical variables
  C <- d[, grep("^(t_)|(inv)|(abn)|(plus)|(minus)|(mono)|(complex)", names(d))]
  O <- data.frame(Trial_HD98A = d$Study == "AMLHD98A", Trial_HD98B = d$Study == "AMLHD98B", CytoMissing = is.na(d$t_15_17), ATRA = d$ATRA_arm, VPA = d$VPA,
                  Male = d$gender == 1, Splenomegaly = d$Splenomegaly, oAML = d$TypeAML == "oAML", sAML = d$TypeAML == "sAML", tAML = d$TypeAML == "tAML")
  N <- data.frame(Age = d$AOD, ECOG = d$Performance_ECOG, BM_blasts = d$BM_Blasts, PB_blasts = d$PB_Blasts, logWBC = log(d$wbc), logLDH = log(d$LDH),
                  Hb = d$HB, logPlatelets = log(d$platelet))
  num <- function(z) as.data.frame(lapply(z, as.numeric), check.names = FALSE); G <- num(G)
  A <- assemble_covariates(N, num(O), num(C), G, min_n, products, list("NPM1:FLT3_ITD:DNMT3A" = G$NPM1 * G$FLT3_ITD * G$DNMT3A))
  complete <- complete.cases(d[, c("Performance_ECOG", "BM_Blasts", "PB_Blasts", "wbc", "LDH", "HB", "platelet", "Splenomegaly", "complex", "CEBPA")])
  c(A, list(Y = d$OS / 365.25, d = d$Status, complete = complete))
}
