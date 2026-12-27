## Functions shared by the run.R scripts: arguments, compiled code, parallel simulation with restart, comparison with the stored results.
##
## Usage of every run.R:   Rscript run.R [cores=2] [sets=N] [...]
##   cores: number of processes (on Windows always 1);  sets: only the first N data sets of every setting (a quick check);  default: all data sets of the paper.
## Results go to results_new/; an interrupted run continues where it stopped (results_new/parts/).  Then:  python3 make.py results_new
local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", grep("^--file=", a, value = TRUE)[1]); f <- gsub("~+~", " ", f, fixed = TRUE)
  HERE <<- dirname(normalizePath(f)); CODE <<- normalizePath(file.path(HERE, "..", "code")); NEW <<- file.path(HERE, "results_new"); OLD <<- file.path(HERE, "results")
  dir.create(file.path(NEW, "parts"), FALSE, TRUE)
  a <- commandArgs(TRUE); kv <- strsplit(a, "=", fixed = TRUE); if (any(lengths(kv) != 2)) stop("arguments have the form name=value, for example cores=4 sets=10")
  ARG <<- setNames(lapply(kv, `[`, 2), vapply(kv, `[`, "", 1))
  CORES <<- if (is.null(ARG$cores)) 2L else as.integer(ARG$cores); if (.Platform$OS.type == "windows") CORES <<- 1L
  SETS <<- if (is.null(ARG$sets)) Inf else as.integer(ARG$sets)
})
skip <- function(what) !is.null(ARG$skip) && what %in% strsplit(ARG$skip, ",")[[1]]

## macOS: the default SDK can be newer than the linker; the newest installed SDK with which a small program links is used
set_sdk <- function() {
  if (Sys.info()[["sysname"]] != "Darwin" || nzchar(Sys.getenv("REPRO_SDK_CHECKED"))) return(invisible())
  links <- function(sdk) { if (nzchar(sdk)) Sys.setenv(SDKROOT = sdk) else Sys.unsetenv("SDKROOT"); d <- tempfile(); dir.create(d); f <- file.path(d, "a.c"); writeLines("int a(void) { return 1; }", f)
    system(paste("clang -dynamiclib -framework CoreFoundation -o", shQuote(file.path(d, "a.so")), shQuote(f), "> /dev/null 2>&1")) == 0 }
  s <- Sys.glob("/Library/Developer/CommandLineTools/SDKs/MacOSX[0-9]*.sdk")
  if (length(s)) s <- s[order(numeric_version(sub(".*MacOSX([0-9.]+)[.]sdk$", "\\1", s)), decreasing = TRUE)]
  for (k in c(Sys.getenv("SDKROOT"), s)) if (links(k)) { Sys.setenv(REPRO_SDK_CHECKED = "1"); return(invisible()) }
  Sys.unsetenv("SDKROOT"); stop("no working C compiler was found; install the command line tools with: xcode-select --install")
}
## compiles code/src/<name>.c if necessary and loads it
load_c <- function(name) {
  so <- file.path(CODE, "src", paste0(name, .Platform$dynlib.ext)); src <- file.path(CODE, "src", paste0(name, ".c"))
  if (!file.exists(so) || file.mtime(so) < file.mtime(src)) {
    set_sdk(); cat("compiling", basename(src), "\n"); r <- file.path(R.home("bin"), "R"); blas <- system2(r, c("CMD", "config", "BLAS_LIBS"), stdout = TRUE)
    fl <- if (Sys.info()[["sysname"]] == "Darwin") "" else system2(r, c("CMD", "config", "FLIBS"), stdout = TRUE)
    old <- setwd(file.path(CODE, "src")); on.exit(setwd(old)); Sys.setenv(PKG_LIBS = paste(blas, fl), PKG_CFLAGS = "-O3")
    if (system2(r, c("CMD", "SHLIB", basename(src)), stdout = FALSE) != 0) stop("the compilation of ", basename(src), " failed")
  }
  dyn.load(so)
}

bind <- function(a, b) { if (is.null(a)) return(b); a[setdiff(names(b), names(a))] <- NA; b[setdiff(names(a), names(b))] <- NA; rbind(a, b[names(a)]) }      # settings may have different columns
## one(k, r): named numeric vector with the results of data set r of setting k;  R: number of data sets of each setting.
## Returns a data frame with one row per data set.
simulate <- function(one, R, label, name = "sim", block = 25 * CORES) {
  t0 <- proc.time()[["elapsed"]]; out <- NULL
  for (k in seq_along(R)) {
    f <- file.path(NEW, "parts", sprintf("%s_%02d.rds", name, k)); x <- if (file.exists(f)) readRDS(f) else NULL
    todo <- setdiff(seq_len(min(R[k], SETS)), x$rep)
    for (b in split(todo, (seq_along(todo) - 1) %/% block)) {
      o <- if (CORES > 1) parallel::mclapply(b, function(r) one(k, r), mc.cores = CORES, mc.preschedule = FALSE) else lapply(b, function(r) one(k, r))
      bad <- vapply(o, function(v) inherits(v, "try-error") || is.null(v), NA); if (any(bad)) stop(label[k], ", data set ", b[which(bad)[1]], ": ", o[[which(bad)[1]]])
      x <- rbind(x, data.frame(setting = k, rep = b, do.call(rbind, o), check.names = FALSE)); saveRDS(x, f)
    }
    x <- x[x$rep <= min(R[k], SETS), ]; out <- bind(out, x[order(x$rep), ])
    cat(sprintf("%s: %d data sets, %.0f s\n", label[k], nrow(x), proc.time()[["elapsed"]] - t0))
  }
  rownames(out) <- NULL; out
}
save_csv <- function(x, file, ...) { write.csv(x, file.path(NEW, file), row.names = FALSE, ...); cat("written:", file.path("results_new", file), "\n") }
save_replicates <- function(x, name = "replicates.csv.gz") { h <- gzfile(file.path(NEW, name), "w"); write.csv(x, h, row.names = FALSE); close(h) }

## data set by data set comparison with the stored results of the paper (results/replicates.csv.gz)
compare_replicates <- function(x, tol = 1e-3, name = "replicates.csv.gz") {
  f <- file.path(OLD, name); if (!file.exists(f)) return(invisible()); s <- read.csv(f, check.names = FALSE); i <- match(paste(x$setting, x$rep), paste(s$setting, s$rep)); v <- setdiff(intersect(names(x), names(s)), c("setting", "rep"))
A <- as.matrix(x[v]) * 1; B <- as.matrix(s[i, v]) * 1; ok <- is.finite(A) & is.finite(B)
  D <- ok & abs(ifelse(ok, A - B, 0)) > tol * ifelse(ok, pmax(1, abs(B)), 1); bad <- rowSums(D) > 0
  cat(sprintf("\nComparison with the stored results: %d of %d data sets agree in all of %d quantities", sum(!bad), nrow(x), sum(colSums(ok) > 0)))
  if (any(bad)) cat("; differences in", paste(v[colSums(D) > 0], collapse = ", "))
  cat("\n"); invisible(bad)
}
## comparison of a csv file with the one of the paper
compare_csv <- function(name, by = NULL, ignore = character(0)) {
  a <- read.csv(file.path(NEW, name), check.names = FALSE); b <- read.csv(file.path(OLD, name), check.names = FALSE)
  if (!is.null(by)) { k <- function(x) do.call(paste, lapply(by, function(v) if (is.numeric(x[[v]])) format(round(x[[v]], 6), trim = TRUE) else x[[v]])); i <- match(k(a), k(b)); a <- a[!is.na(i), , drop = FALSE]; b <- b[i[!is.na(i)], , drop = FALSE] }
  if (nrow(a) != nrow(b)) { cat(name, ": different number of rows\n"); return(invisible()) }
  v <- setdiff(intersect(names(a), names(b)), ignore); num <- v[vapply(v, function(k) is.numeric(a[[k]]) && is.numeric(b[[k]]), NA)]; ch <- setdiff(v, num)
  d <- vapply(num, function(k) { x <- abs(a[[k]] - b[[k]]) / pmax(1, abs(b[[k]])); if (all(is.na(x))) 0 else max(x, na.rm = TRUE) }, 0)
  same <- vapply(ch, function(k) identical(as.character(a[[k]]), as.character(b[[k]])), NA)
  cat(sprintf("%s: %d rows; largest difference from the paper %.2g%s%s\n", name, nrow(a), max(c(d, 0)), if (length(d) && max(d) > 1e-9) paste0(" (", names(d)[which.max(d)], ")") else "", if (!all(same)) paste0("; different entries in ", paste(ch[!same], collapse = ", ")) else ""))
}
finish <- function() cat("\nNow:  python3 make.py results_new", if (is.finite(SETS)) "   (sets was given, so the table is computed from few data sets)", "\n")
