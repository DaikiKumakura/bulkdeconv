# Edge-case inputs: genes that are zero in every sample, most genes missing,
# one sample, and duplicated samples. A method either returns scores for
# every sample or stops with an error that says why. Scores are finite, except
# that a cell type that cannot be scored is a whole column of NA announced by a
# warning; NaN and Inf never appear.

ext <- function(method, filename) system.file("extdata", method, filename, package = "bulkdeconv", mustWork = TRUE)
run_native <- function(fn, ...) {
  f <- bulkdeconv:::bd_native[[fn]]
  environment(f) <- list2env(bulkdeconv:::bd_native, parent = globalenv())
  f(...)
}

test_that("danaher gives NA for cell types without markers and says so", {
  mk <- readRDS(ext("danaher", "markers.rds"))
  genes <- unique(c(unlist(mk), sprintf("GENE%03d", 1:50)))
  set.seed(1)
  X <- matrix(stats::rlnorm(length(genes) * 3, 2, 1), length(genes), 3,
              dimnames = list(genes, paste0("S", 1:3)))
  full <- run_native("danaher_fit", X, mk)
  expect_identical(colnames(full), names(mk))
  drop <- mk[[1]]
  expect_warning(part <- run_native("danaher_fit", X[setdiff(genes, drop), ], mk),
                 paste0("no markers found for: ", names(mk)[1], "; their scores are NA"))
  expect_identical(colnames(part), names(mk))
  expect_true(all(is.na(part[, 1])) && !any(is.nan(part[, 1])))
  expect_equal(part[, -1], full[, -1])
  expect_error(run_native("danaher_fit", X[sprintf("GENE%03d", 1:50), ], mk), "no Danaher marker gene")
})

test_that("imsig gives NA for cell types without correlated genes and says so", {
  sig <- readRDS(ext("imsig", "sig.rds"))
  genes <- unique(c(as.character(sig$gene), sprintf("GENE%03d", 1:50)))
  set.seed(2)
  # genes of a cell type share a factor, so they correlate within the type
  f <- matrix(stats::rnorm(nlevels(sig$cell) * 8), nlevels(sig$cell), 8,
              dimnames = list(levels(sig$cell), NULL))
  X <- matrix(stats::rlnorm(length(genes) * 8, 2, 0.3), length(genes), 8,
              dimnames = list(genes, paste0("S", 1:8)))
  idx <- match(as.character(sig$gene), genes)
  X[idx, ] <- exp(2 + f[as.character(sig$cell), ] + matrix(stats::rnorm(length(idx) * 8, 0, 0.2), length(idx)))
  full <- run_native("imsig_fit", X, sig)
  expect_identical(colnames(full), levels(sig$cell))
  # remove all genes of one cell type
  gone <- levels(sig$cell)[1]
  keep <- setdiff(genes, as.character(sig$gene[sig$cell == gone]))
  expect_warning(part <- run_native("imsig_fit", X[keep, ], sig),
                 paste0("no correlated genes found for: ", gone, "; their scores are NA"))
  expect_identical(colnames(part), levels(sig$cell))
  expect_true(all(is.na(part[, gone])) && !any(is.nan(part[, gone])))
  expect_true(all(is.finite(part[, setdiff(colnames(part), gone)])))
})

test_that("base stops with a clear message for samples equal to the run median", {
  skip_on_cran()
  g <- readRDS(test_path("fixtures", "native-golden.rds"))$base
  comp <- readRDS(ext("base", "compendium.rds"))
  map <- utils::read.table(ext("base", "cell_correspondance.txt"), sep = "\t", header = TRUE)
  X <- g$X[, c(1, 1, 2)]
  colnames(X) <- c("A", "A_copy", "B")
  expect_error(run_native("base_scores", X, comp, map, perm = 2L),
               "identical to the median of the run: A, A_copy")
})

test_that("built-in methods give finite scores or a clear error on edge-case inputs", {
  skip_on_cran()
  reg <- utils::read.csv(system.file("registry", "methods.csv", package = "bulkdeconv"),
                         stringsAsFactors = FALSE)
  native <- reg[reg$engine == "native" & reg$status %in% c("ready", "conditional") &
                  reg$method != "base", ]  # base: dedicated test above (slow)
  g <- readRDS(test_path("fixtures", "native-golden.rds"))
  genes <- list(
    human = unique(unlist(lapply(g[c("imsig", "quantiseq", "consensus_tme", "xcell", "mcp_counter",
                                     "estimate", "spatialdecon", "immucellai2", "abis", "timer")],
                                 function(x) rownames(x$X)))),
    mouse = unique(unlist(lapply(g[c("mmcp_counter", "immucellai_mouse", "seqimmucc", "base")],
                                 function(x) rownames(x$X))))
  )
  opts <- list(timer = list(cancer_type = "LUAD"))
  for (sp in c("human", "mouse")) {
    set.seed(3)
    base <- matrix(stats::rlnorm(length(genes[[sp]]) * 6, 2, 1.2), length(genes[[sp]]), 6,
                   dimnames = list(genes[[sp]], paste0("S", 1:6)))
    base <- t(t(base) / colSums(base)) * 1e6
    zero <- base
    zero[sample(nrow(base), round(0.1 * nrow(base))), ] <- 0
    few <- base[sample(nrow(base), round(0.3 * nrow(base))), ]
    twin <- base[, c(1, 1, 2)]
    colnames(twin) <- c("S1", "S1_copy", "S2")
    cases <- list(zero_genes = zero, few_genes = few, one_sample = base[, 1, drop = FALSE],
                  duplicated_sample = twin)
    for (m in native$method[grepl(sp, native$species)]) for (cn in names(cases)) {
      x <- cases[[cn]]
      expr <- if (m == "seqimmucc") "count" else "tpm"
      if (expr == "count") x <- round(x)
      warns <- character()
      r <- tryCatch(withCallingHandlers(do.call(bulkdeconv, c(list(x, expr, sp, m), opts[[m]])),
                                        warning = function(w) {
                                          warns <<- c(warns, conditionMessage(w))
                                          invokeRestart("muffleWarning")
                                        }),
                    error = function(e) e)
      label <- paste(sp, m, cn)
      if (inherits(r, "error")) {
        # errors must name the cause, not fail inside base R
        expect_match(conditionMessage(r), "need|genes|sample|only|cannot|no ", label = label)
        expect_no_match(conditionMessage(r), "subscript|dimensions|non-conformable|argument of length",
                        label = label)
      } else {
        s <- as.matrix(r$score)
        expect_identical(rownames(s), colnames(x), label = label)
        expect_false(any(is.nan(s) | is.infinite(s)), label = label)
        na_cols <- colnames(s)[colSums(is.na(s)) > 0]
        # NA only as whole columns, each named in a warning
        expect_true(all(colSums(is.na(s[, na_cols, drop = FALSE])) == nrow(s)), label = label)
        for (cl in na_cols) expect_true(any(grepl(cl, warns, fixed = TRUE)), label = paste(label, cl))
      }
    }
  }
})
