# The authors' 02-full-sims.R as published, for one design cell: Rscript authors_cell.R <cell> <idx_n> <idx_a0_n> <out.rds>
# As in smoke_test.R: the supplement is copied to a temporary folder, 01A and 01B are sourced, then 02-full-sims.R runs
# from its `for(idx_outer in 1)` loop to the end (left out: `rm(list = ls())` and the block that loads packages from
# the authors' ../rpkgs). run_com = FALSE (no Stan).
suppressPackageStartupMessages({ library(survival); library(MASS); library(ks); library(hesim); library(pracma) })
args_ <- commandArgs(TRUE)
src <- normalizePath("../../code/supplement_2023-12-31"); out <- normalizePath(args_[4], mustWork = FALSE)
tmp <- tempfile("cwpp_"); dir.create(file.path(tmp, "code"), recursive = TRUE); dir.create(file.path(tmp, "output"))
invisible(file.copy(list.files(src, full.names = TRUE), file.path(tmp, "code")))
setwd(file.path(tmp, "code"))
L <- readLines("02-full-sims.R"); st <- grep("^for\\(idx_outer in 1\\)\\{", L)
stopifnot(length(st) == 1L, grepl("^rm\\(list = ls\\(\\)\\)", L[1]))
source("01A-config-design-matrix.R"); source("01B-config-output-containers.R")
idx_scale <- as.integer(args_[1]); idx_n <- as.integer(args_[2]); idx_a0_n <- as.integer(args_[3]); run_com <- FALSE
ptm <- proc.time()
invisible(capture.output(for (e in parse(text = L[st:length(L)])) eval(e, globalenv())))
saveRDS(list(o = outermost[1, ], a0_draws = a0.outer), out)
