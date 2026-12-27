# Run the included source-level smoke and numerical checks without installing a package.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
method <- dirname(normalizePath(script))
exit <- system2(file.path(R.home("bin"), "Rscript"),
                c("--vanilla", shQuote(file.path(method,"runs","run.R")), "check"))
if (exit != 0) stop("A8b CPP source checks failed")
cat("A8b CPP source checks passed; paper reproduction remains unresolved.\n")
