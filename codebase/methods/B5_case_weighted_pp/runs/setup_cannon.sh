#!/bin/bash
# Packages for B5 runs on Cannon (R 4.5.1): installs ks, hesim, pracma into $HOME/apps/R/4.5.1 if missing.
#   bash setup_cannon.sh      (hesim compiles C++, a few minutes)
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
Rscript -e 'p <- c("ks", "hesim", "pracma", "jsonlite"); m <- p[!vapply(p, requireNamespace, TRUE, quietly = TRUE)];
  if (length(m)) install.packages(m, lib = Sys.getenv("R_LIBS_USER"), repos = "https://cloud.r-project.org", Ncpus = 4);
  for (x in p) cat(x, format(packageVersion(x)), "\n")'
