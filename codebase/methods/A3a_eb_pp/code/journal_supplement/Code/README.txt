

## Power Priors Based on Multiple Historical Studiesfor Binary Outcomes ##

Isaac Gravestock* and Leonhard Held

*is primarily responsible for writing this code. 

 

The results in this paper were generated with R. 
A package implementing the methods described in the paper is included,
which should be installed before attempting to run the code.

 * StudyPrior.tar.gz


# Examples ---------------------------------------------------------------

This directory contains code for the figures and table in sections 2 and 3.
This files are self-contained and can be run independently of each other.

 * Examples/Section_2.R 
 * Examples/Section_3.R


# Simulation --------------------------------------------------------

This directory contains the code for the simulation study in section 4.
It is very computationally intensive, taking over 48 hours to run on a
32 core machine. The intermediate results are given in a separated
directory. These can be copied into data/ to produce the plots.

1. The simulation itself

 * Simulation/Simulation_1.R   
 * Simulation/Simulation_2.R 

These run the simulation and generate 1000 output files in the Rand-5 and
Rand-75 directories.
 
2. Process and combine results

 * Simulation/Process_Results_1.R
 * Simulation/Process_Results_1.R

These average the results of the 1000 simulation runs and save the results 
into the data/ directory. Previously generated results are also included.

3. Plots
 
 * Simulation/Plots.R

This is the code to generate figures 5-7. It requires the results to be in
the data/ directory. To use the intermediate data, the files should be copied
there.


The simulation was run on the following system:

R version 3.4.4 (2018-03-15)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: Ubuntu 14.04.5 LTS

Matrix products: default
BLAS: /usr/lib/libblas/libblas.so.3.0
LAPACK: /usr/lib/lapack/liblapack.so.3.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
 [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
 [9] LC_ADDRESS=C               LC_TELEPHONE=C
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C

attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods
[8] base

other attached packages:
[1] StudyPrior_0.0.15 cubature_1.3-11   INLA_17.06.20     Matrix_1.2-14
[5] sp_1.2-7          foreach_1.4.4

loaded via a namespace (and not attached):
 [1] VGAM_1.0-5       compiler_3.4.4   Rcpp_0.12.16     mvtnorm_1.0-7
 [5] splines_3.4.4    codetools_0.2-15 grid_3.4.4       iterators_1.0.9
 [9] stats4_3.4.4     lattice_0.20-35

