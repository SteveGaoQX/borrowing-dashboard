# case-weighted-power-priors

R programs used for Biometrics manuscript "Case Weighted Power Priors for Hybrid Control 
Analyses with Time-to-Event Data".

==== R Programs

The following programs can be used to reproduce the simulation results for the case study 
application in the paper. The file 02-full-sims.R runs the main simulation code. 
Version 4.1.0 of the R Software was used when writting these programs.

01A-config-design-matrix.R - sets simulation arguments

01B-config-output-containers.R - sets containers for simulation output

02-full-sims.R  - runs main simulation code

02A-data-gen.R - runs data generation code

02A1-fit-initial-models.R - runs initial model fit

02B-commensurate-prior.R - calls commensurate prior STAN files

The R programs above make use of the following STAN files which are described briefly:

com_a0.stan - STAN code for case weighted commensurate prior

com_a0 - STAN model file for case weighted commensurate prior (executable)

com_cauchy.stan  - STAN code for commensurate prior

com_cauchy - STAN model file for commensurate prior (executable)

batch.sh - batch submits all jobs (i.e. sbatch batch.sh)

==== Data File

The data file is called from within 01-config.R which sets the simulation arguments

args_model.RData - contains covariates and predictor variables from Flatiron

====== Parallel Execution of Programs

Program 02-full-sims.R is designed to be run as array jobs on a computing cluster to 
perform simulation studies over a grid of design inputs in parallel fashion. For example, 
the authors use the following array script for a SLURM scheduler on a computing cluster.
See batch.sh within [root]/code, which batch submits all jobs (i.e. sbatch batch.sh).

############ Begin Script #########

#!/bin/bash

#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 47:59:59
#SBATCH --mem=1g
#SBATCH --output=../slurm/%a.slurm
#SBATCH --error=../error/%a.err
#SBATCH --array=1-2400

## add R module
module add r/4.1.0

## run R command
R CMD BATCH "--no-save --args $SLURM_ARRAY_TASK_ID" 02-full-sims.R ../logs/log$SLURM_ARRAY_TASK_ID.Rout

############ End Script #########

==== Directory Structure

The following directory structure is assumed for the tools (as written) and a brief 
description of the contents of folders is given:

[root]/code --> R programs and data file

[root]/error --> ERR files for produced by SLURM scheduler

[root]/logs --> LOG files for produced by SLURM scheduler

[root]/output --> CSV files produced from 02-full-sims.R

[root]/rpkgs --> local installations of supporting R packages used in 02-full-sims.R

[root]/slurm --> SLURM script files produced by SLURM scheduler

