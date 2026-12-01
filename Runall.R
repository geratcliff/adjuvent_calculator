#----------------------------------------------------------------------------------------------------------------
# Clear Environment
#----------------------------------------------------------------------------------------------------------------
rm(list = ls())
#----------------------------------------------------------------------------------------------------------------
# Packages
#----------------------------------------------------------------------------------------------------------------
library(readr)      # for read_csv in deathtableqtr
library(dplyr)      # for mutate, filter, bind_rows in strategyVars.R and plots
library(tidyr)      # for pivot_longer in trace / curve plots
library(stringr)    # for str_sub in strategy names
library(tictoc)     # for tic/toc runtime tracking
library(dampack)    # for calculate_icers, CEAC
library(ggplot2)    # for all plots and ggsave
library(Rcpp)       # for sourceCpp
tic()

#----------------------------------------------------------------------------------------------------------------
# Run Settings
#----------------------------------------------------------------------------------------------------------------

# Base case
base_dfs         <- "litespark"            # DFS anchor: "litespark" | "keynote"
base_os          <- "keynote"              # OS anchor:  "keynote"   | "litespark"

# Sensitivity on post-progression death (1 = no change)
vdd_mult         <- 1                      # scales v_dd for all arms
bel_vdd_mult     <- 1                      # scales belzutifan v_dd only

#Threshold Analysis
run_threshold_prog = TRUE
thr_mult_range = c(0.25, 4)
thr_n = 41
thr_strategies = c("Pembro", "Belzutifan", "Nothing")
run_threshold_2way = TRUE
thr2_mode          = "treat"         # "treat" = treatment HR vs Nothing; "bel_add" = belzutifan HR vs pembro
thr2_mult_range    = c(0.25, 4)      # multiplier on untreated recurrence hazard
thr2_n_mult        = 100
thr2_hr_range      = c(0.4, 1.0)     # y-axis HR range
thr2_n_hr          = 100

run_threshold_psa     = TRUE
tpsa_n                = 300           # PSA draws to use (taken from psa_draws.csv)
tpsa_risk_range       = c(0.10, 0.80) # untreated 5-yr recurrence risk
tpsa_n_risk           = 15
tpsa_resume           = TRUE
tpsa_checkpoint_every = 25

# Scenarios and run notes
run_mode <- "basecase"                     # base case only -> <date>_Results/
#run_mode <- "scenarios"                  # base case + the other DFS x OS cells -> <date>_Results/scenarios/

run_anchor_scenarios <- (run_mode == "scenarios")
cea_results_file <- "basecase_icers.csv"   # CEA table stacked across scenarios
run_note         <- ""                     # optional: why you're running this (goes in run_info.txt)

source("Runallfiles/run_setup.R")                      # builds the output folder; reads the settings above
tic()

#----------------------------------------------------------------------------------------------------------------
# Set Graphic information
#----------------------------------------------------------------------------------------------------------------
strategy_colors <- c(
  "Nothing"    = "#4A7EBB",
  "Pembro"     = "#E69F00",
  "Belzutifan" = "#780606"
  # Biomarker_Pembro / Biomarker_Belzutifan: add when those arms are back in the plots
)

strat_labels <- c(Nothing = "Placebo", Pembro = "Pembrolizumab", Belzutifan = "Pembrolizumab + belzutifan")

dfs_cols <- c(Placebo = strategy_colors[["Nothing"]],
              Pembrolizumab = strategy_colors[["Pembro"]],
              `Pembrolizumab + belzutifan` = strategy_colors[["Belzutifan"]])

dfs_shapes <- c(`KEYNOTE-564` = 17, `LITESPARK-022` = 15)

#----------------------------------------------------------------------------------------------------------------
# Source C++ file
#----------------------------------------------------------------------------------------------------------------
Rcpp::sourceCpp("biomarker.cpp")

#----------------------------------------------------------------------------------------------------------------
# Load Variables and formulas
#----------------------------------------------------------------------------------------------------------------

# Overall data points
i.seed = 1200
options(digits=5)
WTP = 100000

#Set Variables (also sources dfs_helpers.R and runs calc_disease_death)
source("Runallfiles/strategyVars.R")
lt_M = deathtableqtr(params$age.i, params$smr_bg, params$smr_bg_years)

#Apply anchors and sensitivity multipliers from run_setup.R
params <- apply_run_settings(params)
params_sens <- params #Save params before calibration for sensitivity analysis

#----------------------------------------------------------------------------------------------------------------
# Model Run Functions (used by basecase, cost attribution, scenarios and PSA)
# biomark_cats, create_vectors, strategy_keys, run_strategies,summarise_strategies
#----------------------------------------------------------------------------------------------------------------
source("Runallfiles/run_functions.R")

#----------------------------------------------------------------------------------------------------------------
# Build Progression Curves
#Saves to file: dfs_curves.rds
#----------------------------------------------------------------------------------------------------------------
source("Runallfiles/df_helpers.R")

#Pull digitized file for the selected anchor study
dfs_rds   <- paste0("dfs_curves_", params$dfs_anchor, ".rds")
refit_dfs = FALSE

#Verify the files for the selected anchor study are avaliable in the digitized plots file
#Files are the digitized points [Anthropic Opus 5.5] from the trial
if (refit_dfs || !file.exists(dfs_rds)) {
  dfs_files <- if (params$dfs_anchor == "litespark") {
    c("ls_dfs_pembro_bel.csv", "ls_dfs_pembro_placebo.csv")
  } else {
    c("k564_dfs_pembro.csv", "k564_dfs_placebo.csv")
  }
  found <- file.exists(dfs_files) | file.exists(file.path("Runallfiles/digitizedplots", dfs_files))
  if (!all(found)) stop("Missing DFS files: ", paste(dfs_files[!found], collapse = ", "))
  source("Runallfiles/dfs_curves.R", local = new.env())
}

#Run the Curves code
dfs_curves = readRDS(dfs_rds)

#Create vectors for progresion
prog_vecs  = build_prog_vectors(dfs_curves, params, lt_M)
plot_dfs_fit(dfs_curves, save_dir = output_dir)      # saves dfs_fit_<anchor>.png to the run folder


cat("DFS anchor:", prog_vecs$anchor, "\n")
if (!is.na(prog_vecs$gap))
  cat("Belzutifan DFS gap held after month", params$dfs_gap_month, ":",
      round(100 * prog_vecs$gap, 1), "points\n")

#Strategy parameter lists (11 sub-runs)
strategies = set_strategies(pembro, bel, placebo, fiveyr_prog, prog_vecs)


#----------------------------------------------------------------------------------------------------------------
# Calculate per-cycle post-progression death probability
#Saves to file: dfs_curves.rds
#----------------------------------------------------------------------------------------------------------------

#Verify that inputs exist in folder
#Files are the digitized points [Anthropic Opus 5.5] from the trial
os_files <- file.path("Runallfiles/digitizedplots", c("k564_os_placebo.csv", "k564_os_pembro.csv",
                                          "ls022_os_pembro_bel.csv", "ls022_os_pembro_placebo.csv"))
if (!all(file.exists(os_files))) {
  stop("Missing files for post-progression death: ",
       paste(os_files[!file.exists(os_files)], collapse = ", "))
}

#Optional plot
plot_os_calibration = TRUE

#Run the analysis
source("Runallfiles/os_calibration.R")

#----------------------------------------------------------------------------------------------------------------
# Verify Inputs
# Saved to Folder: param_table.csv, inputs_by_cycle.csv
#----------------------------------------------------------------------------------------------------------------
# All scalar inputs, one row each
param_table <- bind_rows(
  flatten_scalars(params,      "params"),
  flatten_scalars(pembro,      "pembro"),
  flatten_scalars(bel,         "bel"),
  flatten_scalars(placebo,     "placebo"),
  flatten_scalars(fiveyr_prog, "fiveyr_prog")
)
write_csv(param_table, file.path(output_dir, "param_table.csv"))

# Time-varying inputs, one row per cycle
inputs_by_cycle <- data.frame(
  cycle          = 0:(params$cycles - 1),
  month          = 0:(params$cycles - 1) * 12 / params$time_adjust,
  p_prog_pembro  = pad(prog_vecs$pembro),
  p_prog_bel     = pad(prog_vecs$belzutifan),
  p_prog_nothing = pad(prog_vecs$nothing),
  v_dd_pembro    = pad(strategies$pembro$v_dd),
  v_dd_placebo   = pad(strategies$nothing$v_dd),
  p_die_bg       = pad(lt_M$p_die)
)
write_csv(inputs_by_cycle, file.path(output_dir, "inputs_by_cycle.csv"))

#----------------------------------------------------------------------------------------------------------------
# Run basecase CEA
# Saved to Folder: basecase_results.RDS, basecase_summary.csv, basecase_icers.csv, basecase_trace.csv
#----------------------------------------------------------------------------------------------------------------
run_biomarker_strategies = FALSE                              # FALSE skips the 8 biomarker sub-runs
icer_strategies = c("Pembro", "Belzutifan", "Nothing")       # biomarker arms still on scalar p_prog

source("Runallfiles/basecase.R")

print(x)

source("calculator_export.R")   # optional: base case for the Shiny calculator
#
# #----------------------------------------------------------------------------------------------------------------
# # Run Progression Threshold Analysis
# # Saved to Folder: basecase_results.RDS, basecase_summary.csv, basecase_icers.csv, basecase_trace.csv
# #----------------------------------------------------------------------------------------------------------------
#
# if (run_threshold_prog) source("Runallfiles/threshold_prog.R")
# if (run_threshold_2way) source("Runallfiles/threshold_2way.R")
#
# #----------------------------------------------------------------------------------------------------------------
# # Create Plot for DFS compared to trials
# # Saved to Folder:dfs_comparison.png
# #----------------------------------------------------------------------------------------------------------------
# source("dfs_plot.R")
#
# #----------------------------------------------------------------------------------------------------------------
# # RUN OWSA
# # Saved to Folder:
# #----------------------------------------------------------------------------------------------------------------
#
# owsa_file = "owsa_values.csv"
# owsa_nsamp = 100
# source("owsa_linked.R")
#
# #----------------------------------------------------------------
# # RUN TWSA
# # Saved to Folder: twsa/
# #----------------------------------------------------------------
# # twsa_file  <- "owsa_values.csv"
# # twsa_nsamp <- 100      # per axis -> 400 runs per pair
# #
# # twsa_pairs <- list(
# #   c("pembro.c_pembro",    "params.hr_keynote"),      # pembro price vs its DFS benefit
# #   c("bel.c_bel",          "params.hr_keynote")     # bel price vs the DFS gap to untreated
# # )
#
# # source("twsa_linked.R")
#
# #----------------------------------------------------------------------------------------------------------------
# # RUN PSA, CEAC, Time-Horizon Optimal Strategy
# # Saved to Folder:
# #----------------------------------------------------------------------------------------------------------------
# psa_file             <- "owsa_values.csv"   # same CSV as OWSA, plus a dist column
# n_psa                <- 10000                 # each iteration recalibrates OS; time this first
# psa_seed             <- 2026
# psa_dfs_draws        <- TRUE                # joint draws of DFS curve parameters
# psa_wtp              <- seq(0, 300000, by = 10000)
# psa_resume           <- TRUE
# psa_checkpoint_every <- 25
# source("psa_linked.R")
#
# if (run_threshold_psa) source("threshold_psa.R")
#
# #----------------------------------------------------------------------------------------------------------------
# # Anchor Scenarios (LS DFS + LS OS, LS DFS + KN OS**, KN DFS + LS OS, KN DFS + KN OS)
# # Saved to Folder:cea_by_anchor.csv
# #----------------------------------------------------------------------------------------------------------------
# source("scenarioanalysis.R")    # only runs if run_anchor_scenarios = TRUE
# source("scenario_state_plot.R")
#
#
# #----------------------------------------------------------------------------------------------------------------
# # Create WrapUp text file with run information
# # Saved to Folder:run_info.txt
# #----------------------------------------------------------------------------------------------------------------
# source("run_wrapup.R")
#
# toc()
