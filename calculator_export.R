#----------------------------------------------------------------------------------------------------------------
# calculator_export.R
# Optional add-on: one line in Runall.R, right after source("basecase.R").
# Saves the calibrated base case (params, the three reference strategies with their p_prog and v_dd,
# SMR-adjusted life table) that the Shiny calculator runs on, and copies the model engine next to it,
# so the calculator/ folder is self-contained (runs locally or deploys as is).
# The calculator always reflects the last Runall.R run that exported.
#----------------------------------------------------------------------------------------------------------------

calc_dir <- "calculator"
if (!dir.exists(calc_dir)) dir.create(calc_dir)

calc_base <- list(
  params       = params,
  strategies   = strategies[c("pembro", "belzutifan", "nothing")],
  lt_M         = lt_M,
  base_results = total_results,
  info = list(
    dfs_anchor     = params$dfs_anchor,
    os_anchor      = params$os_anchor,
    smr_bg         = params$smr_bg,
    v_dd           = p_pp,
    exported       = format(Sys.time(), "%Y-%m-%d %H:%M"),
    results_folder = output_dir,
    run_note       = if (exists("run_note")) run_note else ""
  )
)

saveRDS(calc_base, file.path(calc_dir, "calc_base.rds"))
saveRDS(calc_base, file.path(output_dir, "calc_base.rds"))      # copy kept with this run's results
file.copy(c("biomarker.cpp", "Runallfiles/run_functions.R"), calc_dir, overwrite = TRUE)

cat("Calculator base case saved to", file.path(calc_dir, "calc_base.rds"),
    "| run with shiny::runApp() from the project folder\n")
