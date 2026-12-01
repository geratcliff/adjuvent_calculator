# ---- Settings come from Runall.R (nothing to edit in this file) ----------------------------------
needed <- c("base_dfs", "base_os", "vdd_mult", "bel_vdd_mult", "cea_results_file")
not_set <- needed[!vapply(needed, exists, logical(1))]
if (length(not_set)) stop("Set these in Runall.R before source('run_setup.R'): ", paste(not_set, collapse = ", "))

run_start     <- Sys.time()
dfs_anchor_in <- Sys.getenv("DFS_ANCHOR", base_dfs)
os_anchor_in  <- Sys.getenv("OS_ANCHOR",  base_os)
if (!dfs_anchor_in %in% c("litespark", "keynote")) stop("DFS anchor must be 'litespark' or 'keynote'")
if (!os_anchor_in  %in% c("keynote", "litespark")) stop("OS anchor must be 'keynote' or 'litespark'")

scenario_tag <- if (dfs_anchor_in == base_dfs && os_anchor_in == base_os) "" else
  paste0("dfs-", dfs_anchor_in, "_os-", os_anchor_in)

folder_name <- paste0(format(Sys.Date(), "%m-%d-%Y"), "_Results")
scenario_dir <- file.path(folder_name, "scenarios")          # scenario runs + stacked scenario outputs live here
output_dir  <- if (nzchar(scenario_tag)) file.path(folder_name, "scenarios", scenario_tag) else folder_name
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Called once in Runall.R right after params is built
apply_run_settings <- function(params) {
  params$dfs_anchor   <- dfs_anchor_in
  params$os_anchor    <- os_anchor_in
  params$vdd_mult     <- vdd_mult
  params$bel_vdd_mult <- bel_vdd_mult
  params
}
