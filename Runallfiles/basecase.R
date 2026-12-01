# Determine if running biomarker strategies --------------------------------------------------------------------
active_strategies = if (run_biomarker_strategies) {
  params$strategy_names
} else {
  Filter(function(z) all(strategy_keys(z) %in% names(strategies)), params$strategy_names)
}

#Run model --------------------------------------------------------------------
results = run_strategies(params, strategies, lt_M, keys = strategy_keys(active_strategies))

#Cost / QALY by strategy --------------------------------------------------------------------
total_results = summarise_strategies(results, params, active_strategies)
print(total_results, row.names = FALSE)

#ICERs --------------------------------------------------------------------
icer_in = total_results[total_results$Strategy %in% icer_strategies, ]
x = calculate_icers(icer_in$Cost, icer_in$Utility, icer_in$Strategy)

#Traces, one long table with named states --------------------------------------------------------------------
trace_all = bind_rows(lapply(names(results), function(k) {
  tr = results[[k]]$trace
  names(tr)[-1] = params$statenames
  data.frame(run = k, tr)
}))

#Save --------------------------------------------------------------------
saveRDS(results,  file.path(output_dir, "basecase_results.RDS"))
write_csv(total_results, file.path(output_dir, "basecase_summary.csv"))
write_csv(as.data.frame(x), file.path(output_dir, "basecase_icers.csv"))
write_csv(trace_all,     file.path(output_dir, "basecase_trace.csv"))
