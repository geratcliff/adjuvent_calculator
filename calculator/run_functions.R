# All scalar inputs, one row each
flatten_scalars <- function(lst, block) {
  keep <- vapply(lst, function(x) is.atomic(x) && length(x) == 1, logical(1))
  data.frame(block = block, parameter = names(lst)[keep],
             value = vapply(lst[keep], as.character, character(1)), row.names = NULL)
}


pad <- function(v) { length(v) <- params$cycles; v }

# Biomarker population split (TP/FN/FP/TN counts)
biomark_cats = function(parameters){
  return(list(
    TruePos  = parameters$prev_biomarker * parameters$sens * parameters$pop,
    FalseNeg = parameters$prev_biomarker * (1 - parameters$sens) * parameters$pop,
    FalsePos = (1 - parameters$prev_biomarker) * (1 - parameters$spec) * parameters$pop,
    TrueNeg  = (1 - parameters$prev_biomarker) * parameters$spec * parameters$pop
  ))
}

# Start state, state costs and state utilities for one sub-run
create_vectors = function(parameters){
  temp_init_state <- rep(0, parameters$n_healthstates)
  names(temp_init_state) <- parameters$statenames

  # Scalar-p_prog strategies (biomarker arms) keep the existing start-in-prog share;
  # vector-p_prog strategies (fitted DFS curves) start 100% disease-free, since S(0) = 1
  p0 <- if (length(parameters$p_prog) > 1) 0 else parameters$p_prog

  if ("p_cTox" %in% names(parameters)) {
    temp_init_state["prog"]  = p0
    temp_init_state["treat"] = 1 - p0
  } else {
    temp_init_state["prog"]    = p0
    temp_init_state["no_prog"] = 1 - p0
  }
  parameters$init_state = temp_init_state


  parameters$state_costs = c(
    ifelse("c_trt" %in% names(parameters), parameters$c_trt, 0),#treat
    parameters$c_surv, #no_prog
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt1
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt2
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt3
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt4
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt5
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt6
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt7
    ifelse("c_prog_trt" %in% names(parameters), parameters$c_prog_trt, 0), #prog_trt8
    parameters$c_prog, #prog
    ifelse("c_cTox" %in% names(parameters), parameters$c_surv + parameters$c_cTox, 0), #no_prog_ctox
    ifelse("c_cTox" %in% names(parameters), parameters$c_prog + parameters$c_cTox, 0), #prog_ctox
    0,                                            # disease death
    0)                                            # all-cause death

  parameters$state_utilities <- c(
    parameters$u_itreat, #treat
    parameters$u_surv, #no_prog
    parameters$u_prog, #prog
    parameters$u_prog, #prog_trt1
    parameters$u_prog, #prog_trt2
    parameters$u_prog, #prog_trt3
    parameters$u_prog, #prog_trt4
    parameters$u_prog, #prog_trt5
    parameters$u_prog, #prog_trt6
    parameters$u_prog, #prog_trt7
    parameters$u_prog, #prog_trt8
    ifelse("u_cTox" %in% names(parameters), parameters$u_cTox, 1), #no_prog_ctox
    ifelse("u_cTox" %in% names(parameters), parameters$u_cTox * parameters$u_prog, 1), #prog_ctox
    0,                                            # disease death
    0)                                            # all-cause death

  return(parameters)
}

# Sub-run keys in `strategies` for a set of strategy names
strategy_keys <- function(strategy_names) {
  unlist(lapply(strategy_names, function(z) {
    if (grepl("^Biomarker", z)) {
      sfx <- if (grepl("Pembro", z)) "pem" else "bel"
      paste0("bio_", c("tp", "fn", "fp", "tn"), "_", sfx)
    } else {
      tolower(z)  # pembro, belzutifan, nothing
    }
  }))
}

# Run markov() for each sub-run
run_strategies <- function(params, strategies, lt_M, keys = names(strategies)) {
  out <- setNames(vector("list", length(keys)), keys)
  for (x in keys) {
    vec <- create_vectors(c(params, strategies[[x]]))
    out[[x]] <- tryCatch(markov(vec, lt_M),
                         error = function(e) stop("markov() failed for '", x, "': ",
                                                  conditionMessage(e), call. = FALSE))
  }
  out
}

# One cost / QALY row per strategy; biomarker arms weighted by TP/FN/FP/TN share of pop
summarise_strategies <- function(results, params, strategy_names) {
  pops <- biomark_cats(params)
  w <- c(pops$TruePos, pops$FalseNeg, pops$FalsePos, pops$TrueNeg) / params$pop
  bind_rows(lapply(strategy_names, function(z) {
    keys <- strategy_keys(z)
    miss <- setdiff(keys, names(results))
    if (length(miss)) stop(z, ": missing sub-runs ", paste(miss, collapse = ", "))
    cost <- vapply(results[keys], function(r) r$total_cost,    numeric(1))
    qaly <- vapply(results[keys], function(r) r$total_utility, numeric(1))
    if (length(keys) > 1) { cost <- sum(cost * w); qaly <- sum(qaly * w) }
    data.frame(Strategy = z, Cost = as.numeric(cost), Utility = as.numeric(qaly))
  }))
}
