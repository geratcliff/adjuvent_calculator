#----------------------------------------------------------------------------------------------------------------
# calc_functions.R
# Calculator engine: one new adjuvant strategy vs Pembro, Pembro + belzutifan and Nothing.
# The new strategy is a treated arm built on pembro's template; anything not set here is pembro's.
# Pure functions, so it can be scripted without the app (after sourceCpp + run_functions.R):
#   base <- load_calc_base("calc_base.rds")
#   inp  <- default_inputs(base); inp$hr_ref <- "nothing"; inp$hr <- 0.6; inp$c_trt <- 40000
#   res  <- run_calculator(inp, base, wtp = 100000); res$icers; res$price
#----------------------------------------------------------------------------------------------------------------

ref_keys   <- c(Pembro = "pembro", Belzutifan = "belzutifan", Nothing = "nothing")
tox_fields <- c("p_aTox_minor", "p_aTox_major", "c_aTox_minor", "c_aTox_major",
                "u_aTox_minor", "u_aTox_major", "p_cTox", "c_cTox", "u_cTox", "u_itreat")
text_fields <- c("name", "hr_ref", "vdd_ref")

# Same as strategyVars.R, with the p = 1 boundary clipped
linearize <- function(p, years){
  p <- min(p, 0.999)
  r <- (-log(1 - p) / years) * (3/12)
  1 - exp(-r)
}

# Same as df_helpers.R
apply_hr <- function(p_cycle, hr) 1 - exp(-(-log(1 - p_cycle)) * hr)

# One markov() run for one strategy list
run_arm <- function(strat, base) markov(create_vectors(c(base$params, strat)), base$lt_M)

# Load the exported base case and run the three reference strategies once ---------------------------------------
load_calc_base <- function(path = "calc_base.rds"){
  if (!file.exists(path))
    stop("No ", path, ": add source(\"calculator_export.R\") to Runall.R after basecase.R and run it first")
  base <- readRDS(path)
  base$ref <- lapply(ref_keys, function(k) run_arm(base$strategies[[k]], base))
  base
}

# Starting values: an existing arm's inputs -----------------------------------------------------------------------
# from = "pembro" reproduces the pembro arm exactly.
# from = "belzutifan" takes its cost, toxicity and v_dd, with DFS = pembro x hr_litespark. Under the
# LITESPARK DFS anchor this is not the modelled belzutifan curve (that one holds a constant gap after month 30).
# The HR is given vs placebo where the anchor allows it exactly: under the LITESPARK DFS anchor,
# placebo = pembro / hr_keynote, so pembro = placebo x hr_keynote. Under the KEYNOTE anchor placebo is
# fitted separately, so the HR is given vs pembro.
default_inputs <- function(base, from = c("pembro", "belzutifan")){
  from <- match.arg(from)
  s  <- base$strategies[[from]]
  p  <- base$params
  ls <- identical(base$info$dfs_anchor, "litespark")
  hr_pem <- if (from == "pembro") 1 else p$hr_litespark          # vs pembro
  c(list(
    name              = "New adjuvant drug",
    hr_ref            = if (ls) "nothing" else "pembro",
    hr                = if (ls) hr_pem * p$hr_keynote else hr_pem,
    vdd_ref           = from,
    c_trt             = s$c_trt,
    trt_cycles        = 4,
    p_discontinue_raw = s$p_discontinue_raw
  ), s[tox_fields])
}

# Input checks: returns a character vector of problems (empty = fine) --------------------------------------------
input_problems <- function(inp){
  num_fields <- setdiff(names(inp), text_fields)
  vals <- vapply(inp[num_fields], function(v) if (is.numeric(v) && length(v) == 1) v else NA_real_, numeric(1))
  if (anyNA(vals)) return("Fill in every input.")

  out <- character(0)
  unit <- c("p_discontinue_raw", "p_aTox_minor", "p_aTox_major", "p_cTox",
            "u_aTox_minor", "u_aTox_major", "u_cTox", "u_itreat")
  bad <- unit[vals[unit] < 0 | vals[unit] > 1]
  if (length(bad)) out <- c(out, paste("Must be between 0 and 1:", paste(bad, collapse = ", ")))
  if (vals[["p_aTox_minor"]] + vals[["p_aTox_major"]] > 1) out <- c(out, "Minor + major acute AE probabilities exceed 1.")
  if (vals[["hr"]] <= 0) out <- c(out, "Hazard ratio must be above 0.")
  if (vals[["trt_cycles"]] < 1 || vals[["trt_cycles"]] != round(vals[["trt_cycles"]]))
    out <- c(out, "Duration must be a whole number of cycles (1 or more).")
  if (any(vals[c("c_trt", "c_aTox_minor", "c_aTox_major", "c_cTox")] < 0)) out <- c(out, "Costs cannot be negative.")
  out
}

# Build the new strategy's parameter list ------------------------------------------------------------------------
build_new_strategy <- function(inp, base){
  s <- base$strategies$pembro                       # treated-arm template (pembro's c_surv, c_prog, u_surv, u_prog)
  s[tox_fields]       <- inp[tox_fields]
  s$c_trt             <- inp$c_trt
  s$p_discontinue_raw <- inp$p_discontinue_raw
  s$trt_end_cycle     <- as.integer(inp$trt_cycles) - 1L
  # Pembro: 0.233 over 0.75 years = the 3 cycles before the forced stop at cycle 3; same rule for any duration
  s$p_discontinue     <- if (inp$trt_cycles > 1) linearize(inp$p_discontinue_raw, (inp$trt_cycles - 1) / 4) else 0
  s$p_prog            <- apply_hr(base$strategies[[inp$hr_ref]]$p_prog, inp$hr)
  s$v_dd              <- base$strategies[[inp$vdd_ref]]$v_dd
  s
}

# Main entry ------------------------------------------------------------------------------------------------------
run_calculator <- function(inp, base, wtp = 100000){
  probs <- input_problems(inp)
  if (length(probs)) stop(paste(probs, collapse = "\n"))

  nm <- trimws(inp$name)
  if (!nzchar(nm)) nm <- "New strategy"
  if (nm %in% c(names(ref_keys), "Placebo", "Pembrolizumab", "Pembrolizumab + belzutifan")) nm <- paste(nm, "(new)")

  new_strat <- build_new_strategy(inp, base)
  runs <- c(base$ref, setNames(list(run_arm(new_strat, base)), nm))

  summary <- data.frame(Strategy = names(runs),
                        Cost = vapply(runs, `[[`, numeric(1), "total_cost"),
                        QALY = vapply(runs, `[[`, numeric(1), "total_utility"),
                        row.names = NULL)
  summary$NMB <- summary$QALY * wtp - summary$Cost

  list(name      = nm,
       summary   = summary,
       icers     = dampack::calculate_icers(summary$Cost, summary$QALY, summary$Strategy),
       runs      = runs,
       new_strat = new_strat,
       price     = price_threshold(new_strat, summary, base, wtp),
       wtp       = wtp)
}

# Value-based price -----------------------------------------------------------------------------------------------
# Total cost is linear in c_trt (it only enters the treat-state cost), so two runs give the exact line.
# slope = discounted expected cycles spent on treatment.
price_threshold <- function(new_strat, summary, base, wtp){
  cost_at <- function(c){ s <- new_strat; s$c_trt <- c; run_arm(s, base)$total_cost }
  cost0 <- cost_at(0)
  slope <- cost_at(1) - cost0
  q_new <- summary$QALY[nrow(summary)]
  comps <- summary[-nrow(summary), ]
  tab <- data.frame(Comparator = c(comps$Strategy, "Best comparator"),
                    Comparator_NMB = c(comps$NMB, max(comps$NMB)))
  tab$Max_cost_per_cycle <- (q_new * wtp - cost0 - tab$Comparator_NMB) / slope
  attr(tab, "disc_cycles_on_trt") <- slope
  tab
}

# HR at which the new strategy ties the best comparator, at the current price ------------------------------------
hr_threshold <- function(inp, base, wtp, lower = 0.05, upper = 1.5){
  best <- max(vapply(base$ref, function(r) r$total_utility * wtp - r$total_cost, numeric(1)))
  f <- function(h){
    inp$hr <- h
    r <- run_arm(build_new_strategy(inp, base), base)
    r$total_utility * wtp - r$total_cost - best
  }
  fl <- f(lower); fu <- f(upper)
  if (fl < 0 && fu < 0) return(list(hr = NA_real_, note = paste("Not reached: loses to the best comparator even at HR", lower)))
  if (fl > 0 && fu > 0) return(list(hr = NA_real_, note = paste("Beats the best comparator at any HR up to", upper)))
  list(hr = uniroot(f, c(lower, upper), f.lower = fl, f.upper = fu, tol = 1e-4)$root, note = "")
}

# Survival curves from the traces ---------------------------------------------------------------------------------
state_curves <- function(runs, statenames, months_per_cycle = 3){
  do.call(rbind, lapply(names(runs), function(k){
    tr <- as.data.frame(runs[[k]]$trace)
    names(tr)[-1] <- statenames
    data.frame(Strategy = k,
               month    = tr$cycle * months_per_cycle,
               DFS      = tr$treat + tr$no_prog + tr$no_prog_ctox,
               OS       = 1 - tr$disease_die - tr$ac_death)
  }))
}

# NMB across a WTP range ------------------------------------------------------------------------------------------
nmb_by_wtp <- function(summary, wtp_grid = seq(0, 300000, by = 5000)){
  data.frame(WTP      = rep(wtp_grid, each = nrow(summary)),
             Strategy = rep(summary$Strategy, times = length(wtp_grid)),
             NMB      = rep(summary$QALY, times = length(wtp_grid)) * rep(wtp_grid, each = nrow(summary)) -
               rep(summary$Cost, times = length(wtp_grid)))
}

# Startup check ---------------------------------------------------------------------------------------------------
# 1. Pembro inputs must reproduce the pembro arm.  2. A longer duration must keep patients in treat past cycle 3
#    (fails if biomarker.cpp lacks the trt_end_cycle edit).
self_test <- function(base, tol = 1e-6){
  inp <- default_inputs(base, "pembro")
  r <- run_arm(build_new_strategy(inp, base), base)
  d <- c(cost = r$total_cost - base$ref$Pembro$total_cost, qaly = r$total_utility - base$ref$Pembro$total_utility)
  if (any(abs(d) > tol))
    warning("Calculator check 1 failed: pembro inputs differ from the pembro arm by ",
            paste(names(d), signif(d, 3), collapse = ", "))

  inp$trt_cycles <- 8
  tr <- as.data.frame(run_arm(build_new_strategy(inp, base), base)$trace)
  if (!(tr[[2]][6] > 0))      # column 2 = treat (State0), row 6 = cycle 5
    stop("Calculator check 2 failed: treatment still ends at cycle 3. Copy the edited biomarker.cpp ",
         "(trt_end_cycle) into the project and rerun Runall.R.")
  message("Calculator checks passed (pembro reproduced; treatment duration is adjustable).")
}

# Time horizon ------------------------------------------------------------------------------------------------------
# Truncates the model at `years` (p_prog / v_dd / life table are longer than needed, which markov() allows)
# and reruns the three reference arms. The end-of-horizon half-cycle correction follows the new last cycle.
with_horizon <- function(base, years){
  b <- base
  b$params$cycles <- as.integer(round(years * b$params$time_adjust))
  b$ref <- lapply(ref_keys, function(k) run_arm(b$strategies[[k]], b))
  b
}

# Recurrence-risk threshold (same method as threshold_prog.R) -----------------------------------------------------
# Every arm's per-cycle recurrence hazard is multiplied by m; relative effects, v_dd and the SMR stay at base case.
# x-axis = untreated 5-year net recurrence risk. Cost/QALY are stored so a WTP change needs no rerun.
thr_mults <- function(range = c(0.25, 4), n = 41) exp(seq(log(range[1]), log(range[2]), length.out = n))

risk5 <- function(base, m = 1){
  n5 <- 5 * base$params$time_adjust
  1 - prod(1 - apply_hr(base$strategies$nothing$p_prog[1:n5], m))
}

threshold_grid <- function(strats, base, mults = thr_mults()){
  do.call(rbind, lapply(mults, function(m){
    do.call(rbind, lapply(names(strats), function(k){
      s <- strats[[k]]; s$p_prog <- apply_hr(s$p_prog, m)
      r <- run_arm(s, base)
      data.frame(mult = m, risk5 = risk5(base, m), Strategy = k, Cost = r$total_cost, QALY = r$total_utility)
    }))
  }))
}

# Reference arms, named as in the CEA table (Pembro / Belzutifan / Nothing)
ref_threshold_grid <- function(base, mults = thr_mults())
  threshold_grid(setNames(base$strategies[ref_keys], names(ref_keys)), base, mults)

# Risk at which each treatment's incremental NMB vs Nothing crosses 0 (linear interpolation on the grid)
threshold_points <- function(grid, wtp){
  grid$NMB <- grid$QALY * wtp - grid$Cost
  nothing <- grid[grid$Strategy == "Nothing", c("mult", "NMB")]
  do.call(rbind, lapply(setdiff(unique(grid$Strategy), "Nothing"), function(k){
    g <- grid[grid$Strategy == k, ]
    g <- g[order(g$risk5), ]
    d <- g$NMB - nothing$NMB[match(g$mult, nothing$mult)]
    i <- which(sign(d[-1]) != sign(d[-length(d)]))[1]
    if (is.na(i)) return(NULL)
    x <- g$risk5[i] - d[i] * (g$risk5[i + 1] - g$risk5[i]) / (d[i + 1] - d[i])
    data.frame(Strategy = k, risk5 = x)
  }))
}
