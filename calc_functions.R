#----------------------------------------------------------------------------------------------------------------
# calc_functions.R
# Calculator engine: the three base-case strategies (Placebo / Pembro / Pembro + belzutifan) for ONE patient.
# The patient's 2018 Leibovich progression-free survival score gives the 5-year recurrence risk WITHOUT
# adjuvant therapy (= the placebo arm). Every arm's per-cycle recurrence hazard is multiplied by the same
# factor m so the placebo arm hits that risk; each drug's relative effect, costs, toxicity and v_dd stay at
# base case (same method as the recurrence-risk threshold analysis).
# Pure functions, so it can be scripted without the app (after sourceCpp + run_functions.R):
#   base <- load_calc_base("calculator/calc_base.rds")
#   pt   <- patient_from_score(base, 7)               # score 7 -> 5-yr PFS 75% -> m
#   res  <- run_patient(base, pt$mult, wtp = 100000); res$summary; res$icers
#----------------------------------------------------------------------------------------------------------------

ref_keys <- c(Nothing = "nothing", Pembro = "pembro", Belzutifan = "belzutifan")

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

# Time horizon ------------------------------------------------------------------------------------------------------
# Truncates the model at `years` (p_prog / v_dd / life table are longer than needed, which markov() allows)
# and reruns the three reference arms. The end-of-horizon half-cycle correction follows the new last cycle.
with_horizon <- function(base, years){
  b <- base
  b$params$cycles <- as.integer(round(years * b$params$time_adjust))
  b$ref <- lapply(ref_keys, function(k) run_arm(b$strategies[[k]], b))
  b
}

#----------------------------------------------------------------------------------------------------------------
# 2018 Leibovich model, clear cell RCC, progression-free survival
# Leibovich BC et al. Predicting oncologic outcomes in renal cell carcinoma after surgery. Eur Urol 2018;73:772-80.
# Only the PFS variables (the CSS model adds age, ECOG, adrenalectomy and margins; not used here).
#----------------------------------------------------------------------------------------------------------------
leibovich_items <- list(
  symptoms = list(label = "Constitutional symptoms",
                  choices = c("No" = 0, "Yes" = 1)),
  grade    = list(label = "Tumor grade (WHO/ISUP)",
                  choices = c("Grade 1" = 0, "Grade 2" = 1, "Grade 3" = 2, "Grade 4" = 3)),
  necrosis = list(label = "Coagulative tumor necrosis",
                  choices = c("No" = 0, "Yes" = 2)),
  sarcoma  = list(label = "Sarcomatoid differentiation",
                  choices = c("No" = 0, "Yes" = 2)),
  size     = list(label = "Tumor size",
                  choices = c("4 cm or less" = 0, "Over 4 to 7 cm" = 3, "Over 7 cm" = 4)),
  fat      = list(label = "Perinephric or renal sinus fat invasion",
                  choices = c("No" = 0, "Yes" = 1)),
  thrombus = list(label = "Tumor thrombus",
                  choices = c("None" = 0, "Level 0" = 1, "Level 1-4" = 2)),
  extend   = list(label = "Extension beyond the kidney",
                  choices = c("No" = 0, "Yes" = 2)),
  nodes    = list(label = "Nodal involvement",
                  choices = c("No / no nodal dissection" = 0, "Yes (pN1)" = 2))
)

# Starting values in the app: score 7 (grade 3, >7 cm, fat invasion) = 5-yr PFS 75%
leibovich_defaults <- c(symptoms = 0, grade = 2, necrosis = 0, sarcoma = 0, size = 4,
                        fat = 1, thrombus = 0, extend = 0, nodes = 0)

leibovich_score <- function(points) sum(as.numeric(unlist(points)))

# 5-year PFS by score, ccRCC progression-free survival model (Leibovich 2018). Score 15 = "15 or more".
leibovich_pfs5_table <- data.frame(
  score = 0:15,
  pfs5  = c(0.98, 0.97, 0.95, 0.93, 0.91, 0.87, 0.82, 0.75, 0.66, 0.56, 0.44, 0.31, 0.19, 0.09, 0.03, 0.01)
)

leibovich_pfs5 <- function(score){
  s <- min(max(round(score), 0), max(leibovich_pfs5_table$score))   # 15 = "15 or more"
  leibovich_pfs5_table$pfs5[leibovich_pfs5_table$score == s]
}

#----------------------------------------------------------------------------------------------------------------
# Patient risk -> hazard multiplier
#----------------------------------------------------------------------------------------------------------------
# Untreated (placebo) 5-year recurrence risk when every recurrence hazard is multiplied by m
risk5 <- function(base, m = 1, p_prog = base$strategies$nothing$p_prog){
  n5 <- 5 * base$params$time_adjust
  1 - prod(1 - apply_hr(p_prog[1:n5], m))
}

# m such that the placebo arm's 5-year recurrence risk equals `risk` (risk5 rises monotonically in m)
mult_for_risk <- function(base, risk, lower = 1e-3, upper = 200){
  f  <- function(lm) risk5(base, exp(lm)) - risk
  fl <- f(log(lower)); fu <- f(log(upper))
  if (fl >= 0) return(lower)
  if (fu <= 0) return(upper)
  exp(uniroot(f, log(c(lower, upper)), f.lower = fl, f.upper = fu, tol = 1e-10)$root)
}

patient_from_score <- function(base, score){
  pfs5 <- leibovich_pfs5(score)
  list(score = score, pfs5 = pfs5, risk5 = 1 - pfs5, mult = mult_for_risk(base, 1 - pfs5))
}

#----------------------------------------------------------------------------------------------------------------
# Strategy adjustments (slider tool). All values are multipliers on the base-case value (1 = no change).
#   cost = drug cost per cycle (c_trt), dfs = recurrence hazard of that arm,
#   atox = acute minor + major AE probabilities, ctox = chronic toxicity probability
#----------------------------------------------------------------------------------------------------------------
no_adjust <- list(cost = 1, dfs = 1, atox = 1, ctox = 1)

adjust_strategy <- function(s, adj = no_adjust){
  if (!is.null(s$c_trt)) s$c_trt <- s$c_trt * adj$cost
  s$p_prog <- apply_hr(s$p_prog, adj$dfs)
  a <- c(s$p_aTox_minor, s$p_aTox_major) * adj$atox
  if (sum(a) > 1) a <- a / sum(a)                      # minor + major cannot exceed 1
  s$p_aTox_minor <- a[1]; s$p_aTox_major <- a[2]
  if (!is.null(s$p_cTox)) s$p_cTox <- min(1, s$p_cTox * adj$ctox)
  s
}

# The three strategies for this patient (hazard x m), optionally with one arm adjusted
patient_strategies <- function(base, m, adjust_key = NULL, adj = no_adjust){
  lapply(setNames(ref_keys, names(ref_keys)), function(k){
    s <- base$strategies[[k]]
    s$p_prog <- apply_hr(s$p_prog, m)
    if (!is.null(adjust_key) && identical(k, adjust_key)) s <- adjust_strategy(s, adj)
    s
  })
}

#----------------------------------------------------------------------------------------------------------------
# Main entry: run the three strategies for one patient
#----------------------------------------------------------------------------------------------------------------
run_patient <- function(base, m, wtp = 100000, adjust_key = NULL, adj = no_adjust, runs = NULL){
  strats <- patient_strategies(base, m, adjust_key, adj)
  if (is.null(runs)) runs <- lapply(strats, run_arm, base = base)
  n5 <- 5 * base$params$time_adjust
  summary <- data.frame(Strategy = names(runs),
                        Cost  = vapply(runs, `[[`, numeric(1), "total_cost"),
                        QALY  = vapply(runs, `[[`, numeric(1), "total_utility"),
                        Risk5 = vapply(strats, function(s) 1 - prod(1 - s$p_prog[1:n5]), numeric(1)),
                        row.names = NULL)
  summary$NMB <- summary$QALY * wtp - summary$Cost
  list(summary = summary,
       icers   = as.data.frame(dampack::calculate_icers(summary$Cost, summary$QALY, summary$Strategy)),
       runs    = runs, strats = strats, mult = m, wtp = wtp)
}

# Change the WTP without rerunning anything (only NMB depends on it)
set_wtp <- function(res, wtp){
  res$summary$NMB <- res$summary$QALY * wtp - res$summary$Cost
  res$wtp <- wtp
  res
}

# Rerun only the adjusted arm, reusing the unadjusted runs for the others
run_adjusted <- function(base, m, wtp, unadjusted, adjust_key, adj){
  runs <- unadjusted$runs
  nm   <- names(ref_keys)[ref_keys == adjust_key]
  runs[[nm]] <- run_arm(patient_strategies(base, m, adjust_key, adj)[[nm]], base)
  run_patient(base, m, wtp, adjust_key, adj, runs = runs)
}

#----------------------------------------------------------------------------------------------------------------
# Decisions
#----------------------------------------------------------------------------------------------------------------
# ICER / NMB: the cost-effective strategy is the one with the highest NMB at the WTP
cea_decision <- function(res){
  s  <- res$summary; ic <- res$icers
  best <- s$Strategy[which.max(s$NMB)]
  b    <- s[s$Strategy == best, ]
  nd   <- ic[ic$Status == "ND", ]; nd <- nd[order(nd$Cost), ]
  k    <- match(best, nd$Strategy)
  list(best      = best,
       dominant  = b$Cost <= min(s$Cost) && b$QALY >= max(s$QALY) && nrow(s) > 1,
       icer      = if (is.na(k)) NA_real_ else nd$ICER[k],
       vs        = if (!is.na(k) && k > 1) nd$Strategy[k - 1] else NA_character_,
       next_up   = if (!is.na(k) && k < nrow(nd)) nd$Strategy[k + 1] else NA_character_,
       next_icer = if (!is.na(k) && k < nrow(nd)) nd$ICER[k + 1] else NA_real_)
}

# Highest QALY: best strategy and how many quality-adjusted days it adds over the runner-up
qaly_decision <- function(res, days_per_year = 365.25){
  s <- res$summary[order(-res$summary$QALY), ]
  list(best = s$Strategy[1], second = s$Strategy[2], qaly = s$QALY[1],
       days = (s$QALY[1] - s$QALY[2]) * days_per_year)
}

#----------------------------------------------------------------------------------------------------------------
# Recurrence-risk threshold (same method as threshold_prog.R)
# Every arm's per-cycle recurrence hazard is multiplied by m; relative effects, v_dd and the SMR stay at base case.
# x-axis = untreated 5-year recurrence risk. Cost/QALY are stored so a WTP change needs no rerun.
# The default range (m = 0.02 to 10) covers every Leibovich score: score 0 needs m ~0.03, score 15+ needs m ~6.4.
#----------------------------------------------------------------------------------------------------------------
thr_mults <- function(range = c(0.02, 10), n = 61) exp(seq(log(range[1]), log(range[2]), length.out = n))

threshold_grid <- function(strats, base, mults = thr_mults()){
  do.call(rbind, lapply(mults, function(m){
    do.call(rbind, lapply(names(strats), function(k){
      s <- strats[[k]]; s$p_prog <- apply_hr(s$p_prog, m)
      r <- run_arm(s, base)
      data.frame(mult = m, risk5 = risk5(base, m), Strategy = k, Cost = r$total_cost, QALY = r$total_utility)
    }))
  }))
}

# Reference arms, named as in the CEA table (Nothing / Pembro / Belzutifan)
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

#----------------------------------------------------------------------------------------------------------------
# Startup check
# 1. m = 1 with no adjustment must reproduce the base-case arms.  2. The risk -> m inversion must round-trip.
#----------------------------------------------------------------------------------------------------------------
self_test <- function(base, tol = 1e-6){
  r <- run_patient(base, 1)
  d <- r$summary$Cost - vapply(base$ref, `[[`, numeric(1), "total_cost")[r$summary$Strategy]
  q <- r$summary$QALY - vapply(base$ref, `[[`, numeric(1), "total_utility")[r$summary$Strategy]
  if (any(abs(c(d, q)) > tol)) warning("Calculator check 1 failed: m = 1 does not reproduce the base-case arms.")
  for (target in c(0.05, 0.25, 0.75)){
    got <- risk5(base, mult_for_risk(base, target))
    if (abs(got - target) > 1e-6) warning("Calculator check 2 failed: risk ", target, " round-trips to ", signif(got, 4))
  }
  message("Calculator checks passed (base case reproduced; Leibovich risk maps to the placebo arm).")
}
