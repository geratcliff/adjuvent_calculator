# DFS curve S(t), t in months. The model is read from the parameter names:
#   mu, sigma, Q           -> generalized gamma (flexsurv parameterisation)
#   theta, shape, scale    -> mixture cure Weibull: S(t) = theta + (1 - theta) * S_weibull(t)
S_dfs <- function(t, p){
  if (all(c("mu", "sigma", "Q") %in% names(p))) {
    return(unname(flexsurv::pgengamma(t, p["mu"], p["sigma"], p["Q"], lower.tail = FALSE)))
  }
  if (all(c("theta", "shape", "scale") %in% names(p))) {
    return(unname(p["theta"] + (1 - p["theta"]) *
                    pweibull(t, p["shape"], p["scale"], lower.tail = FALSE)))
  }
  stop("Unrecognised DFS model parameters: ", paste(names(p), collapse = ", "))
}

# DFS at cycle boundaries -> per-cycle progression probability.
# DFS includes all-cause death, which the model handles separately, so the
# background hazard is removed. Past age 100, p_die = 1 (as in markov()).
S_to_pprog <- function(S, n_cycles, lt){
  h_dfs <- -log(S[-1] / S[-length(S)])
  pd <- lt$p_die[1:n_cycles]
  pd[is.na(pd)] <- 1
  h_bg <- -log(1 - pd)
  1 - exp(-pmax(h_dfs - h_bg, 0))
}

# Apply a hazard ratio to a per-cycle probability vector (vector-safe)
apply_hr <- function(p_cycle, hr){
  1 - exp(-(-log(1 - p_cycle)) * hr)
}

# Build the three trial-based p_prog vectors for the chosen anchor.
build_prog_vectors <- function(curves, params, lt, cycle_months = 3){
  anchor <- if (is.null(params$dfs_anchor)) "litespark" else params$dfs_anchor
  if (!anchor %in% c("litespark", "keynote"))
    stop("params$dfs_anchor must be 'litespark' or 'keynote', not '", anchor, "'")

  if (!is.null(curves$anchor) && curves$anchor != anchor)
    stop("curves were built for '", curves$anchor, "' but params$dfs_anchor is '", anchor,
         "'. Load dfs_curves_", anchor, ".rds (or rerun dfs_curves.R).")

  n     <- params$cycles
  t_cyc <- seq(0, n * cycle_months, by = cycle_months)

  if (anchor == "litespark") {
    S_pem <- S_dfs(t_cyc, curves$par$pembro)
    S_bel <- S_dfs(t_cyc, curves$par$bel)

    i_gap <- which(t_cyc == params$dfs_gap_month)
    if (length(i_gap) != 1) stop("dfs_gap_month must be a multiple of ", cycle_months)
    gap <- S_bel[i_gap] - S_pem[i_gap]
    if (gap <= 0) warning("Belzutifan DFS is not above pembro at dfs_gap_month")
    S_bel <- ifelse(t_cyc <= params$dfs_gap_month, S_bel, S_pem + gap)

    p_pem <- S_to_pprog(S_pem, n, lt)
    out <- list(
      pembro     = p_pem,
      belzutifan = S_to_pprog(S_bel, n, lt),
      nothing    = apply_hr(p_pem, 1 / params$hr_keynote),
      gap        = gap
    )
  } else {
    S_pem <- S_dfs(t_cyc, curves$par$pembro)
    S_plc <- S_dfs(t_cyc, curves$par$placebo)
    if (any(S_plc > S_pem + 1e-9)) warning("Placebo DFS exceeds pembro DFS at some time points")

    if (is.null(params$hr_litespark)) stop("params$hr_litespark is required when dfs_anchor = 'keynote'")
    p_pem  <- S_to_pprog(S_pem, n, lt)
    out <- list(
      pembro     = p_pem,
      belzutifan = apply_hr(p_pem, params$hr_litespark),
      nothing    = S_to_pprog(S_plc, n, lt),
      gap        = NA_real_
    )
  }
  out$anchor <- anchor

  ok <- function(v) length(v) == n && all(is.finite(v)) && all(v >= 0 & v < 1)
  stopifnot(ok(out$pembro), ok(out$belzutifan), ok(out$nothing))
  out
}

# Quick check plot: reconstructed KM (solid) vs fitted curves (dashed).
plot_dfs_fit <- function(curves, save_dir = NULL){
  ls_anchor <- identical(curves$anchor, "litespark") || !is.null(curves$par$bel)
  arms <- if (ls_anchor) c(pembro = "Pembro + placebo", bel = "Pembro + belzutifan")
  else           c(pembro = "Pembrolizumab",    placebo = "Placebo")
  tmax <- if (ls_anchor) 42 else 70
  ylim <- if (ls_anchor) c(50, 100) else c(40, 100)
  t    <- seq(0, tmax, by = 0.5)

  km    <- survival::survfit(survival::Surv(time, status) ~ arm, data = curves$ipd)
  km_df <- data.frame(time = km$time, S = km$surv,
                      arm = rep(sub("arm=", "", names(km$strata)), km$strata))
  fitted <- do.call(rbind, lapply(names(arms), function(k)
    data.frame(arm = arms[[k]], time = t, S = S_dfs(t, curves$par[[k]]))))

  p <- ggplot2::ggplot() +
    ggplot2::geom_step(data = km_df, ggplot2::aes(time, 100 * S, colour = arm)) +
    ggplot2::geom_line(data = fitted, ggplot2::aes(time, 100 * S, colour = arm), linetype = "dashed") +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(x = "Months", y = "DFS (%)",
                  title = "Reconstructed KM (solid) vs fitted models (dashed)") +
    ggplot2::theme_classic()
  print(p)
  if (!is.null(save_dir)) {
    anchor <- if (is.null(curves$anchor)) "litespark" else curves$anchor
    ggplot2::ggsave(file.path(save_dir, paste0("dfs_fit_", anchor, ".png")),
                    p, width = 8, height = 6, dpi = 300)
  }
  invisible(p)
}




