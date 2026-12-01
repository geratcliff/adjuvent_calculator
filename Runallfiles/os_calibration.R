# Calibrate the Overall Survival  ----------------------------------------------------------------
# Calibrates one constant per-cycle post-progression death probability (v_dd) per arm so the
# model's OS trace matches the chosen OS anchor, then writes v_dd into every strategy.
# Source after strategies <- set_strategies(...).
#
# KEYNOTE OS : pembro and placebo calibrated to KEYNOTE-564 OS; belzutifan calibrated to
#              KEYNOTE pembro OS ^ params$hr_os_litespark (LITESPARK-022 OS HR).
# params$os_anchor = "litespark": pembro and belzutifan each calibrated to their own LITESPARK-022 OS
#                                 (0-30 months); placebo = LS pembro v_dd x (KEYNOTE placebo / KEYNOTE pembro)
# params$vdd_mult      scales v_dd for all arms (default 1)
# params$bel_vdd_mult  scales belzutifan v_dd only (default 1)


read_os <- function(path){
  s <- read.csv(path)[, 1:2]
  names(s) <- c("time", "survival")
  s <- s[order(s$time), ]
  s$survival <- s$survival / 100
  s
}

if(!exists("os_km")){
os_km <- list(pembro    = read_os("Runallfiles/digitizedplots/k564_os_pembro.csv"),
              placebo   = read_os("Runallfiles/digitizedplots/k564_os_placebo.csv"),
              ls_pembro = read_os("Runallfiles/digitizedplots/ls022_os_pembro_placebo.csv"),   # LITESPARK pembro + placebo arm
              ls_bel    = read_os("Runallfiles/digitizedplots/ls022_os_pembro_bel.csv"))
}

# Two-state reduction of biomarker.cpp (non-progressed / progressed); same
# competing-risk order as set_transition_row(): background death first.
model_os <- function(p_pp, p_prog, p_die, n_cycles){
  p_prog <- rep_len(p_prog, n_cycles)
  NP <- 1; P <- 0; alive <- numeric(n_cycles + 1); alive[1] <- 1
  for (t in seq_len(n_cycles)) {
    pd  <- if (is.na(p_die[t])) 1 else p_die[t]
    ppr <- min(p_prog[t], 1 - pd)
    pdd <- min(p_pp, 1 - pd)
    P   <- NP * ppr + P * (1 - pd - pdd)
    NP  <- NP * (1 - pd - ppr)
    alive[t + 1] <- NP + P
  }
  alive
}

model_deaths <- function(p_pp, p_prog, p_die, n_cycles, os_kmå){
  p_prog <- rep_len(p_prog, n_cycles)
  NP <- 1; P <- 0; dd <- 0; bg <- 0
  for (t in seq_len(n_cycles)) {
    pd  <- if (is.na(p_die[t])) 1 else p_die[t]   # background death this cycle
    ppr <- min(p_prog[t], 1 - pd)                  # progression
    pdd <- min(p_pp, 1 - pd)                       # disease death (progressed only)
    dd  <- dd + P * pdd                            # add cancer deaths  (→ State5)
    bg  <- bg + (NP + P) * pd                      # add other deaths   (→ State6)
    P   <- NP * ppr + P * (1 - pd - pdd)
    NP  <- NP * (1 - pd - ppr)
  }
  c(cancer = dd, other = bg)
}

calibrate_pp <- function(os, p_prog, p_die, max_month = max_month, cycle_months = 3){
  max_month <- min(max_month, floor(max(os$time) / cycle_months) * cycle_months)
  n      <- floor(max_month / cycle_months)
  tm     <- (0:n) * cycle_months
  target <- os$survival[findInterval(tm, os$time, rightmost.closed = TRUE)]
  optimize(function(p) sum((model_os(p, p_prog, p_die, n) - target)^2), c(0, 0.5))$minimum
}

# ---- Settings (fall back to base-case behaviour if params doesn't carry them) -------------------
os_anchor    <- if (is.null(params$os_anchor))    "keynote" else params$os_anchor
vdd_mult     <- if (is.null(params$vdd_mult))     1 else params$vdd_mult
bel_vdd_mult <- if (is.null(params$bel_vdd_mult)) 1 else params$bel_vdd_mult
ls_window    <- 30          # months of LITESPARK-022 OS used for calibration (keep in sync with ls_win in scenarioanalysis.R)
kn_window    <- 57          # months of KEYNOTE-564 OS used for calibration
stopifnot("belzutifan" %in% names(strategies))
if (os_anchor == "keynote" && is.null(params$hr_os_litespark))
  stop("params$hr_os_litespark is not set (LITESPARK-022 OS HR)")

# Save the original life-table probabilities once, so re-running never applies the SMR twice
if (is.null(attr(lt_M, "p_die_base"))) attr(lt_M, "p_die_base") <- lt_M$p_die
p_die_base   <- attr(lt_M, "p_die_base")
smr_years    <- if (is.null(params$smr_bg_years)) Inf else params$smr_bg_years
target_cycle <- if (is.null(params$target_cycle)) 20  else params$target_cycle
in_smr       <- seq_along(p_die_base) <= smr_years * 4

apply_smr <- function(smr){
  s <- rep(1, length(p_die_base)); s[in_smr] <- smr
  1 - (1 - p_die_base)^s
}

pembro_cancer_share <- function(smr){
  pdie <- apply_smr(smr)                                                    # 1. adjust background
  pp   <- calibrate_pp(os_km$pembro, strategies$pembro$p_prog, pdie,
                       max_month = kn_window)                               # 2. refit v_dd to OS
  d    <- model_deaths(pp, strategies$pembro$p_prog, pdie, target_cycle, os_km)    # 3. count deaths
  d[["cancer"]] / sum(d)                                                    # 4. cancer share
}

if (!is.null(params$target_cancer_share)) {
  smr_bg <- uniroot(function(s) pembro_cancer_share(s) - params$target_cancer_share,
                    c(0.3, 2), tol = 1e-4)$root
} else {
  smr_bg <- if (is.null(params$smr_bg)) 1 else params$smr_bg
}

lt_M$p_die    <- apply_smr(smr_bg)     # lock in the adjusted background mortality
params$smr_bg <- smr_bg
cat(sprintf("Background SMR: %.3f (applied for %s years)\n", smr_bg, smr_years))

p_kn <- c(pembro  = calibrate_pp(os_km$pembro,  strategies$pembro$p_prog,  lt_M$p_die, max_month = kn_window),
          placebo = calibrate_pp(os_km$placebo, strategies$nothing$p_prog, lt_M$p_die, max_month = kn_window))

if (os_anchor == "keynote") {
  # Belzutifan OS target = KEYNOTE pembro OS under proportional hazards with the LITESPARK OS HR
  os_km$bel <- transform(os_km$pembro, survival = survival^params$hr_os_litespark)
  p_kn_bel <- calibrate_pp(os_km$bel, strategies$belzutifan$p_prog, lt_M$p_die, max_month = kn_window)
  p_pp <- c(pembro = p_kn[["pembro"]], placebo = p_kn[["placebo"]], bel = p_kn_bel)
} else if (os_anchor == "litespark") {
  ls_pem <- calibrate_pp(os_km$ls_pembro, strategies$pembro$p_prog,     lt_M$p_die, max_month = ls_window)
  ls_bel <- calibrate_pp(os_km$ls_bel,    strategies$belzutifan$p_prog, lt_M$p_die, max_month = ls_window)
  p_pp <- c(pembro  = ls_pem,
            placebo = ls_pem * p_kn[["placebo"]] / p_kn[["pembro"]],
            bel     = ls_bel)
} else stop("os_anchor must be 'keynote' or 'litespark'")

# Sensitivity multipliers (default 1), kept below 1
p_pp <- p_pp * vdd_mult
p_pp[["bel"]] <- p_pp[["bel"]] * bel_vdd_mult
p_pp <- pmin(p_pp, 0.99)

# Untreated arms take placebo's value; treated belzutifan arms take bel's; other treated arms pembro's
untreated <- c("nothing", "bio_tn_pem", "bio_fn_pem", "bio_tn_bel", "bio_fn_bel")
for (s in names(strategies)) {
  key <- if (s %in% untreated) "placebo" else if (grepl("bel", s)) "bel" else "pembro"
  strategies[[s]]$v_dd <- rep(p_pp[[key]], params$cycles)
}

vdd_tab <- data.frame(dfs_anchor = params$dfs_anchor, os_anchor = os_anchor,
                      arm = names(p_pp), v_dd_cycle = unname(p_pp),
                      v_dd_annual = unname(1 - (1 - p_pp)^4),
                      hr_os_bel = if (os_anchor == "keynote") params$hr_os_litespark else NA,
                      smr_bg = smr_bg)
if (exists("output_dir")) write_csv(vdd_tab, file.path(output_dir, "vdd_calibrated.csv"))

cat("OS anchor:", os_anchor, "\n")
cat("Post-progression death per cycle:", sprintf("%s %.4f", names(p_pp), p_pp), "\n")

# --- Optional: observed vs modelled OS ------------------------------------------------
# Set plot_os_calibration = TRUE in Runall.R before sourcing to draw and save the plot.
# Thick lines = model; thin faded steps = trial KM (solid KEYNOTE-564, dotted LITESPARK-022);
# markers = published landmarks; shaded = months used to calibrate v_dd for the chosen anchor.
if (isTRUE(get0("plot_os_calibration", ifnotfound = FALSE))) {
  arm_lab <- c(pla = "Placebo", pem = "Pembrolizumab", bel = "Pembrolizumab + belzutifan")
  n_plot  <- 24                                                       # 72 months
  ls_km   <- list(pem = read_os("Runallfiles/digitizedplots/ls022_os_pembro_placebo.csv"),
                  bel = read_os("Runallfiles/digitizedplots/ls022_os_pembro_bel.csv"))
  mod_os  <- list(pem = model_os(p_pp[["pembro"]],  strategies$pembro$p_prog,     lt_M$p_die, n_plot),
                  pla = model_os(p_pp[["placebo"]], strategies$nothing$p_prog,    lt_M$p_die, n_plot),
                  bel = model_os(p_pp[["bel"]],     strategies$belzutifan$p_prog, lt_M$p_die, n_plot))

  km_df <- function(os, arm, src) data.frame(Arm = arm_lab[[arm]], Line = src, month = os$time, os = os$survival)
  lines_df <- rbind(
    km_df(os_km$pembro,  "pem", "KEYNOTE-564 KM"),
    km_df(os_km$placebo, "pla", "KEYNOTE-564 KM"),
    km_df(ls_km$pem,     "pem", "LITESPARK-022 KM"),
    km_df(ls_km$bel,     "bel", "LITESPARK-022 KM"),
    do.call(rbind, lapply(names(mod_os), function(a)
      data.frame(Arm = arm_lab[[a]], Line = "Model", month = (0:n_plot) * 3, os = mod_os[[a]]))))
  lines_df$Line <- factor(lines_df$Line, c("Model", "KEYNOTE-564 KM", "LITESPARK-022 KM"))

  if (os_anchor == "keynote")
    lines_df <- rbind(lines_df, km_df(os_km$bel, "bel", "KEYNOTE pembro ^ HR"))

  #Set colors for strategy lines
  plot_colors <- c(Placebo = strategy_colors[["Nothing"]],
                   Pembrolizumab = strategy_colors[["Pembro"]],
                   `Pembrolizumab + belzutifan` = strategy_colors[["Belzutifan"]])

  landmarks <- data.frame(
    Study = rep(c("KEYNOTE-564", "LITESPARK-022"), c(8, 6)),
    Arm   = arm_lab[c(rep("pem", 4), rep("pla", 4), rep("bel", 3), rep("pem", 3))],
    month = c(12, 24, 36, 48, 12, 24, 36, 48, 12, 24, 30, 12, 24, 30),
    os    = c(98.6, 96.3, 93.9, 91.2, 98.0, 93.9, 89.5, 86.0, 98.3, 96.2, 95.6, 98.6, 95.7, 93.8))

  cal_end <- if (os_anchor == "keynote") kn_window else ls_window    # shading follows what was calibrated

  p_os_cal <- ggplot(lines_df, aes(month, 100 * os, colour = Arm)) +
    annotate("rect", xmin = 0, xmax = cal_end, ymin = -Inf, ymax = Inf, fill = "grey96") +
    geom_vline(xintercept = c(12, 24, 36, 48), linetype = "dashed", colour = "grey80") +
    geom_step(data = subset(lines_df, Line != "Model"),
              aes(linetype = Line, linewidth = Line, alpha = Line)) +
    geom_line(data = subset(lines_df, Line == "Model"),
              aes(linetype = Line, linewidth = Line, alpha = Line)) +
    geom_point(data = landmarks, aes(y = os, shape = Study), size = 2.8) +
    geom_text(data = subset(landmarks, Study == "KEYNOTE-564"), aes(y = os, label = os),
              hjust = 1, nudge_x = -1, size = 2.8, show.legend = FALSE) +
    geom_text(data = subset(landmarks, Study == "LITESPARK-022"), aes(y = os, label = os),
              hjust = 0, nudge_x = 1, size = 2.8, show.legend = FALSE) +
    scale_colour_manual(values = plot_colors, name = "Arm") +
    scale_linetype_manual(values  = c(Model = "solid", `KEYNOTE-564 KM` = "solid", `LITESPARK-022 KM` = "22"), name = NULL) +
    scale_linewidth_manual(values = c(Model = 1.3, `KEYNOTE-564 KM` = 0.5, `LITESPARK-022 KM` = 0.5), name = NULL) +
    scale_alpha_manual(values     = c(Model = 1,   `KEYNOTE-564 KM` = 0.55, `LITESPARK-022 KM` = 0.55), name = NULL) +
    scale_shape_manual(values = dfs_shapes, name = "Published landmark") +
    scale_x_continuous(breaks = seq(0, 72, 6)) +
    scale_y_continuous(breaks = seq(0, 100, 5)) +
    coord_cartesian(xlim = c(0, 72), ylim = c(75, 100)) +
    guides(shape = guide_legend(override.aes = list(colour = "black"))) +
    labs(x = "Months", y = "Overall survival (%)",
         title = "Overall survival: model vs trial Kaplan-Meier",
         subtitle = paste0("OS anchor: ", os_anchor)) +
    theme_classic() +
    theme(legend.position = "bottom", legend.box = "vertical")

  print(p_os_cal)
  if (exists("output_dir")) ggsave(file.path(output_dir, "os_calibration.png"), p_os_cal, width = 9, height = 7, dpi = 300)
}
