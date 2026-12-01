#   litespark: pembro + belzutifan trial (Panel A, investigator-assessed) -> generalized gamma
#   keynote:   KEYNOTE-564 (Fig. A, ITT population) -> mixture cure Weibull

# Extra packages needed for this extra analysis------------------------------------------
library(IPDfromKM)
library(survival)
library(flexsurv)

#Verify that a study has been set to choosen as the analysis base
anchor <- get0("params", inherits = TRUE)$dfs_anchor
if (is.null(anchor)) anchor <- "litespark"
if (!anchor %in% c("litespark", "keynote"))
  stop("params$dfs_anchor must be 'litespark' or 'keynote', not '", anchor, "'")
cat("\nBuilding DFS curves for anchor:", anchor, "\n")

#Call the helper functions ------------------------------------------
source("Runallfiles/df_helpers.R")      # S_dfs() and model helpers

fit_gengamma    <- function(d) flexsurvreg(Surv(time, status) ~ 1, data = d, dist = "gengamma")
fit_weibullcure <- function(d) flexsurvreg(Surv(time, status) ~ 1, data = d,
                                           dist = custom_weibullcure,
                                           dfns = list(d = dweibullcure, p = pweibullcure))
get_par <- function(fit) setNames(fit$res[, "est"], rownames(fit$res))

#Set the functions needed ------------------------------------------

#Clean the digitized data
clean_digitized <- function(file){
  d <- read.csv(file)[, 1:2]
  names(d) <- c("time", "survival")
  d <- d %>% filter(time >= 0) %>% arrange(time)
  d$survival <- cummin(pmin(d$survival, 100))          # monotone non-increasing
  if (d$time[1] > 0) d <- bind_rows(data.frame(time = 0, survival = 100), d)
  d
}

#Recreate the IPD
reconstruct <- function(dig, trisk, nrisk, events, arm){
  keep <- trisk <= max(dig$time)                         # drop at-risk times past curve end
  prep <- preprocess(dat = dig, trisk = trisk[keep], nrisk = nrisk[keep], maxy = 100)
  getIPD(prep = prep, armID = arm, tot.events = events)
}

# Reconstruct IPD for a control (arm 0) and treatment (arm 1) curve
build_ipd <- function(file_ctrl, file_trt, trisk, nrisk_ctrl, nrisk_trt, ev_ctrl, ev_trt, labels){
  est_c <- reconstruct(clean_digitized(file_ctrl), trisk, nrisk_ctrl, ev_ctrl, arm = 0)
  est_t <- reconstruct(clean_digitized(file_trt),  trisk, nrisk_trt,  ev_trt,  arm = 1)
  ipd <- bind_rows(est_c$IPD, est_t$IPD)
  names(ipd) <- c("time", "status", "arm")
  ipd$arm <- factor(ipd$arm, levels = c(0, 1), labels = labels)
  list(ipd = ipd, ks = list(est_c$kstest, est_t$kstest))
}


# Validate Model
validate_ipd <- function(rec, landmarks, published, hr_expect){
  ipd <- rec$ipd
  #Check the KS test of the modeled curve against the digitized curve
  cat("\nKS tests (want p > 0.05)\n"); print(rec$ks[[1]]); print(rec$ks[[2]])
  #Check the Event total
  cat("\nEvents\n"); print(table(ipd$arm, ipd$status))
  km  <- survfit(Surv(time, status) ~ arm, data = ipd)
  chk <- summary(km, times = landmarks)
  # Check the survival at landmark points is within 1 point
  cat("\nLandmarks (aim for |diff| < ~1)\n")
  print(data.frame(arm = sub("arm=", "", chk$strata), month = chk$time,
                   recon = round(100 * chk$surv, 1), published = published) %>%
          mutate(diff = round(recon - published, 1)))
  cox <- coxph(Surv(time, status) ~ arm, data = ipd)
  #Check the HR compared to publication
  cat("\nHR (expect", hr_expect, ")\n"); print(summary(cox)$conf.int)
  list(km = km, cox = cox)
}

# Reconstructed KM (solid) vs fitted curves (dashed)
plot_fit <- function(km, fitted, title, ylim = c(50, 100)){
  km_df <- data.frame(time = km$time, S = km$surv,
                      arm = rep(sub("arm=", "", names(km$strata)), km$strata))
  print(ggplot() +
          geom_step(data = km_df, aes(time, 100 * S, colour = arm)) +
          geom_line(data = fitted, aes(time, 100 * S, colour = arm), linetype = "dashed") +
          coord_cartesian(ylim = ylim) +
          labs(x = "Months", y = "DFS (%)", title = title) +
          theme_classic())
}

# 1. LITESPARK: generalized gamma ---------------------------------------------------
if (anchor == "litespark") {
cat("\n==================== LITESPARK-022  ====================\n")

#Pull the digitized files and clean
rec <- build_ipd("Runallfiles/digitizedplots/ls_dfs_pembro_placebo.csv", "Runallfiles/digitizedplots/ls_dfs_pembro_bel.csv",
                 trisk      = seq(0, 42, by = 6),
                 nrisk_ctrl = c(920, 823, 759, 619, 417, 140, 38, 0),
                 nrisk_trt  = c(921, 850, 805, 669, 451, 153, 35, 0),
                 ev_ctrl = 246, ev_trt = 186,
                 labels = c("Pembro + placebo", "Pembro + belzutifan"))

#Four validation tests
val <- validate_ipd(rec, landmarks = c(12, 24, 30),
                    published = c(85.2, 73.7, 68.6, 91.9, 80.7, 75.8),
                    hr_expect = "~0.72, 0.59-0.87")

#Run for pembro and belzutifan based off Litespark
fit_a <- fit_gengamma(filter(rec$ipd, arm == "Pembro + placebo"))      # becomes pembro
fit_b <- fit_gengamma(filter(rec$ipd, arm == "Pembro + belzutifan"))   # becomes bel

# Set values for graph
nm    <- c("pembro", "bel")
model <- "gengamma"
arm_a <- "Pembro + placebo"; arm_b <- "Pembro + belzutifan"
t_plot <- seq(0, 42, by = 0.5); ylim <- c(50, 100)
title <- "LITESPARK: reconstructed KM (solid) vs generalized gamma (dashed)"


} else {
# 2. KEYNOTE-564: mixture cure Weibull ----------------------------------------------
cat("\n==================== KEYNOTE-564 ====================\n")

#Weibull Functions needed

  # Mixture cure Weibull as a flexsurvreg custom distribution (used by the keynote anchor) ---
  dweibullcure <- function(x, theta, shape, scale = 1, log = FALSE){
    d <- (1 - theta) * dweibull(x, shape, scale)
    if (log) log(d) else d
  }
  pweibullcure <- function(q, theta, shape, scale = 1, lower.tail = TRUE, log.p = FALSE){
    p <- (1 - theta) * pweibull(q, shape, scale)
    if (!lower.tail) p <- 1 - p
    if (log.p) log(p) else p
  }
  custom_weibullcure <- list(
    name = "weibullcure", pars = c("theta", "shape", "scale"), location = "scale",
    transforms = c(qlogis, log, log), inv.transforms = c(plogis, exp, exp),
    inits = function(t) c(0.4, 1, median(t))
  )

#Pull the digitized files and clean
rec <- build_ipd("Runallfiles/digitizedplots/k564_dfs_placebo.csv", "Runallfiles/digitizedplots/k564_dfs_pembro.csv",
                 trisk      = seq(0, 75, by = 5),
                 nrisk_ctrl = c(498, 438, 390, 357, 333, 320, 307, 292, 282, 254, 210, 139, 62, 16, 2, 0),
                 nrisk_trt  = c(496, 458, 416, 388, 370, 355, 337, 327, 307, 284, 221, 160, 65, 19, 5, 0),
                 ev_ctrl = 224, ev_trt = 174,
                 labels = c("Placebo", "Pembrolizumab"))

#Four validation tests
val <- validate_ipd(rec, landmarks = c(12, 24, 36, 48),
                    published = c(76.1, 67.2, 62.9, 56.6, 85.5, 78.2, 72.4, 64.9),
                    hr_expect = "~0.72, 0.59-0.87")


#Run for pembro and placebo based off Keynote
fit_a <- fit_weibullcure(filter(rec$ipd, arm == "Pembrolizumab"))      # becomes pembro
fit_b <- fit_weibullcure(filter(rec$ipd, arm == "Placebo"))            # becomes placebo

#Set values for graphs
nm    <- c("pembro", "placebo")
model <- "cure_weibull"
arm_a <- "Pembrolizumab"; arm_b <- "Placebo"
t_plot <- seq(0, 70, by = 0.5); ylim <- c(40, 100)
title <- "KEYNOTE-564: reconstructed KM (solid) vs cure Weibull (dashed)"

}

#Set parameter list
par_list <- setNames(list(get_par(fit_a), get_par(fit_b)), nm)
cat("\nFitted parameters (", model, ")\n", sep = ""); print(round(do.call(rbind, par_list), 4))

#plot the fit check
plot_fit(val$km,
         bind_rows(data.frame(arm = arm_a, time = t_plot, S = S_dfs(t_plot, par_list[[1]])),
                   data.frame(arm = arm_b, time = t_plot, S = S_dfs(t_plot, par_list[[2]]))),
         title, ylim = ylim)

# 4. Save ------------------------------------------------------------------------
dfs_curves <- list(
  anchor   = anchor,
  model    = model,
  par      = par_list,                                   # natural scale; names identify the model
  res_t    = setNames(list(fit_a$res.t[, "est"], fit_b$res.t[, "est"]), nm),
  cov      = setNames(list(fit_a$cov, fit_b$cov), nm),   # for PSA draws
  hr_trial = unname(exp(coef(val$cox))),                 # reconstructed HR, a cross-check
  ipd      = rec$ipd,
  source   = if (anchor == "litespark") "LITESPARK-022 Panel A (investigator-assessed); IPDfromKM + generalized gamma"
  else "KEYNOTE-564 Fig. A (ITT); IPDfromKM + mixture cure Weibull",
  created  = Sys.time()
)

# Quick check plot. Run standalone it draws here; from Runall.R (output_dir exists)
# Runall draws and saves it instead, so it also appears when this script is skipped.
if (is.null(get0("output_dir", inherits = TRUE))) plot_dfs_fit(dfs_curves)

out_file <- paste0("dfs_curves_", anchor, ".rds")
saveRDS(dfs_curves, out_file)
saveRDS(dfs_curves, file.path(output_dir, out_file))
cat("\nSaved", out_file, "\n")

