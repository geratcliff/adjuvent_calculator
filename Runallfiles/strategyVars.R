#function to linearize probabilities ------------------------------------------------------------------
linearize = function(p, years){
  r <- (-log(1-p)/years)*(3/12)
  y=1-exp(-r)
  return(y)
}


#function for all cause death ------------------------------------------------------------------
deathtableqtr = function(i.age, smr = 1, smr_years = Inf){
  library(tidyverse)
  lt <- read_csv("Runallfiles/2022DeathTable.csv")

  lt_clean <- lt %>%
    filter(age >= i.age, age <= 100) %>%
    mutate(p_die = 1 - (1 - qx)^0.25) %>%
    select(index = age, p_die)
  afn_rdie <- approxfun(lt_clean$index, lt_clean$p_die)

  idx    <- seq(i.age, 100, by = 0.25)
  p_base <- afn_rdie(idx)
  smr_t  <- if_else(idx < i.age + smr_years, smr, 1)

  lt_M <- tibble(
    index = idx,
    p_die = 1 - (1 - p_base)^smr_t   # rate scaling: same as 1 - (1 - qx)^(0.25 * smr)
  )
  return(lt_M)
}

#List of 5 Year probabilities of progression ------------------------------------------------------------------
fiveyr_prog = list(
  p_prog_truepos_pembro = 0.89,
  p_prog_falseneg = 0.999999999,
  p_prog_falsepos = 0,
  p_prog_trueneg = 0,
  p_prog_truepos_bel = 0.837
)


# Derive belzutifan per-cycle progression probability from pembro's
#   method = "diff": subtract absolute risk difference at a landmark (original approach: 7.2 pp at 30 mo)
#   method = "hr":   multiply pembro hazard by the DFS hazard ratio
bel_from_pembro = function(p_cycle_pembro, method = c("diff", "hr"),
                           diff = 0.072, landmark_months = 30,
                           hr = 0.72, cycle_months = 3){
  method <- match.arg(method)
  h_pem <- -log(1 - p_cycle_pembro) / cycle_months          # monthly hazard

  h_bel <- switch(method,
                  hr   = h_pem * hr,
                  diff = {
                    p_bel_lm <- (1 - exp(-h_pem * landmark_months)) - diff
                    if (p_bel_lm <= 0) stop("diff exceeds pembro risk at landmark")
                    -log(1 - p_bel_lm) / landmark_months
                  })

  1 - exp(-h_bel * cycle_months)
}
#Model Parameters ------------------------------------------------------------------
params <- list(
  pop = 300,                                #Population Size
  age.i = 60,                             #Initial Age of Population
  horizon = 50, #50,                           #Years of Model
  time_adjust = 12/3,                      #Adjustment for non-annual models (3 months)
  dis_rate_annual = 0.03,                  #Discount rate
  strategy_names = c("Biomarker_Pembro",
                     "Pembro",
                     "Biomarker_Belzutifan",
                     "Belzutifan",
                     "Nothing"),
  statenames = c("treat",
                 "no_prog",
                 "prog_trt1",
                 "prog_trt2",
                 "prog_trt3",
                 "prog_trt4",
                 "prog_trt5",
                 "prog_trt6",
                 "prog_trt7",
                 "prog_trt8",
                 "prog",
                 "no_prog_ctox",
                 "prog_ctox",
                 "disease_die",
                 "ac_death"),
  prev_biomarker = 0.13883,
  sens = 0.143,
  spec = 1.0,

  #Progression Curves
  hr_keynote = 0.72,   #if using litespark
  hr_litespark = 0.72,   #if using keynote
  dfs_gap_month = 30,
  prog_cutoff_cycle = 20,
  p_prog_cutoff = 0,

  #Overall Survival/ death probabilities
  hr_os_litespark = 0.78, #litespark
  smr_bg       = 1,    # multiplier on background mortality rate (calibrated below)
  smr_bg_years = 5,    # years the SMR applies; set 5 to revert to life table after trial window
  target_cancer_share = 0.56,   # pembro, 5 years; NULL = skip
  target_cycle        = 20     # 5 years = 20 quarterly cycles


)

params <-
  with(params,{
    modifyList(params,list(
      cycles = horizon * time_adjust,
      n_healthstates = length(statenames),
      dis_rate = (1 + dis_rate_annual)^(1/time_adjust) - 1
    ))})


#Assign values that differ between pembro, bel, and placebo ------------------------------------------------------------------

pembro = list(
  c_test = 4158.40,
  c_aTox_minor = 266.57,
  c_aTox_major = 9940.50,
  c_pembro = 12211.43*(13/3),
  c_surv = 3027.31/4,
  c_prog = 63630,
  c_cTox = 0.3,
  p_discontinue_raw = 0.233,
  p_aTox_minor = 0.602,
  p_aTox_major = 0.189,
  p_cTox = 0.50,
  u_aTox_minor = 0.8,
  u_aTox_major = 0.71,
  u_itreat = 1,
  u_surv = 0.9,
  u_prog = 0.75,
  u_cTox = 0.85
)

bel = list(
  c_test = 4158.40,
  c_aTox_minor = 266.57,
  c_aTox_major = 9940.50,
  c_bel = 33290.00,
  c_surv = 3027.31/4,
  c_prog = 63630,
  c_cTox = 0.3,
  p_discontinue_raw = 0.266,
  p_aTox_minor = 0.544,
  p_aTox_major = 0.422,
  p_cTox = 0.50,
  u_aTox_minor = 0.8,
  u_aTox_major = 0.71,
  u_itreat = 1,
  u_surv = 0.9,
  u_prog = 0.75,
  u_cTox = 0.85
)

placebo = list(
  c_test = 0,
  c_aTox_minor = 266.57,
  c_aTox_major = 9940.50,
  c_surv = 3027.31/4,
  c_prog_trt = 116546,
  c_prog = 63630,
  p_aTox_minor = 0.522,
  p_aTox_major = 0.012,
  p_discontinue_raw= 0.412,
  u_aTox_minor = 0.8,
  u_aTox_major = 0.71,
  u_itreat = 1,
  u_surv = 0.9,
  u_prog = 0.75,
  u_cTox = 0.86
)

#variables set by strategy ------------------------------------------------------------------
set_strategies = function(pembro, bel, placebo, fiveyr_prog, prog_vecs){
  strategies <- list(
    # bio_tp_pem =c(pembro, list(
    #   trtment = TRUE,
    #   test = TRUE,
    #   c_trt = pembro$c_pembro,
    #   p_prog = linearize(fiveyr_prog$p_prog_truepos_pembro,5),
    #   p_discontinue= linearize(pembro$p_discontinue_raw, 1)
    # )),
    #
    # bio_fp_pem =c(pembro, list(
    #   trtment = TRUE,
    #   test = TRUE,
    #   c_trt = pembro$c_pembro,
    #   p_prog = 0,
    #   p_discontinue= linearize(pembro$p_discontinue_raw, 1)
    # )),
    #
    # bio_tn_pem = c(placebo, list(
    #   trtment = FALSE,
    #   test = TRUE,
    #   p_prog =  linearize(fiveyr_prog$p_prog_trueneg,5)
    # )),
    #
    # bio_fn_pem = c(placebo, list(
    #   trtment = FALSE,
    #   test = TRUE,
    #   p_prog =  linearize(fiveyr_prog$p_prog_falseneg,5)
    # )),

    pembro = c(pembro, list(
      trtment = TRUE,
      test = FALSE,
      c_trt = pembro$c_pembro,
      p_prog =  prog_vecs$pembro,
      p_discontinue= linearize(pembro$p_discontinue_raw, 0.75)
    )),

    # bio_tp_bel =c(bel, list(
    #   trtment = TRUE,
    #   test = TRUE,
    #   c_trt = pembro$c_pembro + bel$c_bel,
    #   p_prog = bel_from_pembro(linearize(fiveyr_prog$p_prog_truepos_pembro, 5)), #linearize(fiveyr_prog$p_prog_truepos_bel,5),
    #   p_discontinue= linearize(bel$p_discontinue_raw, 1)
    # )),
    #
    # bio_fp_bel =c(bel, list(
    #   trtment = TRUE,
    #   test = TRUE,
    #   c_trt = pembro$c_pembro + bel$c_bel,
    #   p_prog = 0,
    #   p_discontinue= linearize(bel$p_discontinue_raw, 1)
    # )),
    #
    # bio_tn_bel = c(placebo, list(
    #   trtment = FALSE,
    #   test = TRUE,
    #   p_prog =  linearize(fiveyr_prog$p_prog_trueneg,5)
    # )),
    #
    # bio_fn_bel = c(placebo, list(
    #   trtment = FALSE,
    #   test = TRUE,
    #   p_prog =  linearize(fiveyr_prog$p_prog_falseneg,5)
    # )),

    belzutifan = c(bel, list(
      trtment = TRUE,
      test = FALSE,
      c_trt = pembro$c_pembro + bel$c_bel,
      p_prog = prog_vecs$belzutifan,
      p_discontinue= linearize(bel$p_discontinue_raw, 0.75)
    )),

    nothing = c(placebo, list(
      trtment = FALSE,
      test = FALSE,
      p_prog = prog_vecs$nothing,
      p_discontinue= linearize(placebo$p_discontinue_raw, 1.75)
    ))
  )

  return(strategies)
}
