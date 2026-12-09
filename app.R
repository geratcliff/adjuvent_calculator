#----------------------------------------------------------------------------------------------------------------
# RCC adjuvant treatment calculator (Shiny) - patient-level version
# For one patient, compares the three base-case strategies (placebo / no adjuvant, pembrolizumab,
# pembrolizumab + belzutifan). The patient's 2018 Leibovich PFS score sets the 5-year recurrence risk
# without adjuvant therapy; every strategy's recurrence risk is shifted from that value.
# Run from the project folder:  shiny::runApp()
# Needs, next to app.R: calc_functions.R, www/ModelStructure.png, and calculator/ with calc_base.rds,
# biomarker.cpp and run_functions.R (all three written/copied by calculator_export.R, so the engine
# always matches the base case it was exported with)
#----------------------------------------------------------------------------------------------------------------
library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(dampack)
library(Rcpp)

Rcpp::sourceCpp("calculator/biomarker.cpp")   # first launch compiles (~30 s)
source("calculator/run_functions.R")          # create_vectors()
source("calc_functions.R")

base <- load_calc_base("calculator/calc_base.rds")
self_test(base)

# Graphics (same colours as Runall.R) --------------------------------------------------------------------------
strat_labels <- c(Nothing = "Placebo (no adjuvant)", Pembro = "Pembrolizumab", Belzutifan = "Pembrolizumab + belzutifan")
ref_colors   <- setNames(c("#4A7EBB", "#E69F00", "#780606"), strat_labels)
patient_color <- "#025D42"
ui_accent     <- "#025D42"   # interface accent: kept apart from the strategy colours above

lab <- function(x) ifelse(x %in% names(strat_labels), strat_labels[x], x)

dollar <- function(x, digits = 0)
  ifelse(is.na(x), "", paste0(ifelse(x < 0, "-$", "$"), formatC(abs(x), format = "f", digits = digits, big.mark = ",")))
pct  <- function(x, digits = 0) paste0(formatC(100 * x, format = "f", digits = digits), "%")
fnum <- function(x, digits = 3) formatC(x, format = "f", digits = digits, big.mark = ",")
days_txt <- function(d) paste(formatC(round(d), format = "d", big.mark = ","), if (round(abs(d)) == 1) "day" else "days")

info_link <- function(id, style = paste0("font-size: 18px; margin-left: 6px; color: ", ui_accent, ";"))
  actionLink(inputId = id, label = NULL, icon = icon("info-circle"), style = style)

header <- function(title, info = NULL)
  card_header(style = "background: #f8f9fa;", title, if (!is.null(info)) info_link(info))
"#e2f0d9"
# UI ----------------------------------------------------------------------------------------------------------
ui <- page_fluid(
  theme = bs_theme(version = 5, primary = ui_accent),   # radio buttons, sliders, links, buttons
  title = "RCC adjuvant treatment calculator",
  tags$style(HTML("
    .page-wrap { max-width: 1200px; margin: 0 auto; padding: 16px 0 32px; }
    .res-box { border-radius: 6px; padding: 18px 12px; text-align: center; height: 100%; }
    .res-box .res-label { font-size: 1.05rem; color: #444; margin-bottom: 6px; }
    .res-box .res-value { font-size: 1.7rem; line-height: 1.25; }
    .res-box .res-sub   { font-size: .9rem; color: #555; margin-top: 6px; }
    .res-icer { background: #E7F4EE; } .res-good { background: #E7F4EE; } .res-bad { background: #f6dede; }
    .res-neutral { background: #f1f1f1; }
    .res-icon { display: inline-block; width: 1.15em; height: 1.15em; border: 2px solid currentColor;
                border-radius: 50%; font-size: .8em; line-height: 1em; vertical-align: .15em; margin-right: .2em; }
    .risk-box { background: #e8f4ef; border-radius: 6px; padding: 16px; height: 100%; }
    .risk-box .big { font-size: 2rem; line-height: 1.1; color: #00684a; }
    .slider-note { font-size: .85rem; color: #555; margin-top: -8px; }
    /* What-if table: base columns grey, adjusted columns highlighted (column numbers differ by result type) */
    .adj-icer td:nth-child(2), .adj-icer td:nth-child(4), .adj-icer td:nth-child(6),
    .adj-icer th:nth-child(2), .adj-icer th:nth-child(4), .adj-icer th:nth-child(6),
    .adj-qaly td:nth-child(2), .adj-qaly th:nth-child(2) { color: #8a8a8a; }
    .adj-icer td:nth-child(3), .adj-icer td:nth-child(5), .adj-icer td:nth-child(7),
    .adj-qaly td:nth-child(3), .adj-qaly td:nth-child(4) { background-color: #E7F4EE !important; font-weight: 600; }
    .adj-icer th:nth-child(3), .adj-icer th:nth-child(5), .adj-icer th:nth-child(7),
    .adj-qaly th:nth-child(3), .adj-qaly th:nth-child(4) { background-color: #ABD8C3 !important; }
    details.calc-section { border: 1px solid #dee2e6; border-radius: 6px; margin-top: 8px; }
    details.calc-section > summary { cursor: pointer; font-weight: 600; padding: 8px 12px; background: #f8f9fa; }
  ")),
  div(class = "page-wrap",
      h2("RCC adjuvant treatment calculator"),
      p(class = "text-muted",
        "For a patient with clear cell renal cell carcinoma after nephrectomy, compares no adjuvant therapy, ",
        "pembrolizumab, and pembrolizumab + belzutifan. Results update automatically."),

      # 1. Result type ----------------------------------------------------------------------------------------------
      card(
        header("1. What should the result focus on?", "info_type"),
        card_body(
          radioButtons("result_type", NULL, inline = TRUE, selected = "icer",
                       choiceNames = list(
                         HTML("<b>ICER / net monetary benefit</b> &nbsp;<span class='text-muted'>(balance of cost and outcomes)</span>"),
                         HTML("<b>Highest QALY</b> &nbsp;<span class='text-muted'>(outcomes only)</span>")),
                       choiceValues = list("icer", "qaly"))
        )
      ),

      # 2. Leibovich score -----------------------------------------------------------------------------------------
      card(
        header("2. Patient's risk of recurrence: 2018 Leibovich score (clear cell RCC, progression-free survival)",
               "info_leib"),
        card_body(
          layout_columns(
            col_widths = c(8, 4),
            do.call(layout_column_wrap, c(list(width = 1/3), lapply(names(leibovich_items), function(k){
              it <- leibovich_items[[k]]
              nm <- paste0(names(it$choices), " (", ifelse(it$choices > 0, "+", ""), it$choices, ")")
              selectizeInput(paste0("lv_", k), it$label, choices = setNames(as.character(it$choices), nm),
                             selected = as.character(leibovich_defaults[[k]]),
                             options = list(dropdownParent = "body"))
            }))),
            uiOutput("risk_box")
          )
        )
      ),

      # 3. Model settings -------------------------------------------------------------------------------------------
      card(
        header("3. Model settings", "info_modprop"),
        card_body(
          layout_columns(
            col_widths = c(8, 4),
            sliderInput("horizon", "Time horizon (years)", min = 1, max = base$params$horizon,
                        value = base$params$horizon, step = 1, width = "100%"),
            conditionalPanel("input.result_type == 'icer'",
                             numericInput("wtp", "Willingness to pay ($/QALY)", 100000, min = 0, step = 10000))
          )
        )
      ),

      # 4. Results --------------------------------------------------------------------------------------------------
      card(
        header("4. Results for this patient", "info_cea"),
        card_body(
          layout_columns(col_widths = c(6, 6), class = "mb-3", uiOutput("left_box"), uiOutput("decision_box")),
          tableOutput("cea_tab"),
          uiOutput("cea_note")
        )
      ),

      # 5. Recurrence-risk threshold (ICER only) --------------------------------------------------------------------
      conditionalPanel(
        "input.result_type == 'icer'",
        card(
          header("5. Recurrence-risk threshold", "info_thr"),
          card_body(plotOutput("thr_plot", height = 560))
        )
      ),

      # 6. What-if sliders ------------------------------------------------------------------------------------------
      card(
        header("What if? Adjust a treatment's cost, DFS benefit and toxicity", "info_adj"),
        card_body(
          div(class = "d-flex flex-wrap align-items-center gap-4 mb-2",
              radioButtons("adj_arm", "Treatment to adjust", inline = TRUE,
                           choices = c("Pembrolizumab" = "pembro", "Pembrolizumab + belzutifan" = "belzutifan")),
              actionButton("adj_reset", "Reset to base case", class = "btn-sm btn-outline-secondary")),
          layout_columns(
            col_widths = c(3, 3, 3, 3),
            div(sliderInput("adj_cost", "Drug cost (% of base)", 0, 200, 100, step = 5, post = "%"),
                div(class = "slider-note", uiOutput("adj_cost_txt"))),
            div(sliderInput("adj_dfs", "Recurrence hazard / DFS (% of base)", 25, 200, 100, step = 5, post = "%"),
                div(class = "slider-note", uiOutput("adj_dfs_txt"))),
            div(sliderInput("adj_atox", "Acute toxicity risk (% of base)", 0, 200, 100, step = 5, post = "%"),
                div(class = "slider-note", uiOutput("adj_atox_txt"))),
            div(sliderInput("adj_ctox", "Chronic toxicity risk (% of base)", 0, 200, 100, step = 5, post = "%"),
                div(class = "slider-note", uiOutput("adj_ctox_txt")))
          ),
          layout_columns(col_widths = c(8, 4), class = "mt-3", uiOutput("adj_tab_wrap"), uiOutput("adj_decision"))
        )
      ),

      tags$details(class = "calc-section",
                   tags$summary("Model structure"),
                   div(class = "p-3",
                       tags$img(src = "ModelStructure.png", alt = "Model Structure",
                                class = "img-fluid d-block mx-auto", style = "max-width: 800px; height: auto;"))),
      p(class = "small text-muted mt-3", textOutput("base_txt", inline = TRUE))
  )
)

# Server ------------------------------------------------------------------------------------------------------
server <- function(input, output, session){

  is_icer <- reactive(identical(input$result_type, "icer"))

  # Patient: Leibovich points -> score -> 5-yr PFS -> hazard multiplier (independent of horizon)
  lv_points <- reactive({
    p <- vapply(names(leibovich_items), function(k) as.numeric(input[[paste0("lv_", k)]]), numeric(1))
    req(!anyNA(p))
    p
  })
  patient <- reactive(patient_from_score(base, leibovich_score(lv_points())))

  # Time horizon: rerun the reference arms and the threshold grid only when it changes
  horizon  <- debounce(reactive(input$horizon), 300)
  base_h   <- reactive({ req(horizon()); with_horizon(base, horizon()) })
  mults    <- thr_mults()
  ref_grid <- reactive(ref_threshold_grid(base_h(), mults))

  wtp <- reactive({
    if (is_icer()) validate(need(is.numeric(input$wtp) && !is.na(input$wtp) && input$wtp >= 0,
                                 "Set a willingness to pay."))
    if (is.numeric(input$wtp) && !is.na(input$wtp)) input$wtp else 100000
  })

  # Unadjusted runs (WTP only changes NMB, so it is applied afterwards without rerunning)
  runs0 <- reactive(run_patient(base_h(), patient()$mult, wtp = 0))
  res   <- reactive(set_wtp(runs0(), wtp()))

  # Risk summary -------------------------------------------------------------------------------------------------
  output$risk_box <- renderUI({
    pt <- patient()
    grp <- if (pt$score <= 2) "low" else if (pt$score <= 5) "intermediate" else "high"
    div(class = "risk-box",
        div(class = "small text-muted", "Leibovich score"),
        div(class = "big", pt$score),
        if (pt$score > 15) div(class = "small text-muted", "Scores above 15 use the published 15-or-more value."),
        hr(class = "my-2"),
        div(class = "small text-muted", "5-year progression-free survival without adjuvant therapy"),
        div(class = "big", pct(pt$pfs5)),
        div(class = "mt-1", "5-year recurrence risk: ", tags$b(pct(pt$risk5))),
        div(class = "small text-muted mt-2",
            sprintf("Used as the placebo arm. Every strategy's recurrence hazard is scaled by %.2f× the trial population's.",
                    pt$mult)))
  })

  # Result boxes -------------------------------------------------------------------------------------------------
  box <- function(cls, label, value, sub = NULL)
    div(class = paste("res-box", cls), div(class = "res-label", label),
        div(class = "res-value", HTML(value)), if (!is.null(sub)) div(class = "res-sub", sub))
  # Box colour follows the choice: red if placebo (no adjuvant) is best, green if a treatment is
  tick  <- "<span class='res-icon' style='color:#2e7d32'>&#10003;</span>"
  cross <- "<span class='res-icon' style='color:#b23b3b'>&#10007;</span>"
  choice_class <- function(best) if (best == "Nothing") "res-bad" else "res-good"
  choice_mark  <- function(best) if (best == "Nothing") cross else tick
  title_with_info <- function(txt, id) tagList(txt, " ", info_link(id, "color: inherit; margin-left: 4px; text-decoration: none;"))

  output$left_box <- renderUI({
    r <- res()
    if (is_icer()){
      d <- cea_decision(r)
      t <- title_with_info("ICER", "info_icer")
      if (d$dominant)        box("res-icer", t, "Dominant", paste(lab(d$best), "costs less and gains more QALYs than every alternative"))
      else if (is.na(d$vs))  box("res-icer", t, "Lowest cost",
                                 if (!is.na(d$next_up)) sprintf("Next option: %s at %s / QALY", lab(d$next_up), dollar(d$next_icer)))
      else                   box("res-icer", t, paste0(dollar(d$icer), " / QALY"), sprintf("%s vs %s", lab(d$best), lab(d$vs)))
    } else {
      d <- qaly_decision(r)
      box("res-icer", "Quality-adjusted life years", fnum(d$qaly, 2),
          sprintf("%s, %d-year horizon (discounted)", lab(d$best), horizon()))
    }
  })

  output$decision_box <- renderUI({
    r <- res()
    t <- title_with_info("Decision", "info_decision")
    if (is_icer()){
      d <- cea_decision(r)
      box(choice_class(d$best), t, paste0(choice_mark(d$best), lab(d$best), " is cost-effective"),
          sprintf("at %s / QALY", dollar(r$wtp)))
    } else {
      d <- qaly_decision(r)
      box(choice_class(d$best), t, paste0(choice_mark(d$best), lab(d$best), ": ", days_txt(d$days), " more of full health"),
          sprintf("than %s, the next highest", lab(d$second)))
    }
  })

  # Results table ------------------------------------------------------------------------------------------------
  output$cea_tab <- renderTable({
    r <- res(); s <- r$summary
    if (is_icer()){
      ic <- r$icers
      ic$NMB   <- s$NMB[match(ic$Strategy, s$Strategy)]
      ic$Risk5 <- s$Risk5[match(ic$Strategy, s$Strategy)]
      data.frame(Strategy                 = lab(ic$Strategy),
                 `5-yr recurrence risk`   = pct(ic$Risk5),
                 `Total cost`             = dollar(ic$Cost),
                 `Total QALYs`            = fnum(ic$Effect),
                 `Incremental cost`       = dollar(ic$Inc_Cost),
                 `Incremental QALYs`      = ifelse(is.na(ic$Inc_Effect), "", fnum(ic$Inc_Effect)),
                 ICER                     = dollar(ic$ICER),
                 Status                   = c(ND = "", D = "Dominated", ED = "Ext. dominated")[ic$Status],
                 NMB                      = dollar(ic$NMB),
                 check.names = FALSE)
    } else {
      s <- s[order(-s$QALY), ]
      q0 <- s$QALY[s$Strategy == "Nothing"]
      data.frame(Strategy                         = lab(s$Strategy),
                 `5-yr recurrence risk`           = pct(s$Risk5),
                 `Total QALYs`                    = fnum(s$QALY),
                 `QALYs gained vs placebo`        = fnum(s$QALY - q0),
                 `Days of full health vs placebo` = formatC(round((s$QALY - q0) * 365.25), format = "d", big.mark = ","),
                 check.names = FALSE)
    }
  }, striped = TRUE, spacing = "s", width = "100%")

  output$cea_note <- renderUI({
    p(class = "small text-muted mb-0",
      sprintf("%d-year horizon, costs and QALYs discounted at %s per year. One day of full health = 1/365 QALY.",
              horizon(), pct(base$params$dis_rate_annual)))
  })

  # Recurrence-risk threshold plot (ICER only) --------------------------------------------------------------------
  output$thr_plot <- renderPlot({
    r    <- res(); pt <- patient()
    grid <- ref_grid()
    grid$NMB <- grid$QALY * r$wtp - grid$Cost
    pts  <- threshold_points(grid, r$wtp)
    nothing <- grid[grid$Strategy == "Nothing", c("mult", "NMB")]
    grid$dNMB  <- grid$NMB - nothing$NMB[match(grid$mult, nothing$mult)]
    grid$Label <- lab(grid$Strategy)

    opt <- grid %>% group_by(mult, risk5) %>%
      summarise(optimal = Label[which.max(NMB)], .groups = "drop") %>% arrange(risk5)
    mid <- (opt$risk5[-1] + opt$risk5[-nrow(opt)]) / 2
    opt$xmin <- c(opt$risk5[1], mid); opt$xmax <- c(mid, opt$risk5[nrow(opt)])

    d_inc <- filter(grid, Strategy != "Nothing")
    d_inc$Label <- factor(d_inc$Label, levels = unname(strat_labels[c("Pembro", "Belzutifan")]))

    # This patient: exact runs at the patient's risk
    s <- r$summary
    pt_pts <- data.frame(Label = lab(s$Strategy), risk5 = pt$risk5,
                         dNMB = s$NMB - s$NMB[s$Strategy == "Nothing"])
    pt_pts <- pt_pts[pt_pts$Label != strat_labels[["Nothing"]], ]

    trial_risk <- risk5(base, 1)
    x_rng <- range(d_inc$risk5); y_rng <- range(c(0, d_inc$dNMB, pt_pts$dNMB))
    y_pad <- diff(y_rng) * 0.06
    strip_lo <- y_rng[2] + y_pad; strip_hi <- strip_lo + y_pad * 2

    rl <- rle(opt$optimal); e <- cumsum(rl$lengths); s0 <- e - rl$lengths + 1
    strip_lab <- data.frame(xmid = (opt$xmin[s0] + opt$xmax[e]) / 2, width = opt$xmax[e] - opt$xmin[s0],
                            label = rl$values) %>% filter(width > 0.12 * diff(x_rng))
    thr_lab <- if (is.null(pts)) data.frame(Label = character(0), risk5 = numeric(0), label = character(0)) else
      transform(pts, Label = lab(Strategy), label = scales::percent(risk5, accuracy = 1))

    ggplot() +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "grey94") +
      geom_hline(yintercept = 0, colour = "grey40") +
      annotate("text", x = x_rng[1], y = 0, label = "Worth the cost ↑",
               hjust = -0.05, vjust = -0.6, size = 3.6, colour = "grey30") +
      annotate("text", x = x_rng[1], y = 0, label = "Not worth the cost ↓",
               hjust = -0.05, vjust = 1.6, size = 3.6, colour = "grey30") +
      geom_vline(xintercept = trial_risk, linetype = "dotted", colour = "grey40") +
      annotate("text", x = trial_risk, y = y_rng[1], label = sprintf("Trial population [%.0f%%]", 100 * trial_risk),
               angle = 90, hjust = 0, vjust = -0.5, size = 3.3, colour = "grey40") +
      geom_vline(xintercept = pt$risk5, colour = patient_color, linewidth = 1) +
      annotate("text", x = pt$risk5, y = y_rng[1], label = sprintf("This patient [%.0f%%]", 100 * pt$risk5),
               angle = 90, hjust = 0, vjust = 1.5, size = 3.6, colour = patient_color, fontface = "bold") +
      geom_line(data = d_inc, aes(risk5, dNMB, colour = Label), linewidth = 1.1) +
      geom_point(data = pt_pts, aes(risk5, dNMB, colour = Label), size = 3.5, shape = 21, fill = "white", stroke = 1.6) +
      geom_point(data = thr_lab, aes(risk5, 0, colour = Label), size = 3) +
      geom_text(data = thr_lab, aes(risk5, 0, label = label, colour = Label),
                vjust = -1, hjust = 0.75, size = 3.6, fontface = "bold", show.legend = FALSE) +
      geom_rect(data = opt, aes(xmin = xmin, xmax = xmax, ymin = strip_lo, ymax = strip_hi, fill = optimal),
                inherit.aes = FALSE) +
      geom_text(data = strip_lab, aes(xmid, (strip_lo + strip_hi) / 2, label = label),
                colour = "white", size = 3.5, fontface = "bold") +
      annotate("text", x = x_rng[1], y = strip_hi, label = "Best choice at this risk",
               hjust = -0.05, vjust = -0.5, size = 3.3, colour = "grey30") +
      scale_colour_manual(values = ref_colors, name = NULL) +
      scale_fill_manual(values = ref_colors, guide = "none") +
      scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02)), n.breaks = 10) +
      scale_y_continuous(labels = scales::dollar, breaks = function(l) scales::breaks_pretty()(y_rng)) +
      labs(subtitle = sprintf("Net benefit (per patient) of each treatment vs placebo at %s per QALY, %d-year horizon.",
                              dollar(r$wtp), horizon()),
           x = "5-year recurrence risk without adjuvant therapy",
           y = "Net benefit vs placebo (per patient)") +
      theme_classic(base_size = 13) +
      theme(legend.position = "bottom", plot.subtitle = element_text(colour = "grey30"))
  })

  # What-if sliders -----------------------------------------------------------------------------------------------
  adj <- debounce(reactive(list(cost = input$adj_cost / 100, dfs = input$adj_dfs / 100,
                                atox = input$adj_atox / 100, ctox = input$adj_ctox / 100)), 300)

  res_adj <- reactive({
    a <- adj(); req(!anyNA(unlist(a)), input$adj_arm)
    set_wtp(run_adjusted(base_h(), patient()$mult, 0, runs0(), input$adj_arm, a), wtp())
  })

  observeEvent(input$adj_reset, {
    for (id in c("adj_cost", "adj_dfs", "adj_atox", "adj_ctox")) updateSliderInput(session, id, value = 100)
  })

  adj_name <- reactive(names(ref_keys)[ref_keys == input$adj_arm])
  s_base <- reactive(runs0()$strats[[adj_name()]])
  s_adj  <- reactive(res_adj()$strats[[adj_name()]])
  arrow  <- " → "

  output$adj_cost_txt <- renderUI(HTML(sprintf("Per 3-month cycle: %s%s<b>%s</b>",
                                               dollar(s_base()$c_trt), arrow, dollar(s_adj()$c_trt))))
  output$adj_dfs_txt  <- renderUI(HTML(sprintf("5-yr recurrence risk: %s%s<b>%s</b>",
                                               pct(res()$summary$Risk5[res()$summary$Strategy == adj_name()], 1), arrow,
                                               pct(res_adj()$summary$Risk5[res_adj()$summary$Strategy == adj_name()], 1))))
  output$adj_atox_txt <- renderUI(HTML(sprintf("Major AE: %s%s<b>%s</b>; minor AE: %s%s<b>%s</b>",
                                               pct(s_base()$p_aTox_major), arrow, pct(s_adj()$p_aTox_major),
                                               pct(s_base()$p_aTox_minor), arrow, pct(s_adj()$p_aTox_minor))))
  output$adj_ctox_txt <- renderUI(HTML(sprintf("Chronic toxicity: %s%s<b>%s</b>",
                                               pct(s_base()$p_cTox), arrow, pct(s_adj()$p_cTox))))

  output$adj_tab_wrap <- renderUI(div(class = if (is_icer()) "adj-icer" else "adj-qaly", tableOutput("adj_tab")))

  output$adj_tab <- renderTable({
    b <- res()$summary; a <- res_adj()$summary
    a <- a[match(b$Strategy, a$Strategy), ]
    if (is_icer())
      data.frame(Strategy             = lab(b$Strategy),
                 `Cost (base)`        = dollar(b$Cost),
                 `Cost (adjusted)`    = dollar(a$Cost),
                 `QALYs (base)`       = fnum(b$QALY),
                 `QALYs (adjusted)`   = fnum(a$QALY),
                 `NMB (base)`         = dollar(b$NMB),
                 `NMB (adjusted)`     = dollar(a$NMB),
                 check.names = FALSE)
    else
      data.frame(Strategy                     = lab(b$Strategy),
                 `QALYs (base)`               = fnum(b$QALY),
                 `QALYs (adjusted)`           = fnum(a$QALY),
                 `Change (days of full health)` = formatC(round((a$QALY - b$QALY) * 365.25), format = "d", big.mark = ",", flag = "+"),
                 check.names = FALSE)
  }, striped = FALSE, bordered = TRUE, spacing = "s", width = "100%")

  output$adj_decision <- renderUI({
    b <- res(); a <- res_adj()
    if (is_icer()){
      db <- cea_decision(b)$best; da <- cea_decision(a)$best
      sub <- sprintf("at %s / QALY", dollar(b$wtp))
      word <- "cost-effective"
    } else {
      qa <- qaly_decision(a)
      db <- qaly_decision(b)$best; da <- qa$best
      sub <- sprintf("%s more of full health than %s", days_txt(qa$days), lab(qa$second))
      word <- "highest QALY"
    }
    if (db == da) box(choice_class(da), "With these changes", paste0(choice_mark(da), "Unchanged: ", lab(da), " is ", word), sub)
    else          box(choice_class(da), "With these changes",
                      paste0(choice_mark(da), "Changes: ", lab(da), " is now ", word,
                             "<br><span style='font-size:.6em'>(was ", lab(db), ")</span>"), sub)
  })

  output$base_txt <- renderText({
    i <- base$info
    sprintf("Base case: DFS anchor %s, OS anchor %s, background SMR %.3f. Exported %s from %s.",
            i$dfs_anchor, i$os_anchor, i$smr_bg, i$exported, i$results_folder)
  })

  # Info buttons -------------------------------------------------------------------------------------------------
  modal <- function(title, ...) showModal(modalDialog(title = title, ..., easyClose = TRUE, footer = modalButton("Close")))

  observeEvent(input$info_type, modal("Result type",
                                      tags$ul(
                                        tags$li(strong("ICER / net monetary benefit:"), " weighs health gained against cost. The recommended option is the one with the highest net monetary benefit (QALYs × willingness to pay − cost)."),
                                        tags$li(strong("Highest QALY:"), " ignores cost. The recommended option is the one with the most quality-adjusted life years; the result shows how many more days in full health it gives than the next best option.")
                                      )))

  observeEvent(input$info_leib, modal("2018 Leibovich score",
                                      p("Predicts progression-free survival after partial or radical nephrectomy for non-metastatic clear cell RCC. Only the progression-free survival variables are used."),
                                      p("The score's 5-year progression-free survival is taken as this patient's outcome with no adjuvant therapy (the placebo arm). Every strategy's recurrence hazard is then scaled by the same factor, so each drug keeps its trial effect relative to placebo."),
                                      p(class = "small text-muted", "Leibovich BC, et al. Predicting oncologic outcomes in renal cell carcinoma after surgery. Eur Urol 2018;73:772–780.")))

  observeEvent(input$info_modprop, modal("Model settings",
                                         tags$ul(
                                           tags$li(strong("Time horizon:"), " length of the model. All patients enter the model at 60 years old (a 10-year model ends at 70)."),
                                           tags$li(strong("Willingness to pay:"), " the most society will pay for one additional quality-adjusted life year (QALY). In the United States, thresholds commonly range from $50,000 to $150,000 per QALY, with $100,000/QALY a frequently cited benchmark. Only used for ICER / net monetary benefit results.")
                                         )))

  observeEvent(input$info_cea, modal("Results",
                                     p("Expected costs and quality-adjusted life years per patient for each strategy, for a patient with this Leibovich score."),
                                     p("The 5-year recurrence risk column shows each strategy's risk for this patient. ICER results rank strategies on both cost and health; Highest QALY results rank them on health only.")))

  observeEvent(input$info_icer, modal("Incremental cost-effectiveness ratio (ICER)",
                                      p("The additional cost per additional QALY compared with the next less costly strategy that is not dominated."),
                                      tags$ul(
                                        tags$li(strong("Dominant:"), " lower cost and more QALYs than all alternatives."),
                                        tags$li(strong("Dominated:"), " higher cost and fewer QALYs than another strategy."),
                                        tags$li(strong("Extendedly dominated:"), " a mix of two other strategies gives more QALYs at lower cost.")
                                      )))

  observeEvent(input$info_decision, modal("Decision",
                                          tags$ul(
                                            tags$li(strong("ICER / net monetary benefit:"), " the strategy with the highest net monetary benefit (WTP × QALYs − cost) at your willingness to pay."),
                                            tags$li(strong("Highest QALY:"), " the strategy with the most QALYs. Days of full health = difference in QALYs from the next highest strategy × 365. QALYs are discounted, so these are discounted days.")
                                          )))

  observeEvent(input$info_thr, modal("Recurrence-risk threshold",
                                     p("Shows how the net benefit of each treatment versus placebo changes with a patient's baseline risk of recurrence."),
                                     tags$ul(
                                       tags$li(strong("x-axis:"), " 5-year recurrence risk without adjuvant therapy. Every arm's recurrence hazard is scaled up or down; each drug's relative effect stays the same."),
                                       tags$li(strong("Lines:"), " net benefit per patient versus placebo at the current willingness to pay. Above zero, the treatment is worth its cost."),
                                       tags$li(strong("Labelled points:"), " the risk at which each treatment starts to be worth its cost."),
                                       tags$li(strong("Green line and circles:"), " this patient (from the Leibovich score)."),
                                       tags$li(strong("Top strip:"), " the best choice at each level of risk."),
                                       tags$li(strong("Dotted line:"), " risk in the trial population.")
                                     )))

  observeEvent(input$info_adj, modal("What if?",
                                     p("Change one treatment's inputs to see whether the result for this patient changes. Every slider is a percentage of the base-case value; 100% = no change."),
                                     tags$ul(
                                       tags$li(strong("Drug cost:"), " drug cost per 3-month treatment cycle."),
                                       tags$li(strong("Recurrence hazard / DFS:"), " that treatment's recurrence hazard. Below 100% = better disease-free survival."),
                                       tags$li(strong("Acute toxicity risk:"), " probability of minor and major acute adverse events (their sum is capped at 100%)."),
                                       tags$li(strong("Chronic toxicity risk:"), " probability of chronic toxicity from treatment (capped at 100%).")
                                     )))
}

shinyApp(ui, server)
