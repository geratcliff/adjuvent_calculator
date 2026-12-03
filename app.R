#----------------------------------------------------------------------------------------------------------------
# RCC adjuvant strategy calculator (Shiny)
# Compares one user-defined adjuvant strategy against Pembro, Pembro + belzutifan and Nothing,
# using the calibrated base case exported by calculator_export.R.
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
d0 <- default_inputs(base, "pembro")

# Graphics (same as Runall.R) ---------------------------------------------------------------------------------
strat_labels <- c(Nothing = "Placebo", Pembro = "Pembrolizumab", Belzutifan = "Pembrolizumab + belzutifan")
ref_colors   <- c(Placebo = "#4A7EBB", Pembrolizumab = "#E69F00", `Pembrolizumab + belzutifan` = "#780606")
new_color    <- "#009E73"

lab <- function(x) ifelse(x %in% names(strat_labels), strat_labels[x], x)
plot_colors <- function(new_name) c(ref_colors, setNames(new_color, new_name))

dollar <- function(x, digits = 0)
  ifelse(is.na(x), "", paste0(ifelse(x < 0, "-$", "$"), formatC(abs(x), format = "f", digits = digits, big.mark = ",")))

num <- function(id, label, value, step = 0.01, min = 0, max = NA)
  numericInput(id, label, value = signif(value, 6), step = step, min = min, max = max)

# Collapsible sidebar section (plain HTML <details>, no package dependency)
section <- function(title, ..., open = FALSE)
  tags$details(class = "calc-section", open = if (open) NA else NULL,
               tags$summary(title), div(class = "calc-body", ...))

# UI ----------------------------------------------------------------------------------------------------------
ui <- page_sidebar(
  title = "RCC adjuvant strategy calculator",
  fillable = FALSE,                       # let the page scroll instead of squeezing every card into one screen
  theme = bs_theme(version = 5),
  sidebar = sidebar(
    width = 370,
    "Compare a new adjuvant drug for renal cell carcinoma to previously published trials.",
    strong("Update the inputs below to match the drug information."),
    "The ICER and cost-effectiveness results update automatically.",
    textInput("name", "Adjuvant drug name", d0$name),

    tags$style(HTML("
      details.calc-section { border: 1px solid #dee2e6; border-radius: 6px; margin-bottom: 8px; }
      details.calc-section > summary { cursor: pointer; font-weight: 600; padding: 8px 12px; background: #f8f9fa;
                                       border-radius: 6px; list-style: none; }
      details.calc-section > summary::-webkit-details-marker { display: none; }
      details.calc-section > summary::before { content: '\\25B8'; display: inline-block; width: 1.2em; transition: transform .15s; }
      details.calc-section[open] > summary::before { transform: rotate(90deg); }
      details.calc-section > .calc-body { padding: 10px 12px 2px; }
    ")),
    section(
      "Work off another adjuvant treatment",
      actionButton("load_pembro", "Load Pembro", class = "btn-sm btn-outline-secondary", style = "margin-bottom: 12px;"),
      actionButton("load_bel", "Load Pembro + Belzutifan", class = "btn-sm btn-outline-secondary"),
      p(class = "small text-danger mt-2 mb-2", tags$b("Warning:"), " this will reset all input boxes.")
    ),
    section(
      "Efficacy", open = TRUE,
      num("hr", "DFS hazard ratio", d0$hr, min = 0.01),
      radioButtons("hr_ref", "Relative to",
                   c("Placebo" = "nothing", "Pembrolizumab" = "pembro"), selected = d0$hr_ref, inline = TRUE)
    ),
    section(
      "Cost and duration",
      num("c_trt", "Drug cost per 3-month cycle ($)", d0$c_trt, step = 100),
      tags$label("Planned duration (3-month cycles)", `for` = "trt_cycles", class = "form-label"),
      div(class = "d-flex align-items-center gap-2",
          tagAppendAttributes(numericInput("trt_cycles", NULL, value = d0$trt_cycles, min = 1, max = 40,
                                           step = 1, width = "90px"), style = "margin-bottom:0"),
          span("3-month cycles")),
      div(class = "text-muted small mt-1 mb-3", textOutput("dur_txt", inline = TRUE)),
      num("p_discontinue_raw", "Probability of stopping treatment early (over the course)", d0$p_discontinue_raw, max = 1)
    ),
    section(
      "Toxicity",
      tags$b("Acute minor toxicity", class = "small"),
      layout_columns(num("c_aTox_minor", "Cost ($)", d0$c_aTox_minor, step = 10),
                     num("p_aTox_minor", "Probability", d0$p_aTox_minor, max = 1)),
      tags$b("Acute major toxicity", class = "small"),
      layout_columns(num("c_aTox_major", "Cost ($)", d0$c_aTox_major, step = 100),
                     num("p_aTox_major", "Probability", d0$p_aTox_major, max = 1)),
      tags$b("Chronic toxicity from treatment", class = "small"),
      layout_columns(num("c_cTox", "Cost per cycle ($)", d0$c_cTox, step = 10),
                     num("p_cTox", "Probability", d0$p_cTox, max = 1))
    )
  ),

  tags$style(HTML("
    .res-box { border-radius: 6px; padding: 18px 12px; text-align: center; height: 100%; }
    .res-box .res-label { font-size: 1.05rem; color: #444; margin-bottom: 6px; }
    .res-box .res-value { font-size: 1.9rem; line-height: 1.2; }
    .res-box .res-sub   { font-size: .9rem; color: #555; margin-top: 6px; }
    .res-icer { background: #dbeaf5; } .res-good { background: #e2f0d9; } .res-bad { background: #f6dede; }
    .res-icon { display: inline-block; width: 1.15em; height: 1.15em; border: 2px solid currentColor;
                border-radius: 50%; font-size: .8em; line-height: 1em; vertical-align: .15em; margin-right: .2em; }
  ")),
  card(
    card_header("Model Properties", style = "background: #f8f9fa;"
                ,actionLink(
                  inputId = "info_modprop",
                  label = NULL,
                  icon = icon("info-circle"),
                  style = "font-size: 18px; margin-left: 6px; color: #0d6efd;"
                )),
    layout_columns(
      col_widths = c(9, 3),

      card(
        card_body(class = "py-3",
                  sliderInput("horizon", "Time horizon (years)", min = 1, max = base$params$horizon,
                              value = base$params$horizon, step = 1, width = "100%"))
      ),

      card(
        card_body(class = "py-3",
                  num("wtp", "Willingness to pay ($/QALY)", 100000, step = 10000))))),
  card(
    card_header("Model Structure", style = "background: #f8f9fa;"),
    card_body(
      tags$img(
        src = "ModelStructure.png",
        alt = "Model Structure",
        class = "img-fluid d-block mx-auto",
        style = "max-width: 800px; height: auto;" # Adjust max-width or remove for full card width
      )
    )
  ),

  card(
    card_header("Cost-effectiveness results", style = "background: #f8f9fa;",actionLink(
      inputId = "info_cea",
      label = NULL,
      icon = icon("info-circle"),
      style = "font-size: 18px; margin-left: 6px; color: #0d6efd;"
    )),
    layout_columns(col_widths = c(6, 6), class = "mb-3", uiOutput("icer_box"), uiOutput("decision_box")),
    tableOutput("icer_tab")
  ),
  card(card_header("Recurrence-risk threshold", style = "background: #f8f9fa;"     ,actionLink(
    inputId = "info_thr",
    label = NULL,
    icon = icon("info-circle"),
    style = "font-size: 18px; margin-left: 6px; color: #0d6efd;"
  )), plotOutput("thr_plot", height = 560)),
  card(card_header("Value-based price (at current WTP)", style = "background: #f8f9fa;"      ,actionLink(
    inputId = "info_price",
    label = NULL,
    icon = icon("info-circle"),
    style = "font-size: 18px; margin-left: 6px; color: #0d6efd;"
  )),
  layout_columns(col_widths = c(6, 6), tableOutput("price_tab"), uiOutput("price_note"))),
  p(class = "small text-muted", textOutput("base_txt", inline = TRUE))
)

# Server ------------------------------------------------------------------------------------------------------
server <- function(input, output, session){
  # Not shown in the sidebar: carried from whichever arm was loaded last (pembro at start)
  hidden_fields  <- c("vdd_ref", "u_aTox_minor", "u_aTox_major", "u_cTox", "u_itreat")
  visible_fields <- setdiff(names(d0), hidden_fields)
  hidden <- reactiveVal(d0[hidden_fields])

  set_from <- function(vals){
    for (f in setdiff(visible_fields, text_fields)) updateNumericInput(session, f, value = signif(vals[[f]], 6))
    updateRadioButtons(session, "hr_ref", selected = vals$hr_ref)
    hidden(vals[hidden_fields])
  }
  observeEvent(input$load_pembro, set_from(default_inputs(base, "pembro")))
  observeEvent(input$load_bel,    set_from(default_inputs(base, "belzutifan")))

  output$dur_txt <- renderText({
    n <- input$trt_cycles
    if (!is.numeric(n) || is.na(n)) return("")
    y <- n * 3 / 12
    sprintf("%g year%s", y, if (y == 1) "" else "s")
  })

  inp <- debounce(reactive(c(setNames(lapply(visible_fields, function(f) input[[f]]), visible_fields),
                             hidden())), 400)

  # Time horizon: rerun the reference arms and their threshold grid only when it changes
  horizon  <- debounce(reactive(input$horizon), 300)
  base_h   <- reactive({ req(horizon()); with_horizon(base, horizon()) })
  mults    <- thr_mults()
  ref_grid <- reactive(ref_threshold_grid(base_h(), mults))

  res <- reactive({
    x <- inp()
    probs <- input_problems(x)
    validate(need(length(probs) == 0, paste(probs, collapse = "\n")),
             need(is.numeric(input$wtp) && !is.na(input$wtp), "Set a willingness to pay."))
    run_calculator(x, base_h(), wtp = input$wtp)
  })

  hr_thr <- reactive({
    r <- res()
    hr_threshold(inp(), base_h(), r$wtp)
  })

  new_grid <- reactive({
    r <- res()
    threshold_grid(setNames(list(r$new_strat), r$name), base_h(), mults)
  })

  # Where the new strategy sits
  status <- reactive({
    r  <- res()
    ic <- as.data.frame(r$icers)
    s  <- r$summary
    me <- s[s$Strategy == r$name, ]; others <- s[s$Strategy != r$name, ]
    nd <- ic[ic$Status == "ND", ]; nd <- nd[order(nd$Cost), ]
    beaten_by <- others[others$Cost <= me$Cost & others$QALY >= me$QALY, ]
    list(r = r, row = ic[ic$Strategy == r$name, ],
         dominant  = me$Cost <= min(others$Cost) && me$QALY >= max(others$QALY),
         prev      = { k <- match(r$name, nd$Strategy); if (!is.na(k) && k > 1) nd$Strategy[k - 1] else NA },
         beaten_by = if (nrow(beaten_by)) beaten_by$Strategy[which.max(beaten_by$NMB)] else NA,
         best      = s$Strategy[which.max(s$NMB)])
  })

  box <- function(cls, label, value, sub = NULL)
    div(class = paste("res-box", cls), div(class = "res-label", label),
        div(class = "res-value", HTML(value)), if (!is.null(sub)) div(class = "res-sub", sub))

  output$icer_box <- renderUI({
    st <- status(); row <- st$row
    icer_title <- tagList(
      "ICER ",
      actionLink(
        inputId = "info_icer",
        label = NULL,
        icon = icon("info-circle"),
        style = "color: inherit; margin-left: 4px; text-decoration: none;"
      )
    )
    if (st$dominant)              box("res-icer", icer_title, "Dominant", "Lower cost and more QALYs than every comparator")
    else if (row$Status == "D")   box("res-icer", icer_title, "Dominated", paste("by", lab(st$beaten_by)))
    else if (row$Status == "ED")  box("res-icer", icer_title, "Extendedly dominated")
    else if (is.na(row$ICER))     box("res-icer", icer_title, "Lowest cost", "Reference strategy on the frontier")
    else                          box("res-icer", icer_title, paste0(dollar(row$ICER), " / QALY"), paste("vs", lab(st$prev)))
  })

  output$decision_box <- renderUI({
    st <- status(); r <- st$r
    tick  <- "<span class='res-icon' style='color:#2e7d32'>&#10003;</span>"
    cross <- "<span class='res-icon' style='color:#b23b3b'>&#10007;</span>"
    at <- sprintf("at %s / QALY", dollar(r$wtp))
    decision_title <- tagList(
      "Decision ",
      actionLink(
        inputId = "info_decision",
        label = NULL,
        icon = icon("info-circle"),
        style = "color: inherit; margin-left: 4px; text-decoration: none;"
      )
    )
    if (st$dominant)            box("res-good", decision_title, paste0(tick, r$name, " dominates all comparators"), at)
    else if (st$best == r$name) box("res-good", decision_title, paste0(tick, r$name, " is cost-effective"), at)
    else                        box("res-bad",  decision_title, paste0(cross, lab(st$best), " is preferred"), at)
  })

  # Cost-effectiveness table
  output$icer_tab <- renderTable({
    r  <- res()
    ic <- as.data.frame(r$icers)
    ic$NMB <- r$summary$NMB[match(ic$Strategy, r$summary$Strategy)]
    data.frame(Strategy             = lab(ic$Strategy),
               `Total cost`         = dollar(ic$Cost),
               `Total QALYs`        = formatC(ic$Effect, format = "f", digits = 3),
               `Incremental cost`   = dollar(ic$Inc_Cost),
               `Incremental QALYs`  = ifelse(is.na(ic$Inc_Effect), "", formatC(ic$Inc_Effect, format = "f", digits = 3)),
               ICER                 = dollar(ic$ICER),
               Status               = c(ND = "", D = "Dominated", ED = "Ext. dominated")[ic$Status],
               NMB                  = dollar(ic$NMB),
               check.names = FALSE)
  }, striped = TRUE, spacing = "s", width = "100%", align = "lrrrrrlr")

  # Value-based price
  output$price_tab <- renderTable({
    p <- res()$price
    data.frame(`Breaks even with`        = lab(p$Comparator),
               `Max drug cost per cycle` = ifelse(p$Max_cost_per_cycle < 0, "None (loses even if free)",
                                                  dollar(p$Max_cost_per_cycle)),
               check.names = FALSE)
  }, striped = TRUE, spacing = "s", align = "lr")

  output$price_note <- renderUI({
    r <- res(); h <- hr_thr()
    hr_txt <- if (is.na(h$hr)) h$note else
      sprintf("At the current price, it ties the best comparator at a DFS HR of <b>%.3f</b> vs %s.",
              h$hr, if (inp()$hr_ref == "nothing") "placebo" else "pembrolizumab")
    HTML(sprintf("<p class='small text-muted mb-1'>Discounted cycles on treatment: %.2f (each $1 per cycle adds $%.2f total cost).</p><p class='mb-0'>%s</p>",
                 attr(r$price, "disc_cycles_on_trt"), attr(r$price, "disc_cycles_on_trt"), hr_txt))
  })

  # Recurrence-risk threshold plot (physician-facing version from threshold_prog.R, plus the new strategy)
  output$thr_plot <- renderPlot({
    r    <- res()
    grid <- rbind(ref_grid(), new_grid())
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
    d_inc$Label <- factor(d_inc$Label, levels = c(unname(strat_labels[c("Pembro", "Belzutifan")]), r$name))
    base_risk <- risk5(base, 1)
    x_rng <- range(d_inc$risk5); y_rng <- range(c(0, d_inc$dNMB))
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
      annotate("text", x = x_rng[1], y = 0, label = "Worth the cost \u2191",
               hjust = -0.05, vjust = -0.6, size = 3.6, colour = "grey30") +
      annotate("text", x = x_rng[1], y = 0, label = "Not worth the cost \u2193",
               hjust = -0.05, vjust = 1.6, size = 3.6, colour = "grey30") +
      geom_vline(xintercept = base_risk, linetype = "dotted", colour = "grey40") +
      annotate("text", x = base_risk, y = y_rng[1], label = sprintf("Trial population [%.0f%%]", 100 * base_risk),
               angle = 90, hjust = 0, vjust = -0.5, size = 3.3, colour = "grey40") +
      geom_line(data = d_inc, aes(risk5, dNMB, colour = Label), linewidth = 1.1) +
      geom_point(data = thr_lab, aes(risk5, 0, colour = Label), size = 3) +
      geom_text(data = thr_lab, aes(risk5, 0, label = label, colour = Label),
                vjust = -1, hjust = 0.75, size = 3.6, fontface = "bold", show.legend = FALSE) +
      geom_rect(data = opt, aes(xmin = xmin, xmax = xmax, ymin = strip_lo, ymax = strip_hi, fill = optimal),
                inherit.aes = FALSE) +
      geom_text(data = strip_lab, aes(xmid, (strip_lo + strip_hi) / 2, label = label),
                colour = "white", size = 3.5, fontface = "bold") +
      annotate("text", x = x_rng[1], y = strip_hi, label = "Best choice at this risk",
               hjust = -0.05, vjust = -0.5, size = 3.3, colour = "grey30") +
      scale_colour_manual(values = plot_colors(r$name), name = NULL) +
      scale_fill_manual(values = plot_colors(r$name), guide = "none") +
      scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02)), n.breaks = 10) +
      scale_y_continuous(labels = scales::dollar, breaks = function(l) scales::breaks_pretty()(y_rng)) +
      labs(subtitle = sprintf("Net benefit (per patient) of each treatment vs placebo at %s per QALY, %d-year horizon.",
                              dollar(r$wtp), horizon()),
           x = "5-year recurrence risk without adjuvant therapy (risk group)",
           y = "Net benefit vs placebo (per patient)") +
      theme_classic(base_size = 13) +
      theme(legend.position = "bottom", plot.subtitle = element_text(colour = "grey30"))
  })

  output$base_txt <- renderText({
    i <- base$info
    sprintf("Base case: DFS anchor %s, OS anchor %s, background SMR %.3f. Exported %s from %s.",
            i$dfs_anchor, i$os_anchor, i$smr_bg, i$exported, i$results_folder)
  })

  #Info Buttons
  observeEvent(input$info_cea, {
    showModal(
      modalDialog(
        title = "Cost-Effectiveness Analysis",
        # You can put text, HTML tags, equations, or tables inside here
        p("A method for determining how strategies compare to each other based on", strong("BOTH"), "health and cost."),
        easyClose = TRUE, # Allows clicking outside the box to close it
        footer = modalButton("Close"),
        size = "m" # Options: "s", "m", "l", "xl"
      )
    )
  })

  observeEvent(input$info_modprop, {
    showModal(
      modalDialog(
        title = "Model Properties",
        # You can put text, HTML tags, equations, or tables inside here
        tags$ul(
          tags$li(strong("Time Horizon:"), " Length of the model. All participants enter the model at 60 yo. (i.e. A 10-year model ends when the participants are 70 yo)"),
          br(),
          tags$li(strong("Willingness-to-pay:"), " Represents the maximum amount ($) society is willing to pay for one additional Quality Adjusted Life Year (QALY). In the United States, thresholds commonly range from $50,000 to $150,000 per QALY, with $100,000/QALY being a frequently cited benchmark.")
        ),
        easyClose = TRUE, # Allows clicking outside the box to close it
        footer = modalButton("Close"),
        size = "m" # Options: "s", "m", "l", "xl"
      )
    )
  })

  observeEvent(input$info_icer, {
    showModal(
      modalDialog(
        title = "Incremental Cost-Effectiveness Ratio (ICER)",
        p("The ICER measures the additional cost per additional QALY gained compared to the next least expensive non-dominated strategy on the efficiency frontier."),
        tags$ul(
          tags$li(strong("Dominant:"), " Lower cost and higher QALYs than all comparators."),
          tags$li(strong("Dominated (D):"), " Higher cost and fewer QALYs than another strategy."),
          tags$li(strong("Extendedly Dominated (ED):"), " A linear combination of two other strategies yields better health outcomes at a lower cost.")
        ),
        easyClose = TRUE,
        footer = modalButton("Close")
      )
    )
  })

  observeEvent(input$info_decision, {
    showModal(
      modalDialog(
        title = "Cost-Effectiveness Decision Rule",
        p("Determines the optimal strategy at your selected Willingness-to-Pay (WTP) threshold by maximizing Net Monetary Benefit (NMB = WTP × QALYs − Cost)."),
        easyClose = TRUE,
        footer = modalButton("Close")
      )
    )
  })

  observeEvent(input$info_thr, {
    showModal(
      modalDialog(
        title = "Recurrence-risk threshold",
        p("Shows how the net benefit of each treatment versus placebo changes with a patient's baseline risk of recurrence."),
        tags$ul(
          tags$li(strong("x-axis:"), " 5-year recurrence risk without adjuvant therapy. Every arm's recurrence hazard is scaled up or down; each drug's relative effect stays the same."),
          tags$li(strong("Lines:"), " net benefit per patient versus placebo at the current willingness to pay. Above zero, the treatment is worth its cost."),
          tags$li(strong("Labelled points:"), " the risk at which each treatment starts to be worth its cost."),
          tags$li(strong("Top strip:"), " the best choice at each level of risk."),
          tags$li(strong("Dotted line:"), " risk in the trial population.")
        ),
        easyClose = TRUE,
        footer = modalButton("Close")
      )
    )
  })

  observeEvent(input$info_price, {
    showModal(
      modalDialog(
        title = "Value-based price",
        p("The highest drug cost per 3-month cycle at which the new drug still matches each comparator's net monetary benefit at the current willingness to pay. Below that price, the new drug is the better value."),
        tags$ul(
          tags$li(strong("None (loses even if free):"), " the new drug gains too few QALYs to beat that comparator at any price."),
          tags$li(strong("Best comparator:"), " the price needed to be the cost-effective choice overall.")
        ),
        p("The note beside the table gives the hazard ratio at which the new drug ties the best comparator at the price you entered."),
        easyClose = TRUE,
        footer = modalButton("Close")
      )
    )
  })

}

shinyApp(ui, server)
