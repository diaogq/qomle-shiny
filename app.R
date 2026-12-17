## qomle Shiny application
## Reconstruct means and standard deviations from reported quantiles.

options(stringsAsFactors = FALSE)

library(shiny)
library(qomle)

if (!identical(as.character(utils::packageVersion("qomle")), "0.5.3")) {
  stop("This application requires qomle version 0.5.3.")
}

distribution_labels <- c(
  normal = "Normal",
  lognormal = "Log-normal",
  shifted_lognormal = "Shifted log-normal",
  sqrtnormal = "Square-root normal",
  shifted_sqrtnormal = "Shifted square-root normal",
  cubertnormal = "Cubic-root normal",
  shifted_cubertnormal = "Shifted cubic-root normal",
  exponential = "Exponential",
  shifted_exponential = "Shifted exponential",
  gamma = "Gamma",
  shifted_gamma = "Shifted gamma",
  weibull = "Weibull",
  shifted_weibull = "Shifted Weibull",
  beta = "Beta",
  location_scale_beta = "Location-scale beta",
  kumaraswamy = "Kumaraswamy",
  logitnormal = "Logit-normal",
  probitnormal = "Probit-normal",
  loglognormal = "Log-log-normal",
  cloglognormal = "Complementary-log-log normal",
  unit_weibull = "Unit Weibull",
  unit_gamma = "Unit gamma"
)
available <- available_distributions()
distribution_choices <- stats::setNames(available, distribution_labels[available])

method_labels <- c(
  Hozo2005 = "Hozo (2005)", Wan2014 = "Wan et al. (2014)",
  Luo2018 = "Luo et al. (2018)",
  Shi2020_normal = "Shi et al. (2020), normal",
  Shi2020_lognormal = "Shi et al. (2020), log-normal",
  McGrath2020_QE = "McGrath et al. (2020), QE",
  McGrath2020_BC = "McGrath et al. (2020), Box-Cox",
  Cai2021_MLN = "Cai et al. (2021), MLN",
  Tang2026_wQE = "Tang et al. (2026), wQE",
  Tang2026_MDE = "Tang et al. (2026), MDE"
)
methods_available <- available_methods()
method_choices <- stats::setNames(methods_available, method_labels[methods_available])

scenario_defaults <- list(
  quantiles = "1.10, 1.95, 3.42",
  range = "0.35, 1.95, 11.80",
  five = "0.35, 1.10, 1.95, 3.42, 11.80"
)

scenario_description <- function(scenario) {
  switch(scenario,
    quantiles = "Enter Q1, median, and Q3 in increasing order.",
    range = "Enter minimum, median, and maximum in increasing order.",
    five = "Enter minimum, Q1, median, Q3, and maximum in increasing order."
  )
}

parse_numbers <- function(text) {
  pieces <- trimws(unlist(strsplit(text, "[,;[:space:]]+")))
  pieces <- pieces[nzchar(pieces)]
  values <- suppressWarnings(as.numeric(pieces))
  if (!length(values) || anyNA(values))
    stop("Reported values must be numeric and separated by commas or spaces.")
  values
}

expected_length <- function(scenario) if (identical(scenario, "five")) 5L else 3L

format_number <- function(x, digits = 5L) {
  ifelse(is.finite(x), formatC(x, digits = digits, format = "fg", flag = "#"), "NA")
}

ui <- fluidPage(
  tags$head(
    tags$style(HTML(" 
      body { background: #f5f7fa; color: #1f2933; }
      .navbar-brand, h1, h2, h3, h4 { color: #123b5d; }
      .app-header { background: linear-gradient(120deg,#123b5d,#2878a8); color:white;
                    padding:22px 28px; margin:0 -15px 20px; }
      .app-header h2 { color:white; margin:0 0 6px; font-weight:650; }
      .app-header p { margin:0; opacity:.93; font-size:16px; }
      .well { background:white; border:0; box-shadow:0 2px 10px rgba(20,50,70,.08); }
      .summary-card { background:white; border-left:5px solid #2878a8; border-radius:4px;
                      padding:14px 16px; margin-bottom:12px;
                      box-shadow:0 2px 8px rgba(20,50,70,.08); }
      .summary-label { color:#607080; font-size:12px; text-transform:uppercase;
                       letter-spacing:.05em; }
      .summary-value { color:#123b5d; font-size:24px; font-weight:650; }
      .help-note { color:#586a78; font-size:12px; line-height:1.45; }
      .status-ok { color:#18794e; font-weight:600; }
      .status-warn { color:#9a6700; font-weight:600; }
      table { background:white; }
      .btn-primary { background:#176b98; border-color:#176b98; }
      .nav-tabs>li.active>a { color:#123b5d; font-weight:600; }
      .shiny-output-error-validation { color:#a61b1b; font-weight:600; }
      .shiny-html-output { overflow-x:auto; }
      .shiny-html-output table { min-width:760px; }
    "))
  ),
  div(class = "app-header",
      h2("qomle 0.5.3"),
      p("Order-statistic likelihood reconstruction of means and standard deviations from reported quantiles")),
  sidebarLayout(
    sidebarPanel(width = 4,
      h4("Reported summary"),
      numericInput("n", "Sample size", value = 101, min = 3, step = 1),
      selectInput("scenario", "Available statistics",
        choices = c("Q1, median, Q3 (Q3)" = "quantiles",
                    "Minimum, median, maximum (R3)" = "range",
                    "Five-number summary (F5)" = "five")),
      textInput("quantiles", "Reported values", value = scenario_defaults$quantiles),
      uiOutput("scenario_help"),
      hr(),
      h4("Candidate models"),
      selectizeInput("distributions", "Distributions", choices = distribution_choices,
        selected = c("normal", "lognormal", "weibull", "gamma",
                     "shifted_lognormal", "shifted_weibull", "shifted_gamma"),
        multiple = TRUE, options = list(plugins = list("remove_button"))),
      fluidRow(
        column(6, selectInput("criterion", "Selection", c("BIC", "AIC"), selected = "BIC")),
        column(6, selectInput("engine", "Engine", c("C++" = "cpp", "R" = "R"), selected = "cpp"))
      ),
      checkboxInput("use_bound", "Apply SD/IQR bound", value = TRUE),
      conditionalPanel("input.use_bound",
        numericInput("sd_iqr_bound", "Maximum fitted SD / reported IQR", value = 3,
                     min = 0.01, step = 0.5)),
      checkboxInput("allow_boundary", "Allow boundary fits in selection", value = FALSE),
      advanced <- tags$details(
        tags$summary("Optimization controls"),
        numericInput("maxit", "Maximum iterations", value = 2000, min = 100, step = 100),
        numericInput("reltol", "Relative tolerance", value = 1e-8, min = 1e-12, step = 1e-8),
        selectInput("n_starts", "Optimization starts", choices = 1:3, selected = 3)
      ),
      br(),
      actionButton("fit", "Fit candidate models", class = "btn-primary", width = "100%"),
      br(), br(),
      div(class="help-note",
        "The default boundary policy is conservative. The SD/IQR bound applies only to Q3 and F5 summaries and exempts the normal model.")
    ),
    mainPanel(width = 8,
      tabsetPanel(id = "tabs",
        tabPanel("Reconstruction",
          br(), uiOutput("fit_cards"),
          uiOutput("fit_message"),
          h4("Candidate-model diagnostics"),
          tableOutput("candidate_table"),
          plotOutput("candidate_plot", height = "360px"),
          downloadButton("download_candidates", "Download candidate fits")
        ),
        tabPanel("Published methods",
          br(),
          selectizeInput("methods", "Methods to compare", choices = method_choices,
            selected = methods_available, multiple = TRUE,
            options = list(plugins = list("remove_button"))),
          selectizeInput("qe_distributions", "QE/Tang candidate library",
            choices = distribution_choices,
            selected = c("normal", "lognormal", "gamma", "weibull"),
            multiple = TRUE, options = list(plugins = list("remove_button"))),
          fluidRow(
            column(3, selectInput("tang_selection", "Tang selection loss",
                                  c("Squared error"="sse", "Absolute error"="sae"))),
            column(3, checkboxInput("reference_mc_defaults",
                                    "Use published-reference MC defaults", TRUE)),
            column(3, numericInput("n_mc", "Custom BC/MLN Monte Carlo size", value=100000,
                                   min=1000, step=10000)),
            column(3, numericInput("method_seed", "Random seed", value=20261213, min=1))
          ),
          helpText("With published-reference defaults, BC uses n + 1000 Monte Carlo draws and MLN uses 10,000, matching estmeansd and the qomle validation report. Clear the checkbox to use the custom size for both methods."),
          actionButton("compare", "Run published methods", class="btn-primary"),
          br(), br(), tableOutput("method_table"),
          downloadButton("download_methods", "Download comparisons")
        ),
        tabPanel("Bootstrap inference",
          br(),
          fluidRow(
            column(3, numericInput("B", "Bootstrap samples", value = 500, min = 20, step = 50)),
            column(3, numericInput("level", "Confidence level", value = 0.95,
                                   min = 0.5, max = 0.999, step = 0.01)),
            column(3, selectInput("interval", "Interval",
              c("Wald: additive mean, log-scale SD (recommended)"="wald_log_sd",
                "Wald: additive for mean and SD"="wald_additive",
                "Bias-corrected percentile"="bias_corrected",
                "Percentile"="percentile", "Basic"="basic"))),
            column(3, numericInput("boot_seed", "Random seed", value = 2026, min = 1))
          ),
          checkboxInput("refit_selection", "Repeat candidate selection in every bootstrap sample", TRUE),
          actionButton("bootstrap", "Run bootstrap", class="btn-primary"),
          div(class="help-note",
              "Bootstrap samples are generated once. Changing the confidence level or interval method recalculates endpoints from the stored replicates without rerunning the bootstrap. The recommended Wald option matches Simulation Study 4: an additive interval for the mean and a positive log-scale interval for the SD."),
          br(), br(), uiOutput("bootstrap_status"),
          tableOutput("bootstrap_table"),
          h4("Selection frequencies"), tableOutput("selection_table"),
          plotOutput("bootstrap_plot", height="340px"),
          downloadButton("download_bootstrap", "Download bootstrap replicates")
        ),
        tabPanel("Guide",
          br(),
          h3("How to use the application"),
          tags$ol(
            tags$li("Choose the reported-summary scenario and enter the values in increasing order."),
            tags$li("Choose a scientifically plausible candidate set. Avoid using every family without subject-matter justification."),
            tags$li("Fit the models and inspect the complete candidate table, not only the selected distribution."),
            tags$li("Optionally compare published estimators and run selection-refitting bootstrap inference."),
            tags$li("Download the numerical outputs for reporting and sensitivity analysis.")
          ),
          h4("Important interpretation"),
          p("For integer ranks, qomle uses a finite-sample order-statistic likelihood. For interpolated sample quantiles, it uses a rank-based working likelihood. AIC and BIC are therefore working model-selection criteria in the latter setting."),
          p("Several families can imply similar reported quantiles but different tails and moments. Candidate distributions should be prespecified using clinical, historical, or scientific knowledge."),
          h4("Scenarios"),
          tags$ul(
            tags$li(strong("Q3:"), " Q1, median, Q3."),
            tags$li(strong("R3:"), " minimum, median, maximum."),
            tags$li(strong("F5:"), " minimum, Q1, median, Q3, maximum.")
          ),
          h4("Software"),
          p("This application uses qomle 0.5.3. The C++ engine is the default; the R engine is retained as a reference implementation."),
          h3("About & Citation"),
          h4("Manuscript"),
          p(em("Reconstructing Means and Standard Deviations from Reported Quantiles: An Order-Statistic Likelihood Framework")),
          tags$ul(
            tags$li(strong("Guoqing Diao"),
                    ", Department of Biostatistics and Bioinformatics, The George Washington University, Washington, DC, USA"),
            tags$li(strong("Margaret Gamalo"),
                    ", Global Product Development, Pfizer Inc., Collegeville, PA, USA; ",
                    tags$a(href = "mailto:Margaret.Gamalo@pfizer.com",
                           "Margaret.Gamalo@pfizer.com"))
          ),
          p(strong("Corresponding author: "),
            tags$a(href = "mailto:gdiao@gwu.edu", "gdiao@gwu.edu")),
          p(strong("qomle package and Shiny app maintainer: "),
            "Guoqing Diao (",
            tags$a(href = "mailto:gdiao@gwu.edu", "gdiao@gwu.edu"), ")"),
          p(strong("Provisional manuscript citation: "),
            "Diao G, Gamalo M. Reconstructing means and standard deviations from reported quantiles: an order-statistic likelihood framework. Unpublished manuscript, 2026."),
          h4("R package"),
          p("Authors: Guoqing Diao and Margaret Gamalo. Maintainer: Guoqing Diao."),
          p(strong("Package citation: "),
            "Diao G, Gamalo M. qomle: Likelihood-Based Moment Estimation from Quantiles and Order Statistics. R package version 0.5.3, 2026."),
          p("The package citation is also available in R by running ",
            tags$code('citation("qomle")'), "."),
          h4("Implemented comparison methods"),
          p("When reporting results from an implemented published comparison method, please cite the method's original publication in addition to qomle. Full references and implementation provenance are provided in the package file ",
            tags$code("REFERENCES.md"), ".")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  fit_result <- reactiveVal(NULL)
  method_result <- reactiveVal(NULL)
  bootstrap_result <- reactiveVal(NULL)

  observeEvent(input$scenario, {
    updateTextInput(session, "quantiles", value = scenario_defaults[[input$scenario]])
    if (identical(input$scenario, "range")) updateCheckboxInput(session, "use_bound", value = FALSE)
  }, ignoreInit = TRUE)

  output$scenario_help <- renderUI(
    div(class = "help-note", scenario_description(input$scenario))
  )

  validated_inputs <- reactive({
    q <- parse_numbers(input$quantiles)
    req_len <- expected_length(input$scenario)
    validate(
      need(length(q) == req_len,
           sprintf("This scenario requires exactly %d reported values.", req_len)),
      need(all(diff(q) > 0), "Reported values must be strictly increasing."),
      need(length(input$distributions) > 0, "Select at least one candidate distribution."),
      need(input$n >= req_len, "Sample size is too small for the reported summary.")
    )
    list(
      n = as.integer(input$n), q = q, scenario = input$scenario,
      distributions = input$distributions, criterion = input$criterion,
      engine = input$engine,
      bound = if (isTRUE(input$use_bound) && input$scenario != "range") input$sd_iqr_bound else Inf,
      allow_boundary = isTRUE(input$allow_boundary),
      control = list(maxit = as.integer(input$maxit), reltol = input$reltol,
                     n_starts = as.integer(input$n_starts))
    )
  })

  observeEvent(input$fit, {
    args <- validated_inputs()
    bootstrap_result(NULL)
    method_result(NULL)
    result <- tryCatch(
      withProgress(message = "Fitting candidate distributions", value = 0.2, {
        ans <- fit_quantile_moments(
          n = args$n, quantiles = args$q, scenario = args$scenario,
          distributions = args$distributions, criterion = args$criterion,
          sd_iqr_bound = args$bound, engine = args$engine,
          allow_boundary = args$allow_boundary, control = args$control
        )
        incProgress(0.8)
        ans
      }),
      error = function(e) structure(list(message = conditionMessage(e)), class = "app_error")
    )
    fit_result(result)
  })

  output$fit_cards <- renderUI({
    fit <- fit_result()
    req(fit)
    if (inherits(fit, "app_error")) return(NULL)
    fluidRow(
      column(4, div(class="summary-card", div(class="summary-label", "Selected distribution"),
                    div(class="summary-value", distribution_labels[[fit$selected]] %||% fit$selected))),
      column(4, div(class="summary-card", div(class="summary-label", "Reconstructed mean"),
                    div(class="summary-value", format_number(fit$estimate[["mean"]])))),
      column(4, div(class="summary-card", div(class="summary-label", "Reconstructed SD"),
                    div(class="summary-value", format_number(fit$estimate[["sd"]]))))
    )
  })

  output$fit_message <- renderUI({
    fit <- fit_result(); req(fit)
    if (inherits(fit, "app_error"))
      return(div(class="alert alert-danger", fit$message))
    row <- fit$fits[fit$fits$distribution == fit$selected, , drop=FALSE]
    notes <- character()
    if (isTRUE(row$boundary[1])) notes <- c(notes, "The selected fit is at or near a support boundary.")
    if (is.finite(fit$sd_iqr_bound))
      notes <- c(notes, sprintf("The SD/IQR eligibility bound was %g.", fit$sd_iqr_bound))
    if (!length(notes)) div(class="status-ok", "Fit completed successfully.")
    else div(class="alert alert-warning", paste(notes, collapse=" "))
  })

  candidate_data <- reactive({
    fit <- fit_result(); req(fit); validate(need(!inherits(fit,"app_error"), fit$message))
    z <- fit$fits
    z$selected <- z$distribution == fit$selected
    z <- z[order(z[[fit$criterion]], na.last=TRUE), ]
    z
  })

  output$candidate_table <- renderTable({
    z <- candidate_data()
    keep <- intersect(c("selected","distribution","mean","sd","logLik","AIC","BIC",
                        "sd_IQR_ratio","sd_IQR_admissible","boundary","convergence","eligible","message"), names(z))
    z[, keep, drop=FALSE]
  }, striped=TRUE, bordered=TRUE, hover=TRUE, digits=5, na="--")

  output$candidate_plot <- renderPlot({
    z <- candidate_data()
    metric <- z[[input$criterion]]
    ok <- is.finite(metric)
    validate(need(any(ok), "No finite information-criterion values are available."))
    zz <- z[ok, , drop=FALSE]
    delta <- zz[[input$criterion]] - min(zz[[input$criterion]])
    ord <- order(delta, decreasing=TRUE)
    cols <- ifelse(zz$distribution[ord] == fit_result()$selected, "#176b98",
                   ifelse(zz$eligible[ord], "#8eb8ce", "#c9cdd1"))
    par(mar=c(5, max(8, min(18, max(nchar(zz$distribution))+2)), 2, 1))
    barplot(delta[ord], names.arg=zz$distribution[ord], horiz=TRUE,
            las=1, col=cols, border=NA, xlab=paste0("Delta ", input$criterion),
            main=paste0("Delta ", input$criterion, " by candidate distribution"))
    legend("bottomright", fill=c("#176b98","#8eb8ce","#c9cdd1"), border=NA,
           legend=c("Selected","Eligible","Ineligible"), bty="n")
  })

  observeEvent(input$compare, {
    args <- validated_inputs()
    validate(need(length(input$methods)>0, "Select at least one published method."),
             need(length(input$qe_distributions)>0, "Select at least one QE/Tang candidate family."))
    result <- tryCatch(
      withProgress(message="Running published methods", value=.1, {
        method_args <- list(
          n=args$n, quantiles=args$q, scenario=args$scenario,
          qe_distributions=input$qe_distributions,
          seed=as.integer(input$method_seed)
        )
        if (!isTRUE(input$reference_mc_defaults))
          method_args$n_mc <- as.integer(input$n_mc)
        ## The startup check installs the current interface. This conditional
        ## remains as a defensive fallback for locked or managed R libraries.
        if ("tang_selection" %in%
            names(formals(qomle::estimate_published_methods)))
          method_args$tang_selection <- input$tang_selection
        ## Run each method separately with the same seed. This makes stochastic
        ## BC/MLN estimates invariant to the selected method list and its order,
        ## and matches the package-validation report's one-method-at-a-time
        ## comparisons with the reference packages.
        ans <- do.call(rbind, lapply(input$methods, function(method_id) {
          one_method_args <- method_args
          one_method_args$methods <- method_id
          do.call(qomle::estimate_published_methods, one_method_args)
        }))
        rownames(ans) <- NULL
        incProgress(.9); ans
      }), error=function(e) structure(list(message=conditionMessage(e)), class="app_error")
    )
    method_result(result)
  })

  output$method_table <- renderTable({
    x <- method_result(); req(x); validate(need(!inherits(x,"app_error"), x$message))
    x
  }, striped=TRUE, bordered=TRUE, hover=TRUE, digits=5, na="--")

  observeEvent(input$bootstrap, {
    fit <- fit_result()
    validate(need(!is.null(fit), "Fit the candidate models first."),
             need(!inherits(fit,"app_error"), "The candidate fit must succeed before bootstrapping."))
    result <- tryCatch(
      withProgress(message="Running parametric bootstrap", value=0, {
        ans <- bootstrap_quantile_moments(
          fit, B=as.integer(input$B), level=.95, interval="percentile",
          refit_selection=isTRUE(input$refit_selection), seed=as.integer(input$boot_seed),
          control=list(maxit=as.integer(input$maxit), reltol=input$reltol,
                       n_starts=as.integer(input$n_starts)), min_success=.8
        )
        incProgress(1); ans
      }), error=function(e) structure(list(message=conditionMessage(e)), class="app_error")
    )
    bootstrap_result(result)
  })

  output$bootstrap_status <- renderUI({
    b <- bootstrap_result(); req(b)
    if (inherits(b,"app_error")) return(div(class="alert alert-danger", b$message))
    cls <- if (b$success_rate >= .9) "status-ok" else "status-warn"
    div(class=cls, sprintf(paste0("%d of %d bootstrap samples succeeded (%.1f%%). ",
      "The displayed %.1f%% %s interval is calculated from these stored replicates."),
      b$successful, b$B, 100*b$success_rate, 100*input$level,
      switch(input$interval,
             wald_log_sd="Wald (additive mean, log-scale SD)",
             wald_additive="additive Wald",
             percentile="percentile", basic="basic",
             bias_corrected="bias-corrected percentile")))
  })

  displayed_bootstrap_ci <- reactive({
    b <- bootstrap_result(); req(b)
    validate(need(!inherits(b,"app_error"), b$message))
    if (input$interval %in% c("wald_log_sd", "wald_additive")) {
      alpha <- 1 - input$level
      z <- stats::qnorm(1 - alpha/2)
      estimate <- b$estimate[c("mean", "sd")]
      se <- b$se[c("mean", "sd")]
      ci <- cbind(lower = estimate - z*se, upper = estimate + z*se)
      if (identical(input$interval, "wald_log_sd")) {
        validate(
          need(is.finite(estimate[["sd"]]) && estimate[["sd"]] > 0,
               "A positive SD estimate is required for the log-scale Wald interval."),
          need(is.finite(se[["sd"]]) && se[["sd"]] >= 0,
               "A finite bootstrap SE is required for the log-scale Wald interval.")
        )
        log_se <- se[["sd"]] / estimate[["sd"]]
        ci["sd", ] <- estimate[["sd"]] * exp(c(-1, 1) * z * log_se)
      }
      ci
    } else {
      stats::confint(b, level=input$level, interval=input$interval)
    }
  })

  output$bootstrap_table <- renderTable({
    b <- bootstrap_result(); req(b); validate(need(!inherits(b,"app_error"), b$message))
    ci <- displayed_bootstrap_ci()
    data.frame(
      estimand=c("Mean","SD"), estimate=unname(b$estimate[c("mean","sd")]),
      bootstrap_se=unname(b$se[c("mean","sd")]), bias=unname(b$bias[c("mean","sd")]),
      lower=ci[c("mean","sd"),"lower"], upper=ci[c("mean","sd"),"upper"],
      confidence_level=input$level, interval=input$interval, check.names=FALSE
    )
  }, striped=TRUE, bordered=TRUE, digits=5, na="--")

  output$selection_table <- renderTable({
    b <- bootstrap_result(); req(b); validate(need(!inherits(b,"app_error"), b$message))
    tab <- b$selection_frequencies
    data.frame(distribution=names(tab), count=as.integer(tab),
               proportion=as.integer(tab)/sum(tab), row.names=NULL)
  }, striped=TRUE, bordered=TRUE, digits=4)

  output$bootstrap_plot <- renderPlot({
    b <- bootstrap_result(); req(b); validate(need(!inherits(b,"app_error"), b$message))
    reps <- b$replicates
    op <- par(mfrow=c(1,2), mar=c(4,4,2,1)); on.exit(par(op))
    for (j in 1:2) {
      vals <- reps[,j]; vals <- vals[is.finite(vals)]
      hist(vals, col="#8eb8ce", border="white", main=paste("Bootstrap", colnames(reps)[j]),
           xlab=colnames(reps)[j])
      abline(v=b$estimate[j], col="#a61b1b", lwd=2)
    }
  })

  output$download_candidates <- downloadHandler(
    filename=function() "qomle_candidate_fits.csv",
    content=function(file) utils::write.csv(candidate_data(), file, row.names=FALSE)
  )

  output$download_methods <- downloadHandler(
    filename=function() "qomle_published_methods.csv",
    content=function(file) {
      x <- method_result(); req(x); validate(need(!inherits(x,"app_error"), x$message))
      utils::write.csv(x, file, row.names=FALSE)
    }
  )

  output$download_bootstrap <- downloadHandler(
    filename=function() "qomle_bootstrap_replicates.csv",
    content=function(file) {
      b <- bootstrap_result(); req(b); validate(need(!inherits(b,"app_error"), b$message))
      z <- as.data.frame(b$replicates)
      z$selected_distribution <- b$selected
      utils::write.csv(z, file, row.names=FALSE)
    }
  )
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L || is.na(x)) y else x

shinyApp(ui, server)

