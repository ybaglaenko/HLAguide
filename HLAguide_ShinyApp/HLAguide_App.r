# Created by yuriy baglaenko
# Last edited on Feb 12/2026

library(shiny)
library(DT)
library(bslib)
library(shinyalert)
library(shinyjs)

source("HLAguideglobal-Optimized.R")

# Metadata
version <- "0.9"
update  <- "Feb 10, 2025"
changes <- "Cas12 functionality added"

# ---------------------- # UI
ui <- fluidPage(
  useShinyjs(),
  theme = bs_theme(
  version = 5,
  bootswatch = "flatly",
  base_font_size = "0.5rem",
  primary = "#1f6feb"
),
    tags$head(
  tags$style(HTML("
    /* Global base */
    html, body { font-size: 14px !important; }

    /* Sidebar text */
    .sidebar, .well { font-size: 14px !important; }

    /* Shiny inputs + buttons */
    .form-control, .form-select, .btn, label, .control-label {
      font-size: 13px !important;
      line-height: 1.2 !important;
    }

    /* Slider text */
    .irs--shiny .irs-grid-text, .irs--shiny .irs-min, .irs--shiny .irs-max, .irs--shiny .irs-single {
      font-size: 12px !important;
    }

    /* DT table text */
    table.dataTable, table.dataTable td, table.dataTable th {
      font-size: 12.5px !important;
    }

    /* Headings (optional, keeps titles from being huge) */
    h2 { font-size: 18px !important; }
    h3 { font-size: 16px !important; }
    h4 { font-size: 14px !important; }
  "))
),

    
  sidebarLayout(
    sidebarPanel(
      width = 2,
      tags$h2(class = "m-0 text-center",paste0("HLAguide v", version)),
        tags$img(
  src = "static/Logo.png",
  style = "
    height:120px;
    width:auto;
    display:block;
    margin-left:auto;
    margin-right:auto;
  "
),
      tags$div(class = "text-muted", paste0("Updated ", update, " · Latest change: ", changes)),
      tags$div(
        class = "small text-muted mb-3",
        "Please email yuriy.baglaenko@cchmc.org with any questions, comments, or concerns."
      ),
      tags$a(href = "https://www.baglaenkolab.com", em("baglaenkolab.com"), target = "_blank"),
      tags$hr(),

      checkboxInput("use_example", "See example (B*27:05 vs B*07:02 NGG)", FALSE),

      # QUICK FIX for ugly dropdowns: turn off selectize
      selectInput(
        "ablate_yes", "Do you want to ablate, preserve, or detect",
        choices = c("Ablate" = "ablate", "Preserve" = "preserve", "Cas12a-Detect" = "cas12a"),
        multiple = FALSE,
        selectize = FALSE
      ),

      selectInput(
        "family", "Choose HLA allele family to target",
        choices = c("Choose an HLA allele" = "", valid_genes),
        multiple = FALSE,
        selectize = FALSE
      ),

      textInput("HLAallele_4", "Input 4 digit allele (e.g., 07:02)"),
      textInput("HLAallele_vs_4", "Alternative HLA allele (optional)"),
      textInput("pam", "PAM sequence", value = "NGG"),
      textInput("population_input", "Population of Interest", value = "USA"),

      sliderInput(
        "editing_window", "Choose base editing window",
        min = 1, max = 20, value = c(3, 10), step = 1
      ),

      tags$hr(),

      actionButton(
        "run_btn", "Run HLAguide",
        class = "btn-primary",
        width = "100%"
      ),

      uiOutput("run_status"),

      tags$hr(),
      uiOutput("guide_info"),
      uiOutput("allele_full")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(type = "tabs",
                   id = "main_tabs",
                  
        tabPanel("Instructions", includeMarkdown("HLAguideREADME.md")),
        
        tabPanel("Predicted guides",
                 value = "guides_tab", 
          h3("Predicted guides"),
          DT::DTOutput("df"),
          br(),
          downloadButton("download_guide", "Download all guides"),
          br(), h4("Parameters used"),
          verbatimTextOutput("print_guides")
        ),

        tabPanel("Off target summary",
          h3("Off-target summary"),
          DT::DTOutput("out"),
          br(),
          downloadButton("download_off_target", "Download off target summary"),
          downloadButton("download_full_off", "Download full off target analysis"),
          br(), h4("Parameters used"),
          verbatimTextOutput("print_off")
        ),

        tabPanel("All guides that preserve the alternative allele",
          DT::DTOutput("vs_summary"),
          br(),
          downloadButton("download_alternative", "Download")
        ),

        tabPanel("All alleles targeted by selected guide",
          DT::DTOutput("selected_off"),
          br(),
          downloadButton("download_alleles_target", "Download")
        ),

        tabPanel("Primers to selected guide",
          DT::DTOutput("primers")
        ),

        tabPanel("Plots",
          h4("Location of selected guide"),
          plotOutput("transcript_plot", height = 120),
          h4("Off target summary"),
          plotOutput("pie_plot", height = 120),
          h4("Comparison of selected guide to alternative allele"),
          plotOutput("one_v_one", height = 120),
          h4("Population frequency and cell line selector plots"),
          fluidRow(
            column(4, plotOutput("population_plot", height = 400)),
            column(8, plotOutput("cell_line", height = 400))
          )
        ),
        tabPanel("FAQs and Citations", includeMarkdown("HLAguideREADME2.md"))
      )
    )
  )
)

# ---------------------- # Server

server <- function(input, output, session) {

addResourcePath("static", normalizePath(file.path(getwd(), "www")))

# ---------------------- # Validate inputs
  validate_inputs <- function(family, allele4, pam, pop, ew, ablate_yes) {
  if (!nzchar(family)) return("Please choose an HLA family (e.g., A, B, C, DRB1...).")
  if (!nzchar(allele4) || !is_valid_4digit(allele4)) {
    return("Please enter an HLA allele in the form 07:02 (two digits, colon, two digits).")
  }
  if (!nzchar(pop)) return("Please enter a population label (e.g., USA).")

  if (!identical(ablate_yes, "cas12a")) {
    if (!nzchar(pam)) return("Please enter a PAM sequence (e.g., NGG).")
    if (length(ew) != 2 || ew[1] > ew[2]) return("Editing window is invalid (min must be <= max).")
  }

  NULL
}

# ---------------------- # Helper Functions
  safe_run <- function(expr, step_label = "Computation") {
    tryCatch(
      expr,
      error = function(e) {
        shinyalert(
          title = paste(step_label, "failed"),
          text = conditionMessage(e),
          type = "error",
          confirmButtonText = "OK"
        )
        NULL
      }
    )
  }

#Popup Alerts
  popup_error <- function(title = "Input error", text) {
    shinyalert(
      title = title,
      text = text,
      type = "error",
      confirmButtonText = "OK"
    )
  }

  is_valid_4digit <- function(x) {
    grepl("^\\d{1,2}:\\d{2}$", x)
  }


# ---------------------- # Logging and logging functions
  log_dir <- file.path(getwd(), "logs")
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
  log_file <- file.path(log_dir, "HLAguide_usage.csv")

  log_salt <- Sys.getenv("HLAGUIDE_LOG_SALT", unset = "local_dev_salt_change_me")

  anon_id <- function(token) {
    tf <- tempfile()
    writeLines(paste0(log_salt, "::", token), tf)
    unname(tools::md5sum(tf))
  }

  session_id <- anon_id(session$token)
  session_start <- Sys.time()

  append_log <- function(event, extra = list()) {
    row <- c(
      list(
        timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S%z"),
        event = event,
        session_id = session_id,
        version = version
      ),
      extra
    )
    df <- as.data.frame(row, stringsAsFactors = FALSE)

    if (!file.exists(log_file)) {
      write.table(df, log_file, sep = ",", row.names = FALSE, col.names = TRUE, append = FALSE, qmethod = "double")
    } else {
      write.table(df, log_file, sep = ",", row.names = FALSE, col.names = FALSE, append = TRUE, qmethod = "double")
    }
  }

  append_log("session_start")

  # Session Temp Directory
  base_temp_dir <- file.path(getwd(), "shiny_temp_sessions")
  dir.create(base_temp_dir, showWarnings = FALSE, recursive = TRUE)

  user_temp_dir <- file.path(base_temp_dir, paste0("session_", session$token))
  dir.create(user_temp_dir, showWarnings = FALSE, recursive = TRUE)
  session$userData$temp_dir <- user_temp_dir
  message("Temp dir: ", session$userData$temp_dir)

  session$onSessionEnded(function() {
    duration_sec <- as.numeric(difftime(Sys.time(), session_start, units = "secs"))
    append_log("session_end", extra = list(duration_seconds = round(duration_sec, 2)))

    unlink(session$userData$temp_dir, recursive = TRUE, force = TRUE)
    message("Deleted user temp dir: ", session$userData$temp_dir)
  })

# ---------------------- # Input examples
  example_HLAallele_query <- "27:05"
  example_pam <- "NGG"
  example_family <- "B"
  example_HLAallele_vs_4 <- "07:02"



# ---------------------- # Run with button push and validation
# 1: Specify Run inputs
  run_inputs <- eventReactive(input$run_btn, {

    allele4 <- if (nzchar(input$HLAallele_4)) input$HLAallele_4 else if (isTRUE(input$use_example)) example_HLAallele_query else ""
    allele_vs <- if (nzchar(input$HLAallele_vs_4)) input$HLAallele_vs_4 else if (isTRUE(input$use_example)) example_HLAallele_vs_4 else "empty"
    pam <- if (nzchar(input$pam)) input$pam else if (isTRUE(input$use_example)) example_pam else ""
    fam <- if (nzchar(input$family)) input$family else if (isTRUE(input$use_example)) example_family else ""
    pop <- if (nzchar(input$population_input)) input$population_input else " "

    err <- validate_inputs(fam, allele4, pam, pop, input$editing_window, input$ablate_yes)
    if (!is.null(err)) {
      popup_error(text = err)
      return(NULL)
    }

    list(
      ablate_yes = input$ablate_yes,
      family = fam,
      allele4 = allele4,
      allele_vs = allele_vs,
      pam = pam,
      pop = pop,
      ew = input$editing_window
    )
  }, ignoreInit = TRUE)

# Log Last run and Status for UI
  output$run_status <- renderUI({
    if (is.null(run_inputs())) {
      tags$div(class = "text-muted small", "Click Run HLAguide to compute outputs.")
    } else {
      tags$div(class = "text-success small", paste0("Last run: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    }
  })

# ---------------------- # Observe the input and remove features if Cas12a selected

observe({
  is_cas12a <- identical(input$ablate_yes, "cas12a")

  shinyjs::toggleState("pam", !is_cas12a)
  shinyjs::toggleState("editing_window", !is_cas12a)

  # Optional: grey out labels slightly when disabled (purely cosmetic)
  shinyjs::toggleClass("pam", "disabled", is_cas12a)
  shinyjs::toggleClass("editing_window", "disabled", is_cas12a)
})

observeEvent(input$run_btn, {
  inp <- run_inputs()  # triggers your validation + returns NULL if invalid
  if (is.null(inp)) return()

  updateTabsetPanel(
    session,
    inputId = "main_tabs",
    selected = "guides_tab"
  )
}, ignoreInit = TRUE)

# ---------------------- # Pipeline for performing HLAguide
# Step 1: Pull Allele data with JSON from IGMT
  json_allele_HLA <- reactive({
    req(run_inputs())
    inp <- run_inputs()
    safe_run(
      pull_json_allele(
        family = inp$family,
        HLAallele_4 = inp$allele4,
        ablate_yes = inp$ablate_yes,
        population_input = inp$pop
      ),
      step_label = "Pull allele JSON"
    )
  })

# Step 2: Pull Population Data for filtering
  population_alleles <- reactive({
    req(run_inputs())
    inp <- run_inputs()
    safe_run(
      population_calc(population_input = inp$pop),
      step_label = "Population allele table"
    )
  })

# Step 3: Run Protospacer Design depending on input
  HLAguide <- reactive({
    req(run_inputs(), json_allele_HLA())
    inp <- run_inputs()

    withProgress(message = "Step 1 of 4: Identifying HLA guides...", value = 0.1, {
      safe_run({
        res <- runHLAguide(
          json_allele = json_allele_HLA(),
            ablate_yes = inp$ablate_yes,
          pam = inp$pam,
          population_input = inp$pop,
          min_editing_window = inp$ew[1],
          max_editing_window = inp$ew[2]
        ) %>%
          forecast_func(
              output_dir = session$userData$temp_dir, 
              ablate_yes = inp$ablate_yes) %>%
          round_numeric_cols()
        incProgress(0.8)
        res
      }, step_label = "Guide prediction / FORECasT")
    })
  })

# Step 4: Run off target prediction with CassOFFinder and merge data
  cassoffmerge <- reactive({
    req(run_inputs(), HLAguide(), population_alleles())
    inp <- run_inputs()

    withProgress(message = "Step 2 of 4: Calculating off-targets...", value = 0.1, {
      safe_run({
        res <- runCassOFF(
          HLAguide = HLAguide(),
          population_alleles = population_alleles(),
          pam = inp$pam,
          output_dir = session$userData$temp_dir,
            ablate_yes = inp$ablate_yes
        ) %>% round_numeric_cols()
        incProgress(0.8)
        res
      }, step_label = "Cas-OFFinder")
    })
  })

# Step 5: Create Summmary output
  off_summary <- reactive({
    req(run_inputs(), cassoffmerge(), population_alleles())
    inp <- run_inputs()

    withProgress(message = "Step 3 of 4: Preparing off-target table...", value = 0.1, {
      safe_run({
        res <- runOFFsummary(
          population_alleles = population_alleles(),
          cassoffmerge = cassoffmerge(),
          family = inp$family,
          HLAallele_4 = inp$allele4,
          ablate_yes = inp$ablate_yes
        ) %>% round_numeric_cols()
        incProgress(0.8)
        res
      }, step_label = "Off-target summary")
    })
  })

# Step 6: Create Final output
  final_output <- reactive({
    req(run_inputs(), off_summary(), HLAguide(),cassoffmerge())
    inp <- run_inputs()

    withProgress(message = "Step 4 of 4: Summarizing final outputs...", value = 0.1, {
      safe_run({
        res <- final_output_func(
          HLAguide = HLAguide(),
          off_summary = off_summary(),
          ablate_yes = inp$ablate_yes,
	  cassoffmerge = cassoffmerge()
        ) %>% round_numeric_cols()
        incProgress(0.8)
        res
      }, step_label = "Final output")
    })
  })

# Step 6A: Summary of all alleles preserved when alternative allele is provided. 
  vs_summary <- reactive({
    req(run_inputs(), cassoffmerge(), final_output())
    inp <- run_inputs()
    if (identical(inp$allele_vs, "empty")) return(NULL)

    safe_run({
      vsdatatable(
        cassoffmerge = cassoffmerge(),
        HLAallele_vs_4 = inp$allele_vs,
        family = inp$family,
        final_output = final_output(), 
	ablate_yes = inp$ablate_yes
      ) %>% round_numeric_cols()
    }, step_label = "Alternative allele comparison")
  })

# ---------------------- # Reactive features if guide selected in server. 
# Selection handling from any table
  selected_guide <- reactiveVal(NULL)
      
  observeEvent(input$df_rows_selected, {
    req(final_output())
    if (length(input$df_rows_selected)) {
      selected_guide(final_output()[input$df_rows_selected, , drop = FALSE])
    }
  }, ignoreInit = TRUE)

  observeEvent(input$out_rows_selected, {
    req(off_summary())
    if (length(input$out_rows_selected)) {
      selected_guide(off_summary()[input$out_rows_selected, , drop = FALSE])
    }
  }, ignoreInit = TRUE)

  observeEvent(input$vs_summary_rows_selected, {
    if (is.null(vs_summary())) return()
    if (length(input$vs_summary_rows_selected)) {
      selected_guide(vs_summary()[input$vs_summary_rows_selected, , drop = FALSE])
    }
  }, ignoreInit = TRUE)



# Selected Off Targets with protospacer     
  selected_offtargets <- reactive({
  req(selected_guide(), cassoffmerge(), run_inputs())
  inp <- run_inputs()

  selectedguide_offtargets(
    cassoffmerge = cassoffmerge(),
    guidetoplot = selected_guide()$protospacer,
    ablate_yes = inp$ablate_yes
  ) %>% round_numeric_cols()
})


# Primer Design for selected protospacer

  primer_design <- reactive({
    req(selected_guide(), run_inputs(), population_alleles(), json_allele_HLA())
    inp <- run_inputs()

    withProgress(message = "Generating primers...", value = 0.1, {
      safe_run({
        res <- primer_design_func(
          guidetoplot = selected_guide()$protospacer,
          population_alleles = population_alleles(),
          family = inp$family,
          json_allele = json_allele_HLA(),
          output_dir = session$userData$temp_dir
        ) %>% round_numeric_cols()
        incProgress(0.8)
        res
      }, step_label = "Primer design")
    })
  })


# ---------------------- # Downloads - allowing people to download outputs. 
# Guide table
   output$download_guide <- downloadHandler(
    filename = function() {
      req(run_inputs())
      inp <- run_inputs()
      paste(Sys.Date(), "Guides", inp$ablate_yes, inp$family, inp$allele4, ".csv", sep = "_")
    },
    content = function(file) {
      write.csv(final_output(), file, row.names = FALSE)
    }
  )

# Full off target prediction
  output$download_full_off <- downloadHandler(
    filename = function() {
      req(run_inputs())
      inp <- run_inputs()
      paste(Sys.Date(), "FullOFF", inp$ablate_yes, inp$family, inp$allele4, ".csv", sep = "_")
    },
    content = function(file) {
      write.csv(cassoffmerge(), file, row.names = FALSE)
    }
  )

# Summary off target prediction
  output$download_off_target <- downloadHandler(
    filename = function() {
      req(run_inputs())
      inp <- run_inputs()
      paste(Sys.Date(), "OffSummary", inp$ablate_yes, inp$family, inp$allele4, ".csv", sep = "_")
    },
    content = function(file) {
      write.csv(off_summary(), file, row.names = FALSE)
    }
  )

# Summary alleles targeted by protospacer selected
  output$download_alleles_target <- downloadHandler(
    filename = function() {
      req(run_inputs(), selected_guide())
      inp <- run_inputs()
      paste(Sys.Date(), "TargetedAlleles", selected_guide()$protospacer, inp$ablate_yes, inp$family, inp$allele4, ".csv", sep = "_")
    },
    content = function(file) {
      write.csv(selected_offtargets(), file, row.names = FALSE)
    }
  )

# Summary protospacers that target allele and preserve vs 
  output$download_alternative <- downloadHandler(
    filename = function() {
      req(run_inputs())
      inp <- run_inputs()
      paste(Sys.Date(), "Guides", inp$allele_vs, inp$ablate_yes, inp$family, inp$allele4, ".csv", sep = "_")
    },
    content = function(file) {
      write.csv(vs_summary(), file, row.names = FALSE)
    }
  )

# ---------------------- # Rendering the outputs
  output$df <- DT::renderDT({
    req(final_output())
    datatable(final_output(), selection = "single",
              options = list(pageLength = 25, scrollX = TRUE))
  })

  output$out <- DT::renderDT({
    req(off_summary())
    datatable(off_summary(), selection = "single",
              options = list(pageLength = 25, scrollX = TRUE))
  })

  output$selected_off <- DT::renderDT({
    req(selected_offtargets())
    remember_selected <- selected_offtargets()
    datatable(remember_selected, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$vs_summary <- DT::renderDT({
    if (is.null(vs_summary())) return(datatable(data.frame()))
    datatable(vs_summary(), selection = "single",
              options = list(pageLength = 25, scrollX = TRUE))
  })

  output$primers <- DT::renderDT({
    req(primer_design())
    datatable(primer_design(), options = list(pageLength = 25, scrollX = TRUE))
  })

  # ---- UI helpers ----
  output$allele_full <- renderUI({
    req(json_allele_HLA())
    json <- json_allele_HLA()
    if (is.null(json)) return(NULL)
    h5(paste("Full allele used:", tail(json$allele_history$name, 1)))
  })

  output$guide_info <- renderUI({
    guide <- selected_guide()
    if (is.null(guide)) return(NULL)
    h5(paste("Selected Guide:", guide$protospacer))
  })

# ---------------------- # Rendering the plots
  output$transcript_plot <- renderPlot({
    req(selected_guide(), json_allele_HLA(), HLAguide())
    transcript_plot(
      guide = selected_guide()$protospacer,
      json_allele = json_allele_HLA(),
      HLAguide = HLAguide()
    )
  }, height = 120)

  output$pie_plot <- renderPlot({
    req(selected_guide(), off_summary())
    pieplot_off(
      guidetoplot = selected_guide()$protospacer,
      off_summary = off_summary()
    )
  }, height = 120)

  output$population_plot <- renderPlot({
    req(run_inputs())
    inp <- run_inputs()
    population_plot_func(
      population_input = inp$pop,
      family = inp$family,
      HLAallele_4 = inp$allele4,
      HLAallele_vs_4 = inp$allele_vs
    )
  }, height = 400)

  output$one_v_one <- renderPlot({
    req(selected_guide(), run_inputs())
    inp <- run_inputs()
    plot_1v1(
      guide = selected_guide()$protospacer,
      family = inp$family,
      HLAallele_4 = inp$allele4,
      HLAallele_vs_4 = inp$allele_vs,
        ablate_yes = inp$ablate_yes
    )
  }, height = 120)

  output$cell_line <- renderPlot({
    req(run_inputs())
    inp <- run_inputs()
    cell_line_plots(
      family = inp$family,
      HLAallele_4 = inp$allele4
    )
  }, height = 400)

# ---------------------- # Parameter print on bottom
parameters_text <- reactive({
    req(run_inputs())
    inp <- run_inputs()
    if(inp$ablate_yes == "cas12a") {
    paste(
      c("goal:", "family:", "4 digit allele query:", "4 digit allele vs:", "PAM:", "Population:", "Editing window:"),
      c(inp$ablate_yes, inp$family, inp$allele4, inp$allele_vs, "TTTV", inp$pop,
        paste0(inp$ew, collapse = " - ")),
      sep = "\t"
    ) } else { 
        paste(
      c("goal:", "family:", "4 digit allele query:", "4 digit allele vs:", "PAM:", "Population:", "Editing window:"),
      c(inp$ablate_yes, inp$family, inp$allele4, inp$allele_vs, inp$pam, inp$pop,
        paste0(inp$ew, collapse = " - ")),
      sep = "\t"
    ) }
        
  })

  output$print_guides <- renderPrint({ cat(parameters_text(), sep = "\n") })
  output$print_off <- renderPrint({ cat(parameters_text(), sep = "\n") })
}

shinyApp(ui, server)
