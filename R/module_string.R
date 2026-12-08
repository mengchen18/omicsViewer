#' STRING Network Analysis UI Function
#'
#' @description
#' Creates the user interface for the STRING protein-protein interaction network
#' analysis module. Displays network visualization, enrichment results, and
#' taxonomy configuration.
#'
#' @param id Character. Namespace ID for the Shiny module. Must match the ID
#'   used in \code{\link{string_module}}.
#'
#' @return
#' A \code{tagList} containing:
#' \itemize{
#'   \item Taxonomy code input
#'   \item Feature count display with max limit warning
#'   \item Action button to trigger analysis
#'   \item Enrichment results table with download
#'   \item Interactive network visualization with label toggle
#' }
#'
#' @family network modules
#' @seealso
#' \code{\link{string_module}} for the corresponding server logic.
#' \code{\link{stringNetwork}} for network API calls.
#' \code{\link{stringGSA}} for enrichment analysis.
#'
#' @keywords internal
#' @importFrom shinybusy show_modal_spinner remove_modal_spinner
#'
string_ui <- function(id) {
  ns <- NS(id)
  tagList(
    # Module description for AI browsers and screen readers
    div(class = "sr-only", id = ns("module-help"),
      tags$h4("About STRING Protein-Protein Interaction Network"),
      tags$p("STRING (Search Tool for the Retrieval of Interacting Genes/Proteins) is a database of known and predicted protein-protein interactions. This module queries the STRING database to build an interaction network for your selected proteins, showing how they might work together in biological processes."),
      tags$h4("When to use STRING"),
      tags$p("Use this analysis when you want to understand how your proteins of interest interact with each other, identify protein complexes, or discover hub proteins that connect many others. This is especially useful for interpreting proteomics data or understanding the molecular machinery involved in a biological process."),
      tags$h4("How to interpret results"),
      tags$p("The network visualization shows proteins as nodes and interactions as edges connecting them. The interaction table lists all protein pairs with confidence scores (0-1, higher is better) and evidence types (experimental, database, text mining, etc.). Connected clusters of proteins often represent functional modules or complexes. You can also see pathway enrichment results to understand what biological processes the network is involved in.")
    ),
    tags$h3("Query Configuration", class = "sr-only", `aria-label` = "Input for organism taxonomy code and run button to query STRING database. Maximum 300 proteins allowed"),
    fluidRow(
      column(
        4, offset = 0, style='padding-left:15px; padding-right:2px; padding-top:0px; padding-bottom:0px',
        textInputIcon(inputId = ns("tax"), label = NULL, value = "9606", icon = list("Taxomony Code")) %>%
          tagAppendAttributes(`data-testid` = paste0(id, "-taxonomy-input"))),
      column(
        6, offset = 0, style='padding-left:2px; padding-right:2px; padding-top:0px; padding-bottom:0px',
        verbatimTextOutput(ns("error.msg")) %>%
          tagAppendAttributes(`aria-live` = "assertive")),
      column(
        2, offset = 0, style='padding-left:15px; padding-right:2px; padding-top:0px; padding-bottom:0px',
        actionButton(ns("run"), "Run!",
          title = "Query the STRING database for interactions among the currently selected features (max ~300; requires internet)") %>%
          tagAppendAttributes(`data-testid` = paste0(id, "-run-analysis-button")))
    ),
    uiOutput(ns("noresRet")),
    tags$h3("Interaction Results Table", class = "sr-only", `aria-label` = "Table of protein-protein interactions from STRING database with confidence scores and evidence types"),
    dataTableDownload_ui(ns("strtab")),
    tags$h3("Network Visualization", class = "sr-only", `aria-label` = "Interactive force-directed network graph showing protein interactions with node labels toggle"),
    checkboxInput(ns("showLabel"), label = "Show labels", value = FALSE) %>%
      tagAppendAttributes(`data-testid` = paste0(id, "-show-labels-toggle")),
    forceNetworkOutput(ns("network")),
    # Hidden text summary for AI browsers
    div(class = "sr-only", `aria-live` = "polite", `aria-atomic` = "true",
        uiOutput(ns("networkSummary")))
  )
}

#' STRING Network Analysis Server Function
#'
#' @description
#' Server logic for the STRING protein-protein interaction network analysis
#' module. Queries the STRING database API to retrieve protein interactions
#' and perform functional enrichment analysis on selected features.
#'
#' @param id Character. Namespace ID for the Shiny module. Must match the ID
#'   used in \code{\link{string_ui}}.
#'
#' @param reactive_ids Reactive expression. Returns a character vector of
#'   protein/gene identifiers to query. Maximum of 300 features allowed
#'   (enforced by STRING API limits). Since WP-4 this formal is only used
#'   for direct instantiation - the in-app L1 call site passes a
#'   \code{context} and the ids derivation runs inside the module
#'   (verbatim from the former L1 call site, over
#'   \code{context$data$fdata} / \code{context$selection$feature}).
#'
#' @param reactive_status Reactive expression. Returns a list containing
#'   saved state for session restoration (tax ID, label settings). Optional.
#'   Default: \code{reactive(NULL)}. Dead in the app since WP-4 (the L1
#'   status emission was removed); kept for signature stability and
#'   standalone use.
#'
#' @param store Optional child view of the canonical widget store
#'   (\code{\link{widget_store_child}}) for this module, e.g.
#'   \code{resultspace.stringdb}. When given (directly or through
#'   \code{context}), the taxonomy input, the labels checkbox, and the
#'   enrichment-table row selection (which highlights network nodes)
#'   register on the store; when NULL the legacy status-restore path is
#'   kept. The Run button registers on the WP-C action tier (run_control)
#'   instead of as a widget value: it is a stateless command (an API query
#'   trigger), not a widget value.
#'
#' @param active Reactive expression. Returns a logical indicating whether
#'   the module should auto-run on initialization. Used for session
#'   restoration. Default: \code{reactive(FALSE)}. With a \code{context}
#'   the flag comes from \code{context$active} (the panel's
#'   \code{active_tab} compared against its \code{tab_value}).
#'
#' @param context Optional panel context bundle (\code{\link{panel_context}};
#'   plan D13). When given, \code{context$store} takes over the store
#'   wiring, the ids derivation is computed from
#'   \code{context$data$fdata} + \code{context$selection$feature} (moved
#'   in verbatim from the L1 call site in WP-4) and \code{active} comes
#'   from \code{context$active}. All legacy formals keep working for
#'   direct instantiation.
#'
#' @details
#' ## API Interaction
#' The module makes two separate API calls to STRING database:
#' \enumerate{
#'   \item Network query: Retrieves protein-protein interactions
#'   \item Enrichment query: Performs gene set enrichment analysis
#' }
#'
#' Both queries are rate-limited and may fail with network errors. The module
#' handles errors gracefully with user notifications.
#'
#' ## Feature Limits
#' - Maximum 300 genes (STRING_MAX_GENES constant)
#' - Maximum 999 network edges displayed (STRING_MAX_NETWORK_EDGES constant)
#'
#' @return
#' A reactive expression returning a list with:
#' \itemize{
#'   \item tax: Taxonomy ID used
#'   \item showLabel: Logical, whether labels are shown in network
#' }
#'
#' @family network modules
#' @seealso
#' \code{\link{string_ui}} for the corresponding UI function.
#' \code{\link{stringNetwork}} for network retrieval.
#' \code{\link{stringGSA}} for enrichment analysis.
#' \code{\link{stringD3Net}} for network visualization.
#'
#' @keywords internal
#' @importFrom networkD3 renderForceNetwork forceNetworkOutput
#'
string_module <- function(
  id, reactive_ids = NULL, reactive_status = reactive(NULL),
  active = reactive(FALSE), store = NULL, context = NULL
) {
  # ------------------------------------------------------------------
  # WP-4 (P5): fail fast on the static argument combination (the
  # panel_context school) - the derivation itself is built inside the
  # module below.
  # ------------------------------------------------------------------
  if (!is.null(context)) {
    if (is.null(context$data$fdata) || is.null(context$selection$feature))
      stop("string_module: the context needs data$fdata and ",
           "selection$feature to derive the STRING query ids (the ",
           "moved-in L1 derivation).", call. = FALSE)
  } else if (is.null(reactive_ids)) {
    stop("string_module: pass either reactive_ids or a context carrying ",
         "data$fdata + selection$feature.", call. = FALSE)
  }

  moduleServer(id, function(input, output, session) {

  ns <- session$ns

  # ------------------------------------------------------------------
  # WP-4 (P5): the ids derivation moved in VERBATIM from the L1 call
  # site (identical expressions over the context's fdata/feature
  # reactives). The context owns the store and the active flag; the
  # legacy reactive_ids/active/store formals keep working for direct
  # instantiation. The legacy reactive_status branch below stays for
  # signature stability (dead in the app - L1 passes no status since
  # the placeholder emission was removed in WP-4).
  # ------------------------------------------------------------------
  if (!is.null(context)) {
    store <- context$store %||% store
    .str_ids_fd <- context$data$fdata
    .str_ids_feature <- context$selection$feature
    reactive_ids <- reactive({
      i <- grep("^StringDB\\|", colnames(.str_ids_fd()))
      .str_ids_fd()[.str_ids_feature(), i[1]]
    })
    active <- context$active
  }
  
  # ------------------------------------------------------------------
  # Canonical widget-store bindings (control plane, plan section 6, S4).
  # Taxonomy code, network-label toggle, and the enrichment row selection
  # (drives the network highlight) register on the store. The Run button
  # stays unregistered (stateless command). Observer retention mandatory.
  # ------------------------------------------------------------------
  .str_store_observers <- list()
  .str_keep <- function(obs) {
    .str_store_observers[[length(.str_store_observers) + 1L]] <<- obs
    invisible(obs)
  }
  if (!is.null(store)) {
    store_register(
      store,
      widget_binding("taxonomy", "string", label = "Taxonomy code",
        help = paste("NCBI taxonomy identifier of the organism queried in",
                     "the STRING database (9606 = human)")),
      widget_binding("show_labels", "boolean", label = "Show network labels",
        help = "Draw gene labels on the interaction network")
    )
    # WP-C action tier: the Run button registers as an action; the named
    # handler is defined with nk below and resolved from this scope at
    # call time.
    store_register_action(
      store,
      widget_action("run", label = "Run STRING network query",
        help = paste("Query the STRING database for interactions among the",
                     "currently selected features and render the network"),
        input_id = ns("run"),
        availability = function()
          if (length(shiny::isolate(tryCatch(reactive_ids(),
                                            error = function(e) NULL))))
            TRUE
          else "select features first (set_omics_viewer_state features)"
          ,
        handler = function(params)
          shiny::withReactiveDomain(session, .string_run()))
    )
    .str_root_store <- if (is.null(store$parent)) store else store$parent
    .str_keep(observeEvent(input$tax, {
      # R-L3: a cleared taxonomy syncs too (the store kept the stale value)
      if (!is.null(input$tax))
        store_sync_from_ui(store, "taxonomy",
                           if (nzchar(trimws(input$tax))) input$tax else NULL)
    }, ignoreInit = TRUE))
    .str_keep(observeEvent(input$showLabel, {
      if (!is.null(input$showLabel))
        store_sync_from_ui(store, "show_labels", input$showLabel)
    }, ignoreInit = TRUE))
    # seed once the inputs exist (restore-first-wins)
    .str_seeded <- FALSE
    .str_keep(observe({
      if (.str_seeded) return(NULL)
      if (is.null(input$tax) || is.null(input$showLabel)) return(NULL)
      .str_seeded <<- TRUE
      store_seed(store, list(taxonomy = input$tax,
                             show_labels = input$showLabel))
    }))
    # store -> UI push for external writes only (pending entries mark them)
    .str_epoch <- store_epoch(store)
    .str_keep(observe({
      .str_epoch()
      tx <- store_read(store, "taxonomy")[[1]]
      if (!is.null(tx) &&
          !is.null(.str_root_store$pending[[paste0(store$prefix, ".taxonomy")]]))
        updateTextInputIcon(session, "tax", value = tx)
      lb <- store_read(store, "show_labels")[[1]]
      if (!is.null(lb) &&
          !is.null(.str_root_store$pending[[paste0(store$prefix, ".show_labels")]]))
        updateCheckboxInput(session, "showLabel", value = lb)
    }))
  }
  
  overflow <- reactive({
    length(reactive_ids()) > STRING_MAX_GENES
  })

  output$error.msg <- renderText({
    sprintf("%s features selected [MAX %d FEATURES ALLOWED!]",
            length(reactive_ids()), STRING_MAX_GENES)
  })
  
  nk <- reactiveVal()
  # WP-C action tier: both the Run button and the registered action bump
  # one run signal; the network query body and the enrichment eventReactive
  # both listen to it, so the action fires the SAME two consumers a button
  # click fires.
  .run_signal <- reactiveVal(0L)
  .string_run <- function() .run_signal(.run_signal() + 1L)
  observeEvent(input$run, .string_run())

  .string_run_body <- function() {
    # Validate inputs before API call
    ids <- reactive_ids()
    validation <- validate_character_vector(
      ids,
      name = "selected features",
      min_length = 1,
      max_length = STRING_MAX_GENES,
      allow_empty = FALSE
    )

    if (!validation$valid) {
      showNotification(
        validation$message,
        type = "error",
        duration = 10
      )
      return()
    }

    # Validate taxonomy ID
    if (is.null(input$tax) || nchar(input$tax) == 0) {
      showNotification(
        "Taxonomy ID is required",
        type = "error",
        duration = 5
      )
      return()
    }

    show_modal_spinner(text = "Querying STRING network ...")
    # R-L3: any error (or early return) below must still take the modal down
    on.exit(remove_modal_spinner(), add = TRUE)
    r <- stringNetwork(genes = ids, taxid = input$tax)
    remove_modal_spinner()

    # Check for API errors
    if (inherits(r, "character")) {
      # Error message returned
      showNotification(
        paste("STRING Network Error:", r),
        type = "error",
        duration = 10
      )
      nk(r)
      return()
    }

    if (is.data.frame(r)) {
      if (nrow(r) > STRING_MAX_NETWORK_EDGES) {
        r <- r[order(r$score, decreasing = TRUE), ]
        r <- r[seq_len(STRING_MAX_NETWORK_EDGES), ]
        showNotification(
          sprintf("Showing top %d network edges (from %d total)",
                  STRING_MAX_NETWORK_EDGES, nrow(r)),
          type = "warning",
          duration = 5
        )
      }
    }
    nk(r)
  }
  observeEvent(.run_signal(), .string_run_body(), ignoreInit = TRUE)
  gs <- eventReactive( .run_signal(), {
    req(!overflow())
    # empty selection: .string_run_body() already validates and notifies;
    # the enrichment query must not run (and notify) a second time
    req(length(reactive_ids()) > 0)
    show_modal_spinner(text = "Querying STRING enrichment database ...")
    # R-L3: any error (or early return) below must still take the modal down
    on.exit(remove_modal_spinner(), add = TRUE)
    tab <- stringGSA(genes = reactive_ids(), taxid = input$tax)
    remove_modal_spinner()

    # Check for API errors
    if (inherits(tab, "character")) {
      # Error message returned
      showNotification(
        paste("STRING Enrichment Error:", tab),
        type = "error",
        duration = 10
      )
      return(tab)
    }

    if (!is.data.frame(tab)) {
      showNotification(
        "STRING Enrichment returned unexpected data format.",
        type = "error",
        duration = 10
      )
      return("Error: Unexpected data format")
    }

    colnames(tab) <- c(
      "category", "term", "gene number", "background number",
      "TaxonId", "inputGenes", "preferredNames", "p value", "fdr", "description")
    tab
    # ignoreInit: .run_signal() is a reactiveVal(0L) - non-NULL at init -
    # so without this flag the first (eager) read of gs() runs the whole
    # valueExpr with NO Run click whenever data is already present at
    # the first flush (omicsViewer(ESVObj = ...) / annotatedSE), firing
    # stringGSA with the empty selection; the network observer above
    # has always carried this guard
  }, ignoreInit = TRUE)

  nores <- reactive( {
    !is.data.frame(nk()) || !is.data.frame(gs()) 
  })
  
  output$nores.msg <- renderText({
    nores()
    req(nores())
    c(gs(), nk())[c(!is.data.frame(gs()), !is.data.frame(nk()))]
  })
  
  output$noresRet <- renderUI({    
    verbatimTextOutput(ns("nores.msg"))
  })
  
  highlightP <- reactiveVal(1)
  
  output$network <- renderForceNetwork({
    req(!nores())
    req(nrow(nk()) > 0)
    stringD3Net(ntwk = nk(), gsa = gs(), i = highlightP(), label = input$showLabel)
  })
  
  strtab_df <- eventReactive(gs(), {
    req(!nores())
    req(!overflow())
    req(nrow(gs()) > 0)
    gs()[, c("category", "term", "gene number", "background number", "p value", "fdr", "description")]
  })
  
  tt <- dataTableDownload_module(
    "strtab", reactive_table = strtab_df, prefix = "FeatureTable_",
    reactive_row_ids = reactive({
      df <- tryCatch(strtab_df(), shiny.silent.error = function(e) NULL,
                     error = function(e) NULL)
      if (is.data.frame(df) && "term" %in% colnames(df))
        as.character(df$term) else NULL
    }),
    store = store, store_key = "selected_row",
    store_label = "Selected enrichment term",
    store_help = paste("STRING enrichment term whose row is selected;",
                       "highlights its genes in the network.",
                       "PRECONDITION: requires a successful Run first -",
                       "features selected (max 300) whose identifiers have",
                       "STRING interactions; the choices are the computed",
                       "enrichment terms")
  )

  observe({
    req(tt())
    highlightP(tt())
  })

  observeEvent(reactive_status(), {
    if (is.null(s <- reactive_status()))
      return()
    if (!is.null(store)) {
      # single transactional path (per-key resilient, meta_scatter style)
      patch <- list()
      if (!is.null(s$tax) && nzchar(s$tax)) patch$taxonomy <- s$tax
      if (!is.null(s$showLabel)) patch$show_labels <- s$showLabel
      if (length(patch))
        tryCatch(store_apply(store, patch, origin = "restore", strict = FALSE),
                 error = function(e) NULL)
    } else {
      updateTextInputIcon(session, "tax", value = s$tax)
      updateCheckboxInput(session, "showLabel", value = s$showLabel)
    }
    if (active())
      shinyjs::click("run")
    })

  reactive({
    list(tax = input$tax, showLabel = input$showLabel)
  })

  }) # end moduleServer
}


