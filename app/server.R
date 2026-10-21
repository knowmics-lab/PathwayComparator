function(input, output, session) {
  
  options(shiny.maxRequestSize=200*1024^2)
  
  rv <- reactiveValues(data.list = list(), common.pathways = NULL, list.all.nodes = NULL, compared = FALSE)
  output$hasFiles <- reactive({
    length(rv$data.list) > 0
  })
  outputOptions(output, "hasFiles", suspendWhenHidden = FALSE)
  
  output$compared <- reactive({ rv$compared })
  outputOptions(output, "compared", suspendWhenHidden = FALSE)
  
  is.empty <- function(x) is.null(x) || length(x) == 0
  
  start.loading <- function() {
    shinyjs::hide("nodeComparisonContent")
    shinyjs::hide("networkViewContent")
    shinyjs::show("nodeComparisonLoading")
    shinyjs::show("networkViewLoading")
  }
  stop.loading <- function() {
    shinyjs::hide("nodeComparisonLoading")
    shinyjs::hide("networkViewLoading")
    if(isTRUE(rv$compared)) {
      shinyjs::show("nodeComparisonContent")
      shinyjs::show("networkViewContent")
    }
  }
  
  to.char.vec <- function(x) {
    if(is.null(x)) return(NULL)
    x <- unlist(x, use.names = FALSE)
    if(length(x) == 0) return(NULL)
    as.character(x)
  }
  
  output$readyToPlot <- reactive({ !is.null(input$wizardSelection) })
  outputOptions(output, "readyToPlot", suspendWhenHidden = FALSE)
  
  uploaded.files <- reactive(input$uploadedFiles)
  
  shinyjs::hide("updatingMsg")
  
  shinyInput <- function(FUN, len, id, ...) {
    inputs <- character(len)
    for (i in seq_len(len)) {
      inputs[i] <- as.character(FUN(paste0(id, i), ...))
    }
    inputs
  }
  
  resolve.hide.elements <- function(show.elements) {
    hide <- c()
    if(!("Show compounds" %in% show.elements)) hide <- c(hide, "Hide chemical entities")
    if(!("Show drugs" %in% show.elements))     hide <- c(hide, "Hide drugs")
    if(!("Show miRNAs" %in% show.elements))    hide <- c(hide, "Hide miRNAs")
    hide
  }
  
  pathways.to.js.choices <- function(pathway.names) {
    if(is.null(pathway.names) || length(pathway.names) == 0) return(list())
    pathway.names <- unname(pathway.names)
    labels <- truncate.label(pathway.names)
    lapply(seq_along(pathway.names), function(i) list(value = pathway.names[i], label = labels[i]))
  }
  
  nodes.to.js.choices <- function(list.options) {
    values <- unlist(lapply(list.options, function(opts) unname(opts)), use.names = FALSE)
    labels <- unlist(lapply(list.options, function(opts) unname(names(opts))), use.names = FALSE)
    if(length(values) == 0) return(list())
    node.names <- vapply(strsplit(values, "\n", fixed = TRUE), function(x) x[1], character(1))
    keep <- !duplicated(node.names)
    values <- values[keep]
    labels <- labels[keep]
    lapply(seq_along(values), function(i) list(value = values[i], label = labels[i]))
  }
  
  send.static.choices <- function(networks = input$networkSel) {
    if(!isTRUE(rv$compared) || is.null(rv$list.all.nodes)) {
      session$sendCustomMessage("wizard_init", list(allNodes = list(), allPathways = list()))
      return(invisible(NULL))
    }
    all.nodes.filtered <- filter.selectable.nodes(rv$list.all.nodes, networks)
    session$sendCustomMessage("wizard_init", list(
      allNodes = nodes.to.js.choices(all.nodes.filtered),
      allPathways = pathways.to.js.choices(sort(rv$common.pathways))
    ))
  }
  
  refresh.search.setup <- function() {
    if(length(rv$data.list) == 0) {
      rv$common.pathways <- NULL
      rv$list.all.nodes <- NULL
      rv$compared <- FALSE
      updatePickerInput(session,"networkSel",choices=NULL,selected=NULL)
      send.static.choices(NULL)
      return(invisible(NULL))
    }
    
    ordered.data.list <- rv$data.list[order(sapply(rv$data.list, function(el) el$organism))]
    list.organism <- as.character(sapply(ordered.data.list,function(el){el$organism}))
    
    if(length(list.organism)>1){
      org.pairs <- apply(t(combn(sort(list.organism),2)),1,function(row){paste0(row,collapse="-")})
      for(pair in org.pairs) {
        if(!pair %in% names(ortho.list)) {
          ortho.list[[pair]] <<- readRDS(paste0("Data/Orthologs/",pair,".rds"))
        }
      }
    } else {
      pair <- paste0(list.organism,"-",list.organism)
      if(!pair %in% names(ortho.list)) {
        ortho.list[[pair]] <<- readRDS(paste0("Data/Orthologs/",pair,".rds"))
      }
    }
    
    list.pathways <- lapply(list.organism,function(org){unique(pathway.list[[org]]$pathwayName)})
    rv$common.pathways <- unique(as.character(Reduce(intersect,list.pathways)))
    rv$list.all.nodes <- get.list.selectable.nodes(sort(rv$common.pathways),names(rv$data.list),rv$data.list,pathway.list)
    rv$compared <- TRUE
    
    max.opt <- 3
    if(length(rv$data.list)==2)
      max.opt <- 2
    initial.networks <- names(rv$data.list)[1:max.opt]
    updatePickerInput(session,"networkSel",choices=names(rv$data.list),selected = initial.networks)
    send.static.choices(initial.networks)
  }
  
  observeEvent(input$networkSel, {
    send.static.choices()
  }, ignoreInit = TRUE)
  
  observeEvent(input$wizard_request_step2, {
    req <- input$wizard_request_step2
    if(is.null(req)) return()
    
    if(req$role == "nodesForPathway") {
      opts <- get.list.selectable.nodes(to.char.vec(req$value), input$networkSel, rv$data.list, pathway.list)
      choices <- nodes.to.js.choices(opts)
    } else {
      genes <- to.char.vec(req$value)
      pw <- sort(get.list.selectable.pathways(genes, rv$data.list, pathway.list))
      choices <- pathways.to.js.choices(pw)
    }
    
    session$sendCustomMessage("wizard_step2_choices", list(seq = req$seq, choices = choices))
  })
  
  output$listFiles <- DT::renderDT({
    if(length(uploaded.files())==0) {
      tab.data <- data.frame("  "=character()," "=character(),check.names = F)
    } else {
      tab.data <- data.frame("  "=uploaded.files()," "=rep("Remove",length(uploaded.files())),check.names = F)
      tab.data[," "] <- shinyInput(actionButton, length(uploaded.files()),'delete_',label = "",icon=icon("trash"),
                                   class = "btn-delete-row",
                                   onclick = paste0('Shiny.onInputChange( \"delete_button\" , this.id, {priority: \"event\"})'))
    }
    datatable(tab.data, options = list(dom="t",ordering=F, language = list(
      zeroRecords = "No files yet"),
      initComplete = JS(
        "function(settings, json) {",
        "$(this.api().table().header()).css({'background-color': '#2f2f38','color': '#e4e4e8'});",
        "$(this.api().table().body()).css({'background-color': '#2f2f38','color': '#e4e4e8'});",
        "}")
    ),rownames = F,escape=F)
  })
  
  observeEvent(input$delete_button, {
    start.loading()
    on.exit(stop.loading(), add = TRUE)
    selectedRow <- as.numeric(strsplit(input$delete_button, "_")[[1]][2])
    rem.organism <- rv$data.list[[selectedRow]]$organism
    freq.organisms <- table(sapply(rv$data.list,function(el){el$organism}))
    if(freq.organisms[rem.organism]==1) {
      metapathway.list[[rem.organism]] <<- NULL
      pathway.list[[rem.organism]] <<- NULL
    }
    rv$data.list[[selectedRow]] <- NULL
    updateSelectInput(session,"uploadedFiles",choices=input$uploadedFiles[-selectedRow],selected=input$uploadedFiles[-selectedRow])
    
    refresh.search.setup()
    shinyjs::hide("updatingMsg")
  })
  
  observeEvent(input$hiddenUpload,{
    file.list <- input$hiddenUpload
    req(file.list)
    start.loading()
    on.exit(stop.loading(), add = TRUE)
    dataname.list <- c()
    for(i in 1:nrow(file.list)) {
      file <- file.list[i,]
      dataname <- strsplit(file$name,"\\.")[[1]][1]
      file.data <- tryCatch(read.phensim.file(file$datapath), error = function(e) NULL)
      if(is.null(file.data) || length(file.data$organism) == 0 || is.na(file.data$organism)) {
        showNotification(
          paste0("Impossibile leggere '", file$name, "': formato non riconosciuto o organismo non supportato."),
          type = "error", duration = 8
        )
        next
      }
      existing.names <- c(names(rv$data.list), dataname.list)
      if(dataname %in% existing.names) {
        suffix <- 2
        candidate <- paste0(dataname,"_",suffix)
        while(candidate %in% existing.names) {
          suffix <- suffix + 1
          candidate <- paste0(dataname,"_",suffix)
        }
        dataname <- candidate
      }
      rv$data.list[[dataname]] <- file.data
      organism <- as.character(file.data$organism)
      if(!organism %in% names(metapathway.list)) {
        metapathway.list[[organism]] <<- readRDS(paste0("Data/Metapathways/",organism,".rds"))
        organism.pathways <- readRDS(paste0("Data/Pathways/",organism,".rds"))
        organism.pathways$node.type <- classify.node.type(organism.pathways$node)
        pathway.list[[organism]] <<- organism.pathways
      }
      dataname.list <- c(dataname.list,dataname)
    }
    updateSelectInput(session,"uploadedFiles",choices=c(input$uploadedFiles,dataname.list),selected=c(input$uploadedFiles,dataname.list))
    refresh.search.setup()
  })
  
  plot.trigger <- reactive({
    sel <- input$wizardSelection
    list(pathways = if(is.null(sel)) NULL else to.char.vec(sel$pathway),
         genes = if(is.null(sel)) NULL else to.char.vec(sel$gene),
         networks = input$networkSel,
         hide = resolve.hide.elements(input$showElements),
         view.mode = if(is.null(sel)) "neighbors" else sel$outputType,
         max.hops = if(is.null(sel)) 1 else sel$maxHops,
         forward = is.null(sel) || is.null(sel$forward) || isTRUE(sel$forward),
         backward = is.null(sel) || is.null(sel$backward) || isTRUE(sel$backward),
         # come nel wizard, se il campo manca vale il default (attivo)
         only.perturbed = is.null(sel) || is.null(sel$onlyPerturbed) || isTRUE(sel$onlyPerturbed),
         data.list = rv$data.list)
  })
  plot.trigger.d <- debounce(plot.trigger, 400)
  
  observeEvent(plot.trigger(), {
    shinyjs::disable("networkSel")
    shinyjs::disable("showElements")
    shinyjs::runjs("$('#networkSel').selectpicker('refresh');")
    shinyjs::show("updatingMsg")
  }, ignoreInit = TRUE)
  
  legend.info <- reactiveVal(NULL)
  
  output$plotPathway <- renderVisNetwork({
    trig <- plot.trigger.d()
    on.exit({
      shinyjs::enable("networkSel")
      shinyjs::enable("showElements")
      shinyjs::runjs("$('#networkSel').selectpicker('refresh');")
      shinyjs::hide("updatingMsg")
    })
    resolved.view.mode <- if(is.null(trig$view.mode)) "neighbors" else trig$view.mode
    resolved.max.hops <- if(is.null(trig$max.hops) || is.na(trig$max.hops) || trig$max.hops < 1) 1 else trig$max.hops
    ready <- !is.empty(trig$pathways) && !is.empty(trig$genes) && !is.empty(trig$networks)
    if(ready){
      multilayer.net <- build.pathway.net(trig$data.list,metapathway.list,pathway.list,ortho.list,
                                          trig$networks,trig$pathways,trig$genes,trig$hide,
                                          view.mode = resolved.view.mode,
                                          max.hops = resolved.max.hops,
                                          forward = isTRUE(trig$forward), backward = isTRUE(trig$backward),
                                          only.perturbed = isTRUE(trig$only.perturbed))
      pathway.plot <- plot.pathway(multilayer.net$nodes,multilayer.net$edges,view.mode = resolved.view.mode)
      legend.info(if(nrow(multilayer.net$nodes)>0) get.legend.info(multilayer.net$nodes) else NULL)
      pathway.plot
    } else {
      legend.info(NULL)
      NULL
    }
  })
  
  output$graphLegend <- renderUI({
    info <- legend.info()
    if(is.null(info)) return(NULL)
    tagList(
      lapply(seq_along(info$net.names), function(i) {
        tags$div(style = "display:flex; align-items:center; gap:8px; margin-bottom:8px;",
                 tags$div(style = paste0("width:16px; height:16px; border-radius:50%; flex-shrink:0; background:grey; border:3px solid ", info$colors[i], ";")),
                 tags$span(info$net.names[i], style = "font-size:13px; word-break:break-word;")
        )
      }),
      tags$div(style = "display:flex; align-items:center; gap:8px; margin-bottom:14px;",
               tags$div(style = "width:14px; height:14px; flex-shrink:0; background:white; border:3px solid black;"),
               tags$span("Endpoint", style = "font-size:13px;")
      ),
      tags$div(style = "display:flex; align-items:center; gap:8px; margin-bottom:14px;",
               tags$div(style = "width:14px; height:14px; border-radius:50%; flex-shrink:0; background:grey; border:4px solid #8E44AD;"),
               tags$span("Reference node", style = "font-size:13px;")
      ),
      tags$div(
        tags$div("Score", style = "font-size:13px; text-align:center; margin-bottom:3px;"),
        tags$div(style = "width:100%; height:14px; border:1px solid #999; background:linear-gradient(to right, blue, grey, red);"),
        tags$div(style = "display:flex; justify-content:space-between; font-size:11px; margin-top:2px;",
                 tags$span("MIN"), tags$span("MAX")
        )
      )
    )
  })
  
  observeEvent(rv$common.pathways, {
    choices <- if(is.null(rv$common.pathways)) list() else pathways.to.js.choices(sort(rv$common.pathways))
    session$sendCustomMessage("pathway_filter_init", list(choices = choices))
  }, ignoreNULL = FALSE)
  
  node.comparison.base <- reactive({
    build.node.comparison.table(rv$data.list, pathway.list, ortho.list)
  })
  
  node.comparison.data <- reactive({
    filter.node.comparison.table(node.comparison.base(), to.char.vec(input$nodeComparisonPathwayFilter))
  })
  
  output$nodeComparisonTable <- DT::renderDT({
    tbl <- node.comparison.data()
    if(nrow(tbl) == 0) {
      return(datatable(data.frame(Message = "No nodes to show (no files loaded, or no node matches the selected pathways)"), options = list(dom = "t"), rownames = FALSE))
    }
    
    abs.max <- compute.abs.max(tbl)
    table.cols <- node.comparison.columns(tbl)
    score.cols <- table.cols$score.cols
    name.cols <- table.cols$name.cols
    score.col.indices <- match(score.cols, colnames(tbl)) - 1
    name.col.indices <- match(name.cols, colnames(tbl)) - 1
    delta.col.index <- match("delta", colnames(tbl)) - 1
    pathways.col.index <- match("pathwaysList", colnames(tbl)) - 1
    
    display.names <- colnames(tbl)
    organisms <- sub("^nodeName\\.", "", name.cols)
    display.names[name.col.indices + 1] <- if(length(name.cols) == 1) "Node" else paste0("Node (", organisms, ")")
    display.names[delta.col.index + 1] <- "Delta"
    
    display.tbl <- tbl
    display.tbl[,c(score.cols,"delta")] <- lapply(display.tbl[,c(score.cols,"delta"),drop=FALSE], function(x) round(x,2))
    
    color.js <- sprintf("
      function(td, cellData, rowData, row, col) {
        $(td).css('border', '3px solid #fff');
        $(td).css('position', 'relative');
        if (cellData === null || cellData === undefined) {
          $(td).css('background-color', '#fff');
          td.innerHTML = '<span style=\"color:#aaa; font-style:italic; font-size:12px;\">Not present</span>';
          return;
        }
        var v = parseFloat(cellData);
        var ABS_MAX = %s;
        var sign = v < 0 ? -1 : (v > 0 ? 1 : 0);
        var transformed = sign * Math.sqrt(Math.abs(v));
        var transformedMax = Math.sqrt(ABS_MAX);
        var t = Math.max(0, Math.min(1, (transformed + transformedMax) / (2*transformedMax)));
        var r,g,b;
        if (t <= 0.5) {
          var k = t / 0.5;
          r = Math.round(k*190); g = Math.round(k*190); b = Math.round(255 + k*(190-255));
        } else {
          var k = (t-0.5) / 0.5;
          r = Math.round(190 + k*(255-190)); g = Math.round(190 - k*190); b = Math.round(190 - k*190);
        }
        $(td).css('background-color', 'rgb('+r+','+g+','+b+')');
        $(td).addClass('node-cmp-score-cell');
        td.innerHTML = '<span class=\"node-cmp-tooltip\">' + v.toFixed(2) + '</span>';
      }", abs.max)
    
    node.tooltip.js <- sprintf("
      function(td, cellData, rowData, row, col) {
        if (cellData === null || cellData === undefined) {
          $(td).css('background-color', '#fff');
          td.innerHTML = '<span style=\"color:#aaa; font-style:italic; font-size:12px; font-weight:normal;\">Not present</span>';
          return;
        }
        var pathwaysList = rowData[%s];
        if (!pathwaysList) { return; }
        $(td).addClass('node-cmp-name-cell');
        var pathwayNames = pathwaysList.split('|||');
        td.innerHTML = cellData + ' <span class=\"node-cmp-pathway-badge\">' + pathwayNames.length + '</span>';
        td.onclick = function(ev) {
          ev.stopPropagation();
          var pop = document.getElementById('nodeCmpPathwayPopover');
          if (!pop) {
            pop = document.createElement('div');
            pop.id = 'nodeCmpPathwayPopover';
            pop.className = 'node-cmp-pathway-popover';
            pop.innerHTML = '<div class=\"node-cmp-popover-header\">' +
              '<span class=\"node-cmp-popover-title\"></span>' +
              '<button type=\"button\" class=\"node-cmp-popover-close\">\\u00d7</button></div>' +
              '<div class=\"node-cmp-popover-body\"></div>';
            document.body.appendChild(pop);
            pop.querySelector('.node-cmp-popover-close').addEventListener('click', function(e) {
              e.stopPropagation();
              pop.style.display = 'none';
            });
            document.addEventListener('click', function(e) {
              if (pop.style.display === 'block' && !pop.contains(e.target)) {
                pop.style.display = 'none';
              }
            });
          }
          pop.querySelector('.node-cmp-popover-title').textContent = cellData + ' \\u2014 pathways';
          pop.querySelector('.node-cmp-popover-body').innerHTML = pathwayNames.join('<br>');
          pop.style.display = 'block';
          pop.style.visibility = 'hidden';
          var rect = td.getBoundingClientRect();
          var popRect = pop.getBoundingClientRect();
          var left = Math.min(rect.left, window.innerWidth - popRect.width - 10);
          left = Math.max(10, left);
          pop.style.left = left + 'px';
          if (rect.bottom + popRect.height + 8 > window.innerHeight) {
            pop.style.top = 'auto';
            pop.style.bottom = (window.innerHeight - rect.top + 4) + 'px';
          } else {
            pop.style.bottom = 'auto';
            pop.style.top = (rect.bottom + 4) + 'px';
          }
          pop.style.visibility = 'visible';
        };
      }", pathways.col.index)
    
    datatable(display.tbl,
              colnames = display.names,
              rownames = FALSE,
              filter = "none",
              selection = "none",
              options = list(
                pageLength = 20,
                lengthMenu = list(c(20,50,100), c("20","50","100")),
                order = list(list(delta.col.index, "desc")),
                columnDefs = list(
                  list(targets = score.col.indices, createdCell = JS(color.js)),
                  list(targets = name.col.indices, className = "node-cmp-name-col", createdCell = JS(node.tooltip.js)),
                  list(targets = pathways.col.index, visible = FALSE)
                )
              ))
  }, server = TRUE)
  
}
