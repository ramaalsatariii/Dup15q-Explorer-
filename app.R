# Dup15q organoid explorer
# Place this file next to the previously created shiny_data folder.
# The analysis is precomputed; this app does not rerun edgeR or GSEA.
library(shiny)
library(ggplot2)

DATA_DIR <- "shiny_data"
GSEA_DIR <- file.path(DATA_DIR, "gsea_results")
keys <- c("L56_day50", "L56_day100", "L56_day150", "IPC_day50", "IPC_day100", "IPC_day150")
labels <- c("L5–6 · day 50", "L5–6 · day 100", "L5–6 · day 150", "IPC · day 50", "IPC · day 100", "IPC · day 150")
comparison_choices <- setNames(keys, labels)
group_cols <- c("Control" = "#C57C82", "Dup15q" = "#438B91")

read_table <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch(read.csv(path, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
}
load_gsea <- function(key) {
  x <- read_table(file.path(GSEA_DIR, paste0("gsea_", key, ".csv")))
  if (is.null(x) || !all(c("ID", "Description", "NES", "p.adjust") %in% names(x))) return(NULL)
  x$comparison <- rep(key, nrow(x))
  x
}
gsea_tables <- setNames(lapply(keys, load_gsea), keys)
valid_gsea <- Filter(Negate(is.null), gsea_tables)
if (length(valid_gsea)) {
  all_gsea <- do.call(rbind, lapply(valid_gsea, function(x) x[, c("ID", "Description", "NES", "p.adjust", "comparison"), drop = FALSE]))
  term_catalog <- unique(all_gsea[, c("ID", "Description"), drop = FALSE])
  term_catalog <- term_catalog[!duplicated(term_catalog$ID) & !is.na(term_catalog$ID), , drop = FALSE]
  term_catalog <- term_catalog[order(term_catalog$Description), , drop = FALSE]
} else {
  all_gsea <- data.frame(ID = character(), Description = character(), NES = numeric(), p.adjust = numeric(), comparison = character())
  term_catalog <- data.frame(ID = character(), Description = character())
}
score_data <- read_table(file.path(DATA_DIR, "l56_score_summary.csv"))

# File names match the pseudobulk and GSEA blocks used in the project.
file_prefix <- function(key) {
  day <- sub("^.*day", "", key)
  if (grepl("^L56", key)) file.path(DATA_DIR, paste0("l56_day", day))
  else file.path(DATA_DIR, "ipc_pseudobulk", paste0("ipc_day", day))
}
read_de <- function(key) read_table(paste0(file_prefix(key), "_de_results.csv"))
read_expr <- function(key) read_table(paste0(file_prefix(key), "_logcpm.csv"))
read_meta <- function(key) read_table(paste0(file_prefix(key), "_metadata.csv"))
pretty_comp <- function(key) labels[match(key, keys)]
format_p <- function(x) ifelse(is.na(x), "Not available", format.pval(x, digits = 3, eps = 0.0001))
plot_style <- function() theme_minimal(base_size = 13) + theme(
  text = element_text(color = "#344253"), plot.title = element_text(face = "bold", size = 16),
  plot.subtitle = element_text(color = "#647485"), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(color = "#edf0f2"), strip.text = element_text(face = "bold"),
  axis.title = element_text(color = "#4b5c6c"), legend.position = "bottom")

css <- "
@import url('https://fonts.googleapis.com/css2?family=DM+Sans:wght@400;500;600;700&family=Playfair+Display:wght@600;700&display=swap');
:root {--ink:#2c3b4b;--muted:#657587;--accent:#3f8489;--rose:#b96f78;--border:#e7e9e8;}
body{background:#f7f7f4;color:var(--ink);font-family:'DM Sans',sans-serif;font-size:15px;}
.container-fluid{max-width:1380px;padding:0 32px 50px;}
.app-header{padding:30px 0 22px;display:flex;align-items:center;justify-content:space-between;gap:20px;}
.brand{font-weight:700;font-size:16px;letter-spacing:.03em}.brand-dot{display:inline-block;width:11px;height:11px;border-radius:50%;background:#8dbab3;margin-right:9px;}
.header-note{color:#71818a;font-size:13px;}.nav-tabs{border-bottom:1px solid #e2e7e5;margin-bottom:24px}.nav-tabs>li>a{color:#657587;border:0!important;border-radius:0;padding:14px 17px;font-weight:600}.nav-tabs>li.active>a,.nav-tabs>li.active>a:hover{color:#356f74!important;background:transparent!important;box-shadow:inset 0 -3px #83b7ad}.nav-tabs>li>a:hover{background:transparent;color:#315f65}
.hero{background:linear-gradient(115deg,#e5f0eb 0%,#f7eeec 64%,#f3edf4 100%);border:1px solid #e8ece7;border-radius:20px;padding:38px 42px;min-height:245px;position:relative;overflow:hidden}.hero:after{content:'';position:absolute;width:270px;height:270px;border:1px solid rgba(90,148,143,.24);border-radius:50%;right:6%;top:-70px;box-shadow:0 0 0 35px rgba(143,183,174,.09),0 0 0 72px rgba(143,183,174,.07);pointer-events:none}.eyebrow{color:#48867e;font-size:11px;text-transform:uppercase;letter-spacing:.16em;font-weight:700}.hero h1,.section-title{font-family:'Playfair Display',Georgia,serif;font-weight:600}.hero h1{font-size:42px;line-height:1.12;max-width:650px;margin:13px 0}.hero p{max-width:660px;color:#536776;line-height:1.7;font-size:16px}.tag-pill{display:inline-block;background:rgba(255,255,255,.7);color:#50726f;border-radius:40px;padding:6px 12px;margin:5px 5px 0 0;font-size:12px;font-weight:700}
.section-heading{margin:35px 0 16px}.section-title{font-size:26px;margin:0 0 8px}.section-copy{color:var(--muted);line-height:1.65;max-width:850px;margin-bottom:18px}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:16px}.card,.panel-box{background:#fff;border:1px solid var(--border);border-radius:16px;box-shadow:0 7px 24px rgba(55,72,72,.035)}.card{padding:22px}.card-index{font-size:11px;font-weight:700;letter-spacing:.1em;color:#6e9d96}.card h3{font-size:17px;font-weight:700;margin:12px 0 8px}.card p{color:var(--muted);line-height:1.6;margin:0}.two-col{display:grid;grid-template-columns:1fr 1fr;gap:16px}.panel-box{padding:24px;margin-bottom:18px}.panel-box h3{font-size:17px;font-weight:700;margin:0 0 8px}.panel-box p{color:var(--muted);line-height:1.65}.note{background:#f2f7f4;border-left:3px solid #8dbab3;border-radius:8px;padding:14px 16px;color:#50686a;line-height:1.6;margin:16px 0}.soft-rose{background:#faf2f1;border-color:#d5a1a1;color:#705f63}.controls{background:#f7faf8;border:1px solid #e9f0ec;border-radius:12px;padding:17px 18px 2px;margin:18px 0}.form-group label{font-weight:600;font-size:13px;color:#495e68}.form-control,.selectize-input{border:1px solid #dbe4df!important;border-radius:9px!important;box-shadow:none!important}.form-control:focus,.selectize-input.focus{border-color:#7eb0a5!important;box-shadow:0 0 0 3px #e2f0e8!important}.shiny-output-error-validation{color:#71818a;font-size:14px;padding:14px}.table{font-size:14px}.table>thead>tr>th{border-bottom:1px solid #dfe7e3;color:#596b78}.table>tbody>tr>td{border-top:1px solid #f1f3f2}details{margin:10px 0;color:#536776}summary{cursor:pointer;font-weight:600;color:#43817e}a{color:#3d827f}a:hover{color:#2a6865}.muted{color:#72818b;font-size:13px}.divider{border-top:1px solid #edf0ee;margin:25px 0}.footer{color:#90a09d;font-size:12px;margin-top:28px}.shiny-notification{border-radius:10px}
@media(max-width:850px){.cards,.two-col{grid-template-columns:1fr}.container-fluid{padding:0 16px 30px}.hero{padding:26px}.hero h1{font-size:32px}.header-note{display:none}.hero:after{opacity:.4}.nav-tabs>li>a{padding:10px 8px;font-size:12px}}
"

ui <- fluidPage(
  tags$head(tags$style(HTML(css))),
  div(class="app-header", div(class="brand",span(class="brand-dot"),"THE DUP15q EXPLORER"), div(class="header-note","A single-cell organoid study  ·  interactive research project")),
  tabsetPanel(id="main_tab",
    tabPanel("Home", value="home",
      div(class="hero", div(class="eyebrow","A WINDOW INTO DEVELOPING CELLS"),
          h1("Explore gene expression in dup15q organoids"),
          p("Follow a chromosome duplication from genes to cell types and biological processes, using single-cell data from a developing brain organoid model."),
          span(class="tag-pill","2 cell types"),span(class="tag-pill","3 time points"),span(class="tag-pill","6 cell lines")),
      div(class="section-heading",h2(class="section-title","The story behind the data"),p(class="section-copy","A quick guide to the biology and the experiment.")),
      div(class="cards",
          div(class="card",div(class="card-index","01  /  THE GENETICS"),h3("What is dup15q?"),p("Dup15q syndrome involves extra copies of a region of chromosome 15. It is associated with neurodevelopmental differences, including autism in some people. The duplicated region includes genes such as UBE3A.")),
          div(class="card",div(class="card-index","02  /  THE MODEL"),h3("What are brain organoids?"),p("Brain organoids are three-dimensional cell cultures grown from stem cells. They model aspects of early brain development and allow researchers to examine different developing cell populations.")),
          div(class="card",div(class="card-index","03  /  THE QUESTION"),h3("What are we comparing?"),p("We compare gene expression in dup15q and control organoids, looking at particular cell types and three time points of development in culture."))),
      div(class="section-heading",h2(class="section-title","The data"),p(class="section-copy","The original organoid dataset contains 106,302 single-cell profiles. The analyses in this app focus on two annotated populations.")),
      div(class="two-col",
          div(class="panel-box",h3("Two cell populations"),p(strong("L5–6 neurons")," are annotated as neurons resembling cortical layers 5–6. ",strong("Intermediate progenitor cells (IPCs)")," are developing cells that can give rise to neurons."),p("Each cell was measured individually; the gene comparison combines cells of the same type from each line into a pseudobulk profile.")),
          div(class="panel-box",h3("Three snapshots in time"),p("The organoids were sampled at ",strong("50, 100 and 150 days in vitro"),". These are different cells sampled from organoids at each age—not the same cells followed over time."),p("The single-cell score view focuses on days 50 and 150. Gene and pathway comparisons include all three days."))),
      div(class="panel-box",h3("Meet the cell lines"),p("The study includes three lines in each group. Each line contributes its own profile to the group comparison."),
          tags$table(class="table",tags$thead(tags$tr(tags$th("Group"),tags$th("Cell lines"))),tags$tbody(
            tags$tr(tags$td("Control"),tags$td("13234 · CBY48 · PB_BD1")),
            tags$tr(tags$td("Dup15q"),tags$td("DUP1_8 · Rx68i · SCC115")))),
          p(class="muted"," ... ")),
      div(class="panel-box",h3("Explore sample coverage"),p("Choose a cell type and day to see which lines contribute to that comparison. Cell counts are shown where they are available in the saved summaries."),
          div(class="controls",selectInput("coverage_comp","Cell type and day",choices=comparison_choices,selected="L56_day100")),
          tableOutput("coverage_table")),
      div(class="section-heading",h2(class="section-title","Choose where to start")),
      div(class="cards",
          div(class="card",div(class="card-index","01  /  CELL SCORES"),h3("See the cell-level picture"),p("Compare two gene-set expression scores in L5–6 neurons at days 50 and 150.")),
          div(class="card",div(class="card-index","02  /  GENES"),h3("Explore a gene"),p("Choose a cell type, day and gene to see the statistical result behind it.")),
          div(class="card",div(class="card-index","03  /  PROCESSES"),h3("Follow a biological process"),p("Compare GO gene sets across samples, then examine the GSEA curve and its leading genes."))),
      div(class="note",strong("Source study: "),a("Single-cell analysis of dup15q syndrome reveals developmental and postnatal molecular changes in autism",href="https://doi.org/10.1038/s41467-025-61184-4",target="_blank"),". This app is an exploratory reanalysis of the organoid data.")),
    tabPanel("Cell scores", value="scores",
      div(class="section-heading",div(class="eyebrow","SINGLE-CELL VIEW"),h2(class="section-title","Gene-set expression in L5–6 neurons"),p(class="section-copy","See how a chosen set of genes is expressed in cells from each line. Each point is the median score for that line, and lines connect the day-50 and day-150 snapshots.")),
      div(class="panel-box",div(class="controls",selectInput("score_choice","Choose a gene set",choices=c("Neuron development"="neuron_dev_pooled1","Synaptic signaling"="synaptic_score1"))),
          plotOutput("score_plot",height="450px"),p(class="muted","Lines connect summaries from the same cell line."),
          tags$details(tags$summary("What does the score mean?"),p("The score summarizes expression of genes associated with the selected term relative to control genes. It is not a direct measurement of neuronal maturity or synaptic function.")),
          tags$details(tags$summary("View the line-level values and cell counts"),tableOutput("score_table")))),
    tabPanel("Gene explorer", value="genes",
      div(class="section-heading",div(class="eyebrow","GENE-LEVEL VIEW"),h2(class="section-title","Explore a gene"),p(class="section-copy","Select one comparison to see the estimated gene difference alongside the individual pseudobulk lines.")),
      div(class="panel-box",div(class="controls",fluidRow(column(5,selectInput("gene_comp","Cell type and day",choices=comparison_choices,selected="L56_day100")),column(7,selectizeInput("gene","Choose a gene",choices=NULL)))),
          uiOutput("gene_result"),plotOutput("gene_plot",height="410px"),p(class="muted","Each point is one line. Values are normalized log2 counts per million."))),
    tabPanel("Pathway explorer", value="pathways",
      div(class="section-heading",div(class="eyebrow","BIOLOGICAL PROCESSES"),h2(class="section-title","Explore gene-set patterns"),p(class="section-copy","Discover where GO biological-process genes appear in the ranked dup15q-vs-control comparison. Follow one term from an overview to its contributing genes.")),
      tabsetPanel(type="pills",
        tabPanel("Compare across time",
          div(class="panel-box",h3("Compare GO terms"),p("Choose a process to include it alongside the strongest returned terms from each comparison."),
              div(class="controls",selectizeInput("heat_term","GO term to highlight",choices=NULL)),
              plotOutput("heatmap",height="650px"),p(class="muted","Red: higher-expression end in dup15q. Blue: lower-expression end. * marks FDR < 0.05 within that comparison. Grey: term was not returned."),
              p(class="muted","The displayed overview includes up to two significant terms from each comparison and your selected term. Related GO terms can share genes."))),
        tabPanel("Explore one comparison",
          div(class="panel-box",h3("Top GO terms"),p("Choose the cell population and day you want to explore."),
              div(class="controls",fluidRow(column(7,selectInput("dot_comp","Cell type and day",choices=comparison_choices,selected="L56_day100")),column(5,checkboxInput("sig_only","Show only FDR < 0.05",TRUE)))),
              plotOutput("dot_plot",height="550px"),p(class="muted","Point position is the normalized enrichment score (NES); size is the tested gene-set size."))),
        tabPanel("Understand a term",
          div(class="panel-box",h3("Follow a GO term through the data"),p("Choose a comparison and a biological process. The card explains its direction; the curve and table show the genes behind it."),
              div(class="controls",fluidRow(column(4,selectInput("detail_comp","Cell type and day",choices=comparison_choices,selected="L56_day100")),column(8,selectizeInput("detail_term","GO biological process",choices=NULL)))),
              uiOutput("gsea_explanation"),
              tags$details(tags$summary("How do I read the GSEA curve?"),p("All tested genes are ranked from the higher-expression-in-dup15q end on the left to the lower-expression end on the right. Marks show where genes in the selected set occur. The running curve rises when a set gene is encountered and falls when other genes are passed. Its largest departure from zero gives the enrichment direction."),p("This horizontal axis is a ranking of genes, not developmental time.")),
              plotOutput("gsea_curve",height="510px"),
              div(class="divider"),h3("Leading-edge genes"),p("These genes contribute to the enrichment signal. They are ordered toward the enriched end of the ranking, not by proven biological importance."),
              tableOutput("leading_table"),
              uiOutput("lead_gene_ui"),plotOutput("lead_gene_plot",height="380px"),
              p(class="muted","A gene’s own FDR and the GO term’s FDR answer different questions. A leading-edge gene does not have to be significant on its own."))))),
    tabPanel("Methods & notes", value="methods",
      div(class="section-heading",div(class="eyebrow","ABOUT THE ANALYSIS"),h2(class="section-title","Methods and interpretation"),p(class="section-copy","A concise guide to how the figures were made and what they represent.")),
      div(class="two-col",div(class="panel-box",h3("Single-cell gene-set scores"),p("Seurat scores each cell using the expression of a selected gene set relative to control genes. The app summarizes these cell scores with a median for each line. Both scores use a common calculation across the selected cells."),p("The score describes relative expression of the genes in the set; it is not a validated measure of maturity or a direct test of synaptic function.")),
          div(class="panel-box",h3("Pseudobulk differential expression"),p("Raw counts from cells of the same type, line and day were summed to create one profile per line. Genes were filtered, TMM normalization factors calculated, and an edgeR quasi-likelihood model used to compare dup15q with controls."),p("A positive log2 fold change means higher estimated expression in dup15q. FDR is the multiple-testing-adjusted p-value."))),
      div(class="two-col",div(class="panel-box",h3("Gene-set enrichment"),p("For each comparison, tested genes were ranked by the signed square root of the edgeR F statistic. GSEA asks whether genes from a GO biological-process set tend toward an end of that ranked list."),p("Positive NES indicates the higher-expression-in-dup15q end; negative NES indicates the lower-expression end. A gene set’s FDR is adjusted within its comparison.")),
          div(class="panel-box",h3("Scope and limitations"),p("This is an exploratory reanalysis of organoid data from three lines per group. Some line–day combinations have few cells, and technical and biological differences can influence results."),p("Differences in significance across days do not by themselves test whether effects changed across days. RNA expression and enrichment scores do not directly measure pathway activity."))),
      div(class="note",a("Read the original study",href="https://doi.org/10.1038/s41467-025-61184-4",target="_blank")," · Data: dup15q cortical organoid single-cell profiles."))
  ),
  div(class="footer","Dup15q organoid explorer  ·  Exploratory research and course project")
)

server <- function(input, output, session) {
  term_options <- setNames(term_catalog$ID, paste(term_catalog$Description, term_catalog$ID, sep=" — "))
  default_term <- if ("GO:0042254" %in% term_catalog$ID) "GO:0042254" else if (nrow(term_catalog)) term_catalog$ID[1] else character(0)
  updateSelectizeInput(session,"heat_term",choices=term_options,selected=default_term,server=TRUE)
  updateSelectizeInput(session,"detail_term",choices=term_options,selected=default_term,server=TRUE)

  output$coverage_table <- renderTable({
    req(input$coverage_comp)
    m <- read_meta(input$coverage_comp)
    validate(need(!is.null(m), "Sample metadata are not available for this comparison."))
    if (!"n_cells" %in% names(m)) {
      m$n_cells <- NA_integer_
      if (grepl("^L56", input$coverage_comp) && !is.null(score_data) && all(c("DIV", "line", "n_cells") %in% names(score_data))) {
        day <- as.numeric(sub("^.*day", "", input$coverage_comp))
        d <- score_data[as.numeric(as.character(score_data$DIV)) == day, , drop = FALSE]
        m$n_cells <- d$n_cells[match(as.character(m$line), as.character(d$line))]
      }
    }
    m[, intersect(c("line", "diagnosis", "sample", "n_cells", "seq_batch", "capture_batch"), names(m)), drop = FALSE]
  }, na = "Not available")

  output$score_plot <- renderPlot({
    validate(need(!is.null(score_data),"Score file not found. Place l56_score_summary.csv in shiny_data."),need(input$score_choice %in% names(score_data),"The selected score column is missing."))
    x <- score_data; x$day <- as.numeric(as.character(x$DIV)); x$score <- x[[input$score_choice]]
    x <- x[x$day %in% c(50,150), ,drop=FALSE]
    title <- if (input$score_choice=="synaptic_score1") "Synaptic-signaling gene-set score" else "Neuron-development gene-set score"
    ggplot(x,aes(x=day,y=score,group=line,color=diagnosis)) + geom_line(alpha=.55,linewidth=.8) + geom_point(size=3.1) + facet_wrap(~diagnosis) + scale_color_manual(values=group_cols) + scale_x_continuous(breaks=c(50,150)) + labs(title=title,subtitle="L5–6 neurons · one line per cell line",x="Days in vitro",y="Median gene-set score",color="Group") + plot_style()
  })
  output$score_table <- renderTable({
    validate(need(!is.null(score_data),"Score data are not available."))
    x <- score_data[, intersect(c("DIV","diagnosis","line","n_cells","synaptic_score1","neuron_dev_pooled1"),names(score_data)),drop=FALSE]
    x[order(as.numeric(as.character(x$DIV)),x$diagnosis,x$line),,drop=FALSE]
  },digits=4)

  # Gene selector is local to the gene explorer.
  observeEvent(input$gene_comp, {
    x <- read_de(input$gene_comp)
    choices <- if (!is.null(x) && "gene" %in% names(x)) sort(unique(as.character(x$gene))) else character(0)
    chosen <- if ("UBE3A" %in% choices) "UBE3A" else if(length(choices)) choices[1] else character(0)
    updateSelectizeInput(session,"gene",choices=choices,selected=chosen,server=TRUE)
  },ignoreNULL=FALSE)
  gene_result <- reactive({
    req(input$gene_comp,input$gene)
    x <- read_de(input$gene_comp)
    validate(need(!is.null(x),"Differential-expression results are not available for this comparison."),need(all(c("gene","logFC","FDR") %in% names(x)),"The results file is missing required columns."))
    row <- x[x$gene == input$gene,,drop=FALSE]
    validate(need(nrow(row)>0,"This gene was not returned for this comparison."))
    row[1,,drop=FALSE]
  })
  output$gene_result <- renderUI({
    x <- gene_result(); direction <- if(is.na(x$logFC)) "not available" else if(x$logFC>0) "higher in dup15q" else if(x$logFC<0) "lower in dup15q" else "no estimated difference"
    div(class="note",strong(input$gene)," · Estimated expression: ",strong(direction)," · log2 fold change: ",round(x$logFC,3)," · gene FDR: ",format_p(x$FDR))
  })
  draw_line_expression <- function(key,gene) {
    e <- read_expr(key); m <- read_meta(key)
    validate(need(!is.null(e),paste("Expression file is not available for",pretty_comp(key),". Run the data preparation script.")),need(!is.null(m),"Sample metadata are not available for this comparison."),need(all(c("line","diagnosis","seq_batch") %in% names(m)),"Sample metadata are missing required columns."),need("gene" %in% names(e),"The expression table has no gene column."))
    r <- e[e$gene==gene,,drop=FALSE]
    validate(need(nrow(r)==1,"This gene was not retained in the expression table for this comparison."),need(all(m$line %in% names(r)),"The line names do not match the expression table."))
    values <- as.numeric(unlist(r[1,as.character(m$line),drop=FALSE],use.names=FALSE))
    p <- data.frame(line=m$line,diagnosis=m$diagnosis,seq_batch=m$seq_batch,logCPM=values)
    ggplot(p,aes(x=line,y=logCPM,color=diagnosis,shape=seq_batch)) + geom_point(size=3.7) + scale_color_manual(values=group_cols) + labs(title=paste(gene,"expression by line"),subtitle=pretty_comp(key),x="Cell line",y="Normalized expression (log2 CPM)",color="Group",shape="Sequencing batch") + plot_style() + theme(axis.text.x=element_text(angle=40,hjust=1))
  }
  output$gene_plot <- renderPlot({ req(input$gene_comp,input$gene); draw_line_expression(input$gene_comp,input$gene) })

  output$heatmap <- renderPlot({
    req(input$heat_term); validate(need(nrow(all_gsea)>0,"No saved GSEA tables were found."))
    top_ids <- unique(unlist(lapply(valid_gsea,function(x) {y<-x[!is.na(x$p.adjust)&x$p.adjust<.05,,drop=FALSE]; if(!nrow(y)) return(character(0)); head(as.character(y$ID[order(y$p.adjust)]),2)}),use.names=FALSE))
    chosen <- unique(c(top_ids,input$heat_term))
    grid <- expand.grid(ID=chosen,comparison=keys,stringsAsFactors=FALSE)
    z <- merge(grid,all_gsea[,c("ID","comparison","NES","p.adjust"),drop=FALSE],by=c("ID","comparison"),all.x=TRUE,sort=FALSE)
    z$term <- paste(term_catalog$Description[match(z$ID,term_catalog$ID)],z$ID,sep=" · ")
    z$star <- ifelse(!is.na(z$p.adjust)&z$p.adjust<.05,"*","")
    z$comparison <- factor(z$comparison,levels=keys,labels=labels)
    ggplot(z,aes(x=comparison,y=term,fill=NES)) + geom_tile(color="white",linewidth=.4) + geom_text(aes(label=star),size=5,color="#263a43") + scale_fill_gradient2(low="#7296bd",mid="#f8f8f4",high="#cc8b8c",midpoint=0,na.value="#e6e8e7") + labs(title="GO enrichment across comparisons",x=NULL,y=NULL,fill="NES") + plot_style() + theme(axis.text.x=element_text(angle=35,hjust=1),panel.grid=element_blank())
  })
  output$dot_plot <- renderPlot({
    req(input$dot_comp); x <- gsea_tables[[input$dot_comp]]
    validate(need(!is.null(x),"This comparison’s GSEA table is not available."))
    if(isTRUE(input$sig_only)) x <- x[!is.na(x$p.adjust)&x$p.adjust<.05,,drop=FALSE]
    validate(need(nrow(x)>0,"No terms to show. Uncheck ‘Show only FDR < 0.05’ to explore the returned terms."),need("setSize" %in% names(x),"The gene-set size column is missing."))
    x <- head(x[order(x$p.adjust,na.last=TRUE),,drop=FALSE],15)
    ggplot(x,aes(x=NES,y=reorder(Description,NES),size=setSize,color=p.adjust)) + geom_vline(xintercept=0,linetype="dotted",color="#9aacaa") + geom_point(alpha=.85) + scale_color_gradient(low="#b7737f",high="#81a8ae") + labs(title=paste("Top GO terms ·",pretty_comp(input$dot_comp)),x="Normalized enrichment score",y=NULL,size="Set size",color="FDR") + plot_style()
  })
  detail_result <- reactive({
    req(input$detail_comp,input$detail_term); x<-gsea_tables[[input$detail_comp]]
    validate(need(!is.null(x),"The GSEA table for this comparison is not available."))
    y<-x[x$ID==input$detail_term,,drop=FALSE]
    validate(need(nrow(y)>0,"This GO term was not returned for the selected comparison. Choose another term or comparison."))
    y[1,,drop=FALSE]
  })
  output$gsea_explanation <- renderUI({
    x<-detail_result(); direction<-if(is.na(x$NES)) "not available" else if(x$NES>0) "higher-expression-in-dup15q end" else if(x$NES<0) "lower-expression-in-dup15q end" else "center of the ranked list"
    div(class="note",strong("How to read this result"),tags$br(),"Genes associated with ",strong(x$Description)," tend toward the ",strong(direction)," of the ranking. ",tags$br(),"NES: ",round(x$NES,3),"  ·  GO-term FDR: ",format_p(x$p.adjust),". This summarizes an RNA-expression pattern.")
  })
  output$gsea_curve <- renderPlot({
    x<-detail_result(); validate(need(requireNamespace("enrichplot",quietly=TRUE),"Install the enrichplot package to display this curve."))
    path<-file.path(GSEA_DIR,paste0("gsea_object_",input$detail_comp,".rds"))
    validate(need(file.exists(path),"The saved GSEA object is not available for this comparison."))
    obj<-tryCatch(readRDS(path),error=function(e) NULL)
    validate(need(!is.null(obj),"The saved GSEA object could not be read."))
    print(enrichplot::gseaplot2(obj,geneSetID=input$detail_term,title=x$Description))
  })
  leading_genes <- reactive({
    x<-detail_result(); validate(need("core_enrichment" %in% names(x),"No leading-edge information is available for this term."))
    core<-as.character(x$core_enrichment[1]); validate(need(!is.na(core)&&nzchar(core),"No leading-edge genes were returned for this term."))
    ids<-strsplit(core,"/",fixed=TRUE)[[1]]
    ranks<-read_table(file.path(GSEA_DIR,paste0("ranked_genes_",input$detail_comp,".csv")))
    validate(need(!is.null(ranks)&&all(c("gene","ENTREZID","logFC","rank_stat") %in% names(ranks)),"The ranked-gene table is missing or incomplete."))
    rows<-ranks[match(ids,as.character(ranks$ENTREZID)),c("gene","ENTREZID","logFC","rank_stat"),drop=FALSE]
    rows<-rows[!is.na(rows$gene),,drop=FALSE]
    validate(need(nrow(rows)>0,"No leading-edge gene symbols could be matched."))
    # Sort towards the enriched end: positive scores descending, negative ascending.
    rows<-rows[order(rows$rank_stat,decreasing=isTRUE(x$NES>0)),,drop=FALSE]
    de<-read_de(input$detail_comp)
    if(!is.null(de)&&all(c("gene","FDR") %in% names(de))) rows$gene_FDR<-de$FDR[match(rows$gene,de$gene)] else rows$gene_FDR<-NA_real_
    rownames(rows)<-NULL; rows
  })
  output$leading_table <- renderTable({leading_genes()},digits=4)
  output$lead_gene_ui <- renderUI({
    x<-leading_genes(); selectInput("lead_gene","Explore one leading-edge gene",choices=unique(x$gene))
  })
  output$lead_gene_plot <- renderPlot({req(input$lead_gene,input$detail_comp); draw_line_expression(input$detail_comp,input$lead_gene)})
}

shinyApp(ui, server)
