## A shiny app for using gene symbol and exon number 
## to search matching exon deletion and duplication in gnomADv4  
## structure variant data (SVs and CNVs). Default to h38 genome.
## Use processed gnomAD SV (del and dup only) and CNV BED files 
## with selected columns and 1 added to start to be in GenBank style.
## Suppose MANE and MANE Plus Clinical, hg38 v1.4, 19354 transcripts, plus
## a subset of HGMD transcripts not in those data, 3234 transcripts. 
## See related scripts for details. 

library(shiny)
library(bslib)
library(DT)

new_theme = bs_theme(version = 5, bootswatch = "journal") |>
    bs_add_rules("
                .tooltip {
                  --bs-tooltip-max-width: 350px;
                  --bs-tooltip-bg: #01774e;
                  --bs-tooltip-color: #ffffff;
                  --bs-tooltip-opacity: 0.95;
                }
                .tooltip-inner {
                  width: 300px; 
                  padding: 10px 10px; 
                  font-size: 1rem;   
                  text-align: left; 
                }
    ")

ui <- page_sidebar(
    theme = new_theme,
    title = tagList(
        shiny::tags$span(
            shiny::tags$i("gnomADsvSeek"), 
            style = "margin-left: 30px; font-weight: bold; font-size: 1.5rem;"),
        shiny::tags$span(
            shiny::tags$i("Search exon del/dup in gnomAD structure variant data"), 
            style = "margin-top: 5px; font-weight: bold; font-size: 1rem;"),
        shiny::tags$a(
            href = "https://github.com/wshuchen/gnomADsvSeek.git", "GitHub repository",
            target = "_blank",
            style = "margin-top: 5px; margin-right: 30px; 
                    font-size: 1rem; color: white; 
                    text-decoration: underline;"
        )
    ),
    
    ## Input
    sidebar = sidebar(
        width = 300,
        p(HTML("hg38 MANE select + HGMD <br> coding transcripts"), 
            style = "color: green; font-weight: bold; font-size: 18px;"),
        p("For clitical usage, verify the result", style = "color: red;"),
        hr(),
        p(HTML("e.g. PKD1/NM_001009944.3<br>exons 22-30 del<br>or chr16:2099644-2104642 del"), 
            style = "font-size: 1rem;"),
        
        tooltip(
            radioButtons("by_what", HTML("<b>Search by</b>"), 
                     choices = c("gene", "interval"),
                     selected = "gene",
                     inline = TRUE),
            HTML(paste0("Accept gene name and transcipt ID; 
            the later prefered for search because some genes have >= 2 transcripts.
            <br>For interval, spaces are OK as delimits.")),
            placement = "right"
        ),
        textInput("gene", NULL,
                  value = "",
                  placeholder = "name/ID, OR (chr)N:start-end"),
        div(
            class = "from-group shiny-input-container",
            shiny::tags$label("Exon if by gene", class = "control-label", 
                              style = "font-weight: bold;"),
            div(
                style = "display: flex; align-items: center; gap: 20px; width: 100%;",
                div(style = "flex: 1;", numericInput("exon_from", "from", min = 1,
                                                     value = "", width = "100%")),
                shiny::tags$span("-", style = "front-weigth: bold; padding-top: 10px;"), 
                div(style = "flex: 1;", numericInput("exon_to", "to", min = 1,
                                                     value = "", width = "100%"))
            )
        ),
        radioButtons("type", HTML("<b>Type</b>"), 
                     choices = c("del", "dup"),
                     selected = "del",
                     inline = TRUE),
        radioButtons("variant", HTML("<b>Database</b>"), 
                     choices = c("SV", "CNV"),
                     selected = "SV",
                     inline = TRUE),
        radioButtons("limit", HTML("<b>Limit if by gene</b><br>by exon not first or last"), 
                     choices = c("no", "yes"),
                     selected = "no", 
                     inline = TRUE),
        sliderInput("min_overlap", HTML("<b>Minimum overlap</b><br>% of CNV size<br>"),
                    min = 50, max = 100, step = 5, value = 80),
        div(style = "text-align: center;",
            actionButton("search", "Search", 
                         style = "background-color: #01774e;
                                 font-size: 18px; color: white;
                                 height: 40px; width: 120px;")
        ),
        sliderInput("zoom", HTML("<b>Zoom</b>"),
                    min = 0, max = 3, step = 0.5, value = 0),
        div(
            class = "from-group shiny-input-container",
            shiny::tags$label("Liftover", class = "control-label;",
                              style = "font-weight: bold;"),
            shiny::tags$p(style = "margin-top: 2px; margin-bottom: 2px;",
                          "to hg19 for the matching variants"),
            checkboxInput("lift_over", NULL, value = FALSE)
        ),
        tooltip(
            div(
                class = "from-group shiny-input-container",
                shiny::tags$label("Methionine", class = "control-label;",
                                  style = "font-weight: bold;"),
                shiny::tags$p(style = "margin-top: 2px; margin-bottom: 2px;",
                              "retrieve Met positions"),
                checkboxInput("get_met", NULL, value = FALSE)),
                "Output the longest protein only by gene name",
                placement = "right"
        ),
        tooltip(
            div(style = "text-align: center;",
                actionButton("clear", "Clear", 
                         style = "background-color: #01774e;
                                 font-size: 18px; color: white;
                                 height: 40px; width: 120px;"),
            ),
            "Clear the output only; to clear all, remove input and refresh the page",
            placement = "right"
        )
    ),
    
    ## Output
    uiOutput("gene_info"),
    card(card_header(HTML("<b>Query gene</b>")),
         height = "400px",
         DTOutput("gene_exon")),
    card(card_header(HTML("<b>Query CNV</b>")),
         height = "200px",
         tableOutput("cnv_info")),
    uiOutput("error"),
    card(width = "100%",
         height = "auto",
         plotOutput("gene_viz")),
    card(tableOutput("matching_sv"),
         height = "300px")
)

server <- function(input, output, session) {
    library(Gviz)
    
    ## MANE select + HGMD transcripts 
    mane_tx = readRDS("rdsData/mane_hgmd_transcript.rds")
    
    ## Query gene data and view
    gene_df = reactive({
        req(input$by_what == "gene" && nzchar(input$gene) != 0)
        
        if (grepl("NM|NR_", input$gene)) {  # transcript input
            gene_df = mane_tx[mane_tx$transcript == input$gene, ]
        } else {
            gene_df = mane_tx[mane_tx$symbol == toupper(input$gene), ]
        }
        req(nrow(gene_df) >= 1)
        
        rownames(gene_df) = NULL
        exon_number = as.numeric(gene_df$exon[grep("[0-9.*]", gene_df$exon)])
        exon_number = exon_number[length(exon_number)]
        gene_start = min(gene_df$start)
        gene_end = max(gene_df$end)
        gene_length = sum(gene_df$width)
        
        # Add a link to UCSC Genome Browser.
        ucsc_url = paste0(
            "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38",
            "&lastVirtModeType=default&lastVirtModeExtraState=",
            "&virtModeType=default&virtMode=0&nonVirtPosition=",
            "&position=", gene_df$chrom[1],
            "%3A", gene_start-250, "%2D", gene_end+250,
            "&hgsid=4149631675_9ZnuSDlSkew8PA8AhS3LI7gC298D"
        )
        ucsc_link = paste0('<a href=', ucsc_url, ' target="_blank"', '>(UCSC)</a>')
        
        gene_info = paste(gene_df$symbol[1], 
                          paste0(gene_df$chrom[1], ":",
                                 gene_start, "-", gene_end),
                          gene_df$transcript[1], 
                          exon_number, "exons", 
                          paste0(gene_length, " bp"))
        gene_track = GeneRegionTrack(gene_df, 
                                     genome = "hg38",
                                     name = gene_df$symbol[1],
                                     #fill = "#005283", # UCSC color
                                     background.title = "#8B5A2B")
        list(gene_df, gene_info, gene_track, exon_number, ucsc_link)
    })
    
    ## Query CNV data and view
    ## Function to parse the interval input into a dataframe.
    get_coord = function(interval) {
        req(input$gene)
        pattern = "\\D*([\\dXxYy]+)[\\s:,-]+([\\d,]+)[\\s:,-]+([\\d,]+)"
        matches <- regmatches(interval, regexec(pattern, interval, perl = TRUE))[[1]]
        req(nzchar(matches) != 0)
        chrom = paste0("chr", toupper(matches[2]))
        start <- as.numeric(gsub(",", "", matches[3]))
        end   <- as.numeric(gsub(",", "", matches[4]))
        req(end > start)
        if (end >= start) {
            return(data.frame(chrom = chrom, start = start, end = end))
        } else {
            return(data.frame())
        }
    }
    
    cnv_df = reactive({
        req(input$gene)
        if (input$by_what == "gene") {
            exon_from = input$exon_from
            exon_to = input$exon_to
            req(!is.na(exon_from) && !is.na(exon_to && exon_to >= exon_from))
            gene_df = gene_df()[[1]]
            # *_alt and *_fix chromosome are excluded from searching 
            # due to coordinate issue.
            req(!grepl("_alt|fix", gene_df$chrom)) 
            gene_track = gene_df()[[3]]
            
            cnv_df = gene_df[gene_df$exon %in% exon_from:exon_to, ]
            exon_range = paste0(exon_from, "-", exon_to)
            cnv_start = min(cnv_df$start)
            cnv_end = max(cnv_df$end)
            cnv_cds = cnv_df$feature =="cds"
            cds_size = sum(cnv_df[cnv_cds, ]$width)
            cds_start = min(as.numeric(gsub("\\-.*", "", cnv_df[cnv_cds, ]$CDS)))
            cds_end = max(as.numeric(gsub(".*\\-", "", cnv_df[cnv_cds, ]$CDS)))
            cds_range = paste0(cds_start, "_", cds_end)
            gene_cds = gene_df$feature =="cds"
            percentage = round(cds_size/sum(gene_df[gene_cds, ]$width)*100, 1)
            frame = ifelse(cds_size %% 3 == 0, "in frame", "out of frame")
            cnv_info = data.frame(chrom = unique(cnv_df$chrom),
                                  start = cnv_start,
                                  end = cnv_end,
                                  width = as.character(cnv_end - cnv_start + 1),
                                  "exon range" = exon_range,
                                  "CDS range" = cds_range,
                                  "CDS size" = cds_size,
                                  "CDS %" = percentage,
                                  frame = frame, 
                                  check.names = FALSE)
            cnv_track = GeneRegionTrack(cnv_df, 
                                        genome = "hg38",
                                        name = "CNV",
                                        background.panel = "#F0FFFF",
                                        background.title = "#d65b00") 
            cnv_track = HighlightTrack(list(gene_track, cnv_track),
                                       start = min(cnv_df$start),
                                       end = max(cnv_df$end))
            interval_df = data.frame()
            } 
        
        if (input$by_what == "interval") {
            cnv_df = get_coord(input$gene) # interval input
            req(cnv_df$end > cnv_df$start)
            # Get the genes this interval overlaps. 
            cnv_gr = makeGRangesFromDataFrame(cnv_df)
            mane = mane_tx[mane_tx$chrom == seqlevels(cnv_gr), ]
            mane_gr = makeGRangesFromDataFrame(mane, 
                                               keep.extra.columns = TRUE)
            ol = findOverlaps(cnv_gr, mane_gr)
            genes = sort(unique(mane_gr[subjectHits(ol)]$symbol))
            interval_df = mane[mane$symbol %in% genes, ]
            if (length(genes) == 0) {
                gene_list = paste("no MANE gene or intronic")
            } else {
                if (length(genes) <= 10) {
                    gene_list = paste(genes, collapse = ", ")
                } else {
                    gene_list = paste(paste(genes[1:10], collapse = ", "), "and", 
                                      length(genes)-10, "other MANE genes")}
            }
            cnv_info = cbind(cnv_df, genes = gene_list)
            interval_track = GeneRegionTrack(interval_df,
                                             genome = "hg38",
                                             name = "genes",
                                             transcriptAnnotation = "symbol",
                                             background.title = "#8B5A2B") 
            cnv_track = GeneRegionTrack(cnv_df, 
                                        genome = "hg38",
                                        name = "CNV",
                                        background.panel = "#F0FFFF",
                                        background.title = "#d65b00") 
            cnv_track = HighlightTrack(list(interval_track, cnv_track),
                                       start = cnv_df$start,
                                       end = cnv_df$end)
        }
        list(cnv_df, cnv_info, cnv_track, interval_df)
    })
    
    ## Function to retrieve the matching variants.
    get_match = function(cnv_df, min_overlap = input$min_overlap) {
        cnv_chrom = cnv_df$chrom[1]
        req(!grepl("_alt|fix", cnv_chrom))
        cnv_gr = GRanges(seqnames = cnv_df$chrom[1],
                         ranges = IRanges(min(cnv_df$start), max(cnv_df$end)),
                         strand = cnv_df$strand[1])
        minoverlap = floor(min_overlap * width(cnv_gr)/100)

        if (input$variant == "SV") {
            sv_file = paste0("rdsData/SV/gnomADsv_", cnv_chrom, ".rds")
            sv = readRDS(sv_file)
            sv_select = sv[sv$chrom == cnv_chrom &
                               sv$type == toupper(input$type), ]
        } else {
            cnv = readRDS("rdsData/gnomADcnv.rds")
            sv_select = cnv[cnv$chrom == cnv_chrom &
                                cnv$type == toupper(input$type), ]
        }
        sv_select_gr = makeGRangesFromDataFrame(sv_select, 
                                                keep.extra.columns = TRUE)
        sv_hits = findOverlaps(cnv_gr, sv_select_gr, minoverlap = minoverlap)
        hits_index = subjectHits(sv_hits)
        sv_found = sv_select_gr[hits_index]

        # Add back the frequency data removed for smaller file size.
        if (input$variant == "SV") {
        sv_found$frequency = format(sv_found$ac/sv_found$an,
                                    scientific = FALSE)
        } else {
            sv_found$frequency = format(sv_found$sc/sv_found$sn,
                                               scientific = FALSE)
        }
        # Name in uppercase in gnomAD browser
        sv_found$name = toupper(sv_found$name) 
        
        # Add gene symbol(s) to the data, so we know the gene(s) an interval overlaps.
        # This helps to see the actual match because we have both ends open.
        # Note that original SV BED file does not include gene symbol, while
        # CNV file has a "genes" column with only one symbol in a row, 
        # which may not include all genes in the interval. For CNV result, 
        # "gene" column is the original "genes" column; the new "genes" column
        # gathers all the genes (with symbols up to 3) overlapping an interval.
        get_symbol = function(sv_name) {
            sv_gr = sv_found[sv_found$name == sv_name]
            mane = mane_tx[mane_tx$chrom == seqlevels(sv_gr), ]
            mane_gr = makeGRangesFromDataFrame(mane, 
                                               keep.extra.columns = TRUE)
            mane_gr = sort(mane_gr)
            ol = findOverlaps(sv_gr, mane_gr)
            mane_ol = mane_gr[subjectHits(ol)]
            symbols = sort(unique(mane_ol$symbol))
            if (length(symbols) <= 10) {
                return(paste(symbols, collapse = ", "))
            } else {
                n = length(symbols)
                symbols = paste(symbols[1:10], collapse = ", ")
                return(paste(symbols, ", and", n-10, "other MANE gene(s)"))
            }
        }
        
        if (length(sv_found) >= 1) {
            symbols = lapply(sv_found$name, function(x) (get_symbol(x)))
            sv_found$genes = unlist(symbols)
        }
        return(sv_found)
    }
    
    ## Search the database for matching SVs.
    match_cnv = reactive({
        cnv_df = cnv_df()[[1]]
        sv_found = get_match(cnv_df)

        if (input$by_what == "gene") {
            exon_from = input$exon_from
            exon_to = input$exon_to
            gene_df = gene_df()[[1]]
            exon_number = gene_df()[[4]]
            
            # Restrict the range to within the exon not first or last,
            # open in both ends (exon 1 and last exon), with strand consideration.
            # Prepare a exon range table from the gene data, merge utr into exon
            # if they have the same exon number. 
            exons = gene_df[, c("chrom", "start", "end", "strand", "exon")]
            starts = aggregate(start ~ exon, data = exons, min)
            ends = aggregate(end ~ exon, data = exons, max)
            start_end = merge(starts, ends)
            start_end$chrom = c(unique(exons$chrom))
            start_end$strand = c(unique(exons$strand))
            exon_range = start_end[, c("chrom", "start", "end", "strand", "exon")]
    
            if (input$limit == "yes") {
                if (exon_from > 1) {
                    if (exon_range$strand[1] == "+") {
                        start_limit = exon_range$end[exon_from-1]
                        sv_found = sv_found[start(sv_found) >= start_limit[1]]
                    } else {
                        start_limit = exon_range$start[exon_from-1]
                        sv_found = sv_found[end(sv_found) <= start_limit[1]]
                    }
                }
                if (exon_to < exon_number) {
                    if (exon_range$strand[1] == "+") {
                        end_limit = exon_range$start[exon_to+1]
                        sv_found = sv_found[end(sv_found) <= end_limit[1]]
                    } else {
                        end_limit = exon_range$end[exon_to+1]
                        sv_found = sv_found[start(sv_found) >= end_limit[1]]
                    }           
                }
            }
        }
       sv_found 
    })

    ## Get methionine position
    ## plot protein sequence as a matrix. Function courtesy of Google Gemini.
    plot_protein <- function(seq, target = "M", width = 60, col = "#FF4D4D") {
        aa <- unlist(strsplit(seq, ""))
        rows <- ceiling(length(aa) / width)
        mat <- matrix(c(aa, rep("", rows * width - length(aa))), 
                      ncol = width, byrow = TRUE)
        ticks <- unique(c(seq(1, width, by = 10), width))
        
        par(mar = c(0.2, 4, 1.2, 0.2)) # Tight margins
        plot(1, type = "n", xlim = c(0.5, width + 0.5), 
             ylim = c(0.5, rows + 0.8), 
             xaxt = "n", yaxt = "n", xlab = "", ylab = "", 
             bty = "n", asp = 1, yaxs = "i", xaxs = "i")
        text(ticks, rows + 1.0, labels = ticks, font = 2, cex = 1.0, xpd = TRUE)
        
        for (r in 1:rows) {
            y <- rows - r + 1
            valid <- mat[r, ] != ""
            rect((1:width)[valid] - 0.5, y - 0.5, (1:width)[valid] + 0.5, y + 0.5, 
                 col = ifelse(mat[r, valid] %in% target, col, "#EAEAEA"), 
                 border = "white")
            text((1:width)[valid], y, mat[r, valid], font = 2, cex = 0.8)
            text(-0.2, y, labels = (r - 1) * width + 1, font = 2, cex = 1.0, 
                 adj = c(1, 0.5), xpd = TRUE)
        }
    }
    
    get_met = reactive({
        library(Biostrings)
        library(refseqR)
        mane_sum = readRDS("rdsData/mane1.4_summary.rds")
        gene_df = gene_df()[[1]]
        
        protein = ""
        transcript = unique(gene_df$transcript)[1]
        if (transcript %in% mane_sum$transcript) {
          protein = mane_sum[mane_sum$transcript == transcript, ]$protein
        } else {
          protein = refseq_RNA2protein(transcript)
        }
        seq <- refseq_AAseq(protein)[[1]]
        met_pos = matchPattern("M", seq)
        met_pos = as.data.frame(met_pos)$start
        fasta = as.character(seq)
        fasta_length = nchar(fasta)
        fasta_url = paste0("https://ncbi.nlm.nih.gov/protein/", protein, "?report=fasta")
        fasta_link = paste0('<a href=', fasta_url, ' target="_blank"', '>(fasta)</a>')
        size_before = round((met_pos-1)/fasta_length*100, 1)
        met_pos = paste0(met_pos, "(", size_before, ")", collapse = ", ")
        list(met_pos, fasta, protein, fasta_link)
    })
    
    ## Outputs
    # Display gene info when gene name is provided.
    observe({
        req(input$by_what == "gene" && 
                (toupper(input$gene) %in% mane_tx$symbol || 
                     input$gene %in% mane_tx$transcript))
        gene_df = gene_df()[[1]]
        gene_info = gene_df()[[2]]
        gene_track = gene_df()[[3]]
        ucsc_link = gene_df()[[5]]
        ax <- GenomeAxisTrack()
        output$gene_viz = renderPlot({plotTracks(list(ax, gene_track))})
        #gene_df$transcript = NULL
        output$gene_exon = renderDT({datatable(gene_df, 
                                options = list(
                                    columnDefs = list(
                                        list(className = 'dt-center', 
                                             targets = "_all")),
                                    searchHighlight = TRUE), 
                                    rownames = FALSE
                                )
                            })
        output$gene_info = renderUI({
                 HTML(paste0(
                    "<span style = 'color: green;'>", gene_info, " ", ucsc_link, 
                    "</span>"))   
        })
    })
    
    # Display gene and CNV info; validate the input exon range.
    observe({
        if (input$by_what == "gene") { 
            gene_df = gene_df()[[1]]
            gene_info = gene_df()[[2]]
            gene_track = gene_df()[[3]]
            exon_number = gene_df()[[4]]
            
            req(input$exon_to >= input$exon_from & input$exon_to <= exon_number)
            output$error = renderUI({
                validate(need(input$exon_to >= input$exon_from,
                              "Error: second exon number must >= first exon number."),
                         need(input$exon_to <= exon_number,
                              "Error: last exon number out of range."),
                         paste("You enter", "gene:", toupper(input$gene), 
                               "exon", input$exon_from,
                               "to", input$exon_to))
            })
        }
        
        cnv_df = cnv_df()[[1]]
        cnv_info = cnv_df()[[2]]
        cnv_track = cnv_df()[[3]]
        ax <- GenomeAxisTrack()
        output$gene_viz = renderPlot({plotTracks(list(ax, cnv_track))})
        if (input$by_what == "gene") { 
            output$cnv_info = renderTable({cnv_info},
                                        striped = TRUE, hover = TRUE, 
                                        bordered = TRUE, align = "c", digit = 1)
            output$error = renderUI({
              HTML(paste0(
                "<span style = 'color: green;'>",
                "CNV: exon ", cnv_info[1, 5], ", c.", cnv_info[1, 6], ", ", 
                cnv_info[1, 7], "bp (", cnv_info[1, 8], "%)", ", ", 
                cnv_info$frame, ".", "</span>"))
            })
        } else {
            output$cnv_info = renderTable({cnv_info},
                                        striped = TRUE, hover = TRUE, 
                                        bordered = TRUE, align = "c", digit = 0)
        }
    })
    
    # Display matching SVs if found.
    observeEvent(c(input$search, input$zoom), {
        if (input$by_what == "gene") {
            gene_df = gene_df()[[1]]
            chrom = gene_df$chrom[1]
            if (grepl("_alt|fix", chrom)) {
                output$error = renderUI({
                    p("CNV search on a *_alt or *_fix chromosome is not supported.",
                      style = "color: red;")
                })
            }
        }
        
        cnv_df = cnv_df()[[1]]
        cnv_track = cnv_df()[[3]]
        ax <- GenomeAxisTrack()
        
        if (input$by_what == "gene") {
            exon_number = gene_df()[[4]]
            req(input$exon_to >= input$exon_from && input$exon_to <= exon_number)
            cnv_data = paste0(cnv_df$chrom[1], ":", 
                          min(cnv_df$start), "-", max(cnv_df$end),
                          input$type)
        }
        if (input$by_what == "interval") {
            interval_df = cnv_df()[[4]]
            cnv_data = paste0(cnv_df$chrom[1], ":", 
                              cnv_df$start, "-", cnv_df$end,
                              input$type, " overlapping ", 
                              length(unique(interval_df$symbol)), " gene(s)"
            )
        }
        
        sv_found = match_cnv()
        if (length(sv_found) == 0) {
            output$error = renderUI({
                HTML(paste0(
                    "<span style = 'color: green;'>", "Query variant - ", 
                        cnv_data, "</span>",
                    "<span style = 'color: red;'>No overlapping SV/CNV found.</span>"
                    )) 
            })
        }
        
        if (length(sv_found) >= 1) {            
            sv_found = as.data.frame(rev(sv_found))
            sv_found = sv_found[order(sv_found$width), ]
            colnames(sv_found)[1] = "chrom"
            
            # Add a link to gnomAD SVs and CNVs database for the matches.
            # https://gnomad.broadinstitute.org/variant/
            # DEL_CHR16_7A0D76E1?dataset=gnomad_sv_r4
            # 211102__DEL?dataset=gnomad_cnv_r4
            
            if (input$variant == "SV") {
                sv_url = paste0("https://gnomad.broadinstitute.org/variant/", 
                            sv_found$name, "?dataset=gnomad_sv_r4")
            }
            if (input$variant == "CNV") {
                sv_url = paste0("https://gnomad.broadinstitute.org/variant/", 
                                sv_found$name, "?dataset=gnomad_cnv_r4")
            }
            
            sv_link = paste0('<a href=', sv_url, ' target="_blank"', '>open</a>')
            sv_found$gnomAD = sv_link

            # Write out the list of SVs. 
            SV = paste0(as.character(sv_found$name), collapse = ", ")
            output$error = renderUI({
                HTML(paste0(
                    "<span style = 'color: green;'>Query variant - ", cnv_data, "</span>",
                    "<span style = 'color: red;'>Overlapping SVs/CNVs:</span>",
                    "<span style = 'color: blue;'>", SV, "</span>"
                    ))
            })
            
            # Display in the scale of longest interval,
            # which helps to judge the match.
            sv_pos = sv_found[, c("chrom", "start", "end")]
            if (input$by_what == "gene") {
                co_pos = rbind(gene_df[, 1:3], sv_pos)
            }
            if (input$by_what == "interval") {
                interval_df = cnv_df()[[4]]
                co_pos = rbind(cnv_df[, 1:3], interval_df[, 1:3], sv_pos)
            }

            found_track = lapply(1:nrow(sv_found),
                                 function(x) {GeneRegionTrack(sv_found[x, ],
                                        name = as.character(sv_found[x, ]$name),
                                        background.title = "#698B69")
                                 })

            # Zoom: extend the range at half of the gene length on both sides
            if (input$zoom == 0) {
                if (input$by_what == "gene")
                    output$gene_viz = renderPlot({
                        plotTracks(c(list(ax, cnv_track), found_track),
                                   from = min(co_pos$start), to = max(co_pos$end))
                    })
                if (input$by_what == "interval") {
                    output$gene_viz = renderPlot({
                        plotTracks(c(list(ax, cnv_track), found_track),
                                   from = min(co_pos$start), to = max(co_pos$end))
                    })
                    output$gene_exon = renderDT({datatable(interval_df, 
                                                   options = list(
                                                       columnDefs = list(
                                                           list(className = 'dt-center', 
                                                                targets = "_all")),
                                                       searchHighlight = TRUE), 
                                                  rownames = FALSE)
                    })   
                }
            } else {
                fold = input$zoom
                if (input$by_what == "gene") {
                    gene_length = abs(max(gene_df$end) - min(gene_df$start)) + 1
                    if (gene_df$strand[1] == "+") {
                        output$gene_viz = renderPlot({
                            plotTracks(c(list(ax, cnv_track), found_track),
                                   from = min(gene_df$start) - round(gene_length * (3-fold)),
                                   to = max(gene_df$end) + round(gene_length * (3-fold)))
                        })
                    } else {
                        output$gene_viz = renderPlot({
                            plotTracks(c(list(ax, cnv_track), found_track),
                                   from = min(gene_df$end) - round(gene_length * (3-fold)),
                                   to = max(gene_df$start) + round (gene_length * (3-fold)))                    
                        })
                    }
                }
                if (input$by_what == "interval") {
                    interval_length = cnv_df$end - cnv_df$start + 1
                    output$gene_viz = renderPlot({
                        plotTracks(c(list(ax, cnv_track), found_track),
                                   from = cnv_df$start - round(interval_length * (3-fold)),
                                   to = cnv_df$end + round(interval_length * (3-fold)))
                    })
                 }
            }
            output$matching_sv = renderTable({sv_found},
                                         striped = TRUE, hover = TRUE, 
                                         bordered = TRUE, align = "c",
                                         sanitize.text.function = function(x) paste(x) )
        }
    })
    
	# h38 to hg19 coordinate liftover for the result if requested.
    observeEvent(input$lift_over, {
        req(input$lift_over)
    	library(rtracklayer)
        # Chain file for hg38 to hg19 coordinate liftover.
        hg38_19 = readRDS("rdsData/hg38ToHg19.over.chain.rds")
        
        sv_found = match_cnv()
        req(length(sv_found) >= 1)
        chrom = seqlevels(sv_found)
        mini_width = 0.8 * min(width(sv_found)) 
        sv_found = unlist(liftOver(sv_found, hg38_19))
        
        # Liftover may break a large interval into pieces with different gaps. 
        # We would hopefully merge all pieces from a sv into one.
        sv_found = reduce(split(sv_found, sv_found$name), min.gapwidth = 1e+8)
                          
        # We would also remove any pieces mapped to other chromosomes, 
        # and anything that is less than 80% of the size of the original entries.
        sv_found = as.data.frame(sv_found)
        sv_found = sv_found[, 2:length(sv_found)]
        colnames(sv_found) = c("name", "chrom", "start", "end", "width", "strand")
        sv_found = sv_found[sv_found$chrom == chrom & sv_found$width >= mini_width, ]
        sv_found = sv_found[order(sv_found$width), ]
        sv_list = paste(paste0(sv_found$name, " (", sv_found$chrom, ":", 
                         sv_found$start, "-", sv_found$end, ")"), collapse = ", ")

        output$matching_sv = renderTable({sv_found},
                                         striped = TRUE, hover = TRUE, 
                                         bordered = TRUE, align = "c")
        output$error = renderUI({
                    HTML(paste0(
                        "<span style = 'color: red;'>hg19 lifeover:</span>",
                        "<span style = 'color: blue;'>", sv_list, "</span>"
                        ))
        })
    })
    
    # Show methionine position for the corresponding protein sequence.
    observeEvent(input$get_met, {
        req(input$gene)
        req(input$get_met)
        
        met_pos = get_met()[[1]]
        fasta = get_met()[[2]]
        protein = get_met()[[3]]
        fasta_link = get_met()[[4]]
        fasta_length = nchar(fasta)
        # Only display up to 1000aa. 
        if (fasta_length > 1000) fasta = substr(fasta, 1, 1000)
        output$error = renderUI({
            HTML(paste0(
                "<span style='color:red;'>The methionine position (% of size before,
                (position - 1)/total aa) x 100):</span>",
                "<span style='color:blue;'>", met_pos, "</span>",
                "<span style='color:green;'>Display protein sequence (up to 1000aa): ", 
                        protein, " ", fasta_length, " aa ", fasta_link,"</span>"
                ))
        })
        output$gene_viz = renderPlot({plot_protein(fasta, target = "M", width = 100)})
    })

    # Clear search result when needed.
    observeEvent(input$clear, {
        output$gene_viz = renderPlot({})
        output$matching_sv = renderTable({})
        output$error = renderUI({})
    })
}

shinyApp(ui, server)
