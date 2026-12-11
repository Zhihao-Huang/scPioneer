#' Grouped dotplot for cell-cell interaction data
#'
#' Creates a grouped dotplot visualizing cell-cell interaction scores (mean expression and
#' p-values) across different cell types or conditions. The plot uses faceting to display
#' multiple gene pairs, with point color representing the average expression level and point
#' size representing statistical significance.
#'
#' @param plotdata A data frame containing cell-cell interaction data with columns including
#'   \code{Expression} (mean interaction score), \code{pvalue} (significance p-value),
#'   \code{interacting_pair} (gene pair identifier), \code{variable} (cell type/group),
#'   and \code{organ} (tissue or condition label for x-axis grouping).
#' @param highlight Optionally, a data frame with a \code{variable} column used to join
#'   highlighting information onto the plot data. When provided, red segments are drawn to
#'   mark significant interactions.
#' @param cell.order A character vector specifying the display order of cell types
#'   (\code{variable} factor levels). If \code{NULL}, the order in the data is used.
#' @param gene.order A character vector specifying the display order of interacting pairs
#'   in the facets. If \code{NULL}, the order in the data is used.
#' @param text.size Numeric, base font size for axis tick labels.
#' @param text.x.size Numeric, font size for x-axis tick labels.
#' @param text.y.size Numeric, font size for y-axis tick labels.
#' @param legend.title.size Numeric, font size for legend title text.
#' @param legend.text.size Numeric, font size for legend item text.
#' @param color.use A character vector of colors for the expression value gradient fill.
#'   Default is \code{rev(RColorBrewer::brewer.pal(11, "RdYlBu"))}.
#' @param facet.toward Character, direction of faceting. Either \code{"col"} (facets arranged
#'   as columns) or \code{"row"} (facets arranged as rows).
#' @param scale.min Numeric, minimum value for expression scaling. Expression values below
#'   this threshold are set to \code{scale.min}. If \code{NA} (default), no minimum scaling
#'   is applied.
#' @param scale.max Numeric, maximum value for expression scaling. Expression values above
#'   this threshold are set to \code{scale.max}. If \code{NA} (default), no maximum scaling
#'   is applied.
#' @param scale.size A numeric vector of three values specifying the point sizes for each
#'   significance level (non-significant, p < 0.05, p < 0.01). Default is \code{c(0, 1.5, 3)}.
#' @param x_position Character, position of the x-axis labels. Either \code{"top"} or
#'   \code{"bottom"}. Default is \code{"top"}.
#' @param y_position Character, position of the y-axis labels. Either \code{"left"} or
#'   \code{"right"}. Default is \code{"left"}.
#' @param legend.position Character, position of the legend. One of \code{"right"},
#'   \code{"left"}, \code{"top"}, \code{"bottom"}, or \code{"none"}. Default is \code{"right"}.
#' @param strip.text.size Numeric, font size for facet strip label text. Default is 8.
#' @param strip.angle Numeric, rotation angle (in degrees) for facet strip label text.
#'   Default is 45.
#' @param strip.vjust Numeric, vertical justification of facet strip label text. Default is 0.
#' @param strip.hjust Numeric, horizontal justification of facet strip label text. Default is 0.
#' @param axis.x.position Character, alternative x-axis position. If provided, overrides
#'   \code{x_position} specifically for the axis position. Default is \code{NULL}.
#' @param axis.y.position Character, alternative y-axis position. If provided, overrides
#'   \code{y_position} specifically for the axis position. Default is \code{NULL}.
#' @param strip.text.switch Character, controls switching of strip label positions in
#'   faceting. Passed to \code{\link[ggplot2]{facet_grid}} as the \code{switch} argument.
#'   Default is \code{NULL}.
#' @param panel.spacing Numeric, spacing between facet panels, in lines. Default is 0.5.
#' @param clip Character, either \code{"on"} (default) or \code{"off"}. When \code{"off"},
#'   strip text and plot elements are not clipped, useful when facet strip labels are cut off.
#' @param max.pair Integer, maximum number of unique interacting pairs allowed in the plot.
#'   If the data contains more interacting pairs, execution stops with an error. Default is 50.
#'
#' @return A \code{ggplot} object if \code{clip = "on"}, or a \code{gtable} object (from
#'   \code{\link[ggplot2]{ggplotGrob}}) if \code{clip = "off"} with modified clipping
#'   enabled for strip text elements.
#'
#' @examples
#' # Prepare cell-cell interaction data from cellphoneDB results
#' ov_PT <- subset(ov_obj, Group_abb == 'PT')
#' ov_MT <- subset(ov_obj, Group_abb == 'MT')
#' datalist_PT <- RunCellphoneDB(object = ov_PT, annotation = 'celltype', outdir = './test/PT')
#' datalist_MT <- RunCellphoneDB(object = ov_MT, annotation = 'celltype', outdir = './test/MT')
#' df_PT <- interaction_data(datalist_PT$mean, datalist_PT$pval, cellchat.evidence = TRUE)
#' df_MT <- interaction_data(datalist_MT$mean, datalist_MT$pval, cellchat.evidence = TRUE)
#' df_PT$organ <- 'PT'
#' df_MT$organ <- 'MT'
#' df <- as.data.frame(rbind(df_PT, df_MT))
#' # Filter for chemokine pathways from dendritic cells
#' chemo_pathways <- 'CCL|CXCL|XCR|CX3C'
#' df_DC <- df[df$ligand == 'DC' & grepl(chemo_pathways, df$pathway_name), ]
#' # Basic grouped dotplot
#' dotplot_g(df_DC, strip.angle = 90)
#' # Dotplot with no panel spacing and clipping off (returns gtable)
#' gridlist <- dotplot_g(df_DC, clip = 'off', panel.spacing = 0, x_position = 'bottom')
#' grid::grid.draw(gridlist)
#'
#' @export
dotplot_g <- function(plotdata, highlight = NULL, cell.order = NULL,gene.order = NULL,text.size=8,
                      text.x.size=8,text.y.size=8,legend.title.size=15,legend.text.size=12,
                      color.use= rev(brewer.pal(11,"RdYlBu")),facet.toward = 'col',
                      scale.min = NA, scale.max = NA, scale.size = c(0,1.5,3),
                      x_position = 'top', y_position = 'left',
                      legend.position = 'right', strip.text.size = 8,strip.angle = 45,
                      strip.vjust = 0, strip.hjust = 0,
                      axis.x.position = NULL, axis.y.position = NULL,
                      strip.text.switch = NULL, panel.spacing = 0.5, clip = 'on',
                      max.pair = 50){
  if (!is.null(highlight)) {
    plotdata <- left_join(plotdata,as.data.frame(highlight),by='variable')
  }
  if (!is.na(x = scale.min)) {
    plotdata[plotdata$Expression < scale.min, "Expression"] <- scale.min
  }
  if (!is.na(x = scale.max)) {
    plotdata[plotdata$Expression > scale.max, "Expression"] <- scale.max
  }
  if(!is.null(cell.order)){plotdata$variable <- factor(plotdata$variable,levels = cell.order[cell.order %in% unique(as.vector(plotdata$variable))])}
  if(!is.null(gene.order)){plotdata$interacting_pair <- factor(plotdata$interacting_pair,levels = gene.order[gene.order %in% unique(as.vector(plotdata$interacting_pair))])}
  if (!'pval_group' %in% colnames(plotdata)) {
    plotdata$pval_group <- 'No significant'
    plotdata$pval_group[plotdata$pvalue < 0.05] <- '*0.05'
    plotdata$pval_group[plotdata$pvalue < 0.01] <- '*0.01'
  }
  plotdata$pval_group <- factor(plotdata$pval_group, levels = c('No significant', '*0.05', '*0.01'))
  if (length(unique(plotdata$interacting_pair)) > max.pair) {
    stop('There are too many interacting_pair-interacting_pair pairs.')
  }
  mytheme <- theme_bw() + theme(plot.title = element_blank(),#element_text(family="ArialMT", size=25, hjust = 0.5),
                                panel.grid= element_blank(),
                                axis.title = element_blank(),
                                axis.ticks.length = unit(0.3, "cm"),
                                axis.text=element_text(family="ArialMT", size = text.size),
                                axis.text.x=element_text(angle=60, vjust=0, hjust=0,size= text.x.size),
                                legend.title=element_text(family="ArialMT", size=legend.title.size),
                                legend.text=element_text(family="ArialMT", size=legend.text.size),
                                legend.background=element_rect(fill="transparent"),
                                legend.position = legend.position,
                                plot.margin = unit(c(1,1,1,5), "cm"))
  #mycol <- rev(brewer.pal(11,"RdYlBu"))
  p <- ggplot(plotdata,aes(x=organ, y=variable))
  if (!is.null(x_position)) {
    p <- p + scale_x_discrete(position = x_position)
  }
  if (!is.null(y_position)) {
    p <- p + scale_y_discrete(position = y_position)
  }
  if (!is.null(highlight)) {
    p <- p +  geom_segment(aes(x = variable, xend = variable, y = sig_interacting_pair),
                           yend = ifelse(x_position == 'top', Inf, 0),
                           color = "red", size = 0.2, show.legend = F)
    p <- p +  geom_segment(aes(y = sig_interacting_pair, yend = sig_interacting_pair, x = variable),
                           xend = ifelse(y_position == 'right', Inf, 0),
                           color = "red", size = 0.2, show.legend = F)
  }
  p <- p +  geom_point(aes(x=organ, y=variable, colour = value,
                           size = pval_group))
  p <- p + scale_size_manual(values = scale.size)
  p <- p + scale_color_gradientn(name='Average\nExpression', colors=color.use)
  #p <- p + new_scale_colour()
  if (!is.null(highlight)) {
    p <- p + ggnewscale::new_scale("color")
    p <- p +  geom_point(aes(x=organ, y=variable, color = 'red',
                             size = 5),shape = 21,show.legend = F)
  }
  p <- p +  guides(size=guide_legend(title=""))+mytheme
  if (facet.toward == 'row') {
    p <- p + facet_grid(rows = vars(interacting_pair), scales = "free",switch = strip.text.switch) +
      theme(legend.position = legend.position, panel.grid.major = element_line(colour = NA),
            panel.grid.minor = element_line(colour = NA)) +
      theme(axis.text.x = element_text(angle = 90, size = text.x.size),
            axis.text.y = element_text(size = text.y.size))
  }else if (facet.toward == 'col') {
    # p <- p + coord_flip()
    p <- p + facet_grid(cols = vars(interacting_pair), scales = "free",switch = strip.text.switch) +
      theme(legend.position = legend.position, panel.grid.major = element_line(colour = NA),
            panel.grid.minor = element_line(colour = NA)) +
      theme(axis.text.x = element_text(angle = 270, size = text.x.size),
            axis.text.y = element_text(size = text.y.size))
  }
  p <- p + xlab("") + ylab("")
  p <- p + theme(legend.title = element_text(size = legend.title.size),
                 strip.text = element_text(size = strip.text.size,angle = strip.angle,
                                           vjust=strip.vjust, hjust=strip.hjust),
                 strip.background = element_blank(),
                 strip.placement = 'outside',
                 panel.spacing = unit(panel.spacing, "lines"))
  if(!is.null(axis.x.position)) {
    p <- p + scale_x_discrete(position = axis.x.position)
  }
  if(!is.null(axis.y.position)) {
    p <- p + scale_y_discrete(position = axis.y.position)
  }
  #To avoid strip text cut off, set clip = 'off'. From https://stackoverflow.com/questions/49740215/ggplot-facet-grid-label-cut-off
  if (clip == 'off') {
    pg <- ggplotGrob(p)
    for(i in which(grepl("strip-", pg$layout$name))){
      pg$grobs[[i]]$layout$clip <- "off"
    }
    #grid::grid.draw(pg)
    return(pg)
  }else{
    return(p)
  }
}

#' Multicolor highlighted dotplot for gene expression
#'
#' Creates a dotplot that visualizes gene expression across cell types, with highlighting
#' to mark significant ligand-receptor or gene-gene interactions. The plot uses point color
#' to represent average expression level and point size to represent the percentage of cells
#' expressing each gene (or the number of expressing cells). Significant pairs can be
#' highlighted with colored segments and borders.
#'
#' @param exp A data frame or matrix of gene expression values, with rows representing cells
#'   and columns representing genes.
#' @param ident A named vector or factor specifying cell type or cluster identities for each
#'   cell. Names should match the row names of \code{exp}.
#' @param highlight A data frame with columns \code{Celltype}, \code{Gene}, and \code{color},
#'   used to highlight specific cell-gene pairs. Rows indicate which pairs are significant
#'   and which color to use for the highlight lines and circle borders.
#' @param cell.order A character vector specifying the display order of cell types on the
#'   x-axis. If \code{NULL}, the order present in the data is used.
#' @param gene.order A character vector specifying the display order of genes on the y-axis.
#'   If \code{NULL}, the order present in the data is used.
#' @param circle.size.as Character, controls what the circle (point) size represents.
#'   Either \code{"expression percent"} (default, percentage of cells expressing the gene)
#'   or \code{"expressed cell number"} (absolute number of expressing cells).
#' @param text.size Numeric, base font size for axis tick labels. Default is 8.
#' @param text.x.size Numeric, font size for x-axis tick labels. Default is 8.
#' @param text.y.size Numeric, font size for y-axis tick labels. Default is 8.
#' @param legend.title.size Numeric, font size for legend title text. Default is 8.
#' @param legend.text.size Numeric, font size for legend item text. Default is 8.
#' @param do.scale.circle.size Logical, whether to automatically scale circle sizes using
#'   \code{scale_size_continuous}. Default is \code{TRUE}.
#' @param legend.key.size Numeric, size of legend key (in lines). Default is 1.
#' @param legend.box Character, arrangement of legends. Either \code{"horizontal"} (default)
#'   or \code{"vertical"}.
#' @param coord_flip Logical, whether to flip the x and y coordinates using
#'   \code{\link[ggplot2]{coord_flip}}. Default is \code{TRUE}.
#' @param color.use A character vector of colors for the expression value gradient fill.
#'   Default is \code{c("grey", "yellow", "red")}.
#' @param noSig.circle.color Character, fill color for non-significant circles (those not
#'   present in the highlight data). Default is \code{"white"}.
#' @param gene_text_color A character vector of colors for y-axis (gene) text labels, one
#'   per gene. If \code{NULL} (default), colors are inferred from highlight data, mapping
#'   highlighted genes to their highlight color (with white mapped to black for readability).
#' @param scale.min Numeric, minimum value for expression scaling. Expression values below
#'   this are set to \code{scale.min}. If \code{NA} (default), no minimum scaling is applied.
#' @param scale.max Numeric, maximum value for expression scaling. Expression values above
#'   this are set to \code{scale.max}. If \code{NA} (default), no maximum scaling is applied.
#' @param x_position Character, position of the x-axis labels. Either \code{"bottom"}
#'   (default) or \code{"top"}.
#' @param y_position Character, position of the y-axis labels. Either \code{"left"}
#'   (default) or \code{"right"}.
#' @param text.x.angle Numeric, rotation angle (in degrees) for x-axis text labels.
#'   Default is 90.
#' @param x.vjust Numeric, vertical justification of x-axis text labels. Default is 1.
#' @param x.hjust Numeric, horizontal justification of x-axis text labels. Default is 1.
#' @param text.y.angle Numeric, rotation angle (in degrees) for y-axis text labels.
#'   Default is 0.
#' @param y.vjust Numeric, vertical justification of y-axis text labels. Default is 0.5.
#' @param y.hjust Numeric, horizontal justification of y-axis text labels. Default is 0.5.
#' @param legend.title.fill Character, title for the color gradient legend (expression
#'   level). Default is \code{"Average\\nExpression"}.
#' @param legend.title.percent Character, title for the size legend (percent expression).
#'   Default is \code{"Percent of\\nExpression"}.
#' @param legend.position Character, position of the legend. One of \code{"right"}
#'   (default), \code{"left"}, \code{"top"}, \code{"bottom"}, or \code{"none"}.
#' @param line.size Numeric, width of highlight segments drawn from each cell type to the
#'   corresponding gene for significant pairs. Default is 0.5.
#' @param circle.border.size Numeric, stroke size for the circle border (outer ring)
#'   drawn around significant points. Default is 1.2.
#' @param plot.margin A \code{\link[grid]{unit}} object specifying plot margins.
#'   Default is \code{unit(c(0.1, 0.1, 0.1, 0.1), "cm")}.
#'
#' @return A \code{ggplot} object representing the multicolor highlighted dotplot.
#'
#' @examples
#' # Prepare expression data and cell identities
#' exp_data <- Seurat::GetAssayData(ov_obj, slot = "data")
#' cell_idents <- Seurat::Idents(ov_obj)
#' # Define highlight data (significant cell-gene pairs)
#' highlight_df <- data.frame(
#'   Celltype = c("DC", "DC", "Tcells"),
#'   Gene = c("CCL5", "CXCL10", "CCL5"),
#'   color = c("red", "blue", "red"),
#'   stringsAsFactors = FALSE
#' )
#' # Create dotplot with multicolor highlighting
#' dotplot_multicolor(
#'   exp = exp_data,
#'   ident = cell_idents,
#'   highlight = highlight_df,
#'   coord_flip = TRUE
#' )
#'
#' @export
dotplot_multicolor <- function(exp,ident, highlight, cell.order = NULL,gene.order = NULL,
                               circle.size.as = c('expression percent','expressed cell number'),
                               text.size=8,text.x.size=8,
                               text.y.size=8,legend.title.size=8,legend.text.size=8,
                               do.scale.circle.size = T,
                               legend.key.size = 1,
                               legend.box= "horizonal",
                               coord_flip=T,
                               color.use=c('grey','yellow','red'),
                               noSig.circle.color = 'white',
                               gene_text_color = NULL,
                               scale.min = NA, scale.max = NA, x_position = 'bottom', y_position = 'left',
                               text.x.angle = 90, x.vjust = 1, x.hjust = 1,
                               text.y.angle = 0, y.vjust = 0.5, y.hjust = 0.5,
                               legend.title.fill = 'Average\nExpression',
                               legend.title.percent = "Percent of\nExpression",
                               legend.position = 'right', line.size = 0.5,
                               circle.border.size = 1.2,
                               plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")){
  # 20220827 start1
  circle.size.as <- match.arg(arg = NULL, choices = circle.size.as)
  # 20220827 end1
  exp <- exp[names(ident),,drop = F]
  exp$celltypes <- as.vector(ident)
  dat <- melt(exp, id.vars="celltypes")
  colnames(dat) <- c('celltypes','genes','expression')
  ave <- tapply(dat$expression,list(dat$celltypes,dat$genes),mean)
  pct <- tapply(dat$expression,list(dat$celltypes,dat$genes),function(x) sum(x > 0) / length(x) * 100 )
  # 20220827 start2
  if (circle.size.as == 'expressed cell number'){
    message('Circle size as number of expressed cells')
    cell_number <- as.data.frame(table(ident), row.names = 1)
    cell_number <- cell_number[rownames(pct),,drop = F]
    pct <- pct * cell_number$Freq / 100
  }
  # 20220827 end2
  plotdata_a <- melt(ave)
  plotdata_p <- melt(pct)
  plotdata <- data.frame(plotdata_a,plotdata_p$value)
  colnames(plotdata) <- c('Celltype','Gene','Expression','Percent_expr')
  colnames(highlight) <- c('Celltype','Gene','color')
  highlight$significant <- 'significant'
  plotdata <- left_join(plotdata,highlight,by=c('Celltype','Gene'))
  plotdata$color[is.na(plotdata$color)] <- noSig.circle.color
  plotdata$significant[is.na(plotdata$significant)] <- 'Not_significant'
  plotdata$significant2 <- plotdata$significant
  pos <- plotdata$significant2 == 'significant'
  plotdata$significant2[pos] <- paste0(plotdata$Celltype[pos],'_',plotdata$significant2[pos])
  if (!is.na(x = scale.min)) {
    plotdata[plotdata$Expression < scale.min, "Expression"] <- scale.min
  }
  if (!is.na(x = scale.max)) {
    plotdata[plotdata$Expression > scale.max, "Expression"] <- scale.max
  }
  if(is.null(cell.order)){
    cell.order <- unique(plotdata$Celltype)
  }
  plotdata$Celltype <- factor(plotdata$Celltype,levels = cell.order)
  if(!is.null(gene.order)){
    # 20240624 start1
    # plotdata$Gene <- factor(plotdata$Gene, levels = gene.order)
    p <- plotdata %>%
      mutate(Gene = factor(Gene, levels= rev(gene.order))) %>%
      arrange(Celltype,Gene) %>%
      ggplot(aes(x=Celltype, y=Gene))
    # 20240624 end1
  }else{
    gene.order <- unique(plotdata$Gene)
    plotdata$Gene <- factor(plotdata$Gene, levels = gene.order)
    p <- plotdata %>%
      arrange(Celltype) %>%
      ggplot(aes(x=Celltype, y=Gene))
  }
  
  line.color = p$data$color
  p <- p + geom_segment( aes(x=Celltype, xend=Celltype, y=Gene,
                             yend=ifelse(x_position == 'top', Inf, 0)),
                         color=line.color,
                         size=ifelse(p$data$significant == 'significant', line.size, NA) )
  p <- p + geom_segment( aes(x = Celltype, y = Gene, yend=Gene,
                             xend=ifelse(y_position == 'right', Inf, 0)),
                         color = line.color,
                         size=ifelse(p$data$significant == 'significant', line.size, NA) )
  p <- p +geom_point(aes(color = Expression, size = ifelse(Percent_expr==0, NA, Percent_expr)))
  if (!is.null(x_position)) {
    p <- p + scale_x_discrete(position = x_position)
  }
  if (!is.null(y_position)) {
    p <- p + scale_y_discrete(position = y_position)
  }
  # 20220827 start3
  if (do.scale.circle.size) {
    if (circle.size.as == 'expressed cell number'){
      breaklegend <- c(floor(max(pct)*1/4), floor(max(pct)*2/4) , floor(max(pct)*3/4), max(pct))
      p <- p + scale_size_continuous(range = c(-1, 5), breaks = breaklegend)
    }else{
      p <- p + scale_size_continuous(range = c(-1, 5), breaks = seq(25, 100, 25))
    }
  }
  # 20220827 end3
  p <- p + scale_color_gradientn(name= legend.title.fill, colors=color.use)
  #p <- p + new_scale_colour()
  p <- p + ggnewscale::new_scale("color")
  p <- p +  geom_point(aes(size = ifelse(Percent_expr==0, NA, Percent_expr)),
                       color = line.color, shape = 1,show.legend = F, stroke = circle.border.size)
  # 20240624 start2
  plotdata <- p$data
  # 20240624 end2
  plotdata$color_text <- gsub('white','black',plotdata$color)
  plotdata$significant <- factor(plotdata$significant, levels = c('significant','Not_significant'))
  
  if (is.null(gene_text_color)) {
    colordf <-plotdata[order(plotdata$Gene,plotdata$significant),c('Gene','color_text')]
    gene_text_color <- colordf[!duplicated(colordf$Gene),]$color_text
  }
  plotdata$Gene <- factor(plotdata$Gene, levels = rev(levels(plotdata$Gene)))
  colordf <-plotdata[order(plotdata$Celltype,plotdata$significant,plotdata$Gene),
                     c('Celltype','color_text')]
  cell_tick_color <- colordf[!duplicated(colordf$Celltype),]$color_text
  mytheme <- theme_bw() + theme(plot.title = element_blank(),#element_text(family="ArialMT", size=25, hjust = 0.5),
                                panel.grid= element_blank(),
                                axis.title = element_blank(),
                                axis.ticks.length = unit(0.2, "cm"),
                                axis.ticks.x = element_line(colour = cell_tick_color, size = 0.5),
                                axis.ticks.y = element_line(colour = gene_text_color, size = 0.5),
                                axis.text=element_text(family="ArialMT", size = text.size),
                                legend.title=element_text(family="ArialMT", size=legend.title.size),
                                legend.text=element_text(family="ArialMT", size=legend.text.size),
                                legend.background=element_rect(fill="transparent"),
                                legend.position = legend.position,
                                legend.key.size = unit(legend.key.size,'line'),
                                legend.box = legend.box,
                                axis.text.x = element_text(angle = text.x.angle, vjust = x.vjust, hjust = x.hjust, size = text.x.size),
                                axis.text.y = element_text(angle = text.y.angle, vjust = y.vjust, hjust = y.hjust,
                                                           color = gene_text_color),
                                plot.margin = plot.margin)
  p <- p + labs(size=legend.title.percent) + mytheme
  if(coord_flip){
    p <- p + coord_flip()
  }
  return(p)
}

#' Generate dotplots for all cell pairs using an external R script
#'
#' Reads cellphoneDB mean expression and p-value results, then calls an external R script
#' to generate dotplots for all cell-cell interaction pairs. The resulting PDF files are
#' saved to the output directory.
#'
#' @param mfilePath Character, file path to the \code{means.txt} file from cellphoneDB
#'   results, containing mean expression values for each interacting pair.
#' @param pfilePath Character, file path to the \code{pvalues.txt} file from cellphoneDB
#'   results, containing p-values for each interacting pair.
#' @param outdir Character, directory path where the generated dotplot PDF files will be
#'   saved.
#' @param Rlib Character, path to the R library directory required by the dotplot R script.
#'   Default is a system-specific path.
#' @param dotplot_func Character, file path to the external R script that generates the
#'   dotplot. Default is a system-specific path.
#'
#' @return Invisibly returns the output from the system call to the external R script.
#'   The primary output is a set of PDF files saved to \code{outdir/cellphoneDB/dotplot/}.
#'
#' @examples
#' result_dir <- '/BGFS1/home/huangzh/workspace/project/r_package_development/biospiper/biospiper_V1.1.0/biospiper/test/'
#' dotplot_Rscript(
#'   mfilePath = paste0(result_dir, 'means.txt'),
#'   pfilePath = paste0(result_dir, 'pvalues.txt'),
#'   outdir = result_dir
#' )
#' # Dotplot PDFs are saved in outdir/cellphoneDB/dotplot/
#'
#' @export
dotplot_Rscript <- function(mfilePath, pfilePath, outdir,
                            Rlib = '/BGFS1/home/huangzh/workspace/project/single_cell_pipeline_development/BiosPipe_V0.1.0/lib/Rlib/BiosPipe_V0.1.0/',
                            dotplot_func = '/BGFS1/home/huangzh/workspace/project/single_cell_pipeline_development/BiosPipe_V0.1.0/biospipe/modules/cellphoneDB/cellphoneDB_dotplot.R') {
  mfile <- read.table(paste0(outdir_t, '/means.txt'), header=T, sep='\t', check.names=F, as.is=T,stringsAsFactors = F)
  pfile <- read.table(paste0(outdir_t, '/pvalues.txt'), header=T, sep='\t', check.names=F, as.is=T,stringsAsFactors = F)
  #save all dotplot in outdir/cellphoneDB/dotplot/
  system(paste0('Rscript ', dotplot_func, ' ',mfilePath, ' ',pfilePath, ' ', outdir, ' ', Rlib))
}

#' Merged dotplot of ligand and receptor gene expression with interaction lines
#'
#' Creates a merged visualization combining two \code{\link{dotplot_multicolor}} plots
#' (ligand expression on the left, receptor expression on the right) connected by
#' interaction lines in a middle panel. The left panel shows ligand gene expression
#' in ligand cells, the right panel shows receptor gene expression in receptor cells,
#' and the middle panel draws lines connecting significant ligand-receptor gene pairs.
#' The three panels are assembled using \code{patchwork}.
#'
#' @param nordata A normalized matrix of gene expression (genes x cells), typically from
#'   \code{Seurat::GetAssayData(object, slot = "data")}.
#' @param ident A named vector or factor specifying cell type identities for each cell.
#'   Names must match the column names of \code{nordata}. Could be from
#'   \code{Seurat::Idents(object)}.
#' @param interdf A data frame containing ligand-receptor interaction information with
#'   columns specified by \code{ligandcell}, \code{receptorcell}, \code{ligandgene},
#'   \code{receptorgene}, and typically \code{pvalue} for significance filtering.
#' @param complex_input_path Character, path to a file containing multi-subunit complex
#'   information for adding complex gene names to the expression matrix. Passed to
#'   \code{\link[biospiper]{add_complex_to_matrix}}. Default is \code{NULL}.
#' @param add.complex.gene.names Logical, whether to add multi-subunit complex gene names
#'   to the expression matrix. Default is \code{FALSE}.
#' @param highlight Character, highlighting mode. One of \code{"no"} (no highlighting,
#'   default), \code{"multicolor"} (each significant gene gets a unique color), or
#'   \code{"singlecolor"} (all significant pairs highlighted with a single color).
#' @param multicolor.line A character vector of colors for multicolor highlighting mode.
#'   If \code{NULL} (default), colors are generated automatically via
#'   \code{\link{scPalette2}}.
#' @param singlecolor.line.li Character, the highlight color for ligand-side significant
#'   pairs when \code{highlight = "singlecolor"}. Default is \code{"red"}.
#' @param singlecolor.line.re Character, the highlight color for receptor-side significant
#'   pairs when \code{highlight = "singlecolor"}. Default is \code{"red"}.
#' @param noSig.circle.color Character, fill color for non-significant circles.
#'   Default is \code{"white"}.
#' @param color.use A character vector of colors for the expression value gradient fill.
#'   Default is \code{c("grey", "#111111", "black")}.
#' @param p_thresh Numeric, p-value threshold for determining significance. Interactions
#'   with p-value below this threshold are highlighted. Default is 0.01.
#' @param ligandcell Character, column name in \code{interdf} specifying ligand cell
#'   types. Default is \code{"ligand"}.
#' @param receptorcell Character, column name in \code{interdf} specifying receptor cell
#'   types. Default is \code{"receptor"}.
#' @param ligandgene Character, column name in \code{interdf} specifying ligand gene
#'   names. Default is \code{"ligandgene"}.
#' @param receptorgene Character, column name in \code{interdf} specifying receptor gene
#'   names. Default is \code{"receptorgene"}.
#' @param cell.order.li Character vector, display order of ligand cell types on the
#'   left heatmap. If \code{NULL}, the order in the data is used.
#' @param cell.order.re Character vector, display order of receptor cell types on the
#'   right heatmap. If \code{NULL}, the order in the data is used.
#' @param gene.order.li Character vector, display order of ligand genes on the left
#'   heatmap. If \code{NULL}, the order in the data is used.
#' @param gene.order.re Character vector, display order of receptor genes on the right
#'   heatmap. If \code{NULL}, the order in the data is used.
#' @param circle.size.as Character, controls what the circle size represents in the
#'   dotplots. Either \code{"expression percent"} (default, percentage of expressing cells)
#'   or \code{"expressed cell number"} (absolute count of expressing cells).
#' @param na.as Numeric, replacement value for NA entries in the expression matrix.
#'   Default is 0.05.
#' @param scale.min Numeric, minimum value for expression scaling. Values below this are
#'   set to \code{scale.min}. If \code{NA} (default), no minimum scaling is applied.
#' @param scale.max Numeric, maximum value for expression scaling. Values above this are
#'   set to \code{scale.max}. If \code{NA} (default), no maximum scaling is applied.
#' @param do.scale.circle.size Logical, whether to automatically scale circle sizes via
#'   \code{scale_size_continuous}. Default is \code{TRUE}.
#' @param coord_flip Logical, whether to flip coordinates. Default is \code{FALSE}.
#' @param line.size Numeric, width of the highlight segments drawn from cell types to
#'   genes for significant pairs. Default is 0.5.
#' @param text.x.angle Numeric, rotation angle (in degrees) for x-axis text labels.
#'   Default is 45.
#' @param x.vjust Numeric, vertical justification of x-axis text labels. Default is 0.
#' @param x.hjust Numeric, horizontal justification of x-axis text labels. Default is 0.
#' @param text.y.angle Numeric, rotation angle (in degrees) for y-axis text labels.
#'   Default is 0.
#' @param y.vjust Numeric, vertical justification of y-axis text labels. Default is 0.5.
#' @param y.hjust Numeric, horizontal justification of y-axis text labels. Default is 0.5.
#' @param text.size Numeric, base font size for axis tick labels. Default is 8.
#' @param text.y.size Numeric, font size for y-axis tick labels. Default is 8.
#' @param text.x.size Numeric, font size for x-axis tick labels. Default is 10.
#' @param legend.title.size Numeric, font size for legend title text. Default is 10.
#' @param x_position.li Character, position of the x-axis labels on the ligand (left)
#'   heatmap. Either \code{"top"} (default) or \code{"bottom"}.
#' @param x_position.re Character, position of the x-axis labels on the receptor (right)
#'   heatmap. Either \code{"top"} (default) or \code{"bottom"}.
#' @param legend.text.size Numeric, font size for legend item text. Default is 8.
#' @param legend.key.size Numeric, size of legend keys (in lines). Default is 1.
#' @param legend.box.li Character, arrangement of legends for the ligand heatmap.
#'   Either \code{"horizontal"} (default) or \code{"vertical"}.
#' @param legend.box.re Character, arrangement of legends for the receptor heatmap.
#'   Either \code{"vertical"} (default) or \code{"horizontal"}.
#' @param legend.title.li Character, title for the color gradient legend on the ligand
#'   heatmap. Default is \code{"Ligand\\nExpression"}.
#' @param legend.title.re Character, title for the color gradient legend on the receptor
#'   heatmap. Default is \code{"Receptor\\nExpression"}.
#' @param legend.position.li Character, position of the legend on the ligand heatmap.
#'   Default is \code{"bottom"}.
#' @param legend.position.re Character, position of the legend on the receptor heatmap.
#'   Default is \code{"right"}.
#' @param width A numeric vector of three values specifying the relative widths of the
#'   three panels: ligand heatmap, interaction lines, and receptor heatmap.
#'   Default is \code{c(4, 1, 4)}.
#' @param plot.margin.li A \code{\link[grid]{unit}} object specifying margins for the
#'   ligand heatmap. Default is \code{unit(c(0.1, 0.1, 0.1, 0.1), "cm")}.
#' @param plot.margin.re A \code{\link[grid]{unit}} object specifying margins for the
#'   receptor heatmap. Default is \code{unit(c(0.1, 0.1, 0.1, 0.1), "cm")}.
#' @param ... Additional arguments passed to \code{\link{dotplot_multicolor}} for
#'   customizing both the ligand and receptor heatmaps.
#'
#' @return A \code{patchwork} assembled ggplot object combining the ligand expression
#'   heatmap, interaction lines, and receptor expression heatmap.
#'
#' @examples
#' library(reshape2)
#' library(ggplot2)
#' library(dplyr)
#' ov_PT <- subset(biospiper::ov_obj, Group_abb == 'PT')
#' datalist_PT <- RunCellphoneDB(object = ov_PT, annotation = 'celltype', outdir = './test/PT')
#' df_PT <- interaction_data(datalist_PT$mean, datalist_PT$pval, cellchat.evidence = TRUE)
#' chemo_li <- c(
#'   rownames(ov_PT)[grepl('^CCL', rownames(ov_PT))],
#'   rownames(ov_PT)[grepl('^CXCL', rownames(ov_PT))],
#'   'XCL1', 'XCL2', 'CX3CL1'
#' )
#' df_PT <- df_PT[df_PT$ligandgene %in% chemo_li, ]
#' df_PT <- df_PT[, c('ligand', 'receptor', 'ligandgene', 'receptorgene', 'pvalue')]
#' heatmapcolor <- c('#4493c2', 'white', '#f5b08f', '#b93032',
#'                   '#b93032', '#b93032', '#b93032')
#' color.use <- grDevices::colorRampPalette(heatmapcolor)(10)
#' # No highlight
#' p <- inter_dotplot(ov_PT@assays$RNA@data, Seurat::Idents(ov_PT), df_PT,
#'   highlight = 'no', width = c(6, 1, 5), legend.box.li = 'vertical',
#'   color.use = color.use)
#' # Single color highlight
#' p <- inter_dotplot(ov_PT@assays$RNA@data, Seurat::Idents(ov_PT), df_PT,
#'   highlight = 'singlecolor', width = c(6, 1, 5), legend.box.li = 'vertical')
#' # Multicolor highlight
#' p <- inter_dotplot(ov_PT@assays$RNA@data, Seurat::Idents(ov_PT), df_PT,
#'   highlight = 'multicolor', width = c(6, 1, 5), legend.box.li = 'vertical')
#'
#' @export
inter_dotplot <- function (nordata, ident,
                           interdf,
                           complex_input_path = NULL,
                           add.complex.gene.names = F,
                           highlight = c('no','multicolor','singlecolor'),
                           multicolor.line = NULL,
                           singlecolor.line.li = 'red',
                           singlecolor.line.re = 'red',
                           noSig.circle.color = 'white',
                           color.use = c('grey','#111111','black'),
                           p_thresh = 0.01,
                           ligandcell = 'ligand', receptorcell = 'receptor',
                           ligandgene = 'ligandgene', receptorgene = 'receptorgene',
                           cell.order.li = NULL, cell.order.re = NULL,
                           gene.order.li = NULL, gene.order.re = NULL,
                           circle.size.as = c('expression percent','expressed cell number'),
                           na.as = 0.05,
                           scale.min = NA, scale.max = NA,
                           do.scale.circle.size = T,
                           coord_flip = F,
                           line.size = 0.5,
                           text.x.angle = 45, x.vjust = 0, x.hjust = 0,
                           text.y.angle = 0, y.vjust = 0.5, y.hjust = 0.5,
                           text.size = 8,
                           text.y.size = 8, text.x.size = 10, legend.title.size = 10,
                           x_position.li = 'top',
                           x_position.re = 'top',
                           legend.text.size = 8,
                           legend.key.size = 1,
                           legend.box.li = "horizontal",
                           legend.box.re = "vertical",
                           legend.title.li = 'Ligand\nExpression',
                           legend.title.re = 'Receptor\nExpression',
                           legend.position.li = 'bottom',
                           legend.position.re = 'right',
                           width = c(4,1,4),
                           plot.margin.li = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
                           plot.margin.re = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
                           ...) {
  highlight <- match.arg(arg = NULL, choices = highlight)
  circle.size.as <- match.arg(arg = NULL, choices = circle.size.as)
  # add expression of complex into matrix
  complexdata <- biospiper::add_complex_to_matrix(nordata,
                                                  add.complex.gene.names = add.complex.gene.names,
                                                  complex_input_path = complex_input_path)
  if (add.complex.gene.names) {
    genedf <- data.frame(ligandgene = gsub(' \\(.*$','',rownames(complexdata)),
                         comb.name = rownames(complexdata),
                         stringsAsFactors = F)
    interdf <- left_join(interdf, genedf, by = 'ligandgene')
    compos <- !is.na(interdf$comb.name)
    # not to replace as complex name if complex name is same as symbol name existing in matrix.
    pos <- compos & (!interdf$ligandgene %in% rownames(nordata))
    interdf$ligandgene[pos] <- interdf$comb.name[pos]
    interdf$comb.name <- NULL
    colnames(genedf)[1] <- 'receptorgene'
    interdf <- left_join(interdf, genedf, by = 'receptorgene')
    compos <- !is.na(interdf$comb.name)
    pos <- compos & (!interdf$receptorgene %in% rownames(nordata))
    interdf$receptorgene[pos] <- interdf$comb.name[pos]
    interdf$comb.name <- NULL
  }
  nordata <- rbind(nordata, complexdata)
  
  ligene <- unique(interdf[,ligandgene])
  regene <- unique(interdf[,receptorgene])
  licell <- unique(interdf[,ligandcell])
  recell <- unique(interdf[,receptorcell])
  ident_li <- ident[ident %in% licell]
  ident_re <- ident[ident %in% recell]
  datali <- as.data.frame(Matrix::t(nordata[ligene,names(ident_li),drop = F]))
  datare <- as.data.frame(Matrix::t(nordata[regene,names(ident_re),drop = F]))
  highlight_li <- unique(interdf[interdf$pvalue < p_thresh,c(ligandcell, ligandgene)])
  highlight_re <- unique(interdf[interdf$pvalue < p_thresh,c(receptorcell, receptorgene)])
  colnames(highlight_li) <- c('Celltype','Gene')
  colnames(highlight_re) <- c('Celltype','Gene')
  if (highlight == 'multicolor') {
    if (is.null(multicolor.line)) {
      #ligand
      multicolor.line <- scPioneer::scPalette2(length(unique(highlight_li$Gene)))
      mcol <- data.frame(Gene = unique(highlight_li$Gene), color = multicolor.line, stringsAsFactors = F)
      highlight_li <- left_join(highlight_li, mcol, by = 'Gene')
      #receptor
      multicolor.line <- scPioneer::scPalette2(length(unique(highlight_re$Gene)))
      mcol <- data.frame(Gene = unique(highlight_re$Gene), color = multicolor.line, stringsAsFactors = F)
      highlight_re <- left_join(highlight_re, mcol, by = 'Gene')
    }
  }else if (highlight == 'singlecolor') {
    highlight_li$color <- singlecolor.line.li
    highlight_re$color <- singlecolor.line.re
  }else{
    noSig.circle.color <- singlecolor.line.re <- singlecolor.line.li <- 'black'
    highlight_li$color <- singlecolor.line.li
    highlight_re$color <- singlecolor.line.re
    line.size = 0
  }
  #left heatmap
  p1 <- dotplot_multicolor(datali,ident_li,highlight=highlight_li,
                           circle.size.as = circle.size.as,
                           color.use = color.use,
                           noSig.circle.color = noSig.circle.color,
                           x_position = x_position.li, y_position = 'right',coord_flip = F,
                           legend.position = legend.position.li,
                           cell.order = cell.order.li, gene.order = gene.order.li,
                           line.size = line.size,
                           text.x.angle = text.x.angle, x.vjust = x.vjust, x.hjust = x.hjust,
                           text.y.angle = text.y.angle, y.vjust = y.vjust, y.hjust = y.hjust,
                           legend.title.size = legend.title.size,
                           legend.text.size = legend.text.size,
                           legend.key.size = legend.key.size,
                           legend.box= legend.box.li,
                           legend.title.fill = legend.title.li,
                           do.scale.circle.size = do.scale.circle.size,
                           plot.margin = plot.margin.li,
                           ...)
  #right heatmap
  p2 <- dotplot_multicolor(datare,ident_re,highlight=highlight_re,
                           circle.size.as = circle.size.as,
                           color.use = color.use,
                           noSig.circle.color = noSig.circle.color,
                           y_position = 'left',x_position = x_position.re, coord_flip = F,
                           legend.position = legend.position.re,
                           cell.order = cell.order.re, gene.order = gene.order.re,
                           line.size = line.size,
                           text.x.angle = text.x.angle, x.vjust = x.vjust, x.hjust = x.hjust,
                           text.y.angle = text.y.angle, y.vjust = y.vjust, y.hjust = y.hjust,
                           legend.title.size = legend.title.size,
                           legend.text.size = legend.text.size,
                           legend.key.size = legend.key.size,
                           legend.box = legend.box.re,
                           legend.title.fill = legend.title.re,
                           do.scale.circle.size = do.scale.circle.size,
                           plot.margin = plot.margin.re,
                           ...)
  ##Prepare data for interaction lines.
  dfp <- interdf[interdf$pvalue < p_thresh,]
  interdata <- unique(interdf[, c(ligandgene,receptorgene,'pvalue')])
  interdata$inter_pairs <- paste0(interdata[,ligandgene],'_', interdata[,receptorgene])
  ligene_num <- length(unique(interdf[,ligandgene]))
  regene_num <- length(unique(interdf[,receptorgene]))
  ##adjust spaces to the bottom and the top of links.
  li_margin <- 1/(ligene_num * 2)
  re_margin <- 1/(regene_num * 2)
  #ligand data
  linkdata1 <- data.frame(x = rep(0,ligene_num),
                          ligandgene = unique(interdf[,ligandgene]))
  if (is.null(gene.order.li)) {
    gene.order.li <- ligene
  }
  # debug20240624. correction of gene order. reverse ligand and receptor order by rev(gene.order.li) and rev(gene.order.re).
  linkdata1$ligandgene <- factor(linkdata1$ligandgene, levels = rev(gene.order.li))
  linkdata1 <- linkdata1[order(linkdata1$ligandgene),]
  linkdata1$y.pos = seq(li_margin,1-li_margin, length.out = ligene_num)
  linkdata1 <- left_join(linkdata1, interdata, by = 'ligandgene')
  linkdata1 <- linkdata1[-which(colnames(linkdata1) == 'receptorgene')]
  colnames(linkdata1)[2] <- 'genename'
  #receptor data
  linkdata2 <- data.frame(x = rep(1,regene_num),
                          receptorgene = unique(interdf[,receptorgene]))
  if (is.null(gene.order.re)) {
    gene.order.re <- regene
  }
  linkdata2$receptorgene <- factor(linkdata2$receptorgene, levels = rev(gene.order.re))
  linkdata2 <- linkdata2[order(linkdata2$receptorgene),]
  linkdata2$y.pos <- seq(re_margin,1-re_margin, length.out = regene_num)
  linkdata2 <- left_join(linkdata2, interdata, by = 'receptorgene')
  linkdata2 <- linkdata2[-which(colnames(linkdata2) == 'ligandgene')]
  colnames(linkdata2)[2] <- 'genename'
  #
  linkdata <- rbind(linkdata1, linkdata2)
  
  #linkdata$inter_pairs[linkdata$pvalue >= p_thresh] <- NA
  p3 <-ggplot(linkdata, aes(x=x, y=y.pos)) +
    #geom_point(size = 2)+
    geom_line(data = linkdata[linkdata$pvalue < p_thresh,],
              aes(group = inter_pairs), size=0.5)+
    #geom_text(aes(label=genename),hjust=0.5, vjust=0.5) +
    #scale_color_manual(values = c("#4575B4","#D73027")) +
    theme_void()+
    expand_limits(x = c(0,1), y = c(0,1)) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    theme(legend.position = 'top',
          plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"))
  #patchwork
  p <- p1 + p3 + p2 + patchwork::plot_layout(widths = width)
  return(p)
}

#' Dotplot of cell-cell interaction pairs from cellphoneDB results
#'
#' Generates a dotplot visualization of cell-cell communication based on cellphoneDB
#' results. For each specified ligand cell type, the function creates a dotplot showing
#' interaction scores between ligand and receptor cell pairs, with point color representing
#' the mean interaction score and point size representing significance levels. Supports
#' automatic gene pair ordering and optional PDF output.
#'
#' @param file_m A data frame from the cellphoneDB \code{means.txt} file containing mean
#'   expression values for each interacting pair across cell type combinations. Must include
#'   an \code{interacting_pair} column.
#' @param file_p A data frame from the cellphoneDB \code{pvalues.txt} file containing
#'   p-values for each interacting pair across cell type combinations. Must include an
#'   \code{interacting_pair} column.
#' @param ligandcell Character, ligand cell type(s) to include in the plot. If \code{NULL}
#'   (default), all ligand cell types in the data are used.
#' @param receptorcell Character, receptor cell type(s) to include in the plot. If
#'   \code{NULL} (default) and \code{receptorcell.prefix} is also \code{NULL}, all receptor
#'   cell types in the data are used.
#' @param receptorcell.prefix Character, prefix to filter receptor cell types by name.
#'   If provided, receptor cells matching this prefix are included. Default is \code{NULL}.
#' @param only.significant Logical, whether to display only significant interaction pairs
#'   (those with p-value < \code{min.p.value}). Default is \code{TRUE}.
#' @param min.p.value Numeric, p-value threshold for significance filtering when
#'   \code{only.significant = TRUE}. Default is 0.05.
#' @param order.cells Character vector, custom order of cell pair labels on the x-axis.
#'   If \code{NULL} (default), the order in the data is used.
#' @param sort.receptorcell Logical, whether to sort receptor cell types alphabetically
#'   within the plot. Default is \code{FALSE}.
#' @param order.genepair.auto Logical, whether to automatically order gene pairs by
#'   receptor gene expression similarity. Uses \code{\link{order_receptorgene}}.
#'   Default is \code{FALSE}.
#' @param object A Seurat object, required when \code{order.genepair.auto = TRUE}, used
#'   for computing receptor gene expression ordering. Default is \code{NULL}.
#' @param annotation Character, name of the metadata column in \code{object} containing
#'   cell type annotations. Used when \code{order.genepair.auto = TRUE}. Default is
#'   \code{NULL}.
#' @param order.genepair Character vector, custom order of interacting pairs (gene pairs)
#'   on the y-axis. If \code{NULL} (default), the order in the data is used.
#' @param max.cell Integer, maximum number of cell type pairs before the plot is split
#'   into two panels to avoid memory exhaustion. Default is \code{Inf} (no splitting).
#' @param merge.plot Logical, whether to merge all ligand-specific plots into a single
#'   ggplot by combining their underlying data. Default is \code{FALSE}.
#' @param return.data Logical, whether to return the processed data frame instead of the
#'   plot. Default is \code{FALSE}.
#' @param save.pdf Logical, whether to save the plot as a PDF file. Default is
#'   \code{FALSE}.
#' @param outdir.prefix Character, prefix for the output PDF file path. Used when
#'   \code{save.pdf = TRUE}. Default is \code{NULL}.
#' @param scale.pt.size A numeric vector of three values specifying the point sizes for
#'   each p-value significance group. Default is \code{c(0, 3, 6)}.
#' @param size.axis.text Numeric, font size for axis tick labels. Default is 20.
#' @param size.axis.text.x Numeric, font size for x-axis tick labels. Default is 13.
#' @param size.legend.title Numeric, font size for legend title text. Default is 20.
#' @param size.legend.text Numeric, font size for legend item text. Default is 20.
#' @param ... Additional arguments passed to \code{\link{order_receptorgene}} when
#'   \code{order.genepair.auto = TRUE}.
#'
#' @return If \code{return.data = TRUE}, a data frame of processed interaction data.
#'   If \code{merge.plot = TRUE}, a single \code{ggplot} object with merged data from all
#'   ligand cell types.
#'   Otherwise, a list of \code{ggplot} objects, one per ligand cell type.
#'
#' @examples
#' datalist <- RunCellphoneDB(object = ov_obj, annotation = 'celltype', outdir = './test')
#' plist <- interaction_dotplot(
#'   datalist$mean, datalist$pval,
#'   ligandcell = 'DC',
#'   receptorcell.prefix = 'CD'
#' )
#' # Access a specific plot
#' print(plist[['DC']])
#'
#' @export
interaction_dotplot <- function(file_m, file_p, ligandcell=NULL, receptorcell=NULL,
                                receptorcell.prefix = NULL, only.significant = T,
                                min.p.value = 0.05,
                                order.cells = NULL,
                                sort.receptorcell = F,
                                order.genepair.auto = F, object = NULL, annotation = NULL,
                                order.genepair = NULL,
                                max.cell = Inf,
                                merge.plot = F,
                                return.data = F,
                                save.pdf = F,
                                outdir.prefix = NULL,
                                scale.pt.size = c(0,3,6),
                                size.axis.text = 20, size.axis.text.x = 13,
                                size.legend.title=20, size.legend.text = 20,...){
  file_mean <- file_m[!duplicated(file_m$interacting_pair),]
  file_pval <- file_p[!duplicated(file_p$interacting_pair),]
  rownames(file_mean) <- file_mean$interacting_pair
  rownames(file_pval) <- file_pval$interacting_pair
  allreceptorcells <- gsub('^.*\\|','',colnames(file_mean)[12:ncol(file_mean)])
  allligandcells <- gsub('\\|.*$','',colnames(file_mean)[12:ncol(file_mean)])
  plotligandcells <- unique(allligandcells)
  plotreceptorcells <- unique(allreceptorcells)
  ##plot select cell types if assigning.
  if (!is.null(ligandcell)) {
    posli <- allligandcells %in% ligandcell
    if (sum(posli) == 0) {
      return(paste0('no ligand found in ',ligandcell))
    }
    plotligandcells <- ligandcell
  }
  if (!is.null(receptorcell)) {
    posre <- allreceptorcells %in% receptorcell
    if (sum(posre) == 0) {
      return(paste0('no receptor of found in ',receptorcell))
    }
    plotreceptorcells <- receptorcell
  }
  if (!is.null(receptorcell.prefix)) {
    posre <- grepl(receptorcell.prefix, allreceptorcells)
    if (sum(posre) == 0) {
      return(paste0('no receptor of found in ',receptorcell))
    }
    plotreceptorcells <- unique(allreceptorcells[posre])
  }
  plist <- list()
  for (li in plotligandcells) {
    re <- plotreceptorcells
    message(paste0('Dotplot of secret cell type: ',li, ' to the others.'))
    posli <- allligandcells %in% li
    posre <- allreceptorcells %in% re
    if (sum(posli) == 0 | sum(posre) == 0) {
      print('No significant pairs.')
      next
    }
    ##select ligand cell and receptor cell
    col_index <- c(2,which(posre&posli) + 11)
    selectfile_mean <- file_mean[, col_index]
    # data processing
    dat <- reshape2::melt(selectfile_mean, id.vars="interacting_pair",measure.vars = colnames(selectfile_mean)[-1])
    dat <- dat[!is.na(dat$value),]
    selectfile_pval <- file_pval[,c(2,12:ncol(file_pval))]
    datp <- reshape2::melt(selectfile_pval, id.vars="interacting_pair",measure.vars = colnames(selectfile_pval)[-1])
    colnames(datp) <- c(colnames(datp)[-3],'p_value')
    ##merge mean and pval
    dat$variable <- as.vector(dat$variable)
    datp$variable <- as.vector(datp$variable)
    datp <- datp[datp$variable %in% dat$variable,]
    suppressMessages(dat <- dat %>% inner_join(datp))
    dat$interacting_pair <- factor(dat$interacting_pair, levels=unique(dat$interacting_pair))
    if (nrow(dat) == 0) {
      print('No significant pairs.')
      next
    }
    #dat[dat$p_value < 0.0001, 'pval_group'] <- '**** 0.0001'
    #dat[dat$p_value >= 0.0001 & dat$p_value < 0.001, 'pval_group'] <- '*** 0.001'
    smallp <- dat$p_value >= 0.000 & dat$p_value < 0.01
    if (sum(smallp) != 0) {
      dat[smallp, 'pval_group'] <- '** 0.01'
    }
    midp <- dat$p_value >= 0.01
    if (sum(midp) != 0) {
      dat[midp , 'pval_group'] <- '* 0.05'
    }
    nosig <- dat$p_value > 0.05
    if (sum(nosig) != 0) {
      dat[nosig , 'pval_group'] <- 'No significant'
    }
    #dat$pval_group <- factor(dat$pval_group, levels = c('**** 0.0001', '*** 0.001', '** 0.01', '* 0.05'))
    dat$pval_group <- factor(dat$pval_group, levels = c('No significant','* 0.05', '** 0.01'))
    colnames(dat) <- c('interacting_pair','variable', 'means', 'p_value','pval_group')
    if (only.significant) {
      sign_pairs <- unique(dat$interacting_pair[dat$p_value < min.p.value])
      dat$interacting_pair <- as.vector(dat$interacting_pair)
      dat <- dat[dat$interacting_pair %in% sign_pairs,]
    }
    if (is.null(order.cells)) {
      dat$variable <- as.vector(dat$variable)
      order.cellpair <- unique(dat$variable)
    }else{
      order.cellpair <- order.cells
    }
    dat$receptorcell <- gsub('^.*\\|','',dat$variable)
    allcells <- unique(c(gsub('^.*\\|','',order.cellpair),li))
    if (sort.receptorcell) {
      allcells <- sort(allcells)
      dat$receptorcell <- factor(dat$receptorcell, levels = allcells)
      dat <- dat[order(dat$receptorcell),]
      order.cellpair <- unique(as.vector(dat$variable))
    }
    dat$variable <- factor(dat$variable, levels = order.cellpair)
    if (order.genepair.auto) {
      dat$receptorgene <- gsub('^.*_','',dat$interacting_pair)
      allreceptorgenes <- unique(dat$receptorgene)
      message('Auto-order gene pairs...')
      if (is.null(annotation)) {
        object$annotation <- Idents(object)
        annotation <- 'annotation'
      }
      order_re <- order_receptorgene(object,annotation,allreceptorgenes,allcells,...)
      dat$receptorgene <- factor(dat$receptorgene, levels = order_re)
      dat <- dat[order(dat$receptorgene),]
      dat$interacting_pair <- as.vector(dat$interacting_pair)
      order_pairs <- unique(dat$interacting_pair)
      dat$interacting_pair <- factor(dat$interacting_pair, levels = order_pairs)
    }
    if (!is.null(order.genepair)) {
      dat$interacting_pair <- factor(dat$interacting_pair, levels = order.genepair)
    }
    # plot theme
    mytheme <- theme_bw() + theme(plot.title = element_blank(),#element_text(family="ArialMT", size=25, hjust = 0.5),
                                  panel.grid= element_blank(),
                                  axis.title = element_blank(),
                                  axis.ticks.length = unit(0.3, "cm"),
                                  axis.text=element_text(family="ArialMT", size = size.axis.text),
                                  axis.text.x=element_text(angle=90, vjust=0.5, hjust=1,size=size.axis.text.x),
                                  legend.title=element_text(family="ArialMT", size=size.legend.title),
                                  legend.text=element_text(family="ArialMT", size=size.legend.text),
                                  legend.background=element_rect(fill="transparent"),
                                  plot.margin = unit(c(1,1,1,5), "cm"))
    mycol <- brewer.pal(11,"RdYlBu")
    ##seperate data to avoid  cons memory exhausted.
    if (length(unique(dat$variable)) > max.cell) {
      dat1 <- dat[dat$variable %in% unique(dat$variable)[1:max.cell],]
      dat2 <- dat[dat$variable %in% unique(dat$variable)[max.cell:length(unique(dat$variable))],]
      p1 <- ggplot(dat1, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
        scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
        scale_size_manual(values = scale.pt.size) +
        coord_flip()+
        mytheme
      p2 <- ggplot(dat2, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
        scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
        scale_size_manual(values = scale.pt.size) +
        coord_flip()+
        mytheme
      plist[[li]] <- p1+p2
      if (save.pdf) {
        liname <- paste0(unique(gsub('/','_',li)),collapse = '_and_')
        rename <- paste0(unique(gsub('/','_',re)),collapse = '_and_')
        outfile1 <- paste0(outdir.prefix,'_dotplot_',liname,'_To_other_',max.cell,'_receptor_celltypes.pdf')
        width1 <- 60 * length(unique(dat1$interacting_pair))/350 +20
        height1 <- ceiling(max.cell/5) + 6
        pdf(outfile1,width1,height1)
        print(p1)
        print(p2)
        dev.off()
      }
    }else{
      p <- ggplot(dat, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
        scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
        scale_size_manual(values = scale.pt.size) +
        coord_flip()+
        mytheme
      plist[[li]] <- p
      if (save.pdf) {
        liname <- paste0(unique(gsub('/','_',li)),collapse = '_and_')
        rename <- paste0(unique(gsub('/','_',re)),collapse = '_and_')
        repnum <- length(unique(re))
        outfile <- paste0(outdir.prefix,'_dotplot_',liname,'_To_other_',repnum,'_receptor_celltypes.pdf')
        width <- 60 * length(unique(dat$interacting_pair))/350 +20
        height <- ceiling(repnum/5) + 6
        pdf(outfile,width,height)
        p <- ggplot(dat, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
          scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
          coord_flip()+
          mytheme
        print(p)
        dev.off()
      }
    }
  }
  #return data
  if (return.data) {
    return(dat)
  }
  #return plot
  if (merge.plot) {
    p <- plist[[1]]
    p$data <- do.call(rbind, lapply(plist, function(x) x$data))
    return(p)
  }else{
    return(plist)
  }
}

#' Dotplot of cell-cell interaction pairs (simplified, single output)
#'
#' Generates a dotplot visualization of cell-cell communication from cellphoneDB results.
#' Unlike \code{\link{interaction_dotplot}}, this simplified version does not iterate over
#' individual ligand cells. Instead it processes all specified ligand and receptor cells
#' at once and produces a single combined plot. Supports automatic gene pair ordering
#' and optional PDF saving.
#'
#' @param file_m A data frame from the cellphoneDB \code{means.txt} file containing mean
#'   expression values for each interacting pair across cell type combinations. Must include
#'   an \code{interacting_pair} column.
#' @param file_p A data frame from the cellphoneDB \code{pvalues.txt} file containing
#'   p-values for each interacting pair across cell type combinations. Must include an
#'   \code{interacting_pair} column.
#' @param ligandcell Character, ligand cell type(s) to include in the plot. If \code{NULL}
#'   (default), all ligand cell types in the data are used.
#' @param receptorcell Character, receptor cell type(s) to include in the plot. If
#'   \code{NULL} (default) and \code{receptorcell.prefix} is also \code{NULL}, all receptor
#'   cell types in the data are used.
#' @param receptorcell.prefix Character, prefix to filter receptor cell types by name.
#'   If provided, receptor cells matching this prefix are included. Default is \code{NULL}.
#' @param only.significant Logical, whether to display only significant interaction pairs
#'   (p-value < \code{min.p.value}). Default is \code{TRUE}.
#' @param min.p.value Numeric, p-value threshold for significance filtering when
#'   \code{only.significant = TRUE}. Default is 0.05.
#' @param order.cells Character vector, custom order of cell pair labels on the x-axis.
#'   If \code{NULL} (default), the order in the data is used.
#' @param sort.receptorcell Logical, whether to sort receptor cell types alphabetically.
#'   Default is \code{FALSE}.
#' @param order.genepair.auto Logical, whether to automatically order gene pairs by
#'   receptor gene expression similarity (via \code{\link{order_receptorgene}}).
#'   Default is \code{FALSE}.
#' @param object A Seurat object, required when \code{order.genepair.auto = TRUE}, for
#'   computing receptor gene expression ordering. Default is \code{NULL}.
#' @param annotation Character, name of the metadata column in \code{object} containing
#'   cell type annotations, used when \code{order.genepair.auto = TRUE}. Default is
#'   \code{NULL}.
#' @param order.genepair Character vector, custom order of interacting pairs on the
#'   y-axis. If \code{NULL} (default), the order in the data is used.
#' @param max.cell Integer, maximum number of cell type pairs before the plot is split
#'   into two panels. Default is \code{Inf} (no splitting).
#' @param return.data Logical, whether to return the processed data frame instead of the
#'   plot. Default is \code{FALSE}.
#' @param save.pdf Character or \code{NULL}, file path to save the PDF. If \code{NULL}
#'   (default), no PDF is saved.
#' @param scale.pt.size A numeric vector of three values specifying point sizes for each
#'   p-value significance group. Default is \code{c(0, 3, 6)}.
#' @param size.axis.text Numeric, font size for axis tick labels. Default is 20.
#' @param size.axis.text.x Numeric, font size for x-axis tick labels. Default is 13.
#' @param size.legend.title Numeric, font size for legend title text. Default is 20.
#' @param size.legend.text Numeric, font size for legend item text. Default is 20.
#' @param ... Additional arguments passed to \code{\link{order_receptorgene}} when
#'   \code{order.genepair.auto = TRUE}.
#'
#' @return If \code{return.data = TRUE}, a data frame of processed interaction data.
#'   Otherwise, a single \code{ggplot} object representing the combined dotplot.
#'
#' @examples
#' datalist <- RunCellphoneDB(object = ov_obj, annotation = 'celltype', outdir = './test')
#' p <- interaction_dotplot2(
#'   datalist$mean, datalist$pval,
#'   ligandcell = 'DC',
#'   receptorcell.prefix = 'CD'
#' )
#' print(p)
#'
#' @export
interaction_dotplot2 <- function(file_m, file_p, ligandcell=NULL, receptorcell=NULL,
                                 receptorcell.prefix = NULL, only.significant = T,
                                 min.p.value = 0.05,
                                 order.cells = NULL,
                                 sort.receptorcell = F,
                                 order.genepair.auto = F, object = NULL, annotation = NULL,
                                 order.genepair = NULL,
                                 max.cell = Inf,
                                 return.data = F,
                                 save.pdf = NULL,
                                 scale.pt.size = c(0,3,6),
                                 size.axis.text = 20, size.axis.text.x = 13,
                                 size.legend.title=20, size.legend.text = 20,...){
  file_mean <- file_m[!duplicated(file_m$interacting_pair),]
  file_pval <- file_p[!duplicated(file_p$interacting_pair),]
  rownames(file_mean) <- file_mean$interacting_pair
  rownames(file_pval) <- file_pval$interacting_pair
  allreceptorcells <- gsub('^.*\\|','',colnames(file_mean)[12:ncol(file_mean)])
  allligandcells <- gsub('\\|.*$','',colnames(file_mean)[12:ncol(file_mean)])
  plotligandcells <- unique(allligandcells)
  plotreceptorcells <- unique(allreceptorcells)
  ##plot select cell types if assigning.
  if (!is.null(ligandcell)) {
    posli <- allligandcells %in% ligandcell
    if (sum(posli) == 0) {
      return(paste0('no ligand found in ',ligandcell))
    }
    plotligandcells <- ligandcell
  }
  if (!is.null(receptorcell)) {
    posre <- allreceptorcells %in% receptorcell
    if (sum(posre) == 0) {
      return(paste0('no receptor of found in ',receptorcell))
    }
    plotreceptorcells <- receptorcell
  }
  if (!is.null(receptorcell.prefix)) {
    posre <- grepl(receptorcell.prefix, allreceptorcells)
    if (sum(posre) == 0) {
      return(paste0('no receptor of found in ',receptorcell))
    }
    plotreceptorcells <- unique(allreceptorcells[posre])
  }
  #plist <- list()
  #for (li in plotligandcells) {
  re <- plotreceptorcells
  li <- plotligandcells
  message(paste0('Ligand cell type: ',paste(li, collapse = ', ')))
  message('')
  message(paste0('Target cell type: ',paste(re, collapse = ', ')))
  posli <- allligandcells %in% li
  posre <- allreceptorcells %in% re
  if (sum(posli) == 0 | sum(posre) == 0) {
    print('No significant pairs.')
    next
  }
  ##select ligand cell and receptor cell
  col_index <- c(2,which(posre&posli) + 11)
  selectfile_mean <- file_mean[, col_index]
  # data processing
  dat <- reshape2::melt(selectfile_mean, id.vars="interacting_pair",measure.vars = colnames(selectfile_mean)[-1])
  dat <- dat[!is.na(dat$value),]
  selectfile_pval <- file_pval[,c(2,12:ncol(file_pval))]
  datp <- reshape2::melt(selectfile_pval, id.vars="interacting_pair",measure.vars = colnames(selectfile_pval)[-1])
  colnames(datp) <- c(colnames(datp)[-3],'p_value')
  ##merge mean and pval
  dat$variable <- as.vector(dat$variable)
  datp$variable <- as.vector(datp$variable)
  datp <- datp[datp$variable %in% dat$variable,]
  suppressMessages(dat <- dat %>% inner_join(datp))
  dat$interacting_pair <- factor(dat$interacting_pair, levels=unique(dat$interacting_pair))
  if (nrow(dat) == 0) {
    print('No significant pairs.')
    next
  }
  #dat[dat$p_value < 0.0001, 'pval_group'] <- '**** 0.0001'
  #dat[dat$p_value >= 0.0001 & dat$p_value < 0.001, 'pval_group'] <- '*** 0.001'
  smallp <- dat$p_value >= 0.000 & dat$p_value < 0.01
  if (sum(smallp) != 0) {
    dat[smallp, 'pval_group'] <- '** 0.01'
  }
  midp <- dat$p_value >= 0.01
  if (sum(midp) != 0) {
    dat[midp , 'pval_group'] <- '* 0.05'
  }
  nosig <- dat$p_value > 0.05
  if (sum(nosig) != 0) {
    dat[nosig , 'pval_group'] <- 'No significant'
  }
  #dat$pval_group <- factor(dat$pval_group, levels = c('**** 0.0001', '*** 0.001', '** 0.01', '* 0.05'))
  dat$pval_group <- factor(dat$pval_group, levels = c('No significant','* 0.05', '** 0.01'))
  colnames(dat) <- c('interacting_pair','variable', 'means', 'p_value','pval_group')
  if (only.significant) {
    sign_pairs <- unique(dat$interacting_pair[dat$p_value < min.p.value])
    dat$interacting_pair <- as.vector(dat$interacting_pair)
    dat <- dat[dat$interacting_pair %in% sign_pairs,]
  }
  if (is.null(order.cells)) {
    dat$variable <- as.vector(dat$variable)
    order.cellpair <- unique(dat$variable)
  }else{
    order.cellpair <- order.cells
  }
  dat$receptorcell <- gsub('^.*\\|','',dat$variable)
  allcells <- unique(c(gsub('^.*\\|','',order.cellpair),li))
  if (sort.receptorcell) {
    allcells <- sort(allcells)
    dat$receptorcell <- factor(dat$receptorcell, levels = allcells)
    dat <- dat[order(dat$receptorcell),]
    order.cellpair <- unique(as.vector(dat$variable))
  }
  dat$variable <- factor(dat$variable, levels = order.cellpair)
  if (order.genepair.auto) {
    dat$receptorgene <- gsub('^.*_','',dat$interacting_pair)
    allreceptorgenes <- unique(dat$receptorgene)
    message('Auto-order gene pairs...')
    if (is.null(annotation)) {
      object$annotation <- Idents(object)
      annotation <- 'annotation'
    }
    order_re <- order_receptorgene(object,annotation,allreceptorgenes,allcells,...)
    dat$receptorgene <- factor(dat$receptorgene, levels = order_re)
    dat <- dat[order(dat$receptorgene),]
    dat$interacting_pair <- as.vector(dat$interacting_pair)
    order_pairs <- unique(dat$interacting_pair)
    dat$interacting_pair <- factor(dat$interacting_pair, levels = order_pairs)
  }
  if (!is.null(order.genepair)) {
    dat$interacting_pair <- factor(dat$interacting_pair, levels = order.genepair)
  }
  # plot theme
  mytheme <- theme_bw() + theme(plot.title = element_blank(),#element_text(family="ArialMT", size=25, hjust = 0.5),
                                panel.grid= element_blank(),
                                axis.title = element_blank(),
                                axis.ticks.length = unit(0.3, "cm"),
                                axis.text=element_text(family="ArialMT", size = size.axis.text),
                                axis.text.x=element_text(angle=90, vjust=0.5, hjust=1,size=size.axis.text.x),
                                legend.title=element_text(family="ArialMT", size=size.legend.title),
                                legend.text=element_text(family="ArialMT", size=size.legend.text),
                                legend.background=element_rect(fill="transparent"),
                                plot.margin = unit(c(1,1,1,5), "cm"))
  mycol <- brewer.pal(11,"RdYlBu")
  ##seperate data to avoid  cons memory exhausted.
  if (length(unique(dat$variable)) > max.cell) {
    dat1 <- dat[dat$variable %in% unique(dat$variable)[1:max.cell],]
    dat2 <- dat[dat$variable %in% unique(dat$variable)[max.cell:length(unique(dat$variable))],]
    p1 <- ggplot(dat1, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
      scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
      scale_size_manual(values = scale.pt.size) +
      coord_flip()+
      mytheme
    p2 <- ggplot(dat2, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
      scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
      scale_size_manual(values = scale.pt.size) +
      coord_flip()+
      mytheme
    p <- p1+p2
    #plist[[li]] <- p
    if (!is.null(save.pdf)) {
      width1 <- 60 * length(unique(dat1$interacting_pair))/350 +20
      height1 <- ceiling(max.cell/5) + 6
      pdf(save.pdf,width1,height1)
      print(p1)
      print(p2)
      dev.off()
    }
  }else{
    p <- ggplot(dat, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
      scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
      scale_size_manual(values = scale.pt.size) +
      coord_flip()+
      mytheme
    #plist[[li]] <- p
    if (!is.null(save.pdf)) {
      width <- 60 * length(unique(dat$interacting_pair))/350 +20
      repnum <- length(unique(re))
      height <- ceiling(repnum/5) + 6
      pdf(save.pdf, width, height)
      p <- ggplot(dat, aes(x=variable, y=interacting_pair, colour = means, size=pval_group)) + geom_point() +
        scale_color_gradientn(name='Interaction\nScore', colors=rev(mycol)) +
        coord_flip()+
        mytheme
      print(p)
      dev.off()
    }
  }
  #}
  #return data
  if (return.data) {
    return(dat)
  }else{
    return(p)
  }
}

#' DotPlot modified from Seurat::DotPlot
#' 
#' @export
#' @param object A Seurat object.
#' @param features Character vector. Genes or features to use.
#' @param assay Character. Name of the Seurat assay to use.
#' @param col.min Parameter passed to the underlying implementation.
#' @param col.max Parameter passed to the underlying implementation.
#' @param dot.min Parameter passed to the underlying implementation.
#' @param dot.scale Parameter passed to the underlying implementation.
#' @param color Character vector. Colors for plotting.
#' @param group.by Character. Column name in meta.data defining groups.
#' @param split.by Parameter passed to the underlying implementation.
#' @param scale.by Parameter passed to the underlying implementation.
#' @param scale.min Parameter passed to the underlying implementation.
#' @param scale.max Parameter passed to the underlying implementation.
#' @param size.as.expr Parameter passed to the underlying implementation.
#' @param y.size Parameter passed to the underlying implementation.
#' @param x.size Parameter passed to the underlying implementation.
#' @param x.vjust Parameter passed to the underlying implementation.
#' @param scale Parameter passed to the underlying implementation.
#' @param x.hjust Parameter passed to the underlying implementation.
#' @param x.angle Parameter passed to the underlying implementation.
#' @param legend.color.name Parameter passed to the underlying implementation.
#' @param cols Character vector. Colors for plotting.
DotPlot2 <- function (object, features, assay = NULL, col.min = -2.5, col.max = 2.5, 
                      dot.min = 0, dot.scale = 6, color = scPalette_heatmap_bar(), 
                      group.by = NULL, split.by = NULL, scale.by = "radius", scale.min = NA, 
                      scale.max = NA, 
                      size.as.expr = F, 
                      y.size = 12, x.size = 12, x.vjust = 0.5, 
                      scale = T, x.hjust = 1, x.angle = 90, legend.color.name = "Average\nExpression", 
                      cols = c("lightgrey", "blue")) 
{
  if (!is.null(assay)) {
    DefaultAssay(object = object) <- assay
  }
  scale.func <- switch(EXPR = scale.by, size = scale_size, 
                       radius = scale_radius, stop("'scale.by' must be either 'size' or 'radius'"))
  data.features <- FetchData(object = object, vars = features)
  data.features$id <- if (is.null(x = group.by)) {
    Idents(object = object)
  }
  else {
    object[[group.by, drop = TRUE]]
  }
  if (!is.factor(x = data.features$id)) {
    data.features$id <- factor(x = data.features$id)
  }
  id.levels <- levels(x = data.features$id)
  data.features$id <- as.vector(x = data.features$id)
  if (!is.null(x = split.by)) {
    splits <- object[[split.by, drop = TRUE]]
    if (length(x = unique(x = splits)) > length(x = cols)) {
      stop("Not enought colors for the number of groups")
    }
    cols <- cols[1:length(x = unique(x = splits))]
    names(x = cols) <- unique(x = splits)
    data.features$id <- paste(data.features$id, splits, sep = "_")
    unique.splits <- unique(x = splits)
    id.levels <- paste0(rep(x = id.levels, each = length(x = unique.splits)), 
                        "_", rep(x = unique(x = splits), times = length(x = id.levels)))
  }
  data.plot <- lapply(X = unique(x = data.features$id), FUN = function(ident) {
    data.use <- data.features[data.features$id == ident, 
                              1:(ncol(x = data.features) - 1), drop = FALSE]
    avg.exp <- apply(X = data.use, MARGIN = 2, FUN = function(x) {
      return(mean(x = expm1(x = x)))
    })
    pct.exp <- apply(X = data.use, MARGIN = 2, FUN = PercentAbove, 
                     threshold = 0)
    return(list(avg.exp = avg.exp, pct.exp = pct.exp))
  })
  names(x = data.plot) <- unique(x = data.features$id)
  data.plot <- lapply(X = names(x = data.plot), FUN = function(x) {
    data.use <- as.data.frame(x = data.plot[[x]])
    data.use$features.plot <- rownames(x = data.use)
    data.use$id <- x
    return(data.use)
  })
  data.plot <- do.call(what = "rbind", args = data.plot)
  if (!is.null(x = id.levels)) {
    data.plot$id <- factor(x = data.plot$id, levels = id.levels)
  }
  avg.exp.scaled <- sapply(X = unique(x = data.plot$features.plot), 
                           FUN = function(x) {
                             data.use <- data.plot[data.plot$features.plot == 
                                                     x, "avg.exp"]
                             if (scale) {
                               data.use <- scale(x = data.use)
                               data.use <- MinMax(data = data.use, min = col.min, 
                                                  max = col.max)
                             }
                             else {
                               data.use <- log(x = data.use)
                             }
                             return(data.use)
                           })
  avg.exp.scaled <- as.vector(x = t(x = avg.exp.scaled))
  if (!is.null(x = split.by)) {
    avg.exp.scaled <- as.numeric(x = cut(x = avg.exp.scaled, 
                                         breaks = 20))
  }
  data.plot$avg.exp.scaled <- avg.exp.scaled
  data.plot$features.plot <- factor(x = data.plot$features.plot, 
                                    levels = rev(x = features))
  data.plot$pct.exp[data.plot$pct.exp < dot.min] <- NA
  data.plot$pct.exp <- data.plot$pct.exp * 100
  if (!is.null(x = split.by)) {
    splits.use <- vapply(X = strsplit(x = as.character(x = data.plot$id), 
                                      split = "_"), FUN = "[[", FUN.VALUE = character(length = 1L), 
                         2)
    data.plot$colors <- mapply(FUN = function(color, value) {
      return(colorRampPalette(colors = c("grey", color))(20)[value])
    }, color = cols[splits.use], value = avg.exp.scaled)
  }
  color.by <- ifelse(test = is.null(x = split.by), yes = "avg.exp.scaled", 
                     no = "colors")
  if (!is.na(x = scale.min)) {
    data.plot[data.plot$pct.exp < scale.min, "pct.exp"] <- scale.min
  }
  if (!is.na(x = scale.max)) {
    data.plot[data.plot$pct.exp > scale.max, "pct.exp"] <- scale.max
  }
  if (size.as.expr) {
    size.point <- color.by
    size.legend.title <- "Scaled Expression"
  }else{
    size.point <- "pct.exp"
    size.legend.title <- "Percent Expressed"
  }
  plot <- ggplot(data = data.plot, mapping = aes_string(x = "features.plot", 
                                                        y = "id")) +
    geom_point(mapping = aes_string(size = size.point, color = color.by)) + 
    geom_point(mapping = aes_string(size = size.point), color = "black", pch = 21) +
    scale.func(range = c(0, dot.scale), limits = c(scale.min, scale.max)) + 
    theme(axis.title.x = element_blank(),  axis.title.y = element_blank()) +
    guides(size = guide_legend(title = size.legend.title)) + 
    labs(x = "Features", y = ifelse(test = is.null(x = split.by), 
                                    yes = "Identity", no = "Split Identity")) + cowplot::theme_cowplot()
  plot <- plot + scale_color_gradientn(name = legend.color.name, 
                                       colors = rev(color)) + theme_bw() + xlab("") + ylab("") + 
    theme(axis.text.x = element_text(size = x.size, color = "black", 
                                     vjust = x.vjust, hjust = x.hjust, angle = x.angle), 
          axis.text.y = element_text(size = y.size, color = "black"), 
          panel.grid.major = element_line(size = 0.1, linetype = "dotted", 
                                          colour = "grey"))
  return(plot)
}

#' DotPlot split by gene sets (faceted)
#'
#' Creates a faceted dotplot where genes are grouped by predefined gene sets. The function
#' first extracts expression data using \code{\link[Seurat]{DotPlot}}, then assigns genes
#' to their respective sets and displays them in separate facets for comparison.
#'
#' @param object A Seurat object containing single-cell RNA-seq data.
#' @param genelist A named list of character vectors, where each name is a gene set label
#'   and each element is a vector of gene names belonging to that set.
#' @param color.use A character vector of colors for the gradient fill of average
#'   expression. If \code{NULL} (default), a custom palette based on Purples and RdBu
#'   from \code{RColorBrewer} is used.
#' @param free.width Logical. If \code{TRUE} (default), each facet column is sized
#'   proportionally to the number of genes it contains (\code{facet_grid(space = "free_x")}),
#'   so the horizontal spacing between neighbouring genes is consistent across gene sets.
#'   If \code{FALSE}, all facets have equal width (the legacy \code{facet_wrap} behaviour).
#' @param ... Additional arguments passed to \code{\link[Seurat]{DotPlot}} for customizing
#'   the underlying expression data extraction and initial plot.
#'
#' @return A \code{ggplot} object showing a faceted dotplot with gene sets separated
#'   into individual panels.
#'
#' @examples
#' genelist <- list(
#'   Chemokines = c("CCL5", "CCL2", "CXCL10"),
#'   Cytokines = c("IL2", "IL10", "TNF"),
#'   Checkpoints = c("PD1", "CTLA4", "LAG3")
#' )
#' DotPlot_split(ov_obj, genelist = genelist)
#'
#' @export
DotPlot_split <- function(object, genelist, color.use = NULL, free.width = TRUE, ...) {
  # Extract expression data once; unique() avoids duplicated feature names
  all_genes <- unique(unlist(genelist, use.names = FALSE))
  dot_data <- DotPlot(object, features = all_genes, ...)$data

  # Keep gene order defined by the caller and reverse the identity order
  dot_data$features.plot <- factor(as.character(dot_data$features.plot),
                                   levels = all_genes)
  dot_data$id <- factor(dot_data$id, levels = rev(levels(dot_data$id)))

  # A gene shared by several sets appears once per facet (rbind, not overwrite)
  dot_split <- NULL
  for (set_name in names(genelist)) {
    genes_here <- unique(genelist[[set_name]])
    sub <- dot_data[dot_data$features.plot %in% genes_here, , drop = FALSE]
    if (nrow(sub) == 0) next
    sub$gene_set <- set_name
    dot_split <- rbind(dot_split, sub)
  }
  dot_split$gene_set <- factor(dot_split$gene_set, levels = names(genelist))

  # Report gene sets with no detected genes before building the facets
  n_per_set <- table(dot_split$gene_set)
  empty_sets <- names(genelist)[!names(genelist) %in%
                                names(n_per_set)[n_per_set > 0]]
  if (length(empty_sets) > 0) {
    warning('No detected genes for gene set(s): ',
            paste(empty_sets, collapse = ', '),
            ' - their facet will be empty.', call. = FALSE)
  }

  if (is.null(color.use)) {
    color.use <- c(rev(RColorBrewer::brewer.pal(9, 'Purples'))[2:6],
                   rev(RColorBrewer::brewer.pal(11, 'RdBu'))[6:11])
  }

  # space = "free_x" makes each facet as wide as its number of genes
  facet_layer <- if (isTRUE(free.width)) {
    facet_grid(. ~ gene_set, scales = "free_x", space = "free_x")
  } else {
    facet_wrap(~ gene_set, scales = "free_x", nrow = 1)
  }

  p <- ggplot(dot_split, aes(x = features.plot, y = id,
                             size = pct.exp, color = avg.exp.scaled)) +
    geom_point() +
    scale_color_gradientn(colours = color.use) +
    facet_layer +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          axis.text.y = element_text(size = 12),
          axis.title = element_blank(),
          panel.grid = element_blank()) +
    labs(size = "Percent Expressed", color = "Average Expression")
  return(p)
}
