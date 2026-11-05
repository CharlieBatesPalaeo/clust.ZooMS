#' Display Final Clustering Solutions on of NMDS plots
#' 
#' This function generates a 'non-metric dimensional scaling' (NMDS) plot
#'  showing, non-metrically, the degree of dissimilarity between spectra.
#'  Final Clustering Solutions are shown as a colour axis.
#' 
#' @param matrices An object of class [peakOccuranceMatrix()] or
#'  [peakOccuranceMatrixList()].
#' @param finalSolutions An object of class [finalClusteringSolution()] or
#'  [finalClusteringSolutionList()].
#' @param distanceMetric (OPTIONAL) Character. A distance metric compatible
#'  with [vegan::vegdist()]. Default is "euclidean".
#' @param realClasses (OPTIONAL) An object of class [spectraLabels()] or
#'  [spectraLabelsList()]. Should describe manually determined identifications
#'  (set 'realClass' parameter in [getSpectraLabels()] to TRUE). Defaults to
#'  "unknown".
#' @param title A character string or vector listing the titles for hierarchies
#'  being plotted. Must be of equal length to the number of datasets. Defaults to
#' 'Final Solution' for a single dataset and 'names' slot of the inputted
#'  hierarchiesList object (names of .csv files read by [readPeakMatrices()])
#'  for multiple datasets.
#' @param outputDir (OPTIONAL) A path. specifies where to save PDF versions of plots.
#'  Defaults to NULL (plots are not saved automatically, and must be saved via
#'  your plot window instead).
#' @param pal Character vector of colours used for clusters.
#' 
#' @return NULL (plots are not returned as objects).
#' 
#' @details Final clusters are mapped onto NMDS plots as a colour axis, and
#'  Extra splits are highlighted with 'hollow shapes (one side of the split blue, 
#'  one side of the split red)
#' 
#' @examples
#' \dontrun{
#' plotNMDS(matrices = matrices,
#'                    finalSolutions = finalSolutions)
#' 
#' plotNMDS(matrices = matrices,
#'          finalSolutions = finalSolutions,
#'          distanceMetric = "manhattan",
#'          title = c("dataset1", "dataset2"),
#'          realClasses = spectraLabels)
#' 
#' plotNMDS(matrices = matrices,
#'          finalSolutions = finalSolutions,
#'          outputDir = outputDir)
#' }

#' @importFrom rlang .data
#' @importFrom stats dist
#' @importFrom grDevices dev.off pdf
#' @export
# generic function
plotNMDS <- function(matrices,
                     finalSolutions,
                     distanceMetric = "euclidean",
                     realClasses = "unknown",
                     title = "Final Solution",
                     pal = c("#f3c300", "#875692", "#f38400", "#a1caf1",
                             "#be0032", "#c2b280", "#848482", "#008856",
                             "#e68fac", "#0067a5", "#f99379", "#604e97",
                             "#f6a600", "#b3446c", "#dcd300", "#882d17",
                             "#8db600", "#654522", "#e25822", "#2b3d26"),
                     outputDir = NULL) {
  message(paste("ERROR: 'matrices' and 'finalSolutions'", 
                "must be of class 'peakOccuranceMatrix'/'peakOccuranceMatrixList'",
                "\n",
                "      and 'finalClusteringSolution'/'FinalClusteringSolutionlist'",
                "respectively"))
}

#method for single dataset
#' @rdname plotNMDS
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrix",
                        finalSolutions = "finalClusteringSolution"),
          definition = function(matrices,
                                finalSolutions,
                                distanceMetric,
                                realClasses,
                                title,
                                pal,
                                outputDir) {
    #compute and format
    nmds <- .formatNMDS(matrix = matrices,
                        solution = finalSolutions,
                        distanceMetric = distanceMetric,
                        realClasses = realClasses)
    #plot
    .plotNMDS(nmdsData = nmds,
              title = title,
              pal = pal,
              outputDir = outputDir)
})

#method for multiple datasets
#' @rdname plotNMDS
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrixList",
                        finalSolutions = "finalClusteringSolutionList"),
          definition = function(matrices,
                                finalSolutions,
                                distanceMetric,
                                realClasses,
                                title,
                                pal,
                                outputDir) {
    #format titles
    if (all(title == "Final Solution")) {
        title = matrices@names
    }
    #error if invalid title input
    if (length(title) != length(matrices@matrices)) {
        stop(paste("ERROR: incorrect number of",
                      "names specified"))
    }
    #for all datasets
    for (i in seq_along(matrices@matrices)) {
        #if real classes specified
        if (class(realClasses) != "character") {
            plotNMDS(matrices = matrices@matrices[[i]],
                 finalSolutions = finalSolutions@solutions[[i]],
                 distanceMetric = distanceMetric,
                 realClasses = realClasses@data[[i]],
                 pal = pal,
                 outputDir = outputDir,
                 title = title[[i]])
        #if not
        } else {
            plotNMDS(matrices = matrices@matrices[[i]],
                    finalSolutions = finalSolutions@solutions[[i]],
                    distanceMetric = distanceMetric,
                    pal = pal,
                    outputDir = outputDir,
                    title = title[[i]]) 
        }     
    }
})

#subfunction for computing and formatting ndms data
.formatNMDS <- function(matrix,
                        solution,
                        distanceMetric,
                        realClasses) {
    #convert matrix to numeric
    m <- matrix[,2:(ncol(matrix)-1)]
    m <- matrix(as.numeric(m), ncol = ncol(m))
    #set seed for reproducibility
    set.seed(123)
    #perform nmds
    #nmds <- metaMDS(m,
    #                distance = distanceMetric,
    #                trymax = 200)
    #nmds <- cmdscale(dist(m, method = distanceMetric),
    #                  k = 2)
    dist <- dist(m,
                 method = distanceMetric)
    nmds <- smacof::smacofSym(dist,
                              type = "ordinal",
                              ndim = 2,
                              verbose = FALSE)
    nmds <- nmds$conf
    #format for plotting
    nmds <- data.frame(Sample = matrix[,1],
                       #scores(nmds)$sites,
                       NMDS1 = nmds[,1],
                       NMDS2 = nmds[,2],
                       Cluster = as.character(solution@solution),
                       Class = realClasses)
    #add columns for extra splits
    for (i in seq_along(solution@extraSplits)) {
        nmds <- cbind(nmds,
                      solution@extraSplits[[i]])
        colnames(nmds)[ncol(nmds)] <- paste0("split",
                                             i)
    }
    #return dataframe
    return(nmds)
}

#subfunction for plotting
.plotNMDS <- function(nmdsData,
                      title,
                      pal,
                      outputDir) {
    #colour mapping
    #pal <- c("#f3c300", "#875692", "#f38400", "#a1caf1",
    #         "#be0032", "#c2b280", "#848482", "#008856",
    #         "#e68fac", "#0067a5", "#f99379", "#604e97",
    #         "#f6a600", "#b3446c", "#dcd300", "#882d17",
    #         "#8db600", "#654522", "#e25822", "#2b3d26")
    colNum <- max(as.numeric(nmdsData$Cluster))
    #initialize pdf if required
    if (is.null(outputDir) == FALSE) {
        pdf(file = paste0(outputDir,
                          "/",
                          title,
                          ".pdf"),
                   height = 10,
                   width = 10)
    }
    #initialise plot
    p <- ggplot2::ggplot(data = nmdsData,
                         ggplot2::aes(x = .data$NMDS1,
                                      y = .data$NMDS2,
                                      colour = .data$Cluster,
                                      fill = .data$Cluster))
    #add points
    p <- p + ggplot2::geom_point(ggplot2::aes(shape = .data$Class)) +
             ggplot2::scale_shape_manual(values = seq_along(unique(nmdsData$Class)))
    #add cluster elipses
    p <- p + ggplot2::stat_ellipse(geom = "polygon", alpha = 0.4)
    #add elipses for extra splits
    shapes <- c(0,1,2,5,6,7,9,10,11,12,13,14)
    for (i in seq_along(nmdsData)[seq_along(nmdsData) > 5]) {
        p <- p + ggplot2::geom_point(data = nmdsData[nmdsData[,i] == 1,],
                            colour = "red",
                            shape = shapes[[i-5]],
                            size = 5,
                            show.legend = FALSE) +
                ggplot2::geom_point(data = nmdsData[nmdsData[,i] == 2,],
                            colour = "blue",
                            shape = shapes[[i-5]],
                            size = 5,
                            show.legend = FALSE)
    }
    #add formatting arguments
    p <- p + ggplot2::theme_classic() +
             ggplot2::ggtitle(title) +
             ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5,
                                                               size = 14)) +
             ggplot2::scale_colour_manual(values = pal[1:colNum]) +
             ggplot2::scale_fill_manual(values = pal[1:colNum])
    plot(p)
    #save pdf if required
    if (is.null(outputDir) == FALSE) {
        dev.off()
    }
}
