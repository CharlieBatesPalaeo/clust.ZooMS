##################################################################################################
##########             SCRIPT FOR AGGLOMERATIVE CLUSTERING OF ZOOMS SPECTRA             ##########
########## Uses matrices recording the peaks present in each spectra within the dataset ##########
##########                (rows = spectra, columns = peak m/z values)                   ##########
##########                                                                              ##########
##########                               REQUIRED FOLDERS                               ##########
##########                                  CLUSTERING                                  ##########
########## matrixDir - directory to folder containing ONLY matrices you wish to process ##########
##########             (script work for any number of matrices)                         ##########
########## solutionDir - directory to folder you wish to store clustering results in    ##########
##########               (leave this empty, the script will create any necessary        ##########
##########               sub-folders)                                                   ##########
##########                                                                              ##########
##########                              EXTERNAL VALIDATION                             ##########
########## additionalTaxaDir - directory to folder containing .csv files describing any ##########
##########                     higher-level taxa in your datasets (one column per       ##########
##########                     additional taxa). If you datasets require different      ##########
##########                     files, these should be named in the same format as their ##########
##########                     corresponding matrices so that they are loaded in the    ##########
##########                     correct order                                            ##########
########## ValidationDir -  directory to folder you wish to store the results of        ##########
##########                  external validation                                         ##########
##########                                                                              ##########
##########                                 INSTRUCTIONS                                 ##########
########## 1) Highlight and run (CTRL + Enter) lines 30 to 1248 (marked by line of #'s) ##########
########## 2) Run the main section of the script ('RUNNING CODE' section starting on    ##########
##########    line 1251) sequentially                                                   ##########
##################################################################################################

######################################################
##### Function for Installing Packages if Needed #####
######################################################
prepare_packages <- function(package_list) {
  #For all listed packages#
  lapply(package_list,
         function(x) {
    #install package if not already installed#
    if (x %in% rownames(installed.packages()) == FALSE) {
      install.packages(x)
    }
    #load package#
    library(x,
            character.only = TRUE)
  })
}

#################################
#####     RUNNING CODE      #####
##### Installs and Loads in #####
#####   Required Packages   #####
#################################
package_list <- c("tidyverse",
                  "dplyr",
                  "httpgd",
                  "clusterSim",
                  "ggpmisc",
                  "dendextend",
                  "vegan",
                  "BBmisc",
                  "rcartocolor",
                  "rstudioapi")
prepare_packages(package_list = package_list)

######################################################
##### Custom Functions, Methods, and Classes for #####
#####          Agglomerative Clustering          #####
######################################################

###############
### Classes ###
###############

##peakOccuranceMatrix - contains one matrix recording peak occurances
#                     - output of 'readPeakMatrices'
#                     - input for 'hierarchicalClustering', 'getRealClasses',
#                       'plotNMDS', 'saveMatricesWithClusters', and
#                       'externalValidation'
peakOccuranceMatrix <- setClass("peakOccuranceMatrix",
                                 contains = "data.frame")

##peakOccuranceMatrixList - contains a list of 'peakOccuranceMatrix' objects
#                         - output of 'readPeakMatrices'
#                         - input for 'hierarchicalClustering', 'getRealClasses',
#                           'plotNMDS', 'saveMatricesWithClusters', and
#                           'externalValidation'

##hierarchy - contains a hclust object ($hclust) and its associated distance
#             matrix ($distances)
#           - output of 'hierarchicalClustering'
#           - input for 'cutTreePerK', 'silWidthsPerK', 'plotHierarchy'

##hierarchyList - contains a list of 'hierarchy' objects
#               - output of 'hierarchicalClustering'
#               - input for 'cutTreePerK' and 'silWidthsPerK', 'plotHierarchy'

##treeCuts - contains all possible clustering solutions for a given hierarchy
#          - output of 'cutTreePerK'
#          - input for 'silWidthsPerK' abd 'filterK'

##treeCutsList - contains list of 'treeCuts' objects
#              - output of 'cutTreePerK'
#              - input for 'silWidthsPerK' and filterK

##silWidths - contains silhouette widths (class 'silhouette') for every
#             clustering solution for a given hierarchy
#           - output of 'silWidthsPerK'
#           - input for 'filterK' and 'plotNDMS'

##silWidthsList - contains list of 'silWidths' objects
#               - output of 'silWidthsPerK'
#               - input for 'filterK' and 'plotNDMS'

##selectedSolutions - contains clustering solutions identified as the best 
#                     by internal validation (highest average silhouette width)
#                   - output of 'filterK'
#                   - input for 'plotHierachies', 'plotNMDS',
#                    'saveMatricesWithClusters', and 'externalValidation'

##selectedSolutionsList - contains list of 'selectedSolutions' objects)
#                       - output of 'filterK'
#                       - input for 'plotHierachies', 'plotNMDS',
#                         'saveMatrcicesWithClusters', and 'externalValidation'

##matricesWithSolutions - contains matrices with clustering solution in the
#                         'Class' column for each selected clustering solution
#                       - output of 'saveMatricesWithClusters'
#                       - input for 'saveClusteredMZXML'

##matricesWithSolutionsList - contains a list of 'matricesWithSolutions' objects
#                           - output of 'saveMatricesWithClusters'
#                           - input for 'saveClusteredMZXML'

##higherLevelTaxa - contains a nested list describing the higher-level
#                   taxa present in a dataset
#                 - output of 'getHigherLevelTaxa'
#                 - optional input for 'externalValidation' 

##higherLevelTaxaList - contains a list of 'higherLevelTaxa' objects
#                       present in a dataset
#                     - output of 'getHigherLevelTaxa'  
#                     - optional input for 'externalValidation'

##externalValidation - contains a dataframe recording the best-match Jaccard's
#                      distances between identified clusters and pre-identified
#                      classes
#                    - output of 'externalValidation'
#                    - input for 'saveValidation'
externalValidationDF <- setClass("externalValidationDF",
                                 contains = "data.frame")

##externalValidationDFList - contains a list of 'externalValidation' objects
#                          - output of 'externalValidation'
#                          - input for 'saveValidation'

#######################################################
### Functions and Methods for For Clustering Spetra ###
#######################################################

########################################################
##                 'readPeakMatrices'                 ##
## Loads matrices (must be .csv files) from a folder, ##
##       recording names if there are multiple        ##
########################################################

readPeakMatrices <- function(matrixDir,
                             outputName) {
  setwd(matrixDir)
  #get list of .csv files in folder#
  matrixPaths <- list.files(pattern = ".csv",
                            full.names = FALSE)
  #read#
  matrixList <- lapply(matrixPaths,
                       function(x) {
    matrix <- read.csv(x)
    #save as class 'peakOccuranceMatrix'#
    matrix <- peakOccuranceMatrix(matrix)
  })
  #check for multiple matrices#
  if (length(matrixList) > 1) {
    #if multiple matrices, save as class 'peakOccurancMatrixlist'#
    matrixList <- structure(matrixList,
                            class = "peakOccuranceMatrixList")
    #Save with names of .csv files#
    names(matrixList) <- matrixPaths 
    assign(outputName,
           matrixList,
           parent.frame())
  } else {
    #if not, save as class 'PeakOccuranceMatrix'#
    assign(outputName,
          matrixList[[1]],
          envir = parent.frame())
  }
}

########################################################################
##                      'hierarchicalClustering'                      ##
## Performs agglomerative hierarchical clustering with given distance ##
##                    metric and clustering method                    ##
########################################################################

#generic function#
hierarchialClustering <- function(matrices,
                                  distanceMetric,
                                  clusteringMethod,
                                  outputName) {
  message(paste("ERROR: 'matrix' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset#
setMethod("hierarchialClustering",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                distanceMetric,
                                clusteringMethod,
                                outputName) {
  #compute distance matrix#
  distances <- dist(matrices[,2:(ncol(matrices)-1)],
                    method = distanceMetric)
  #generate hierarchy#
  hierarchy <- hclust(distances,
                      method = clusteringMethod)
  #save as class 'hierarchy'#
  hierarchy <- structure(list(tree = hierarchy, distances = distances),
                         class = "hierarchy")
  assign(outputName,
         hierarchy,
         envir = parent.frame())
})

#method for multiple datasets#
setMethod("hierarchialClustering",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices,
                                distanceMetric,
                                clusteringMethod,
                                outputName) {
  #list to fill#
  hierachyList <- c()
  #apply to all matrices#
  for(i in seq_along(matrices)) {
    #perform clustering and append to list#
    hierarchialClustering(matrices = matrices[[i]],
                          distanceMetric = distanceMetric,
                          clusteringMethod = clusteringMethod,
                          outputName)
    hierachyList[[i]] <- get(outputName)
  }
  #save as class 'hierarchyList' with names of original .csv files#
  names(hierachyList) <- names(matrices)
  hierachyList <- structure(hierachyList,
                            class = "hierarchyList")
  assign(outputName,
         hierachyList,
         envir = parent.frame())
})

##################################################################################
##                                'cutTreePerK'                                 ##
## Cuts hierarchies to obtain clustering solutions for all possible values of K ##
##################################################################################

#generic function#
cutTreePerK <- function(hierarchies,
                        outputName) {
  message("ERROR: 'hierarchies' must be of class 'hclust' or 'hclustList'")
}

#method for single dataset#
setMethod("cutTreePerK",
          signature = c(hierarchies = "hierarchy"),
          definition = function(hierarchies,
                                outputName) {
  #for all possible values of K#
  maxK <- max(hierarchies$tree$order)
  cuts <- lapply(1:maxK,
                 function(x) {
    #cut tree (get cluster each spectra belongs too)#
    cut <- cutree(tree = hierarchies$tree,
                  k = x)
  })
  #save as class 'treeCuts' with K as names#
  names(cuts) <- 1:maxK
  cuts <- structure(cuts,
                    class = "treeCuts")
  assign(outputName,
         cuts,
         envir = parent.frame())
})

#method for multiple datasets#
setMethod("cutTreePerK",
          signature = c(hierarchies = "hierarchyList"),
          definition = function(hierarchies,
                       outputName) {
  #list to fill#
  cutList <- c()
  #for all hierachies in list#
  for (i in seq_along(hierarchies)) {
    #get all clustering solutions and append to list#
    cutTreePerK(hierarchies = hierarchies[[i]],
                outputName = outputName)
    cutList[[i]] <- get(outputName)
  }
  #save as class 'treeCutsList' with names of original .csv files#
  names(cutList) <- names(hierarchies)
  cutList <- structure(cutList,
                       class = "treeCutsList")
  assign(outputName,
         cutList,
         envir = parent.frame())
})

###########################################################
##                    'silWidthsPerK'                    ##
## Calculates silhouette widths all clustering solutions ##
###########################################################

#generic function#
silWidthsPerK <- function(treeCuts,
                          hierarchies,
                          outputName) {
  message(paste("ERROR: 'cuts' and 'hierarchies' must be of class 'hierarchy'/'hierarchyList'", 
          "and 'treeCuts'/'treeCutsList' respectively"))
}

#method for single dataset#
setMethod("silWidthsPerK",
          signature = c(treeCuts = "treeCuts",
                        hierarchies = "hierarchy"),
          definition = function(treeCuts,
                                hierarchies,
                                outputName) {
  #apply to all levels of K#
  silWidthsAll <- lapply(treeCuts,
                         function(x) {
    #get silhouette widths#
    silWidthsPerK <- silhouette(x,
                                hierarchies$distances)
  })
  #save as class 'silWidths' with K as names#
  names(silWidthsAll) <- names(treeCuts)
  silWidthsAll <- structure(silWidthsAll,
                            class = "silWidths")
  assign(outputName,
         silWidthsAll,
         envir = parent.frame())
})

#method for multipe datasets#
setMethod("silWidthsPerK",
          signature = c(treeCuts = "treeCutsList",
                        hierarchies = "hierarchyList"),
          definition = function(treeCuts,
                                hierarchies,
                                outputName) {
  #list to fill#
  silWidthsList <- c()
  #apply to all datasets#
  for (i in seq_along(treeCuts))   {
    #get silhouette widths and append to list#
    silWidths <- silWidthsPerK(treeCuts = treeCuts[[i]],
                               hierarchies = hierarchies[[i]],
                               outputName = outputName)
    silWidthsList[[i]] <- get(outputName)
  }
  #save as class 'silWidthsList' with names of original .csv files#
  names(silWidthsList) <- names(treeCuts)
  silWidthsList <- structure(silWidthsList,
                             class = "silWidthsList")
  assign(outputName,
         silWidthsList,
         envir = parent.frame())
})

#####################################################################
##                            'filterK'                            ##
##            Identifies optimal clustering solution(s)            ##
## 1) clustering solutions are ordered by average silhouette width ##
## 2) first 'substantial' drop in average silhouette width (larger ##
##    than those in a range of 2 either side) is considered the    ##
##    cut-off                                                      ##
## 3) clustering solutions above that drop-off are taken forwards  ##
#####################################################################

#sub-function for finding identifying cut-off#
.findCutOff <- function(diffs) {
  #get 'substantial drops'#
  peaks <- find_peaks(diffs,
                      span = 5)
  #return first cut off (-2 due to added 0's at start of 'diffs')
  cutOff <- which(peaks == TRUE)[1]-2
  #save as 'cutOff'#
  assign("cutOff",
         cutOff,
         envir = parent.frame())
}

#sub-function for auto-selecting clustering solutions#
.autoselectK <- function(meanSilWidths) {
  #order mean silhouette widths#
  meansOrdered <- meanSilWidths[order(meanSilWidths,
                                decreasing = TRUE)]
  #calculate differences#
  diffs <- abs(diff(x = meansOrdered,
                    lag = 1,
                    differences = 1))
  #append 0 to start of vector twice so that first difference can be identified as cut-off#
  diffs <- append(diffs,
                  rep(0, 2),
                  after = 0)
  #locate cut-off#
  .findCutOff(diffs = diffs)
  #return index of best n (= cutOff) clustering solutions in meanSilWidths#
  selection <- match(meansOrdered[1:cutOff],
                     meanSilWidths)
  assign("selection",
          selection,
          envir = parent.frame())
}

#sub-function for visualising selection#
.plotMeanSilWidths <- function(meanSilWidthsDf) {
  #colour mapping#
  pal <- c('OPTIMAL' = 'red',
           'SELECTED'= "#56B4E9",
           'UNSELECTED'='grey')
  #plot#
  plot(ggplot(data = meanSilWidthsDf,
              aes(x = K,
                  y = MeanSilWidth,
                  colour = Selection)) +
       geom_path(aes(group = 1, colour = "grey")) +
       geom_point() +
       theme_classic() +
       scale_colour_manual(values = pal))
}

#generic function#
filterK <- function(silWidths,
                    treeCuts,
                    outputName) {
  message(paste("ERROR: 'silWidths' and 'treeCuts' must be of class 'silWidths'/",
                "'silWidthsList' and 'treeCuts'/'treeCutsList' respectively"))
}

#method for sngle dataset
setMethod("filterK",
          signature = c(silWidths = "silWidths",
                        treeCuts = "treeCuts"),
          definition = function(silWidths,
                                treeCuts,
                                outputName) { 
  #get mean sil widths for clustering solutions#
  meanSilWidths <- sapply(silWidths,
                          function(x) {
    #check for NA (1st and last cuts)#
    if (length(x) == 1) {
      #0 if so#
      return(0)
    } else {
      #mean silhouette width if not#
      return(mean(x[,3]))
    }
  })
  #get K selection#
  .autoselectK(meanSilWidths = meanSilWidths)
  #df for plotting#
  meanSilWidthsDF <- data.frame(K = factor(names(silWidths),
                                           levels = as.numeric(names(silWidths))),
                                MeanSilWidth = meanSilWidths,
                                Selection = "UNSELECTED")
  #label selected and optimal clustering solutions#
  meanSilWidthsDF[selection,3] <- "SELECTED"
  meanSilWidthsDF[meanSilWidthsDF$MeanSilWidth == 
                  max(meanSilWidthsDF$MeanSilWidth),3] <- 'OPTIMAL'
  #plot#
  .plotMeanSilWidths(meanSilWidthsDf = meanSilWidthsDF)
  #save selected treeCuts as class 'selectedTreeCuts'#
  selection <- structure(treeCuts[selection],
                         class = "selectedSolutions")
  assign(outputName,
         selection,
         envir = parent.frame())
})

#method for multiple datasets#
setMethod("filterK",
          signature = c(silWidths = "silWidthsList",
                        treeCuts = "treeCutsList"),
          definition = function(silWidths,
                                treeCuts,
                                outputName) {
  #list to fill#
  selectionList <- c()
  #apply to all datasets#
  for (i in seq_along(silWidths)) {
    #get K selection and append to list#
    filterK(silWidths = silWidths[[i]],
            treeCuts = treeCuts[[i]],
            outputName = outputName)
    selectionList[[i]] <- get(outputName)
  }
  #save as class 'selectedTreeCutsList' with names of original .csv files#
  names(selectionList) <- names(silWidths)
  selectionList <- structure(selectionList,
                             class = "selectedSolutionsList")
  assign(outputName,
         selectionList,
         envir = parent.frame())
})
##########################################################################
##                           'getRealClasses'                           ##
## Extracts classes from $Class column of 'peakOccuranceMatrix' objects ##
##########################################################################

#generic function#
getRealClasses <- function(matrices,
                           outputName) {
  message(paste("ERROR: 'matrices' must be of class 'peakOccuranceMatrix'",
                "or 'peakOccuranceMatrixList'"))
}

#method for single dataset#
setMethod("getRealClasses",
          signature = c(matrices = "peakOccuranceMatrix"),
          definition = function(matrices,
                                outputName) {
  #get real classes#
  assign(outputName, matrices$Class, envir = parent.frame())
})

#method for multiple datasets#
setMethod("getRealClasses",
          signature = c(matrices = "peakOccuranceMatrixList"),
          definition = function(matrices,
                                outputName) {
  #list to fill#
  realClassList <- c()
  #apply to all matrices#
  for (i in seq_along(matrices)) {
    getRealClasses(matrices = matrices[[i]],
                   outputName = outputName)
    realClassList[[i]] <- get(outputName)
  }
  #save with names of original .csv files#
  names(realClassList) <- names(matrices)
  assign(outputName,
         realClassList,
         envir = parent.frame())
})

##################################################################
##                      'plotHierarchies'                       ##
## Plots hierarchies with clustering solutions as a colour axis ##
##     (Options for adding class labels and custom titles)      ##
##################################################################

#plotting function#
.plotHierarchy <- function(hierarchy,
                           solution,
                           title,
                           ...) {
  #get additional arguments#
  addArgs <- list(...)
  #convert to dendrogram#
  dend <- as.dendrogram(hierarchy)
  #colour mapping#
  dend <- color_branches(dend,
                         clusters = solution[order.dendrogram(dend)],
                         col = carto_pal(max(solution),"Safe"))
  #add real class labels#
  if ("realClasses" %in% names(addArgs) == TRUE) {
    labels(dend) <- addArgs$realClasses[order.dendrogram(dend)]
  }
  #label size#
  labels_cex(dend) <- 0.5
  #plot#
  par(mar = c(5,5,5,15))
  dend %>% plot(horiz = TRUE,
                main = title,
                cex.main = 2)
}

#generic function#
plotHierarchies <- function(hierarchies,
                            selectedSolutions,
                            ...) {
  message(paste("ERROR: 'hierarchies' and 'selectedSolutions' must be of class 'hierarchy'/",
                "\n",
                "      'hierarchyList' and 'selectedSolutions'/'selectedSolutionsList'", 
                "respectively"))
}

#method for single dataset#
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchy",
                        selectedSolutions = "selectedSolutions"),
          definition = function(hierarchies, selectedSolutions, ...) {
  #get additional arguments#
  addArgs <- list(...)
  #apply to all selected clustering solutions#
  for (i in seq_along(selectedSolutions)) {
    #format title#
    if ("hierarchyTitle" %in% names(addArgs) == TRUE) { 
      #add given title if inputted# 
      main <- paste0(addArgs$hierarchyTitle,
                     ": K = ",
                     names(selectedSolutions)[[i]])
    } else { 
      #default otherwise#
      main <- paste0("K = ",
                     names(selectedSolutions)[[i]])
    }
    #plot#
    .plotHierarchy(hierarchy = hierarchies$tree,
                   solution = selectedSolutions[[i]],
                   title = main,
                   ...)
  }
})

#method for multiple datasets#
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchyList",
                        selectedSolutions = "selectedSolutionsList"),
          definition = function(hierarchies,
                                selectedSolutions, ...) {
  #get additional arguments#
  addArgs <- list(...)
  #apply to list#
  for (i in seq_along(selectedSolutions)) {
    #format title#
    if ("hierarchyTitle" %in% names(addArgs) == TRUE) {
      #given title in inputted#
      main <- addArgs$hierarchyTitle[[i]]
    } else {
      #name of original .csv file otherwise#
      main <- names(selectedSolutions)[[i]]
    }
    #plot#
    if ("realClasses" %in% names(addArgs) == TRUE) {
      #with class labels#
      plotHierarchies(hierarchies = hierarchies[[i]],
                      selectedSolutions = selectedSolutions[[i]],
                      hierarchyTitle = main,
                      realClasses = addArgs$realClasses[[i]])
    } else {
      #without#
      plotHierarchies(hierarchies = hierarchies[[i]],
                      selectedSolutions = selectedSolutions[[i]],
                      hierarchyTitle = main)
    }
  }
})

#######################################################################################
##                                     'plotNMDS'                                    ##
## Plots NMDS plots with cluster as a colour axis and silhouete score as a size axis ##
##                (Options for adding class labels and custom titles)                ##
#######################################################################################

#sub-function for formatting data#
.formatNMDS <- function(matrix,
                        solutions,
                        distanceMetric,
                        silWidths,
                        ...) {
  #get additional arguments#
  addArgs <- list(...)
  #perform NMDS#
  set.seed(123)
  nmds <- metaMDS(matrix[,2:(ncol(matrix)-1)],
                  distance = distanceMetric,
                  trymax = 200)
  #for all solutions#
  nmdsAll <- lapply(seq_along(solutions), function(x) {
    #format for plotting#
    nmds <- data.frame(Sample = matrix[,1],
                       scores(nmds)$sites,
                       Cluster = as.character(solutions[[x]]),
                       SilWidth = silWidths[[x]][,3])
    #add Real Classes if inputted#
    if ("realClasses" %in% names(addArgs) == TRUE) {
      nmds <- cbind(nmds,
                    Class = addArgs$realClasses)
    }
    #return dataframe#
    return(nmds)
  })
  #return dataframe(s)#
  return(nmdsAll)
}

#sub-function for plotting NMDS data#
.plotNMDS <- function(nmdsData,
                      title,
                      ...) {
  #get additional arguments#
  addArgs <- list(...)
  #colour mapping#
  colNum <- max(as.numeric(nmdsData$Cluster))
  #initialise plot#
  p <- ggplot(data = nmdsData,
              aes(x = NMDS1,
                  y = NMDS2,
                  colour = Cluster,
                  fill = Cluster))
  #check for realClasses#
  if ("realClasses" %in% names(addArgs) == TRUE) {
    #arguments for including classes
    p <- p + geom_point(aes(shape = Class),
                            size = normalize(nmdsData$SilWidth,
                                            method = "range",
                                            range = c(1.5,4.5))) +
             scale_shape_manual(values = c(1:length(unique(nmdsData$Class))))
  } else {
    #arguments if classes are excluded
    p <- p + geom_point(size = normalize(nmdsData$SilWidth,
                                        method = "range",
                                        range = c(1.5,4.5)))
  }
  #rest of plot arguments#
  p <- p + theme_classic() +
           ggtitle(title) +
           theme(plot.title = element_text(hjust = 0.5,
                                           size = 14)) +
           scale_colour_manual(values = carto_pal(colNum,"Safe")) +
           scale_fill_manual(values = carto_pal(colNum,"Safe")) +
           stat_ellipse(geom = 'polygon', alpha = 0.4) 
  #plot#
  plot(p)
}

#generic function#
plotNMDS <- function(matrices,
                     selectedSolutions,
                     silWidths,
                     distanceMetric,
                     ...) {
  message(paste("ERROR: 'matrices', 'selectedSolutions', and 'silWidths'", 
                "must be of class 'peakOccuranceMatrix'/'peakOccuranceMatrixList',",
                "\n",
                "      'selectedSolutions'/'selectedSolutionsList', and",
                "'silWidths'/'silWidthsList' respectively"))
}

#method for single dataset#
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrix",
                        selectedSolutions = "selectedSolutions",
                        silWidths = "silWidths"),
          definition = function(matrices,
                                selectedSolutions,
                                silWidths,
                                distanceMetric,
                                ...) {
  #get additional arguments#
  addArgs <- list(...)
  #format data for NMDS#
  nmdsData <- .formatNMDS(matrix = matrices,
                          solutions = selectedSolutions,
                          silWidths = silWidths[as.numeric(names(selectedSolutions))],
                          distanceMetric = distanceMetric,
                          ...)
  #apply to all selected clustering solutions#
  for (i in seq_along(nmdsData)) {
    #format title#
    if ("nmdsTitle" %in% names(addArgs) == TRUE) {
      #if specified title
      main <- paste0(addArgs$nmdsTitle,
                     ": K = ",
                     names(selectedSolutions)[[i]])
    } else {
      #default otherwise
      main <- paste0("K = ",
                     names(selectedSolutions)[[i]])
    }
    .plotNMDS(nmdsData = nmdsData[[i]],
              title = main,
              ...)
  }
})

#method for multiple datasets#
setMethod("plotNMDS",
          signature = c(matrices = "peakOccuranceMatrixList",
                        selectedSolutions = "selectedSolutionsList",
                        silWidths = "silWidthsList"),
          definition = function(matrices,
                                selectedSolutions,
                                silWidths,
                                distanceMetric,
                                ...) {
  #get additional arguments#                                
  addArgs <- list(...)
  #apply to list#
  for (i in seq_along(selectedSolutions)) {
    #format title#
    if ("nmdsTitle" %in% names(addArgs) == TRUE) {
      #given title in inputted#
      main <- addArgs$nmdsTitle[[i]]
    } else {
      #name of original .csv file otherwise#
      main <- names(selectedSolutions)[[i]]
    }
    #plot#
    if ("realClasses" %in% names(addArgs) == TRUE) {
      #with class labels#
      plotNMDS(matrices = matrices[[i]],
               selectedSolutions = selectedSolutions[[i]],
               silWidths = silWidths[[i]],
               distanceMetric = distanceMetric,
               nmdsTitle = main,
               realClasses = addArgs$realClasses[[i]])
    } else {
      #without#
      plotNMDS(matrices = matrices[[i]],
               selectedSolutions = selectedSolutions[[i]],
               silWidths = silWidths[[i]],
               distanceMetric = distanceMetric,
               nmdsTitle = main)
    }
  }
})

#######################################################################################
##                             'saveMatricesWithClusters'                            ##
## Saves peakOccuranceMatrix objects with clustering solutions in the 'Class' column ##
#######################################################################################

#generic function#
saveMatricesWithClusters <- function(matrices,
                                     selectedSolutions,
                                     solutionDir, 
                                     outputName) {
  message(paste("ERROR: 'matrices' and 'selectedSolutions' must be of class", 
                "'peakOccuranceMatrix'/'peakOccuranceMatrixList' and",
                "\n",
                "      'selectedSolutions'/'selectedSolutionsList' respectively"))
}

#method for single dataset#
setMethod("saveMatricesWithClusters",
          signature = c(matrices = "peakOccuranceMatrix",
                        selectedSolutions = "selectedSolutions"),
          definition = function(matrices,
                                selectedSolutions,
                                solutionDir,
                                outputName) {
  #list to fill#
  matricesList <- c()
  #apply to all clustering solutions#
  for (i in seq_along(selectedSolutions)) {
    #add clustering solution to matrix#
    matrices$Class <- selectedSolutions[[i]]
    #save with K as name#
    setwd(solutionDir)
    write.csv(x = matrices,
              file = paste0("K_",
                            names(selectedSolutions)[[i]],
                            ".csv"),
              row.names = FALSE)
    #add to list#
    matricesList[[i]] <- matrices
  }
  #save matrix list to parent environmet as class 'matricesWithSolutions' with K as names#
  names(matricesList) <- names(selectedSolutions)
  matricesList <- structure(matricesList,
                            class = "matricesWithSolutions")
  assign(outputName,
         matricesList,
         envir = parent.frame())
})

#method for multiple datasets#
setMethod("saveMatricesWithClusters",
          signature = c(matrices = "peakOccuranceMatrixList",
                        selectedSolutions = "selectedSolutionsList"),
          definition = function(matrices,
                                selectedSolutions,
                                solutionDir,
                                outputName) {
  #list to fill#
  matricesList <- c()
  #apply to all datasets#
  for (i in seq_along(selectedSolutions)) {
    #create folder for dataset#
    datasetDir <- file.path(solutionDir,
                            names(selectedSolutions)[[i]])
    dir.create(datasetDir,
               showWarnings = FALSE)
    #save matrices#
    saveMatricesWithClusters(matrices = matrices[[i]],
                             selectedSolutions = selectedSolutions[[i]],
                             solutionDir = datasetDir,
                             outputName = outputName)
    #append matrices to list#
    matricesList[[i]] <- get(outputName)
  }
  #save as class 'matricesWithSolutionsList' with names of original .csv files#
  names(matricesList) <- names(selectedSolutions)
  matricesList <- structure(matricesList,
                            class = "matricesWithSolutionsList")
  assign(outputName, 
         matricesList,
         envir = parent.frame())
})

##############################################################
##                   'saveClusteredMZXML'                   ##
## Saves mxXML files in folders for each identified cluster ##
##############################################################

#sub-function for separating samples by cluster#
.isolateClusters <- function(matrixWithClusters,
                             K) {
  #lists to fill#
  clusters <- c()
  names <- c()
  #for all clusters#
  for (i in seq_along(unique(matrixWithClusters$Class))) {
    #get name (K_clusterNumber)#
    names[[i]] <-  paste0(K,
                         "_",
                         unique(matrixWithClusters$Class)[[i]])
    #subset matrix and append to list#
    clusters[[i]] <- matrixWithClusters[matrixWithClusters$Class == i,]
  }
  #set names#
  names(clusters) <- names
  #return clusters#
  return(clusters)
}

#sub-function for creating a cluster's folder and copying spectra into it#
.saveClusteredMZXML <- function(clusterMatrix,
                                folderName,
                                solutionDir) {
  #create folder#
  clusterDir <- file.path(solutionDir,
                          folderName)
  dir.create(clusterDir,
             showWarnings = FALSE)
  #copy mzXML files into folder#
  sapply(clusterMatrix[,1],
         function(x) {
    file.copy(from = x,
              to = clusterDir,
              overwrite = TRUE)
  })
}

#generic function#
saveClusteredMZXML <- function(matricesWithClusters,
                               solutionDir) {
  message(paste("ERROR: 'matricesWithClusters' must be of class 'matricesWithSolutions'",
                "or 'matricesWithSolutionsList'"))
} 

#method for single dataset#
setMethod("saveClusteredMZXML",
          signature = c(matricesWithClusters = "matricesWithSolutions"),
          definition = function(matricesWithClusters,
                                solutionDir) {
  #list to fill#
  clustersAll <- c()
  #for all clustering solutions#
  for (i in seq_along(matricesWithClusters)) {
    #isolate clusters#
    clusters <- .isolateClusters(matrixWithClusters = matricesWithClusters[[i]],
                                 K = names(matricesWithClusters)[[i]])
    #append to list#
    clustersAll <- c(clustersAll,
                     clusters)
  }
  #remove duplicates#
  clustersAll <- clustersAll[!duplicated(clustersAll)]
  #save clusters#
  for (i in seq_along(clustersAll)) {
    .saveClusteredMZXML(clusterMatrix = clustersAll[[i]],
                        folderName = names(clustersAll)[[i]],
                        solutionDir = solutionDir)
  }
})

#method for multiple datasets#
setMethod("saveClusteredMZXML",
          signature = c(matricesWithClusters = 'matricesWithSolutionsList'),
          definition = function(matricesWithClusters,
                                solutionDir) {
  #apply to all datasets#
  for (i in seq_along(matricesWithClusters)) {
    #create folder for dataset#
    datasetDir <- file.path(solutionDir,
                            names(matricesWithClusters)[[i]])
    dir.create(datasetDir,
    showWarnings = FALSE)
    #save clusters#
    saveClusteredMZXML(matricesWithClusters = matricesWithClusters[[i]],
                       solutionDir = datasetDir)
  }
})

#############################################
### For Evaluating Clustering Performance ###
#############################################

###################################################################
##                     'getHigherLevelTaxa'                      ##
## Reads .csv files describing higher-level taxa within datasets ##
###################################################################

#sub-function for formatting#
.formatHigherLevelTaxa <- function(higherLevelTaxa) {
  #apply to all columns#
  taxa <- lapply(1:ncol(higherLevelTaxa),
                 function(x) {
    constituentTaxa <- higherLevelTaxa[,x]
  })
  #set names to taxa and return as class 'higherLevelTaxa'#
  names(taxa) <- colnames(higherLevelTaxa)
  taxa <- structure(taxa,
                    class = "higherLevelTaxa")
  return(taxa)
}

#function#
getHigherLevelTaxa <- function(additionalTaxaDir,
                               outputName) {
  #set directory to folder containing .csv file describing higher-level taxa#
  setwd(additionalTaxaDir)
  #get list of .csv files in folder#
  filePaths <- list.files(additionalTaxaDir,
                          pattern = ".csv",
                          full.names = FALSE) 
  #read#
  addTaxaList <- lapply(filePaths,
                        function(x) {
    file <- read.csv(x)
    #format#
    addTaxa <- .formatHigherLevelTaxa(higherLevelTaxa = file)
  })
  #check for multiple 'higherLevelTaxa' objects#
  if (length(addTaxaList) > 1) {
    #if multiple, save as class 'higherLevelTaxaList' with names of original files#
    names(addTaxaList) <- filePaths
    addTaxaList <- structure(addTaxaList,
                             class = "higherLevelTaxaList")
    assign(outputName,
           addTaxaList,
           envir = parent.frame())
  } else {
    #otherwise save as class 'HigherLevelTaxa'
    assign(outputName,
           addTaxaList[[1]],
           envir = parent.frame())
  }
}

#########################################################################
##                         'externalValidation'                        ##
##            Compares cluster solutions to real classes by            ##
## calculating the Jaccard's score between the two (0 = perfect match) ##
#########################################################################

#sub-function for calculating Jaccard's distance between a cluster and a real class#
.JaccardsDist <- function(cluster,
                          class) {
  #get components#
  intersect <- intersect(cluster,
                         class)
  union <- union(cluster,
                 class)
  #calculation#
  dissimilarity <- length(intersect) / length(union)
  distance <- 1 - dissimilarity
  #return Jaccard's distance#
  return(distance)
}

#generic function#
externalValidation <- function(matrices,
                               matricesWithSolutions,
                               outputName,
                               ...) {
  message(paste("ERROR: 'matrices' and 'matricesWithSolutions' must be of class",
  "'peakOccuranceMatrix'/'peakOccuranceMatrixList' and",
  "\n",
  "      'matricesWithSolutions'/'matricesWithSolutionsList' respectively "))
}

#method for one dataset#
setMethod("externalValidation",
          signature = c(matrices = "peakOccuranceMatrix",
                        matricesWithSolutions = "matricesWithSolutions"),
          definition = function(matrices,
                                matricesWithSolutions,
                                outputName,
                                ...) {
  #get additional arguments#                                
  addArgs <- list(...)
  #get classes#
  realClasses <- unique(matrices$Class)
  #set names to classes too#
  names(realClasses) <- realClasses
  #add higher level classes if inputted#
  if  ("higherLevelTaxa" %in% names(addArgs)) {
    realClasses <- c(realClasses,
                     addArgs$higherLevelTaxa)
  }
  #for all clustering solutions#
  lowestDistsAll <- bind_rows(lapply(seq_along(matricesWithSolutions),
                              function(i) {
    #for all clusters (+ bind dataframes that are returned)#
    lowestDistsSolution <- bind_rows(lapply(unique(matricesWithSolutions[[i]]$Class),
                                     function(x) {
      #compare to all classes#
      jaccardsDists <- unlist(lapply(realClasses,
                              function(y) {
        #comparison#
        cluster <- matricesWithSolutions[[i]][matricesWithSolutions[[i]]$Class == x,1]
        class <- matrices[matrices$Class %in% y,1]
        jaccardsDist <- .JaccardsDist(cluster = cluster,
                                      class = class)
        return(jaccardsDist)
      }))
      #get closest match#
      bestMatchDist <- min(jaccardsDists)
      bestMatchClass <- names(realClasses)[match(bestMatchDist,
                                                 jaccardsDists)]
      #return best match as dataframe#
      return(data.frame(jaccardsDist = bestMatchDist,
                        class = bestMatchClass))
    }))
    #add clusters as row names#
    clusterNames <- paste0(names(matricesWithSolutions)[[i]],
                           "_",
                           1:max(matricesWithSolutions[[i]]$Class))
    lowestDistsSolution <- cbind(lowestDistsSolution,
                                 cluster = clusterNames)
    #return dataframe with results of validation#
    return(lowestDistsSolution)
  }))
  #remove duplicates (clusters that don't change between clustering solutions)#
  lowestDistsAll <- lowestDistsAll[!duplicated(lowestDistsAll[,1:2]),]
  #save final dataframe as class 'externalValidation'#
  lowestDistsAll <- externalValidationDF(lowestDistsAll)
  assign(outputName,
         lowestDistsAll,
         envir = parent.frame())
})


#method for multiple datasets (checks for dataset-specific higher-level taxa#
setMethod("externalValidation",
          signature = c(matrices = "peakOccuranceMatrixList",
                        matricesWithSolutions = "matricesWithSolutionsList"),
          definition = function(matrices,
                       matricesWithSolutions,
                       outputName,
                       ...) {
  #get additional arguments# 
  addArgs <- list(...)
  #list to fill#
  validationAll <- c()
  #apply to all datasets#
  for (i in seq_along(matrices)) {
    #check for higher level classes#
    if ("higherLevelTaxa" %in% names(addArgs)) {
      #check class if found#
      if (class(addArgs$higherLevelTaxa) == "higherLevelTaxa") {
        #validation if same higher-level taxa#
        externalValidation(matrices = matrices[[i]],
                           matricesWithSolutions = matricesWithSolutions[[i]],
                           outputName = outputName,
                           higherLevelTaxa = addArgs$higherLevelTaxa)
      } else {
        #validation if different higher-level taxa#
        externalValidation(matrices = matrices[[i]],
                           matricesWithSolutions = matricesWithSolutions[[i]],
                           outputName = outputName,
                           higherLevelTaxa = addArgs$higherLevelTaxa[[i]])
      }
    } else {
      #validaiton with no additional taxa#
      externalValidation(matrices = matrices[[i]],
                         matricesWithSolutions = matricesWithSolutions[[i]],
                         outputName = outputName)
    }
    #append to list#
    validationAll[[i]] <- get(outputName)
  }
  #save as class 'externalValidationDFList' with names of original .csv files#
  validationAll <- structure(validationAll,
                             class = "externalValidationDFList")
  names(validationAll) <- names(matrices)
  assign(outputName,
         validationAll,
         envir = parent.frame()) 
})

####################################################################
##                        'saveValidation'                        ##
## Saves results of external validation in the provided directory ##
####################################################################

#generic function#
saveValidation <- function(externalValidationData,
                           ValidationDir,
                           ...) {
  message(paste("ERROR: 'externalValidationData' must be of class 'externalValidationDF'",
  "or 'externalValidationDFList'"))
}

#Method for single dataset#
setMethod("saveValidation",
          signature = c(externalValidationData = "externalValidationDF"),
          definition = function(externalValidationData,
                                ValidationDir,
                                ...) {
  addArgs <- list(...)
  #name#
  name <- "Validation_Results.csv"                                
  #check for additional name arguments#
  if ("fileName" %in% names(addArgs)) {
    #add to name if found#
    name <- paste0(addArgs$fileName, "_", name)
  }
  #save dataframe#
  setwd(ValidationDir)
  write.csv(x = externalValidationData, file = name, row.names = FALSE)
})

#Method for multiple datasets#
setMethod("saveValidation",
          signature = c(externalValidationData = "externalValidationDFList"),
          definition = function(externalValidationData,
                                ValidationDir,
                                ...) {
  #for all datasets#
  for (i in seq_along(externalValidationData)) {
    #save validation results#
    saveValidation(externalValidationData = externalValidationData[[i]],
                   ValidationDir = ValidationDir,
                   fileName = names(externalValidationData)[[i]])
  }
})
##################################################################################################


#################################################
#####             RUNNING CODE              #####
##### Performs Agglomerative Clustering and #####
#####           Saves the Results           #####
#################################################

##############################
### Setting Base Directory ###
##############################
baseDir <- str_remove(dirname(getSourceEditorContext()$path),
                      "/scripts")
setwd(baseDir)

##################
### Parameters ###
##################

#################
## Directories ##
#################
matrixDir <- "data\\matrices"
solutionDir <- "clusteringResults"

###############################
##     Clustering Method     ##
## 'euclidean' and 'average' ##
##          is best          ##
###############################
distanceMetric <- "euclidean"
clusteringMethod <- "average"

#################
### Execution ###
#################

##################################
## read peak occurance matrices ##
##################################
readPeakMatrices(matrixDir = paste0(baseDir,
                                    "\\",
                                    matrixDir),
                 outputName = "matrices")

######################################
## perform agglomerative clustering ##
######################################
hierarchialClustering(matrices = matrices,
                      distanceMetric = distanceMetric,
                      clusteringMethod = clusteringMethod,
                      outputName = "hierarchies")

###############################################
## get clustering solutions from hierarchies ##
###############################################
cutTreePerK(hierarchies = hierarchies,
            outputName = "clusteringSolutions")

##########################################################
## calculate silhouette widths for clustering solutions ##
##########################################################
silWidthsPerK(treeCuts = clusteringSolutions,
              hierarchies = hierarchies,
              outputName = "silWidths")

###########################################################################
##                          set-up for plotting                          ##
##    IF YOU ENCOUNTER THE ERROR MESSAGE 'Error in UseMethod(depth) :    ##
## no applicable method for 'depth' applied to an object of class NULL', ##
##                    RUN THE PLOTTING FUNCTION AGAIN                    ##
##    plots can be saved by pressing 'E' with the plotting window open   ##
###########################################################################
hgd()
hgd_browse()

######################################
## select best clustering solutions ##
######################################
filterK(silWidths = silWidths, 
        treeCuts = clusteringSolutions, 
        outputName = "selectedCuts")

################################################################################
## get real classes (only run if matrices have real classes in $Class column) ##
################################################################################
getRealClasses(matrices = matrices,
               outputName = "realClasses")

########################################################################################
##                        plot clustering results as dendrogram                       ##
## optional argument 'realClasses' must be a vector when running for single hierarchy ##
##             and a list of vectors when running for multiple hierarchies            ##
##    optional argument 'hierarchyTitle' must be of class 'character' ("xxxx") for    ##
##      single hierarchy and of class list (c("xxxx", "xxxx", ...)) for multiple      ##
##                                     hierarchies                                    ##
########################################################################################
plotHierarchies(hierarchies = hierarchies,
                selectedSolutions = selectedCuts,
                realClasses = realClasses)

########################################################################################
##                        plot clustering results as NMDS plot                        ##
## optional argument 'realClasses' must be a vector when running for single hierarchy ##
##             and a list of vectors when running for multiple hierarchies            ##
##       optional argument 'NMDSTitle' must be of class 'character' ("xxx") for       ##
##      single hierarchy and of class list (c("xxxx", "xxxx", ...)) for multiple      ##
##                                     hierarchies                                    ##
########################################################################################
plotNMDS(matrices = matrices, 
         selectedSolutions = selectedCuts,
         silWidths = silWidths,
         distanceMetric = distanceMetric,
         realClasses = realClasses)

###############################################################
## save matrices with clustering solutions as 'Class' column ##
###############################################################
saveMatricesWithClusters(matrices = matrices,
                         selectedSolutions = selectedCuts,
                         solutionDir = paste0(baseDir,
                                              "\\",
                                              solutionDir),
                         outputName = "matricesWithSolutions")

#########################################################
## copy spectra to folders for each identified cluster ##
#########################################################
saveClusteredMZXML(matricesWithClusters = matricesWithSolutions,
                   solutionDir = paste0(baseDir,
                                        "\\",
                                        solutionDir))


######################################################
#####               RUNNING CODE                 #####
##### Evaluates the Performance of Clustering by #####
#####     Comparing against Known Groupings      #####
######################################################

#############################
### Additional Parameters ###
#############################

#################
## Directories ##
#################
additionalTaxaDir <- "data\\higherLevelTaxa"
ValidationDir <- "clusteringValidation"

#################
### Execution ###
#################

######################################################################
## get information about higher-level taxa (only run if applicable) ##
######################################################################
getHigherLevelTaxa(additionalTaxaDir = paste0(baseDir,
                                              "\\",
                                              additionalTaxaDir), 
                   outputName = "higherLevelTaxa")

#############################################################################
##                     evaluate clustering performance                     ##
## optional argument 'higherLevelTaxa' can be of class 'higherLevelTaxaDF' ##
##                         or 'higherLevelTaxaList'                        ##
#############################################################################
externalValidation(matrices = matrices,
                   matricesWithSolutions = matricesWithSolutions,
                   outputName = "jaccardsScores",
                   higherLevelTaxa = higherLevelTaxa)

################################
## save results of validation ##
################################
saveValidation(externalValidationData = jaccardsScores,
               ValidationDir = paste0(baseDir,
                                      "\\",
                                      ValidationDir))
