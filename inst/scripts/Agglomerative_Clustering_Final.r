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

###########################################################################
##                          'getOptimalTreeCuts'                         ##
## At each step (k), the branch/cluster that is split into two is chosen ##
##       according to the average silhouette width of the resultant      ##
##                          clustering solution                          ##
###########################################################################

#sub-function for determining the next most-optimal cut (according to resulting silhouette width)#
.optimalCut <- function(currentSolution,
                        matrix,
                        distances,
                        distanceMetric,
                        clusteringMethod) {
  #lists to fill#
  possibleSolutions <- list()
  meanSilWidths <- c()
  #for all existing clusters#
  for (i in seq_along(unique(currentSolution))) {
    nextSolution <- currentSolution
    #isolate cluster#
    cluster <- matrix[nextSolution == unique(nextSolution)[i],]
    #hierachy of cluster (if larger than one)#
    if (nrow(cluster) > 1) {
      clusterHierachy <- hclust(d = dist(cluster[,2:(ncol(cluster)-1)],
                                         method = distanceMetric),
                                method = clusteringMethod)
      #cut at k = 2#
      nextCut <- cutree(clusterHierachy,
                        k = 2)
      #add changes to current solution and append to 'nextCuts'#
      nextSolution[nextSolution == unique(nextSolution)[i]] <- max(nextSolution) + nextCut
      possibleSolutions <- append(possibleSolutions,
                                  list(nextSolution))
      #get average silhouette width of solution#
      silWidths <- silhouette(nextSolution,
                              distances)
      if (length(silWidths) == 1) {
        #add 0 to 'meanSilWidths' if NA#
        meanSilWidths <- append(meanSilWidths,
                                0)
      } else {
        #eturn mean silhouette widths if not#
        meanSilWidths <- append(meanSilWidths,
                                mean(silWidths[,3]))
      }
    }
  }
  #save solution with highest average silhouette score#
  return(list(solution = possibleSolutions[which.max(meanSilWidths)],
              meanSilWidth = max(meanSilWidths)))
}

#generic function#
getOptimalTreeCuts <- function(matrices, 
                               hierarchies,
                               distanceMetric,
                               clusteringMethod,
                               outputName) {
  message(paste("ERROR: 'matrices' and 'hierarchies' must be of class 'peakOccuranceMatrix'/",
                "'peakOccuranceMatrixList' and 'hierarchy'/'hierarchyList' respectively"))
}

#method for single dataset#
setMethod("getOptimalTreeCuts",
          signature = c(matrices = "peakOccuranceMatrix",
                        hierarchies = "hierarchy"),
          definition = function(matrices, 
                                hierarchies,
                                distanceMetric,
                                clusteringMethod,
                                outputName) {
  #lists to fill#
  optimalCuts <- list(rep(1,
                          nrow(matrices)))
  meanSilWidths <- c(0)
  #until hierarchy is fully explored#
  for (i in 1:(nrow(matrices)-1)) {
    #perform next most-optimal tree cut#
    nextSolution <- .optimalCut(currentSolution = unlist(optimalCuts[length(optimalCuts)]),
                           matrix = matrices,
                           distances = hierarchies$distances,
                           distanceMetric = distanceMetric,
                           clusteringMethod = clusteringMethod)
    #append data to lists#
    optimalCuts <- append(optimalCuts, nextSolution$solution)
    meanSilWidths <- append(meanSilWidths, nextSolution$meanSilWidth)
  }
  #names = k#
  names(optimalCuts) = 1:length(optimalCuts)
  names(meanSilWidths) = 1:length(meanSilWidths)
  #save cuts and mean silhouette widths as class 'clusteringSolutions'#
  clusteringSolutions <- structure(list(solutions = optimalCuts, meanSilWidths = meanSilWidths),
            class = "clusteringSolutions")
  assign(outputName,
         clusteringSolutions,
         envir = parent.frame())
})


#method for multiple datasets#
setMethod("getOptimalTreeCuts",
          signature = c(matrices = "peakOccuranceMatrixList",
                        hierarchies = "hierarchyList"),
          definition = function(matrices, 
                                hierarchies,
                                distanceMetric,
                                clusteringMethod,
                                outputName) {
  #list fill#
  optimalCutsAll <- list()
  #for each dataset#
  for (i in seq_along(matrices)) {
    getOptimalTreeCuts(matrices = matrices[[i]],
                       hierarchies = hierarchies[[i]],
                       distanceMetric = distanceMetric,
                       clusteringMethod = clusteringMethod,
                       outputName = outputName)
    optimalCutsAll[[i]] <- get(outputName)
  }
  #save as class 'clusteringSolutionsList' with names of original .csv files#
  names(optimalCutsAll) <- names(matrices)
  optimalCutsAll <- structure(optimalCutsAll,
                              class = "clusteringSolutionsList")
  assign(outputName,
        optimalCutsAll,
        envir = parent.frame())
})

####################################################################
##                       'getFinalSolution'                       ##
## generates final solution from the best clustering solutions:   ##
## 1) Filters out clustering solutions with an average            ##
##    silhouette width < x% (set with 'cutOff' variable) of that  ##
##    of the best clustering solution.                            ##
## 2) Removes clustering solutions with a lower average           ##
##    silhouette width than the previous clustering solution      ##  
##    (k-1).                                                      ##
## 3) Starting with the lowest-k remaining solution, combines     ##
##    clustering solutions in one of two ways:                    ##
##    A) If the newly-generated clusters in a given clustering    ##
##       solution (those not present for clustering solution of   ##
##       k-1) combine to form a cluster found in the              ##
##       next-lowest-k remaining solution, the final clustering   ##
##       solution is updated to include the newly-generated       ##
##       clusters.                                                ##
##    B) If not, a vector describing the newly-generated clusters ##
##       is generated and added to a list that is outputted with  ##
##       the final clustering solution.                           ##
####################################################################

#sub-function for filtering clustering solutions#
.filterClusteringSolutions <- function(clusteringSolutions,
                                       cutOff) {
  #isolate clustering solutions with mean silhouette width > x% of highest maen silhouette width#
  cutOff <- max(clusteringSolutions$meanSilWidths) * cutOff
  bestSolutions <- clusteringSolutions$solutions[clusteringSolutions$meanSilWidths > cutOff]
  #get index of bestSolutions in clusteringSolutions#
  indices <- match(bestSolutions,
                   clusteringSolutions$solutions)
  ##filter out solutions for which mean silhouette widths is lower than previous solution##
  #list to fill#
  selectedSolutions <- list()
  for (i in seq_along(indices)) {
    #if i = 1, keep (should always be better than previous solution)#
    if (i == 1) {
      selectedSolutions <- append(selectedSolutions,
                                  bestSolutions[i])
    #if i > 1, only keep if better than previous solution#
    } else if (clusteringSolutions$meanSilWidths[indices[i]] > clusteringSolutions$meanSilWidths[indices[i-1]]) {
      selectedSolutions <- append(selectedSolutions,
                                  bestSolutions[i])
    }
  }
  return(selectedSolutions)
}

#sub-function for collating clustering solutions#
.collateSolutions <- function(selectedSolution1,
                              selectedSolution2,
                              preSelectedSolution2) {
  #get samples that have formed new clusters#
  changesFromPrevious <- selectedSolution2[selectedSolution2 != preSelectedSolution2]

  ##check if changed samples form one whole cluster in previous selected solution##
  #get indexes of samples in new clusters#
  indices <- which(selectedSolution2 %in% changesFromPrevious)
  #get cluster of those samples in previous selected solution (always the same)#
  originCluster <- unique(selectedSolution1[indices])
  #get whole cluster#
  wholeOriginCluster <- selectedSolution1[selectedSolution1 == originCluster]
  #compare sizes (checks if union of new clusters = old cluster)#
  checkLength <- length(wholeOriginCluster) == length(changesFromPrevious)
  ##update final clustering solution##
  #if checkLength = TRUE#
  if (checkLength == TRUE) {
    #add changes to previous selected clustering solution#
    collatedSolution <- selectedSolution1
    collatedSolution[indices] <- changesFromPrevious
    #return#
    return(collatedSolution)
  #if checkLength = FALSE#  
  } else {
    #create new vector describing additional split of interest#
    extraSplit <- rep(0,
                      length(selectedSolution1))
    #add split of interest#
    extraSplit[indices] <- changesFromPrevious
    #change labels for split to 1 / 2#
    uniqueLabels <- unique(extraSplit)[unique(extraSplit) > 0]
    for (i in seq_along(uniqueLabels)) {
      extraSplit[extraSplit == uniqueLabels[i]] <- i
    }
    #return#
    return(extraSplit)
  }
}

#generic function#
getFinalSolution <- function(clusteringSolutions,
                             cutOff,
                             outputName) {
    message(paste("'clusteringSolutions' must be of class 'clusteringSolutions' or ",
                  "'clusteringSolutionList"))
}

#method for single dataset#
setMethod("getFinalSolution",
          signature = c(clusteringSolutions = "clusteringSolutions"),
          definition = function(clusteringSolutions,
                                cutOff,
                                outputName) {
  #filter clustering solutions#
  selectedSolutions <- .filterClusteringSolutions(clusteringSolutions = clusteringSolutions,
                                                  cutOff = cutOff)
  ##compute final clustering solution##
  #starting clustering solution#
  finalSolution <- selectedSolutions[[1]]
  #list for extra splits of interest#
  extraSplits <- list()
  #for rest of selected solutions (if present)#
  if (length(selectedSolutions) > 1) {
    for (i in 2:length(selectedSolutions)) {
      #index of next solution in clusteringSolutions#
      nextSolutionIndex <- which(sapply(clusteringSolutions$solutions,
                                        identical,
                                        selectedSolutions[[i]]))
      #collate clustering solutions#
      newSolution <- .collateSolutions(selectedSolution1 = finalSolution,
                                       selectedSolution2 = selectedSolutions[[i]],
                                       preSelectedSolution2 = clusteringSolutions$solutions[[nextSolutionIndex-1]])
      #update final Solution if clustering solution has been returned#
      if (min(unique(newSolution)) != 0) {
        finalSolution <- newSolution
      #add extra split to list if extra split vector has been returned#
      } else {
        extraSplits <- append(extraSplits, list(newSolution))
      }
    }
  }
  #set cluster labels to 1:k#
  clusters <- unique(finalSolution)
  for (i in seq_along(clusters)) {
    #change to i#
    finalSolution[finalSolution == clusters[i]] <- i
  }
  #save as class 'finalClusteringSolution#
  finalClusteringSolution <- structure(list(solution = finalSolution, 
                                            extraSplits = extraSplits),
                                       class = "finalClusteringSolution")
  assign(outputName,
         finalClusteringSolution,
         envir = parent.frame())
})

#method for multiple datasets#
setMethod("getFinalSolution",
          signature = c(clusteringSolutions = "clusteringSolutionsList"),
          definition = function(clusteringSolutions,
                                cutOff,
                                outputName) {
  #list to fill#
  finalSolutionsAll <- list()
  #for all datasets#
  for (i in seq_along(clusteringSolutions)) {
    #compute final clustering solution#
    getFinalSolution(clusteringSolutions = clusteringSolutions[[i]],
                     cutOff = cutOff,
                     outputName = outputName)
    #append to list#
    finalSolutionsAll[[i]] <- get(outputName)
  }
  #save as class 'finalClusteringSolutionList'#
  finalSolutionsAll <- structure(finalSolutionsAll,
                                 class = "finalClusteringSolutionList")
  assign(outputName,
         finalSolutionsAll,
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
##     (extra splits of interest are highlighted by boxes)      ##
##################################################################

#sub-function for formatting rectangles highlighting additional splits#
#adapted from dendextend's 'rect.dendrogram' function#
.highlightExtraSplit <- function(tree, extraSplit, lty) {
  #convert tree to dendrogram#
  dendrogram <- as.dendrogram(tree)
  #get dendrogram order#
  orderedLabels <- extraSplit[order.dendrogram(dendrogram)]
  #change labels after split to 3#
  endOfSplit1 <- max(which(orderedLabels %in% 1))
  endOfSplit2 <- max(which(orderedLabels %in% 2))
  orderedLabels[(max(c(endOfSplit1, endOfSplit2))+1):length(orderedLabels)] <- 3
  #get boundaries between clusters#
  clusterHeights <- table(orderedLabels)[unique(orderedLabels)+1]
  ClusterBoundaries <- c(0, cumsum(clusterHeights))
  ##get boundaries for rectangles##
  #get right boundary (same for both)#
  rectLimitR <- 0
  #get left boundary (same for both)#
  mergeHeights <- as.matrix(cophenetic(tree))
  mergeHeights <- mergeHeights[order.dendrogram(dendrogram), order.dendrogram(dendrogram)]
  rectLimitL <- mergeHeights[endOfSplit1, endOfSplit2]
  #for both sides of split#
  for (i in c(1,2)) {
    #get upper boundary#
    rectLimitT <- ClusterBoundaries[i + 2] + 0.5
    #get lower boundary#
    rectLimitB <- ClusterBoundaries[i+1] + 0.5
    #plot rectangle#
    rect(rectLimitL, rectLimitB, rectLimitR, rectLimitT, border = 2, 
         angle = 45, lwd = 0.5, lty = lty)
  }
}

#plotting function#
.plotHierarchy <- function(hierarchy,
                           solution,
                           extraSplits,
                           title,
                           ...) {
  #get additional arguments#
  addArgs <- list(...)
  #convert to dendrogram#
  dend <- as.dendrogram(hierarchy)
  #colour mapping#
  dend <- color_branches(dend,
                         clusters = unlist(solution)[order.dendrogram(dend)],
                         col = carto_pal(max(unlist(solution)),"Safe"))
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
  #add rectangles for extra splits of interest#
  for (i in seq_along(extraSplits)) {
    .highlightExtraSplit(tree = hierarchy, extraSplit = extraSplits[[i]], lty = i+1)
  }
}

#generic function#
plotHierarchies <- function(hierarchies,
                            finalSolutions,
                            title = "Final Solution",
                            ...) {
  message(paste("ERROR: 'hierarchies' and 'selectedSolutions' must be of class 'hierarchy'/",
                "\n",
                "      'hierarchyList' and 'selectedSolutions'/'selectedSolutionsList'", 
                "respectively"))
}

#method for single dataset#
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchy",
                        finalSolutions = "finalClusteringSolution"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                ...) {
  #plot#
  .plotHierarchy(hierarchy = hierarchies$tree,
                 solution = finalSolutions$solution,
                 extraSplits = finalSolutions$extraSplits,
                 title = title,
                 ...)
})

#method for multiple datasets#
setMethod("plotHierarchies",
          signature = c(hierarchies = "hierarchyList",
                        finalSolutions = "finalClusteringSolutionList"),
          definition = function(hierarchies,
                                finalSolutions,
                                title,
                                ...) {
  #get additional arguments#         
  addArgs <- list(...)
  #format titles#
  if (length(title) < length(hierarchies)) {
    title = names(hierarchies)
  }
  #for all datasets#
  for (i in seq_along(hierarchies)) {
    #plot for real classes#
    if ("realClasses" %in% names(addArgs) == TRUE) {
      plotHierarchies(hierarchies = hierarchies[[i]],
                      finalSolutions = finalSolutions[[i]],
                      title = title[[i]], 
                      realClasses = addArgs$realClasses[[i]])
    #plot without real classes#
    } else {
      plotHierarchies(hierarchies = hierarchies[[i]],
                      finalSolutions = finalSolutions[[i]],
                      title = title[[i]])
    }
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
getwd()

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
## read peak occurrance matrices ##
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
getOptimalTreeCuts(matrices = matrices,
                   hierarchies = hierarchies,
                   distanceMetric = distanceMetric,
                   clusteringMethod = clusteringMethod,
                   outputName = "clusteringSolutions")

#######################################
## compute final clustering solution ##
#######################################
getFinalSolution(clusteringSolutions = clusteringSolutions,
                 cutOff = 0.85,
                 outputName = "finalClusteringSolution")

################################################################################
## get real classes (only run if matrices have real classes in $Class column) ##
################################################################################
getRealClasses(matrices = matrices,
               outputName = "realClasses")

###########################################################################
##                          set-up for plotting                          ##
##    IF YOU ENCOUNTER THE ERROR MESSAGE 'Error in UseMethod(depth) :    ##
## no applicable method for 'depth' applied to an object of class NULL', ##
##                    RUN THE PLOTTING FUNCTION AGAIN                    ##
##    plots can be saved by pressing 'E' with the plotting window open   ##
###########################################################################
hgd()
hgd_browse()

########################################################################################
##                        plot clustering results as dendrogram                       ##
## optional argument 'realClasses' must be a vector when running for single hierarchy ##
##             and a list of vectors when running for multiple hierarchies            ##
##         optional argument 'title' must be of class 'character' ("xxxx") for        ##
##      single hierarchy and of class list (c("xxxx", "xxxx", ...)) for multiple      ##
##                                     hierarchies                                    ##
########################################################################################
plotHierarchies(hierarchies = hierarchies,
                finalSolutions = finalClusteringSolution,
                realClasses = realClasses,
                title = c("Caribbean Fish"))

