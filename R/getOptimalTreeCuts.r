#' Function

#' @export
#generic function
getOptimalTreeCuts <- function(hierarchies) {
    message(paste("ERROR: 'matrices' and 'hierarchies' must be of class 'peakOccuranceMatrix'/",
                  "'peakOccuranceMatrixList' and 'hierarchy'/'hierarchyList' respectively"))
}

#method for single dataset
setMethod("getOptimalTreeCuts",
          signature = c(hierarchies = "hierarchy"),
          definition = function(hierarchies) {
    #convert hierarchy to dendrogram#
    #different for hdbscan#
    if (class(hierarchies@tree)[1] == "hdbscan") {
        h <- as.dendrogram(hierarchies@tree$hc)  
    } else {
       h <- as.dendrogram(hierarchies@tree)        

    }
    #lists to fill
    optimalCuts <- list(rep(1,
                            length(order.dendrogram(h))))
    meanSilWidths <- c(0)
    #record of what tree exploration
    branchesToSplit <- list(h)
    #for all levels of K#
    for (i in 1:(length(optimalCuts[[1]])-1)) {
        #update user on progress#
        message(paste("computing optimal clustering solution",
                      "for k =",
                      i))
        nextSolution <- .optimalCut(distances = hierarchies@distances,
                                    currentSolution = optimalCuts[[i]],
                                    branchesToSplit = branchesToSplit)
        #append to list#
        optimalCuts <- append(optimalCuts, list(nextSolution$solution))
        meanSilWidths <- append(meanSilWidths, nextSolution$meanSilWidth,)
        #overwrite branchesToSplit#
        branchesToSplit <- nextSolution$branchesToSplit
    }
    #format as class 'clusteringSolutions'
    output <- clusteringSolutions(solutions = optimalCuts,
                                  meanSilWidths = meanSilWidths)
    return(output)
})

#method for multiple datasets
setMethod("getOptimalTreeCuts",
          signature = c(hierarchies = "hierarchyList"),
          definition = function(hierarchies) {
    #for all datasets
    cutsList <- lapply(hierarchies@hierarchies, function(x) {
        cuts <- getOptimalTreeCuts(hierarchies = x)
    })
    #format as class 'clusteringSolutionsList'
    cutsList <- clusteringSolutionsList(solutionsList = cutsList,
                                        names = hierarchies@names)
    #return
    return(cutsList)
})

#sub-function for obtaining next optimal split
.optimalCut <- function(distances, currentSolution, branchesToSplit) {
    possibleSolutions <- list()
    meanSilWidths <- c()
    possibleBranches <- list()
    #for all branches
    for (i in seq_along(branchesToSplit)) {
        #progress clustering solution
        cut <- dendextend::cutree(branchesToSplit[[i]], k = 2)
        nextSolution <- currentSolution
        nextSolution[as.numeric(names(cut))] <- cut + max(nextSolution)
        #calculate mean silhouette width
        silWidths <- cluster::silhouette(nextSolution, dist = distances)
        #replace split branch with sub-branches (that can be split be further)
        nextBranches <- branchesToSplit
        nextBranches[[i]] <- NULL
        for (x in seq_along(branchesToSplit[[i]])) {
            #only keep if of length 2 (has sub-branches)
            if (length(branchesToSplit[[i]][[x]]) == 2) {
                nextBranches <- append(nextBranches, list(branchesToSplit[[i]][[x]]))
            }
        }
        #add to lists for possible splits#
        possibleSolutions <- append(possibleSolutions, list(nextSolution)) #solution
        if (length(silWidths) > 1) { #meanSilWidth
            meanSilWidths <- append(meanSilWidths, mean(silWidths[,3])) #mean if not NA
        } else {
            meanSilWidths <- append(meanSilWidths, 0) #0 if NA            
        }
        possibleBranches <- append(possibleBranches, list(nextBranches))
    }
    #only return solution with highest mean silhouette width
    return(list(solution = possibleSolutions[[which.max(meanSilWidths)]],
                meanSilWidth = max(meanSilWidths),
                branchesToSplit = possibleBranches[[which.max(meanSilWidths)]]))
}