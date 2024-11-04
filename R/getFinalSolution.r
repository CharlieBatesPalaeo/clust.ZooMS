#' Function
#' 

#'@export
getFinalSolution <- function(clusteringSolutions,
                             cutOff = 0.85,
                             forceInclude = NA) {
    message(paste("'clusteringSolutions' must be of class 'clusteringSolutions' or ",
                  "'clusteringSolutionList"))
}

#method for single dataset
setMethod("getFinalSolution",
          signature = c(clusteringSolutions = "clusteringSolutions"),
          definition = function(clusteringSolutions,
                                cutOff,
                                forceInclude) {
    #filter solutions
    selectedSolutions <- .filterSolutions(clusteringSolutions = clusteringSolutions,
                                          cutOff = cutOff,
                                          forceInclude = forceInclude)
    #compute final solution
    finalSolution <- .collateSolutions(selectedSolutions = selectedSolutions)
    #return
    return(finalSolution)
})

#method for multiple datasets
setMethod("getFinalSolution",
          signature = c(clusteringSolutions = "clusteringSolutionsList"),
          definition = function(clusteringSolutions,
                                cutOff,
                                forceInclude) {
    #for all datsets
    finalSolutionsAll <- lapply(seq_along(clusteringSolutions@solutionsList),
                                function(x) {
        #get final solution
        finalSolution <- getFinalSolution(clusteringSolutions = clusteringSolutions@solutionsList[[x]],
                                          cutOff = cutOff,
                                          forceInclude = forceInclude[clusteringSolutions@names[x]])
    })
    #format as class 'finalClusteringSolutionList'
    finalSolutionsAll <- finalClusteringSolutionList(solutions = finalSolutionsAll,
                                                    names = clusteringSolutions@names)
})

#sub-function for selecting best-performing solutions
.filterSolutions <- function(clusteringSolutions,
                            cutOff,
                            forceInclude) {
    #indices of solutions with mean sil width > x% of highest
    cutOff <- max(clusteringSolutions@meanSilWidths) * cutOff
    aboveCutOff <- which(clusteringSolutions@meanSilWidths > cutOff)
    #indices of solutions > previous
    betterThanPrev <- unlist(sapply(seq_along(clusteringSolutions@solutions),
                             FUN = function(x) {
        #always keep 1st
        if (x == 1){
            return(x)
            next
        }
        #keep if better than previous
        if (clusteringSolutions@meanSilWidths[[x]] > clusteringSolutions@meanSilWidths[[x-1]]) {
            return(x)
        }        
    }))
    #solutions meeting both criteria
    finalSelection <- intersect(aboveCutOff,
                                betterThanPrev)
    #add forced solutions
    if (is.na(forceInclude) == FALSE) {
        finalSelection <- c(finalSelection,
                            forceInclude)
    }
    #correct order
    finalSelection <- finalSelection[order(finalSelection)]
    #return solutions
    return(clusteringSolutions@solutions[finalSelection])
}

#sub-function for combining selection into final clustering solution
.collateSolutions <- function(selectedSolutions) {
    #start at lowest selected K
    finalSolution <- selectedSolutions[[1]]
    extraSplits <- list()
    for (i in 2:length(selectedSolutions)) {
        #break if one solution selected
        if (length(selectedSolutions) == 1) {
            break
        }
        #if not
        currentSol <- selectedSolutions[[i]]
        prevSol <- selectedSolutions[[i-1]]
        #get spectra in most-recently formed clusters
        latestSplit <- MAX(currentSol,
                           rank = 1:2,
                           value = FALSE)
        #get cluster these spectra belong to in previous solution
        clusterPrev <- which(prevSol == unique(prevSol[latestSplit]))
        #if same length ('older' cluster only split once between solutions)
        if (identical(clusterPrev,latestSplit) == TRUE) {
            #update final solution
            finalSolution <- .updateFinalSolution(finalSolution = finalSolution,
                                                  splitToAdd = currentSol[latestSplit],
                                                  indices = latestSplit)
            next
        }
        #else describe extra split
        extraSplit <- .describeExtraSplit(sol = currentSol)
        extraSplits <- append(extraSplits, list(extraSplit))
    }
    #format as class 'finalClusteringSolution'
    finalSolution <- finalClusteringSolution(solution = finalSolution,
                                             extraSplits = extraSplits)
}

#sub function for combining solutions
.updateFinalSolution <- function(finalSolution, splitToAdd, indices) {
    #update with new split
    newFinalSolution <- finalSolution
    newFinalSolution[indices] <- splitToAdd
    #return
    return(newFinalSolution)
}

#sub-function for describing extraCuts
.describeExtraSplit <- function(sol) {
    #blank (0) vector of length n
    extraSplit <- rep(0, length(sol))
    #add clusters (1 and 2)
    for (i in 1:2) {
        cluster <- MAX(sol,
                       rank = i,
                       value = FALSE)
        extraSplit[cluster] <- i
    }
    #return
    return(extraSplit)
}