#' Function
#' 
#' 


#' @export
#generic function
externalValidation <- function(clusteringSolutions,
                               realClasses,
                               addTaxa,
                               customMapping = NULL) {
    #Error message
    message("error")
}

#method for single dataset
setMethod("externalValidation",
          signature = c(clusteringSolutions = "clusteringSolutions",
                        realClasses = "spectraLabels",
                        addTaxa = "higherLevelTaxa"),
          definition = function(clusteringSolutions,
                                realClasses,
                                addTaxa,
                                customMapping) {
    ##cluster indices
    #list to fill
    clusterIndicesAll <- list()
    #for all clustering solution
    for (i in seq_along(clusteringSolutions@solutions)) {
        #extract clusters
        clusterIndices <- .extractClusters(solution = clusteringSolutions@solutions[[i]])
        #add to list
        clusterIndicesAll <- c(clusterIndicesAll,
                               clusterIndices)
    }
    #filter out duplicates
    clusterIndicesAll <- clusterIndicesAll[!duplicated(clusterIndicesAll)]
    ##taxa indices
    #get indices of given taxa
    taxaIndices  <- .extractRealClasses(realClasses = realClasses)
    #get indices of higher-level taxa
    addTaxaIndices <- .extractHigherLevelTaxa(realClasses = realClasses,
                                       addTaxa = addTaxa)
    #combine taxa lists
    taxaIndicesAll <- c(taxaIndices,
                        addTaxaIndices)
    ##comparison
    matchesDF <- .taxaInSolutions(clusterIndices = clusterIndicesAll,
                                  taxaIndices = taxaIndicesAll)
    #return
    return(matchesDF)
})

#method for multiple datasets (one higher-level taxa file)
setMethod("externalValidation",
          signature = c(clusteringSolutions = "clusteringSolutionsList",
                        realClasses = "spectraLabelsList",
                        addTaxa = "higherLevelTaxa"),
          definition = function(clusteringSolutions,
                                realClasses,
                                addTaxa,
                                customMapping) {
    #for all datasets
    matchesAll <- lapply(seq_along(clusteringSolutions@solutionsList),
                         function(x) {
        #get present taxa
        matches <- externalValidation(clusteringSolutions = clusteringSolutions@solutionsList[[x]],
                                      realClasses = realClasses@data[[x]],
                                      addTaxa = addTaxa)
    }) 
})

#subfunction for extracting indices of clusters
.extractClusters <- function(solution) {
    #for all clusters
    clustersAll <- lapply(unique(solution),
                          function(x) {
        cluster <- which(solution %in% x)
    })
}

#subfunction for extracting indices for given taxa
.extractRealClasses <- function(realClasses) {
    #for all given taxa
    givenTaxaIndices <- lapply(unique(realClasses),
                               function(x) {
        #get indices of spectra in taxa
        indices <- which(realClasses %in% x)
    })
    #add names
    names(givenTaxaIndices) <- unique(realClasses)
    #return
    return(givenTaxaIndices)
}

#subfunction for extracting indices of higher-level taxa
.extractHigherLevelTaxa <- function(realClasses,
                                    addTaxa) {
    #for all higher-level taxa
    addTaxaIndices <- lapply(seq_along(addTaxa@taxa), function(x) {
        #get indices of spectra in taxa
        indices <- which(realClasses %in% addTaxa@subTaxa[[x]])
        #discount if one subtaxa
        if (length(unique(realClasses[indices])) == 1) {
            return()
        }
        #return indices otherwise
        return(indices)
    })
    #add names
    names(addTaxaIndices) <- addTaxa@taxa
    #remove null
    addTaxaIndices <-addTaxaIndices[!sapply(addTaxaIndices,
                                            is.null)]
    #return
    return(addTaxaIndices)
}

#subfunction for identifying matches
.taxaInSolutions <- function(clusterIndices,
                             taxaIndices) {
    #df to fill
    matches <- data.frame(taxa = names(taxaIndices),
                          isIsolated = rep(0,
                                           length(taxaIndices)))
    #for all clusters
    for (i in seq_along(clusterIndices)) {
        #compare to real taxa
        isMatch <- match(list(clusterIndices[[i]]),
                         taxaIndices)
        #record if there is a match
        if (is.na(isMatch) == FALSE) {
            matches[isMatch,
                    2] <- 1
        }
    }
    #return
    return(matches)
}










test1 <- .extractClusters(cuts@solutionsList[[6]]@solutions[[6]])

test2 <- .extractRealClasses(realClasses = realClasses@data[[6]])
test3 <- .extractHigherLevelTaxa(realClasses = realClasses@data[[6]],
                                 addTaxa = addTaxa@data[[1]])
test4 <- c(test2, test3)

test5 <- .taxaInSolution(clusterIndices = test1, taxaIndices = test4)
test5

testSingle <- externalValidation(clusteringSolutions = cuts,
                                 realClasses = realClasses,
                                 addTaxa = addTaxa)

View(testSingle[[1]])
