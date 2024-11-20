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

#method for multiple datasets

#subfunction for mapping higher-level classes to datasets
.mapAddTaxa <- function(addTaxa, customMapping) {}

#subfunction for extracting indices of clusters
.extractClusters <- function(solution) {
    #for all clusters
    clustersAll <- lapply(unique(solution), function(x) {
        cluster <- which(solution %in% x)
    })
}

#subfunction for extracting indices for given taxa
.extractRealClasses <- function(realClasses) {
    #for all given taxa
    givenTaxaIndices <- lapply(unique(realClasses), function(x) {
        #get indices of spectra in taxa
        indices <- which(realClasses %in% x)
    })
    #add names
    names(givenTaxaIndices) <- unique(realClasses)
    #return
    return(givenTaxaIndices)
}

#subfunction for extracting indices of higher-level taxa
.extractHigherLevelTaxa <- function(realClasses, addTaxa) {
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
taxaInSolution <- function(solutionIndices, taxaIndices) {
    #match vector to fill
    matches <- c()
    #for all clusters
    

}

test1 <- .extractClusters(cuts@solutionsList[[1]]@solutions[[8]])

test2 <- .extractRealClasses(realClasses = realClasses@data[[1]])
test3 <- .extractHigherLevelTaxa(realClasses = realClasses@data[[1]],
                                 addTaxa = addTaxa@data[[1]])
test4 <- c(test2, test3)


testtesttest2 <- .extractRealClasses(realClasses = realClasses@data[[6]])
testtesttest3 <- .extractHigherLevelTaxa(realClasses = realClasses@data[[6]], addTaxa@data[[1]])

testtesttest2
testtesttest3
