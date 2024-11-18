#' Function
#' 
#' 


#' @export
#generic function


#subfunction for extracting indices of clusters
.isolateClusters <- function(solution) {
    #for all clusters
    clustersAll <- lapply(unique(solution), function(x) {
        cluster <- which(test %in% x)
    })
}

#subfunction for extracting indices for given taxa
.isolateRealClasses <- function(realClasses) {
    #for all given taxa
    givenTaxaIndices <- lapply(unique(realClasses), function(x) {
        #get indices of spectra in taxa
        indices
    })
}

#subfunction for extracting indices of higher-level taxa
.extractHigherLevelTaxa <- function(realClasses, addTaxa) {
    #for all higher-level taxa
    addTaxaIndices <- lapply(seq_along(addTaxa@taxa), function(x) {
        #get indices of spectra in taxa
        indices <- which(realClasses %in% addTaxa@subTaxa[[x]])
    })
    #add names
    names(addTaxaIndices) <- addTaxa@taxa
    #return
    return(addTaxaIndices)
}
