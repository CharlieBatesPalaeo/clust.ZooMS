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
    message(paste0("ERROR: 'clusteringSolutions', 'realClasses', and ",
                  "'addTaxa' must be of classes ",
                  "\n",
                  "       'clusteringSolutions'/'clusteringSolutionList', ",
                  "'spectraLabels'/'spectraLabelsList' ",
                  "\n",
                  "        and 'higherLevelTaxa'/'higherLevelTaxaList' respectively."))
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
    #combine into one df
    matchesAllDF <- .combineValidationResults(validationResults = matchesAll,
                                              datasetNames = clusteringSolutions@names) 
    #return
    return(matchesAllDF)
})

#method for multiple datasets (multiple higher-level taxa files)
setMethod("externalValidation",
          signature = c(clusteringSolutions = "clusteringSolutionsList",
                        realClasses = "spectraLabelsList",
                        addTaxa = "higherLevelTaxaList"),
          definition = function(clusteringSolutions,
                                realClasses,
                                addTaxa,
                                customMapping) {
    #if customMapping = NULL
    if (is.null(customMapping) == TRUE) {
        #stop if incorrect number of addTaxa files
        if (length(addTaxa@names) != length(clusteringSolutions@names)) {
            stop(paste0("ERROR: If mapping of higher-level taxa files is not ",
            "specified, you must supply either one file (same for all datasets) ",
            "\n",
            "  OR one file for each dataset."))
        }
        #reformat
        customMapping <- rep(1:length(addTaxa@names))
        #record names
        names <- addTaxa@names
    #if customMapping != NULL
    } else {
        #error if incorrect length
        if (length(customMapping) != length(clusteringSolutions@names)) {
            stop(paste0("ERROR: customMapping must specify the higher-level ",
                        "taxa file to use for every dataset"))
        }
        #record addTaxa names
        names <- addTaxa@names
        #map addTaxa to datasets
        addTaxa <- lapply(customMapping,
                        function(x) {
            #return specified higherLevelTaxa object
            return(addTaxa@data[[x]])
        })
        addTaxa <- higherLevelTaxaList(data = addTaxa,
                                    names = clusteringSolutions@names)
    }
    ##match clusters to taxa
    #for all datasets
    matchesAll <- lapply(seq_along(clusteringSolutions@solutionsList),
                         function(x) {
        #get present taxa
         matches <- externalValidation(clusteringSolutions = clusteringSolutions@solutionsList[[x]],
                                       realClasses = realClasses@data[[x]],
                                       addTaxa = addTaxa@data[[x]])
    })
    #combine results according to mapping
    matchesAllDFs <- lapply(unique(customMapping), function(x) {
        matchesAllDF <- .combineValidationResults(validationResults = matchesAll[customMapping == x],
                                                  datasetNames = clusteringSolutions@names[customMapping == x])
    })
    #names
    names(matchesAllDFs) <- names
    #return
    return(matchesAllDFs)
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

#subfunction for combining validation results that share higher-level taxa data
.combineValidationResults <- function(validationResults,
                                      datasetNames) {
    #merge
    mergedResults <- validationResults %>% reduce(left_join, by = "taxa")
    #summarise results
    summary <- sapply(1:nrow(mergedResults),
                      function(x) {
        noNames <- mergedResults %>% select_if(is.numeric)
        matches <- sum(noNames[x,is.na(noNames[x,]) == FALSE])
        outOf <- length(noNames[x,is.na(noNames[x,]) == FALSE])
        return(paste0(matches,
                      "/",
                      outOf))
    })
    #column names
    colnames(mergedResults) <- c("taxa", datasetNames)
    #add summary
    mergedResults <- cbind(mergedResults, All = summary)
    #return
    return(mergedResults)
}