#' Function
#' 
#' 

#' @export
getHigherLevelTaxa <- function(taxaDir,
                               names = NULL) {
    #get list of .csv files in folder#
    taxaPaths <- list.files(path = taxaDir,
                            pattern = ".csv",
                            full.names = FALSE)
    #Error if no .csv files in directory#
    if (length(taxaPaths) == 0) {
        stop("No '.csv' files in provided directory")
    }
    #read#
    higherLevelTaxaAll <- lapply(taxaPaths,
                                 function(x) {
        higherLevelTaxa <- .formatHigherLevelTaxa(path = paste0(taxaDir,
                                                                "/",
                                                                x))
    })
    #check for multiple datasets#
    if (length(higherLevelTaxaAll) > 1) {
        #format default names if needed#
        if (length(names) < length(higherLevelTaxaAll)) {
            message(paste("Warning: Dataset names were either not specified,",
                          "or too few dataset names were specified:",
                          "Default names have been assigned instead."))
            names <- taxaPaths
        }
        #convert to class higherLevelTaxaList#
        higherLevelTaxaAll <- higherLevelTaxaList(data = higherLevelTaxaAll,
                                        names = names)
        #return#
        return(higherLevelTaxaAll)
    }
    #otherwise return singular   
    return(higherLevelTaxaAll[[1]]) 
}


#subfunction for loading higher-level taxa data
.formatHigherLevelTaxa <- function(path) {
    #read csv file
    taxaDF <- read.csv(path)
    #isolate parent and sub taxa
    parentTaxa <- colnames(taxaDF)
    subTaxa <- lapply(seq_along(taxaDF),
                      function(x) {
        taxa <- taxaDF[,x]
        taxa <- taxa[nzchar(taxa)]
    })
    #convert to class higherLevelTaxa
    higherLevelTaxa <- higherLevelTaxa(taxa = parentTaxa,
                                       subTaxa = subTaxa)
    #return
    return(higherLevelTaxa)
}