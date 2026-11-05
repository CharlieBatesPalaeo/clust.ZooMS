#' Load Data Describing Higher-Level taxa Present in Datasets
#' 
#' This function reads all '.csv' files in the provided directory,
#'  saving them as [higherLevelTaxa()] objects (within a [higherLevelTaxaList()]
#'  object if there are multiple).
#' 
#' @param taxaDir A path. Should direct to a folder containing ONLY '.csv' files
#'  with higher-level taxa data, all of which will be loaded.  
#' @param names A vector of names for the loaded peak-occurance matrices.
#'  Defaults to NULL (names of original '.csv' files will be used).
#' 
#' @return Object of class [higherLevelTaxa()] or [higherLevelTaxaList()].
#' 
#' @details Loaded '.csv' files should be formatted as follows: \cr
#'  - One column per higher-level taxa. \cr
#'  - For each column, header should be the name of the higher-level taxa. \cr
#'    Subsequent rows should list subtaxa (one per row).
#' 
#' @examples
#' \dontrun{
#' getHigherLevelTaxa(taxaDir = taxaDir)
#' 
#' getHigherLevelTaxa(taxaDir = taxaDir, names = c("dataset1", "dataset2"))
#' }

#' @importFrom utils read.csv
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