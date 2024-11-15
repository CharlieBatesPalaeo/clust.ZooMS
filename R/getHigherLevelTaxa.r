#' Function
#' 
#' 

#' @export
getHigherLevelTaxa <- function(taxaDir,
                                names = NULL)


#subfunction for loading higher-level taxa data
.formatHigherLevelTaxa <- function(path) {
    #read csv file
    taxa <- read.csv(path)
    #convert to named list

}