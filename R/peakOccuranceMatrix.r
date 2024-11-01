#' S4 class for Peak Occurance Matrix
#' 
#' Contains a single peak-occurance matrix, which must be formatted as follows: \cr
#' - One row per spectra. \cr
#' - First column should contain sample names/codes. \cr
#' - Last column should contain sample identities (filled with "unkown" if not yet identified).
#' - One column per mass peak in-between.

peakOccuranceMatrix <- setClass("peakOccuranceMatrix",
                                 contains = "matrix")
