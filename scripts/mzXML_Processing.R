######################################################
##### Function for Installing Packages if Needed #####
######################################################
prepare_packages <- function(package_list) {
  #For all listed packages#
  lapply(package_list, function(x) {
    #install package if not already installed#
    if (x %in% rownames(installed.packages()) == FALSE) {install.packages(x)}
    #load package#
    library(x, character.only = TRUE)
  })
}

#################################
#####     RUNNING CODE      #####
##### Installs and Loads in #####
#####   Required Packages   #####
#################################
package_list <- c("rstudioapi","cluster", "mclust", "dplyr", "plyr", "permute", "vegan", "stringr", "MALDIquant", "MALDIquantForeign", "parallel")
prepare_packages(package_list = package_list)


######################################################################
#####     Custom Functions for Conversion into Binary Matrix     #####
#####   (A mixture of code written by Andy, Muxin, and Myself)   #####
#####                                                            #####
##### .getRealClass - extracts identifications from folder       #####
#####                 structure (only use for pre-identified)    #####
#####                 samples                                    #####
##### loadSpectra - reads all mzXML files within a directory and #####
#####               extracts metadata for each spectrum          #####
##### monoisotopic - only use as written, dont play around       #####
##### .trimSpectra - set cutoff for min/max mass detection range #####
##### .filterByPeaksOverMZ - removes samples will less than x    #####
#####                        peaks over a given m/z threshold    #####
##### .filterByTotalPeaks - removes samples will less than a     #####
#####                       given percentage of the mean number  #####
####                        of peaks                             #####
##### processSprecrtra - master function for processing and      #####
#####                    filtering spectra                       #####
##### .spectraListToMatrix - Converts a list of spectra into a   #####
#####                        matrix recording the peaks present  #####
#####                        in each spectrum with options for   #####
#####                        converting to binary and including  #####
#####                        known classes                       #####
##### .removeUbiquitousPeaks - Removes peaks present in all      #####
#####                          spectra from a matrix             #####
##### convertToMatrix - master function for conversion into      #####
#####                   a matrix                                 #####
##### .subsetDataset - take a subset of the whole dataset (used  #####
#####                  for testing of clustering methods)        #####
######################################################################
.getRealClass <- function(spectraList, spectraLocation) {
  #get unique classes#
  unique <- list.dirs(path = spectraLocation, full.names = FALSE, recursive = FALSE)
  #Apply to all spectra#
  classList <- unlist(lapply(spectraList, function(x) {
    #get file directory#
    file <- data.frame(path = unlist(strsplit(x@metaData[["file"]],"\\\\")))
    #get matching class#
    class <- as.character(filter(file, grepl(paste(unique, collapse = "|"), path)))
  }))
}

loadSpectra <- function(spectraLocation, datasetName, preIdentified) {
  #Load spectra#
  spectraList <- importMzXml(paste0(spectraLocation,"\\",datasetName))
  #MetaData#
  metaData <- data.frame(FilePath = unlist(lapply(spectraList, function(x) {return(x@metaData[["file"]])}))) #file names#
  if (preIdentified == TRUE) {
    metaData <- cbind(metaData, Class = .getRealClass(spectraList = spectraList, spectraLocation = spectraLocation))
  } else {
    metaData <- cbind(metaData, Class = "Unknown")   
  }
  #save in global environment#
  assign("spectraList", spectraList, envir = .GlobalEnv)
  assign("metaData", metaData, envir = .GlobalEnv)
}

monoisotopic <- function(x, y, size=3L:10L, ...) {
  if (length(x) && length(x) == length(y)) {
    pattern <- lapply(sort.int(size, decreasing=TRUE),
                      function(s).monoisotopicPattern(x=x, y=y, size=s, ...))
    upattern <- .unlist(pattern)
    upattern[duplicated(upattern)] <- NA_real_
    upattern <- relist(upattern, pattern)
    sort.int(.unlist(lapply(upattern,
                            function(p)p[1L, !is.na(colSums(p))])))
  }
  else {
    double()
  }
}

.trimSpectra <- function(spectraList, minBound, maxBound) {
  #Apply to all Samples#
  newList <- lapply(1:length(spectraList), function(x) {
    #Get mass values to remove#
    remove <- spectraList[[x]]@mass[spectraList[[x]]@mass < minBound | spectraList[[x]]@mass > maxBound]
    
    #Create New Spectra with #
    trimmedSpectra <- spectraList[[x]][!spectraList[[x]]@mass %in% remove]
    return(trimmedSpectra)
  })
  return(newList)
}

.filterByPeaksOverMZ <- function(spectraList, threshold, cut_off) {
  #Apply to all spectra#
  spectraListFiltered <- sapply(seq_along(1:length(spectraList)), function(x) {
    spectra <- x
    #get peaks above threshold#
    peaksOverMZ <- spectraList[[x]]@mass[spectraList[[x]]@mass > threshold]
    #filter by cut-off#
    if (length(peaksOverMZ) > cut_off) {
      spectra <- NULL
    }
    return(spectra)
  })
  #Remove null values#
  spectraListFiltered <- spectraListFiltered[-which(sapply(spectraListFiltered, is.null))]
  print(spectraListFiltered)
  return(spectraListFiltered)
}

.filterByTotalPeaks <- function(spectraList, cut_off) {
  #Calculate cut-off#
  minimumPeaks <- mean(sapply(spectraList, function(x) {return(length(x@mass))})) * cut_off
  #Apply to all spectra#
  spectraListFiltered <- sapply(seq_along(1:length(spectraList)), function(x) {
    spectra <- x
    #get total number of peaks#
    peakTotal <- length(spectraList[[x]]@mass)
    #Filter by cut-off#
    if (peakTotal > minimumPeaks) {
      spectra <- NULL
    }
    return(spectra)
  })
  #Remove null values#
  spectraListFiltered <- spectraListFiltered[-which(sapply(spectraListFiltered, is.null))]
  print(spectraListFiltered)
  return(spectraListFiltered)
}

processSpectra <- function(spectraList, intTransMethod, smoothIntMethod, smoothIntHalfWindow,PeakDetectMethod, PeakDetectHalfWindow, peakDetectSNR, trimMin, trimMax, filterOverMZThreshold, filterOverMZCutoff, filterTotalPeaksThreshold) {
  #Intensity Transform#
  print("Performing Intensity Transformation")
  processedSpectra <- transformIntensity(spectraList, method=intTransMethod)

  #Smoothing Data#
  print("Smoothing Data")
  processedSpectra <- smoothIntensity(processedSpectra, method = smoothIntMethod, halfWindowSize = smoothIntHalfWindow)

  #Baseline Removal#
  print("Removing Baselines")
  processedSpectra <- removeBaseline(processedSpectra, method = "SNIP",iterations = 100)
  
  #Calibration and Alignment#
  print("Calibrating Intensity")
  processedSpectra <- calibrateIntensity(processedSpectra,method = "TIC")
  
  print("Aligning Spectra")
  processedSpectra <- alignSpectra(processedSpectra, halfWindowSize = 20, SNR = 2, tolerance = 0.002, warpingMethod = "lowess")
  
  #Peak Detection#
  print("Detecting Peaks")
  processedSpectraPeaks <- detectPeaks(processedSpectra, method = PeakDetectMethod,halfWindowSize = PeakDetectHalfWindow, SNR = peakDetectSNR)
  
  #Filtering for Monoisotopic Peaks#
  processedSpectra <- monoisotopic(processedSpectraPeaks,chargeState=1.3, tolerance=1,intensityTolerance=1.0,referenceTable=averagineTable)

  #Trimming Spectra#
  print("Trimming Spectra")
  processedSpectra <- .trimSpectra(spectraList = processedSpectra, minBound = trimMin, maxBound = trimMax)
  
  #Filtering Spectra#
  print("Filtering out Poor Quality Samples")
  filteredOverMZ <- .filterByPeaksOverMZ(spectraList = processedSpectra, threshold = filterOverMZThreshold, cut_off = filterOverMZCutoff)
  filteredTotalPeaks <- .filterByTotalPeaks(spectraList = processedSpectra, cut_off = filterTotalPeaksThreshold)
  #remove spectra in either list#
  remove <- unlist(union(filteredOverMZ, filteredTotalPeaks))
  if (is.null(remove) == FALSE) {
    processedSpectra <- processedSpectra[-remove] 
  }
  
  #Return processed and Filtered Spectra List#
  print("Finished!")
  return(list("Spectra" = processedSpectra, "Excluded" = remove))
}

.spectraListToMatrix <- function(binnedSpectraList, metaData, convertBinary, insertClass, excludedSamples) {
  #Convert to Intensity Matrix#
  matrix <- intensityMatrix(binnedSpectraList)
  #If convertBinary == TRUE, intensity -> 1#
  if (convertBinary == TRUE) {
    matrix <- matrix/matrix
  }
  #NA -> 0#
  matrix[is.na(matrix)] <- 0
  #Convert to Dataframe#
  df <- as.data.frame(matrix)
  #Insert Metadata#
  if (is.null(excludedSamples) == FALSE) {
    metaData <- metaData[-excludedSamples,]
  }
  row.names(df) <- metaData[,1] #file paths as rownames#
  if (insertClass == TRUE) { #If insertClass == TRUE, 'class' column = pre-identified class#
    df$Class <- metaData[,2] 
  } else {
    df$Class <- 'Unknown'
  }
  return(df)
}

.removeUbiquitousPeaks <- function(binaryMatrix) {
  #get list of ubiquitous peaks#
  ubiquitous <- lapply(2:(ncol(binaryMatrix)-1), function(x) {
    if (length(unique(binaryMatrix[,x])) == 1) {
      return(colnames(binaryMatrix)[x])
    }
  })
  #Remove NULL Values#
  ubiquitous <- ubiquitous[!sapply(ubiquitous, is.null)]
  #Remove Ubiquitous Peaks#
  binaryNew <- binaryMatrix[,!(names(binaryMatrix) %in% ubiquitous)]
}

convertToMatrix <- function(spectraList, binPeaksTol, metaData, excludedSamples, lowFreqCutOff, convertBinary, insertClass) {
  #Peak Binning#
  print("Binning Peaks")
  binnedPeaks <- binPeaks(spectraList, tolerance = binPeaksTol, method = "strict")
  binnedPeaks <- filterPeaks(binnedPeaks, minNumber = lowFreqCutOff)
  
  #Conversion to Binary Matrix#
  print("Converting to Binary Matrix")
  df <- .spectraListToMatrix(binnedSpectraList = binnedPeaks, metaData = metaData, convertBinary = convertBinary, insertClass = insertClass, excludedSamples = excludedSamples)
  
  #Removal of Uninformative Columns#
  print("Removing Uninformative Peaks")
  df <- .removeUbiquitousPeaks(binaryMatrix = df)
  print("Removing Low Frequency Peaks")
  return(df)
}

saveMatrix <- function(matrix, fileName, fileType, matrixDestination) {
  #write directory to save Matrix to#
  filestring<-paste(matrixDestination,"\\",fileName,fileType,sep='')
  #Save#
  write.csv(matrix,filestring)
}

.subsetDataset <- function(spectraList, metaData) {
  #random subset size (between No. of samples and No. of samples / 2)#
  n <- sample(round(length(spectraList)/2),1)
  #subset WITHOUT replacement#
  remove <- sample(length(spectraList), n, replace = FALSE)
  subset <- spectraList[-remove]
  subsetMetaData <- metaData[-remove,]
  return(list("subset" = subset, "metaData" = subsetMetaData))
}

processWithSubset <- function(subsetNo, coreNo, spectraList, metaData, intTransMethod ,smoothIntMethod, smoothIntHalfWindow, PeakDetectMethod, PeakDetectHalfWindow, peakDetectSNR, trimMin, trimMax, filterOverMZThreshold, filterOverMZCutoff, filterTotalPeaksThreshold, lowFreqCutOff, binPeaksTol, convertBinary, insertClass, fileName, fileType, matrixDestination) {
  #Set-up for Running in Parallel#
  clust <- makeCluster(coreNo)
  clusterExport(clust,  #Import any functions and objects that will be used#
                varlist = c("subsetNo",
                "spectraList",
                "metaData",
                "averagineTable",
                "intTransMethod",
                "smoothIntMethod",
                "smoothIntHalfWindow",
                "PeakDetectMethod",
                "PeakDetectHalfWindow",
                "peakDetectSNR",
                "trimMin",
                "trimMax",
                "filterOverMZThreshold",
                "filterOverMZCutoff",
                "filterTotalPeaksThreshold",
                "binPeaksTol",
                "lowFreqCutOff",
                "convertBinary",
                "insertClass",
                "fileName",
                "fileType",
                "matrixDestination",
                "processSpectra",
                "transformIntensity",
                "smoothIntensity",
                "removeBaseline",
                "calibrateIntensity",
                "alignSpectra",
                "detectPeaks",
                "monoisotopic",
                ".trimSpectra",
                ".filterByPeaksOverMZ",
                ".filterByTotalPeaks",
                "convertToMatrix",
                ".spectraListToMatrix",
                ".removeUbiquitousPeaks",
                ".filterLowFreqPeaks",
                "saveMatrix",
                ".subsetDataset",
                ".pseudoCluster",
                "snr",
                ".isotopicScore",
                "binPeaks",
                "intensityMatrix"),
                envir=environment())
  #Run in Parallel to Minimize Running Time#
  parLapply(clust, 1:subsetNo, function(x) {
    #Subset Dataset#
    subset <- .subsetDataset(spectraList = spectraList, metaData = metaData)
    #Process Spectra#
    subsetProcessed <- processSpectra(spectraList = subset$subset, intTransMethod = intTransMethod, smoothIntMethod = smoothIntMethod, smoothIntHalfWindow = smoothIntHalfWindow, PeakDetectMethod = PeakDetectMethod, PeakDetectHalfWindow = PeakDetectHalfWindow, peakDetectSNR = peakDetectSNR, trimMin = trimMin, trimMax = trimMax, filterOverMZThreshold = filterOverMZThreshold, filterOverMZCutoff = filterOverMZCutoff, filterTotalPeaksThreshold = filterTotalPeaksThreshold)
    #Convert to Matrix#
    subsetMatrix <- convertToMatrix(spectraList = subsetProcessed$Spectra, binPeaksTol = binPeaksTol, metaData = subset$metaData, excludedSamples = subsetProcessed$Excluded, lowFreqCutOff = lowFreqCutOff, convertBinary = convertBinary, insertClass = insertClass)
    #Save Matrix#
    saveMatrix(matrix = subsetMatrix, fileName = paste0(fileName, "_Subset_",x), fileType = fileType, matrixDestination = matrixDestination)
  })
  stopCluster(clust)
}


##########################################################
#####                RUNNING CODE                    #####
#####     Converts list of spectra (from folder)     #####
##### into a binary matrix recording peak occurances #####
##########################################################

#setting base directory#
baseDir <- str_remove(dirname(getSourceEditorContext()$path), "/scripts")
setwd(baseDir)

#Load averagine table for monoisotopic method#
include_dir <- "codeFromGibb"
lapply(list.files(include_dir, pattern="^.*\\.R$", full.names=TRUE), source)
load(file.path(include_dir,"\\averagineTable.RData"))

################
###Parameters###
################

#Accessing and Saving Data#
spectraLocation <- "data\\rawData"
datasetName <- "Fish"
matrixDestination <- "data\\binaryMatrices"
fileName <- "binaryMatrix"
fileType <- ".csv"

#MetaData#
preIdentified <- TRUE #TRUE / FALSE#

#Intensity Transformation#
intTransMethod <- "sqrt"

#Smoothing#
smoothIntMethod <- "SavitzkyGolay"
smoothIntHalfWindow <- 10

#Baseline Removal#
baseRemMethod <- "SNIP"
baseRemIter <- 100

#Peak Detection#
PeakDetectMethod <- "MAD"
PeakDetectHalfWindow <- 20
peakDetectSNR <- 4

#Trimming#
trimMin <- 800
trimMax <- 3200

#Filtering#
filterOverMZThreshold <- 1500
filterOverMZCutoff <- 10
filterTotalPeaksThreshold <- 0.6

#Peak Binning#
binPeaksTol <- 0.0015

#Conversion to Matrix#
lowFreqCutOff <- 1 # peaks in < lowFreqCutOff samples will be removed
convertBinary = TRUE
insertClass = TRUE

###############
###Execution###
###############

#Load Spectra#
loadSpectra(spectraLocation = spectraLocation,
            datasetName = datasetName,
            preIdentified = TRUE)
  
#Process and Filter Spectra#
processedSpectra <- processSpectra(spectraList = spectraList,
                                   intTransMethod = intTransMethod,
                                   smoothIntMethod = smoothIntMethod,
                                   smoothIntHalfWindow = smoothIntHalfWindow,
                                   PeakDetectMethod = PeakDetectMethod,
                                   PeakDetectHalfWindow = PeakDetectHalfWindow,
                                   peakDetectSNR = peakDetectSNR,
                                   trimMin = trimMin,
                                   trimMax = trimMax,
                                   filterOverMZThreshold = filterOverMZThreshold,
                                   filterOverMZCutoff = filterOverMZCutoff,
                                   filterTotalPeaksThreshold = filterTotalPeaksThreshold)

#Convert to Matrix#
binaryMatrix <- convertToMatrix(spectraList = processedSpectra$Spectra,
                                binPeaksTol = binPeaksTol,
                                metaData = metaData,
                                excludedSamples = processedSpectra$Excluded,
                                lowFreqCutOff = lowFreqCutOff,
                                convertBinary = convertBinary,
                                insertClass = insertClass)

#Saving Matrix#
saveMatrix(matrix = binaryMatrix,
           fileName = fileName,
           fileType = fileType,
           matrixDestination = matrixDestination)


########################################################################
#####                        RUNNING CODE                          #####
##### With Sub-setting of Dataset (usually for testing algorithms) #####
########################################################################

###########################
###Additional Parameters###
###########################

subsetNo <- 2
coreNo <- 4 #make sure you leave at least one core free for the rest of your PC. Use 'detectCores()' to see how many cores your CPU has if you're not sure#

###############
###Execution###
###############
processWithSubset(subsetNo = subsetNo,
                  coreNo = coreNo,
                  spectraList = spectraList,
                  metaData = metaData,
                  intTransMethod = intTransMethod,
                  smoothIntMethod = smoothIntMethod,
                  smoothIntHalfWindow = smoothIntHalfWindow,
                  PeakDetectMethod = PeakDetectMethod,
                  PeakDetectHalfWindow = PeakDetectHalfWindow,
                  peakDetectSNR = peakDetectSNR,
                  trimMin = trimMin,
                  trimMax = trimMax,
                  filterOverMZThreshold = filterOverMZThreshold,
                  filterOverMZCutoff = filterOverMZCutoff,
                  filterTotalPeaksThreshold = filterTotalPeaksThreshold,
                  binPeaksTol = binPeaksTol,
                  lowFreqCutOff = lowFreqCutOff,
                  convertBinary = convertBinary,
                  insertClass = insertClass,
                  fileName = fileName,
                  fileType = fileType,
                  matrixDestination = matrixDestination)