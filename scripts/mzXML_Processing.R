######################################################
##### Function for Installing Packages if Needed #####
######################################################
prepare_packages <- function(package_list) {
  #For all listed packages#
  lapply(package_list,
         function(x) {
    #install package if not already installed#
    if (x %in% rownames(installed.packages()) == FALSE) {
        install.packages(x)
    }
    #load package#
    library(x,
            character.only = TRUE)
  })
}


#################################
#####     RUNNING CODE      #####
##### Installs and Loads in #####
#####   Required Packages   #####
#################################
package_list <- c("cluster",
                  "mclust",
                  "dplyr",
                  "plyr",
                  "permute",
                  "vegan",
                  "stringr",
                  "MALDIquant",
                  "MALDIquantForeign",
                  "parallel",
                  "rstudioapi")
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
.getRealClass <- function(spectraList,
                          spectraLocation,
                          datasetName) {
  #get unique classes#
  unique <- list.dirs(path = paste0(spectraLocation,"\\",datasetName),
                      full.names = FALSE,
                      recursive = FALSE)
  #Apply to all spectra#
  classList <- unlist(lapply(spectraList,
                             function(x) {
    #get file directory#
    file <- data.frame(path = unlist(strsplit(x@metaData[["file"]],
                                              "\\\\")))
    #get matching class#
    class <- as.character(filter(file,
                                 grepl(paste(unique,
                                             collapse = "|"),
                                       path)))
  }))
}

loadSpectra <- function(spectraLocation,
                        datasetName,
                        preIdentified = "FALSE") {
  #Load spectra#
  spectraList <- importMzXml(paste0(spectraLocation,"\\",datasetName))
  #MetaData#
  metaData <- data.frame(FilePath = unlist(lapply(spectraList,
                                                  function(x) {return(x@metaData[["file"]])}))) #file names#
  if (preIdentified == TRUE) {
    metaData <- cbind(metaData,
                      Class = .getRealClass(spectraList = spectraList,
                                            spectraLocation = spectraLocation,
                                            datasetName = datasetName))
  } else {
    metaData <- cbind(metaData,
                      Class = "Unknown")   
  }
  #save in global environment#
  assign("spectraList",
         spectraList,
         envir = .GlobalEnv)
  assign("metaData",
         metaData,
         envir = .GlobalEnv)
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

.trimSpectra <- function(spectraList,
                         minBound,
                         maxBound) {
  #Apply to all Samples#
  newList <- lapply(1:length(spectraList),
                    function(x) {
    #Get mass values to remove#
    remove <- spectraList[[x]]@mass[spectraList[[x]]@mass < minBound |
                                    spectraList[[x]]@mass > maxBound]
    #Create New Spectra with #
    trimmedSpectra <- spectraList[[x]][!spectraList[[x]]@mass %in% remove]
    return(trimmedSpectra)
  })
  return(newList)
}


.findMatrixPeaks <- function(mzValues,
                             matrixList, tolerance) {
  #list of peaks to remove#
  remove <- c()
  #for every peak#
  for (i in 1:length(mzValues)) {
    #for each matrix peak#
    for (x in 1:length(matrixList)) {
      #check if peaks are equal within given tolerance#  
      isMatrix <- isTRUE(all.equal(mzValues[i],
                                   matrixList[x],
                                   tolerance = tolerance,
                                   scale = 1))
      #add to 'remove' if so#                             
      if (isMatrix == TRUE) {
        remove <- append(remove,
                         i)
      }
    }
  }
  return(remove)
}

.removeMatrixPeaks <- function(spectraList,
                               matrixList,
                               tolerance) {
  #apply to all spectra#
  spectraListNoMatrix <- lapply(spectraList,
                                function(x) {
    #get peaks to remove#
    remove <- .findMatrixPeaks(mzValues = x@mass,
                               matrixList = matrixList,
                               tolerance = tolerance)
    #remove peaks (doesn't run if no peaks to remove as this would remove all peaks)#
    if (length(remove) > 0) {
      x <- x[-c(remove)]
    } 
    #return filtered spectrum#
    return(x)
  })
  #return list of filtered spectra#
  return(spectraListNoMatrix)
}

.filterByPeaksOverMZ <- function(spectraList,
                                 threshold,
                                 cut_off) {
  #Apply to all spectra#
  spectraListFiltered <- sapply(seq_along(1:length(spectraList)),
                                          function(x) {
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
  spectraListFiltered <- spectraListFiltered[-which(sapply(spectraListFiltered, 
                                                           is.null))]
  print(spectraListFiltered)
  return(spectraListFiltered)
}

.filterByTotalPeaks <- function(spectraList,
                                cut_off) {
  #Calculate cut-off#
  minimumPeaks <- mean(sapply(spectraList,
                              function(x) {
                                return(length(x@mass))
                              })) * cut_off
  #Apply to all spectra#
  spectraListFiltered <- sapply(seq_along(1:length(spectraList)),
                                function(x) {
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
  spectraListFiltered <- spectraListFiltered[-which(sapply(spectraListFiltered,
                                                           is.null))]
  print(spectraListFiltered)
  return(spectraListFiltered)
}

processSpectra <- function(spectraList,
                           matrixList = NULL,
                           intTransMethod = "sqrt",
                           smoothIntMethod = "SavitzkyGolay",
                           smoothIntHalfWindow = 10,
                           baseRemMethod = "SNIP",
                           baseMemIter = 100,
                           intCalMethod = "TIC",
                           alignMethod = "lowess",
                           alignHalfWindow = 20,
                           alignSNR = 2,
                           alignTol = 0.002,
                           PeakDetectMethod = "MAD",
                           PeakDetectHalfWindow = 20,
                           peakDetectSNR = 4,
                           trimMin = 800,
                           trimMax = 3200,
                           remMatrixTolerance = 0.2,
                           filterOverMZThreshold = 1500,
                           filterOverMZCutoff = 10,
                           filterTotalPeaksThreshold = 0.6) {
  #Intensity Transform#
  message("Performing Intensity Transformation")
  processedSpectra <- transformIntensity(spectraList,
                                         method=intTransMethod)

  #Smoothing Data#
  message("Smoothing Data")
  processedSpectra <- smoothIntensity(processedSpectra,
                                      method = smoothIntMethod,
                                      halfWindowSize = smoothIntHalfWindow)

  #Baseline Removal#
  message("Removing Baselines")
  processedSpectra <- removeBaseline(processedSpectra,
                                     method = baseRemMethod,
                                     iterations = baseMemIter)
  
  #Calibration and Alignment#
  message("Calibrating Intensity")
  processedSpectra <- calibrateIntensity(processedSpectra,
                                         method = intCalMethod)
  
  message("Aligning Spectra")
  processedSpectra <- alignSpectra(processedSpectra,
                                   halfWindowSize = alignHalfWindow,
                                   SNR = alignSNR,
                                   tolerance = alignTol,
                                   warpingMethod = alignMethod)
  
  #Peak Detection#
  message("Detecting Peaks")
  processedSpectraPeaks <- detectPeaks(processedSpectra,
                                       method = PeakDetectMethod,
                                       halfWindowSize = PeakDetectHalfWindow,
                                       SNR = peakDetectSNR)
  
  #Filtering for Monoisotopic Peaks#
  processedSpectra <- monoisotopic(processedSpectraPeaks,
                                   chargeState=1.3,
                                   tolerance=1,
                                   intensityTolerance=1.0,
                                   referenceTable=averagineTable)

  #Trimming Spectra#
  message("Trimming Spectra")
  processedSpectra <- .trimSpectra(spectraList = processedSpectra,
                                   minBound = trimMin,
                                   maxBound = trimMax)
  
  ##Filtering Spectra##
  #Matrix Peaks#
  if (is.null(matrixList) == FALSE) {
    message("Filtering out Matrix Peaks")
    processedSpectra <- .removeMatrixPeaks(spectraList = processedSpectra,
                                           matrixList = matrixList,
                                           tolerance = remMatrixTolerance)
  }
  #Poor-Quality Samples#
  message("Filtering out Poor Quality Samples")
  filteredOverMZ <- .filterByPeaksOverMZ(spectraList = processedSpectra,
                                         threshold = filterOverMZThreshold,
                                         cut_off = filterOverMZCutoff)
  filteredTotalPeaks <- .filterByTotalPeaks(spectraList = processedSpectra,
                                            cut_off = filterTotalPeaksThreshold)
  #remove spectra in either list#
  remove <- unlist(union(filteredOverMZ,
                         filteredTotalPeaks))
  if (is.null(remove) == FALSE) {
    processedSpectra <- processedSpectra[-remove] 
  }
  
  #Return processed and Filtered Spectra List#
  message("Finished!")
  return(list("Spectra" = processedSpectra,
              "Excluded" = remove))
}


.spectraListToMatrix <- function(binnedSpectraList,
                                 metaData,
                                 convertBinary,
                                 insertClass,
                                 excludedList) {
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
  if (is.null(excludedList) == FALSE) {
    metaData <- metaData[-excludedList,]
  }
  #file paths as rownames#
  row.names(df) <- metaData[,1]
  #If insertClass == TRUE, 'class' column = pre-identified class#
  if (insertClass == TRUE) {
    df$Class <- metaData[,2] 
  } else {
    df$Class <- 'Unknown'
  }
  return(df)
}

.removeUbiquitousPeaks <- function(binaryMatrix) {
  #get list of ubiquitous peaks#
  ubiquitous <- lapply(2:(ncol(binaryMatrix)-1),
                       function(x) {
    if (length(unique(binaryMatrix[,x])) == 1) {
      return(colnames(binaryMatrix)[x])
    }
  })
  #Remove NULL Values#
  ubiquitous <- ubiquitous[!sapply(ubiquitous,
                                   is.null)]
  #Remove Ubiquitous Peaks#
  binaryNew <- binaryMatrix[,!(names(binaryMatrix) %in% ubiquitous)]
}

convertToMatrix <- function(spectraList,
                            metaData,
                            binPeaksTol = 0.0015,
                            binPeaksMethod = "strict",
                            lowFreqCutOff = 1,
                            convertBinary = FALSE,
                            insertClass = FALSE) {
  #Peak Binning#
  message("Binning Peaks")
  binnedPeaks <- binPeaks(spectraList[[1]],
                          tolerance = binPeaksTol,
                          method = binPeaksMethod)
  binnedPeaks <- filterPeaks(binnedPeaks, 
                             minNumber = lowFreqCutOff)
  
  #Conversion to Binary Matrix#
  message("Converting to Binary Matrix")
  df <- .spectraListToMatrix(binnedSpectraList = binnedPeaks,
                             metaData = metaData,
                             convertBinary = convertBinary,
                             insertClass = insertClass,
                             excludedList = spectraList[[2]])
  
  #Removal of Uninformative Columns#
  message("Removing Uninformative Peaks")
  df <- .removeUbiquitousPeaks(binaryMatrix = df)
  message("Removing Low Frequency Peaks")
  return(df)
}

saveMatrix <- function(matrix,
                       fileName,
                       fileType = ".csv",
                       matrixDestination) {
  #write directory to save Matrix to#
  filestring<-paste(matrixDestination,
                    "\\",fileName,
                    fileType,
                    sep='')
  #Save#
  write.csv(matrix,
            filestring)
}

.subsetDataset <- function(spectraList,
                           metaData) {
  #random subset size (between No. of samples and No. of samples / 2)#
  n <- sample(round(length(spectraList)/2),
                    1)
  #subset WITHOUT replacement#
  remove <- sample(length(spectraList),
                   n,
                   replace = FALSE)
  subset <- spectraList[-remove]
  subsetMetaData <- metaData[-remove,]
  return(list("subset" = subset,
              "metaData" = subsetMetaData))
}

processWithSubset <- function(subsetNo,
                              coreNo,
                              spectraList,
                              metaData,
                              matrixList = NULL,
                              intTransMethod = "sqrt",
                              smoothIntMethod = "SavitzkyGolay",
                              smoothIntHalfWindow = 10,
                              baseRemMethod = "SNIP",
                              baseMemIter = 100,
                              intCalMethod = "TIC",
                              alignMethod = "lowess",
                              alignHalfWindow = 20,
                              alignSNR = 2,
                              alignTol = 0.002,
                              PeakDetectMethod = "MAD",
                              PeakDetectHalfWindow = 20,
                              peakDetectSNR = 4,
                              trimMin = 800,
                              trimMax = 3200,
                              remMatrixTolerance = 0.2,
                              filterOverMZThreshold = 1500,
                              filterOverMZCutoff = 10,
                              filterTotalPeaksThreshold = 0.6,
                              binPeaksTol = 0.0015,
                              binPeaksMethod = "strict",
                              lowFreqCutOff = 1,
                              convertBinary = FALSE,
                              insertClass = FALSE,
                              fileName,
                              fileType = ".csv",
                              matrixDestination) {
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
                "baseRemMethod",
                "baseMemIter",
                "intCalMethod",
                "alignMethod",
                "alignHalfWindow",
                "alignSNR",
                "alignTol",
                "PeakDetectMethod",
                "PeakDetectHalfWindow",
                "peakDetectSNR",
                "trimMin",
                "trimMax",
                "remMatrixTolerance",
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
                "filterPeaks",
                "saveMatrix",
                ".subsetDataset",
                ".pseudoCluster",
                "snr",
                ".isotopicScore",
                "binPeaks",
                "intensityMatrix"),
                envir=environment())
  #Run in Parallel to Minimize Running Time#
  parLapply(clust,
            1:subsetNo,
            function(x) {
    #Subset Dataset#
    subset <- .subsetDataset(spectraList = spectraList,
                             metaData = metaData)
    #Process Spectra#
    subsetProcessed <- processSpectra(spectraList = subset$subset,
                                      intTransMethod = intTransMethod,
                                      smoothIntMethod = smoothIntMethod,
                                      smoothIntHalfWindow = smoothIntHalfWindow,
                                      baseRemMethod = baseRemMethod,
                                      baseMemIter = baseMemIter,
                                      intCalMethod = intCalMethod,
                                      alignMethod = alignMethod,
                                      alignHalfWindow = alignHalfWindow,
                                      alignSNR = alignSNR,
                                      alignTol = alignTol,
                                      PeakDetectMethod = PeakDetectMethod,
                                      PeakDetectHalfWindow = PeakDetectHalfWindow,
                                      peakDetectSNR = peakDetectSNR,
                                      trimMin = trimMin,
                                      trimMax = trimMax,
                                      remMatrixTolerance = remMatrixTolerance,
                                      filterOverMZThreshold = filterOverMZThreshold,
                                      filterOverMZCutoff = filterOverMZCutoff,
                                      filterTotalPeaksThreshold = filterTotalPeaksThreshold)
    #Convert to Matrix#
    subsetMatrix <- convertToMatrix(spectraList = subsetProcessed,
                                    binPeaksTol = binPeaksTol,
                                    metaData = subset$metaData,
                                    lowFreqCutOff = lowFreqCutOff,
                                    convertBinary = convertBinary,
                                    insertClass = insertClass)
    #Save Matrix#
    saveMatrix(matrix = subsetMatrix,
               fileName = paste0(fileName, "_Subset_",x),
               fileType = fileType,
               matrixDestination = matrixDestination)
  })
  stopCluster(clust)
}
#######################################################################################################################

##########################################################
#####                RUNNING CODE                    #####
#####     Converts list of spectra (from folder)     #####
##### into a binary matrix recording peak occurances #####
##########################################################

#setting base directory#
baseDir <- str_remove(dirname(getSourceEditorContext()$path),
                      "/scripts")
setwd(baseDir)

#Load averagine table for monoisotopic method#
include_dir <- "codeFromGibb"
lapply(list.files(include_dir,
                  pattern="^.*\\.R$",
                  full.names=TRUE),
       source)
load(file.path(include_dir,
               "\\averagineTable.RData"))

################
###Parameters###
################

#Directories and Names for reading and Writing Data#
#Accessing and Saving Data#
spectraLocation <- "data\\rawData"
datasetName <- "Fish"
matrixDestination <- "data\\matrices"
fileName <- "binaryMatrixFish"
fileType <- ".csv"

#List of Matrix Peaks#
matrixList <- c(1476.1,
                1277.1,
                1271.1,
                1066.1,
                1060.1,
                1044.1,
                997.1,
                991.1,
                936.1,
                920.1,
                893.1,
                877.1,
                871.1,
                861.1,
                855.1,
                833.1)

###############
###Execution###
###############

#Load Spectra#
loadSpectra(spectraLocation = paste0(baseDir,
                                     "\\",
                                     spectraLocation),
            datasetName = datasetName,
            preIdentified = TRUE)

#Process and Filter Spectra#
processedSpectra <- processSpectra(spectraList = spectraList)#,
                                   #matrixList = matrixList, remMatrixTolerance = 0.3) 

#Convert to Matrix#
binaryMatrix <- convertToMatrix(spectraList = processedSpectra,
                                metaData = metaData,
                                convertBinary = TRUE,
                                insertClass = TRUE)

#Saving Matrix#
saveMatrix(matrix = binaryMatrix,
           fileName = fileName,
           matrixDestination = paste0(baseDir,
                                      "\\",
                                      matrixDestination))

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
                  coreNo = coreNo, spectraList = spectraList,
                  metaData = metaData,
                  convertBinary = TRUE,
                  insertClass = TRUE,
                  matrixDestination = matrixDestination,
                  fileName = fileName)