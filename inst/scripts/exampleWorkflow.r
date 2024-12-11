library("stringr")
library("rstudioapi")
##directories
baseDir <- str_remove(dirname(getSourceEditorContext()$path),
                      "/scripts")
setwd(baseDir)
matrixDir <- "data/matrices/FishSubsets"

#latest local version
devtools::install_local(path = "..", force = TRUE)
library(clust.ZooMS)

#Perform Clustering
matrices <- readPeakMatrices(matrixDir = paste0(baseDir,"/",matrixDir))
hierarchies <- hierarchicalClustering(matrices)
cuts <- getOptimalTreeCuts(hierarchies = hierarchies)
finalSols <- getFinalSolution(clusteringSolutions = cuts)

#label data
sampleCodes <- getSpectraLabels(matrices = matrices)

realClasses <- getSpectraLabels(matrices = matrices,
                                realClasses = TRUE)

##plotting
outputDir <- ""
#hierarchy plots
plotHierarchies(hierarchies = hierarchies,
                finalSolutions = finalSols,
                spectraLabels = sampleCodes,
                outputDir = paste0(outputDir,
                                   "/hierarchyPlots"))

plotHierarchies(hierarchies = hierarchies,
                finalSolutions = finalSols,
                spectraLabels = realClasses,
                outputDir = paste0(outputDir,
                                   "/hierarchyPlots"))

#NMDS plots
plotNMDS(matrices = matrices,
         finalSolutions = finalSols,
         realClasses = realClasses,
         outputDir = paste0(outputDir,
                            "/nmdsPlots"))


##External Validation
addTaxaDir <- "inst/data/higherLevelTaxa"

addTaxa <- getHigherLevelTaxa(taxaDir = addTaxaDir)

externalValidation <- externalValidation(clusteringSolutions = cuts,
                                         realClasses = realClasses,
                                         addTaxa = addTaxa)
View(externalValidation)


noNames <- externalValidation %>% dplyr::select_if(is.numeric)
noNames <- noNames[,1:(ncol(noNames)-1)]
View(noNames)

rowMeans(noNames[,is.na(noNames[,]) == FALSE])

a <- realClasses@data[[1]]
b <- finalSols@solutions[[1]]@solution

fossil::adj.rand.index(a, b)
