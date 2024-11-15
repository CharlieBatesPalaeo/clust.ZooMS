#Clustering Package
#latest version
devtools::install_local(path = "")
library(clust.ZooMS)

##Clustering
#Perform Clustering
matrices <- readPeakMatrices(matrixDir = "",
                             names = c("Amphibians", "Amphibians Subset", "Caribbean Fish", "Mammals"))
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