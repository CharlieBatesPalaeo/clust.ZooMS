#Other Packages (idk why but local package install doesn't download dependencies)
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
package_list <- c("tidyverse",
                  "dplyr",
                  "httpgd",
                  "clusterSim",
                  "ggpmisc",
                  "dendextend",
                  "vegan",
                  "BBmisc",
                  "rcartocolor",
                  "rstudioapi")
prepare_packages(package_list = package_list)

#Clustering Package
#latest version
install.packages("C:\\Users\\nerc-user\\Documents\\Manchester\\clust.ZooMS", repos = NULL, type = 'source')
library("clust.ZooMS")

##Clustering
#Perform Clustering
matrices <- readPeakMatrices(matrixDir = "C:/Users/nerc-user/Documents/Manchester/clust.ZooMS/inst/data/matrices",
                             names = c("Amphibians", "Amphibians Subset", "Caribbean Fish", "Mammals"))
hierarchies <- hierarchicalClustering(matrices)
cuts <- getOptimalTreeCuts(hierarchies = hierarchies)
finalSols <- getFinalSolution(clusteringSolutions = cuts)

#label data
sampleCodes <- getSpectraLabels(matrices = matrices)

realClasses <- getSpectraLabels(matrices = matrices,
                                realClasses = TRUE)

##plotting
outputDir <- "C:/Users/nerc-user/Documents/Manchester/ToMike"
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
