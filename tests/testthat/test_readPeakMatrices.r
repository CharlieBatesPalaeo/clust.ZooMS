################################################
##Test that readPeakMatrices Works as Intended##
################################################

##empty directory
test_that("testing ERROR in case of empty directory", {
    expect_error(readPeakMatrices(matrixDir = "invalidDir"), "No '.csv' files in provided directory")
})

##one file in supplied directory
#dir to test file
#setwd(utils::getSrcFilename(function(){}, full.names = TRUE))
#setwd("..\\filesForTesting\\readPeakMatrices1")
test_that("exploring github actions file structure", {
    expect_equal(getwd(), "dir")
})

#expected result
expectedDat1 = data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
                      X801 = c(0,0,0,0,0,0),
                      X802 = c(0,0,0,0,0,0),
                      X803 = c(0,0,0,0,0,0),
                      X805 = c(0,0,0,0,0,0), 
                      X807 = c(0,0,0,0,0,0),
                      X810 = c(0,0,0,0,0,0),
                      X811 = c(1,1,1,1,1,1),
                      Class = rep("Unknown", 6))
expected <- peakOccuranceMatrix(as.matrix(expectedDat1))

test_that("testing reading of one peak-occurance matrix", {
    expect_equal(readPeakMatrices(matrixDir = getwd()), expected)
})
