################################################
##Test that readPeakMatrices Works as Intended##
################################################

##empty directory
test_that("testing ERROR in case of empty directory", {
    expect_error(readPeakMatrices(matrixDir = "invalidDir"), "No '.csv' files in provided directory")
})

##one file in supplied directory
#expected result
expectedDat1 <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
                      X801 = c(0,0,0,0,0,0),
                      X802 = c(0,0,0,0,0,0),
                      X803 = c(0,0,0,0,0,0),
                      X805 = c(0,0,0,0,0,0), 
                      X807 = c(0,0,0,0,0,0),
                      X810 = c(0,0,0,0,0,0),
                      X811 = c(1,1,1,1,1,1),
                      Class = rep("Unknown", 6))
expectedDat1 <- peakOccuranceMatrix(as.matrix(expectedDat1))

#test
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(readPeakMatrices(matrixDir = test_path("../filesForTesting/readPeakMatrices1")), expectedDat1)
})

##two files in supplied directory
#expected result
#second dataset
expectedDat2 <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
                      X801 = c(0,0,0,0,0,0),
                      X802 = c(0,0,0,0,0,0),
                      X803 = c(0,0,0,0,0,0),
                      X805 = c(0,0,0,0,0,0), 
                      X807 = c(1,1,1,1,1,1),
                      X810 = c(0,0,0,0,0,0),
                      X811 = c(1,1,1,1,1,1),
                      Class = rep("Unknown", 6))
expectedDat2 <- peakOccuranceMatrix(as.matrix(expectedDat2))

#with deafult names#
expectedDatBoth <- peakOccuranceMatrixList(matrices = list(expectedDat1, expectedDat2),
                                        names = c("dataset1.csv", "dataset2.csv"))
#test
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(readPeakMatrices(matrixDir = test_path("../filesForTesting/readPeakMatrices2")), expectedDatBoth)
})

#with specified names
expectedDatBoth <- peakOccuranceMatrixList(matrices = list(expectedDat1, expectedDat2),
                                        names = c("one", "two"))
#test
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(readPeakMatrices(matrixDir = test_path("../filesForTesting/readPeakMatrices2"), names = c("one", "two")), expectedDatBoth)
})