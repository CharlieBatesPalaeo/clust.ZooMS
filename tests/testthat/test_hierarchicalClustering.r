######################################################
##Test that hierarchicalClustering Works as Intended##
######################################################

#test with defaults#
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

expectedHierarchy <- hierarchialClustering(matrices = expectedDat1)

test_that("testing class outputs properly", {
    expect_equal(class(expectedHierarchy), "failonpurpose")
})