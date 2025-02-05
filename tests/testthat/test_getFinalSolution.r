################################################
##Test that getFinalSolution Works as Intended##
################################################

###single dataset
##testing with defaults
#set-up
dat <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
       X801 = c(0,0,1,0,0,0),
       X802 = c(0,1,0,0,1,0),
       X803 = c(0,0,0,1,0,0),
       X805 = c(0,0,1,0,0,0), 
       X807 = c(1,0,0,0,0,0),
       X810 = c(0,0,0,0,0,0),
       X811 = c(1,1,1,1,1,1),
       Class = rep("Unknown", 6))
dat <- peakOccuranceMatrix(as.matrix(dat))
h <- hierarchicalClustering(matrices = dat)
cuts <- getOptimalTreeCuts(hierarchies = h)

finalSol <- getFinalSolution(clusteringSolutions = cuts)
#check class of output
test_that("testing output is correct", {
    expect_equal(finalSol@solution, c(7, 6, 2, 4, 6, 7))
})
#checking forceInclude works
finalSol2 <- getFinalSolution(clusteringSolutions = cuts,
                              forceInclude = 6)
test_that("forceInclude changes solution", {
    expect_equal(finalSol2@solution, c(7, 10, 2, 4, 11, 7,))
})
#checking changing the cur-off works
finalSol3 <- getFinalSolution(clusteringSolutions = cuts, cutOff = 0.5)
test_that("cutOff changes solution", {
    expect_equal(finalSol3@solution, c(3, 3, 2, 3, 3, 3,)
))
})
test_that("cutOff introduces extraSplit", {
    expect_equal(finalSol3@extraSplits, list(c(1, 2, 0, 0, 2, 1,)))
})

###multiple datasets
#set-up
dat2 <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
                      X801 = c(0,1,0,0,0,0),
                      X802 = c(0,0,1,0,0,0),
                      X803 = c(1,0,0,0,0,1),
                      X805 = c(0,0,1,0,1,0), 
                      X807 = c(1,1,1,1,1,1),
                      X810 = c(0,0,0,0,0,0),
                      X811 = c(1,1,1,1,1,1),
                      Class = rep("Unknown", 6))
dat2 <- peakOccuranceMatrix(as.matrix(dat2))
datAll <- peakOccuranceMatrixList(matrices = list(dat, dat2),
                                  names = c("dataset1.csv", "dataset2.csv"))
h <- hierarchicalClustering(matrices = datAll)
cuts <- getOptimalTreeCuts(hierarchies = h)
finalSol <- getFinalSolution(clusteringSolutions = cuts)
#check class of output
test_that("testing output class is correct", {
    expect_equal(class(finalSol)[1], "finalClusteringSolutionList")
})
#check names are inherited correctly
test_that("testing output class is correct", {
    expect_equal(finalSol@names, c("dataset1.csv", "dataset2.csv"))
})