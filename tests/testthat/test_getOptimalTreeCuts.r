##################################################
##Test that getOptimalTreeCuts Works as Intended##
##################################################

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
#check class of output
test_that("testing output class is correct", {
    expect_equal(class(cuts)[1], "clusteringSolutions")
})
#check length of slots
test_that("testing length of solutions", {
    expect_equal(length(cuts@solutions),nrow(dat))
})

test_that("testing length of sil widths", {
    expect_equal(length(cuts@meanSilWidths),nrow(dat))
})

##testing diana
h <- hierarchicalClustering(matrices = dat,
                            clusteringMethod = "diana")
cuts <- getOptimalTreeCuts(hierarchies = h)
test_that("testing output class is correct", {
    expect_equal(class(cuts)[1], "clusteringSolutions")
})

##testing hsbscan
h <- hierarchicalClustering(matrices = dat,
                            clusteringMethod = "hdbscan")
cuts <- getOptimalTreeCuts(hierarchies = h)
test_that("testing output class is correct", {
    expect_equal(class(cuts)[1], "clusteringSolutions")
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
#check class of output
test_that("testing output class is correct", {
    expect_equal(class(cuts)[1], "clusteringSolutionsList")
})
#check names are inherited correctly
test_that("testing output class is correct", {
    expect_equal(cuts@names, c("dataset1.csv", "dataset2.csv"))
})
