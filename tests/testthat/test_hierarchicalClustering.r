######################################################
##Test that hierarchicalClustering Works as Intended##
######################################################

###single datset
##test with defaults (average agglomerative with euclidean distance)
#set-up
dat <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
       X801 = c(0,0,0,0,0,0),
       X802 = c(0,0,0,0,0,0),
       X803 = c(0,0,0,0,0,0),
       X805 = c(0,0,0,0,0,0), 
       X807 = c(0,0,0,0,0,0),
       X810 = c(0,0,0,0,0,0),
       X811 = c(1,1,1,1,1,1),
       Class = rep("Unknown", 6))
dat <- peakOccuranceMatrix(as.matrix(dat))

h <- hierarchicalClustering(matrices = dat)
#check class of output
test_that("testing output class is correct", {
    expect_equal(class(h)[1], "hierarchy")
})
#check class of tree
test_that("testing", {
    expect_equal(class(h@tree), "hclust")
})
#check class of distances
test_that("testing", {
    expect_equal(class(h@distances), "dist")
})
#check hclust type
test_that("testing", {
    expect_equal(h@tree$method, "average")
})
#check distance method
test_that("testing", {
    expect_equal(h@tree$dist.method, "euclidean")
})

##different distance metric
h <- hierarchicalClustering(matrices = dat,
                           distanceMetric = "binary")
#check distance method
test_that("testing", {
    expect_equal(h@tree$dist.method, "binary")
})

##different hclust method
h <- hierarchicalClustering(matrices = dat,
                           clusteringMethod = c("agnes", "single"))
#check clustering method
test_that("testing", {
    expect_equal(h@tree$method, "single")
})

##diana
h <- hierarchicalClustering(matrices = dat,
                           clusteringMethod = "diana")
#check class of tree
test_that("testing", {
    expect_equal(class(h@tree)[1], "diana")
})
##hdbscan
h <- hierarchicalClustering(matrices = dat,
                           clusteringMethod = "hdbscan")
test_that("testing", {
    expect_equal(class(h@tree), "hdbscan")
})                     

###single datset
#set-up
dat2 <- data.frame(X = c("spectra1","spectra2","spectra3","spectra4","spectra5","spectra6"),
                      X801 = c(0,0,0,0,0,0),
                      X802 = c(0,0,0,0,0,0),
                      X803 = c(0,0,0,0,0,0),
                      X805 = c(0,0,0,0,0,0), 
                      X807 = c(1,1,1,1,1,1),
                      X810 = c(0,0,0,0,0,0),
                      X811 = c(1,1,1,1,1,1),
                      Class = rep("Unknown", 6))
dat2 <- peakOccuranceMatrix(as.matrix(dat2))
datAll <- peakOccuranceMatrixList(matrices = list(expectedDat1, expectedDat2),
                                  names = c("dataset1.csv", "dataset2.csv"))
h <- hierarchicalClustering(matrices = datAll)

#check class of output
test_that("testing output class is correct", {
    expect_equal(class(h)[1], "hierarchyList")
})
#check names are inherited correctly
test_that("testing output class is correct", {
    expect_equal(h@names, c("dataset1.csv", "dataset2.csv"))
})
