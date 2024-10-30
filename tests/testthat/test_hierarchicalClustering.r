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

h <- hierarchialClustering(matrices = dat)
#check class of output
test_that("testing output class is correct", {
    expect_equal(class(h), "hierarchy")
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
    expect_equal(class(h@tree$method), "average")
})
#check distance method
test_that("testing", {
    expect_equal(class(h@tree$dist.method), "euclidean")
})

test_that("testing", {
    expect_equal(class(h@tree$dist.method), "euclidean")
})
##different distance metric
test
##different hclust method

##hdbscan

##diana

