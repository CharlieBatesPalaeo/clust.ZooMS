##################################################
##Test that getOptimalTreeCuts Works as Intended##
##################################################

###single dataset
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
print(h@tree)
plot(h@tree)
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
