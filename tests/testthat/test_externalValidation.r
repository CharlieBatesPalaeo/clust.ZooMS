##################################################
##Test that externalValidation Works as Intended##
##################################################

###Single Dataset
##testing with defaults
#set-up
setwd("..")
cuts <- list(c(1,1,1,1,1),
             c(1,1,1,2,2),
             c(1,1,1,2,3),
             c(4,1,1,2,3),
             c(4,5,1,2,3))
cuts <- clusteringSolutions(solutions = cuts)

realClasses <- c("subtaxa1",
                 "subtaxa1",
                 "subtaxa2",
                 "subtaxa3",
                 "subtaxa4")
realClasses <- spectraLabels(realClasses)   

addTaxa <- getHigherLevelTaxa(taxaDir = "filesForTesting/getHigherLevelTaxa1") 

#perform validation
val <- externalValidation(clusteringSolutions = cuts,
                          realClasses = realClasses,
                          addTaxa = addTaxa)
#test
test_that("testing output class", {
    expect_equal(class(val), "data.frame")
})

test_that("testing output shape", {
    expect_equal(ncol(val), 2)
})

test_that("testing output shape", {
    expect_equal(nrow(val), 5)
})

###Multiple Datasets