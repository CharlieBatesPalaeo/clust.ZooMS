##################################################
##Test that externalValidation Works as Intended##
##################################################

###Single Dataset
##testing with defaults
#set-up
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

addTaxa <- getHigherLevelTaxa(taxaDir = test_path("../filesForTesting/getHigherLevelTaxa1"))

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
    expect_equal(nrow(val), 6)
})

###Multiple Datasets (same addTaxa)
#set-up
cuts2 <- list(c(1,1,1,1,1),
              c(1,1,1,2,2),
              c(1,1,2,3,3),
              c(1,4,2,3,3),
              c(1,4,2,3,5))
cuts2 <- clusteringSolutions(solutions = cuts2)

cutsAll <- clusteringSolutionsList(solutionsList = list(cuts, cuts2),
                                   names = c("dataset1", "dataset2"))

realClasses2 <- c("subtaxa1",
                  "subtaxa1",
                  "subtaxa2",
                  "subtaxa3",
                  "subtaxa3")
realClasses2 <- spectraLabels(realClasses2) 

realClassesAll <- spectraLabelsList(data = list(realClasses, realClasses2),
                                    names  = c("dataset1", "dataset2"))

val <- externalValidation(clusteringSolutions = cutsAll,
                          realClasses = realClassesAll,
                          addTaxa = addTaxa)

print(val)
#test
test_that("testing output class", {
    expect_equal(class(val), "data.frame")
})

test_that("testing output shape", {
    expect_equal(ncol(val), 4)
})

test_that("testing output shape", {
    expect_equal(nrow(val), 6)
})

test_that("testing colnames", {
    expect_equal(colnames(val), c("taxa", "dataset1", "dataset2", "All"))
})

###Multiple Datasets (same addTaxa)
#set-up
addTaxa <- getHigherLevelTaxa(taxaDir = test_path("../filesForTesting/getHigherLevelTaxa2"))

val <- externalValidation(clusteringSolutions = cutsAll,
                          realClasses = realClassesAll,
                          addTaxa = addTaxa)

#test
test_that("testing output class", {
    expect_equal(class(val), "list")
})

test_that("testing output length", {
    expect_equal(length(val), 2)
})
