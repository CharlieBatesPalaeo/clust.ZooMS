##################################################
##Test that getHigherLevelTaxa Works as Intended##
##################################################

##empty directory
test_that("testing ERROR in case of empty directory", {
    expect_error(getHigherLevelTaxa(taxaDir = "invalidDir"), "No '.csv' files in provided directory")
})

##one file in supplied directory
#run function properly
taxa <- getHigherLevelTaxa(taxaDir = test_path("../filesForTesting/getHigherLevelTaxa1"))
#test taxa slot
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(taxa@taxa, c("Taxa1", "Taxa2", "Taxa3"))
})
#test subTaxa slot
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(taxa@subTaxa[[1]], c("subtaxa1", "subtaxa2"))
})


##two files in supplied directory
#run function
taxa <- getHigherLevelTaxa(taxaDir = test_path("../filesForTesting/getHigherLevelTaxa2"))
#test data slot
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(length(taxa@data), 2)
})
#test names slot
test_that("testing reading of one peak-occurance matrix", {
    expect_equal(taxa@names, c("dataset1.csv","dataset2.csv"))
})