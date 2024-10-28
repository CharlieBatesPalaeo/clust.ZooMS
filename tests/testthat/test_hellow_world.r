#########################################
##Test that print("Hellow World") works##
#########################################
test_that("Printing 'Hello World'", {
    expect_equal(print("Hello World"), "Hello World") 
})

