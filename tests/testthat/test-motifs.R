test_that("signed FFLs are identified and classified", {
  e <- data.frame(Source = c("A", "A", "B"),
                  Target = c("B", "C", "C"),
                  Sign = c("activation", "activation", "activation"))
  n <- readReguNetwork(e)
  f <- findFFL(n)
  expect_equal(nrow(f), 1)
  expect_equal(f$SignClass, "coherent")
})
test_that("negative feedback is detected", {
  e <- data.frame(Source = c("A", "B"), Target = c("B", "A"),
                  Sign = c("activation", "repression"))
  b <- findFBL(readReguNetwork(e))
  expect_equal(nrow(b), 1)
  expect_equal(b$SignClass, "negative")
})
test_that("unknown signs are not inferred", {
  e <- data.frame(Source = c("A", "A", "B"), Target = c("B", "C", "C"))
  f <- findFFL(readReguNetwork(e))
  expect_equal(f$SignClass, "unknown")
})
