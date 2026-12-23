test_that("vignette author reflects current EPA office", {
  vignette_path <- testthat::test_path("..", "..", "vignettes", "tcplfit2-vignette.Rmd")
  skip_if_not(file.exists(vignette_path))
  skip_if_not_installed("rmarkdown")

  fm <- rmarkdown::yaml_front_matter(vignette_path)
  expect_equal(fm$author, "US EPA Office of Chemical Safety and Pollution Prevention")
})
