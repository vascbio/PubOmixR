test_that("included HOMER known and de novo results can be parsed", {
  homer_dir <- system.file("extdata", "res_homer", package = "PubOmixR")
  expect_true(nzchar(homer_dir))

  known <- suppressMessages(readHomerDir(homer_dir, top_n = 3))
  de_novo <- suppressMessages(
    readHomerDir(homer_dir, motif_type = "de novo", top_n = 3)
  )

  expect_s4_class(known, "HomerData")
  expect_s4_class(de_novo, "HomerData")
  expect_equal(nrow(known@motif_data), 3L)
  expect_equal(nrow(de_novo@motif_data), 3L)
  expect_true(all(file.exists(known@logo_files)))
})

test_that("p_threshold filters raw HOMER p-values", {
  homer_dir <- system.file("extdata", "res_homer", package = "PubOmixR")
  parsed <- suppressMessages(readHomerDir(homer_dir, p_threshold = 1e-9))

  expect_true(all(parsed@motif_data$p_value < 1e-9))
})
