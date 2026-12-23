expect_close_to_reference <- function(
  actual,
  reference,
  atol = 1e-12,
  rtol = 1e-10
) {
  reference <- as.numeric(reference)
  actual <- as.numeric(actual)
  expect_equal(length(actual), length(reference))
  ok <- abs(actual - reference) <= atol + rtol * abs(reference)
  bad <- which(!is.na(ok) & !ok)
  if (length(bad) > 0L) {
    fail(sprintf(
      "%d of %d values outside atol + rtol * |reference|; worst = %.6g vs %.6g (index %d)",
      length(bad),
      length(ok),
      actual[bad[which.max(abs(actual[bad] - reference[bad]))]],
      reference[bad[which.max(abs(actual[bad] - reference[bad]))]],
      bad[which.max(abs(actual[bad] - reference[bad]))]
    ))
  }
  expect_true(all(is.na(ok) == is.na(reference)))
}
