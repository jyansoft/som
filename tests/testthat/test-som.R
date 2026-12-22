test_that("initializers return a code vector for each map cell", {
  x <- matrix(seq_len(60), nrow = 20)
  for (method in c("sample", "random", "linear")) {
    set.seed(101)
    code <- som.init(x, 2, 3, init = method)
    expect_identical(dim(code), c(6L, 3L))
    expect_true(all(is.finite(code)))
  }
  expect_error(som.init(x, 1, 1), "at least two map cells")
})

test_that("training, updating, projection, and summaries work", {
  set.seed(102)
  x <- matrix(rnorm(60), nrow = 20)
  fit <- som(x, 2, 2, rlen = c(10, 10))

  expect_s3_class(fit, "som")
  expect_identical(dim(fit$code), c(4L, 3L))
  expect_identical(dim(fit$visual), c(20L, 3L))
  expect_true(is.finite(qerror(fit)))
  expect_true(is.finite(qerror(fit, err.radius = 2)))
  expect_output(summary(fit), "Initialization")
  expect_output(print(fit), "The code book is")

  trained <- som.train(x, fit$code, 2, 2, rlen = 5)
  expect_s3_class(trained, "som")
  updated <- som.update(fit, rlen = 5)
  expect_s3_class(updated, "som")
  projected <- som.project(fit, x[1:3, , drop = FALSE])
  expect_identical(dim(projected), c(3L, 3L))
})

test_that("data preparation functions apply documented transformations", {
  x <- rbind(c(1, 10, 30), c(5, 50, 300), c(2, 4, 5))
  filtered <- filtering(x, lt = 1, ut = 100, mmr = 2, mmd = 10)
  expect_identical(nrow(filtered), 2L)
  expect_true(all(filtered <= 100))

  normalized <- normalize(x, byrow = TRUE)
  expect_equal(rowMeans(normalized), rep(0, nrow(x)), tolerance = 1e-12)
  expect_equal(apply(normalized, 1, sd), rep(1, nrow(x)), tolerance = 1e-12)

  named <- matrix(1:12, nrow = 4,
                  dimnames = list(paste0("gene", 1:4),
                                  c("zero", "ten", "twenty")))
  expect_identical(dimnames(normalize(named)), dimnames(named))
  expect_identical(dimnames(normalize(named, byrow = FALSE)), dimnames(named))
})

test_that("the yeast example data is available with documented dimensions", {
  data("yeast", package = "som")
  expect_s3_class(yeast, "data.frame")
  expect_identical(dim(yeast), c(6601L, 18L))
  expect_s3_class(yeast$Gene, "factor")
  yeast.expr <- normalize(filtering(as.matrix(yeast[, -1, drop = FALSE])))
  expect_identical(colnames(yeast.expr), names(yeast)[-1])
})

test_that("invalid initialization and topology choices report errors", {
  x <- matrix(as.numeric(seq_len(30)), nrow = 10)
  expect_error(som.init(x, 2, 2, init = "unknown"), "Init only supports")
  expect_error(som(x, 2, 2, topol = "unknown"), "Topol only supports")
})

test_that("SOM plots support both geometries and built-in cell views", {
  set.seed(103)
  x <- as.data.frame(matrix(rnorm(120), nrow = 30,
                            dimnames = list(NULL, c("a", "b", "c", "d"))))
  fit <- som(x, 3, 2, topol = "hexa", rlen = c(10, 10))
  classes <- factor(rep(c("one", "two", "three"), each = 10))
  expect_equal(som:::som.plot.geometry(3, 2, "rect")$inradius,
               rep(0.5, 6), tolerance = 1e-7)
  expect_equal(som:::som.plot.geometry(3, 2, "hexa")$inradius,
               rep(0.5, 6), tolerance = 1e-7)

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  })

  expect_no_error(plot(fit))
  expect_no_error(plot(fit, 1, NULL, TRUE, 3, 0.1, "", "",
                       main = "Legacy positional arguments"))
  expect_length(plot(fit, type = "counts", show.legend = FALSE), 6)
  expect_length(plot(fit, type = "property", property = "a",
                     show.legend = FALSE), 6)
  expect_length(plot(fit, fill = "property", type = "none", property = "a",
                     zlim = c(-2, 2)), 6)
  planes <- plot(fit, fill = "property", type = "none", variables = c("a", "b", "c"),
                 layout = c(1, 3))
  expect_length(planes, 3)
  expect_true(all(vapply(planes, length, integer(1)) == 6L))
  expect_error(plot(fit, fill = "property", type = "none", variables = 1:3,
                    layout = c(1, 2)), "all panels")
  expect_length(plot(fit, type = "quality", show.legend = FALSE), 6)
  expect_length(plot(fit, type = "dist.neighbours", show.legend = FALSE), 6)
  expect_no_error(plot(fit, type = "pie", classif = classes))
  expect_no_error(plot(fit, fill = "counts", type = "pie", classif = classes))
  expect_no_error(plot(fit, type = "stacked", classif = classes))
  expect_no_error(plot(fit, type = "rose", classif = classes))
  expect_no_error(plot(fit, type = "boxplot", variables = "a"))
  expect_no_error(plot(fit, type = "radar", variables = 1:4, color = FALSE))
  expect_no_error(plot(fit, type = "radar", variables = 1:4, color = FALSE,
                       same.scale = FALSE))
  expect_error(plot(fit, type = "radar", variables = 1:2), "at least three")

  calls <- integer()
  glyph <- function(cell, col) {
    calls <<- c(calls, cell$index)
    point <- cell$xy(0.5, 0.5)
    graphics::points(point[, 1], point[, 2], col = col, pch = 16)
  }
  expect_no_error(plot(fit, type = glyph, glyph.args = list(col = "red"),
                       show.legend = FALSE))
  expect_setequal(calls, seq_len(6))

  rect.fit <- som(x, 3, 2, topol = "rect", rlen = c(10, 10))
  expect_no_error(plot(rect.fit, type = "counts", show.legend = FALSE))
  expect_error(plot(fit, type = "pie", classif = classes[-1]), "one value")
})
