# Run from the repository root with Rscript code/tests/test_prep_glass_extent.R.
library(terra)

# Load only the helpers: the preparation script otherwise processes real data.
expressions <- parse(file.path("code", "ETgw_00_PrepGLASS.R"))
definition <- Filter(function(x) {
  is.call(x) && identical(x[[1]], as.name("<-")) &&
    as.character(x[[2]]) %in% c("add_interval_depth", "glass_grid_template",
                               "align_monthly_grid")
}, as.list(expressions))
stopifnot(length(definition) == 3L)
for (expr in definition) eval(expr)

first <- rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 2)
values(first) <- c(1, 2, 3, NA)
second <- rast(nrows = 2, ncols = 2, xmin = 1, xmax = 3, ymin = 0, ymax = 2)
values(second) <- c(10, 20, 30, 40)

result <- add_interval_depth(first, second)
stopifnot(
  isTRUE(all.equal(unname(as.vector(ext(result))), c(0, 3, 0, 2))),
  isTRUE(all.equal(values(result, mat = FALSE), c(NA, 12, NA, NA, NA, NA))),
  isTRUE(all.equal(
    values(add_interval_depth(first, first), mat = FALSE), c(2, 4, 6, NA)
  ))
)

template <- rast(nrows = 3, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 3)
extended <- align_monthly_grid(first, template)
stopifnot(
  compareGeom(extended, template, res = TRUE),
  identical(unname(as.vector(ext(extended))), unname(as.vector(ext(template)))),
  isTRUE(all.equal(values(extended, mat = FALSE), c(NA, NA, 1, 2, 3, NA)))
)

misaligned <- first
ext(misaligned) <- ext(0.5, 2.5, 0, 2)
too_large <- rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 3)
values(too_large) <- 1:9
for (bad in list(misaligned, too_large)) {
  error <- tryCatch(align_monthly_grid(bad, template), error = identity)
  stopifnot(inherits(error, "error"))
}

global <- glass_grid_template()
subset <- glass_grid_template(c("h10v05", "h09v05", "h10v04"))
stopifnot(
  ncol(global) == 43200, nrow(global) == 21600,
  ncol(subset) == 2400, nrow(subset) == 2400
)
cat("GLASS extent tests passed\n")
