# Run from the repository root with Rscript code/tests/test_prep_glass_temp.R.
library(terra)

expressions <- parse(file.path("code", "ETgw_00_PrepGLASS.R"))
definition <- Filter(function(x) {
  is.call(x) && identical(x[[1]], as.name("<-")) &&
    as.character(x[[2]]) %in% c("align_monthly_grid", "write_month")
}, as.list(expressions))
stopifnot(length(definition) == 2L)
for (expr in definition) eval(expr)

test_cleanup <- function() {
  previous <- terraOptions(print = FALSE)
  root <- tempfile("glass-cleanup-test-")
  stopifnot(dir.create(root))
  on.exit({
    terraOptions(tempdir = previous$tempdir, todisk = previous$todisk, print = FALSE)
    unlink(root, recursive = TRUE)
  })
  terraOptions(tempdir = root, todisk = TRUE, print = FALSE)

  seed <- rast(nrows = 2, ncols = 2)
  values(seed) <- c(1, 2, NA, 4)
  grid_template <- rast(seed)
  unrelated <- seed * 2
  unrelated_file <- sources(unrelated)
  stopifnot(file.exists(unrelated_file))

  monthly_et <- function(year, month, selected_tiles = NULL) {
    month_dir <- terraOptions(print = FALSE)$tempdir
    result <- seed * month
    stopifnot(dirname(sources(result)) == gsub("\\\\", "/", month_dir))
    result
  }
  environment(write_month) <- environment()

  for (month in 1:2) {
    output <- file.path(root, paste0("month", month, ".nc"))
    write_month(2001, month, output, grid_template)
    actual <- rast(output)
    stopifnot(
      isTRUE(all.equal(values(actual, mat = FALSE), c(10, 20, NA, 40) * month)),
      terraOptions(print = FALSE)$tempdir == root,
      length(list.dirs(root, full.names = TRUE, recursive = FALSE)) == 0L,
      file.exists(unrelated_file)
    )
  }

  monthly_et <- function(year, month, selected_tiles = NULL) {
    result <- seed * 3
    stopifnot(file.exists(sources(result)))
    stop("Simulated processing failure")
  }
  error <- tryCatch(write_month(2001, 3, file.path(root, "failure.nc"), grid_template),
                    error = identity)
  stopifnot(
    inherits(error, "error"),
    grepl("Simulated processing failure", conditionMessage(error)),
    terraOptions(print = FALSE)$tempdir == root,
    length(list.dirs(root, full.names = TRUE, recursive = FALSE)) == 0L,
    file.exists(unrelated_file),
    isTRUE(all.equal(values(unrelated, mat = FALSE), c(2, 4, NA, 8)))
  )
}

test_cleanup()
cat("GLASS temporary-file cleanup tests passed\n")
