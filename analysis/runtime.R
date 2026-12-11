# Start Rscript from the repository root. Analysis outputs go into a separate workspace.
input_file <- function(key) {
  path <- Sys.getenv(key)
  if (!nzchar(path) || !file.exists(path)) stop("Set ", key, " to an existing input file.")
  normalizePath(path, mustWork = TRUE)
}
work <- Sys.getenv("ALDOA_OUT", unset = "outputs")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
setwd(work)
for (directory in c("results", "figures", "rds")) dir.create(directory, showWarnings = FALSE)
response_labels <- function(samples) {
  key <- read.csv(input_file("RESPONSE_CSV"), colClasses = "character")
  stopifnot(all(c("sample", "response") %in% names(key)), !anyDuplicated(key$sample),
            all(key$response %in% c("R", "NR")))
  labels <- key$response[match(samples, key$sample)]
  if (anyNA(labels)) stop("Every input sample requires an explicit R or NR assignment.")
  factor(labels, levels = c("R", "NR"))
}
