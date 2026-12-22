# Summarize the results of compare-builds.R: mean over climates, standard error from the runs in brackets.
# Usage: Rscript dev/tasks/t018/compare-builds-table.R <result folder> [<file name pattern>]
A <- commandArgs(TRUE)
files <- list.files(A[1], pattern = "rds$", full.names = TRUE); if (length(A) > 1) files <- grep(A[2], files, value = TRUE)
key <- sub("-[a-z0-9]+\\.rds$", "", basename(files)); build <- sub(".*-([a-z0-9]+)\\.rds$", "\\1", basename(files))
options(width = 200)
cell <- function(x, climate) {
  m <- tapply(x, climate, mean); v <- tapply(x, climate, function(q) var(q) / length(q))
  if (anyNA(m)) return("-")
  sprintf("%.1f (%.1f)", mean(m), sqrt(sum(v)) / length(m))
}
for (k in unique(key)) {
  i <- which(key == k); x <- lapply(files[i], readRDS)
  tab <- sapply(x, function(r) vapply(setdiff(names(r), c("climate", "run")), function(n) cell(r[[n]], r$climate), ""))
  # Mean over climates of the standard deviation between runs of mean rain
  tab <- rbind(tab, rain_run_sd = vapply(x, function(r) sprintf("%.1f", mean(tapply(r$rain, r$climate, sd))), ""))
  colnames(tab) <- build[i]; cat("\n##", k, "\n"); print(noquote(tab))
}
