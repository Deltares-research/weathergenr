library(parallel)
C <- read.csv("ghcn/cand.csv", header = FALSE)
names(C) <- c("id", "lat", "lon", "a", "b", "cell", "r"); C <- C[C$r == 0, ]
read_gauge <- function(id) {
  con <- gzfile(paste0("ghcn/st/", id, ".csv.gz")); L <- readLines(con); close(con)
  L <- L[grepl(",PRCP,", L, fixed = TRUE)]
  d <- read.table(text = L, sep = ",", quote = "", comment.char = "", fill = TRUE, header = FALSE,
                  col.names = paste0("V", 1:8), colClasses = "character")
  d <- d[d$V6 == "" | is.na(d$V6), ]          # no failed quality check
  keep <- substr(d$V2, 5, 8) != "0229"
  y <- as.integer(substr(d$V2, 1, 4))[keep]; v <- as.numeric(d$V4)[keep] / 10
  t <- table(y); ok <- as.integer(names(t)[t >= 345])
  if (length(ok) < 70) return(NULL)
  i <- y %in% ok
  list(v = v[i], y = match(y[i], ok), ann = sum(v[i]) / length(ok), ny = length(ok), wet = mean(v[i] >= 1))
}
cl <- makeCluster(10)
invisible(clusterEvalQ(cl, source("fit.R")))
clusterExport(cl, "read_gauge")
o <- parLapplyLB(cl, C$id, function(id) {
  tryCatch({
    d <- read_gauge(id)
    if (is.null(d) || d$wet * 365 < 15) return(NULL)
    r <- do.call(rbind, lapply(list(c(20, 3), c(30, 3), c(20, 2), c(20, 5)), function(z) {
      score(matrix(d$v), d$y, z[1], z[2], site = id)
    }))
    list(r = r, i = data.frame(id = id, ann = d$ann, ny = d$ny, wet = d$wet))
  }, error = function(e) list(err = paste(id, conditionMessage(e))))
})
stopCluster(cl)
er <- unlist(lapply(o, `[[`, "err")); cat("errors", length(er), head(er, 5), "\n")
G <- do.call(rbind, lapply(o, `[[`, "r"))
I <- merge(do.call(rbind, lapply(o, `[[`, "i")), C, by = "id")
saveRDS(list(G = G, I = I), "gauge.rds")
cat("sites", nrow(I), "median years", median(I$ny), "\n")
