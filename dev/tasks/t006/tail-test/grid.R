library(parallel)
regs <- c("arizona", "california", "oregon", "montana", "iowa", "louisiana", "florida", "newengland")
cl <- makeCluster(8); invisible(clusterEvalQ(cl, {library(ncdf4); source("fit.R")}))
o <- parLapplyLB(cl, regs, function(r) {
  x <- NULL; yr <- NULL
  for (y in 1948:2006) {
    n <- nc_open(sprintf("cpc/%s_%d.nc", r, y)); v <- ncvar_get(n, "precip")
    if (is.null(x)) meta <- c(ncatt_get(n, "precip", "units")$value, paste(dim(v), collapse = "x"))
    nc_close(n); m <- t(matrix(v, prod(dim(v)[1:2]), dim(v)[3])); if (nrow(m) == 366) m <- m[-60, ]
    x <- rbind(x, m); yr <- c(yr, rep(y - 1947L, nrow(m)))
  }
  ok <- colSums(is.na(x)) == 0; x <- x[, ok, drop = FALSE]
  s <- do.call(rbind, lapply(list(c(20, 3), c(20, 2), c(20, 5)), function(z) score(x, yr, z[1], z[2], pool = TRUE)))
  s$reg <- r
  list(s = s, i = data.frame(reg = r, cells = ncol(x), days = nrow(x), annual = mean(colSums(x)) / 59,
                             max = max(x), units = meta[1], dim = meta[2]))
})
stopCluster(cl); print(do.call(rbind, lapply(o, `[[`, "i")))
saveRDS(do.call(rbind, lapply(o, `[[`, "s")), "grid.rds")
