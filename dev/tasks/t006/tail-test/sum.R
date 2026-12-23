options(width = 170); z <- readRDS("gauge.rds"); G <- z$G; I <- z$I; H <- readRDS("grid.rds"); set.seed(1)
al <- abs(I$lat)
I$grp <- ifelse(I$ann < 400, "dry <400 mm", ifelse(al < 23.5, "tropics", ifelse(al < 35, "23.5-35 deg", ifelse(al < 50, "35-50 deg", ">50 deg"))))
G$grp <- I$grp[match(G$site, I$id)]
tab <- function(d, by) {
  a <- aggregate(cbind(cnt, exp) ~ m + T, d, sum); a$v <- sprintf("%.2f", a$cnt / a$exp)
  w <- reshape(a[, c("m", "T", "v")], idvar = "m", timevar = "T", direction = "wide"); names(w) <- c("m", "T20", "T50", "T100"); w
}
boot <- function(d) { # 95 percent interval over sites, 100-year level
  s <- aggregate(cbind(cnt, exp) ~ m + site, d[d$T == 100, ], sum); u <- unique(s$site)
  C <- tapply(s$cnt, list(s$site, s$m), sum); E <- tapply(s$exp, list(s$site, s$m), sum)
  r <- replicate(1000, {i <- sample(nrow(C), replace = TRUE); colSums(C[i, ]) / colSums(E[i, ])})
  apply(r, 1, function(x) sprintf("%.2f-%.2f", quantile(x, .025), quantile(x, .975)))
}
lossrel <- function(d) { # loss relative to the exponential tail, percent, 100-year level, with standard error over sites
  s <- tapply(d$loss[d$T == 100], list(d$site[d$T == 100], d$m[d$T == 100]), mean); r <- s - s[, "exponential"]
  sprintf("%+.1f (%.1f)", 100 * colMeans(r) / mean(s[, "exponential"]), 100 * apply(r, 2, sd) / sqrt(nrow(r)) / mean(s[, "exponential"])) |> setNames(colnames(s))
}
for (v in list(c(20, 3), c(30, 3), c(20, 2), c(20, 5))) {
  d <- G[G$blk == v[1] & G$k == v[2], ]; w <- tab(d); w$ci100 <- boot(d)[w$m]; w$loss100 <- lossrel(d)[w$m]
  w$shape <- sprintf("%.2f", tapply(d$xi, d$m, mean)[w$m])
  cat("\nGAUGES", length(unique(d$site)), "sites, fit on", v[1], "years,", v[2], "days/yr\n"); print(w, row.names = FALSE)
}
cat("\nGAUGES by group, 20 years, 3 days/yr: ratio at 50 | 100 years\n"); print(table(I$grp))
d <- G[G$blk == 20 & G$k == 3, ]
for (T in c(50, 100)) {e <- d[d$T == T, ]; print(round(tapply(e$cnt, list(e$m, e$grp), sum) / tapply(e$exp, list(e$m, e$grp), sum), 2))}
cat("mean own shape by group, 30-year fits:\n"); e <- G[G$blk == 30 & G$m == "own" & G$T == 20, ]; print(round(tapply(e$xi, e$grp, mean), 2)); cat("sd of own shape between blocks and sites:", round(sd(e$xi), 2), "\n")
for (k in c(3, 2, 5)) {
  d <- H[H$k == k, ]; w <- tab(d); s <- aggregate(loss ~ m + reg, d[d$T == 100, ], mean); s <- tapply(s$loss, list(s$reg, s$m), sum)
  w$loss100 <- sprintf("%+.1f", 100 * (colMeans(s / s[, "exponential"]) - 1))[match(w$m, colnames(s))]; w$shape <- sprintf("%.2f", tapply(d$xi, d$m, mean)[w$m])
  cat("\nUS GRID, 8 regions, 20 years,", k, "days/yr\n"); print(w, row.names = FALSE)
}
d <- H[H$k == 3, ]
for (T in c(50, 100)) {e <- d[d$T == T, ]; cat("ratio at", T, "\n"); print(round(tapply(e$cnt, list(e$m, e$reg), sum) / tapply(e$exp, list(e$m, e$reg), sum), 2))}
cat("shared shape by region and block\n"); e <- d[d$m == "shared" & d$T == 20, ]; print(round(tapply(e$xi, list(e$b, e$reg), mean), 2))
