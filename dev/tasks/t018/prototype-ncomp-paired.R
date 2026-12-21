# Paired check of the choices against always using 3 components, by climate; reads the output of prototype-ncomp-score.R.
# Usage, from the repository root: Rscript dev/tasks/t018/prototype-ncomp-paired.R
ERR <- list(all5=c("area_sd","cellsd","contrast","dry3","corr_rmse"), no_area=c("cellsd","contrast","dry3","corr_rmse"), spatial=c("contrast","corr_rmse"))
for (lab in c("", "-d17")) { z <- readRDS(paste0("dev/tasks/t018/.tmp/ncomp-score", lab, ".rds")); r <- z$runs; p <- z$picks[c("site","grid","years","rule","k")]
  # the rules with at least 2 components; added after the first results were seen
  f <- p[p$rule %in% c("share70","stick","neff"),]; f$rule <- paste0(f$rule,"_min2"); f$k <- pmax(f$k,2L); p <- rbind(p,f)
  for (nm in names(ERR)) { e <- ERR[[nm]]
    a <- aggregate(r[e], r[c("site","grid","years","k")], mean); a$E <- rowMeans(abs(a[e])); a <- a[c("site","grid","years","k","E")]
    m <- merge(p[c("site","grid","years","rule","k")], a); ref <- a[a$k==3, c("site","grid","years","E")]; names(ref)[4] <- "E3"
    z0 <- a[a$k==0,]; z0$rule <- "area_avg"; k4 <- a[a$k==4,]; k4$rule <- "four"
    m <- merge(rbind(m, z0[names(m)], k4[names(m)]), ref); m$d <- m$E - m$E3
    s <- tapply(m$d, list(m$rule, m$site), mean)
    cat("\n", if (lab=="") "tag" else "b502f68", nm, "\n"); x <- data.frame(diff=round(rowMeans(s),2), se=round(apply(s,1,sd)/sqrt(8),2), climates_worse=rowSums(s>0))
    print(x[c("area_avg","one","two","four","share70","stick","neff","share70_min2","stick_min2","neff_min2"),]) } }
