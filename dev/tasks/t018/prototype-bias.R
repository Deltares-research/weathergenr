A <- commandArgs(TRUE); S <- A[1]; DIR <- A[2]; NR <- as.integer(A[3]); V <- strsplit(A[4],",")[[1]]
source_variant <- function(E) {
  s <- readLines("R/resample.R"); one <- function(p){g <- grep(p,s,fixed=TRUE); stopifnot(length(g)==1); g}
  g <- one("same_year <- obs_wyear_sub[obs_day0_idx] == obs_wyear_sub[sim_obs_idx[t_prev]]")
  s[g] <- paste0("if (O$side) { m <- (obs_precip_sub[obs_day0_idx] > 1) == (sim_daily_precip[t_prev] > 1); if (any(m)) obs_day0_idx <- obs_day0_idx[m] }
      if (O$frac) { fd <- abs(FRAC[obs_subset_idx[obs_day0_idx]] - FRAC[obs_subset_idx[sim_obs_idx[t_prev]]]); m <- fd <= max(min(fd), 0.25); obs_day0_idx <- obs_day0_idx[m] }\n", s[g])
  g <- one("obs_precip_sub  <- obs_daily_precip[obs_subset_idx]"); s[g] <- paste0(s[g], "\n if (O$root) { root_sd <- sapply(1:12, function(m) max(stats::sd(sqrt(obs_precip_sub[obs_month[obs_subset_idx] == m])), .05)) }")
  g <- one("knn_draw_pos <- .knn_draw_one_rank(")
  s[g] <- paste0("if (O$root) { precip_day0_anom <- (sqrt(obs_precip_sub[obs_day0_idx])) / root_sd[cur_month] * obs_month_sd_precip[[cur_month]]; cur_sim_daily_precip_anom <- sqrt(sim_daily_precip[t_prev]) / root_sd[cur_month] * obs_month_sd_precip[[cur_month]] }\n", s[g])
  h <- one("# Markov probabilities, one row per month of the simulation year."); s[h] <- "if (O$thr) { wet_threshold_by_month_order <- pmax(wet_threshold_by_month_order, 1); extreme_threshold_by_month_order <- pmax(extreme_threshold_by_month_order, wet_threshold_by_month_order) }
    BAL <- rep(1, length(obs_precip_sub)); if (O$bal) { ck <- as.character(y); if (is.null(BC[[ck]])) BC[[ck]] <<- balance_use(FE[obs_subset_idx, , drop = FALSE], obs_monthday_key, obs_wyear_sub, (obs_precip_sub > wet_threshold_by_month_order[month_to_year_index[obs_month_sub]]) + (obs_precip_sub > extreme_threshold_by_month_order[month_to_year_index[obs_month_sub]]), obs_weight_sub, O$kn); BAL <- BC[[ck]] }"
  g <- one("# Otherwise draw a state and jump to a matching observed day"); s[g] <- "
      if (O$nn) {
        pv <- sim_obs_idx[t_prev]; ph <- sim_daily_precip[t_prev]; th <- sim_daily_temp[t_prev]; np <- length(obs_precip_sub)
        base <- obs_day_lookup[[sim_monthday_key[t_prev]]]; if (!length(base)) base <- which(obs_month_sub == sim_month[t_prev])
        cd <- NULL
        for (off in list(if (O$w7) -7:7 else if (O$w15) -15:15 else offsets7, -15:15, offsets61)) {
          cd <- expand_indices(base, off, np); cd <- cd[cd < np]; cd <- cd[obs_wyear_sub[cd] == obs_wyear_sub[cd + 1L] & cd != pv - 1L & cd != pv]
          if (length(cd)) { st <- (obs_precip_sub[cd] > wet_threshold_by_month_order[m_idx_prev]) + (obs_precip_sub[cd] > extreme_threshold_by_month_order[m_idx_prev])
            cd <- cd[st == sim_precip_state[t_prev]] }
          if (O$side && length(cd)) cd <- cd[(obs_precip_sub[cd] > 1) == (ph > 1)]
          if (O$two && length(cd) && t_prev > 1L) { cc <- cd[cd > 1L & (obs_precip_sub[pmax(cd - 1L, 1L)] > 1) == (sim_daily_precip[t_prev - 1L] > 1)]; if (length(cc)) cd <- cc }
          if (length(cd) >= 3L) break
        }
        if (length(cd)) {
          if (!O$all) { sy <- obs_wyear_sub[cd] == obs_wyear_sub[pv]; if (any(sy)) cd <- cd[sy] }
          mm <- sim_month[t_prev]; tr <- if (O$root) sqrt else identity; sdp <- if (O$root) root_sd[mm] else obs_month_sd_precip[[mm]]
          kk <- if (O$kn > 0) min(O$kn,length(cd)) else max(1L, round(sqrt(length(cd))))
          D <- cbind(tr(obs_precip_sub[cd]) / sdp, obs_temp_sub[cd] / obs_month_sd_temp[[mm]]); G <- c(tr(ph) / sdp, th / obs_month_sd_temp[[mm]])
          if (O$t2) { D <- cbind(D, 0.7 * obs_temp_sub[pmax(cd - 1L, 1L)] / obs_month_sd_temp[[mm]]); G <- c(G, 0.7 * sim_daily_temp[max(t_prev - 1L, 1L)] / obs_month_sd_temp[[mm]]) }
          if (O$pc > 0) { D <- FE[obs_subset_idx[cd], , drop = FALSE]; G <- FE[obs_subset_idx[pv], ] }
          i <- cd[.knn_draw_one_rank(D, G, kk, rep(1, ncol(D)), daily_knn_u[t_sim], obs_weight_sub[cd] * BAL[cd])] + 1L
          sim_daily_precip[t_sim] <- obs_precip_sub[i]; sim_daily_temp[t_sim] <- obs_temp_sub[i]; sim_obs_date[t_sim] <- obs_date_sub[i]; sim_obs_idx[t_sim] <- i
          sim_precip_state[t_sim] <- (obs_precip_sub[i] > wet_threshold_by_month_order[m_idx]) + (obs_precip_sub[i] > extreme_threshold_by_month_order[m_idx])
          next
        }
      }"
  g <- one("continue_prob <- 0.6"); s[g] <- "continue_prob <- O$cp"
  eval(parse(text=s),E); E$resample_weather_dates
}
opt <- function(v) { k <- strsplit(v,"+",fixed=TRUE)[[1]]; list(side="side"%in%k,frac="frac"%in%k,root="root"%in%k,thr="thr"%in%k,nn="nn"%in%k,two="two"%in%k,w7="w7"%in%k,w15="w15"%in%k,bal="bal"%in%k,kn=if("k3"%in%k)3L else if("k5"%in%k)5L else if("k8"%in%k)8L else 0L,am=if("am"%in%k)1 else if("am2"%in%k)2 else 0,pc=if("pc4"%in%k)4 else if("pc"%in%k)8 else if ("pc20"%in%k)20 else 0,tw=if("t5"%in%k).5 else 1,all="all"%in%k,t2="t2"%in%k,cp=if("c8"%in%k).8 else if("c75"%in%k).75 else if("c7"%in%k).7 else .6) }
# Weights that make the jumps use every observed day as often as its year weight asks
balance_use <- function(X, key, yr, st, w, k) {
  doy <- match(key, sort(unique(key))); nd <- max(doy); np <- length(doy); byd <- split(seq_len(np), factor(doy, seq_len(nd)))
  L <- lapply(seq_len(nd), function(q) { I <- byd[[q]]; C <- unlist(byd[((q - 4L + 0:6) %% nd) + 1L], use.names = FALSE); C <- C[C < np]; C <- C[yr[C] == yr[C + 1L]]
    D <- outer(rowSums(X[I,,drop=FALSE]^2), rowSums(X[C,,drop=FALSE]^2), "+") - 2 * tcrossprod(X[I,,drop=FALSE], X[C,,drop=FALSE])
    D[outer(st[I], st[C], "!=") | outer(I, C, "==") | outer(I - 1L, C, "==")] <- Inf
    do.call(rbind, lapply(seq_along(I), function(a) { o <- order(D[a, ])[seq_len(min(k, length(C)))]; o <- o[is.finite(D[a, o])]; if (length(o)) cbind(I[a], C[o], seq_along(o)) })) })
  L <- do.call(rbind, L); i <- L[, 1]; j <- L[, 2]; b <- rep(1, np); tot <- function(v, g) { z <- numeric(np); a <- rowsum(v, g); z[as.integer(rownames(a))] <- a; z }
  for (it in 1:15) { p <- w[j] * b[j] / L[, 3]; p <- p / tot(p, i)[i]; u <- tot(w[i] * p, j); b <- pmin(pmax(b * ifelse(u > 0, w / u, 1), 0.1), 10) }
  b }
job <- function(j) {
  site <- J$site[j]; v <- J$v[j]; E <- new.env(parent=asNamespace("weathergenr")); f <- source_variant(E); E$O <- opt(v); E$BC <- list()
  x <- suppressMessages(weathergenr::read_netcdf(file.path(DIR,site))); keep <- format(x$date,"%m-%d")!="02-29"; d <- x$date[keep]
  cells <- seq_along(x$data); if (length(cells)>16) cells <- round(seq(1,length(cells),length.out=16))
  PA <- sapply(x$data,function(z) z$precip[keep]); TA <- sapply(x$data,function(z) z$temp[keep]); ap <- rowMeans(PA); at <- rowMeans(TA); E$FRAC <- rowMeans(PA>1); MO <- as.integer(format(d,"%m"))
  block <- function(M,np) { M <- M - apply(M,2,function(z) ave(z,MO)); e <- eigen(crossprod(M),symmetric=TRUE); k <- min(np,ncol(M)); Z <- M %*% e$vectors[,seq_len(k),drop=FALSE]; Z / sqrt(ave(rowSums(M^2),MO)) }
  if (E$O$pc>0) E$FE <- cbind(block(sqrt(PA),E$O$pc),block(TA,E$O$pc)*E$O$tw); if (E$O$am>0) { z <- sqrt(ap); z <- z-ave(z,MO); E$FE <- cbind(E$FE, E$O$am*z/ave(z,MO,FUN=sd)) }; P <- PA[,cells]; TT <- TA[,cells]; PA <- TA <- x <- NULL
  yr <- as.integer(format(d,"%Y")); mo <- as.integer(format(d,"%m")); df <- data.frame(date=d,month=mo,day=as.integer(format(d,"%d")),wyear=yr); ann <- as.numeric(tapply(ap,yr,mean)); ny <- length(ann)
  hot <- apply(TT,2,quantile,.95); cold <- apply(TT,2,quantile,.05)
  stat <- function(ix){ W <- P[ix,]>1; n <- length(ix); p <- P[ix,]; t <- TT[ix,]; b <- ap[ix]
    sp <- function(M,v) mean(unlist(lapply(seq_len(ncol(M)),function(k){r<-rle(M[,k]);r$lengths[r$values==v]})))
    ev <- function(M) mean(apply(M,2,function(z){r<-rle(z);sum(r$values&r$lengths>=3)}))/ny
    lg <- function(M) mean(sapply(seq_len(ncol(M)),function(k) cor(M[-1,k],M[-n,k])))
    yb <- tapply(b,yr,mean); ds <- sapply(split(seq_len(n),yr),function(i) mean(apply(W[i,],2,function(z){r<-rle(z);max(c(0,r$lengths[!r$values]))})))
    c(dry=sp(W,FALSE),wet=sp(W,TRUE),drymax=mean(ds),wetdays=mean(W),pmean=mean(p),psd=mean(apply(p,2,sd)),p99=mean(apply(p,2,quantile,.99)),p5day=mean(tapply(as.numeric(stats::filter(b,rep(1,5))),yr,max,na.rm=TRUE)),plag=lg(p),tlag=lg(t),heat=ev(t(t(t)>hot)),cold=ev(t(t(t)<cold)),annsd=sd(yb),
      msd=mean(apply(tapply(b,list(yr,mo),mean),2,sd)), WEEK=mean(stats::filter(as.numeric(c(0,diff(ix))==1),rep(1,6),sides=1)==6,na.rm=TRUE), CORT=cor(yb,ann)) }
  o <- stat(seq_along(d)); z <- sapply(seq_len(NR),function(r) stat(match(f(ann,ann,ap,at,yr[1],ny,df,df,1,seed=500L+r),d)))
  q <- !rownames(z)%in%c("WEEK","CORT"); z[q,] <- 100*(z[q,]/o[q]-1); z[!q,] <- 100*z[!q,]; data.frame(site=sub(".nc","",site,fixed=TRUE),v,rep=seq_len(NR),t(z)) }
J <- expand.grid(v=V,site=list.files(DIR,pattern="nc$"),stringsAsFactors=FALSE)
nc <- min(as.integer(A[5]),parallel::detectCores()-2L); cl <- parallel::makeCluster(nc); parallel::clusterExport(cl,ls()); invisible(parallel::clusterEvalQ(cl,library(weathergenr)))
r <- do.call(rbind,parallel::parLapplyLB(cl,seq_len(nrow(J)),job,chunk.size=1)); parallel::stopCluster(cl); saveRDS(r,file.path(S,paste0("variants-",basename(DIR),".rds")))
options(width=200); saveRDS(r,file.path(S,paste0("noise-",basename(DIR),".rds"))); M <- c("dry","wet","wetdays","pmean","psd","p99","p5day","heat","cold","annsd","tlag")
cat("mean over climates (standard error)\n"); o <- sapply(M,function(m) sapply(V,function(v){x<-r[r$v==v,]; s<-tapply(x[[m]],x$site,mean); se<-tapply(x[[m]],x$site,function(q) sd(q)/sqrt(length(q))); sprintf("%5.1f (%.1f)",mean(s),sqrt(sum(se^2))/length(s))})); print(noquote(o))
for (m in c("pmean","p5day","dry")) { cat("\n",m,"by climate; last row: standard error\n"); t<-tapply(r[[m]],list(r$v,r$site),mean)[V,,drop=FALSE]; print(round(rbind(t,se=tapply(r[[m]],r$site,function(q) sd(q))/sqrt(NR)),1)) }
