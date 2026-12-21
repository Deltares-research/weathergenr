A <- commandArgs(TRUE); S <- A[1]; DIR <- A[2]; NR <- as.integer(A[3]); V <- strsplit(A[4],",")[[1]]
source_variant <- function(E) {
  s <- readLines("R/resample.R"); one <- function(p){g <- grep(p,s,fixed=TRUE); stopifnot(length(g)==1); g}
  g <- one("same_year <- obs_wyear_sub[obs_day0_idx] == obs_wyear_sub[sim_obs_idx[t_prev]]")
  s[g] <- paste0("if (O$side) { m <- (obs_precip_sub[obs_day0_idx] > 1) == (sim_daily_precip[t_prev] > 1); if (any(m)) obs_day0_idx <- obs_day0_idx[m] }
      if (O$frac) { fd <- abs(FRAC[obs_subset_idx[obs_day0_idx]] - FRAC[obs_subset_idx[sim_obs_idx[t_prev]]]); m <- fd <= max(min(fd), 0.25); obs_day0_idx <- obs_day0_idx[m] }\n", s[g])
  g <- one("obs_precip_sub  <- obs_daily_precip[obs_subset_idx]"); s[g] <- paste0(s[g], "\n if (O$root) { root_sd <- sapply(1:12, function(m) max(stats::sd(sqrt(obs_precip_sub[obs_month[obs_subset_idx] == m])), .05)) }")
  g <- one("knn_draw_pos <- .knn_draw_one_rank(")
  s[g] <- paste0("if (O$root) { precip_day0_anom <- (sqrt(obs_precip_sub[obs_day0_idx])) / root_sd[cur_month] * obs_month_sd_precip[[cur_month]]; cur_sim_daily_precip_anom <- sqrt(sim_daily_precip[t_prev]) / root_sd[cur_month] * obs_month_sd_precip[[cur_month]] }\n", s[g])
  h <- one("# Markov probabilities, one row per month of the simulation year."); s[h] <- "if (O$thr) { wet_threshold_by_month_order <- pmax(wet_threshold_by_month_order, 1); extreme_threshold_by_month_order <- pmax(extreme_threshold_by_month_order, wet_threshold_by_month_order) }"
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
          kk <- if (O$k3) min(3L,length(cd)) else max(1L, round(sqrt(length(cd))))
          D <- cbind(tr(obs_precip_sub[cd]) / sdp, obs_temp_sub[cd] / obs_month_sd_temp[[mm]]); G <- c(tr(ph) / sdp, th / obs_month_sd_temp[[mm]])
          if (O$t2) { D <- cbind(D, 0.7 * obs_temp_sub[pmax(cd - 1L, 1L)] / obs_month_sd_temp[[mm]]); G <- c(G, 0.7 * sim_daily_temp[max(t_prev - 1L, 1L)] / obs_month_sd_temp[[mm]]) }
          if (O$pc > 0) { D <- FE[obs_subset_idx[cd], , drop = FALSE]; G <- FE[obs_subset_idx[pv], ] }
          i <- cd[.knn_draw_one_rank(D, G, kk, rep(1, ncol(D)), daily_knn_u[t_sim], obs_weight_sub[cd])] + 1L
          sim_daily_precip[t_sim] <- obs_precip_sub[i]; sim_daily_temp[t_sim] <- obs_temp_sub[i]; sim_obs_date[t_sim] <- obs_date_sub[i]; sim_obs_idx[t_sim] <- i
          sim_precip_state[t_sim] <- (obs_precip_sub[i] > wet_threshold_by_month_order[m_idx]) + (obs_precip_sub[i] > extreme_threshold_by_month_order[m_idx])
          next
        }
      }"
  g <- one("continue_prob <- 0.6"); s[g] <- "continue_prob <- O$cp"
  eval(parse(text=s),E); E$resample_weather_dates
}
opt <- function(v) { k <- strsplit(v,"+",fixed=TRUE)[[1]]; list(side="side"%in%k,frac="frac"%in%k,root="root"%in%k,thr="thr"%in%k,nn="nn"%in%k,two="two"%in%k,w7="w7"%in%k,w15="w15"%in%k,k3="k3"%in%k,am=if("am"%in%k)1 else if("am2"%in%k)2 else 0,pc=if("pc4"%in%k)4 else if("pc"%in%k)8 else if ("pc20"%in%k)20 else 0,tw=if("t5"%in%k).5 else 1,all="all"%in%k,t2="t2"%in%k,cp=if("c8"%in%k).8 else if("c75"%in%k).75 else if("c7"%in%k).7 else .6) }
job <- function(j) {
  site <- J$site[j]; v <- J$v[j]; E <- new.env(parent=asNamespace("weathergenr")); f <- source_variant(E); E$O <- opt(v)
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
  o <- stat(seq_along(d)); z <- sapply(seq_len(NR),function(r) stat(match(f(ann,ann,ap,at,yr[1],ny,df,df,1,seed=r),d)))
  m <- rowMeans(z); q <- !names(o)%in%c("WEEK","CORT"); m[q] <- 100*(m[q]/o[q]-1); m[!q] <- 100*m[!q]; data.frame(site=sub(".nc","",site,fixed=TRUE),v,t(m)) }
J <- expand.grid(v=V,site=list.files(DIR,pattern="nc$"),stringsAsFactors=FALSE)
nc <- min(as.integer(A[5]),parallel::detectCores()-2L); cl <- parallel::makeCluster(nc); parallel::clusterExport(cl,ls()); invisible(parallel::clusterEvalQ(cl,library(weathergenr)))
r <- do.call(rbind,parallel::parLapplyLB(cl,seq_len(nrow(J)),job,chunk.size=1)); parallel::stopCluster(cl); saveRDS(r,file.path(S,paste0("variants-",basename(DIR),".rds")))
options(width=220); K <- r[-(1:2)]; cat("cores",nc,"\nmedian change against observed, % (WEEK, CORT: plain %)\n"); M <- aggregate(K,list(v=r$v),median); M[-1]<-round(M[-1],1); print(M[match(V,M$v),],row.names=FALSE)
cat("\nworst site, absolute\n"); M <- aggregate(abs(K),list(v=r$v),max); M[-1]<-round(M[-1],1); print(M[match(V,M$v),],row.names=FALSE)
cat("\nby site\n"); r$site <- substr(sub("weathergenr-climates_","",r$site),1,7); for (k in c("dry","wet","pmean","wetdays")) print(round(tapply(r[[k]],list(r$v,r$site),mean)[V,],1))
