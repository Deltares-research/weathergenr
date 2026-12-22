# Usage, from the repository root:
#   Rscript dev/tasks/t018/prototype-components.R dev/tasks/t018 <data folder> <runs> <variant,variant,...> <workers> [<grid>] [<years>] [<label>]
# Variants: old = daily step of 2.2.2 (tag v2.2.2, draws 120 years at random), d17 = daily step of 17 December
# (commit b502f68: exact weights for the nearest years, chain still draws every day), base = current daily step; add +pc1, +pc2, ... for the number of
# components of annual rain. Every variant uses simulated annual targets from the wavelet model.
# <grid>: all, or an odd number g for the centre g x g cells. <years>: first-last, for example 2006-2025.
# d17+s4 adds a chain state for days with a trace of rain (prototype-trace-state.R).
# df1.5 or wf0.7 set the dry or wet spell factor (old and d17 only, not with s4).
# <label>: added to the name of the result file.
# Prototype: improvements that keep the Markov chain. Options, joined by "+":
#  s4 = separate state for days with a trace of rain (up to 1 mm); o2 = chain looks back two days
#  srch = day chosen by spatial patterns among all analogue years; c75 = continue on 75 percent of days
#  every = the chain draws every day, and the next observed day is used only when it has the drawn state
A <- commandArgs(TRUE); S <- A[1]; DIR <- A[2]; NR <- as.integer(A[3]); V <- strsplit(A[4],",")[[1]]
G <- if (length(A)>5 && A[6]!="all") as.integer(A[6]) else 0L; YRS <- if (length(A)>6) { z <- as.integer(strsplit(A[7],"-")[[1]]); z[1]:z[2] } else NULL
L <- readLines(file.path(S,"prototype-variants.R")); one1 <- function(p){g<-grep(p,L,fixed=TRUE);stopifnot(length(g)==1);g}
STAT <- L[one1("  stat <- function(ix){"):(one1("  o <- stat(seq_along(d));")-1)]
prep <- function(y,D,o) {
  yr <- order(colSums((t(D$score)-D$target[y,])^2))[1:7]; S <- unlist(D$rows[yr]); w <- rep(1/(1:7),each=365); w <- w/mean(w); m <- D$mo[S]; p <- D$ap[S]; q <- weathergenr:::.weighted_quantile; n <- length(S)
  lo <- hi <- numeric(12); for (k in 1:12) { i <- m==k; lo[k] <- q(p[i],w[i],.2); z <- i & p>0; hi[k] <- q(p[z],w[z],.8) }
  hi[is.na(hi)] <- q(p[p>0],w[p>0],.8); hi <- pmax(hi,lo); st <- if (o$s4) (p>lo[m])+(p>pmax(lo,pmin(1,hi))[m])+(p>hi[m]) else (p>lo[m])+(p>hi[m]); K <- if (o$s4) 4L else 3L; if (o$pt>0L) { st <- D$pat[S]; K <- o$pt }
  ok <- which(S[-n]+1L==S[-1] & D$yr[S[-n]]==D$yr[S[-1]]); a <- 1/sqrt(length(ok)/12)
  P1 <- array(a,c(12,K,K)); f <- function(A,i,v){ z <- tapply(v,i,sum); k <- as.integer(names(z)); A[k] <- A[k]+z; A }
  for (sh in if (o$pt>0L) -1:1 else 0L) P1 <- f(P1,(m[ok]+sh-1L)%%12L+1L+12L*st[ok]+12L*K*st[ok+1L],w[ok]); T1 <- apply(P1,1:2,sum); P1 <- P1/as.vector(T1)
  P2 <- NULL; if (o$o2) { o3 <- ok[ok>1L]; o3 <- o3[S[o3-1L]+1L==S[o3] & D$yr[S[o3-1L]]==D$yr[S[o3]]]; P2 <- array(0,c(12,K,K,K))
    P2 <- f(P2,m[o3]+12L*st[o3-1L]+12L*K*st[o3]+12L*K*K*st[o3+1L],w[o3]); for (b in 1:K) P2[,b,,] <- P2[,b,,]+5*P1; P2 <- P2/as.vector(apply(P2,1:3,sum)) }
  sdp <- sapply(1:12,function(k) max(.1,sd(p[m==k]))); sdt <- sapply(1:12,function(k) max(.1,sd(D$at[S][m==k])))
  FE <- if (o$srch) D$FE[S,] else cbind(p/sdp[m],D$at[S]/sdt[m])
  has <- logical(n); has[ok] <- TRUE; list(S=S,w=w,st=st,P1=P1,P2=P2,FE=t(FE),has=has,doy=rep(1:365,7),yb=rep(1:7,each=365),m=m,K=K) }
sim <- function(D,o,seed) {
  set.seed(seed); N <- length(D$ann); out <- integer(365L*N); used <- 0; CACHE <<- list(); YR <- list()
  for (y in seq_len(N)) { ck <- as.character(y); if (is.null(CACHE[[ck]])) CACHE[[ck]] <<- prep(y,D,o); Q <- CACHE[[ck]]; st <- Q$st; K <- Q$K; u <- matrix(runif(365*3),3)
    pv <- sample.int(7,1,prob=1/(1:7))*365L-364L; out[(y-1L)*365L+1L] <- Q$S[pv]; s1 <- st[pv]; s2 <- s1
    for (t in 2:365) { nx <- if (Q$has[pv]) pv+1L else 0L; mp <- D$mo[t-1L]
      if (!o$every && u[1,t]<o$cp && nx>0L) { s2 <- s1; s1 <- st[nx]; pv <- nx; out[(y-1L)*365L+t] <- Q$S[pv]; next }
      pr <- if (o$o2) Q$P2[mp,s2+1L,s1+1L,] else Q$P1[mp,s1+1L,]; if (o$loc>0L) { dd <- (t-2L+(-5:5)); dd <- dd[dd>=1L&dd<365L]; ca <- rep((0:6)*365L,each=length(dd))+dd; ca <- ca[st[ca]==s1 & ca!=pv & ca!=pv-1L]
        if (length(ca)) { ds <- colSums((Q$FE[,ca,drop=FALSE]-Q$FE[,pv])^2); ca <- ca[order(ds)[seq_len(min(o$loc,length(ca)))]]; wa <- Q$w[ca]; lp <- pr*o$pm; for (b in seq_len(K)) lp[b] <- lp[b]+sum(wa[st[ca+1L]==b-1L]); pr <- lp/sum(lp) } }
      to <- findInterval(u[2,t],cumsum(pr)); if (to>=K) to <- K-1L; used <- used+1
      if (o$every && nx>0L && st[nx]==to && u[1,t]<o$cp) { s2 <- s1; s1 <- to; pv <- nx; out[(y-1L)*365L+t] <- Q$S[pv]; next }
      cd <- NULL; for (h in if (o$w15) c(15L,30L) else c(3L,10L,30L)) { dd <- (t-1L+(-h:h)); dd <- dd[dd>=1L&dd<365L]; cd <- rep((0:6)*365L,each=length(dd))+dd; cd <- cd[st[cd]==s1 & st[cd+1L]==to & cd!=pv-1L]; if (o$srch||o$every) cd <- cd[cd!=pv]; if (length(cd)) break }
      if (!length(cd)) { cd <- which(Q$m==D$mo[t] & st==to & seq_along(st)>1L)-1L; if (!length(cd)) cd <- which(Q$m==D$mo[t])-1L; cd <- cd[cd>0L] }
      if (o$o2) { z <- cd[cd>1L & st[pmax(cd-1L,1L)]==s2]; if (length(z)) cd <- z }
      if (!o$srch) { z <- cd[Q$yb[cd]==Q$yb[pv]]; if (length(z)) cd <- z }
      k <- if (o$srch) min(5L,length(cd)) else max(1L,round(sqrt(length(cd)))); ds <- colSums((Q$FE[,cd,drop=FALSE]-Q$FE[,pv])^2); r <- order(ds)[seq_len(k)]; g <- cumsum(Q$w[cd[r]]/seq_len(k)); pv <- cd[r[findInterval(u[3,t]*g[k],g)+1L]]+1L
      s2 <- s1; s1 <- st[pv]; out[(y-1L)*365L+t] <- Q$S[pv] } }
  USED <<- used/length(out); out }
opt <- function(v) { k <- strsplit(v,"+",fixed=TRUE)[[1]]; list(s4="s4"%in%k,o2="o2"%in%k,srch="srch"%in%k,every="every"%in%k,w15="w15"%in%k,occ="occ"%in%k,pt={z<-grep("^p[0-9]+$",k,value=TRUE); if(length(z)) as.integer(substring(z,2)) else 0L},old=any(c("old","d17")%in%k),df={z<-grep("^df[0-9.]+$",k,value=TRUE); if(length(z)) as.numeric(substring(z,3)) else 1},wf={z<-grep("^wf[0-9.]+$",k,value=TRUE); if(length(z)) as.numeric(substring(z,3)) else 1},ref=if("d17"%in%k) "b502f68" else "v2.2.2",nc={z<-grep("^pc[0-9]+$",k,value=TRUE); if(length(z)) as.integer(substring(z,3)) else 0L},loc=if("loc5"%in%k)5L else if("loc10"%in%k)10L else 0L,pm=if("loc5"%in%k)1 else 2,cp=if("c75"%in%k).75 else if ("every"%in%k) 1 else .6) }
job <- function(j) { site <- J$site[j]; v <- J$v[j]; o <- opt(v); CACHE <<- list()
  x <- suppressMessages(weathergenr::read_netcdf(file.path(DIR,site))); keep <- format(x$date,"%m-%d")!="02-29"; if (!is.null(YRS)) keep <- keep & as.integer(format(x$date,"%Y"))%in%YRS; d <- x$date[keep]
  if (G>0L) { g <- x$grid; h <- (G-1L)/2; x$data <- x$data[abs(g$xind-stats::median(unique(g$xind)))<=h & abs(g$yind-stats::median(unique(g$yind)))<=h] }
  cells <- seq_along(x$data); if (length(cells)>16) cells <- round(seq(1,length(cells),length.out=16))
  PA <- sapply(x$data,function(z) z$precip[keep]); TA <- sapply(x$data,function(z) z$temp[keep]); ap <- rowMeans(PA); at <- rowMeans(TA); P <- PA[,cells]; TT <- TA[,cells]
  yr <- as.integer(format(d,"%Y")); mo <- as.integer(format(d,"%m")); ann <- as.numeric(tapply(ap,yr,mean)); ny <- length(ann); D <- list(ann=ann,ap=ap,at=at,mo=mo,yr=yr,rows=split(seq_along(d),yr)); stopifnot(all(lengths(D$rows)==365))
  PAL <- PA; AN <- rowsum(PA,yr)/365
  if (o$srch) { block <- function(M,np) { M <- M-apply(M,2,function(z) ave(z,mo)); e <- eigen(crossprod(M),symmetric=TRUE); k <- min(np,ncol(M)); Z <- M%*%e$vectors[,seq_len(k),drop=FALSE]; Z/sqrt(ave(rowSums(M^2),mo)) }
    z <- sqrt(ap); z <- z-ave(z,mo); D$FE <- cbind(block(sqrt(PA),8),block(TA,8),2*z/ave(z,mo,FUN=sd)) }; if (o$pt>0L) { M <- if (o$occ) (PA>1)*1 else sqrt(PA); M <- sweep(M,2,colMeans(M)); e <- eigen(crossprod(M),symmetric=TRUE); Z <- M%*%e$vectors[,seq_len(min(8L,ncol(M)))]; set.seed(1); D$pat <- suppressWarnings(kmeans(Z,o$pt,iter.max=50,nstart=2)$cluster)-1L }; PA <- TA <- x <- NULL
  hot <- apply(TT,2,quantile,.95); cold <- apply(TT,2,quantile,.05); eval(parse(text=STAT)); o1 <- stat(seq_along(d))
  warm <- function(x,seed) { m <- mean(x); w <- weathergenr::analyze_wavelet_additive(series=x-m,signif=.9,noise="red",min_period=2,detrend=TRUE,filter="la8",n_levels=NULL,include_smooth=TRUE,cwt_mode="complete",diagnostics=FALSE)
    p <- weathergenr::simulate_warm(components=w$components,n=ny,n_sim=1500,seed=seed,match_variance=TRUE,verbose=FALSE)
    weathergenr::filter_warm_pool(obs_series=x-m,sim_series=p,n_select=NR,seed=seed+1L,make_plots=FALSE,verbose=FALSE,wavelet_args=list(signif_level=.9,noise_type="red",period_lower_limit=2,detrend=TRUE))$selected+m }
  Z <- scale(AN); pc <- prcomp(Z,center=FALSE); obsPC <- pc$x; oc <- cor(AN); up <- upper.tri(oc); NP <- min(5L,ncol(obsPC)); con0 <- sqrt(mean((Z-rowMeans(Z))^2))
  if (o$nc==0L) { D$score <- matrix(ann); TG <- list(warm(ann,11L)) } else { D$score <- obsPC[,seq_len(o$nc),drop=FALSE]; TG <- lapply(seq_len(o$nc),function(q) warm(D$score[,q],11L+100L*q)) }
  if (o$old) { OLD <- new.env(parent=asNamespace("weathergenr")); L2 <- system2("git",c("show",paste0(o$ref,":R/resample.R")),stdout=TRUE)
    if (o$ref=="v2.2.2") { g <- grep("candidates = obs_annual_precip,",L2,fixed=TRUE); L2[g] <- "candidates = SCORE,"; g <- grep("target = sim_annual_precip[y],",L2,fixed=TRUE); stopifnot(length(g)==1); L2[g] <- "target = TARGET[y,]," }
    else { g <- grep("obs_year_rank <- order(abs(obs_annual_precip - sim_annual_precip[y]))[seq_len(k_annual)]",L2,fixed=TRUE); stopifnot(length(g)==1); L2[g] <- "obs_year_rank <- order(colSums((t(SCORE) - TARGET[y, ])^2))[seq_len(k_annual)]" }
    if (o$s4) { stopifnot(o$ref=="b502f68"); source(file.path(S,"prototype-trace-state.R"),local=TRUE); OLD <- trace_state_env(1,scores=TRUE) } else eval(parse(text=L2),OLD) }
  z <- sapply(seq_len(NR),function(r) { D$target <- sapply(TG,function(g) g[,r]); D$target <- matrix(D$target,ny); ix <- if (o$old) { OLD$SCORE <- D$score; OLD$TARGET <- D$target; d2 <- as.Date("1981-01-01"); dd <- data.frame(date=d,month=mo,day=as.integer(format(d,"%d")),wyear=yr)
      match(do.call(OLD$resample_weather_dates,c(list(ann,ann,D$ap,D$at,yr[1],ny,dd,dd,1,wet_q=.3,extreme_q=.8,dry_spell_factor=rep(o$df,12),wet_spell_factor=rep(o$wf,12),seed=2000L+r),if (o$ref=="v2.2.2") list(annual_knn_n=120))),d) } else sim(D,o,2000L+r); a <- stat(ix)
    sy <- rep(seq_len(ny),each=365); A2 <- rowsum(PAL[ix,],sy)/365; Z2 <- sweep(sweep(A2,2,attr(Z,"scaled:center")),2,attr(Z,"scaled:scale"),"/"); P2 <- Z2%*%pc$rotation; C2 <- Z2-rowMeans(Z2); C2 <- sweep(C2,2,colMeans(C2)); sp <- rep(NA_real_,5); sp[seq_len(NP)] <- apply(P2[,seq_len(NP),drop=FALSE],2,sd)/apply(obsPC[,seq_len(NP),drop=FALSE],2,sd); sm <- interaction(sy,rep(mo[1:365],ny)); c2 <- cor(A2)
    c(a[setdiff(names(a),c("CORT","annsd"))],cellsd=mean(apply(A2,2,sd)/apply(AN,2,sd)),area_sd=sd(rowMeans(A2))/sd(ann),corr=mean(c2[up])-mean(oc[up]),corr_rmse=sqrt(mean((c2[up]-oc[up])^2)),contrast=sqrt(mean(C2^2))/con0,sdPC1=sp[1],sdPC2=sp[2],sdPC3=sp[3],sdPC4=sp[4],sdPC5=sp[5],dry3=min(stats::filter(rowMeans(A2),rep(1/3,3)),na.rm=TRUE)/min(stats::filter(ann,rep(1/3,3)),na.rm=TRUE)) })
  q <- setdiff(names(o1),c("WEEK","CORT","annsd")); z[q,] <- 100*(z[q,]/o1[q]-1); z["WEEK",] <- 100*z["WEEK",]; e <- c("cellsd","area_sd","contrast","sdPC1","sdPC2","sdPC3","sdPC4","sdPC5","dry3"); z[e,] <- 100*(z[e,]-1); z[c("corr","corr_rmse"),] <- 100*z[c("corr","corr_rmse"),]
  data.frame(site=substr(sub("weathergenr-climates_","",sub(".nc","",site,fixed=TRUE)),1,8),v,rep=seq_len(NR),t(z)) }
J <- expand.grid(v=V,site=list.files(DIR,pattern="nc$"),stringsAsFactors=FALSE); cl <- parallel::makeCluster(as.integer(A[5])); parallel::clusterExport(cl,setdiff(ls(),"cl")); invisible(parallel::clusterEvalQ(cl,library(weathergenr)))
r <- do.call(rbind,parallel::parLapplyLB(cl,seq_len(nrow(J)),job,chunk.size=1)); parallel::stopCluster(cl); dir.create(file.path(S,".tmp"),FALSE); saveRDS(r,file.path(S,".tmp",paste0("annual-",basename(DIR),"-",NR,if (G>0L) paste0("-g",G),if (!is.null(YRS)) paste0("-y",A[7]),if (length(A)>7) paste0("-",A[8]),".rds"))); options(width=210)
M <- c("dry","wet","drymax","p5day","pmean","msd","WEEK","cellsd","area_sd","contrast","corr","corr_rmse","sdPC1","sdPC2","sdPC3","sdPC4","sdPC5","dry3"); cat("mean over climates, change against observed in % (standard error); corr in points x100\n")
print(noquote(t(sapply(M,function(m) sapply(V,function(v){x<-r[r$v==v,]; s<-tapply(x[[m]],x$site,mean); se<-tapply(x[[m]],x$site,function(q) sd(q)/sqrt(length(q))); sprintf("%5.1f (%.1f)",mean(s),sqrt(sum(se^2))/length(s))})))))
