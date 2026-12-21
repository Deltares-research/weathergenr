# Prototype: improvements that keep the Markov chain. Options, joined by "+":
#  s4 = separate state for days with a trace of rain (up to 1 mm); o2 = chain looks back two days
#  srch = day chosen by spatial patterns among all analogue years; c75 = continue on 75 percent of days
#  every = the chain draws every day, and the next observed day is used only when it has the drawn state
A <- commandArgs(TRUE); S <- A[1]; DIR <- A[2]; NR <- as.integer(A[3]); V <- strsplit(A[4],",")[[1]]
L <- readLines(file.path(S,"prototype-variants.R")); one1 <- function(p){g<-grep(p,L,fixed=TRUE);stopifnot(length(g)==1);g}
STAT <- L[one1("  stat <- function(ix){"):(one1("  o <- stat(seq_along(d));")-1)]
prep <- function(y,D,o) {
  yr <- order(abs(D$ann-D$ann[y]))[1:7]; S <- unlist(D$rows[yr]); w <- rep(1/(1:7),each=365); w <- w/mean(w); m <- D$mo[S]; p <- D$ap[S]; q <- weathergenr:::.weighted_quantile; n <- length(S)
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
  set.seed(seed); N <- length(D$ann); out <- integer(365L*N); used <- 0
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
opt <- function(v) { k <- strsplit(v,"+",fixed=TRUE)[[1]]; list(s4="s4"%in%k,o2="o2"%in%k,srch="srch"%in%k,every="every"%in%k,w15="w15"%in%k,occ="occ"%in%k,pt={z<-grep("^p[0-9]+$",k,value=TRUE); if(length(z)) as.integer(substring(z,2)) else 0L},loc=if("loc5"%in%k)5L else if("loc10"%in%k)10L else 0L,pm=if("loc5"%in%k)1 else 2,cp=if("c75"%in%k).75 else if ("every"%in%k) 1 else .6) }
job <- function(j) { site <- J$site[j]; v <- J$v[j]; o <- opt(v); CACHE <<- list()
  x <- suppressMessages(weathergenr::read_netcdf(file.path(DIR,site))); keep <- format(x$date,"%m-%d")!="02-29"; d <- x$date[keep]
  cells <- seq_along(x$data); if (length(cells)>16) cells <- round(seq(1,length(cells),length.out=16))
  PA <- sapply(x$data,function(z) z$precip[keep]); TA <- sapply(x$data,function(z) z$temp[keep]); ap <- rowMeans(PA); at <- rowMeans(TA); P <- PA[,cells]; TT <- TA[,cells]
  yr <- as.integer(format(d,"%Y")); mo <- as.integer(format(d,"%m")); ann <- as.numeric(tapply(ap,yr,mean)); ny <- length(ann); D <- list(ann=ann,ap=ap,at=at,mo=mo,yr=yr,rows=split(seq_along(d),yr)); stopifnot(all(lengths(D$rows)==365))
  if (o$srch) { block <- function(M,np) { M <- M-apply(M,2,function(z) ave(z,mo)); e <- eigen(crossprod(M),symmetric=TRUE); k <- min(np,ncol(M)); Z <- M%*%e$vectors[,seq_len(k),drop=FALSE]; Z/sqrt(ave(rowSums(M^2),mo)) }
    z <- sqrt(ap); z <- z-ave(z,mo); D$FE <- cbind(block(sqrt(PA),8),block(TA,8),2*z/ave(z,mo,FUN=sd)) }; if (o$pt>0L) { M <- if (o$occ) (PA>1)*1 else sqrt(PA); M <- sweep(M,2,colMeans(M)); e <- eigen(crossprod(M),symmetric=TRUE); Z <- M%*%e$vectors[,seq_len(min(8L,ncol(M)))]; set.seed(1); D$pat <- suppressWarnings(kmeans(Z,o$pt,iter.max=50,nstart=2)$cluster)-1L }; PA <- TA <- x <- NULL
  hot <- apply(TT,2,quantile,.95); cold <- apply(TT,2,quantile,.05); eval(parse(text=STAT)); o1 <- stat(seq_along(d))
  z <- sapply(seq_len(NR),function(r) { a <- stat(sim(D,o,2000L+r)); c(a,CHAIN=USED) }); q <- setdiff(names(o1),c("WEEK","CORT")); z[q,] <- 100*(z[q,]/o1[q]-1); for (n in c("WEEK","CORT","CHAIN")) z[n,] <- 100*z[n,]
  data.frame(site=substr(sub("weathergenr-climates_","",sub(".nc","",site,fixed=TRUE)),1,8),v,rep=seq_len(NR),t(z)) }
J <- expand.grid(v=V,site=list.files(DIR,pattern="nc$"),stringsAsFactors=FALSE); cl <- parallel::makeCluster(as.integer(A[5])); parallel::clusterExport(cl,setdiff(ls(),"cl")); invisible(parallel::clusterEvalQ(cl,library(weathergenr)))
r <- do.call(rbind,parallel::parLapplyLB(cl,seq_len(nrow(J)),job,chunk.size=1)); parallel::stopCluster(cl); dir.create(file.path(S,".tmp"),FALSE); saveRDS(r,file.path(S,".tmp",paste0("window-",basename(DIR),"-",NR,".rds"))); options(width=210)
M <- c("dry","wet","drymax","wetdays","pmean","p99","p5day","heat","cold","annsd","WEEK","CHAIN"); cat("mean over climates, % (standard error)\n")
print(noquote(sapply(M,function(m) sapply(V,function(v){x<-r[r$v==v,]; s<-tapply(x[[m]],x$site,mean); se<-tapply(x[[m]],x$site,function(q) sd(q)/sqrt(length(q))); sprintf("%5.1f (%.1f)",mean(s),sqrt(sum(se^2))/length(s))}))))
for (m in c("dry","wet")) { cat("\n",m,"by climate\n"); print(round(tapply(r[[m]],list(r$v,r$site),mean)[V,,drop=FALSE],1)) }
