# Isolates the daily step: the observed annual series is the target, so only resampling matters.
suppressMessages(library(weathergenr)); S <- commandArgs(TRUE)[1]; NR <- 8L
sites <- sub("\\.nc$","",list.files("inst/extdata/climates",pattern="nc$"))
one <- function(site) {
  x <- suppressMessages(read_netcdf(file.path("inst/extdata/climates",paste0(site,".nc"))))
  keep <- format(x$date,"%m-%d")!="02-29"; d <- x$date[keep]
  P <- sapply(x$data,function(z) z$precip[keep]); T <- sapply(x$data,function(z) z$temp[keep])
  p <- as.integer(format(d,"%Y")); df <- data.frame(date=d,month=as.integer(format(d,"%m")),day=as.integer(format(d,"%d")),wyear=p)
  ap <- rowMeans(P); at <- rowMeans(T); ann <- as.numeric(tapply(ap,p,mean)); ny <- length(ann)
  stat <- function(ix, jump=NULL) {
    W <- P[ix,,drop=FALSE]>1; n <- nrow(W)
    sp <- function(v) mean(unlist(lapply(seq_len(ncol(W)),function(k){r<-rle(W[,k]); r$lengths[r$values==v]})))
    a <- W[-n,]; b <- W[-1,]
    c(dry=sp(FALSE),wet=sp(TRUE),wetdays=365*mean(W),pDD=mean(!b[!a]),pWW=mean(b[a]))
  }
  obs <- stat(seq_along(d))
  sims <- sapply(seq_len(NR),function(r){
    s <- resample_weather_dates(ann,ann,ap,at,p[1],ny,df,df,1,wet_q=.2,extreme_q=.8,seed=r)
    ix <- match(s,d); n <- length(ix); st <- stat(ix)
    W <- P[ix,]>1; a <- W[-n,]; b <- W[-1,]; cont <- diff(ix)==1
    st <- c(st, share_cont=mean(cont), DDc=mean(!b[cont,][!a[cont,]]),DDj=mean(!b[!cont,][!a[!cont,]]),
            WWc=mean(b[cont,][a[cont,]]),WWj=mean(b[!cont,][a[!cont,]]))
    st })
  m <- rowMeans(sims); data.frame(site,dry_o=obs["dry"],dry_pc=100*(m["dry"]/obs["dry"]-1),wet_o=obs["wet"],wet_pc=100*(m["wet"]/obs["wet"]-1),
    days_o=obs["wetdays"],days_pc=100*(m["wetdays"]/obs["wetdays"]-1),cont=m["share_cont"],
    DDobs=obs["pDD"],DDcont=m["DDc"],DDjump=m["DDj"],WWobs=obs["pWW"],WWcont=m["WWc"],WWjump=m["WWj"],
    thr0=mean(tapply(ap,df$month,quantile,.2,type=1)),row.names=NULL)
}
cl <- parallel::makeCluster(8); parallel::clusterExport(cl,c("NR")); parallel::clusterEvalQ(cl,library(weathergenr))
r <- do.call(rbind,parallel::parLapplyLB(cl,sites,one)); parallel::stopCluster(cl)
options(width=200); r[-1] <- round(r[-1],3); print(r,row.names=FALSE)
