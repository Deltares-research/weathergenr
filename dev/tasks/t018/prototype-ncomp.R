# Usage: Rscript dev/tasks/t018/prototype-ncomp.R <data folder> [<data folder>]
A <- commandArgs(TRUE)
options(width=170)
f <- function(p) { x <- suppressMessages(weathergenr::read_netcdf(p)); y <- as.integer(format(x$date,"%Y")); M <- sapply(x$data,function(z) tapply(z$precip,y,mean)); n <- nrow(M); ev <- function(Z) { v <- svd(scale(Z))$d^2; v/sum(v) }
  v <- ev(M); cv <- cumsum(v); set.seed(1); nul <- replicate(200,ev(apply(M,2,sample))); pa <- which(v <= apply(nul,1,quantile,.95))[1]-1L
  # North: neighbouring eigenvalues must differ by more than the sampling error
  sep <- v[-n]-v[-1] > v[-n]*sqrt(2/n); north <- which(!sep)[1]-1L
  # stability: how well do components from one random half of the years match those of the other half
  k <- min(6,ncol(M)); st <- rowMeans(replicate(100,{ i <- sample(n,n%/%2); a <- svd(scale(M[i,]))$v[,1:k,drop=FALSE]; b <- svd(scale(M[-i,]))$v[,1:k,drop=FALSE]; apply(abs(crossprod(a,b)),1,max) }))
  data.frame(site=substr(sub("weathergenr-climates_","",basename(p)),1,8),PC1=round(100*v[1]),to2=round(100*cv[2]),to3=round(100*cv[3]),to5=round(100*cv[min(5,length(cv))]),n70=which(cv>=.7)[1],n80=which(cv>=.8)[1],n90=which(cv>=.9)[1],min5pct=sum(v>=.05),random_test=pa,north=north,t(round(setNames(st,paste0("stab",1:k)),2)),row.names=NULL) }
cl <- parallel::makeCluster(8); for (d in A) print(do.call(rbind,parallel::parLapply(cl,list.files(d,"nc$",full.names=TRUE),f)),row.names=FALSE); parallel::stopCluster(cl)
