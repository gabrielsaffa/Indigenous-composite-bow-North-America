## master script for "Uncovering the evolutionary history of the composite bow in North America"
## includes phylogenetic reconstructions, multilevel modeling 
## as well as the code for all figures in the main text and SI


setwd("")
library(ape)
library(caper)
library(vegan)
library(geodata)
library(phytools)
library(data.table)
library(rethinking)


## tree file can be accessed here: https://github.com/rbouckaert/global-language-tree-pipeline/releases/
## note, however, that there might be newer releases of the tree
tree <- read.nexus("EDGE6635-merged-relabelled.tree")
data <- fread("NA_bows.csv",encoding="Latin-1",header=TRUE) # N=275
data <- data[complete.cases(data$Language_supertree_name,data$AWC_binary),] # N=194
tree_pruned <- keep.tip(tree,data$Language_supertree_name) # N=145
tree_pruned <- ladderize(tree_pruned)
tree_names <- data$Name[match(tree_pruned$tip.label,data$Language_supertree_name)] 
tree_pruned$tip.label <- tree_names # assign EA labels to the tree

## write the pruned data
data_pruned <- unique(data,by="Language_supertree_name")
write.csv(data_pruned,file="NA_bows_pruned.csv",row.names=FALSE)


## compute phylogenetic signal using Fritz and Purvis' D
data_pruned <- read.csv("NA_bows_pruned.csv",header=TRUE)
bow_data <- comparative.data(tree_pruned,data_pruned,Name,na.omit=FALSE)
D_AWC <- phylo.d(bow_data,binvar=AWC_binary,permut=2000) # AWC
D_AWC # 0.14; pBM=0.20
D_WSF <- phylo.d(bow_data,binvar=Wood_sinew_free,permut=2000) # wood-sinew-free
D_WSF # -0.21; pBM=0.78
D_WS <- phylo.d(bow_data,binvar=Wood_sinew,permut=2000) # wood-sinew
D_WS # 0.12; pBM=0.27
D_HS <- phylo.d(bow_data,binvar=Horn_sinew,permut=2000) # horn-sinew
D_HS # 0.48; pBM=0.06


## ancestral state reconstruction using stochastic character mapping of Bollback
## we'll fix the value for the Eskimo-Aleut ancestor to zero
## AWC (Fig S1)
data <- read.csv("NA_bows_pruned.csv",header=TRUE,row.names=1)
nsim <- 2000
pi <- c(1,0)
plotTree(tree_pruned,lwd=1,fsize=0.5,offset=0.2)
nodelabels() # get the no. of desired node label
tree_pruned_146 <- bind.tip(tree_pruned,"252",edge.length=0,where=252) # add a node with branch length=0 right next to the Eskimo-Aleut ancestor
tree_pruned_146$tip.label # get tip number of the added node
AWC <- data$AWC_binary
AWC <- append(AWC,0,46) # add a new row with 0 to our bow coding variable
data_app <- append(rownames(data),"252",46) # add the corresponding row to the list of societies
AWC <- setNames(AWC,data_app)
sim_AWC <- make.simmap(tree_pruned_146,AWC,model="ARD",Q="empirical",nsim=nsim,pi=pi)
sim_AWC_145 <- lapply(sim_AWC,drop.tip.simmap,tip="252") # drop the artificial node from the posterior distribution of trees
class(sim_AWC_145) <- "multiPhylo"
sim_AWC_pd <- describe.simmap(sim_AWC_145)
cols <- setNames(c("gray90","#d3b91d"),levels(as.factor(AWC)))
plot(sim_AWC_pd,offset=0.5,fsize=0.45,lwd=1,cex=c(0.2,0.2),colors=cols)
legend(0,11,legend=c("present","absent"),
       pt.bg=c("#d3b91d","gray90"),
       title="composite bow",title.font=2,
       col="gray25",pch=21,ncol=2)


## wood-sinew-free (Fig S2)
WSF <- data$Wood_sinew_free
WSF <- append(WSF,0,46)
WSF <- setNames(WSF,data_app)
sim_WSF <- make.simmap(tree_pruned_146,WSF,model="ARD",Q="empirical",nsim=nsim,pi=pi)
sim_AWC_145 <- lapply(sim_WSF,drop.tip.simmap,tip="252")
class(sim_AWC_145) <- "multiPhylo"
sim_WSF_pd <- describe.simmap(sim_AWC_145)
cols <- setNames(c("gray90","#784617"),levels(as.factor(WSF)))
plot(sim_WSF_pd,offset=0.5,fsize=0.45,lwd=1,cex=c(0.2,0.2),colors=cols)
legend(0,11,legend=c("present","absent"),
       pt.bg=c("#784617","gray90"),
       title="free–sinew bow",title.font=2,
       col="gray25",pch=21,ncol=2)


## wood-sinew (Fig S3)
## we don't fix any internal nodes
WS <- data$Wood_sinew
WS <- setNames(WS,rownames(data))
sim_WS <- make.simmap(tree_pruned,WS,model="ARD",Q="empirical",nsim=nsim,pi=pi)
sim_WS_pd <- describe.simmap(sim_WS)
cols <- setNames(c("gray90","#5E8C7B"),levels(as.factor(WS)))
plot(sim_WS_pd,offset=0.5,fsize=0.45,lwd=1,cex=c(0.2,0.2),colors=cols)
legend(0,11,legend=c("present","absent"),
       pt.bg=c("#5E8C7B","gray90"),
       title="glued–sinew–wood bow",title.font=2,
       col="gray25",pch=21,ncol=2)


## horn-sinew (Fig S4)
## we'll fix the ancestor of the Numic to zero
plotTree(tree_pruned,lwd=1,fsize=0.5,offset=0.2)
nodelabels()
tree_pruned_275 <- bind.tip(tree_pruned,"275",edge.length=0,where=275) # add a node with branch length=0 right next to the Numic ancestor
tree_pruned_275$tip.label # get tip number of the added node
HS <- data$Horn_sinew
HS <- append(HS,0,65) # add a new row with 0 to our bow coding variable
data_app <- append(rownames(data),"275",65) # add the corresponding row to the list of societies
HS <- setNames(HS,data_app)
sim_HS <- make.simmap(tree_pruned_275,HS,model="ARD",Q="empirical",nsim=nsim,pi=pi)
sim_HS_145 <- lapply(sim_HS,drop.tip.simmap,tip="275")
class(sim_HS_145) <- "multiPhylo"
sim_HS_pd <- describe.simmap(sim_HS_145)
cols <- setNames(c("gray90","#FC4E07"),levels(as.factor(HS)))
plot(sim_HS_pd,offset=0.5,fsize=0.45,lwd=1,cex=c(0.2,0.2),colors=cols)
legend(0,11,legend=c("present","absent"),
       pt.bg=c("#FC4E07","gray90"),
       title="glued–sinew–horn bow",title.font=2,
       col="gray25",pch=21,ncol=2)


## plot the trees in a panel (Fig 2)
par(mfrow=c(2,2),mar=c(5.1,5.1,3.1,2.1))
cols <- setNames(c("gray90","#d3b91d"),levels(as.factor(AWC)))
plot(sim_AWC_pd,ftype="off",lwd=1,cex=c(0.35,0.2),colors=cols)
legend(0,13,legend=c("present","absent"),
       pt.bg=c("#d3b91d","gray90"),
       title="composite bow",title.font=2,
       col="gray25",pch=21,ncol=2)
cols <- setNames(c("gray90","#784617"),levels(as.factor(WSF)))
plot(sim_WSF_pd,ftype="off",lwd=1,cex=c(0.35,0.2),colors=cols)
legend(0,13,legend=c("present","absent"),
       pt.bg=c("#784617","gray90"),
       title="free–sinew bow",title.font=2,
       col="gray25",pch=21,ncol=2)
cols <- setNames(c("gray90","#5E8C7B"),levels(as.factor(WS)))
plot(sim_WS_pd,ftype="off",lwd=1,cex=c(0.35,0.2),colors=cols)
legend(0,13,legend=c("present","absent"),
       pt.bg=c("#5E8C7B","gray90"),
       title="glued–sinew–wood bow",title.font=2,
       col="gray25",pch=21,ncol=2)
cols <- setNames(c("gray90","#FC4E07"),levels(as.factor(HS)))
plot(sim_HS_pd,ftype="off",lwd=1,cex=c(0.35,0.2),colors=cols)
legend(0,13,legend=c("present","absent"),
       pt.bg=c("#FC4E07","gray90"),
       title="glued–sinew–horn bow",title.font=2,
       col="gray25",pch=21,ncol=2)


## Bayesian multilevel models
## this section assesses the contribution of phylogeny and geography to the variation in composite bows
soc <- data_pruned$Name
Dphy <- cophenetic(tree_pruned) # compute phylogenetic distance matrix
Dphy <- Dphy[soc,soc]/max(Dphy)
Dgeo <- as.matrix(dist(data_pruned[,c(7:8)],method="euclid"),nrow=length(soc),ncol=length(soc)) # compute geographic distance matrix
N <- length(soc)
society <- 1:N

d <- list(WSF=data_pruned$Wood_sinew_free,
          WS=data_pruned$Wood_sinew,
          HS=data_pruned$Horn_sinew,
          AWC=data_pruned$AWC_binary,
          society=society,
          Dphy=Dphy,
          Dgeo=Dgeo,
          N=N
)


## AWC - intercept-only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a,
  
  a ~ normal(0,1)
)

awc_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## AWC - phylogeny only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + phy[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  a ~ normal(0,1),
  eta_phy ~ exponential(1),
  rho_phy ~ exponential(1)
)

awc_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## AWC - geography only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + geo[society],
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  eta_geo ~ exponential(1),
  rho_geo ~ exponential(1)
)

awc_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## AWC - phylogeny and geography
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

awc_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(awc_m1,awc_m2,awc_m3,awc_m4,func=WAIC) # compare out-of-sample performance of the models using WAIC
# WAIC   SE dWAIC  dSE pWAIC weight
# awc_m4 130.3 7.83   0.0   NA  20.3      1
# awc_m3 144.9 8.72  14.7 4.26  18.2      0
# awc_m2 145.1 7.54  14.8 5.23  22.9      0
# awc_m1 202.7 0.19  72.5 7.87   0.9      0


## WSF - intercept-only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a,
  
  a ~ normal(0,1)
)

wsf_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WSF - phylogeny only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + phy[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  a ~ normal(0,1),
  eta_phy ~ exponential(1),
  rho_phy ~ exponential(1)
)

wsf_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WSF - geography only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + geo[society],
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  eta_geo ~ exponential(1),
  rho_geo ~ exponential(1)
)

wsf_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WSF - phylogeny and geography
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

wsf_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(wsf_m1,wsf_m2,wsf_m3,wsf_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# wsf_m4  65.2  9.94   0.0    NA   8.6   0.80
# wsf_m2  68.1 10.12   2.9  4.91   8.7   0.19
# wsf_m3  74.0 12.45   8.7  4.42   9.0   0.01
# wsf_m1 122.1 14.55  56.9 10.09   1.0   0.00


## WS - intercept-only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a,
  
  a ~ normal(0,1)
)

ws_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WS - phylogeny only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + phy[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  a ~ normal(0,1),
  eta_phy ~ exponential(1),
  rho_phy ~ exponential(1)
)

ws_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WS - geography only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + geo[society],
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  eta_geo ~ exponential(1),
  rho_geo ~ exponential(1)
)

ws_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## WS - phylogeny and geography
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

ws_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(ws_m1,ws_m2,ws_m3,ws_m4,func=WAIC)
# WAIC   SE dWAIC  dSE pWAIC weight
# ws_m4 119.1 7.97   0.0   NA  17.9   0.94
# ws_m3 124.5 9.05   5.5 2.95  16.4   0.06
# ws_m2 140.4 7.28  21.3 6.54  23.1   0.00
# ws_m1 192.3 6.45  73.3 8.11   1.0   0.00


## HS - intercept-only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a,
  
  a ~ normal(0,1)
)

hs_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## HS - phylogeny only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + phy[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  a ~ normal(0,1),
  eta_phy ~ exponential(1),
  rho_phy ~ exponential(1)
)

hs_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## HS - geography only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + geo[society],
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  eta_geo ~ exponential(1),
  rho_geo ~ exponential(1)
)

hs_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


## HS - phylogeny and geography
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

hs_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(hs_m1,hs_m2,hs_m3,hs_m4,func=WAIC)
# WAIC    SE dWAIC  dSE pWAIC weight
# hs_m3  68.8  9.94   0.0   NA   8.2   0.79
# hs_m4  71.5 10.27   2.7 1.76   9.1   0.21
# hs_m2  95.3 14.03  26.5 7.39   7.8   0.00
# hs_m1 102.6 14.98  33.8 8.25   0.8   0.00


## extract posteriors from models with both components
awc_post <- extract.samples(awc_m4)
wsf_post <- extract.samples(wsf_m4)
ws_post <- extract.samples(ws_m4)
hs_post <- extract.samples(hs_m4)


## Fig S5
{
## AWC
par(mfrow=c(2,2),mar=c(5.1,5.1,3.1,2.1))
x_seq <- seq(from=0,to=2,length.out=100)
plot(NULL,xlim=c(0,2),ylim=c(0,10),xlab="distance",ylab="covariance",main="",cex.axis=1.5,cex.lab=1.5)
mtext("A",3,line=0.25,adj=0,cex=1.5)
legend(1,9.5,c("phylogeny","geography"),c("#240404","aquamarine2"),cex=1.5)
Kgeo <- sapply(x_seq,function(x) awc_post$eta_geo*exp(-awc_post$rho_geo*x))
lines(x_seq,colMeans(Kgeo),lwd=5,col=col.alpha("aquamarine2",0.65))
shade(apply(Kgeo,2,PI,0.9),x_seq,col=col.alpha("aquamarine2",0.65))
Kphy <- sapply(x_seq,function(x) awc_post$eta_phy*exp(-awc_post$rho_phy*x))
lines(x_seq,colMeans(Kphy),lwd=5,col=col.alpha("#240404",0.65))
shade(apply(Kphy,2,PI,0.9),x_seq,col=col.alpha("#240404",0.65))

## WSF
plot(NULL,xlim=c(0,2),ylim=c(0,10),xlab="distance",ylab="covariance",main="",cex.axis=1.5,cex.lab=1.5)
mtext("B",3,line=0.25,adj=0,cex=1.5)
legend(1,9.5,c("phylogeny","geography"),c("#240404","aquamarine2"),cex=1.5)
Kgeo <- sapply(x_seq,function(x) wsf_post$eta_geo*exp(-wsf_post$rho_geo*x))
lines(x_seq,colMeans(Kgeo),lwd=5,col=col.alpha("aquamarine2",0.65))
shade(apply(Kgeo,2,PI,0.9),x_seq,col=col.alpha("aquamarine2",0.65))
Kphy <- sapply(x_seq,function(x) wsf_post$eta_phy*exp(-wsf_post$rho_phy*x))
lines(x_seq,colMeans(Kphy),lwd=5,col=col.alpha("#240404",0.65))
shade(apply(Kphy,2,PI,0.9),x_seq,col=col.alpha("#240404",0.65))

## WS
plot(NULL,xlim=c(0,2),ylim=c(0,10),xlab="distance",ylab="covariance",main="",cex.axis=1.5,cex.lab=1.5)
mtext("C",3,line=0.25,adj=0,cex=1.5)
legend(1,9.5,c("phylogeny","geography"),c("#240404","aquamarine2"),cex=1.5)
Kgeo <- sapply(x_seq,function(x) ws_post$eta_geo*exp(-ws_post$rho_geo*x))
lines(x_seq,colMeans(Kgeo),lwd=5,col=col.alpha("aquamarine2",0.65))
shade(apply(Kgeo,2,PI,0.9),x_seq,col=col.alpha("aquamarine2",0.65))
Kphy <- sapply(x_seq,function(x) ws_post$eta_phy*exp(-ws_post$rho_phy*x))
lines(x_seq,colMeans(Kphy),lwd=5,col=col.alpha("#240404",0.65))
shade(apply(Kphy,2,PI,0.9),x_seq,col=col.alpha("#240404",0.65))

## HS
plot(NULL,xlim=c(0,2),ylim=c(0,10),xlab="distance",ylab="covariance",main="",cex.axis=1.5,cex.lab=1.5)
mtext("D",3,line=0.25,adj=0,cex=1.5)
legend(1,9.5,c("phylogeny","geography"),c("#240404","aquamarine2"),cex=1.5)
Kgeo <- sapply(x_seq,function(x) hs_post$eta_geo*exp(-hs_post$rho_geo*x))
lines(x_seq,colMeans(Kgeo),lwd=5,col=col.alpha("aquamarine2",0.65))
shade(apply(Kgeo,2,PI,0.9),x_seq,col=col.alpha("aquamarine2",0.65))
Kphy <- sapply(x_seq,function(x) hs_post$eta_phy*exp(-hs_post$rho_phy*x))
lines(x_seq,colMeans(Kphy),lwd=5,col=col.alpha("#240404",0.65))
shade(apply(Kphy,2,PI,0.9),x_seq,col=col.alpha("#240404",0.65))
}


## this section assesses the contribution of language family and geographic region to the variation in composite bows
data <- fread("NA_bows.csv",encoding="Latin-1",header=TRUE) # N=275
data <- data[,c(5,9,11:14)]
data <- data[complete.cases(data),] # N=253
data <- transform(data,family=as.numeric(factor(data$Language_family))) # assign a unique number to each language family
family <- data$family # language family
data <- transform(data,region=as.numeric(factor(data$Region))) # assign a unique number to each language family
region <- data$region # region


d <- list(AWC=data$AWC_binary,
          WSF=data$Wood_sinew_free,
          WS=data$Wood_sinew,
          HS=data$Horn_sinew,
          family=family,
          region=region
)


# AWC - intercept-only
m_list <- alist(
  AWC ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
awc_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - language family only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
awc_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - region only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
awc_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - language family and region
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 

  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
awc_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(awc_m1,awc_m2,awc_m3,awc_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# awc_m4 225.2 17.15   0.0    NA  19.8      1
# awc_m2 257.0 15.29  31.8 11.98  15.4      0
# awc_m3 275.5 15.56  50.4 13.41   8.1      0
# awc_m1 339.9  7.06 114.7 16.90   1.0      0


precis(awc_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -0.25 0.58 -1.19  0.67 1.00   945.14
# sigma_fam  1.96 0.55  1.17  2.94 1.00   401.73
# sigma_reg  1.57 0.49  0.94  2.44 1.01  1189.79


# WSF - intercept-only
m_list <- alist(
  WSF ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
wsf_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - language family only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
wsf_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - region only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
wsf_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - language family and region
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 
  
  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
wsf_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(wsf_m1,wsf_m2,wsf_m3,wsf_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# wsf_m2  78.4 12.73   0.0    NA   5.8   0.53
# wsf_m4  78.6 13.39   0.2  5.59   8.6   0.47
# wsf_m3 102.1 18.18  23.8 14.87   5.3   0.00
# wsf_m1 186.2 20.14 107.9 17.13   0.9   0.00


precis(wsf_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -2.47 0.69 -3.56 -1.33 1.01   497.22
# sigma_fam  2.17 0.72  1.18  3.41 1.02   178.56
# sigma_reg  1.46 0.88  0.42  3.08 1.01   236.33


# WS - intercept-only
m_list <- alist(
  WS ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
ws_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - language family only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
ws_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - region only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
ws_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - language family and region
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 
  
  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
ws_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(ws_m1,ws_m2,ws_m3,ws_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# ws_m4 198.7 17.55   0.0    NA  17.4      1
# ws_m3 244.6 16.73  45.9 12.83   7.7      0
# ws_m2 254.8 14.23  56.0 14.90  14.4      0
# ws_m1 352.6  0.08 153.9 17.58   0.9      0


precis(ws_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -0.97 0.67 -2.02  0.13 1.01   812.65
# sigma_fam  1.68 0.51  1.03  2.53 1.01   252.00
# sigma_reg  2.24 0.67  1.39  3.47 1.00  1288.83


# HS - intercept-only
m_list <- alist(
  HS ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
hs_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - language family only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
hs_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - region only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
hs_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - language family and region
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 
  
  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
hs_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(hs_m1,hs_m2,hs_m3,hs_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# hs_m4 153.1 15.59   0.0    NA   8.3      1
# hs_m2 174.0 16.16  21.0  7.99   6.5      0
# hs_m3 176.3 16.59  23.2  7.72   4.3      0
# hs_m1 219.6 19.26  66.5 13.89   1.0      0


precis(hs_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -2.54 0.66 -3.52 -1.42 1.00   678.78
# sigma_fam  1.17 0.39  0.65  1.85 1.03   168.63
# sigma_reg  1.76 0.86  0.73  3.31 1.01   369.01


## extract posteriors
awc_post <- extract.samples(awc_m4)
wsf_post <- extract.samples(wsf_m4)
ws_post <- extract.samples(ws_m4)
hs_post <- extract.samples(hs_m4)


##
awc_cont <- awc_post$sigma_fam - awc_post$sigma_reg
round(mean(awc_cont),2) # 0.39
round(PI(awc_cont,0.9),2) # -0.80, 1.64

wsf_cont <- wsf_post$sigma_fam - wsf_post$sigma_reg
round(mean(wsf_cont),2) # 0.71
round(PI(wsf_cont,0.9),2) # -1.38, 2.47

ws_cont <- ws_post$sigma_fam - ws_post$sigma_reg
round(mean(ws_cont),2) # -0.56
round(PI(ws_cont,0.9),2) # -2.00, 0.64

hs_cont <- hs_post$sigma_fam - hs_post$sigma_reg
round(mean(hs_cont),2) # -0.59
round(PI(hs_cont,0.9),2) # -2.38, 0.70


## Fig S6
{
## AWC
par(mfrow=c(2,2),mar=c(5.1,5.1,3.1,2.1))
plot(density(awc_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1.5),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
axis(2,at=seq(0,1.5,length.out=4),labels=c("0","0.5","1","1.5"),cex.axis=1.5)
abline(v=0,col="black",lwd=1,lty=2)
lines(density(awc_post$sigma_reg),col="aquamarine2",lwd=3)
polygon(density(awc_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
polygon(density(awc_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
lines(density(awc_cont),col="gray55",lwd=3,lty=1)
mtext("A",3,line=0.25,adj=0,cex=1.5)
legend(1.75,1.5,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)

## WSF
plot(density(wsf_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1.5),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
axis(2,at=seq(0,1.5,length.out=4),labels=c("0","0.5","1","1.5"),cex.axis=1.5)
abline(v=0,col="black",lwd=1,lty=2)
lines(density(wsf_post$sigma_reg),col="aquamarine2",lwd=3)
polygon(density(wsf_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
polygon(density(wsf_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
lines(density(wsf_cont),col="gray55",lwd=3,lty=1)
mtext("B",3,line=0.25,adj=0,cex=1.5)
legend(1.75,1.5,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)


## WS
plot(density(ws_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1.5),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
axis(2,at=seq(0,1.5,length.out=4),labels=c("0","0.5","1","1.5"),cex.axis=1.5)
abline(v=0,col="black",lwd=1,lty=2)
lines(density(ws_post$sigma_reg),col="aquamarine2",lwd=3)
polygon(density(ws_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
polygon(density(ws_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
lines(density(ws_cont),col="gray55",lwd=3,lty=1)
mtext("C",3,line=0.25,adj=0,cex=1.5)
legend(1.75,1.5,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)


## HS
plot(density(hs_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1.5),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
axis(2,at=seq(0,1.5,length.out=4),labels=c("0","0.5","1","1.5"),cex.axis=1.5)
abline(v=0,col="black",lwd=1,lty=2)
lines(density(hs_post$sigma_reg),col="aquamarine2",lwd=3)
polygon(density(hs_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
polygon(density(hs_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
lines(density(hs_cont),col="gray55",lwd=3,lty=1)
mtext("D",3,line=0.25,adj=0,cex=1.5)
legend(1.75,1.5,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)
}


## re-fit the models but use region classification from WNAI
data <- fread("NA_bows.csv",encoding="Latin-1",header=TRUE) # N=275
data <- data[,c(5,10,11:14)]
data <- data[complete.cases(data),] # N=117
data <- transform(data,family=as.numeric(factor(data$Language_family))) # assign a unique number to each language family
family <- data$family # language family
data <- transform(data,region=as.numeric(factor(data$Region_WNAI))) # assign a unique number to each language family
region <- data$region # region


d <- list(AWC=data$AWC_binary,
          WSF=data$Wood_sinew_free,
          WS=data$Wood_sinew,
          HS=data$Horn_sinew,
          family=family,
          region=region
)


# AWC - intercept-only
m_list <- alist(
  AWC ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
awc_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - language family only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
awc_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - region only
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
awc_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# AWC - language family and region
m_list <- alist(
  AWC ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 
  
  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
awc_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(awc_m1,awc_m2,awc_m3,awc_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# awc_m4  91.1 10.55   0.0    NA  10.9      1
# awc_m3 106.7  9.48  15.6  6.88   4.1      0
# awc_m2 108.3 10.43  17.3  7.37   9.7      0
# awc_m1 144.7  8.21  53.6 10.73   1.0      0


precis(awc_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         0.83 0.70 -0.34  1.96 1.00  1140.83
# sigma_fam 1.65 0.67  0.76  2.88 1.01   250.32
# sigma_reg 2.18 0.93  1.05  3.92 1.00   989.22


# WSF - intercept-only
m_list <- alist(
  WSF ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
wsf_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - language family only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
wsf_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - region only
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
wsf_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WSF - language family and region (re-parametrized)
m_list <- alist(
  WSF ~ dbinom(1,p),
  logit(p) <- a + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
wsf_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(wsf_m1,wsf_m2,wsf_m3,wsf_m4,func=WAIC)
# WAIC    SE dWAIC  dSE pWAIC weight
# wsf_m4 48.9 10.93   0.0   NA   4.1   0.61
# wsf_m3 50.6 11.54   1.7 2.16   2.0   0.25
# wsf_m2 52.1 11.91   3.3 1.34   3.2   0.12
# wsf_m1 55.3 12.90   6.4 3.08   0.7   0.02


precis(wsf_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -2.20 0.76 -3.20 -0.85 1.00   709.26
# sigma_fam  0.87 0.63  0.08  1.98 1.01   693.45
# sigma_reg  1.37 1.19  0.09  3.62 1.01   399.71


# WS - intercept-only
m_list <- alist(
  WS ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
ws_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - language family only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
ws_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - region only
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
ws_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# WS - language family and region
m_list <- alist(
  WS ~ dbinom(1,p),
  logit(p) <- a + b[family] + g[region], 
  
  b[family] ~ normal(0,sigma_fam),
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
ws_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(ws_m1,ws_m2,ws_m3,ws_m4,func=WAIC)
# WAIC    SE dWAIC   dSE pWAIC weight
# ws_m4  89.9 11.01   0.0    NA  10.8      1
# ws_m3 105.1  9.65  15.2  7.15   4.3      0
# ws_m2 112.6 11.06  22.7  9.00   9.6      0
# ws_m1 150.9  6.94  61.0 11.29   0.9      0


precis(ws_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         0.64 0.75 -0.55  1.83 1.00   847.37
# sigma_fam 1.58 0.63  0.76  2.70 1.02   236.28
# sigma_reg 2.38 0.89  1.27  3.87 1.00   703.48


# HS - intercept-only
m_list <- alist(
  HS ~ dbinom(1,p),
  
  logit(p) <- a,
  a ~ normal(0,1)
)

## fit the model with ulam
hs_m1 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - language family only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + b[family], 
  
  b[family] ~ normal(0,sigma_fam),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1)
)

## fit the model with ulam
hs_m2 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - region only
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + g[region], 
  
  g[region] ~ normal(0,sigma_reg),
  
  a ~ normal(0,1),
  sigma_reg ~ exponential(1)
)

## fit the model with ulam
hs_m3 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)


# HS - language family and region (re-parametrized)
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)
## fit the model with ulam
hs_m4 <- ulam(m_list,data=d,chains=4,cores=4,iter=1000,log_lik=TRUE)

compare(hs_m1,hs_m2,hs_m3,hs_m4,func=WAIC)
# WAIC    SE dWAIC  dSE pWAIC weight
# hs_m4 63.7  9.78   0.0   NA   4.5   0.58
# hs_m3 64.4 10.27   0.7 1.09   3.3   0.42
# hs_m2 84.8 10.91  21.1 7.39   3.8   0.00
# hs_m1 95.4 13.20  31.7 9.21   0.9   0.00


precis(hs_m4)
# mean   sd  5.5% 94.5% rhat ess_bulk
# a         -1.47 0.80 -2.69 -0.12 1.00  1119.99
# sigma_fam  0.67 0.54  0.06  1.64 1.01  1116.23
# sigma_reg  2.45 1.10  1.10  4.34 1.00  1006.15


## extract posteriors
awc_post <- extract.samples(awc_m4)
wsf_post <- extract.samples(wsf_m4)
ws_post <- extract.samples(ws_m4)
hs_post <- extract.samples(hs_m4)


##
awc_cont <- awc_post$sigma_fam - awc_post$sigma_reg
round(mean(awc_cont),2) # -0.54
round(PI(awc_cont,0.9),2) # -2.41, 1.13

wsf_cont <- wsf_post$sigma_fam - wsf_post$sigma_reg
round(mean(wsf_cont),2) # -0.50
round(PI(wsf_cont,0.9),2) # -2.90, 1.27

ws_cont <- ws_post$sigma_fam - ws_post$sigma_reg
round(mean(ws_cont),2) # -0.80
round(PI(ws_cont,0.9),2) # -2.62, 0.82

hs_cont <- hs_post$sigma_fam - hs_post$sigma_reg
round(mean(hs_cont),2) # -1.78
round(PI(hs_cont,0.9),2) # -3.77, -0.10 


## Fig S7
{
  ## AWC
  par(mfrow=c(2,2),mar=c(5.1,5.1,3.1,2.1))
  plot(density(awc_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
  axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0","0.25","0.5","0.75","1"),cex.axis=1.5)
  abline(v=0,col="black",lwd=1,lty=2)
  lines(density(awc_post$sigma_reg),col="aquamarine2",lwd=3)
  polygon(density(awc_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
  polygon(density(awc_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
  lines(density(awc_cont),col="gray55",lwd=3,lty=1)
  mtext("A",3,line=0.25,adj=0,cex=1.5)
  legend(1.75,1,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)
  
  ## WSF
  plot(density(wsf_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
  axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0","0.25","0.5","0.75","1"),cex.axis=1.5)
  abline(v=0,col="black",lwd=1,lty=2)
  lines(density(wsf_post$sigma_reg),col="aquamarine2",lwd=3)
  polygon(density(wsf_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
  polygon(density(wsf_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
  lines(density(wsf_cont),col="gray55",lwd=3,lty=1)
  mtext("B",3,line=0.25,adj=0,cex=1.5)
  legend(1.75,1,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)
  
  
  ## WS
  plot(density(ws_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
  axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0","0.25","0.5","0.75","1"),cex.axis=1.5)
  abline(v=0,col="black",lwd=1,lty=2)
  lines(density(ws_post$sigma_reg),col="aquamarine2",lwd=3)
  polygon(density(ws_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
  polygon(density(ws_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
  lines(density(ws_cont),col="gray55",lwd=3,lty=1)
  mtext("C",3,line=0.25,adj=0,cex=1.5)
  legend(1.75,1,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)
  
  
  ## HS
  plot(density(hs_post$sigma_fam),xlim=c(-2,4),ylim=c(0,1),xlab="",ylab="density",main="",col="#240404",lwd=3,cex.lab=1.5,yaxt="n",xaxt="n",axes=FALSE)
  axis(1,at=seq(-2,4,length.out=4),labels=c("-2","0","2","4"),cex.axis=1.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0","0.25","0.5","0.75","1"),cex.axis=1.5)
  abline(v=0,col="black",lwd=1,lty=2)
  lines(density(hs_post$sigma_reg),col="aquamarine2",lwd=3)
  polygon(density(hs_post$sigma_fam),col=col.alpha("#240404",0.65),border=NA)
  polygon(density(hs_post$sigma_reg),col=col.alpha("aquamarine2",0.65),border=NA)
  lines(density(hs_cont),col="gray55",lwd=3,lty=1)
  mtext("D",3,line=0.25,adj=0,cex=1.5)
  legend(1.75,1,c("family","region","contrast"),c("#240404","aquamarine2","gray55"),cex=1.5)
}


## this section tests the associations between composite bow and settlement and subsistence changes
data <- fread("NA_bows.csv",encoding="Latin-1",header=TRUE) # N=275
test_dat <- data[,c(5,9,11,14,16,18:19)]
test_dat <- test_dat[complete.cases(test_dat),] # N=237
test_dat <- transform(test_dat,family=as.numeric(factor(test_dat$Language_family))) # assign a unique number to each language family
family <- as.integer(test_dat$family) # language family
test_dat <- transform(test_dat,region=as.numeric(factor(test_dat$Region))) # assign a unique number to each language family
region <- as.integer(test_dat$region) # region
AWC <- test_dat$AWC_binary
HS <- test_dat$Horn_sinew
comp_sett <- ifelse(test_dat$Settlement_EA030==7,1,
                    ifelse(test_dat$Settlement_EA030==8,1,0))
comp_sett <- as.integer(comp_sett)
ext_fam <- ifelse(test_dat$Domestic_organization_EA008==8,1,0)
ext_fam <- as.integer(ext_fam)
horse <- ifelse(test_dat$Domestic_animals_EA040==4,1,0) 
horse <- as.integer(horse)


d <- list(AWC=AWC,
          HS=HS,
          comp_sett=comp_sett,
          ext_fam=ext_fam,
          horse=horse,
          family=family,
          region=region
)


## compact settlement
m_list <- alist(
  comp_sett ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
comp_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(comp_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a         -1.06 0.43 -1.75 -0.36 1.00  1401.38
# bAWC      -0.33 0.35 -0.91  0.26 1.00  2005.13
# sigma_fam  1.16 0.55  0.36  2.15 1.01   514.97
# sigma_reg  0.75 0.47  0.09  1.64 1.01   542.32


## extended families/corporate households
m_list <- alist(
  ext_fam ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
ext_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(ext_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a         -1.11 0.38 -1.72 -0.48 1.00  1684.14
# bAWC      -0.72 0.32 -1.24 -0.19 1.00  3174.34
# sigma_fam  0.96 0.50  0.19  1.81 1.01   582.52
# sigma_reg  0.63 0.43  0.07  1.41 1.00   687.60


## horn-sinew bow
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + bHR*horse + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bHR ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
hs_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(hs_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a         -2.70 0.62 -3.62 -1.62    1   723.79
# bHR        1.02 0.37  0.43  1.65    1  2264.93
# sigma_fam  1.12 0.38  0.60  1.81    1  1184.77
# sigma_reg  1.41 0.83  0.47  2.99    1   495.07


## re-fit the models but use WNAI settlement variables instead
test_WNAI <- data[,c(5,9,11,15,17)]
test_WNAI <- test_WNAI[complete.cases(test_WNAI),] # N=110
test_WNAI <- transform(test_WNAI,family=as.numeric(factor(test_WNAI$Language_family))) # assign a unique number to each language family
family <- as.integer(test_WNAI$family) # language family
test_WNAI <- transform(test_WNAI,region=as.numeric(factor(test_WNAI$Region))) # assign a unique number to each region
region <- as.integer(test_WNAI$region) # region
AWC <- test_WNAI$AWC_binary
comp_sett <- ifelse(test_WNAI$Settlement_WNAI285=="Compact",1,0)
comp_sett <- as.integer(comp_sett)
ext_fam <- ifelse(test_WNAI$Domestic_organization_WNAI305=="Extended",1,0)
ext_fam <- as.integer(ext_fam)


d <- list(AWC=AWC,
          comp_sett=comp_sett,
          ext_fam=ext_fam,
          family=family,
          region=region
)


## compact settlement
m_list <- alist(
  comp_sett ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
comp_WNAI_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(comp_WNAI_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a          1.49 0.51  0.67  2.35    1  1422.81
# bAWC      -0.82 0.38 -1.44 -0.20    1  2641.41
# sigma_fam  1.34 0.54  0.59  2.35    1   716.22
# sigma_reg  0.37 0.38  0.03  1.07    1  1217.03


## extended families
m_list <- alist(
  ext_fam ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
ext_WNAI_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(ext_WNAI_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
#          -1.06 0.53 -1.90 -0.16    1  1908.11
# bAWC      -0.74 0.39 -1.35 -0.10    1  3509.39
# sigma_fam  0.73 0.54  0.06  1.75    1   702.85
# sigma_reg  0.80 0.57  0.07  1.88    1   794.69


## get posterior samples
comp_post <- extract.samples(comp_m)
ext_post <- extract.samples(ext_m)
comp_WNAI_post <- extract.samples(comp_WNAI_m)
ext_WNAI_post <- extract.samples(ext_WNAI_m)
hs_post <- extract.samples(hs_m)


## compute posterior probabilities for coefficients
n <- 2000
round((sum(comp_post$bAWC<0)/n)*100,2) # PP 82.75 %
round((sum(ext_post$bAWC<0)/n)*100,2) # PP 98.80 %
round((sum(hs_post$bHR>0)/n)*100,2) # PP 99.55 %
round((sum(comp_WNAI_post$bAWC<0)/n)*100,2) # PP 98.75 %
round((sum(ext_WNAI_post$bAWC<0)/n)*100,2) # PP 97.00 %


## re-fit the models for the WNAI variables but use WNAI region classification
test_WNAI <- data[,c(5,10,11,15,17)]
test_WNAI <- test_WNAI[complete.cases(test_WNAI),] # N=101
test_WNAI <- transform(test_WNAI,family=as.numeric(factor(test_WNAI$Language_family))) # assign a unique number to each language family
family <- as.integer(test_WNAI$family) # language family
test_WNAI <- transform(test_WNAI,region=as.numeric(factor(test_WNAI$Region_WNAI))) # assign a unique number to each region
region <- as.integer(test_WNAI$region) # region
AWC <- test_WNAI$AWC_binary
comp_sett <- ifelse(test_WNAI$Settlement_WNAI285=="Compact",1,0)
comp_sett <- as.integer(comp_sett)
ext_fam <- ifelse(test_WNAI$Domestic_organization_WNAI305=="Extended",1,0)
ext_fam <- as.integer(ext_fam)


d <- list(AWC=AWC,
          comp_sett=comp_sett,
          ext_fam=ext_fam,
          family=family,
          region=region
)


## compact settlement
m_list <- alist(
  comp_sett ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
comp_WNAI_reg_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(comp_WNAI_reg_m,prob=0.9)
# mean   sd    5%  95% rhat ess_bulk
# a          0.96 0.64 -0.07 2.02 1.00  1602.45
# bAWC      -0.60 0.41 -1.28 0.06 1.01  2692.67
# sigma_fam  1.23 0.64  0.30 2.37 1.01   580.98
# sigma_reg  1.24 0.54  0.50 2.21 1.00  1007.77


## extended families
m_list <- alist(
  ext_fam ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + z_b[family]*sigma_fam + z_g[region]*sigma_reg, 
  
  z_b[family] ~ normal(0,1),
  z_g[region] ~ normal(0,1),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  sigma_fam ~ exponential(1),
  sigma_reg ~ exponential(1),
  
  gq> vector[family]:b <<- z_b*sigma_fam,
  gq> vector[region]:g <<- z_g*sigma_reg
)

## fit the model with ulam
ext_WNAI_reg_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(ext_WNAI_reg_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a         -1.37 0.60 -2.33 -0.34    1  1575.05
# bAWC      -0.63 0.40 -1.29  0.04    1  2761.72
# sigma_fam  0.89 0.66  0.08  2.12    1   710.95
# sigma_reg  1.09 0.72  0.16  2.38    1   694.30


## get posterior samples
comp_WNAI_reg_post <- extract.samples(comp_WNAI_reg_m)
ext_WNAI_reg_post <- extract.samples(ext_WNAI_reg_m)


## compute posterior probabilities for coefficients
round((sum(comp_WNAI_reg_post$bAWC<0)/n)*100,2) # PP 93.45 %
round((sum(ext_WNAI_reg_post$bAWC<0)/n)*100,2) # PP 93.90 %


## Fig 3
{
  ## plot the effects
  seq_f <- c(0,1)
  par(mfrow=c(1,5),mar=c(5.1,5.1,3.1,5.1))
  ## compact settlement (WNAI) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(compact settlements - WNAI)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("A",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 98.75 %",cex=3,col="#d3b91d")
  
  comp_WNAI_pred <- sapply(seq_f,function(x) inv_logit(comp_WNAI_post$a + comp_WNAI_post$bAWC*x))
  points(c(0.1,0.9),c(mean(comp_WNAI_pred[,1]),mean(comp_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(comp_WNAI_pred[,1]),mean(comp_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(comp_WNAI_pred[,i],0.9)[1],
            PI(comp_WNAI_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## compact settlement (EA) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(compact settlements - EA)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("B",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 82.75 %",cex=3,col="#d3b91d")
  
  comp_pred <- sapply(seq_f,function(x) inv_logit(comp_post$a + comp_post$bAWC*x))
  points(c(0.1,0.9),c(mean(comp_pred[,1]),mean(comp_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(comp_pred[,1]),mean(comp_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(comp_pred[,i],0.9)[1],
            PI(comp_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## extended families (WNAI) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(extended families - WNAI)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("C",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 97.00 %",cex=3,col="#d3b91d")
  
  ext_WNAI_pred <- sapply(seq_f,function(x) inv_logit(ext_WNAI_post$a + ext_WNAI_post$bAWC*x))
  points(c(0.1,0.9),c(mean(ext_WNAI_pred[,1]),mean(ext_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(ext_WNAI_pred[,1]),mean(ext_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(ext_WNAI_pred[,i],0.9)[1],
            PI(ext_WNAI_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## extended families (EA) ~ AWC (EA)
  plot(NULL,xlab="composite bow",ylab="p(extended families - EA)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("D",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 98.80 %",cex=3,col="#d3b91d")
  
  ext_pred <- sapply(seq_f,function(x) inv_logit(ext_post$a + ext_post$bAWC*x))
  points(c(0.1,0.9),c(mean(ext_pred[,1]),mean(ext_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(ext_pred[,1]),mean(ext_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(ext_pred[,i],0.9)[1],
            PI(ext_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## horn-sinew bow ~ horse
  plot(NULL,xlab="horse-based economy",ylab="p(horn-sinew bow)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("E",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 99.55 %",cex=3,col="#FC4E07")
  
  hs_pred <- sapply(seq_f,function(x) inv_logit(hs_post$a + hs_post$bHR*x))
  points(c(0.1,0.9),c(mean(hs_pred[,1]),mean(hs_pred[,2])),
         col="#FC4E07",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(hs_pred[,1]),mean(hs_pred[,2])),
         col="#FC4E07",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(hs_pred[,i],0.9)[1],
            PI(hs_pred[,i],0.9)[2]),
          lwd=4,col="#FC4E07")
  }
}


## re-fit the models but replace with phylogenetic and geographic distance matrices
data <- read.csv("NA_bows_pruned.csv",header=TRUE)
test_dat <- data[,c(1,7:8,11,14,16,18:19)]
test_dat <- test_dat[complete.cases(test_dat),] # N=133
AWC <- test_dat$AWC_binary
HS <- test_dat$Horn_sinew
comp_sett <- ifelse(test_dat$Settlement_EA030==7,1,
                    ifelse(test_dat$Settlement_EA030==8,1,0))
comp_sett <- as.integer(comp_sett)
ext_fam <- ifelse(test_dat$Domestic_organization_EA008==8,1,0)
ext_fam <- as.integer(ext_fam)
horse <- ifelse(test_dat$Domestic_animals_EA040==4,1,0) 
horse <- as.integer(horse)

soc <- test_dat$Name
tree_pruned_EA <- keep.tip(tree_pruned,soc)
Dphy <- cophenetic(tree_pruned_EA)
Dphy <- Dphy[soc,soc]/max(Dphy)
Dgeo <- as.matrix(dist(test_dat[,c(2:3)],method="euclid"),nrow=length(soc),ncol=length(soc))
N <- length(soc)
society <- 1:N


d <- list(AWC=AWC,
          HS=HS,
          comp_sett=comp_sett,
          ext_fam=ext_fam,
          horse=horse,
          society=society,
          Dphy=Dphy,
          Dgeo=Dgeo,
          N=N
)


## compact settlement
m_list <- alist(
  comp_sett ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

comp_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(comp_m,prob=0.9)
# mean   sd    5%  95% rhat ess_bulk
# a       -0.75 0.68 -1.79 0.45 1.00  2052.26
# bAWC    -0.36 0.41 -1.04 0.32 1.01  3358.56


## extended families
m_list <- alist(
  ext_fam ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

ext_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(ext_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a       -1.16 0.58 -2.04 -0.08    1  1354.91
# bAWC    -0.47 0.38 -1.10  0.16    1  3419.12


## horn-sinew bow
m_list <- alist(
  HS ~ dbinom(1,p),
  logit(p) <- a + bHR*horse + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  bHR ~ normal(0,0.5),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

hs_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(hs_m,prob=0.9)
# mean   sd    5%   95% rhat ess_bulk
# a       -1.96 0.76 -3.11 -0.68    1  1524.88
# bHR      0.93 0.43  0.21  1.64    1  1676.31


## repeat for the WNAI settlement vars
test_WNAI <- data[,c(1,7:8,11,15,17)]
test_WNAI <- test_WNAI[complete.cases(test_WNAI),] # N=58
AWC <- test_WNAI$AWC_binary
comp_sett <- ifelse(test_WNAI$Settlement_WNAI285=="Compact",1,0)
comp_sett <- as.integer(comp_sett)
ext_fam <- ifelse(test_WNAI$Domestic_organization_WNAI305=="Extended",1,0)
ext_fam <- as.integer(ext_fam)

soc <- test_WNAI$Name
tree_pruned_WNAI <- keep.tip(tree_pruned,soc)
Dphy <- cophenetic(tree_pruned_WNAI)
Dphy <- Dphy[soc,soc]/max(Dphy)
Dgeo <- as.matrix(dist(test_WNAI[,c(2:3)],method="euclid"),nrow=length(soc),ncol=length(soc))
N <- length(soc)
society <- 1:N


d <- list(AWC=AWC,
          comp_sett=comp_sett,
          ext_fam=ext_fam,
          society=society,
          Dphy=Dphy,
          Dgeo=Dgeo,
          N=N
)


## compact settlement
m_list <- alist(
  comp_sett ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

## fit the model with ulam
comp_WNAI_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(comp_WNAI_m,prob=0.9)
# mean   sd    5%  95% rhat ess_bulk
# a        0.71 0.64 -0.37 1.72    1  1459.36
# bAWC    -0.46 0.40 -1.13 0.20    1  2633.67


## extended families
m_list <- alist(
  ext_fam ~ dbinom(1,p),
  logit(p) <- a + bAWC*AWC + phy[society] + geo[society],
  
  transpars> vector[N]:phy <<- L_S_phy*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_phy <<- cholesky_decompose(S_phy),
  transpars> matrix[N,N]:S_phy <- cov_GPL1(Dphy,eta_phy,rho_phy,0.01),
  
  transpars> vector[N]:geo <<- L_S_geo*z,
  vector[N]:z ~ normal(0,1),
  transpars> matrix[N,N]:L_S_geo <<- cholesky_decompose(S_geo),
  transpars> matrix[N,N]:S_geo <- cov_GPL1(Dgeo,eta_geo,rho_geo,0.01),
  
  a ~ normal(0,1),
  bAWC ~ normal(0,0.5),
  c(eta_phy,eta_geo) ~ exponential(1),
  c(rho_phy,rho_geo) ~ exponential(1)
)

## fit the model with ulam
ext_WNAI_m <- ulam(m_list,data=d,chains=4,cores=4,iter=1000)
precis(ext_WNAI_m,prob=0.9)
# mean   sd    5%  95% rhat ess_bulk
# a       -1.03 0.67 -2.05 0.16    1  1772.90
# bAWC    -0.46 0.40 -1.12 0.18    1  2573.99


## get posterior samples
comp_post <- extract.samples(comp_m)
ext_post <- extract.samples(ext_m)
comp_WNAI_post <- extract.samples(comp_WNAI_m)
ext_WNAI_post <- extract.samples(ext_WNAI_m)
hs_post <- extract.samples(hs_m)


## compute posterior probabilities for coefficients
round((sum(comp_post$bAWC<0)/n)*100,2) # PP 81.60 %
round((sum(ext_post$bAWC<0)/n)*100,2) # PP 89.15 %
round((sum(hs_post$bHR>0)/n)*100,2) # PP 98.05 %
round((sum(comp_WNAI_post$bAWC<0)/n)*100,2) # PP 87.65 %
round((sum(ext_WNAI_post$bAWC<0)/n)*100,2) # PP 87.10 %


## Fig 4
{
  seq_f <- c(0,1)
  par(mfrow=c(1,5),mar=c(5.1,5.1,3.1,5.1))
  ## compact settlement (WNAI) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(compact settlements - WNAI)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("A",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 87.65 %",cex=3,col="#d3b91d")
  
  comp_WNAI_pred <- sapply(seq_f,function(x) inv_logit(comp_WNAI_post$a + comp_WNAI_post$bAWC*x))
  points(c(0.1,0.9),c(mean(comp_WNAI_pred[,1]),mean(comp_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(comp_WNAI_pred[,1]),mean(comp_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(comp_WNAI_pred[,i],0.9)[1],
            PI(comp_WNAI_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## compact settlement (EA) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(compact settlements - EA)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("B",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 81.60 %",cex=3,col="#d3b91d")
  
  comp_pred <- sapply(seq_f,function(x) inv_logit(comp_post$a + comp_post$bAWC*x))
  points(c(0.1,0.9),c(mean(comp_pred[,1]),mean(comp_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(comp_pred[,1]),mean(comp_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(comp_pred[,i],0.9)[1],
            PI(comp_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## extended families (WNAI) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(extended families - WNAI)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("C",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 87.10 %",cex=3,col="#d3b91d")
  
  ext_WNAI_pred <- sapply(seq_f,function(x) inv_logit(ext_WNAI_post$a + ext_WNAI_post$bAWC*x))
  points(c(0.1,0.9),c(mean(ext_WNAI_pred[,1]),mean(ext_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(ext_WNAI_pred[,1]),mean(ext_WNAI_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(ext_WNAI_pred[,i],0.9)[1],
            PI(ext_WNAI_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## extended families (EA) ~ AWC
  plot(NULL,xlab="composite bow",ylab="p(extended families - EA)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("D",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 89.15 %",cex=3,col="#d3b91d")
  
  ext_pred <- sapply(seq_f,function(x) inv_logit(ext_post$a + ext_post$bAWC*x))
  points(c(0.1,0.9),c(mean(ext_pred[,1]),mean(ext_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(ext_pred[,1]),mean(ext_pred[,2])),
         col="#d3b91d",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(ext_pred[,i],0.9)[1],
            PI(ext_pred[,i],0.9)[2]),
          lwd=4,col="#d3b91d")
  }
  
  ## horn-sinew bow ~ horse
  plot(NULL,xlab="horse-based economy",ylab="p(horn-sinew bow)",
       xlim=c(0,1),ylim=c(0,1),
       yaxt="n",xaxt="n",cex.lab=2.5)
  axis(1,at=seq(0.1,0.9,length.out=2),labels=c("absent","present"),cex.axis=2.5)
  axis(2,at=seq(0,1,length.out=5),labels=c("0.0","0.25","0.5","0.75","1.0"),cex.axis=2.5)
  mtext("E",3,line=0.25,adj=0,cex=2.5)
  text(0.5,0.9,"PP 98.05 %",cex=3,col="#FC4E07")
  
  hs_pred <- sapply(seq_f,function(x) inv_logit(hs_post$a + hs_post$bHR*x))
  points(c(0.1,0.9),c(mean(hs_pred[,1]),mean(hs_pred[,2])),
         col="#FC4E07",pch=1,cex=4,lwd=4,type="p")
  points(c(0.1,0.9),c(mean(hs_pred[,1]),mean(hs_pred[,2])),
         col="#FC4E07",pch=1,cex=4,lwd=4,lty=2,type="l")
  for (i in 1:2) {
    lines(rep(c(0.1,0.9)[i],2),
          c(PI(hs_pred[,i],0.9)[1],
            PI(hs_pred[,i],0.9)[2]),
          lwd=4,col="#FC4E07")
  }
}


## Fig 1
data <- fread("NA_bows.csv",encoding="Latin-1",header=TRUE) # N=275
data <- data[complete.cases(data$AWC_binary),] # N=261
bg_awc <- c("gray90","#d3b91d")
bg_wsf <- c("gray90","#784617")
bg_ws <- c("gray90","#5E8C7B")
bg_hs <- c("gray90","#FC4E07")
NA_map <- gadm(country=country_codes("North America")$ISO3,
                     level=0,resolution=2,
                     path=tempdir())

## plot the map for each bow type 
{
par(mfrow=c(2,2),mar=c(0,2,0,1))
terra::plot(NA_map,xlim=c(-175,-35),ylim=c(15,80),
            mar=c(0,2,0,1),axes=FALSE,buffer=TRUE,
            col="seashell2",border="seashell2",background="slategray2")
points(data$Longitude,data$Latitude,pch=21,
       col="gray25",bg=bg_awc[as.factor(data$AWC_binary)])
mtext("A",3,line=-4.5,adj=0,cex=1.5)
legend(-175,28,legend=c("present","absent"),
       pt.bg=c("#d3b91d","gray90"),
       title="composite bow",title.font=2,
       col="gray25",pch=21,ncol=2)

terra::plot(NA_map,xlim=c(-175,-35),ylim=c(15,80),
            mar=c(0,2,0,1),axes=FALSE,buffer=TRUE,
            col="seashell2",border="seashell2",background="slategray2")
points(data$Longitude,data$Latitude,pch=21,
       col="gray25",bg=bg_wsf[as.factor(data$Wood_sinew_free)])
mtext("B",3,line=-4.5,adj=0,cex=1.5)
legend(-175,28,legend=c("present","absent"),
       pt.bg=c("#784617","gray90"),
       title="free–sinew bow",title.font=2,
       col="gray25",pch=21,ncol=2)

terra::plot(NA_map,xlim=c(-175,-35),ylim=c(15,80),
            mar=c(0,2,0,1),axes=FALSE,buffer=TRUE,
            col="seashell2",border="seashell2",background="slategray2")
points(data$Longitude,data$Latitude,pch=21,
       col="gray25",bg=bg_ws[as.factor(data$Wood_sinew)])
mtext("C",3,line=-4.5,adj=0,cex=1.5)
legend(-175,28,legend=c("present","absent"),
       pt.bg=c("#5E8C7B","gray90"),
       title="glued–sinew–wood bow",title.font=2,
       col="gray25",pch=21,ncol=2)

terra::plot(NA_map,xlim=c(-175,-35),ylim=c(15,80),
            mar=c(0,2,0,1),axes=FALSE,buffer=TRUE,
            col="seashell2",border="seashell2",background="slategray2")
points(data$Longitude,data$Latitude,pch=21,
       col="gray25",bg=bg_hs[as.factor(data$Horn_sinew)])
mtext("D",3,line=-4.5,adj=0,cex=1.5)
legend(-175,28,legend=c("present","absent"),
       pt.bg=c("#FC4E07","gray90"),
       title="glued–sinew–horn bow",title.font=2,
       col="gray25",pch=21,ncol=2)
}


dev.off()

