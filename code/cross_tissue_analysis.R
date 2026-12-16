# Exploratory analysis of the four cross-tissue comparisons retained in the manuscript.
# From the release folder, after main_analysis.R: Rscript code/cross_tissue_analysis.R
source("code/inputs.R")
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) && args[1] != ".") args[1] else tabular_dir()
out <- if (length(args) > 1) args[2] else "results/cross_tissue_output"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- analysis_inputs(src)$master
stopifnot(nrow(d)==37, !anyDuplicated(d$mID))
d$bs_rate_exact <- d$bs_marks/d$bs_exposure
for(v in c('GT','Tx','Sex')) d[[v]] <- factor(d[[v]])
if (!file.exists("results/panels/panels.rds"))
  stop("Run Rscript code/main_analysis.R first to generate results/panels/panels.rds.")
p <- readRDS("results/panels/panels.rds")
pd <- as.data.frame(p$dotblot$layers[[3]]$data)
pd <- pd[match(d$mID,pd$mID),]
for(v in c('db_per_ng_ul','il1b_pg_mg_used','bs_rate_exact','dmv_od_bg_corr'))
  stopifnot(isTRUE(all.equal(d[[v]],pd[[v]],tolerance=1e-10)))
stopifnot(sum(d$il1b_censored)==9)
gut <- c(db_per_ng_ul='Duodenal aggregated alpha-Syn',il1b_pg_mg_used='Duodenal IL-1beta')
brain <- c(bs_rate_exact='Brainstem inclusion rate',dmv_od_bg_corr='DMV optical density')
pairs <- expand.grid(gut=names(gut),brain=names(brain),stringsAsFactors=FALSE)
analyze <- function(z,x,y,adjust=FALSE){
  z <- z[complete.cases(z[,c(x,y,'GT','Tx','Sex')]),]
  rx <- rank(z[[x]]); ry <- rank(z[[y]])
  if(adjust){
    # Remove genotype x treatment cell means AND the additive sex effect
    # from ranks; this is partial Spearman, not rank-after-centering.
    Z <- model.matrix(~GT*Tx+Sex,z)
    q <- qr(Z); rx <- qr.resid(q,rx); ry <- qr.resid(q,ry)
    df <- nrow(z)-q$rank-1
    r <- cor(rx,ry); pv <- 2*pt(-abs(r*sqrt(df/(1-r*r))),df)
  } else {
    ct <- cor.test(z[[x]],z[[y]],method='spearman',exact=FALSE)
    r <- unname(ct$estimate); pv <- ct$p.value; df <- nrow(z)-2
  }
  data.frame(n=nrow(z),rho=r,p=pv,df=df)
}
run <- function(z,label,adjust=FALSE){
  ans <- do.call(rbind,lapply(seq_len(nrow(pairs)),function(i)
    cbind(pairs[i,],analyze(z,pairs$gut[i],pairs$brain[i],adjust))))
  ans$analysis <- label; ans$p_BH <- p.adjust(ans$p,'BH'); ans
}
res <- rbind(run(d,'All mice'),run(d,'Adjusted: GT*Tx + Sex',TRUE),
 run(subset(d,Tx=='PFF'),'PFF only'),run(subset(d,Tx=='PBS'),'PBS only'),
 run(subset(d,GT=='PKO'),'PKO only'),run(subset(d,GT=='WT'),'WT only'),
 run(subset(d,mID!='4723-2'),'Exclude high dot-blot mouse (sensitivity only)'))
# Removing censored observations is a sensitivity check, not the preferred estimator.
det <- run(subset(d,!il1b_censored),'IL-1beta: exclude below-standard values')
det <- subset(det,gut=='il1b_pg_mg_used'); det$p_BH <- NA_real_
res <- rbind(res,det)
write.csv(res,file.path(out,'cross_tissue_results.csv'),row.names=FALSE)
# Left-censored log-normal IL-1beta regression avoids assigning half-standard values.
# Brain measures are standardized within the complete-case sample; inclusion rate
# remains untransformed to retain zero values. These models test a different,
# parametric association and are sensitivities rather than Spearman estimates.
library(survival)
cen <- do.call(rbind,lapply(names(brain),function(y){
 z <- d[complete.cases(d[,c(y,'il1b_pg_mg_used','GT','Tx','Sex')]),]
 z$brain_z <- as.numeric(scale(z[[y]]))
 z$log_il <- log10(ifelse(z$il1b_censored,z$il1b_lloq_pg_mg,z$il1b_pg_mg_raw))
 do.call(rbind,lapply(c(FALSE,TRUE),function(adj){
  f0 <- if(adj) Surv(log_il,!il1b_censored,type='left') ~ GT*Tx+Sex else Surv(log_il,!il1b_censored,type='left') ~ 1
  fit0 <- survreg(f0,z,dist='gaussian')
  fit1 <- survreg(update(f0,.~.+brain_z),z,dist='gaussian')
  b <- coef(fit1)['brain_z']; se <- sqrt(vcov(fit1)['brain_z','brain_z'])
  data.frame(brain=y,adjusted=adj,n=nrow(z),censored=sum(z$il1b_censored),
   fold_per_SD=10^b,lower=10^(b-1.96*se),upper=10^(b+1.96*se),
   p_LRT=pchisq(2*as.numeric(logLik(fit1)-logLik(fit0)),1,lower.tail=FALSE))
 }))
}))
write.csv(cen,file.path(out,'censored_sensitivity.csv'),row.names=FALSE)
print(cen,digits=4,row.names=FALSE)
write.csv(d[,c('mID','GT','Tx','Sex',names(gut),names(brain),'il1b_censored')],
 file.path(out,'cross_tissue_analysis_data.csv'),row.names=FALSE)
writeLines(c(paste('Source MD5:',tools::md5sum(file.path(src,'data/per_animal_master.csv'))),
 capture.output(sessionInfo())),file.path(out,'provenance.txt'))
# All four exploratory scatterplots. Inclusion zeros retained; OD can be negative.
plot_all <- function(){
 par(mfrow=c(2,2),mar=c(4.7,4.6,2.5,1),oma=c(1,0,1,0))
 for(i in seq_len(nrow(pairs))){
  x <- pairs$gut[i]; y <- pairs$brain[i]; z <- d[complete.cases(d[,c(x,y)]),]
  shape <- ifelse(z$GT=='PKO',15,16)
  if(x=='il1b_pg_mg_used') shape[z$il1b_censored] <- ifelse(z$GT[z$il1b_censored]=='PKO',0,1)
  yy <- z[[y]] * if(y=='dmv_od_bg_corr') 1000 else 1
  plot(z[[x]],yy,log='x',pch=shape,col=ifelse(z$Tx=='PFF','#C0392B','#4A7BB5'),
    xlab=paste0(gut[x],if(x=='db_per_ng_ul') '\n(signal per ng/ul protein; log scale)' else '\n(pg/mg protein; log scale)'),
    ylab=if(y=='dmv_od_bg_corr') 'DMV optical density (x 1000)' else 'Inclusions per assessable section',cex=.95)
  a <- subset(res,analysis=='All mice' & gut==x & brain==y)
  title(sprintf('n = %d; Spearman rho = %.2f; p = %.3f',a$n,a$rho,a$p),cex.main=.9)
 }
 mtext('Blue: PBS; red: PFF. Squares: PKO; circles: WT. Open: IL-1beta below lowest standard.',outer=TRUE,side=1,cex=.75)
}
pdf(file.path(out,'cross_tissue_scatterplots.pdf'),width=10,height=8);plot_all();dev.off()
png(file.path(out,'cross_tissue_scatterplots.png'),width=1800,height=1440,res=180);plot_all();dev.off()
print(res,digits=4,row.names=FALSE)
