# From the release folder: Rscript code/manuscript_checks.R
source("code/inputs.R")
root <- tabular_dir()
d <- analysis_inputs(root)$master
dir.create("results", showWarnings = FALSE)
key <- read.delim(file.path(root, "data/mice.txt"))
key$GT[key$GT=='C57'] <- 'WT'
stopifnot(nrow(d)==37, !anyDuplicated(d$mID))
j <- match(d$mID,key$mID)
for(v in c('GT','Sex','Tx')) stopifnot(all(d[[v]]==key[[v]][j]))
stopifnot(all(d$GT[d$mID %in% c('4708-1','4708-2')]=='PKO'))
low <- d$il1b_censored
stopifnot(sum(low) == 9L)
check_values(11.7 / d$il1b_protein_mg_ml[low], d$il1b_pg_mg_used[low],
             "IL-1beta substitution (7.8 x 3 / 2, then divide by protein)")
# Sentinel fits use the same per-trial means as main_analysis.R.
eps_fit <- lm(beam_eps_30dpi ~ beam_eps_0dpi + Tx + GT + Sex, d)
od_fit <- lm(I(1000 * dmv_od_bg_corr) ~ Tx + GT + Sex, d)
stopifnot(abs(coef(eps_fit)["TxPFF"] - 0.0317) < 0.00005,
          abs(coef(od_fit)["TxPFF"] - 5.21) < 0.005)
stopifnot(max(abs(d$db_net_signal/d$db_protein_ng_ul-d$db_per_ng_ul))<1e-10)
d$rate <- d$bs_marks/d$bs_exposure
stopifnot(sum(!is.na(d$rate))==35, sum(d$bs_marks,na.rm=TRUE)==120)
p <- subset(d,Tx=='PFF' & !is.na(rate))
ct <- suppressWarnings(cor.test(p$rate,p$beam_eps_30dpi,method='spearman'))
stopifnot(nrow(p)==18, abs(unname(ct$estimate)+0.477)<0.001, abs(ct$p.value-0.046)<0.001)
r <- data.frame(comparison='Beam errors vs inclusion rate, PFF only',n=nrow(p),rho=unname(ct$estimate),p=ct$p.value)
# Rank both variables within the complete PFF sample, then remove genotype and sex.
p <- p[complete.cases(p[,c('il1b_pg_mg_used','dmv_od_bg_corr','GT','Sex')]),]
Z <- model.matrix(~factor(GT)+factor(Sex),p)
x <- qr.resid(qr(Z),rank(p$il1b_pg_mg_used));y <- qr.resid(qr(Z),rank(p$dmv_od_bg_corr))
rho <- cor(x,y);df <- nrow(p)-qr(Z)$rank-1
pv <- 2*pt(-abs(rho*sqrt(df/(1-rho^2))),df)
r <- rbind(r,data.frame(comparison='IL-1beta vs DMV OD, PFF only, adjusted genotype and sex',n=nrow(p),rho=rho,p=pv))
stopifnot(abs(rho-0.54)<0.005,abs(pv-0.029)<0.0005)
write.csv(r,'results/manuscript_checks.csv',row.names=FALSE)
print(r)
cat('PASS: sample labels, sample counts, 120 inclusions, nine censored observations, dot-blot normalization, and manuscript correlation values.\n')
