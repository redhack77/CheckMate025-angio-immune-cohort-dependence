# Independent base-R recomputation directly from unchanged source CSV.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub('^--file=', '', args[grepl('^--file=',args)])))
d <- read.csv(file.path(here,'../../analysis/outputs/Q4_patients.csv'),check.names=FALSE)
stopifnot(nrow(d)==1287)
s <- read.csv(file.path(here,'summary_statistics.csv'))
counts <- read.csv(file.path(here,'change_counts.csv'))
cov <- read.csv(file.path(here,'coverage_counts.csv'))
freq <- read.csv(file.path(here,'frequency_distribution.csv'))
joint <- read.csv(file.path(here,'joint_counts.csv'))
gcd <- function(a,b) { while(b!=0) {z<-b;b<-a%%b;a<-z};a }
ratio <- function(a,b) {g<-gcd(a,b);paste0(a/g,'/',b/g)}
checks <- 0L
for(cohort in c('JAVELIN','Braun','CM025')) for(cl in c('ALL','C1','C2','C3')) {
  x <- d[d$cohort==cohort & (cl=='ALL' | d$baseline_label==match(cl,c('C1','C2','C3'))-1),]
  z <- counts[counts$cohort==cohort & counts$baseline_class==cl,]
  stopifnot(nrow(z)==1, z$n==nrow(x),z$zero==sum(x$flips==0),z$exactly_one==sum(x$flips==1),z$multiple==sum(x$flips>=2))
  for(pop in c('all','positive')) {
    y <- if(pop=='all') x else x[x$flips>0,]
    v <- y$flips/y$coverage
    selected <- s$cohort==cohort & s$baseline_class==cl & s$population==pop
    q <- s[selected,]
    independently_computed <- as.numeric(quantile(v,c(0,.25,.5,.75,1),type=7))
    stopifnot(q$n==length(v), max(abs(as.numeric(q[c('min','q1','median','q3','max')])-quantile(v,c(0,.25,.5,.75,1),type=7)))<1e-14)
    crows <- cov[cov$cohort==cohort & cov$baseline_class==cl & cov$population==pop,]
    stopifnot(nrow(crows)==21, all(crows$count==tabulate(y$coverage+1,nbins=21)),all(crows$denominator==nrow(y)))
    frows <- freq[freq$cohort==cohort & freq$baseline_class==cl & freq$population==pop,]
    keys <- mapply(ratio,y$flips,y$coverage); tab <- table(keys)
    stopifnot(nrow(frows)==length(tab),all(frows$count==as.integer(tab[frows$frequency_exact])),all(frows$denominator==nrow(y)),all(frows$cumulative_count==cumsum(frows$count)),max(abs(frows$ecdf-ecdf(v)(vapply(strsplit(frows$frequency_exact,'/',fixed=TRUE),function(z) as.numeric(z[1])/as.numeric(z[2]),numeric(1)))))<1e-14)
    jrows <- joint[joint$cohort==cohort & joint$baseline_class==cl & joint$population==pop,]
    jt <- table(paste(y$flips,y$coverage,sep='/'))
    stopifnot(nrow(jrows)==length(jt),all(jrows$count==as.integer(jt[paste(jrows$flips,jrows$coverage,sep='/')])),sum(jrows$count)==nrow(y))
    s[selected,c('min','q1','median','q3','max')] <- independently_computed
    checks <- checks+1L
  }
}
write.csv(s,file.path(here,'R_verified_statistics.csv'),row.names=FALSE)
png(file.path(here,'S5_Fig_frequency.png'),width=3600,height=1500,res=300,type='cairo',pointsize=11,bg='white')
par(mfrow=c(1,3),mar=c(4.5,4.4,3.5,1),oma=c(2.7,0,2.5,0),mgp=c(2.8,.7,0),las=1)
for(cohort in c('JAVELIN','Braun','CM025')) {
  x<-d[d$cohort==cohort,];v<-x$flips/x$coverage;pos<-v[v>0]
  plot(ecdf(v),verticals=TRUE,do.points=FALSE,col='#17649B',lwd=2.3,xlim=c(0,1),ylim=c(0,1),xaxs='i',yaxs='i',main=cohort,xlab='Disagreements / actual inclusions',ylab='Cumulative proportion within group',sub='')
  lines(ecdf(pos),verticals=TRUE,do.points=FALSE,col='#C45C18',lwd=2.3,lty=2)
  legend('bottomright',legend=c(paste0('All patients (n = ',length(v),')'),paste0('Positive only (n = ',length(pos),')')),col=c('#17649B','#C45C18'),lty=c(1,2),lwd=2.3,bty='n',cex=.82)
  mtext(paste0('Actual coverage: ',min(x$coverage),'-',max(x$coverage),' of 20'),side=3,line=.3,cex=.85)
}
mtext('Observed aligned-membership disagreement frequency',outer=TRUE,side=3,line=.6,font=2,cex=1.1)
mtext('Positive-only curves condition on at least one disagreement; curves are descriptive, not misclassification probabilities.',outer=TRUE,side=1,line=.5,cex=.82)
mtext('CM025 is nested within Braun and uses its own collection-specific baseline.',outer=TRUE,side=1,line=1.7,cex=.82)
dev.off()
writeLines(c(paste('PASS: independent base-R checks for',checks,'stratum/population combinations; all quantiles, categories, coverage, rational frequencies and joint counts.'),capture.output(sessionInfo())),file.path(here,'R_VERIFIED.txt'))
cat('PASS: independent R type-7 quantiles and full counts; 300-dpi PNG generated.\n')
