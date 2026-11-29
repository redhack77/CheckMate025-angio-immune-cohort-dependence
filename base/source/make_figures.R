args <- commandArgs(trailingOnly=TRUE)
p <- normalizePath(if(length(args)) args[1] else getwd())
s <- file.path(p,'supporting')
v <- read.csv(file.path(p,'analysis/outputs/verify_cases.csv'),stringsAsFactors=FALSE)
u <- read.csv(file.path(p,'analysis/outputs/Q4_patients.csv'),stringsAsFactors=FALSE)
stopifnot(nrow(v)==1102,nrow(u)==1287)
a <- v[v$kind=='actual',];a <- a[match(c('dynamic','fixed'),a$mode),]
r <- v[v$kind=='random250',]
stopifnot(identical(a$changed,c(56L,34L)),nrow(r)==100,median(r$changed)==45)
cols <- c('#2476A5','#D88028','#689E62')
boxpoints <- function(vals,labels,main,ylab,ylim=NULL) {
 boxplot(vals,names=labels,main=main,ylab=ylab,col=adjustcolor(cols[seq_along(vals)],.25),border=cols[seq_along(vals)],outline=FALSE,ylim=ylim,las=1)
 for(i in seq_along(vals)) points(i+seq(-.11,.11,length.out=length(vals[[i]])),sort(vals[[i]]),pch=16,cex=.45,col=adjustcolor(cols[i],.6))
}
png(file.path(s,'S2_Fig_controls.png'),width=2700,height=2100,res=300,type='cairo')
par(mfrow=c(2,2),mar=c(5,4.5,3.5,1),oma=c(1,0,0,0),cex=.9)
m <- rbind(a$changed,a$C3_exit+a$C3_enter)
b <- barplot(m,beside=TRUE,names.arg=c('Dynamic','Fixed full distance'),col=cols[1:2],ylim=c(0,75),ylab='Changed patients (of 250)',main='A  Actual trial restriction',las=1)
text(b,m+3,labels=m,cex=.9)
legend('topright',legend=c('Overall','C3 boundary'),fill=cols[1:2],bty='n',cex=.8)
hist(r$changed,breaks=seq(0,80,5),col='#AFCFDE',border='white',main='B  Random retain-250 benchmark',xlab='Overall changed patients (of 250)',ylab='Number of draws',las=1)
abline(v=a$changed[1],col='#B83732',lwd=2)
legend('topright',legend='Actual: 56',col='#B83732',lwd=2,bty='n',cex=.85)
hist(r$C3_jaccard,breaks=seq(.55,1.025,.025),col='#AFCFDE',border='white',main='C  C3 membership overlap',xlab='C3 Jaccard similarity',ylab='Number of draws',las=1)
abline(v=a$C3_jaccard[1],col='#B83732',lwd=2)
legend('topleft',legend=sprintf('Actual: %.3f',a$C3_jaccard[1]),col='#B83732',lwd=2,bty='n',cex=.85)
boxpoints(list(r$C3_exit,r$C3_enter),c('C3 exits','C3 entries'),'D  Direction of C3 changes','Number of patients',c(0,50))
points(1:2,c(a$C3_exit[1],a$C3_enter[1]),pch=18,col='#B83732',cex=1.6)
legend('topleft',legend='Actual restriction',pch=18,col='#B83732',bty='n',cex=.85)
mtext('100 overlapping random subsets; descriptive benchmark, not a significance test.',outer=TRUE,side=1,cex=.7)
dev.off()
png(file.path(s,'S3_Fig_patient_multiscale.png'),width=2700,height=3000,res=300,type='cairo')
par(mfrow=c(3,2),mar=c(4.8,4.7,3.5,1),oma=c(1.5,0,0,0),cex=.85)
for(nm in c('JAVELIN','Braun','CM025')) {
 d <- u[u$cohort==nm,]
 boxpoints(lapply(0:2,function(k)100*d$flip_rate[d$baseline_label==k]),paste0('C',1:3),paste(nm,': individual frequencies'),'Flips / actual inclusions (%)',c(0,100))
 z <- v[v$cohort==nm & v$kind=='subset',]
 zz <- lapply(c('0.7','0.8','0.9'),function(f)z[grepl(paste0('__subset_',f,'_'),z$case_id,fixed=TRUE),])
 stopifnot(all(sapply(zz,nrow)==20))
 boxpoints(lapply(zz,function(x)100*x$changed/x$alignment_n),c('70%','80%','90%'),paste(nm,': retained fraction'),'Changed / retained patients (%)',c(0,45))
}
mtext('Individual frequencies use only legacy 80% subsets; CM025 has its own reclustered baseline.',outer=TRUE,side=1,cex=.7)
dev.off()
png(file.path(s,'S4_Fig_references.png'),width=2700,height=3000,res=300,type='cairo')
par(mfrow=c(3,2),mar=c(4.8,4.7,3.5,1),oma=c(1.5,0,0,0),cex=.85)
for(nm in c('JAVELIN','Braun','CM025')) {
 z <- v[v$cohort==nm & v$kind=='addition',]
 zz <- lapply(0:2,function(k)z[grepl(paste0('__addition_ref',k,'_'),z$case_id,fixed=TRUE),])
 boxpoints(lapply(zz,function(x)100*x$changed/x$alignment_n),paste('Ref',0:2),paste(nm,': reference changes'),'Changed / reference members (%)',c(0,45))
 nn <- sapply(zz,nrow)
 counts <- sapply(zz,function(x)sum(sapply(strsplit(x$labels,';',fixed=TRUE),function(l)as.integer(tail(l,1)))!=x$fixed_medoid_new_label))
 b <- barplot(100*counts/nn,names.arg=paste('Ref',0:2),col=cols,ylim=c(0,30),main=paste(nm,': new-patient disagreement'),ylab='Dynamic vs frozen-medoid (%)',las=1)
 text(b,100*counts/nn+2,labels=paste0(counts,'/',nn),cex=.85)
}
mtext('All 777 separate additions; alignment excludes the query. Neither label is a clinical gold standard.',outer=TRUE,side=1,cex=.7)
dev.off()
writeLines('PASS: three PNG figures generated directly from verified full case exports.',file.path(s,'FIGURE_VERIFICATION.txt'))
