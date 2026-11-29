args <- commandArgs(trailingOnly=TRUE)
p <- if(length(args)) args[1] else getwd()
readnum <- function(name) as.matrix(read.csv(file.path(p,name),header=FALSE))
lab <- read.csv(file.path(p,'labels025.csv'),stringsAsFactors=FALSE)
tab <- read.delim(file.path(p,'inputs/Braun.txt'),row.names=1,check.names=FALSE,stringsAsFactors=FALSE)
x <- as.matrix(tab[-seq_len(6),]);storage.mode(x)<-'numeric'
orig <- as.integer(sub('C','',as.character(tab[1,]))) - 1L
ix <- match(lab$sample_id,colnames(x));stopifnot(!anyNA(ix),identical(orig[ix],lab$old))
x25 <- x[,ix,drop=FALSE]
cent <- function(m,g) sapply(0:2,function(k)rowMeans(m[,g==k,drop=FALSE]))
c311<-cent(x,orig);cold<-cent(x25,lab$old);cnew<-cent(x25,lab$new)
stopifnot(max(abs(c311-readnum('centroid_original311.csv')))<1e-12,max(abs(cold-readnum('centroid_original025.csv')))<1e-12,max(abs(cnew-readnum('centroid_new025.csv')))<1e-12)
stopifnot(max(abs(cor(c311,cnew)-readnum('correlation_original311.csv')))<1e-12,max(abs(cor(cold,cnew)-readnum('correlation_original025.csv')))<1e-12)
# Parse independently stored per-case labels instead of trusting Python transition tables.
cases<-read.csv(file.path(p,'inputs/verify_cases.csv'),stringsAsFactors=FALSE)
s<-read.csv(file.path(p,'subsets.csv'),stringsAsFactors=FALSE)
parse<-function(z)as.integer(strsplit(z,';',fixed=TRUE)[[1]])
for(i in seq_len(nrow(s))) {
 q<-s[i,];base<-parse(cases$labels[cases$cohort==q$cohort & cases$name=='baseline'])
 c<-cases[cases$cohort==q$cohort & cases$name==paste0('subset_',q$rep),]
 a<-base[parse(c$indices)];b<-parse(c$labels)
 n<-length(a);changes<-sum(a!=b);cross<-sum((a==2)!=(b==2));c12<-sum(a!=b & a!=2 & b!=2)
 jac<-sum(a==2 & b==2)/sum(a==2 | b==2)
 stopifnot(n==q$n,changes==q$changed,cross==q$C3_boundary_changes,c12==q$C1_C2_changes,abs(jac-q$C3_jaccard)<1e-12,abs(1-cross/n-q$C3_binary_agreement)<1e-12)
}
g<-read.csv(file.path(p,'signature_groups.csv'),stringsAsFactors=FALSE)
for(i in seq_len(nrow(g))) {
 q<-g[i,];m<-if(q$label_system=='original311')x else x25;l<-switch(q$label_system,original311=orig,original025=lab$old,new025=lab$new)
 v<-m[q$signature,l==as.integer(sub('C','',q$cluster))-1L]
 stopifnot(abs(min(v)-q$min)<1e-12,abs(max(v)-q$max)<1e-12)
 stopifnot(length(v)==q$n,abs(median(v)-q$median)<1e-12,abs(quantile(v,.25)-q$q25)<1e-12,abs(quantile(v,.75)-q$q75)<1e-12)
}
t<-table(factor(lab$old,levels=0:2),factor(lab$new,levels=0:2))
stopifnot(sum(lab$old!=lab$new)==56,sum((lab$old==2)!=(lab$new==2))==25)
writeLines(c('PASS: 60 subset transitions independently recounted from per-case labels.','PASS: 3 sets of 91-dimensional centroids and both correlation matrices agree.','PASS: all 27 signature group summaries agree.','PASS: CM025 overall changes=56; C3 boundary changes=25.'),file.path(p,'R_VERIFICATION.txt'))
# Graphics use English for portable font rendering. No treatment-effect estimates.
colors<-c('#4477AA','#BBBBBB','#228833')
png(file.path(p,'figure1_transition.png'),width=2100,height=1650,res=300,type='cairo')
par(mar=c(7,5,5,2));plot(0,0,type='n',xlim=c(.5,3.5),ylim=c(.5,3.5),axes=FALSE,xlab='CM025-only clustering: aligned group',ylab='Original mixed-cohort label')
for(i in 1:3)for(j in 1:3){col<-if(i==j)'#d8e8d3' else if(i==3||j==3)'#f4c7a1' else '#d7e6f2';rect(j-.48,4-i-.48,j+.48,4-i+.48,col=col,border='white');text(j,4-i,t[i,j],cex=2)}
axis(1,at=1:3,labels=c('C1','C2','C3-aligned'));axis(2,at=3:1,labels=c('C1','C2','C3'),las=1)
title('Same 250 patients, unchanged 91-feature input',sub='56/250 overall changes; 31 C1/C2 changes; 25/250 cross the C3 boundary')
mtext('Label agreement is not clinical accuracy or treatment benefit.',side=3,line=.5,cex=.85);dev.off()
png(file.path(p,'figure2_subsets.png'),width=2250,height=1500,res=300,type='cairo')
par(mar=c(6,5,5,2));groups<-c('JAVELIN','Braun','CM025');vals<-list();labs<-c()
for(k in groups){q<-s[s$cohort==k,];vals<-c(vals,list(q$overall_change_rate*100,q$C3_boundary_change_rate*100));labs<-c(labs,paste(k,'All',sep='\n'),paste(k,'C3',sep='\n'))}
boxplot(vals,names=labs,col=rep(c('#4477AA','#EE9944'),3),ylab='Changed labels / retained patients (%)',outline=FALSE,ylim=c(0,35),main='Overall versus C3-boundary changes')
for(i in seq_along(vals))points(rep(i,length(vals[[i]]))+.06*sin(seq_along(vals[[i]])),vals[[i]],pch=16,cex=.5)
mtext('20 fixed 80% subsets per cohort; overlapping subsets are not independent cohorts.',side=3,line=.4,cex=.8);dev.off()
v<-read.csv(file.path(p,'signature_patient_values.csv'),stringsAsFactors=FALSE)
st<-c('C3_retained','C3_entered','C3_exited','nonC3_both');sn<-c('AngiogenesisSignature','HALLMARK_ANGIOGENESIS','GO_T_CELL_ACTIVATION')
png(file.path(p,'figure3_features.png'),width=2100,height=3000,res=300,type='cairo')
par(mfrow=c(3,1),mar=c(6,4,3,1),oma=c(2,0,2,0))
for(sig in sn){vals<-lapply(st,function(k)v$value[v$signature==sig & v$transition==k]);boxplot(vals,names=c('Retained\n(n=72)','Entered\n(n=24)','Exited\n(n=1)','Non-C3\n(n=153)'),col=c('#228833','#EE9944','#CC6677','#BBBBBB'),outline=FALSE,ylim=range(v$value[v$signature==sig]),main=sig,cex.main=.85,ylab='Author-provided enrichment score',las=2);for(i in 1:4)points(rep(i,length(vals[[i]]))+.14*sin(seq_along(vals[[i]])*2.4),vals[[i]],pch=16,cex=.4,col='#33333388')}
mtext('CM025: unchanged features, different cluster membership',outer=TRUE,side=3,line=.5)
mtext('Descriptive, same-data checks only; no P values, no independent biological validation.',outer=TRUE,side=1,line=.3,cex=.85);dev.off()
ts<-read.csv(file.path(p,'transition_summaries.csv'),stringsAsFactors=FALSE)
status<-ifelse(lab$old==2 & lab$new==2,'C3_retained',ifelse(lab$old!=2 & lab$new==2,'C3_entered',ifelse(lab$old==2 & lab$new!=2,'C3_exited','nonC3_both')))
for(i in seq_len(nrow(ts))){q<-ts[i,];z<-x25[q$signature,status==q$transition];stopifnot(length(z)==q$n,abs(median(z)-q$median)<1e-12,abs(quantile(z,.25)-q$q25)<1e-12,abs(quantile(z,.75)-q$q75)<1e-12)}
aa<-read.csv(file.path(p,'assignments.csv'),stringsAsFactors=FALSE)
for(key in unique(aa$reference)){
 q<-aa[aa$reference==key,];cc<-if(key=='original311')cor(c311,cnew) else cor(cold,cnew)
 sums<-sapply(q$permutation,function(s){perm<-as.integer(strsplit(s,';',fixed=TRUE)[[1]])+1L;sum(cc[cbind(1:3,perm)])})
 stopifnot(max(abs(sums-q$sum_correlation))<1e-12,all(diff(sums)<=1e-12),max(abs(q$best_second_gap-(sums[1]-sums[2])))<1e-12)
}
writeLines(c('PASS: 27 group minima/maxima, 12 transition-group summaries and 12 centroid assignments/gaps independently verified.'),file.path(p,'R_EXTENDED_VERIFICATION.txt'))
writeLines(capture.output(sessionInfo()),file.path(p,'R_environment.txt'))
cat('PASS: verification and three PNG figures completed.\n')
