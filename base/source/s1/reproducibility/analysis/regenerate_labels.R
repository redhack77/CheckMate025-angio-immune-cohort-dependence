args<-commandArgs(trailingOnly=TRUE);p<-if(length(args))args[1] else getwd()
t<-read.delim(file.path(p,'inputs/Braun.txt'),row.names=1,check.names=FALSE,stringsAsFactors=FALSE)
x<-as.matrix(t[-seq_len(6),]);storage.mode(x)<-'numeric';ids<-colnames(x)
b<-read.csv(file.path(p,'inputs/identity_bridge.csv'),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(ids),!anyDuplicated(b$author_column),setequal(ids,b$author_column))
b<-b[match(ids,b$author_column),];ix<-which(b$Cohort=='CM-025');stopifnot(length(ix)==250)
y<-x[,ix,drop=FALSE];old<-as.integer(sub('C','',as.character(t[1,ix])))-1L
raw<-cutree(hclust(dist(cor(y)),method='complete'),k=3)-1L
perms<-as.matrix(expand.grid(0:2,0:2,0:2));perms<-perms[apply(perms,1,function(q)length(unique(q))==3),]
scores<-apply(perms,1,function(q)sum(q[raw+1]==old));stopifnot(sum(scores==max(scores))==1)
new<-perms[which.max(scores),][raw+1]
# Compare against the old anonymous export only as a historical numerical check.
legacy<-scan(file.path(p,'inputs/CM025_baseline.csv'),quiet=TRUE)
stopifnot(identical(as.integer(new),as.integer(legacy)))
write.csv(data.frame(sample_id=colnames(y),new_label=new,old_label=old),file.path(p,'inputs/CM025_labels_by_id.csv'),row.names=FALSE)
cat('PASS: 250 ID-keyed labels regenerated from author matrix and unique clinical bridge; agree with legacy labels.\n')
