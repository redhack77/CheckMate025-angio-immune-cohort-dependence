# Independent base-R verification from local original author scores.
args <- commandArgs(trailingOnly=TRUE)
p <- if(length(args)) normalizePath(args[1]) else getwd()
o <- file.path(p,'outputs')
perms <- rbind(c(0,1,2),c(0,2,1),c(1,0,2),c(1,2,0),c(2,0,1),c(2,1,0))
parse <- function(s) as.integer(strsplit(s,';',fixed=TRUE)[[1]])
align <- function(ref,raw) {
 scores <- apply(perms,1,function(m) sum(m[raw+1]==ref))
 ii <- which(scores==max(scores))
 list(labels=perms[ii[1],][raw+1],mapping=perms[ii[1],],ties=length(ii))
}
readsource <- function(fn,skip) {
 a <- read.delim(file.path(p,'inputs',fn),header=FALSE,check.names=FALSE,stringsAsFactors=FALSE)
 list(ids=as.character(unlist(a[1,-1])),publication=as.integer(sub('C','',as.character(unlist(a[2,-1])),fixed=TRUE))-1L,x=matrix(as.numeric(as.matrix(a[(skip+1):nrow(a),-1])),nrow=91))
}
d <- list(JAVELIN=readsource('Javelin-Renal-Enrichment-and-Cluster-Results.txt',2),Braun=readsource('Enrichment-Angio-Immune-Clusters-Braun.txt',7))
bridge <- read.csv(file.path(p,'inputs','identity_bridge.csv'),stringsAsFactors=FALSE)
ix <- which(bridge$Cohort[match(d$Braun$ids,bridge$author_column)]=='CM-025')
stopifnot(length(ix)==250)
d$CM025 <- list(ids=d$Braun$ids[ix],publication=d$Braun$publication[ix],x=d$Braun$x[,ix])
for(nm in names(d)) {
 d[[nm]]$c <- cor(d[[nm]]$x)
 d[[nm]]$dm <- as.matrix(dist(d[[nm]]$c))
 raw <- cutree(hclust(dist(d[[nm]]$c),method='complete'),k=3)-1L
 d[[nm]]$base <- align(d[[nm]]$publication,raw)$labels
 exported <- read.csv(file.path(o,paste0(nm,'_scores.csv')),check.names=FALSE)
 stopifnot(identical(d[[nm]]$ids,exported$sample_id),all(d[[nm]]$base==exported$baseline_label),max(abs(t(d[[nm]]$x)-as.matrix(exported[,-(1:3)])))<1e-12)
}
cases <- read.csv(file.path(o,'verify_cases.csv'),stringsAsFactors=FALSE)
results <- vector('list',nrow(cases))
for(i in seq_len(nrow(cases))) {
 r <- cases[i,]; z <- d[[r$cohort]];ix <- parse(r$indices_1based);labels <- parse(r$labels);ref <- parse(r$reference_labels);nr <- length(ref)
 stopifnot(identical(z$ids[ix],strsplit(r$sample_ids,';',fixed=TRUE)[[1]]))
 dd <- if(r$mode=='fixed') as.dist(z$dm[ix,ix]) else dist(z$c[ix,ix])
 raw <- cutree(hclust(dd,method='complete'),k=3)-1L
 al <- align(ref,raw[seq_len(nr)]);lab <- al$mapping[raw+1]
 # R and SciPy arbitrary cluster integers can differ; test aligned memberships.
 part_ok <- all(lab==labels)
 ties_ok <- al$ties==r$mapping_ties
 # Independently verify the exported Python raw-label permutation as well.
 pyraw <- parse(r$raw_labels);pyal <- align(ref,pyraw[seq_len(nr)])
 mapping_ok <- all(pyal$mapping==parse(r$mapping)) && all(pyal$mapping[pyraw+1]==labels)
 before <- ref==2;after <- lab[seq_len(nr)]==2
 union <- sum(before|after);jac <- if(union) sum(before&after)/union else NA_real_
 met_ok <- sum(ref!=lab[seq_len(nr)])==r$changed && sum(before&!after)==r$C3_exit && sum(!before&after)==r$C3_enter && isTRUE(all.equal(jac,r$C3_jaccard,tolerance=1e-12))
 medoid_checked <- r$kind=='addition';med_ok <- TRUE
 if(medoid_checked) {
  ri <- ix[seq_len(nr)];cr <- z$c[ri,ri];dr <- as.matrix(dist(cr))
  med <- sapply(0:2,function(k) {ii<-which(ref==k);ii[which.min(rowSums(dr[ii,ii,drop=FALSE]))]})
  query <- z$c[ix[length(ix)],ri]
  distances <- sqrt(rowSums((cr[med,,drop=FALSE]-matrix(query,nrow=3,ncol=nr,byrow=TRUE))^2))
  fixed <- which.min(distances)-1L
  nt <- sum(abs(distances-min(distances))<=1e-12+1e-12*abs(min(distances)))
  med_ok <- fixed==r$fixed_medoid_new_label && nt==r$medoid_distance_ties
 }
 passed <- part_ok&&ties_ok&&mapping_ok&&met_ok&&med_ok
 results[[i]] <- data.frame(case_id=r$case_id,passed=passed,partition=part_ok,mapping_ties=ties_ok,python_mapping=mapping_ok,metrics=met_ok,medoid_checked=medoid_checked,medoid=med_ok)
 if(i%%100==0) {cat('Verified',i,'cases\n');flush.console()}
}
result <- do.call(rbind,results)
write.csv(result,file.path(o,'R_verification.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(o,'R_sessionInfo.txt'))
stopifnot(nrow(result)==1102,all(result$passed),sum(result$medoid_checked)==777)
cat('PASS:',nrow(result),'partitions and',sum(result$medoid_checked),'fixed-medoid comparisons\n')
