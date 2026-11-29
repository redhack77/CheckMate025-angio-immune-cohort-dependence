args <- commandArgs(trailingOnly=TRUE)
p <- if(length(args)) args[1] else getwd()
cases <- read.csv(file.path(p,'verify_cases.csv'),stringsAsFactors=FALSE)
features <- list()
for(cohort in unique(cases$cohort)) features[[cohort]]<-as.matrix(read.csv(file.path(p,paste0(cohort,'_features.csv')),header=FALSE))
for(i in seq_len(nrow(cases))) {
 row<-cases[i,];ix<-as.integer(strsplit(row$indices,';',fixed=TRUE)[[1]])
 expected<-as.integer(strsplit(row$labels,';',fixed=TRUE)[[1]])
 x<-features[[row$cohort]][,ix,drop=FALSE]
 lab<-cutree(hclust(dist(cor(x)),method='complete'),k=3)
 stopifnot(length(lab)==length(expected), all(outer(lab,lab,'==')==outer(expected,expected,'==')))
}
cat('PASS: R/Python identical partitions in',nrow(cases),'cases\n')
write.csv(data.frame(cases[,c('cohort','name')],passed=TRUE),file.path(p,'R_verification.csv'),row.names=FALSE)
