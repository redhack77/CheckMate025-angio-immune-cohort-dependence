args<-commandArgs(trailingOnly=TRUE);p<-if(length(args))args[1] else getwd()
v4<-file.path(p,'renal-portability-followup-v4');out<-file.path(dirname(p),'supporting')
cases<-read.csv(file.path(v4,'verify_cases.csv'),stringsAsFactors=FALSE)
d<-read.csv(file.path(out,'S3_Data_single_additions.csv'),stringsAsFactors=FALSE)
s<-read.csv(file.path(out,'S2_Table_single_addition_summary.csv'),stringsAsFactors=FALSE)
parse<-function(z)as.integer(strsplit(z,';',fixed=TRUE)[[1]])
perms<-as.matrix(expand.grid(0:2,0:2,0:2));perms<-perms[apply(perms,1,function(q)length(unique(q))==3),]
for(cohort in unique(d$cohort)){
 x<-as.matrix(read.csv(file.path(v4,paste0(cohort,'_features.csv')),header=FALSE))
 c<-cor(x);cc<-cases[cases$cohort==cohort,];b<-parse(cc$labels[cc$name=='baseline'])
 ref<-parse(cc$indices[cc$name=='subset_0']);ref_label<-parse(cc$labels[cc$name=='subset_0'])
 cr<-c[ref,ref];dist_ref<-as.matrix(dist(cr))
 med<-sapply(0:2,function(k){ii<-which(ref_label==k);ii[which.min(rowSums(dist_ref[ii,ii,drop=FALSE]))]})
 z<-d[d$cohort==cohort,]
 for(i in seq_len(nrow(z))){q<-z[i,];ix<-parse(cc$indices[cc$name==q$case]);stopifnot(identical(ix[-length(ix)],ref))
  raw<-cutree(hclust(dist(cor(x[,ix,drop=FALSE])),method='complete'),k=3)-1L
  score<-apply(perms,1,function(pm)sum(pm[raw[-length(raw)]+1]==ref_label));best<-which(score==max(score))
  stopifnot(length(best)==q$mapping_ties,length(best)==1)
  lab<-perms[best[1],][raw+1];old_new<-lab[-length(lab)];h<-tail(ix,1)
  stopifnot(h==q$new_index+1L,q$reference_n==length(ref),sum(old_new!=ref_label)==q$reference_changed)
  stopifnot(sum((old_new==2)!=(ref_label==2))==q$reference_C3_cross,
            sum(ref_label==2 & old_new!=2)==q$reference_C3_exit,
            sum(ref_label!=2 & old_new==2)==q$reference_C3_enter)
  stopifnot(paste0('C',tail(lab,1)+1L)==q$dynamic_new_label,paste0('C',b[h]+1L)==q$full_cohort_label)
  dd<-sqrt(rowSums(sweep(cr[med,,drop=FALSE],2,c[h,ref],'-')^2))
  ties<-sum(abs(dd-min(dd))<=1e-12+1e-12*abs(min(dd)))
  stopifnot(paste0('C',which.min(dd))==q$fixed_medoid_new_label,ties==q$medoid_distance_ties)
 }
 a<-s[s$cohort==cohort,];stopifnot(nrow(a)==1,a$reference_n==length(ref),a$addition_n==nrow(z))
 stopifnot(a$any_reference_change_n==sum(z$reference_changed>0),
           a$reference_changes_min==min(z$reference_changed),a$reference_changes_median==median(z$reference_changed),a$reference_changes_max==max(z$reference_changed),
           a$reference_C3_cross_min==min(z$reference_C3_cross),a$reference_C3_cross_median==median(z$reference_C3_cross),a$reference_C3_cross_max==max(z$reference_C3_cross),
           a$new_dynamic_vs_full_n==sum(z$dynamic_new_label!=z$full_cohort_label),
           a$new_dynamic_vs_frozen_medoid_n==sum(z$dynamic_new_label!=z$fixed_medoid_new_label),
           a$mapping_tie_cases==sum(z$mapping_ties>1),a$medoid_distance_tie_cases==sum(z$medoid_distance_ties>1))
}
stopifnot(nrow(d)==259,nrow(s)==3)
writeLines('PASS: all 259 additions independently reclustered and reference-only aligned in R; transitions, medoid assignments, ties and all 3 summaries verified.',file.path(out,'S2_S3_R_VERIFICATION.txt'))
cat('PASS: all 259 addition records and 3 summaries independently verified.\n')
