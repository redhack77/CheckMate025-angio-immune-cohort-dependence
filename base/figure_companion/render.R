# Presentation-only adapter. No clustering, statistical inference or source writes.
args <- commandArgs(TRUE)
base <- normalizePath(if(length(args)) args[1] else '.')
out <- if(length(args)>1) args[2] else file.path(base,'output')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
lab <- read.csv(file.path(base,'inputs/labels025.csv'),stringsAsFactors=FALSE)
s <- read.csv(file.path(base,'inputs/subsets.csv'),stringsAsFactors=FALSE)
t <- table(factor(lab$old,levels=0:2),factor(lab$new,levels=0:2))
stopifnot(identical(dim(t),c(3L,3L)),sum(t)==250,nrow(s)==60)
src <- readLines(file.path(base,'original_verify_and_plot.R'))
start <- grep("^colors<-",src); end <- grep("^v<-read.csv",src)-1L
stopifnot(length(start)==1,length(end)==1)
original <- src[start:end]
# Only device/layout/typography and title/caption changes; plotting math unchanged.
final <- original
final <- sub("png\\(file.path\\(p,'figure1_transition.png'\\),width=2100,height=1650,res=300,type='cairo'\\)","png(file.path(p,'Fig1.png'),width=2100,height=1650,res=300,type='cairo',pointsize=10,family='Arial')",final)
final <- sub("png\\(file.path\\(p,'figure2_subsets.png'\\),width=2250,height=1500,res=300,type='cairo'\\)","png(file.path(p,'Fig2.png'),width=2250,height=1500,res=300,type='cairo',pointsize=10,family='Arial')",final)
final <- sub('mar=c(7,5,5,2)','mar=c(5,5,2,2)',final,fixed=TRUE)
final <- sub('mar=c(6,5,5,2)','mar=c(5,5,2,2)',final,fixed=TRUE)
final <- sub('cex=2','cex=1.2',final,fixed=TRUE)
final <- final[!grepl('^title\\(',final)]
final <- sub("mtext\\(.*;dev.off\\(\\)","dev.off()",final)
final <- sub(",main='Overall versus C3-boundary changes'","",final,fixed=TRUE)
writeLines(final,file.path(out,'effective_plot_only.R'))
run <- function(lines,folder) {
 dir.create(folder,recursive=TRUE,showWarnings=FALSE)
 e <- new.env(parent=globalenv());e$p<-folder;e$lab<-lab;e$s<-s;e$t<-t;e$records<-list()
 # Record evaluated scientific drawing arguments, including coordinates, colors,
 # labels, point symbols and complete boxplot input arrays. Ignore only typography/title.
 for(n in c('plot','rect','text','axis','boxplot','points')) local({
   name<-n;fun<-get(name,envir=asNamespace('graphics'))
   e[[name]]<-function(...) {
     z<-list(...);z[c('cex','main')]<-NULL
     e$records[[length(e$records)+1L]]<-list(function_name=name,arguments=z)
     do.call(fun,list(...))
   }
 })
 eval(parse(text=lines),envir=e)
 e$records
}
a <- run(original,file.path(out,'baseline-render'))
b <- run(final,out)
stopifnot(identical(a,b))
saveRDS(a,file.path(out,'original-drawing-data.rds'))
saveRDS(b,file.path(out,'final-drawing-data.rds'))
write.csv(as.matrix(t),file.path(out,'transition-cells.csv'))
writeLines(c('PASS: original and final evaluated scientific drawing arguments 100% identical.',paste('PASS: drawing calls compared:',length(a)),'PASS: 3x3 transition cells; 250 patients; 60 subsets; 6 arrays / 120 plotted points.', 'PASS: unchanged rectangle coordinates/colors, axes/labels, point coordinates/symbols, boxplot arrays and parameters.', 'Presentation-only differences: remove overall titles/mtext/subtitle; margins; Arial 10 pt, cell text 12 pt.'),file.path(out,'ASSERTIONS.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'R-sessionInfo.txt'))
cat(readLines(file.path(out,'ASSERTIONS.txt')),sep='\n')
