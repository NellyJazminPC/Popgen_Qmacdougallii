#!/usr/bin/env Rscript
# Purpose: canonical model-based structure figure, Option A, from saved results.
# Dataset: 79 individuals, 2,056 complete biallelic SNPs (MAC>=3; LD500kb r2=0.2).
# Inputs: results/population_structure/admixture_cv_summary.csv; replicate TSV;
# faststructure_simple/faststructure_simple_chooseK_replicates.csv;
# main_figure/Figure_model_based_structure_K2_coefficients.csv;
# supplementary/Figure_S4_fastStructure_logistic_K2_consensus.csv;
# selected ancestry_map_relief_medium_rightcoords_ancestry_legend.png.
# Panel A: ADMIXTURE K=1:10, fivefold CV, ten runs/K; global assessment favors K=1.
# Panel B: counts across ten simple-prior initializations, not probabilities:
# lower-bound criterion K=1 in 10/10; effective-component criterion 1:4, 2:5, 3:1.
# Panel C: secondary K=2 ancestry; ADMIXTURE replicate 2 / seed 1002 selected by
# highest final log-likelihood; fastStructure logistic consensus of the five
# highest-likelihood solutions after label alignment and averaging Q.
# Alignment: Stephens algorithm through pophelper / label.switching.
# Jensen-Shannon divergence is only a replicate-concordance diagnostic.
# Logistic K=2 five-best mean JSD=0.0000512963749022069; K=3 remains unstable
# among the five highest-likelihood runs (mean JSD about 0.21169937).
# Panel D: exact existing R2 geographic map, right-hand panel, unchanged aspect.
# Component colors do not encode predefined North/South populations.
# Packages: ggplot2, patchwork, grid, png. Visualization only: no model fitting.
# Outputs: results/population_structure/admixture_faststructure/
# population_structure_model_based_ABCD.{png,pdf,tiff}.
# Raster exports: 600 dpi; embedded map retains its original source resolution.
# Run from project root; optional STRUCTURE_FIGURE_OUTPUT_DIR for a new folder.
# Existing figure files are never overwritten.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(Sys.getenv("QMACD_PROJECT_ROOT", unset=getwd()), mustWork=TRUE)
if (!file.exists(file.path(root,"metadata/Qmacdougallii_79ind_metadata.csv"))) stop("Run from the project root or set QMACD_PROJECT_ROOT")
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid)})
out<-Sys.getenv("STRUCTURE_FIGURE_OUTPUT_DIR",unset=file.path(root,"results/population_structure/admixture_faststructure"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
r<-file.path(root,'results/population_structure');sites<-c('CZ','MT','CY','MB','MC','LS','IT','CR','PZ')
cols<-c(CZ='#D55E00',MT='#000000',CY='#F0E442',MB='#009E73',MC='#56B4E9',LS='#999999',IT='#E69F00',CR='#CC79A7',PZ='#0072B2')
theme_set(theme_classic(base_size=12)+theme(plot.title=element_text(face='bold',size=13),plot.subtitle=element_text(size=10),legend.position='bottom',plot.margin=margin(10,12,10,12)))
saveall<-function(p,n,w,h){for(e in c('png','pdf','tiff')){f<-file.path(out,paste0(n,'.',e));if(file.exists(f))stop('Refusing overwrite: ',f);ex<-if(e=='tiff')list(compression='lzw')else if(e=='pdf')list(device=cairo_pdf)else list();do.call(ggsave,c(list(filename=f,plot=p,width=w,height=h,dpi=600,bg='white'),ex))}}

consensus<-read.csv(file.path(r,"supplementary/Figure_S4_fastStructure_logistic_K2_consensus.csv"))
profiles<-read.csv(file.path(r,"main_figure/Figure_model_based_structure_K2_coefficients.csv"))
fq<-profiles[profiles$method=="fastStructure logistic, K = 2",]
key<-function(z)paste(z$VCF_ID,z$cluster,sep="|")
j<-match(key(fq),key(consensus))
stopifnot(nrow(fq)==158L,!anyNA(j),identical(fq$ancestry,consensus$ancestry[j]))
placement<-read.csv(file.path(r,"exploratory/20260925_R2_ancestry_legend/unchanged_map_placement.csv"))
for (i in seq_len(nrow(placement))) {
 z<-fq[fq$site==placement$site[i] & fq$component=="Ancestry component 1",]
 stopifnot(nrow(z)==placement$n[i],abs(mean(z$ancestry)-placement$Q1_mean[i])<1e-12)
}
representatives<-read.csv(file.path(r,"supplementary/Figure_S2_ADMIXTURE_representative_runs.csv"))
stopifnot(representatives$replicate[representatives$K==2]==2,representatives$seed[representatives$K==2]==1002)
ck_check<-read.csv(file.path(r,"faststructure_simple/faststructure_simple_chooseK_replicates.csv"))
stopifnot(nrow(ck_check)==10,all(ck_check$K_max_marginal_likelihood==1),identical(as.integer(table(factor(ck_check$K_components_used,levels=1:3))),c(4L,5L,1L)))
mapfile<-Sys.getenv('ANCESTRY_MAP_FILE',unset=file.path(r,'admixture_faststructure/ancestry_map/ancestry_map_faststructure_K2.png'));im<-png::readPNG(mapfile)
# Preserve the exact map aspect ratio, including coordinates and existing legend.
# Headings use independent text grobs, leaving all plot and map geometry fixed.
# Labels: 13 pt bold; titles: 12 pt bold; 16 pt top-to-top spacing.
heading_grob <- function(letter,title,x,y) grobTree(
 textGrob(letter,x=x,y=y,just=c('left','top'),gp=gpar(fontsize=13,fontface='bold')),
 textGrob(title,x=x,y=y-unit(16,'pt'),just=c('left','top'),
          gp=gpar(fontsize=12,fontface='bold',lineheight=1)))
mp<-function(letter)wrap_elements(full=grobTree(
 rasterGrob(im,width=unit(1,'snpc'),height=unit(dim(im)[1]/dim(im)[2],'snpc'),interpolate=FALSE),
 heading_grob(letter,'Spatial distribution of secondary K = 2 ancestry',
              unit(7,'pt'),unit(1,'npc')-unit(7,'pt'))))

q<-read.csv(file.path(r,'main_figure/Figure_model_based_structure_K2_coefficients.csv'));q$site<-factor(q$site,sites);q$component<-factor(q$component,c('Ancestry component 1','Ancestry component 2'));ids<-unique(q$VCF_ID);ids<-unlist(lapply(sites,function(s)ids[ids %in% q$VCF_ID[q$site==s]]));q$individual<-factor(q$VCF_ID,ids)
bar<-function(method,title,sub=NULL){z<-q[q$method==method,];ggplot(z,aes(individual,ancestry,fill=component))+geom_col(width=1,position=position_stack(reverse=TRUE))+facet_grid(~site,scales='free_x',space='free_x')+scale_fill_manual(values=c('Ancestry component 1'='#0072B2','Ancestry component 2'='#E69F00'),drop=FALSE)+scale_y_continuous(breaks=c(0,.5,1),expand=c(0,0))+scale_x_discrete(expand=c(0,0))+labs(title=title,subtitle=sub,x='Individuals grouped by sampling site',y='Ancestry coefficient',fill=NULL)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),strip.background=element_blank(),strip.text=element_text(face='bold'),panel.spacing.x=unit(.08,'in'),legend.text=element_text(size=10))}
b1<-bar('ADMIXTURE, K = 2','ADMIXTURE');b2<-bar('fastStructure logistic, K = 2','fastStructure logistic-prior consensus')
rr<-read.delim(file.path(root,'data/1.4.population_structure/admixture_output/admixture_cv_replicates.tsv'));acv<-read.csv(file.path(r,'admixture_cv_summary.csv'))
p1<-ggplot(rr,aes(K,CV_error))+geom_point(color='#336B8A',size=1.1,alpha=.55)+geom_errorbar(data=acv,aes(K,mean_CV_error,ymin=mean_CV_error-sd_CV_error,ymax=mean_CV_error+sd_CV_error),width=.18,inherit.aes=FALSE)+geom_line(data=acv,aes(K,mean_CV_error),inherit.aes=FALSE)+geom_point(data=acv,aes(K,mean_CV_error),inherit.aes=FALSE,size=1.8)+scale_x_continuous(breaks=1:10)+labs(title='A  ADMIXTURE model assessment',subtitle='Fivefold cross-validation; 10 runs per K',y='Fivefold CV error',x='K')
ck<-read.csv(file.path(r,'faststructure_simple/faststructure_simple_chooseK_replicates.csv'));ct<-rbind(data.frame(K=ck$K_max_marginal_likelihood,criterion='Lower-bound criterion'),data.frame(K=ck$K_components_used,criterion='Effective-component criterion'));ct<-as.data.frame(table(factor(ct$K,levels=1:3),ct$criterion));names(ct)<-c('K','criterion','runs')
p2<-ggplot(ct,aes(K,runs,fill=criterion))+geom_col(position=position_dodge(.8),width=.7)+scale_fill_manual(values=c('Effective-component criterion'='grey65','Lower-bound criterion'='#2C6079'))+scale_y_continuous(breaks=c(0,2,4,6,8,10),limits=c(0,10.5),expand=c(0,0))+labs(title='B  fastStructure model complexity —\nsimple prior',subtitle='10 independent initializations',y='Count of independent\ninitializations',x='Returned model complexity',fill=NULL)+theme(legend.text=element_text(size=9),legend.position='bottom')
# A/B:C plotting-area heights are 0.50:1.50, with separate text/legend space.
# Panel D retains its original geometry and pixel content.
label_c<-wrap_elements(full=heading_grob('C','Secondary K = 2 ancestry patterns',
 unit(46,'pt'),unit(1,'npc')+unit(3,'pt')),clip=FALSE)+
 theme(plot.margin=margin(0,0,0,0))

pdf(NULL) # Device for grid unit conversion; no incidental Rplots.pdf.
top<-wrap_plots(p1,p2,nrow=1)
leftA<-wrap_plots(top,label_c,b1+theme(legend.position='none'),b2,ncol=1,heights=unit(c(.50,25,.75,.75),c('null','pt','null','null')))
# Keep the established title-row metrics when separating labels from titles.
# Replace only the rendered A/B heading grobs after layout calculation, so
# plot regions, axes, legends and ancestry bars retain their exact positions.
separate_headings <- function(g) {
 if(inherits(g,'gtable')) {
  for(i in seq_along(g$grobs)) {
   child<-g$grobs[[i]]
   txt<-if(inherits(child,'titleGrob') && length(child$children)) child$children[[1]]$label else NULL
   if(identical(txt,'A  ADMIXTURE model assessment')) {
    g$grobs[[i]]<-heading_grob('A','ADMIXTURE model assessment',unit(0,'npc'),unit(1,'npc'))
   } else if(identical(txt,'B  fastStructure model complexity —\nsimple prior')) {
    g$grobs[[i]]<-heading_grob('B','fastStructure model complexity — simple prior',unit(0,'npc'),unit(1,'npc'))
   } else g$grobs[[i]]<-separate_headings(child)
  }
 }
 g
}
# Resolve layout on the export device, preserving its original font metrics.
drawDetails.panel_heading_figure <- function(x,recording=TRUE) {
 grid.draw(separate_headings(patchworkGrob(x$figure)))
}
figure<-grob(figure=wrap_plots(leftA,mp('D'),nrow=1,widths=c(1.6,1)),
 cl='panel_heading_figure')
saveall(figure,'population_structure_model_based_ABCD',16,9)

inputs<-file.path(r,c("admixture_cv_summary.csv","faststructure_simple/faststructure_simple_chooseK_replicates.csv","main_figure/Figure_model_based_structure_K2_coefficients.csv","supplementary/Figure_S4_fastStructure_logistic_K2_consensus.csv"))
inputs<-c(inputs,mapfile)
write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(out,"input_checksums.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
message("Canonical ancestry and map means verified; Option A exported to ",out)
