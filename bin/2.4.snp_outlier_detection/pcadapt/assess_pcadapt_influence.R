#!/usr/bin/env Rscript
# Role: Saved-fit audit and four separate LS sensitivity analyses
# Input: Fixed 1867-SNP MAF05 panel; one LS individual removed per 78-individual control.
# Recorded software: R 4.5.3; pcadapt 4.4.1; PLINK 2.0.0-a.7.6 M1.
# Parameters: K2/native size=500 SNP indices, r2=.2, within-run BH<.05; no MAF re-filter.
# Outputs: Influence tables, saved fits and diagnostics supporting Figure S8 / Table S4.
# See the directory README and results/outliers/README.md for the full workflow.
# Audit saved pcadapt fits and run exactly four fixed-panel LS exclusions.
# Statistical estimation is performed only by the unmodified pcadapt package.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
root <- normalizePath(args[1]); out <- args[2]; plink <- normalizePath(args[3])
stopifnot(!dir.exists(out), as.character(packageVersion('pcadapt')) == '4.4.1')
for (p in c('jsonlite','digest','vcfR')) stopifnot(requireNamespace(p, quietly=TRUE))
input <- file.path(root,'data/1.6.snp_outlier_detection')
scan <- file.path(root,'results/outliers/pcadapt/scan')
diagdir <- file.path(root,'results/outliers/pcadapt/diagnostics')
scriptdir <- file.path(root,'bin/2.4.snp_outlier_detection/pcadapt')
# Reuse exact helper definitions without executing the historical scan scripts.
reuse <- function(path, names) {
  expr <- parse(path)
  for (nm in names) {
    hit <- Filter(function(e) is.call(e) && identical(e[[1]],as.name('<-')) && identical(e[[2]],as.name(nm)), as.list(expr))
    stopifnot(length(hit)==1L, identical(hit[[1]][[3]][[1]],as.name('function')))
    eval(hit[[1]], envir=.GlobalEnv)
  }
}
reuse(file.path(scriptdir,'run_pcadapt_scan.R'),c('rd','wr','align'))
reuse(file.path(scriptdir,'diagnose_pcadapt.R'),'run_plink')
sha <- function(p) digest::digest(file=p,algo='sha256')
oldprov <- jsonlite::fromJSON(file.path(scan,'provenance.json'))
oldchecks <- list()
for (section in c('inputs_sha256','physical_input_sha256','outputs_sha256')) {
  for (nm in names(oldprov[[section]])) {
    path <- file.path(if(section=='outputs_sha256') scan else root,nm)
    stopifnot(file.exists(path),identical(sha(path),oldprov[[section]][[nm]]))
    oldchecks[[length(oldchecks)+1L]] <- data.frame(section,path,sha256=sha(path),matches=TRUE)
  }
}
scan_hash <- sha(file.path(scriptdir,'run_pcadapt_scan.R'))
if (!identical(scan_hash, oldprov$script_sha256)) {
  # The documented version adds only six comment lines after the shebang.
  # Accept only this verified pair and recheck the original bytes.
  stopifnot(identical(oldprov$script_sha256, '89e9f2defacc899be6ed04329842f903273a03f93692a2aa379a7ab326b533cf'),
            identical(scan_hash, '9a8a6ced65c966028e2ad79652baa4490d65c7fe0bf32ef68ab95c26a49f5386'))
  lines <- readLines(file.path(scriptdir,'run_pcadapt_scan.R'))
  original <- paste0(paste(lines[-(2:7)], collapse='\n'), '\n')
  stopifnot(all(startsWith(lines[2:7], '#')),
            identical(digest::digest(original, algo='sha256', serialize=FALSE), oldprov$script_sha256))
  message('Verified historical scan after excluding six documentation comments.')
}
tracked <- unique(c(list.files(scan,full.names=TRUE,recursive=TRUE),list.files(diagdir,full.names=TRUE,recursive=TRUE),
 list.files(file.path(input,'main_maf05'),full.names=TRUE,recursive=TRUE),file.path(input,c('samples.tsv','variant_catalog.tsv','genotype_qc.tsv')),
 file.path(root,'metadata/Qmacdougallii_79ind_metadata.csv'),file.path(scriptdir,c('run_pcadapt_scan.R','diagnose_pcadapt.R','assess_pcadapt_influence.R')),plink))
stopifnot(all(file.exists(tracked))); before <- setNames(vapply(tracked,sha,''),tracked)
samples <- rd(file.path(input,'samples.tsv')); catalog <- rd(file.path(input,'variant_catalog.tsv'))
qc <- rd(file.path(input,'genotype_qc.tsv')); prefix <- file.path(input,'main_maf05/pcadapt')
bim <- read.table(paste0(prefix,'.bim'),stringsAsFactors=FALSE); fam <- read.table(paste0(prefix,'.fam'),stringsAsFactors=FALSE)
meta <- align(bim$V2,catalog,'SNP_ID'); map <- rd(file.path(input,'main_maf05/pcadapt_variant_map.tsv'))
stopifnot(nrow(fam)==79L,nrow(bim)==1867L,identical(fam$V2,samples$VCF_ID),identical(meta$variant_key,map$variant_key),identical(meta$SNP_ID,map$SNP_ID),
 identical(meta$variant_key,paste('Qrob_PM1N',meta$CHROM,meta$POS,meta$REF,meta$ALT,sep=':')),all(bim$V5==map$A1),all(bim$V6==map$A2))
metadata <- read.csv(file.path(root,'metadata/Qmacdougallii_79ind_metadata.csv'),check.names=FALSE)
metadata <- align(samples$VCF_ID,metadata,'VCF_ID')
stopifnot(identical(sub('^[0-9]+','',metadata$SITE_NAME),samples$SITE))
LS <- samples$VCF_ID[samples$SITE=='LS'];stopifnot(length(LS)==4L,'LS_01_S140'%in%LS,all(LS%in%fam$V2))
geno <- rd(file.path(input,'main_maf05/genotypes_alt_dosage.tsv'))
stopifnot(identical(geno$VCF_ID,samples$VCF_ID),identical(names(geno)[-1],meta$SNP_ID))
G <- as.matrix(geno[,-1]);stopifnot(!anyNA(G),all(G%in%0:2),max(abs(pmin(colMeans(G)/2,1-colMeans(G)/2)-meta$MAF))<1e-12)
main <- readRDS(file.path(scan,'main_K2_LD02_fit.rds')); main_tab <- rd(file.path(scan,'main_K2_LD02_all_snps.tsv'))
stopifnot(identical(main_tab$variant_key,meta$variant_key),attr(main,'K')==2,attr(main,'method')=='mahalanobis',attr(main,'min.maf')==0,
 all(is.finite(main$pvalues)),max(abs(main$pvalues-main_tab$p_raw))<1e-12,max(abs(p.adjust(main$pvalues,'BH')-main_tab$p_BH))<1e-12)
maincall <- main_tab$candidate_BH05; mainpca <- main_tab$used_for_PCA
stopifnot(sum(maincall)==18L,length(unique(meta$locus_id[maincall]))==16L,sum(mainpca)==1025L)
# All integrity checks above precede output creation and model execution.
dir.create(out,recursive=TRUE); started <- Sys.time(); commands <- list(); runtimes <- list()
sink(file.path(out,'run.log'),split=TRUE)
options(error=function(){cat('FAILED; no further analyses executed.\n');traceback(2);sink();quit(status=1)})
cat('Started',format(started,tz='UTC',usetz=TRUE),'\n');print(LS)
wr(do.call(rbind,oldchecks),'historical_hash_verification.tsv')
wr(data.frame(VCF_ID=LS,FID=fam$V1[match(LS,fam$V2)],SITE='LS'),'LS_identifiers.tsv')
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
writeLines(capture.output(pcadapt::pcadapt,pcadapt:::iram_and_reg,pcadapt:::pcadapt0,pcadapt:::get_statistics),file.path(out,'installed_algorithm_reference.txt'))
writeLines(system2(plink,'--version',stdout=TRUE),file.path(out,'PLINK_version.txt'))
jsonlite::write_json(list(K=2,method='mahalanobis',min.maf=0,ploidy=2,LD.clumping=list(size=500,thr=.2),tol=1e-6,seed=20260919,
 pcadapt_version='4.4.1',excluded_individuals=LS,fixed_panel=1867,BH='Separately over every evaluable SNP in each run; threshold <0.05',
 clumping='Recomputed per exclusion; SNP-index window, not physical kb; no chromosome boundaries supplied',
 score_comparison='Raw scores preserved; all signed cross-axis Pearson correlations on ID-matched shared samples',
 individual_share='Squared raw PC score / sum of squared raw PC scores in that fit',
 variance='Report package singular.values^2; denominator is total_var_scaled over all eligible SNPs, including SNPs outside the clumped PCA panel. Do not renormalize the first two PCs to sum to 100 percent.',
 persistent15='Annotation based on all original full-common-panel sensitivities, not a replacement discovery set',
 references=c('https://bcm-uga.github.io/pcadapt/articles/pcadapt.html','https://bcm-uga.github.io/pcadapt/reference/pcadapt.html','https://doi.org/10.1093/molbev/msaa053'),
 helper_reuse=c('run_pcadapt_scan.R: rd, wr, align','diagnose_pcadapt.R: run_plink'),command=commandArgs()),file.path(out,'parameters.json'),pretty=TRUE,auto_unbox=TRUE)
full20 <- readRDS(file.path(scan,'native_PCA20_diagnostic.rds'))
stopifnot(nrow(full20$u)==79L,all(dim(full20$v)==c(1867,20)))
wr(data.frame(PC=1:20,eigenvalue=full20$d^2,package_variance_fraction=full20$d^2/full20$total_var,
 ratio_to_next=c(head(full20$d,-1)^2/tail(full20$d,-1)^2,NA)),'existing_native_scree_audit.tsv')
fits <- list(main=main); tabs <- list(main=main_tab); sample_sets <- list(main=samples); exclusions <- c(main=NA_character_)
all_evidence <- list(); existing_summary <- list(); existing_cor <- list(); qqrows <- list(); loadingrows <- list()
scenarios <- rd(file.path(scan,'scan_design.tsv'))
full_common <- c('main_K2_LD02','K1_LD02','K3_LD02','K2_LD01','K2_LD05','K2_unpruned','MAC3_K2_LD02')
persistent <- rep(TRUE,sum(maincall))
for (s in scenarios$name) {
  t <- rd(file.path(scan,paste0(s,'_all_snps.tsv'))); f <- readRDS(file.path(scan,paste0(s,'_fit.rds')))
  stopifnot(!anyDuplicated(t$variant_key),length(f$pvalues)==nrow(t),max(abs(f$pvalues-t$p_raw))<1e-12,
   max(abs(p.adjust(f$pvalues,'BH')-t$p_BH))<1e-12,identical(t$candidate_BH05,t$p_BH<.05),all(is.finite(f$zscores)))
  ix <- match(meta$variant_key,t$variant_key); common <- !is.na(ix); A <- meta$variant_key[maincall]; B <- t$variant_key[t$candidate_BH05]
  shared <- intersect(A,B); ua <- union(A,B)
  existing_summary[[s]] <- data.frame(scenario=s,n_evaluable=nrow(t),n_PCA=sum(rowSums(is.finite(f$loadings))==ncol(f$loadings)),GIF=f$gif,
   n_candidates=length(B),n_loci=length(unique(t$locus_id[t$candidate_BH05])),shared_main=length(shared),main_not_evaluated=sum(!A%in%t$variant_key),
   added_all=length(setdiff(B,A)),Jaccard_full_sets=length(shared)/length(ua),
   Jaccard_shared_eligible=sum(maincall[common]&t$candidate_BH05[ix[common]])/sum(maincall[common]|t$candidate_BH05[ix[common]]),
   median_p=median(t$p_raw),fraction_p_lt005=mean(t$p_raw<.05),fraction_p_lt001=mean(t$p_raw<.01))
  zi <- match(A,t$variant_key)
  z <- matrix(NA_real_,length(A),3); z[,seq_len(ncol(f$zscores))] <- f$zscores[zi,,drop=FALSE]
  all_evidence[[s]] <- data.frame(meta[maincall,c('variant_key','SNP_ID','locus_id')],analysis=s,
   status=ifelse(is.na(zi),'not_evaluated',ifelse(t$candidate_BH05[zi],'candidate','tested_not_detected')),
   p_raw=t$p_raw[zi],p_BH=t$p_BH[zi],z_PC1=z[,1],z_PC2=z[,2],z_PC3=z[,3],MAF=t$pcadapt_maf[zi],used_for_PCA=t$used_for_PCA[zi])
  if(s%in%full_common) persistent <- persistent & t$candidate_BH05[zi]
  C <- cor(full20$u[,1:4],f$scores); ct <- as.data.frame(as.table(C));names(ct)<-c('full_PC','scenario_PC','r');ct$scenario<-s;existing_cor[[s]]<-ct
  qqrows[[s]] <- data.frame(scenario=s,expected=-log10(ppoints(nrow(t))),observed=-log10(pmax(sort(t$p_raw),.Machine$double.xmin)))
  for(k in seq_len(ncol(f$loadings))) {
    sh <- f$loadings[,k]^2/sum(f$loadings[,k]^2,na.rm=TRUE)
    loc <- tapply(sh,t$locus_id,sum,na.rm=TRUE)
    reg <- paste(t$CHROM,floor((t$POS-1)/1e6),sep=':1Mb_bin_'); rg <- tapply(sh,reg,sum,na.rm=TRUE)
    loadingrows[[paste(s,k)]] <- data.frame(scenario=s,PC=k,top_locus=names(which.max(loc)),top_locus_share=max(loc),
     top_1Mb_bin=names(which.max(rg)),top_1Mb_bin_share=max(rg),n_PCA=sum(is.finite(sh)))
  }
}
stopifnot(sum(persistent)==15L)
wr(do.call(rbind,existing_summary),'existing_sensitivity_full_sets.tsv');wr(do.call(rbind,existing_cor),'existing_cross_axis_correlations.tsv')
wr(do.call(rbind,loadingrows),'existing_loading_concentration.tsv')
# Preserve original genotype-level QC; no reads are realigned or recalled.
v <- vcfR::read.vcfR(file.path(input,'main_maf05/variants.vcf'),verbose=FALSE)
gt <- vcfR::extract.gt(v,'GT'); dp <- vcfR::extract.gt(v,'DP',as.numeric=TRUE); catg <- vcfR::extract.gt(v,'CATG')
stopifnot(identical(colnames(gt),samples$VCF_ID),all(v@fix[,'ID']==meta$SNP_ID),all(grepl('^[01][/|][01]$',gt)))
gt_dose <- matrix(as.integer(substr(gt,1,1))+as.integer(substr(gt,3,3)),nrow(gt),ncol(gt))
stopifnot(all(t(G)==gt_dose),!anyNA(dp),all(dp>=0))
ab <- matrix(NA_real_,nrow(gt),ncol(gt)); rc <- ac <- matrix(NA_real_,nrow(gt),ncol(gt))
for(i in seq_len(nrow(gt))) {
  counts <- do.call(rbind,strsplit(catg[i,],',',fixed=TRUE));storage.mode(counts)<-'numeric'
  stopifnot(ncol(counts)==4L,all(is.finite(counts)),all(counts>=0))
  rc[i,] <- counts[,match(meta$REF[i],c('C','A','T','G'))]; ac[i,] <- counts[,match(meta$ALT[i],c('C','A','T','G'))]
  ab[i,] <- ifelse(rc[i,]+ac[i,]>0,ac[i,]/(rc[i,]+ac[i,]),NA)
}
qc_al <- align(meta$variant_key,qc,'variant_key')
stopifnot(all(apply(dp,1,min)==qc_al$min_DP),all(rowSums(dp<6)==qc_al$n_genotypes_DP_lt6),
 all(rowSums(gt_dose==1 & (ab<.2|ab>.8),na.rm=TRUE)==qc_al$n_heterozygotes_ALT_balance_outside_0.2_0.8))
wr(data.frame(samples,missing_genotypes=colSums(is.na(gt)),min_DP=apply(dp,2,min),median_DP=apply(dp,2,median),
 mean_DP=colMeans(dp),n_DP_lt6=colSums(dp<6),observed_heterozygous_fraction=colMeans(gt_dose==1),
 n_heterozygotes=colSums(gt_dose==1),n_het_balance_flag=colSums(gt_dose==1&(ab<.2|ab>.8),na.rm=TRUE)), 'sample_QC_existing_VCF.tsv')
focus <- match(c('loc12_pos47','loc111_pos24','loc421_pos96'),meta$SNP_ID);stopifnot(!anyNA(focus),all(maincall[focus]))
focusgeno <- do.call(rbind,lapply(focus,function(i)data.frame(meta[i,c('variant_key','SNP_ID','locus_id','REF','ALT')],samples,
 GT=gt[i,],ALT_dosage=gt_dose[i,],DP=dp[i,],REF_reads=rc[i,],ALT_reads=ac[i,],ALT_balance=ab[i,])))
wr(focusgeno,'PC2_candidates_individual_genotypes_QC.tsv')
wr(do.call(rbind,lapply(focus,function(i)do.call(rbind,lapply(unique(samples$SITE),function(site){j<-samples$SITE==site;data.frame(meta[i,c('variant_key','SNP_ID','locus_id')],SITE=site,n=sum(j),n_REF_hom=sum(gt_dose[i,j]==0),n_het=sum(gt_dose[i,j]==1),n_ALT_hom=sum(gt_dose[i,j]==2),AC_ALT=sum(gt_dose[i,j]),AN=2*sum(j))})))),'PC2_candidates_site_counts.tsv')
wr(cbind(meta[maincall,c('variant_key','SNP_ID','locus_id')],qc_al[maincall,setdiff(names(qc_al),c('variant_key','SNP_ID'))]),'main18_existing_QC.tsv')
# Each subset is generated by PLINK and verified against the original ALT dosage matrix.
for (id in LS) {
  label <- paste0('exclude_',id); d <- file.path(out,label);dir.create(d);target <- file.path(d,'subset')
  ix <- which(samples$VCF_ID!=id);subsamples <- samples[ix,,drop=FALSE]
  write.table(fam[fam$V2==id,1:2,drop=FALSE],file.path(d,'remove.txt'),sep='\t',quote=FALSE,row.names=FALSE,col.names=FALSE)
  tm <- Sys.time()
  run_plink(c('--bfile',prefix,'--allow-extra-chr','--remove',file.path(d,'remove.txt'),'--make-bed','--out',target),file.path(d,'subset.stdout.txt'))
  sb <- read.table(paste0(target,'.bim'),stringsAsFactors=FALSE);sf <- read.table(paste0(target,'.fam'),stringsAsFactors=FALSE)
  stopifnot(identical(sb,bim),identical(sf$V2,subsamples$VCF_ID),nrow(sf)==78L)
  run_plink(c('--bfile',target,'--allow-extra-chr','--export','A','--out',file.path(d,'verify')),file.path(d,'verify.stdout.txt'))
  raw <- read.table(file.path(d,'verify.raw'),header=TRUE,check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(identical(raw$IID,subsamples$VCF_ID),ncol(raw)==1873L)
  hdr <- names(raw)[-(1:6)]; counted <- substring(hdr,nchar(meta$SNP_ID)+2)
  stopifnot(all(substr(hdr,1,nchar(meta$SNP_ID)+1)==paste0(meta$SNP_ID,'_')),all(counted==meta$REF|counted==meta$ALT))
  SG <- as.matrix(raw[,-(1:6)]);stopifnot(!anyNA(SG),all(SG%in%0:2))
  flip <- counted==meta$REF; SG[,flip] <- 2-SG[,flip,drop=FALSE]
  stopifnot(all(SG==G[ix,,drop=FALSE]))
  maf <- pmin(colMeans(SG)/2,1-colMeans(SG)/2);mac <- pmin(colSums(SG),156-colSums(SG))
  stopifnot(all(maf>0),all(mac>0))
  set.seed(20260919)
  f <- pcadapt::pcadapt(pcadapt::read.pcadapt(paste0(target,'.bed'),type='bed'),K=2,method='mahalanobis',min.maf=0,ploidy=2,
    LD.clumping=list(size=500,thr=.2),tol=1e-6)
  saveRDS(f,file.path(d,'fit.rds'))
  stopifnot(length(f$pvalues)==1867L,all(is.finite(f$pvalues)),all(is.finite(f$zscores)),all(f$pvalues>=0 & f$pvalues<=1),
    max(abs(f$maf-maf))<1e-12,max(abs(f$pvalues-pchisq(f$chi2.stat,2,lower.tail=FALSE)))<1e-12)
  pbh <- p.adjust(f$pvalues,'BH');used <- rowSums(is.finite(f$loadings))==2
  t <- data.frame(meta[,c('variant_key','SNP_ID','locus_id','CHROM','POS','REF','ALT')],MAF=maf,MAC=mac,AN=156,
    below_original_MAF05=maf<.05,used_for_PCA=used,evaluable=is.finite(f$pvalues),stat=f$stat,chi2=f$chi2.stat,
    p_raw=f$pvalues,p_BH=pbh,z_PC1=f$zscores[,1],z_PC2=f$zscores[,2],candidate_BH05=pbh<.05)
  wr(t,file.path(label,'all_snps.tsv'));wr(data.frame(subsamples,PC1=f$scores[,1],PC2=f$scores[,2]),file.path(label,'scores_original.tsv'))
  wr(t[used,c('variant_key','SNP_ID','locus_id')],file.path(label,'SNPs_used_for_PCA.tsv'))
  fits[[label]] <- f; tabs[[label]] <- t; sample_sets[[label]] <- subsamples;exclusions[label]<-id
  runtimes[[label]] <- data.frame(analysis=label,started_UTC=format(tm,tz='UTC',usetz=TRUE),finished_UTC=format(Sys.time(),tz='UTC',usetz=TRUE),seconds=as.numeric(difftime(Sys.time(),tm,units='secs')))
  all_evidence[[label]] <- data.frame(meta[maincall,c('variant_key','SNP_ID','locus_id')],analysis=label,
    status=ifelse(t$candidate_BH05[maincall],'candidate','tested_not_detected'),p_raw=t$p_raw[maincall],p_BH=t$p_BH[maincall],
    z_PC1=t$z_PC1[maincall],z_PC2=t$z_PC2[maincall],z_PC3=NA_real_,MAF=maf[maincall],used_for_PCA=used[maincall])
  cat(label,': 78 individuals; 1867 verified SNPs;',sum(used),'PCA SNPs;',sum(pbh<.05),'calls; retained',sum(pbh[maincall]<.05),'of 18\n')
}
summaryrows <- correlations <- shares <- list()
for (n in names(fits)) {
  f<-fits[[n]];t<-tabs[[n]];ss<-sample_sets[[n]];ii<-match(ss$VCF_ID,samples$VCF_ID); stopifnot(!anyNA(ii))
  C<-cor(main$scores[ii,,drop=FALSE],f$scores);C20<-cor(full20$u[ii,1:4,drop=FALSE],f$scores)
  ct<-as.data.frame(as.table(C20));names(ct)<-c('full_PC','control_PC','r');ct$analysis<-n;correlations[[n]]<-ct
  share<-f$scores[,2]^2/sum(f$scores[,2]^2);ord<-order(share,decreasing=TRUE)
  shares[[n]]<-data.frame(analysis=n,ss,PC1=f$scores[,1],PC2=f$scores[,2],PC2_squared_score_share=share,contribution_rank=rank(-share,ties.method='min'))
  used<-rowSums(is.finite(f$loadings))==2;call<-t$candidate_BH05
  # Preserve the package variance denominator; no alternative normalization.
  package_pct<-100*f$singular.values^2
  summaryrows[[n]]<-data.frame(analysis=n,excluded=unname(exclusions[n]),n_individuals=nrow(ss),n_evaluable=sum(is.finite(f$pvalues)),n_not_evaluated=sum(!is.finite(f$pvalues)),
   n_PCA=sum(used),PCA_shared=sum(used&mainpca),PCA_added=sum(used&!mainpca),PCA_removed=sum(!used&mainpca),PCA_Jaccard=sum(used&mainpca)/sum(used|mainpca),
   n_MAF_below005=if(n=='main')sum(meta$MAF<.05) else sum(t$MAF<.05),
   package_PC1_pct=package_pct[1],package_PC2_pct=package_pct[2],
   r_mainPC1_controlPC1=C[1,1],r_mainPC1_controlPC2=C[1,2],r_mainPC2_controlPC1=C[2,1],r_mainPC2_controlPC2=C[2,2],
   r_fullPC3_controlPC2=C20[3,2],max_PC2_individual=ss$VCF_ID[ord[1]],max_PC2_share=share[ord[1]],top4_PC2_share=sum(share[ord[1:4]]),
   LS_PC2_share=sum(share[ss$SITE=='LS']),site_PC2_R2=summary(lm(f$scores[,2]~factor(ss$SITE)))$r.squared,
   GIF=f$gif,n_candidates=sum(call),n_candidate_loci=length(unique(t$locus_id[call])),retained_main18=sum(maincall&call),
   lost_main18=sum(maincall&!call),added_calls=sum(!maincall&call),candidate_Jaccard=sum(maincall&call)/sum(maincall|call))
}
wr(do.call(rbind,summaryrows),'control_summary.tsv');wr(do.call(rbind,correlations),'cross_axis_correlations.tsv');wr(do.call(rbind,shares),'individual_PC2_contributions.tsv')
evidence<-do.call(rbind,all_evidence);evidence$persistent15_annotation<-persistent[match(evidence$variant_key,meta$variant_key[maincall])]
wr(evidence,'main18_evidence_long.tsv')
wide<-meta[maincall,c('variant_key','SNP_ID','locus_id','CHROM','POS','REF','ALT')];wide$persistent15_annotation<-persistent
for(n in names(all_evidence)) { e<-align(wide$variant_key,all_evidence[[n]],'variant_key');for(col in c('status','p_raw','p_BH','z_PC1','z_PC2','MAF','used_for_PCA'))wide[[paste(n,col,sep='__')]]<-e[[col]] }
wr(wide,'main18_evidence.tsv')
wr(evidence[evidence$SNP_ID%in%meta$SNP_ID[focus],],'PC2_candidates_evidence.tsv')
wr(do.call(rbind,runtimes),'runtime_by_control.tsv')
# Diagnostic plots retain raw scores; correlations quantify arbitrary sign differences.
png(file.path(out,'pcadapt_LS_exclusion_diagnostics.png'),width=1800,height=1100,res=150)
par(mfrow=c(2,3),mar=c(4,4,3,1))
for(n in names(fits)) { f<-fits[[n]];ss<-sample_sets[[n]];plot(f$scores[,1],f$scores[,2],pch=19,col=ifelse(ss$SITE=='LS','#d55e00','grey55'),xlab='PC1 (raw score)',ylab='PC2 (raw score)',main=n,cex=.8,ylim=range(f$scores[,2])+c(-.06,.10)*diff(range(f$scores[,2])));jj<-which(ss$SITE=='LS');text(f$scores[jj,1],f$scores[jj,2],sub('_S.*','',ss$VCF_ID[jj]),pos=3,cex=.65) }
p<-do.call(rbind,summaryrows);barplot(rbind(p$retained_main18,p$added_calls),names.arg=c('Main',sub('_S.*','',LS)),col=c('#0072b2','#e69f00'),las=1,ylim=c(0,36),ylab='SNP calls',main='Complete call sets');legend('topright',c('Among main 18','Additional in control'),fill=c('#0072b2','#e69f00'),bty='n',cex=.65)
dev.off()
png(file.path(out,'existing_QQ_scree_loading_audit.png'),width=1800,height=1100,res=150)
par(mfrow=c(2,3),mar=c(4,4,3,1));plot(1:20,full20$d^2/full20$d[1]^2,type='b',xlab='PC',ylab='Eigenvalue / PC1',main='Existing native scree')
for(k in 1:2)plot(meta$POS,main$loadings[,k]^2,pch=19,cex=.4,col=as.integer(factor(meta$CHROM)),xlab='Position within chromosome/scaffold',ylab='Squared loading',main=paste('Main PC',k,'(all chromosomes)'))
for(s in c('main_K2_LD02','K1_LD02','MAC3_K2_LD02')){ q<-qqrows[[s]];plot(q$expected,q$observed,pch=19,cex=.45,xlab='Expected -log10(p)',ylab='Observed -log10(p)',main=s);abline(0,1,col='red') };dev.off()
jsonlite::write_json(commands,file.path(out,'PLINK_commands.json'),pretty=TRUE)
stopifnot(identical(before,setNames(vapply(tracked,sha,''),tracked)))
cat('Completed exactly four controls. All tracked inputs unchanged.\n');sink()
jsonlite::write_json(list(status='complete',started_UTC=format(started,tz='UTC',usetz=TRUE),finished_UTC=format(Sys.time(),tz='UTC',usetz=TRUE),
 seconds=as.numeric(difftime(Sys.time(),started,units='secs')),input_sha256=as.list(before),inputs_unchanged=TRUE,
 output_sha256=as.list(setNames(vapply(list.files(out,full.names=TRUE,recursive=TRUE),sha,''),list.files(out,recursive=TRUE)))),
 file.path(out,'provenance.json'),pretty=TRUE,auto_unbox=TRUE)
