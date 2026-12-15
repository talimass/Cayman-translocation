# Porites astreoides: pooled GO and biomineralization sensitivity to genet blocking
# Run AFTER Porites_genet_sensitivity.R; no differential expression refitting.
# Compares unblocked limma-voom with genet-blocked limma-voom.
# Output is separate from the previous GO_biomin directory.
library(tidyverse)
library(clusterProfiler)
library(ontologyIndex)

base_dir <- path.expand('~/haifa/cayman/rna/mapping/github')
results_dir <- file.path(base_dir, 'rin', 'genet_sensitivity')
out_dir <- file.path(results_dir, 'functional_model_comparison_pooled')
export_dir <- file.path(out_dir, 'clusterProfiler')
old_go_dir <- file.path(base_dir, 'rin', 'GO.new')
biomin_dir <- file.path(base_dir, '..', '..', 'biomin')
term2gene_file <- file.path(old_go_dir, 'term2gene_GO.tsv')
term2name_file <- file.path(old_go_dir, 'term2name_GO.tsv')
annotation_file <- file.path(base_dir, '..', 'Past_annot.csv')
obo_file <- file.path(base_dir, 'go.obo')
biomin_file <- file.path(biomin_dir, 'past.biomin.genes.txt')
alpha <- 0.05
lfc_cut <- 1
require_qvalue <- FALSE # same as existing GO_biomin_genet_limma.R
models <- c('limma','genet')
contrasts <- c('SvD','SSvDD','SvSS','DvDD','SSvSD','SSvDS','DSvDD','SDvDD')
directions <- 'ALL'
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
for (m in models) dir.create(file.path(export_dir,m), recursive=TRUE, showWarnings=FALSE)

# 1. Read existing full differential expression results.
read_de <- function(model, cn) {
  f <- file.path(results_dir,paste0(model,'.',cn,'.all.csv'))
  if (!file.exists(f)) stop('Missing input: ', f)
  x <- read_csv(f,show_col_types=FALSE,col_types=cols(gene=col_character()))
  stopifnot(all(c('gene','log2FoldChange','padj') %in% names(x)),
            !anyNA(x$gene), !anyDuplicated(x$gene), all(nzchar(x$gene)),
            is.numeric(x$log2FoldChange),is.numeric(x$padj))
  x
}
results <- setNames(lapply(models,function(m)
  setNames(lapply(contrasts,function(cn) read_de(m,cn)),contrasts)),models)
background_genes <- results[['limma']][[1]]$gene
for (m in models) for (cn in contrasts) {
  x <- results[[m]][[cn]]
  stopifnot(setequal(x$gene,background_genes))
  if (any(!is.finite(x$padj) | !is.finite(x$log2FoldChange)))
    stop('Non-finite FDR or LFC in ',m,' ',cn,
         ': check tested gene universe before comparing.')
}
if (length(background_genes)!=31989) warning('Gene universe differs from original 31989.')
write_csv(tibble(gene=background_genes),file.path(out_dir,'background_genes.csv'))
is_deg <- function(x) !is.na(x$padj) & x$padj < alpha & is.finite(x$log2FoldChange)
deg <- lapply(results,function(z) lapply(z,function(x) x[is_deg(x),]))
go_deg <- lapply(deg,function(z) lapply(z,function(x)
  dplyr::filter(x,abs(log2FoldChange)>lfc_cut)))

# 2. Identical GO annotations for both models (original annotation logic).
if (file.exists(term2gene_file) && file.exists(term2name_file)) {
  term2gene <- read_tsv(term2gene_file, show_col_types=FALSE, col_types=cols(.default=col_character())) %>%
    dplyr::select(term,gene) %>% distinct()
  term2name <- read_tsv(term2name_file, show_col_types=FALSE, col_types=cols(.default=col_character())) %>%
    dplyr::select(term,name) %>% distinct()
} else {
  stopifnot(file.exists(annotation_file), file.exists(obo_file))
  term2gene <- read.csv(annotation_file, header=TRUE, sep=',') %>%
    dplyr::select(GO_IDs, SeqName) %>%
    dplyr::filter(!is.na(GO_IDs), !GO_IDs %in% c('NA;NA',';;','')) %>%
    separate_rows(GO_IDs, sep=';') %>%
    transmute(term=str_trim(str_remove_all(GO_IDs,'"')), gene=as.character(SeqName)) %>%
    dplyr::filter(str_detect(term,'^GO:[0-9]+$'), !is.na(gene), nzchar(gene)) %>% distinct()
  ontology <- get_ontology(file=obo_file, propagate_relationships='is_a',
                           extract_tags='everything', merge_equivalent_terms=TRUE)
  term2name <- term2gene %>% transmute(term, name=unname(ontology$name[term])) %>%
    distinct() %>% drop_na() %>% dplyr::filter(!grepl('obsolete',name))
}
term2gene <- term2gene %>% dplyr::filter(!is.na(term), !is.na(gene), term %in% term2name$term) %>% distinct()
term2name <- term2name %>% dplyr::filter(!is.na(term), !is.na(name), !grepl('obsolete',name)) %>% distinct()
term2gene <- term2gene %>% dplyr::filter(term %in% term2name$term)
stopifnot(nrow(term2gene)>0, !anyDuplicated(term2name$term),
          length(intersect(background_genes,term2gene$gene))>0)
write_tsv(term2gene, file.path(out_dir,'term2gene_GO.tsv'))
write_tsv(term2name, file.path(out_dir,'term2name_GO.tsv'))
message('GO-annotated background: ', length(intersect(background_genes,term2gene$gene)))


# 3. Identical biomineralization gene list.
stopifnot(file.exists(biomin_file))
bio_genes <- unique(as.character(read.table(biomin_file,header=FALSE,
                             stringsAsFactors=FALSE,fill=TRUE,comment.char='')[,1]))
bio_genes <- intersect(bio_genes,background_genes)
stopifnot(length(bio_genes)>0)
write_csv(tibble(gene=bio_genes),file.path(out_dir,'biomin_tested_genes.csv'))

# 4. Pooled ORA: all significant DEGs with |log2FC| > 1, irrespective of sign.
# No directional minimum-list-size rule is applied to pooled ORA.
# Export native clusterProfiler filtered tables, raw tables and the exact FDR-only
# subset used for comparison (unless require_qvalue is explicitly enabled).
empty_go <- tibble(ID=character(),Description=character(),GeneRatio=character(),
                   BgRatio=character(),pvalue=numeric(),p.adjust=numeric(),
                   qvalue=numeric(),geneID=character(),Count=integer())
run_go <- function(m,cn,d) {
  stopifnot(d=='ALL')
  ids <- unique(go_deg[[m]][[cn]]$gene)
  n_annotated <- length(intersect(ids,term2gene$gene))
  raw <- empty_go
  standard <- empty_go
  e <- NULL
  status <- 'tested'
  if (!length(ids)) {
    status <- 'no_DEGs'
  } else if (!n_annotated) {
    status <- 'no_GO_annotation'
  } else {
    e <- clusterProfiler::enricher(ids,TERM2GENE=term2gene,TERM2NAME=term2name,
                       pvalueCutoff=0.05,universe=background_genes,
                       pAdjustMethod='fdr',qvalueCutoff=0.2)
    if (!is.null(e) && nrow(e@result)>0) {
      raw <- as_tibble(e@result)
      standard <- as_tibble(as.data.frame(e))
    } else status <- 'no_testable_terms'
  }
  sig <- dplyr::filter(raw,!is.na(p.adjust),p.adjust<alpha)
  if (require_qvalue) sig <- dplyr::filter(sig,!is.na(qvalue),qvalue<=0.2)
  stub <- file.path(export_dir,m,paste0('enrichment_results.',cn,'.ALL.lfc1'))
  write_csv(raw,paste0(stub,'.csv'))
  write_csv(sig,paste0(stub,'.significant.csv'))
  write_csv(standard,paste0(stub,'.clusterProfiler.csv'))
  saveRDS(e,paste0(stub,'.RDS'))
  list(sig=mutate(sig,model=m,contrast=cn,direction=d),
       info=tibble(model=m,contrast=cn,direction=d,n_DEGs=length(ids),
                   n_annotated=n_annotated,n_tested_terms=nrow(raw),
                   n_significant_terms=nrow(sig),status=status))
}
ora <- list()
for (m in models) for (cn in contrasts) for (d in directions) {
  message('ORA: ',m,' ',cn,' ',d)
  ora[[paste(m,cn,d,sep='.')]] <- run_go(m,cn,d)
}
go_sig <- bind_rows(lapply(ora,`[[`,'sig'))
go_info <- bind_rows(lapply(ora,`[[`,'info'))
write_csv(go_sig,file.path(out_dir,'GO_significant_both_models.csv'))
write_csv(go_info,file.path(out_dir,'GO_ORA_status.csv'))

# 5. Compare discovery sets.
pct <- function(a,b) if (b==0) NA_real_ else 100*a/b
safe_spearman <- function(a,b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok)<3 || length(unique(a[ok]))<2 || length(unique(b[ok]))<2)
    return(NA_real_)
  cor(a[ok],b[ok],method='spearman')
}
compare_sets <- function(a,b) {
  a <- unique(a); b <- unique(b)
  shared <- length(intersect(a,b))
  tibble(n_limma=length(a),n_genet=length(b),n_shared=shared,
         only_limma=length(setdiff(a,b)),only_genet=length(setdiff(b,a)),
         retained_pct=pct(shared,length(a)),jaccard_pct=pct(shared,length(union(a,b))))
}

# Gene-level comparison. Correlations include non-significant genes too,
# so they do not depend entirely on an arbitrary significance threshold.
compare_genes <- function(cn,biomin=FALSE) {
  a <- results[['limma']][[cn]]
  b <- results[['genet']][[cn]]
  if (biomin) a <- dplyr::filter(a,gene %in% bio_genes)
  b <- b[match(a$gene,b$gene),]
  stopifnot(identical(a$gene,b$gene))
  da <- is_deg(a); db <- is_deg(b)
  both <- da & db
  same <- sign(a$log2FoldChange)==sign(b$log2FoldChange)
  detail <- tibble(contrast=cn,gene=a$gene,
                   LFC_limma=a$log2FoldChange,LFC_genet=b$log2FoldChange,
                   FDR_limma=a$padj,FDR_genet=b$padj,
                   significant_limma=da,significant_genet=db,
                   same_direction=same,
                   status=case_when(both~'Shared',da~'Limma only',
                                    db~'Genet only',TRUE~'Neither'))
  summary <- bind_cols(tibble(contrast=cn),
           compare_sets(a$gene[da],b$gene[db]),
           tibble(n_tested=nrow(a),shared_same_direction=sum(both & same),
                  shared_same_direction_pct=pct(sum(both & same),sum(both)),
                  limma_DE_same_direction_pct=pct(sum(da & same),sum(da)),
                  spearman_all_LFC=safe_spearman(a$log2FoldChange,b$log2FoldChange),
                  spearman_limma_DE_LFC=safe_spearman(a$log2FoldChange[da],b$log2FoldChange[da]),
                  median_abs_LFC_change_limma_DE=if (any(da))
                    median(abs(a$log2FoldChange[da]-b$log2FoldChange[da])) else NA_real_))
  list(summary=summary,detail=detail)
}
all_comps <- lapply(contrasts,compare_genes)
bio_comps <- lapply(contrasts,compare_genes,biomin=TRUE)
deg_summary <- bind_rows(lapply(all_comps,`[[`,'summary'))
bio_summary <- bind_rows(lapply(bio_comps,`[[`,'summary'))
bio_detail <- bind_rows(lapply(bio_comps,`[[`,'detail'))
write_csv(deg_summary,file.path(out_dir,'DEG_comparison.csv'))
write_csv(bio_summary,file.path(out_dir,'biomin_comparison.csv'))
write_csv(bio_detail,file.path(out_dir,'biomin_gene_details.csv'))

# GO term identity is GO ID, not description; pooled enrichment has no direction.
get_go <- function(m,cn,d) {
  z <- dplyr::filter(go_sig,model==m,contrast==cn)
  dplyr::filter(z,direction==d)
}
go_comps <- list(); go_details <- list()
for (cn in contrasts) for (d in directions) {
  a <- get_go('limma',cn,d)
  b <- get_go('genet',cn,d)
  keys <- function(x) paste(x$ID,x$direction,sep=':')
  # paste(character(0),character(0)) behavior is guarded for empty results.
  ka <- if (nrow(a)) keys(a) else character()
  kb <- if (nrow(b)) keys(b) else character()
  name <- paste(cn,d,sep='.')
  go_comps[[name]] <- bind_cols(tibble(contrast=cn,direction=d),
                  compare_sets(ka,kb))
  go_details[[name]] <- full_join(
    dplyr::select(a,ID,Description,direction,p.adjust,Count,geneID),
    dplyr::select(b,ID,Description,direction,p.adjust,Count,geneID),
    by=c('ID','Description','direction'),suffix=c('_limma','_genet')) %>%
    mutate(contrast=cn,comparison_direction=d,
      status=case_when(!is.na(p.adjust_limma)&!is.na(p.adjust_genet)~'Shared',
                       !is.na(p.adjust_limma)~'Limma only',TRUE~'Genet only'))
}
go_summary <- bind_rows(go_comps)
# Explicitly attach skip/no-test status for pooled enrichment.
go_status <- go_info %>% dplyr::select(model,contrast,direction,status) %>%
  pivot_wider(names_from=model,values_from=status,names_prefix='status_')
go_summary <- left_join(go_summary,go_status,by=c('contrast','direction'))
write_csv(go_summary,file.path(out_dir,'GO_comparison.csv'))
write_csv(bind_rows(go_details),file.path(out_dir,'GO_term_details.csv'))

# 6. One compact supplementary summary: eight manuscript contrasts.
# ALL counts pooled GO IDs once per contrast.
compact <- function(x,prefix) {
  x %>% dplyr::select(contrast,n_limma,n_genet,n_shared,retained_pct,jaccard_pct) %>%
    rename_with(~paste0(prefix,'_',.x),-contrast)
}
manuscript <- compact(deg_summary,'DEG') %>%
  left_join(compact(bio_summary,'biomin'),by='contrast') %>%
  left_join(compact(dplyr::filter(go_summary,direction=='ALL'),'GO'),by='contrast') %>%
  left_join(dplyr::select(dplyr::filter(go_summary,direction=='ALL'),contrast,status_limma,status_genet),by='contrast') %>%
  left_join(dplyr::select(bio_summary,contrast,
                         biomin_shared_same_direction_pct=shared_same_direction_pct,
                         biomin_spearman_all_LFC=spearman_all_LFC),by='contrast') %>%
  left_join(dplyr::select(deg_summary,contrast,
                         DEG_shared_same_direction_pct=shared_same_direction_pct,
                         DEG_spearman_all_LFC=spearman_all_LFC),by='contrast')
write_csv(manuscript,file.path(out_dir,'supplementary_summary.csv'))

# Across-contrast totals count discoveries in each contrast separately.
# These are NOT counts of globally unique genes or GO terms.
total_summary <- bind_rows(
  mutate(deg_summary,analysis='All DEGs'),
  mutate(bio_summary,analysis='Biomineralization genes'),
  mutate(dplyr::filter(go_summary,direction=='ALL'),analysis='Pooled GO terms')) %>%
  group_by(analysis) %>%
  summarise(across(c(n_limma,n_genet,n_shared,only_limma,only_genet),sum),
            retained_pct=pct(n_shared,n_limma),
            jaccard_pct=pct(n_shared,n_limma+n_genet-n_shared),.groups='drop')
write_csv(total_summary,file.path(out_dir,'across_contrast_totals.csv'))

# 7. Optional supplementary figure: overlap and total numbers in each model.
# Separate bars for models, stacked by shared vs model-specific discoveries.
plot_df <- bind_rows(
  mutate(bio_summary,analysis='Biomineralization genes'),
  mutate(dplyr::filter(go_summary,direction=='ALL'),analysis='Pooled GO terms')) %>%
  dplyr::select(contrast,analysis,n_shared,only_limma,only_genet) %>%
  pivot_longer(c(only_limma,only_genet),names_to='model',values_to='unique') %>%
  rename(shared=n_shared) %>%
  pivot_longer(c(shared,unique),names_to='membership',values_to='count') %>%
  mutate(model=factor(model,levels=c('only_limma','only_genet'),labels=c('Limma','Limma + genet')),
         contrast=factor(contrast,levels=contrasts),
         analysis=factor(analysis,levels=c('Biomineralization genes','Pooled GO terms')),
         membership=factor(membership,levels=c('unique','shared'),labels=c('Model-specific','Shared')),
         bar=interaction(model,contrast,sep='.',lex.order=FALSE))
# Position two adjacent stacked bars per contrast with numeric x positions.
plot_df <- mutate(plot_df,x=as.numeric(contrast)+if_else(model=='Limma',-0.19,0.19),
                  fill_key=if_else(membership=='Shared','Shared',as.character(model)))
p <- ggplot(plot_df,aes(x=x,y=count,fill=fill_key)) +
  geom_col(width=.34,position='stack',colour='grey30',linewidth=.15) +
  facet_wrap(~analysis,ncol=1,scales='free_y') +
  scale_x_continuous(breaks=seq_along(contrasts),labels=contrasts) +
  scale_fill_manual(values=c('Shared'='grey65','Limma'='#E69F00','Limma + genet'='#0072B2'),
                    breaks=c('Shared','Limma','Limma + genet'),
                    labels=c('Shared','Limma only','Limma + genet only')) +
  labs(x=NULL,y='Number of discoveries',fill=NULL,
       caption='Left bar: unblocked limma. Right bar: genet-blocked limma. GO counts are pooled term-contrast associations.') +
  theme_bw() + theme(legend.position='top',panel.grid.major.x=element_blank(),
                     panel.grid.minor=element_blank())
ggsave(file.path(out_dir,'functional_overlap.pdf'),p,width=10,height=6)
ggsave(file.path(out_dir,'functional_overlap.png'),p,width=10,height=6,dpi=300)

print(manuscript,width=Inf)
print(total_summary,width=Inf)
writeLines(capture.output(sessionInfo()),file.path(out_dir,'sessionInfo.txt'))
message('Done: ',out_dir)
