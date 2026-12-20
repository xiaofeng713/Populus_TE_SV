# 图22与Figure1审阅拼版：不重新读取基因组、不重算TE注释。
source('A:/Populus_TE/10_Scripts/TE/candidate_common.R')
selected<-commandArgs(TRUE)
if(!'--assemble-only' %in% selected){
 w<-read_candidate('11_13_16_windows.tsv');z<-w[w$eligible==1,]
 meta<-read_part1('genome_summary.tsv');meta<-meta[meta$analysis_role=='INGROUP',]
 z$species_group<-meta$species_group[match(z$unit_id,meta$unit_id)]
 stopifnot(length(unique(z$unit_id))==27,length(unique(z$species_group))==19,!anyNA(z$species_group),all(is.finite(z$TE_pct)),all(is.finite(z$gene_pct)))
 rho<-cor(z$TE_pct,z$gene_pct,method='spearman')
 within<-do.call(rbind,lapply(tree_order_top,function(u){d<-z[z$unit_id==u,];data.frame(unit_id=u,n_windows=nrow(d),rho=cor(d$TE_pct,d$gene_pct,method='spearman'))}))
 # 先绘全部点，不抽样；相关文字置于空出的上边缘，不覆盖点云。
 p<-ggplot(z,aes(gene_pct,TE_pct))+geom_point(colour=accent_red,size=.45,alpha=.17,shape=16)+
  scale_x_continuous(limits=c(0,ceiling(max(z$gene_pct)/10)*10),breaks=seq(0,100,10),expand=c(0,0))+
  scale_y_continuous(limits=c(0,114),breaks=seq(0,100,25),expand=c(0,0))+
  annotate('text',x=1,y=109,label=sprintf('Spearman rho = %.3f    n = %s windows',rho,format(nrow(z),big.mark=',')),hjust=0,family='Arial',size=8/2.845)+
  labs(x='Gene-body coverage (%)',y='TE + unknown coverage (%)')+theme_candidate()
 save_candidate(p,'22_TE_gene_density_scatter',183,135)
 write.table(z,file.path(data_dir,'22_all_window_scatter.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 write.table(within,file.path(data_dir,'22_within_assembly_correlations.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 write.table(data.frame(n_assemblies=27,n_species_groups=19,n_windows=nrow(z),spearman_rho=rho),file.path(data_dir,'22_pooled_correlation.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 writeLines(enc2utf8(c('# 22 全部杨属材料的TE密度与基因密度散点图','',
 '输入11_13_16_windows.tsv；取完整1Mb且ACGT>=0.5Mb的窗口，与图12/13完全相同。每点为一个真实窗口，不抽样，不含柳树。横纵轴分别为gene-body并集、TE加Unclassified并集占该窗口ACGT的百分比。',
 sprintf('纳入27套组装、19个物种组、%d个窗口。全部窗口合并的描述性Spearman rho=%.6f；逐材料rho范围%.6f至%.6f。',nrow(z),rho,min(within$rho),max(within$rho)),
 '合并rho同时包含材料内和材料间差异，并按窗口数赋权，不是物种等权相关。窗口相邻且材料亲缘相关，因此不报告将窗口视为独立生物学重复的P值或置信区间。逐材料相关结果单独保留。',
 '用途：展示全体材料局部TE覆盖与基因覆盖的总体空间共变，作为后续事件分析的背景，不据此推断因果。',
 '复现：candidate22_and_assemble.R；源数据22_all_window_scatter.tsv、22_pooled_correlation.tsv、22_within_assembly_correlations.tsv。')),
 file.path(report_dir,'22_TE_gene_density_scatter.md'),useBytes=TRUE)
}
if('--scatter-only' %in% selected)quit(save='no',status=0)
# 所有面板重新以原生ggplot对象布局，避免对PNG进行压扁、拉伸或文字栅格化。
names<-c('01_species_topology','03_relative_composition','05_top12_model_heatmap','17_RepeatMasker_divergence','12_window_density','15_gene_regions','22_TE_gene_density_scatter')
plots<-lapply(names,function(n)readRDS(file.path(out,'plot_objects',paste0(n,'.rds'))))
names(plots)<-LETTERS[1:7]
# 设定审阅尺寸而非最终期刊尺寸，保留全部原生文字和数据。
fig<-plots$A+plots$B+plots$C+plots$D+plots$E+plots$F+plots$G+
 plot_layout(design='AABBCC\nDDDDEE\nFFGGGG',widths=rep(1,6),heights=c(1.1,1,1))+
 plot_annotation(tag_levels='A')&theme(plot.tag=element_text(size=12,face='bold',family='Arial'),plot.tag.position='topleft')
assembly_dir<-file.path(out,'Figure1_assembly');dir.create(assembly_dir,showWarnings=FALSE)
width<-390;height<-410;stem<-'Figure1_A-G_review'
audit_candidate_layout(fig,stem,width,height)
prefix<-file.path(assembly_dir,stem)
svglite::svglite(paste0(prefix,'.svg'),width=width/25.4,height=height/25.4,bg='white');print(fig);dev.off()
grDevices::cairo_pdf(paste0(prefix,'.pdf'),width=width/25.4,height=height/25.4,family='Arial');print(fig);dev.off()
ragg::agg_png(paste0(prefix,'.png'),width=width,height=height,units='mm',res=180,background='white');print(fig);dev.off()
audit_rendered_text(paste0(prefix,'.pdf'),stem);audit_collisions_cairo(paste0(prefix,'.pdf'),stem)
saveRDS(fig,file.path(out,'plot_objects',paste0(stem,'.rds')))
write.table(data.frame(panel=LETTERS[1:7],candidate=names),file.path(assembly_dir,'panel_mapping.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
