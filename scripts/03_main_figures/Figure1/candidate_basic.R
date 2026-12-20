#!/usr/bin/env Rscript
# 独立候选图01/02/03/05/06/07/09/10；R绘制，真实数据，不启动EDTA。
# 图契约：描述组装间组成、模型覆盖与检出广度，非拷贝数、TIP或群体结构。
# 单图量化视图；Arial>=6pt，PDF/SVG编辑文字，300dpi PNG。
Sys.setlocale('LC_CTYPE','English_United States.utf8')
suppressPackageStartupMessages({library(ggplot2);library(grid)})
root <- 'A:/Populus_TE'
out <- file.path(root,'09_Analysis_Results/Part1_Candidate_Gallery')
figure_dir <- file.path(out,'figures');qa_dir <- file.path(out,'qa')
report_dir <- file.path(out,'reports');data_out <- file.path(out,'source_data')
for(d in c(figure_dir,qa_dir,report_dir,data_out)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
skill_dir <- 'C:/Users/xiaoy/.codex/skills/nature-figure';python_qa <- 'E:/forge/python.exe'
# 仅复用既有导出与字符级Cairo兼容检查函数，不执行旧脚本或修改工具阈值。
old <- parse(file.path(root,'10_Scripts/TE/part1_plot.R'))
for(e in old) if(is.call(e) && identical(e[[1]],as.name('<-')) && as.character(e[[2]])[1] %in% c('run_qa','audit_rendered_text','audit_collisions_cairo','save_panel')) eval(e)
if(file.exists(file.path(root,'10_Scripts/TE/candidate_common.R'))) source(file.path(root,'10_Scripts/TE/candidate_common.R'))
save_panel <- function(plot,filename,width_mm=183,height_mm=125) {
 if(filename=='05_top12_model_heatmap')audit_candidate_layout(plot,filename,width_mm,height_mm)
 prefix<-file.path(figure_dir,filename)
 dir.create(file.path(out,'plot_objects'),showWarnings=FALSE)
 saveRDS(plot,file.path(out,'plot_objects',paste0(filename,'.rds')))
 svglite::svglite(paste0(prefix,'.svg'),width=width_mm/25.4,height=height_mm/25.4,bg='white');print(plot);dev.off()
 grDevices::cairo_pdf(paste0(prefix,'.pdf'),width=width_mm/25.4,height=height_mm/25.4,family='Arial',bg='white');print(plot);dev.off()
 ragg::agg_png(paste0(prefix,'.png'),width=width_mm,height=height_mm,units='mm',res=300,background='white');print(plot);dev.off()
 audit_rendered_text(paste0(prefix,'.pdf'),filename);audit_collisions_cairo(paste0(prefix,'.pdf'),filename)
}
# 固定项目映射；若公共配置存在则核对而非逐图改色。
te_palette <- c(Gypsy='#DD3125',Copia='#F88302','Other LTR'='#564D86',Helitron='#07B292',TIR='#56B2C7',LINE='#E48D86',SINE='#96D7B9',Unclassified='#CCCCCC','Class overlap'='#FBBF80','Non-TE / unannotated'='#FFFFFF')
te_levels <- names(te_palette);coverage_colours <- c('#FFFFFF','#E48D86','#DD3125')
theme_set(theme_classic(base_size=8,base_family='Arial')+theme(axis.text=element_text(size=7,colour='#222222'),axis.title=element_text(size=8),legend.text=element_text(size=7),legend.title=element_text(size=7),axis.line=element_line(linewidth=.25),axis.ticks=element_line(linewidth=.25),plot.margin=margin(5,5,5,5),legend.position='bottom'))
read_src <- function(f) read.delim(file.path(root,'09_Analysis_Results/Part1_TE_Landscape/source_data',f),stringsAsFactors=FALSE,check.names=FALSE)
gs_all <- read_src('genome_summary.tsv');gs <- subset(gs_all,unit_id!='OUT_Spur')
stopifnot(nrow(gs)==27,!anyDuplicated(gs$unit_id))
co <- subset(read_src('composition.tsv'),unit_id %in% gs$unit_id)
cv <- subset(read_src('model_coverage.tsv'),library=='Populus' & unit_id %in% gs$unit_id)
meta_all <- subset(read_src('model_metadata.tsv'),library=='Populus')
meta <- subset(meta_all,category!='Excluded repeat')
stopifnot(nrow(meta_all)-nrow(meta)==20,all(cv$model_id %in% meta$model_id))
rank <- read_src('model_ranking.tsv');rank <- rank[order(rank$rank),]
meta$display_name <- model_display(meta$model_id)
stopifnot(!anyDuplicated(meta$model_id),!anyDuplicated(meta$display_name),all(is.finite(cv$bp_per_Mb)),all(cv$bp_per_Mb>=0))
tree <- ape::read.tree(file.path(root,'05_Orthology/OrthoFinder/Results_Oct20/Species_Tree/SpeciesTree_rooted.txt'))
units <- tree$tip.label[tree$tip.label!='OUT_Spur']
short <- function(x) gsub('^HR9_','',gsub('^SP19_','',x))
write_tsv <- function(x,f) write.table(x,file.path(data_out,paste0(f,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
report <- function(id,title,question,methods,result,boundary,legend) {
 lines <- c(paste0('# ',id,' ',title),'', '## 科学问题','',question,'','## 数据与方法','',methods,if(substr(id,1,2)%in%c('05','06','07','09')) '模型全集范围：共同库元数据6365条中20条为Excluded repeat（非TE重复），不纳入TE模型统计；保留6345个TE/Unclassified模型。原始源表未修改。' else '', '','## 结果解读','',result,'','## 证据边界','',boundary,'','## 中文图注','',legend,'','## 输出与质量检查','',paste0('同编号PDF/SVG为矢量图，PNG为300 dpi预览；source_data保存图源数据。所有图由R生成；独立单图的跨面板对齐不适用。Cairo文本矩阵校正后的实际字体检查和字符连续段碰撞检查见qa目录；原始工具报告同时保留。最终目视检查由交付记录列明，不以自动通过代替。'))
 writeLines(enc2utf8(lines),file.path(report_dir,paste0(id,'.md')),useBytes=TRUE)
}
selected <- commandArgs(trailingOnly=TRUE);dofig <- function(id) !length(selected)||id %in% selected
if(any(vapply(c('05','06','07'),dofig,logical(1)))) write_tsv(meta,'05_06_07_model_name_mapping')

if(dofig('01')) {
 # 复用实际拓扑，所有枝长只表达层级，不作时间或距离解释。
 nt <- length(tree$tip.label);ch <- split(tree$edge[,2],tree$edge[,1]);rn <- setdiff(tree$edge[,1],tree$edge[,2])[1]
 h <- y <- rep(NA_real_,nt+tree$Nnode);h[1:nt]<-0;y[1:nt]<-1:nt
 walk <- function(n) {if(n<=nt)return();k<-ch[[as.character(n)]];for(z in k)walk(z);h[n]<<-max(h[k])+1;y[n]<<-mean(range(y[k]))};walk(rn);x<-max(h)-h
 seg<-do.call(rbind,lapply(names(ch),function(n){n<-as.integer(n);k<-ch[[as.character(n)]];rbind(data.frame(x=x[n],xend=x[k],y=y[k],yend=y[k]),data.frame(x=x[n],xend=x[n],y=min(y[k]),yend=max(y[k])))}))
 ti<-gs_all[match(tree$tip.label,gs_all$unit_id),];ti$y<-1:nt
 sp<-sub('Populus ','P. ',sub('Salix ','S. ',ti$scientific_name))
 ti$lab<-sprintf("italic('%s')~'%s'",sp,short(ti$unit_id))
 for(i in grep(' var. ',sp,fixed=TRUE)){z<-strsplit(sp[i],' var. ',fixed=TRUE)[[1]];ti$lab[i]<-sprintf("italic('%s')~'var.'~italic('%s')~'%s'",z[1],z[2],short(ti$unit_id[i]))}
 # 同物种多组装只圈标签，不合并或改动节点；仅接受原顺序连续的组。
 group_rows<-split(seq_len(nt),ti$species_group)
 group_rows<-group_rows[lengths(group_rows)>1]
 stopifnot(all(vapply(group_rows,function(i)all(diff(sort(ti$y[i]))==1),logical(1))))
 group_boxes<-do.call(rbind,lapply(names(group_rows),function(g){i<-group_rows[[g]];data.frame(species_group=g,n=length(i),ymin=min(ti$y[i])-.49,ymax=max(ti$y[i])+.49,xmin=max(x)+.25,xmax=max(x)+9,unit_ids=paste(ti$unit_id[i],collapse=';'))}))
 # 传统派级分类仅用于注释，不把非单系的派强制旋转成一支。
 section_map<-c(Peup='Turanga',Ppru='Turanga',Pili='Turanga',Palb='Populus',Ppyr='Populus',Ptre='Populus',Pdav='Populus',Prot='Populus',Pqio='Populus',Pade='Populus',Pdel='Aigeiros',Pnig='Aigeiros',Pkor='Tacamahaca',Pyun='Tacamahaca',Psze='Tacamahaca',Pwua='Tacamahaca',Ptri='Tacamahaca',Psim='Tacamahaca',Ppse='Leucoides',Plas='Leucoides',Spur='Outgroup')
 section_colours<-c(Populus='#DD3125',Tacamahaca='#F88302',Aigeiros='#E48D86',Leucoides='#07B292',Turanga='#564D86',Outgroup='#CCCCCC')
 ti$section<-unname(section_map[ti$assembly_code]);stopifnot(!anyNA(ti$section))
 ti$label_x<-max(x)+.5;ti$section_x<-max(x)+9.6
 # 每行浅色渐变从树区延伸至标签，派名由右侧色条及图例编码；不表示演化时间。
 bands<-do.call(rbind,lapply(seq_len(nt),function(i){xx<-seq(0,max(x)+9,length.out=61);rgb<-col2rgb(section_colours[ti$section[i]])[,1]/255;cols<-vapply(seq(.04,.22,length.out=60),function(a)grDevices::rgb((1-a)+a*rgb[1],(1-a)+a*rgb[2],(1-a)+a*rgb[3]),character(1));data.frame(xmin=head(xx,-1),xmax=tail(xx,-1),ymin=ti$y[i]-.5,ymax=ti$y[i]+.5,fill=cols)}))
 p<-ggplot()+geom_rect(data=bands,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),fill=bands$fill,colour=NA)+geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend),linewidth=.3,colour='#444444')
 for(i in seq_len(nrow(group_boxes))) {
  b<-group_boxes[i,]
  p<-p+annotation_custom(grid::roundrectGrob(r=unit(1.2,'mm'),gp=gpar(fill=NA,col='#888888',lwd=.4)),xmin=b$xmin,xmax=b$xmax,ymin=b$ymin,ymax=b$ymax)
 }
 p<-p+geom_tile(data=ti,aes(x=section_x,y=y,fill=section),width=.35,height=.8)+scale_fill_manual(values=section_colours,name='Section',breaks=names(section_colours))+geom_text(data=ti,aes(x=label_x,y=y,label=lab),parse=TRUE,hjust=0,size=7/2.845,family='Arial')+scale_y_continuous(limits=c(.3,28.7),expand=c(0,0))+scale_x_continuous(limits=c(-.3,max(x)+10.3),expand=c(0,0))+theme_void(base_family='Arial')+theme(legend.position='bottom',legend.text=element_text(size=7),legend.title=element_text(size=7),plot.margin=margin(8,6,6,6))+guides(fill=guide_legend(nrow=2,byrow=TRUE))
 save_panel(p,'01_species_topology',160,150);write_tsv(ti,'01_tip_metadata');ape::write.tree(tree,file=file.path(data_out,'01_original_rooted_tree.nwk'))
 write_tsv(group_boxes,'01_species_label_groups')
 write_tsv(ti[,c('unit_id','scientific_name','section','y')],'01_sections')
 report('01_species_topology','物种系统关系拓扑','为杨属TE比较提供已有系统发育背景。','输入为已有的28端点有根树；27个杨属组装/单倍型及1个柳树外群。保留原始拓扑及子节点顺序，不重新推断树。同物种的多个组装标签位于共享浅橙圆角块中；填充FBBF80、透明度0.28、橙色细边框。组块仅覆盖标签区域，不覆盖枝条。原顺序中全部5组均连续，因此无需旋转树。','显示的是原有分支关系。Pnig两份、Plas三份、Ptri三份、Peup三份分别同框；Palb与Ppyr按species_group同属P. alba而同框，同时完整保留var. pyramidalis标签。图中保留柳树；本候选组其他图的全部统计均剔除柳树。','绘制为cladogram，水平长度无进化距离/时间含义；不展示支持度。圆角块仅为标签分组，不表示新增节点或合并叶节点，所有独立枝条和28个标签均保留。不能据此推断TE导致分化。','图01 | 杨属分析单元的系统关系。黑灰线表示既有拓扑，端点为组装或单倍型；柳树保留为外群。浅橙圆角块标识同物种的多个组装标签，其中P. alba与P. alba var. pyramidalis按统一物种分组同框；不合并节点。未展示枝长和节点支持度，不作新统计检验。')
}

# 本轮说明在原报告后即时更新；不把旧版浅橙物种块描述当成新派级配色。
if(dofig('01'))writeLines(enc2utf8(c('# 01 物种树与派级分类','',
 '输入：既有28端点有根树，27个杨属材料和1个柳树外群。保留全部拓扑、端点顺序；枝长仅表示层级，不表示时间。',
 '派级标签按传统分类：Populus、Tacamahaca、Aigeiros、Leucoides、Turanga；柳树为Outgroup。每行由白色至该派浅色渐变，右侧颜色条及图例明确类别。渐变深浅不编码数量或时间。',
 '同物种多个组装标签仍保留细灰圆角边框；没有合并叶节点。传统派在本树中可能非单系，按实际叶节点着色，不旋转树来制造单系。',
 '分类及争议来源见Figure1_修改规格_20261106.md；Ppse与Pwua暂沿用传统Leucoides/Tacamahaca分类，不改变已固定材料集合。',
 '源数据01_sections.tsv与01_tip_metadata.tsv；绘图candidate_basic.R；图中物种顺序为其余图的唯一排序依据。')),
 file.path(report_dir,'01_species_topology.md'),useBytes=TRUE)

co$category<-factor(co$category,levels=te_levels);co$unit<-factor(co$unit_id,levels=units)
co$pct<-100*co$bp/gs$acgt_bp[match(co$unit_id,gs$unit_id)]
stopifnot(all(abs(tapply(co$pct,co$unit_id,sum)-100)<1e-7))
for(id in c('02','03')) if(dofig(id)) {
 absolute <- id=='02';co$value<-if(absolute)co$bp/1e6 else co$pct
 # 只去除未注释段的显示；相对图仍以全基因组ACGT为分母，保持原统计量。
 shown<-co[co$category!='Non-TE / unannotated',]
 p<-ggplot(shown,aes(x=value,y=unit,fill=category))+geom_col(width=.75,colour='#888888',linewidth=.09,position=position_stack(reverse=TRUE))+scale_fill_manual(values=te_palette,breaks=setdiff(te_levels,'Non-TE / unannotated'),name=NULL,drop=FALSE)+scale_y_discrete(labels=short)+scale_x_continuous(expand=expansion(mult=c(0,.015)))+labs(x=if(absolute)'TE annotation coverage (Mb)' else 'TE annotation coverage (% ACGT)',y=NULL)+guides(fill=guide_legend(nrow=3,byrow=TRUE))+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
 name<-if(absolute)'02_absolute_composition' else '03_relative_composition';save_panel(p,name,183,150);write_tsv(co[,c('unit_id','category','bp','pct')],name)
 total<-100*gs$TE_plus_unclassified_bp/gs$acgt_bp
 report(name,if(absolute)'TE与非TE绝对组成' else 'TE与非TE相对组成','不同杨属组装的序列组成有何差异？','剔除OUT_Spur后保留27个组装/单倍型。组成表为互斥覆盖分类；分母为ACGT有效序列，排除N和其他模糊碱基。类别重叠单独列为Class overlap；不将其重复加到各类别。',sprintf('TE加未分类覆盖占ACGT的范围为%.2f%%–%.2f%%。绝对量与比例分别回答总负担和相对组成，二者不能互换。',min(total),max(total)),'描述单位为组装/单倍型，并非27个独立物种或生物学重复。Non-TE / unannotated为未被当前注释覆盖的有效序列，不意味着已证实不含TE。',paste0('图',id,' | 27个杨属分析单元的',if(absolute)'绝对' else '相对','序列组成。类别采用固定配色，Gypsy红、Copia橙；白色为未注释部分。无误差线和假设检验，源数据为各组装实际区间覆盖。'))
 lines<-readLines(file.path(report_dir,paste0(name,'.md')),encoding='UTF-8');lines<-gsub('TE与非TE','TE',lines,fixed=TRUE);lines<-gsub('；白色为未注释部分','；Non-TE不绘制且不出现在图例中，百分比分母仍是完整ACGT',lines,fixed=TRUE);writeLines(enc2utf8(lines),file.path(report_dir,paste0(name,'.md')),useBytes=TRUE)
}

# 模型×组装稀疏表补零：仅对同一共同库完成注释的27组装适用。
mat <- matrix(0,nrow=27,ncol=nrow(meta),dimnames=list(units,meta$model_id))
stopifnot(!anyDuplicated(paste(cv$unit_id,cv$model_id)))
mat[cbind(match(cv$unit_id,units),match(cv$model_id,meta$model_id))]<-cv$bp_per_Mb
if(dofig('05')) {
 top<-head(rank$model_id,12)
 # 原有前12模型不变；先按真实超家族分块，再在块内以27组装覆盖谱聚类。
 mapping<-unique(read_candidate('family_model_names.tsv')[,c('library_namespace','family_model_id','standard_superfamily')]);mapping<-mapping[mapping$library_namespace=='Populus',]
 sf<-mapping$standard_superfamily[match(top,mapping$family_model_id)];stopifnot(!anyNA(sf))
 sf_order<-unique(c(intersect(c('Gypsy','Copia','Helitron','hAT','CACTA','Mutator','PIF-Harbinger','Tc1-Mariner'),sf),sort(setdiff(sf,c('Gypsy','Copia','Helitron','hAT','CACTA','Mutator','PIF-Harbinger','Tc1-Mariner')))))
 top<-unlist(lapply(sf_order,function(s){ids<-top[sf==s];if(length(ids)>1)ids<-ids[hclust(dist(t(log10(1+mat[,ids,drop=FALSE]))),method='complete')$order];ids}),use.names=FALSE)
 heat<-expand.grid(unit_id=units,model_id=top,stringsAsFactors=FALSE)
 heat$value<-mat[cbind(match(heat$unit_id,units),match(heat$model_id,meta$model_id))];heat$display<-log10(1+heat$value)
 heat$unit<-factor(heat$unit_id,levels=units);heat$model<-factor(heat$model_id,levels=top)
 heat$superfamily<-factor(mapping$standard_superfamily[match(heat$model_id,mapping$family_model_id)],levels=sf_order)
 p<-ggplot(heat,aes(model,unit,fill=display))+geom_tile(width=.97,height=.96)+facet_grid(.~superfamily,scales='free_x',space='free_x')+scale_fill_gradientn(colours=coverage_colours,name='log10(1 + coverage [bp/Mb])')+scale_x_discrete(labels=setNames(meta$display_name,meta$model_id))+scale_y_discrete(labels=short)+labs(x='TE family model',y=NULL)+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5),axis.line=element_blank(),axis.ticks=element_blank(),strip.background=element_blank(),strip.text=element_text(size=7,angle=90),panel.spacing.x=unit(1.8,'mm'))+guides(fill=guide_colourbar(title.position='top',display='rectangles',nbin=128,barwidth=unit(60,'mm')))
 save_panel(p,'05_top12_model_heatmap',183,155);write_tsv(heat,'05_top12_model_heatmap')
 report('05_top12_model_heatmap','主要12个家族模型覆盖热图','高丰度共同库家族模型在杨属组装间如何分布？','沿用上游19物种等权平均覆盖排序，取前12模型展示；27个杨属组装全部保留。P. alba var. pyramidalis纳入P. alba物种组。颜色为log10(1+bp/Mb)，不是逐行z标准化；同共同库的未检出项补0。',paste0('排序首位为',meta$display_name[match(top[1],meta$model_id)],'。热图比较12个预定高丰度模型的覆盖，不用颜色直接比较拷贝数。'),'仅展示前12模型，其余模型没有从完整统计表删除；操作性家族模型不等于经系统发育验证的自然家族。名称编号沿用原始模型，不重新排序编号。','图05 | 12个主要TE家族模型在27个杨属分析单元中的覆盖。白—珊瑚—红表示log10(1+覆盖bp/Mb)增加。模型按物种等权平均丰度选取；显示简称可由源数据映射回完整ID。')
 cat('\n## 本轮列排序\n先按真实超家族分块；块内采用27组装log10(1+覆盖bp/Mb)谱的欧氏距离与complete-linkage聚类。横坐标不再表示丰度排名，原前12模型的集合和数值均保持不变。物种行严格遵循图01从上到下顺序。\n',file=file.path(report_dir,'05_top12_model_heatmap.md'),append=TRUE)
}
stats<-data.frame(model_id=meta$model_id,display_name=meta$display_name,category=meta$category,mean_bp_per_Mb=colMeans(mat),sd_bp_per_Mb=apply(mat,2,sd),breadth=colSums(mat>0))
stats$CV<-ifelse(stats$mean_bp_per_Mb>0,stats$sd_bp_per_Mb/stats$mean_bp_per_Mb,NA_real_)
if(dofig('06')) {
 z<-stats[stats$mean_bp_per_Mb>0,];p<-ggplot(z,aes(mean_bp_per_Mb,CV,colour=category))+geom_point(size=.65,alpha=.65)+scale_x_log10()+scale_colour_manual(values=te_palette,name=NULL)+labs(x='Mean model coverage (bp/Mb; log scale)',y='Coverage coefficient of variation')+guides(colour=guide_legend(nrow=2,override.aes=list(size=2,alpha=1)))
 save_panel(p,'06_model_mean_CV',183,125);write_tsv(stats,'06_model_mean_CV')
 report('06_model_mean_CV','家族模型平均覆盖与变异','哪些模型平均覆盖较高、跨组装相对变异较大？','每个点为一个共同库模型；在27个杨属组装中计算算术平均、样本标准差和CV=SD/mean。包含零检出组装，横轴对数显示，不加伪计数。',sprintf('共同库共%d模型；均值>0的%d模型绘制，均值为0的%d模型CV无定义并单列NA。',nrow(stats),nrow(z),sum(stats$mean_bp_per_Mb==0)),'低均值模型CV容易偏大，不设事后低均值剔除阈值；均值与CV存在数学依赖。组装不独立于物种，图为描述性筛查，非显著性结果；coverage不是copy number。','图06 | TE家族模型平均覆盖与变异系数。每点为共同库操作性模型；均值和SD基于27个杨属组装计算，颜色表示固定超家族分类。横轴为对数刻度，零均值模型的CV无定义，不绘点但保留源表。')
}
if(dofig('07')) {
 br<-aggregate(model_id~breadth+category,stats,length);names(br)[3]<-'models';br$category<-factor(br$category,levels=te_levels)
 p<-ggplot(br,aes(breadth,models,fill=category))+geom_col(width=.82)+scale_fill_manual(values=te_palette,name=NULL)+scale_x_continuous(breaks=c(0,1,5,10,15,20,25,27),limits=c(-.6,27.6),expand=c(0,0))+labs(x='Assemblies with annotated model coverage (> 0 bp)',y='Number of TE family models')+guides(fill=guide_legend(nrow=2,byrow=TRUE))
 save_panel(p,'07_model_detection_breadth',183,125);write_tsv(br,'07_model_detection_breadth');write_tsv(stats,'07_model_detection_per_model')
 report('07_model_detection_breadth','家族模型注释检出广度','共同库模型在多少个杨属组装中检出？','每个模型在完整27组装矩阵中以覆盖>0 bp判为注释检出，广度范围0–27；所有共同库模型进入统计，无柳树。',sprintf('%d个模型在全部27组装检出；%d个仅在1个组装检出；%d个在全部组装未检出。',sum(stats$breadth==27),sum(stats$breadth==1),sum(stats$breadth==0)),'仅为annotation detection breadth。没有位点同源、基因型和序列可比性验证，不能称为TIP/PAV，也不能把检出缺失等同真实基因组缺失。不同完整度和注释灵敏度会影响检出。','图07 | TE家族模型在27个杨属组装中的注释检出广度。横轴为覆盖大于0的组装数，纵轴为相应模型数量；堆叠色表示固定分类。未检出模型保留在0组装栏，无显著性检验。')
}
if(dofig('09')) {
 # Hellinger以每组装总模型覆盖归一化；模型间重叠保留，不等价于互斥TE比例。
 stopifnot(all(rowSums(mat)>0));hel<-sqrt(mat/rowSums(mat));pc<-prcomp(hel,center=TRUE,scale.=FALSE)
 scores<-data.frame(unit_id=units,PC1=pc$x[,1],PC2=pc$x[,2]);scores$label<-short(scores$unit_id);scores$dataset<-ifelse(grepl('^HR9_',units),'Haplotype assemblies','Species-panel assemblies')
 scores$number<-seq_len(nrow(scores));var<-100*pc$sdev^2/sum(pc$sdev^2)
 # 编号置于点内；完整材料名在独立源表/报告列出，以免27标签遮挡。
 p<-ggplot(scores,aes(PC1,PC2,colour=dataset))+geom_point(size=2.3,shape=1,stroke=.8)+scale_colour_manual(values=c('Species-panel assemblies'='#DD3125','Haplotype assemblies'='#F88302'),name=NULL)+labs(x=sprintf('Hellinger PC1 (%.1f%%)',var[1]),y=sprintf('Hellinger PC2 (%.1f%%)',var[2]))
 save_panel(p,'09_Hellinger_PCA',160,125);write_tsv(scores,'09_Hellinger_PCA_scores');write_tsv(data.frame(PC=seq_along(var),variance_pct=var),'09_Hellinger_PCA_variance')
 write_tsv(data.frame(unit_id=rownames(mat),mat,check.names=FALSE),'09_Hellinger_input_coverage')
 report('09_Hellinger_PCA','TE模型覆盖组成的Hellinger PCA','组装的模型覆盖组成是否存在整体差异？','对全部共同库模型的27×模型覆盖矩阵按组装行总和归一化，再开平方作Hellinger变换；PCA居中但不逐列标准化。未检出补0；全部模型参与，无柳树。',sprintf('PC1解释%.2f%%、PC2解释%.2f%%的Hellinger空间总方差。',var[1],var[2]),'模型覆盖允许模型间区间重叠，行归一化后的组成是模型覆盖构成而非互斥基因组面积。该图不是群体结构分析；资料来源与单倍型因素可能共同影响分离。空心点重合不作人工抖动。','图09 | TE模型覆盖组成的Hellinger主成分图。红色为物种面板组装，橙色为单倍型组装；每点为一个杨属分析单元。全部共同库模型参与，无逐模型方差标准化，不进行分组显著性检验。组装坐标及标识完整保存在源表。')
}
if(dofig('10')) {
 pair<-read_src('paired_haplotypes.tsv');stopifnot(nrow(pair)==4)
 pair<-pair[order(match(paste0('HR9_',pair$material,'_H1'),tree_order_top)),]
 d<-rbind(data.frame(material=pair$material,haplotype='H1',pct=pair$H1_pct),data.frame(material=pair$material,haplotype='H2',pct=pair$H2_pct))
 p<-ggplot(d,aes(pct,factor(material,levels=rev(pair$material))))+geom_segment(data=pair,aes(x=H1_pct,xend=H2_pct,y=material,yend=material),inherit.aes=FALSE,colour='#888888',linewidth=.6)+geom_point(aes(colour=haplotype,shape=haplotype),size=2.4,stroke=.8)+scale_colour_manual(values=c(H1='#DD3125',H2='#F88302'),name=NULL)+scale_shape_manual(values=c(H1=16,H2=17),name=NULL)+labs(x='TE + unclassified coverage (% ACGT)',y=NULL)+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
 save_panel(p,'10_H1_H2_paired_coverage',140,90);write_tsv(pair,'10_H1_H2_paired_coverage')
 report('10_H1_H2_paired_coverage','四材料H1–H2配对覆盖','同一材料两套单倍型的整体注释覆盖相差多少？','四材料H1/H2严格配对；覆盖包括TE与Unclassified，以各自ACGT长度为分母。线段连接同一材料两套单倍型，H1红圆、H2橙三角。',paste(sprintf('%s：H2−H1=%+.3f个百分点。',pair$material,pair$H2_minus_H1_pp),collapse=' '),'n=4个材料配对，不将8个单倍型当8个独立生物学重复；不据此进行不足支持的显著性检验。覆盖差不能直接解释为TE插入事件数。','图10 | 四材料单倍型间TE加未分类覆盖的配对比较。每条线连接同一材料H1与H2，横轴为占有效ACGT的比例。颜色及点形共同区分H1/H2；无误差线，结果为组装层面的确定性描述。')
}
run_qa('validate_figure.py',c(file.path(root,'10_Scripts/TE/candidate_basic.R'),'--json'),file.path(qa_dir,'basic_source_validation.json'))
message('候选基础图绘制与自动QA完成；需另行记录PNG目视检查。')
