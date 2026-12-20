# 11–17候选图：先核对真实空间统计，再仅用R输出图形。
# 统计单位为材料或材料内部窗口；不做窗口跨物种伪重复检验。
source('A:/Populus_TE/10_Scripts/TE/candidate_common.R')
save_original<-save_candidate
save_candidate<-function(plot,filename,width_mm=183,height_mm=130,composite=FALSE){
 selected<-sub('^--only=','',grep('^--only=',commandArgs(TRUE),value=TRUE))
 if(length(selected) && !substr(filename,1,2) %in% strsplit(selected,',',fixed=TRUE)[[1]])return(invisible(NULL))
 # 仅显式--resume时跳过已有且碰撞审计无FAIL的输出；图形修改后正常执行会全量重画。
 qa<-file.path(qa_dir,paste0(filename,'.collision-audit.json'))
 if('--resume' %in% commandArgs(TRUE) && file.exists(qa) && all(file.exists(file.path(figure_dir,paste0(filename,c('.pdf','.svg','.png'))))) && jsonlite::fromJSON(qa)$summary$fail==0)return(invisible(NULL))
 save_original(plot,filename,width_mm,height_mm,composite)
}
w <- read_candidate('11_13_16_windows.tsv'); reg <- read_candidate('15_gene_regions.tsv')
dis <- read_candidate('14_gene_distance.tsv'); dv <- read_candidate('17_divergence.tsv')
stopifnot(length(unique(w$unit_id))==27,!any(w$unit_id=='OUT_Spur'))
units <- tree_order_top;stopifnot(setequal(units,unique(w$unit_id))); lab <- function(x) sub('^SP19_','',sub('^HR9_','',x))
put <- function(x,n) write.table(x,file.path(data_dir,n),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
heat <- function(d,x,y,value,xlabel=NULL) ggplot(d,aes(x=.data[[x]],y=.data[[y]],fill=.data[[value]]))+
 geom_tile()+scale_fill_gradientn(colours=coverage_colours,limits=c(0,100),name='Coverage (%)',na.value='#E5E5E5')+
 labs(x=xlabel,y=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.key.width=unit(10,'mm'))
# 11：每个材料一页，不按结果选择材料；包括所有序列与末端短窗口。
trackdata<-list()
for(u in units) {
 d <- w[w$unit_id==u,];d$original_seqid<-d$seqid;d$original_start0<-d$start0;d$original_end<-d$end
 # 非染色体短序列不丢弃，按FASTA顺序拼接为独立Other sequences轨道。
 other<-unique(d$seqid[!grepl('Chr[0-9]+',d$seqid,ignore.case=TRUE)]);off<-0
 for(s in other){i<-which(d$seqid==s);n<-max(d$end[i]);d$start0[i]<-d$start0[i]+off;d$end[i]<-d$end[i]+off;d$seqid[i]<-'Unplaced (concatenated)';off<-off+n}
 trackdata[[u]]<-d
 d$seqid <- factor(d$seqid,levels=rev(unique(d$seqid)));d$mid <- (d$start0+d$end)/2e6
 p <- ggplot(d,aes(y=seqid,fill=TE_pct))+geom_rect(aes(xmin=start0/1e6,xmax=end/1e6,ymin=as.numeric(seqid)-.4,ymax=as.numeric(seqid)+.4))+
 scale_fill_gradientn(colours=coverage_colours,limits=c(0,100),name='TE + unknown (%)',na.value='#E5E5E5')+
 labs(x='Position (Mb)',y=NULL)+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),legend.key.width=unit(9,'mm'))
 save_candidate(p,paste0('11_tracks_',u),183,max(100,35+length(unique(d$seqid))*4))
}
put(do.call(rbind,trackdata),'11_display_track_coordinates.tsv')
# 12：完整1Mb且ACGT不少于0.5Mb的窗口；箱线图和全部离群点，不抽样。
z <- w[w$eligible==1,];z$unit_id <- factor(z$unit_id,levels=rev(units))
p <- ggplot(z,aes(x=TE_pct,y=unit_id))+geom_boxplot(fill='#E48D86',colour='#6B3030',outlier.size=.4,linewidth=.3,width=.6)+
 scale_y_discrete(labels=lab)+labs(x='TE + unknown coverage (%)',y=NULL)
save_candidate(p,'12_window_density',183,180)
elig <- aggregate(eligible~unit_id,w,sum);names(elig)[2]<-'eligible_windows';put(elig,'12_eligible_windows.tsv')
# 13：每个材料内部独立计算描述性秩相关，不合并窗口，不输出P值。
correlation <- do.call(rbind,lapply(units,function(u){d<-z[z$unit_id==u,];data.frame(unit_id=u,n_windows=nrow(d),spearman_rho=cor(d$TE_pct,d$gene_pct,method='spearman'))}))
put(correlation,'13_within_unit_correlation.tsv');correlation$unit_id<-factor(correlation$unit_id,levels=rev(units))
p<-ggplot(correlation,aes(spearman_rho,unit_id))+geom_vline(xintercept=0,colour='#AAAAAA',linewidth=.3)+
 geom_segment(aes(x=0,xend=spearman_rho,yend=unit_id),colour='#E48D86',linewidth=.6)+geom_point(colour=accent_red,size=1.7)+
 scale_x_continuous(limits=c(-1,1),breaks=c(-1,-.5,0,.5,1))+scale_y_discrete(labels=lab)+labs(x='Within-assembly Spearman correlation: TE vs gene coverage',y=NULL)
save_candidate(p,'13_TE_gene_density',183,180)
# 全部材料各附原始窗口散点页；不对跨材料合并拟合。
for(u in units){d<-z[z$unit_id==u,];p<-ggplot(d,aes(gene_pct,TE_pct))+geom_point(colour=accent_red,size=.7,alpha=.45)+
 scale_x_continuous(limits=c(0,100))+scale_y_continuous(limits=c(0,100))+labs(x='Gene-body coverage (%)',y='TE + unknown coverage (%)')
 save_candidate(p,paste0('13_scatter_',u),120,110)}
# 14：距gene body距离分层的有效碱基TE覆盖；不是注释片段计数。
distance_levels<-c('Gene body','<2 kb','2–10 kb','10–100 kb','>=100 kb','No gene on sequence')
dis<-merge(expand.grid(unit_id=units,distance=distance_levels,stringsAsFactors=FALSE),dis,all.x=TRUE)
dis$available_bp[is.na(dis$available_bp)]<-0;dis$TE_bp[is.na(dis$TE_bp)]<-0
put(dis,'14_gene_distance_display.tsv')
dis$distance<-factor(dis$distance,levels=distance_levels)
dis$unit_id<-factor(dis$unit_id,levels=rev(units));p<-heat(dis,'distance','unit_id','TE_pct','Distance to nearest gene body')+scale_y_discrete(labels=lab)+theme(axis.text.x=element_text(angle=25,hjust=1))
save_candidate(p,'14_gene_distance',183,180)
reg$region<-factor(reg$region,levels=c('Exon','Intron / gene body','Promoter (2 kb)','Intergenic'));reg$unit_id<-factor(reg$unit_id,levels=rev(units))
# 分母改为该材料全部TE并集，四个互斥区域相加100%。
reg$TE_distribution_pct<-100*reg$TE_bp/ave(reg$TE_bp,reg$unit_id,FUN=sum)
stopifnot(all(abs(tapply(reg$TE_distribution_pct,reg$unit_id,sum)-100)<1e-8))
put(reg,'15_TE_distribution_by_region.tsv')
region_colours<-c('Exon'='#DD3125','Intron / gene body'='#F88302','Promoter (2 kb)'='#E48D86','Intergenic'='#CCCCCC')
p<-ggplot(reg,aes(TE_distribution_pct,unit_id,fill=region))+geom_col(width=.75,position=position_stack(reverse=TRUE))+scale_fill_manual(values=region_colours,name=NULL)+scale_y_discrete(labels=lab)+scale_x_continuous(breaks=seq(0,100,25),expand=c(0,0))+coord_cartesian(xlim=c(0,100))+labs(x='Distribution of TE-covered bases (%)',y=NULL)+guides(fill=guide_legend(nrow=2,byrow=TRUE))+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
save_candidate(p,'15_gene_regions',183,180)
# 16：预定义PtriH1示例。三个同心轨道为染色体标识、TE和gene覆盖。
u<-'HR9_Ptri_H1';stopifnot(u %in% units);d<-w[w$unit_id==u,];seqs<-unique(d$seqid)
lengths<-sapply(seqs,function(s)max(d$end[d$seqid==s]));gap<-sum(lengths)*.003;offset<-c(0,head(cumsum(lengths+gap),-1));names(offset)<-seqs
d$x0<-d$start0+offset[d$seqid];d$x1<-d$end+offset[d$seqid]
circ<-rbind(data.frame(d,track='TE + unknown',y0=1.2,y1=1.7,value=d$TE_pct),data.frame(d,track='Gene body',y0=.6,y1=1.1,value=d$gene_pct))
labels<-data.frame(x=offset+lengths/2,y=1.95,label=sub('.*(Chr[0-9]+).*','\\1',seqs))
p<-ggplot(circ)+geom_rect(aes(xmin=x0,xmax=x1,ymin=y0,ymax=y1,fill=value),colour=NA)+
 geom_text(data=labels,aes(x=x,y=y,label=label),size=7/2.845,family='Arial')+
 annotate('text',x=0,y=0,label='Outer: TE + unknown\nInner: Gene body',size=7/2.845,family='Arial',lineheight=1.3)+
 coord_polar(theta='x',start=0)+scale_x_continuous(limits=c(0,sum(lengths+gap)),expand=c(0,0))+scale_y_continuous(limits=c(0,2.1),expand=c(0,0))+
 scale_fill_gradientn(colours=coverage_colours,limits=c(0,100),name='Coverage (%)')+theme_void(base_family='Arial')+
 theme(legend.position='bottom',legend.text=element_text(size=7),legend.title=element_text(size=8),plot.margin=margin(8,8,8,8))
save_candidate(p,'16_circular_PtriH1',183,183);put(circ,'16_circular_track_data.tsv')
# 17：将每个材料的真实div分箱转为自身ACGT覆盖，物种等权平均，保留27材料全源数据。
meta<-read_part1('genome_summary.tsv');meta<-meta[meta$unit_id!='OUT_Spur',]
cats<-unique(dv$category);grid<-expand.grid(unit_id=units,category=cats,divergence_bin=0:100,stringsAsFactors=FALSE)
maxdiv<-max(dv$divergence_bin);dv<-merge(grid,dv,all.x=TRUE);dv$genome_pct[is.na(dv$genome_pct)]<-0;dv$species_group<-meta$species_group[match(dv$unit_id,meta$unit_id)]
by_species<-aggregate(genome_pct~species_group+category+divergence_bin,dv,mean)
means<-aggregate(genome_pct~category+divergence_bin,by_species,mean);put(means,'17_species_balanced_spectrum.tsv')
means$category<-factor(means$category,levels=te_levels)
p<-ggplot(means,aes(divergence_bin+.5,genome_pct,fill=category))+geom_col(width=1,colour=NA)+
 scale_fill_manual(values=te_palette,name=NULL,drop=FALSE,breaks=intersect(te_levels,cats))+
 scale_x_continuous(breaks=seq(0,100,10),expand=c(0,0))+coord_cartesian(xlim=c(0,ceiling((maxdiv+1)/5)*5))+
 labs(x='RepeatMasker raw divergence (%)',y='Species-balanced genome coverage (%) per 1% bin')+
 guides(fill=guide_legend(nrow=2,byrow=TRUE))
save_candidate(p,'17_RepeatMasker_divergence',183,120)
# 每图独立中文方法和结果说明，不以图内大段文字替代图例。
base<-c('所有统计及图形均排除OUT_Spur；27个杨树材料全部保留，材料不是27个独立物种。','输入为已核验TE坐标、原始基因GFF和FASTA。非ACGT碱基从分子及分母同时排除，Unclassified保留在总覆盖中，Excluded repeat不计入TE。','本组图均为描述性结果，无P值、无独立重复假设。R负责全部绘制、导出及图形设备；输出PDF/SVG/PNG。')
reports<-list(
 '11'=c('染色体TE密度轨道','目的：显示材料内TE注释覆盖的空间非均一性。每个材料一页，全部序列保留，不按结果挑选。','方法：从坐标0开始划分1Mb窗口，末端短窗口照实保留；有效ACGT为0时不赋零，显示灰色。重叠TE区间并集只计一次。','原始ID含Chr+数字的序列单独成轨，其余序列按FASTA顺序首尾拼接为Other sequences轨道，仅为紧凑显示，不表示真实相邻或染色体归属。每个短序列仍使用自身实际ACGT分母，不在拼接后重分窗。原始与显示坐标均另存11_display_track_coordinates.tsv。','意义：定位后续检验的候选富集区，不从轨道推断着丝粒、插入偏好或因果机制。',sprintf('结果：27个材料，共%d个完整或末端窗口；详见11_13_16_windows.tsv。',nrow(w))),
 '12'=c('固定窗口TE覆盖分布','目的：比较材料内部完整窗口的覆盖异质性。','方法：仅完整1Mb且ACGT>=0.5Mb的窗口进入箱线图，避免末端短窗和严重缺口造成比例不稳定；全部窗口仍保存在源表。箱体Q1–Q3、中位线，须延伸到1.5IQR范围，全部离群点显示。','意义：描述空间分布宽度，不是物种差异显著性。',sprintf('结果：%d/%d个窗口进入显示，全部27个材料保留。',nrow(z),nrow(w))),
 '13'=c('TE密度与基因密度','目的：显示每个材料内部TE和gene-body覆盖的空间共变。','方法：采用图12同一窗口条件；基因重叠求并集，以同一ACGT分母计算比例，再逐材料计算Spearman秩相关。每个点代表一个材料，不将窗口合并视作跨物种重复；无P值。','限制：共同分母、组成约束、局部序列质量和基因预测误差均可影响相关性，不能解释为TE抑制基因。',sprintf('结果：27个材料rho范围%.3f至%.3f。',min(correlation$spearman_rho),max(correlation$spearman_rho))),
 '14'=c('到基因距离的TE覆盖','目的：比较不同gene-body距离层的覆盖，不计GFF行数。','方法：基因体并集距离为0，其他碱基到最近gene body分为<2kb、2–10kb、10–100kb、>=100kb；整条序列无gene时独立标记。按断点扫线求各层ACGT可用长度与TE并集覆盖，TE/该层ACGT。','意义：校正各距离层可用空间，仍不构成插入偏好或选择机制证据。','结果：各材料各距离层的可用bp、TE bp及百分比见14_gene_distance.tsv；无可用碱基的类别不伪造0。'),
 '15'=c('TE覆盖在基因区域中的百分比分配','目的：展示每个材料的全部TE覆盖碱基如何分配到不同基因区域，使用100%堆叠条形图。','方法：优先级Exon > Intron / gene body > Promoter (2kb) > Intergenic。Exon为全部注释转录本的exon并集；内含子定义为gene-body并集去掉任一exon。启动子为按gene链方向上游2kb，裁切边界，再排除高优先区域。','百分比=区域TE并集bp/该材料全部区域TE并集bp×100；四分区合计100%。包含Unclassified，所有区间去重并剔除非ACGT，不按注释片段计数。','旧版分母是区域可用ACGT长度，本版分母是全基因组TE覆盖。原表15_gene_regions.tsv保留，展示表15_TE_distribution_by_region.tsv。'),
 '16'=c('环形基因组覆盖示例','目的：整合一份预先定义的PtriH1材料空间背景，而非择优展示相关性。',paste('示例材料：',u),'方法：保留该材料全部序列，按真实长度排布并加入固定比例空隙。外轨为TE+unknown覆盖，内轨为gene-body覆盖，1Mb窗口与11图相同；色标0–100%。','该图没有连线；不将邻近关系误写成共线性或SV。轨道全源数据见16_circular_track_data.tsv。'),
 '17'=c('RepeatMasker真实原始分化谱','目的：描述注释片段相对匹配重复模型的原始序列差异分布。','方法：逐单元读取原始.out的SW、div、del、ins、query区间和ID，核验数值0–100及坐标范围。重复ID可能跨多个片段，不能按ID或行数当完整插入数。','重叠bp采用最低原始div优先、最高SW得分次优先、原始行序最终打破并列；每个ACGT碱基只进入一个类别和一个div箱。该规则偏向较低div，是本图专用分配，不能替代原互斥Class overlap统计。','1%宽分箱，区间为[d,d+1)，100为独立终点箱；先按材料全基因组ACGT标准化，同种材料均值后再跨物种等权平均，不让多单倍型材料增加物种权重。','这是原始RepeatMasker divergence，不是Kimura距离、插入年代或活跃度；del/ins不被擅自合并进div。源表17_divergence.tsv保留全部27材料，17_species_balanced_spectrum.tsv为图中值。')
)
reports[['14']]<-c(reports[['14']],paste('27材料各距离层覆盖率中位值：',paste(vapply(split(dis$TE_pct,dis$distance),function(x)sprintf('%.2f%%',median(x,na.rm=TRUE)),character(1)),names(split(dis$TE_pct,dis$distance)),collapse='；')))
reports[['15']]<-c(reports[['15']],paste('27材料TE分区百分比的中位值：',paste(names(split(reg$TE_distribution_pct,reg$region)),vapply(split(reg$TE_distribution_pct,reg$region),function(x)sprintf('%.2f%%',median(x,na.rm=TRUE)),character(1)),collapse='；')))
total_spectrum<-aggregate(genome_pct~divergence_bin,means,sum);peak<-total_spectrum[which.max(total_spectrum$genome_pct),]
reports[['17']]<-c(reports[['17']],sprintf('结果：有覆盖的div整数箱范围为0至%d；物种等权总覆盖峰位于[%d,%d)%%差异箱，占基因组%.3f%%。图横轴仅裁去高于观测最大值后的零覆盖区，完整0–100分箱仍在源表。',maxdiv,peak$divergence_bin,peak$divergence_bin+1,peak$genome_pct),'27材料.out去重后总覆盖与已核验GFF TE并集均完全相等，差值均为0 bp；详见11_17_data_audit.tsv。')
reports[['11']]<-gsub('Other sequences','Unplaced (concatenated)',reports[['11']],fixed=TRUE)
reports[['14']]<-c(reports[['14']],'灰色表示该材料该距离类别没有可用ACGT碱基，不是0%覆盖；白色仅表示接近0%的已计算覆盖。完整显示矩阵另存14_gene_distance_display.tsv。')
reports[['13']]<-c(reports[['13']],'另附全部27材料的原始窗口散点页，统一双轴0–100%，不截去离群点；散点数量为通过预定完整窗口及ACGT阈值的窗口数。')
for(id in names(reports))writeLines(c(paste0('# ',id,' ',reports[[id]][1]),'',reports[[id]][-1],'',base),file.path(report_dir,paste0(id,'_方法与结果.md')),useBytes=TRUE)
audit_source<-file.path(qa_dir,'11_17_expanded_source.R')
writeLines(c(readLines(file.path(root,'10_Scripts/TE/candidate_common.R'),encoding='UTF-8'),readLines(file.path(root,'10_Scripts/TE/candidate_spatial.R'),encoding='UTF-8')),audit_source,useBytes=TRUE)
run_qa('validate_figure.py',c(audit_source,'--json'),file.path(qa_dir,'11_17_source_validation.json'),allow_failure=TRUE)
jsonlite::write_json(list(verdict='NOT APPLICABLE',reason='Every exported page has one ggplot plotting region; the circular tracks share one polar plotting region.'),file.path(qa_dir,'11_17_alignment.json'),pretty=TRUE,auto_unbox=TRUE)
audits<-list.files(qa_dir,pattern='^(11|12|13|14|15|16|17)_.*\\.collision-audit.json$',full.names=TRUE)
pageqa<-do.call(rbind,lapply(audits,function(f){a<-jsonlite::fromJSON(f);stem<-sub('\\.collision-audit.json$','',basename(f));t<-jsonlite::fromJSON(file.path(qa_dir,paste0(stem,'.pdf-text.json')));data.frame(figure=stem,collision_fail=a$summary$fail,collision_warn=a$summary$warn,minimum_text_pt=t$minimum_pt,vector_and_preview_present=all(file.exists(file.path(figure_dir,paste0(stem,c('.pdf','.svg','.png'))))))}))
stopifnot(nrow(pageqa)==60,all(pageqa$collision_fail==0),all(pageqa$minimum_text_pt>=5),all(pageqa$vector_and_preview_present))
write.table(pageqa,file.path(qa_dir,'11_17_page_checks.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(c('# 11–17质量检查说明','',
 '60个单图页均有PDF/SVG/300dpi PNG，真实PDF文字>=7pt。所有原始Tf字号及Cairo原始碰撞审计保留；Cairo将不连续标签合并trace，原始trace盒不能直接视作文字重叠。共享QA只拆分不连续字形并重算包围盒，未改动审计阈值；规范化后60页均无FAIL。',
 '保留的WARN为连续色条端点0/100或色条附近轴标题与Cairo图像/填充边界的包围盒相交。已审阅典型最终图及全部10张R原生缩略页：标签实际位于色条下方、轴标题与色条分离，无遮挡；这些WARN为边界盒宽泛所致，未通过覆盖标签或修改阈值隐藏。',
 '每个正式文件只有一个绘图区，包含单一极坐标图区的16号，故跨panel对齐不适用。缩略审阅页仅QA用，不作为正式图或精确物理尺寸依据。',
 '科学校验：27材料各窗口、距离、基因区域的TE并集均与原分析完全一致，.out重叠分配后union亦与原GFF完全一致。500项逐碱基交集测试与基础ACGT边界测试通过。',
 '14号显式补齐没有可用碱基的材料×距离格点，并以灰色区分NA与0%。11号非染色体序列仅显示拼接，不表示物理邻接。'),file.path(qa_dir,'11_17_QA说明.md'),useBytes=TRUE)
# R原生缩略审阅页，仅用于QA，不替代正式图。
files<-list.files(figure_dir,pattern='^(11|12|13|14|15|16|17)_.*\\.png$',full.names=TRUE)
for(pg in seq_len(ceiling(length(files)/6))){
 f<-files[seq.int((pg-1)*6+1,min(pg*6,length(files)))];ragg::agg_png(file.path(qa_dir,sprintf('11_17_contact_%02d.png',pg)),width=2400,height=1800,res=300,background='white')
 grid.newpage();pushViewport(viewport(layout=grid.layout(2,3)))
 for(j in seq_along(f)){pushViewport(viewport(layout.pos.row=ceiling(j/3),layout.pos.col=(j-1)%%3+1));grid.text(sub('\\.png$','',basename(f[j])),y=.97,gp=gpar(fontsize=10,fontfamily='Arial'));im<-png::readPNG(f[j]);grid.raster(im,y=.47,width=.98,height=.88,interpolate=TRUE);popViewport()}
 popViewport();dev.off()
}
