# 用户指定的排版修订：第一行AB，第二行CD，第三行EFG。
# 只复用现有R图对象并调整外观，不重算、不筛选、不改变任何科学数据。
# 独立输出目录避免与主线程的结果报告及原图互相覆盖。
suppressWarnings(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
options(encoding='UTF-8')
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid)})
# 序列化ggplot对象仍依赖创建时的全局主题；显式恢复项目主题，不能落回灰底/右图例。
theme_set(theme_classic(base_size=8,base_family='Arial')+
 theme(plot.title=element_blank(),plot.subtitle=element_blank(),legend.position='bottom',
 legend.title=element_text(size=8),legend.text=element_text(size=7),
 axis.text=element_text(size=7,colour='black'),axis.title=element_text(size=8),
 plot.margin=margin(5,6,5,5,unit='mm'),panel.grid=element_blank()))
root <- 'A:/Populus_TE'
gallery <- file.path(root,'09_Analysis_Results/Part1_Candidate_Gallery')
out <- file.path(gallery,'Figure1_assembly/layout_AB_CD_EFG')
qa_dir <- file.path(out,'qa')
dir.create(qa_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'panels'),showWarnings=FALSE)
skill_dir <- 'C:/Users/xiaoy/.codex/skills/nature-figure'
python_qa <- 'E:/forge/python.exe'
# 只载入QA函数定义，避免source共享脚本时重写主线程的目录和清单。
for (expr in parse(file.path(root,'10_Scripts/TE/part1_plot.R'))) {
 if(is.call(expr)&&identical(expr[[1]],as.name('<-'))&&is.symbol(expr[[2]])&&
    as.character(expr[[2]]) %in% c('run_qa','audit_rendered_text','audit_collisions_cairo')) eval(expr)
}
for (expr in parse(file.path(root,'10_Scripts/TE/candidate_common.R'))) {
 if(is.call(expr)&&identical(expr[[1]],as.name('<-'))&&is.symbol(expr[[2]])&&
    as.character(expr[[2]])=='audit_candidate_layout') eval(expr)
}
objects <- c('01_species_topology','03_relative_composition','05_top12_model_heatmap',
             '17_RepeatMasker_divergence','12_window_density','15_gene_regions','22_TE_gene_density_scatter')
inputs <- file.path(gallery,'plot_objects',paste0(objects,'.rds'))
input_hashes <- tools::md5sum(inputs)
plots <- lapply(inputs,readRDS); names(plots) <- LETTERS[1:7]
original_data <- lapply(plots,function(p)list(data=p$data,layers=lapply(p$layers,function(l)l$data)))

# C统一采用增强明暗的红色连续色阶，不作逐行/逐列标准化，不裁掉低值。
# 保留log10(1+bp/Mb)数值和完整范围，颜色节点是全热图共同使用的单调映射。
max_value <- max(plots$C$data$display,na.rm=TRUE)
stopifnot(min(plots$C$data$display,na.rm=TRUE)>=0,is.finite(max_value),max_value>0)
stopifnot(all(is.finite(plots$C$data$value)),all(plots$C$data$value>=0),
          isTRUE(all.equal(plots$C$data$display,log10(1+plots$C$data$value))))
colour_positions <- c(0,.60,.82,1)
heat_colours <- c('#FFFFFF','#FCE4E1','#DD3125','#8B1510')
plots$C <- plots$C + scale_fill_gradientn(colours=heat_colours,values=colour_positions,
 limits=c(0,max_value),breaks=0:4,name='log10(1 + coverage [bp/Mb])')+
 guides(fill=guide_colourbar(title.position='top',display='rectangles',nbin=256,
                            barwidth=unit(70,'mm'),barheight=unit(4,'mm')))+
 facet_grid(.~superfamily,scales='free_x',space='free_x',
  labeller=as_labeller(c(Gypsy='Gypsy',Copia='Copia',Mutator='Mutator',L1='L1',
                         'LTR-unknown'='Unknown\nLTR',Unclassified='Unclass.')))+
 theme(strip.text=element_text(size=7,angle=0),axis.text.x=element_text(angle=55,hjust=1,vjust=1))
colour_note <- data.frame(value=colour_positions*max_value,relative_position=colour_positions,hex=heat_colours)
write.table(colour_note,file.path(out,'C_colour_mapping.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

# 调整局部文字与空白，使下排三个面板保持可读；不添加解释性标题。
plots <- lapply(plots,function(p) p+theme(plot.title=element_blank(),plot.subtitle=element_blank(),
 plot.margin=margin(4,4,3,4,unit='mm'),legend.box.margin=margin(2,0,0,0,unit='mm'),
 plot.background=element_rect(fill='white',colour=NA)))
width_mm <- 360; height_mm <- 390
stem <- 'Figure1_AB_CD_EFG'

# 核对每个面板的底表和各层数据逐项相同，防止颜色或布局修改波及统计。
new_data <- lapply(plots,function(p)list(data=p$data,layers=lapply(p$layers,function(l)l$data)))
stopifnot(identical(original_data,new_data),identical(input_hashes,tools::md5sum(inputs)))
jsonlite::write_json(list(data_unchanged=TRUE,source_rds_unchanged=TRUE,
 layout='AB / CD / EFG',width_mm=width_mm,height_mm=height_mm,
 heatmap_transform='Original log10(1+coverage) retained; no row/column standardization; no clipping',
 colour_values=colour_positions*max_value,colours=heat_colours,
 originals=data.frame(path=inputs,md5=unname(input_hashes))),
 file.path(qa_dir,'revision_contract.json'),pretty=TRUE,auto_unbox=TRUE)

# 每一行独立排版，避免第二行的分面列数改变第一/第三行的宽度。
# 对同一行每个gtable的绘图区外边距作等量补齐，保持绘图区等高、等宽和等间距。
row_members <- list(c('A','B'),c('C','D'),c('E','F','G'))
row_heights <- height_mm*c(1,1.12,1)/3.12
probe <- file.path(qa_dir,'layout_probe.pdf')
grDevices::cairo_pdf(probe,width=width_mm/25.4,height=height_mm/25.4,family='Arial')
grobs <- lapply(plots,ggplotGrob)
outer_edges <- function(g) {
 panels<-g$layout[grepl('^panel($|-)',g$layout$name),]
 c(left=convertWidth(sum(g$widths[seq_len(min(panels$l)-1)]),'mm',TRUE),
   right=convertWidth(sum(g$widths[seq(max(panels$r)+1,length(g$widths))]),'mm',TRUE))
}
horizontal_target<-apply(do.call(rbind,lapply(grobs,outer_edges)),2,max)
for (members in row_members) {
 edges <- lapply(grobs[members],function(g){
  panels<-g$layout[grepl('^panel($|-)',g$layout$name),]
  c(left=convertWidth(sum(g$widths[seq_len(min(panels$l)-1)]),'mm',TRUE),
    right=convertWidth(sum(g$widths[seq(max(panels$r)+1,length(g$widths))]),'mm',TRUE),
    top=convertHeight(sum(g$heights[seq_len(min(panels$t)-1)]),'mm',TRUE),
    bottom=convertHeight(sum(g$heights[seq(max(panels$b)+1,length(g$heights))]),'mm',TRUE))
 })
 target<-apply(do.call(rbind,edges),2,max)
 target[c('left','right')]<-horizontal_target
 for (j in seq_along(members)) {
  key<-members[j]; delta<-target-edges[[j]];g<-grobs[[key]]
  g<-gtable::gtable_add_cols(g,unit(delta['left'],'mm'),pos=0)
  g<-gtable::gtable_add_cols(g,unit(delta['right'],'mm'),pos=-1)
  g<-gtable::gtable_add_rows(g,unit(delta['top']+5,'mm'),pos=0)
  g<-gtable::gtable_add_rows(g,unit(delta['bottom'],'mm'),pos=-1)
  grobs[[key]]<-g
 }
}
dev.off()

draw_page <- function(measure=FALSE) {
 grid.newpage();top<-height_mm;measured<-list()
 for (i in seq_along(row_members)) {
  members<-row_members[[i]];cw<-width_mm/length(members);rh<-row_heights[i]
  for (j in seq_along(members)) {
   key<-members[j]; vpname<-paste0('cell_',key)
   pushViewport(viewport(x=unit((j-1)*cw,'mm'),y=unit(top,'mm'),
                         width=unit(cw,'mm'),height=unit(rh,'mm'),just=c('left','top'),name=vpname))
   grid.draw(grobs[[key]]);upViewport(0)
   grid.text(key,x=unit((j-1)*cw+2,'mm'),y=unit(top-2,'mm'),just=c('left','top'),
             gp=gpar(fontfamily='Arial',fontsize=12,fontface='bold'))
  }
  top<-top-rh
 }
 if(measure) {
  grid.force();listing<-grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)
  for(key in LETTERS[1:7]) {
   selected<-which(grepl(paste0('cell_',key,'::'),listing$vpPath,fixed=TRUE)&
                  grepl('^panel(-[0-9]+)*\\.[0-9]+-',listing$name))
   stopifnot(length(selected)>0)
   boxes<-lapply(selected,function(k){
    path<-c(strsplit(listing$vpPath[k],'::',fixed=TRUE)[[1]],listing$name[k]);path<-path[path!='ROOT']
    upViewport(0);downViewport(do.call(vpPath,as.list(path)))
    lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE)
    hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE);upViewport(0)
    c(lo$x,lo$y,hi$x,hi$y)*72
   })
   b<-do.call(rbind,boxes)
   measured[[key]]<-list(bbox_pt=c(min(b[,1]),min(b[,2]),max(b[,3]),max(b[,4])),facets=boxes)
  }
 }
 invisible(measured)
}
# 用最终整页Cairo设备测量真实viewport，再执行原始对齐审计；不放宽1.5pt阈值。
grDevices::cairo_pdf(probe,width=width_mm/25.4,height=height_mm/25.4,family='Arial')
measured<-draw_page(TRUE);dev.off()
panels<-list()
for(i in seq_along(row_members))for(j in seq_along(row_members[[i]])){
 key<-row_members[[i]][j];span<-6/length(row_members[[i]])
 panels[[length(panels)+1]]<-list(id=key,bbox_pt=measured[[key]]$bbox_pt,grid_id='page',row_start=i-1,row_stop=i,col_start=(j-1)*span,col_stop=j*span)
}
manifest<-list(schema_version=1,backend='R final-page resolved grid viewports',
 figure=list(width_pt=width_mm/25.4*72,height_pt=height_mm/25.4*72),panels=panels)
layout_path<-file.path(qa_dir,paste0(stem,'.alignment-layout.json'))
jsonlite::write_json(manifest,layout_path,pretty=TRUE,auto_unbox=TRUE,digits=NA)
run_qa('audit_panel_alignment.py',c(layout_path,'--json-out',file.path(qa_dir,paste0(stem,'.alignment.json')),'--strict'))
# 同时核对C内部所有分面，不用外包围框代替分面实际检查。
counts<-as.integer(table(plots$C$data$superfamily));stops<-cumsum(counts);starts<-c(0,head(stops,-1))
c_panels<-lapply(seq_along(measured$C$facets),function(k)list(id=paste0('C-',k),
 bbox_pt=measured$C$facets[[k]],grid_id='C_facets',row_start=0,row_stop=1,col_start=starts[k],col_stop=stops[k]))
c_manifest<-manifest;c_manifest$panels<-c_panels
c_path<-file.path(qa_dir,'C_facets.alignment-layout.json')
jsonlite::write_json(c_manifest,c_path,pretty=TRUE,auto_unbox=TRUE,digits=NA)
run_qa('audit_panel_alignment.py',c(c_path,'--json-out',file.path(qa_dir,'C_facets.alignment.json'),'--strict'))
export_plot <- function(p,prefix,w,h) {
 svglite::svglite(paste0(prefix,'.svg'),width=w/25.4,height=h/25.4,bg='white');print(p);dev.off()
 grDevices::cairo_pdf(paste0(prefix,'.pdf'),width=w/25.4,height=h/25.4,family='Arial',bg='white');print(p);dev.off()
 ragg::agg_png(paste0(prefix,'.png'),width=w,height=h,units='mm',res=300,background='white');print(p);dev.off()
}
prefix<-file.path(out,stem)
svglite::svglite(paste0(prefix,'.svg'),width=width_mm/25.4,height=height_mm/25.4,bg='white');draw_page();dev.off()
grDevices::cairo_pdf(paste0(prefix,'.pdf'),width=width_mm/25.4,height=height_mm/25.4,family='Arial',bg='white');draw_page();dev.off()
ragg::agg_png(paste0(prefix,'.png'),width=width_mm,height=height_mm,units='mm',res=300,background='white');draw_page();dev.off()
saveRDS(grobs,file.path(out,paste0(stem,'_grobs.rds')))
saveRDS(plots$C,file.path(out,'Panel_C_contrast.rds'))
audit_rendered_text(file.path(out,paste0(stem,'.pdf')),stem)
audit_collisions_cairo(file.path(out,paste0(stem,'.pdf')),stem)
for (i in seq_along(plots)) {
 tag <- LETTERS[i]; w <- if(i<=4)180 else 120; h <- if(i==3)140 else 120
 export_plot(plots[[i]],file.path(out,'panels',paste0('Panel_',tag)),w,h)
}
message('Layout revision exported: ',out)
