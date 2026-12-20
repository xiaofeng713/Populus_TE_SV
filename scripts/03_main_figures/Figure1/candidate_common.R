# 21类候选图共享配置：R绘图、Arial、可编辑文字；红橙为主，不改原始生物学数据。
suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
options(encoding="UTF-8")
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid)})
root <- "A:/Populus_TE"
out <- file.path(root, "09_Analysis_Results/Part1_Candidate_Gallery")
figure_dir <- file.path(out,"figures"); qa_dir <- file.path(out,"qa")
report_dir <- file.path(out,"reports"); data_dir <- file.path(out,"source_data")
for (d in c(figure_dir,qa_dir,report_dir,data_dir)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
te_palette <- c("Gypsy"="#DD3125","Copia"="#F88302","Other LTR"="#564D86",
 "Helitron"="#07B292","TIR"="#56B2C7","LINE"="#E48D86","SINE"="#96D7B9",
 "Unclassified"="#CCCCCC","Class overlap"="#FBBF80","Non-TE / unannotated"="#FFFFFF")
te_levels <- names(te_palette)
coverage_colours <- c("#FFFFFF","#E48D86","#DD3125")
accent_red <- "#DD3125"; accent_orange <- "#F88302"
theme_candidate <- function(base_size=8) {
 theme_classic(base_size=base_size,base_family="Arial")+
 theme(plot.title=element_blank(),plot.subtitle=element_blank(),
  legend.position="bottom",legend.title=element_text(size=8),legend.text=element_text(size=7),
  axis.text=element_text(size=7,colour="black"),axis.title=element_text(size=8),
  plot.margin=margin(5,6,5,5,unit="mm"),panel.grid=element_blank())
}
theme_set(theme_candidate())
skill_dir <- "C:/Users/xiaoy/.codex/skills/nature-figure"
python_qa <- "E:/forge/python.exe"
source(file.path(skill_dir,"scripts/panel_alignment.R"))
# 仅载入原来已核查过的QA函数定义，不执行旧图绘制，不改动技能安装目录。
qa_functions <- c("run_qa","audit_rendered_text","audit_collisions_cairo","audit_alignment")
for (expr in parse(file.path(root,"10_Scripts/TE/part1_plot.R"))) {
 if (is.call(expr) && identical(expr[[1]],as.name("<-")) && is.symbol(expr[[2]]) &&
     as.character(expr[[2]]) %in% qa_functions) eval(expr)
}
save_candidate <- function(plot, filename, width_mm=183, height_mm=130, composite=inherits(plot,"patchwork")) {
 stopifnot(grepl("^[0-9]{2}_",filename))
 if (composite) audit_alignment(plot,filename,width_mm,height_mm)
 prefix <- file.path(figure_dir,filename)
 dir.create(file.path(out,"plot_objects"),showWarnings=FALSE)
 saveRDS(plot,file.path(out,"plot_objects",paste0(filename,".rds")))
 svglite::svglite(paste0(prefix,".svg"),width=width_mm/25.4,height=height_mm/25.4,bg="white")
 print(plot);dev.off()
 grDevices::cairo_pdf(paste0(prefix,".pdf"),width=width_mm/25.4,height=height_mm/25.4,family="Arial",bg="white")
 print(plot);dev.off()
 ragg::agg_png(paste0(prefix,".png"),width=width_mm,height=height_mm,units="mm",res=300,background="white")
 print(plot);dev.off()
 audit_rendered_text(paste0(prefix,".pdf"),filename)
 audit_collisions_cairo(paste0(prefix,".pdf"),filename)
}
read_candidate <- function(name) read.delim(file.path(data_dir,name),check.names=FALSE,stringsAsFactors=FALSE,quote="")
read_part1 <- function(name) read.delim(file.path(root,"09_Analysis_Results/Part1_TE_Landscape/source_data",name),check.names=FALSE,stringsAsFactors=FALSE,quote="")
# 所有物种纵向展示共用现有树的可见顺序（树tip序号从下往上）。
tree_order_bottom <- ape::read.tree(file.path(root,"05_Orthology/OrthoFinder/Results_Oct20/Species_Tree/SpeciesTree_rooted.txt"))$tip.label
tree_order_bottom <- tree_order_bottom[tree_order_bottom!="OUT_Spur"]
tree_order_top <- rev(tree_order_bottom)
stopifnot(length(tree_order_top)==27,!anyDuplicated(tree_order_top))
write.table(data.frame(top_to_bottom=seq_along(tree_order_top),unit_id=tree_order_top),
 file.path(data_dir,"00_tree_display_order.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
model_display <- function(ids) {
 map <- read_candidate("family_model_names.tsv")
 map <- unique(map[map$library_namespace=="Populus",c("family_model_id","display_name")])
 ans <- map$display_name[match(ids,map$family_model_id)]
 if (anyNA(ans)) stop("家族模型显示名称缺失")
 ans
}
# R在最终尺寸Cairo设备上测量实际panel viewport；兼容分面与patchwork。
audit_candidate_layout <- function(plot,name,width_mm,height_mm) {
 probe<-tempfile(fileext='.pdf');grDevices::cairo_pdf(probe,width=width_mm/25.4,height=height_mm/25.4,family='Arial')
 on.exit({if(dev.cur()>1)dev.off();unlink(probe)},add=TRUE)
 grob<-if(inherits(plot,'patchwork'))patchwork::patchworkGrob(plot) else ggplotGrob(plot)
 grid.newpage();grid.draw(grob);grid.force()
 entries<-grob$layout[grepl('^panel(-[0-9]+)*$',grob$layout$name),,drop=FALSE]
 entries<-entries[order(entries$t,entries$l),];panels<-list()
 vps<-grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)$name
 for(i in seq_len(nrow(entries))){r<-entries[i,];vp<-sprintf('%s.%d-%d-%d-%d',r$name,r$t,r$r,r$b,r$l);stopifnot(vp %in% vps);seekViewport(vp)
  lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE);upViewport(0)
  panels[[i]]<-list(id=r$name,bbox_pt=c(lo$x,lo$y,hi$x,hi$y)*72,grid_id='candidate',row_start=r$t-1,row_stop=r$b,col_start=r$l-1,col_stop=r$r)
 }
 dev.off()
 # 不同生物学信息的非等宽布局，以及按模型数分配的超家族块，不要求等宽。
 exemptions<-lapply(panels,function(p)list(panels=p$id,checks='panel-width',reason='Intentional unequal panel widths: family blocks proportional to model count or mixed-modality composite.'))
 layout<-list(schema_version=1,backend='R resolved Cairo grid viewports',figure=list(width_pt=width_mm/25.4*72,height_pt=height_mm/25.4*72),panels=panels,exemptions=exemptions)
 file<-file.path(qa_dir,paste0(name,'.alignment-layout.json'));jsonlite::write_json(layout,file,auto_unbox=TRUE,pretty=TRUE,digits=NA)
 run_qa('audit_panel_alignment.py',c(file,'--json-out',file.path(qa_dir,paste0(name,'.alignment.json')),'--strict'))
}
