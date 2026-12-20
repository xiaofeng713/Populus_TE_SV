suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(grid);library(jsonlite)})
original <- 'C:/Users/xiaoy/.codex/visualizations/2026/11/10/01a1c5b1-4089-7cc3-818a-45e11167f31a/revision_v2/Figure3'
out <- original
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fmt_n <- function(x) ifelse(x>=1e9,sprintf('%.3fG',x/1e9),ifelse(x>=1e7,sprintf('%.1fM',x/1e6),format(x,big.mark=',',trim=TRUE)))
obj <- function(n) readRDS(file.path(original,'objects',paste0(n,'.rds')))
A<-obj('A_landscape');B<-obj('B_class_measures');C<-obj('C_class_by_svtype');D<-obj('D_te_group');E<-obj('E_material');F<-obj('F_breakpoint');G<-obj('G_cases')
bottom <- theme(legend.position='bottom',legend.direction='horizontal',legend.text=element_text(size=6),legend.title=element_blank(),plot.title=element_text(size=9,face='bold'),plot.margin=margin(3,4,3,4,'pt'))
B <- B+labs(title='B')+bottom+guides(fill=guide_legend(ncol=1,byrow=TRUE))
C <- C+labs(title='C')+bottom+guides(fill=guide_legend(ncol=1,byrow=TRUE))
C <- C+scale_x_discrete(labels=c(DEL='DEL',CXSV='CXSV',INS='INS\n(pure)',INS_replacement='INS\n(repl.)'))
E <- E+labs(title='E',x='Classified records (%)')+bottom+guides(fill=guide_legend(ncol=1,byrow=TRUE))
E <- E+scale_x_continuous(limits=c(0,1.40),breaks=c(0,.5,1),labels=c('0','50','100'),expand=c(0,0))
D1<-D[[1]]+labs(title='D',x='Supported sequence (Mb)')+theme(plot.title=element_text(size=9,face='bold'))
D1$data$lab <- sub(' .*','',D1$data$lab)
D1 <- D1+scale_y_discrete(labels=c(LTR='LTR',LINE='LINE',SINE='SINE',Helitron='Helitron',`Other DNA transposon`='Other DNA',`Unclassified TE`='Unclass.'))
D2<-D[[2]]+bottom+guides(fill=guide_colorbar(direction='horizontal',barwidth=unit(32,'mm'),barheight=unit(2.5,'mm'),title.position='top'))
D2<-D2+theme(legend.title=element_text(size=5.5),legend.text=element_text(size=5.5))
D2<-D2+scale_y_discrete(labels=c(single_element_boundary='SEB',partial_element='PE',multi_element_segment='MES',te_within_larger_event='TWL',no_qualifying_element='NQE'))+
 scale_x_discrete(labels=c(LTR='LTR',LINE='LINE',SINE='SINE',Helitron='Helitron',`Other DNA transposon`='DNA',`Unclassified TE`='Uncl.'))+
 theme(axis.text.x=element_text(angle=60,hjust=1,size=5.2))
D<-(D1/D2)+plot_layout(heights=c(0.9,1.1))
# D contains two data tracks. Its whole plotting group shares the row envelope
# with B/C/E; internal track heights are intentionally not identical to them.
row<-wrap_plots(B,C,D,E,nrow=1,widths=c(1,1,1,1))
F[[1]] <- F[[1]] + theme(legend.position='bottom',legend.direction='horizontal',legend.title=element_blank())
fig<-wrap_plots(A,row,F,G,ncol=1,heights=c(64,118,90,60))
font_floor <- function(p){
 if(!is.null(p$patches$plots))p$patches$plots<-lapply(p$patches$plots,font_floor)
 for(i in seq_along(p$layers))if(inherits(p$layers[[i]]$geom,'GeomText')){
  z<-p$layers[[i]]$aes_params$size
  if(is.numeric(z)&&length(z)==1&&z<1.85)p$layers[[i]]$aes_params$size<-1.85
 }
 p
}
fig<-font_floor(fig)
W<-210;H<-340
ggsave(file.path(out,'Figure3_assembled.png'),fig,width=W,height=H,units='mm',dpi=400,device=ragg::agg_png,bg='white',limitsize=FALSE)
ggsave(file.path(out,'Figure3_assembled.pdf'),fig,width=W,height=H,units='mm',device=cairo_pdf,bg='white',limitsize=FALSE)
ggsave(file.path(out,'Figure3_assembled.svg'),fig,width=W,height=H,units='mm',device=svglite::svglite,bg='white',limitsize=FALSE)
saveRDS(fig,file.path(out,'figure.rds'))
cat('Rendered revised scope: A / B C D E / F / G; 210 x 340 mm\n')
