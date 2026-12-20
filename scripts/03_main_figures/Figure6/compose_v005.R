# Share all vertical gtable bands but keep the actual panel a flexible row.
aligned_matrix_row <- function(plots) {
  grDevices::cairo_pdf(tmp <- tempfile(fileext = ".pdf"), 210/25.4, 85/25.4, family = "Arial")
  on.exit({dev.off(); unlink(tmp)})
  gs <- lapply(plots, ggplotGrob)
  rows <- lapply(gs, function(g) g$layout[g$layout$name == "panel", c("t","b")])
  stopifnot(all(vapply(rows,nrow,integer(1)) == 1L),
            all(vapply(rows,function(d) d$t == d$b && d$t == rows[[1]]$t,logical(1))),
            length(unique(lengths(lapply(gs,function(g) g$heights)))) == 1L)
  hh <- do.call(unit.pmax,lapply(gs,function(g) g$heights))
  hh[rows[[1]]$t] <- unit(1,"null")
  lapply(gs,function(g) {g$heights <- hh; g})
}
matrow <- aligned_matrix_row(list(DI=di,DC=dc))
tagtheme <- theme(plot.margin=margin(0,0,0,0,"pt"),plot.background=element_blank())
DS <- (si | sc) + plot_layout(guides="collect") + plot_annotation(theme=tagtheme) &
  theme(legend.position="bottom",plot.background=element_blank(),legend.box.spacing=unit(2,"pt"))

# E reads exact supplied rates; cumulative positions are only drawing geometry.
enew <- function(f) fread(file.path(NEW_DATA,f),encoding="UTF-8")
ld <- enew("E_Plas26_density_long.tsv"); lc <- enew("E_Plas26_coverage_long.tsv")
ep <- enew("E_Plas26_pairs.tsv")
stopifnot(nrow(ep) == 26L, all(ep$reference == "PlasH1"), nrow(ld) == 260L, nrow(lc) == 78L,
          setequal(ep$query,setdiff(U$assembly_code,"PlasH1")),
          uniqueN(ep$pair_id) == 26L, all(ep$pair_id %in% D[method == "existing_PAF", pair_id]))
ops <- c("substitution","anchored_indel")
cats <- c("te_true_supported","te_sv_remaining","other_sv","sv_unresolved","unrecorded")
catcols <- setNames(c("#DD3125","#E48D86","#F88302","#90BFDB","#CCCCCC"),cats)
catlabs <- setNames(c("TE-supported within TE-associated SV","Other within TE-associated SV",
  "Other recorded SV","Unresolved SV status","Not overlapping recorded SVs"),cats)
ccat <- c("paired_bp","anchored_internal_indel_bp","unpaired_unresolved_bp")
ccols <- setNames(c("#378DBE","#07B292","#E5E5E5"),ccat)
clabs <- setNames(c("Paired","Anchored internal indel","Unpaired or unresolved"),ccat)
ETH <- th + theme(legend.text=element_text(size=5.7),legend.position="bottom",
  legend.direction="horizontal",legend.key.width=unit(3.7,"mm"),
  legend.key.height=unit(2.6,"mm"),legend.spacing.x=unit(1.8,"mm"),
  legend.box.spacing=unit(1,"pt"),plot.margin=margin(1,6,2,4,"pt"),plot.background=element_blank())

make_E <- function(dens,cov,pair) {
  p <- copy(pair)[order(query_tree_order)]
  n <- nrow(p); q <- p$query
  stopifnot(uniqueN(p$reference) == 1L, uniqueN(q) == n,
            identical(q,U[assembly_code %chin% q,assembly_code]),
            setequal(dens$pair_id,p$pair_id),setequal(cov$pair_id,p$pair_id))
  d <- copy(dens)[, qx := match(query,q)]
  c <- copy(cov)[, qx := match(query,q)]
  stopifnot(!anyNA(d$qx),!anyNA(c$qx),all(d$denominator_reason == "none"),all(c$denominator_reason == "none"),
            all(d$denominator_field == ifelse(d$operation == ops[1],"A","window_bp")),
            all(d$denominator_bp > 0),all(c$denominator_bp > 0),
            all(c$component_order == match(c$component,ccat)),all(d$segment_order == match(d$segment,cats)),
            nrow(d) == 10L*n,nrow(c) == 3L*n,
            uniqueN(d,by=c("pair_id","operation","segment")) == nrow(d),
            uniqueN(c,by=c("pair_id","component")) == nrow(c))
  setorder(d,qx,operation,segment_order)
  setorder(c,qx,component_order)
  d[, ymax := cumsum(rate_per_1000),by=.(pair_id,operation)]
  d[, ymin := ymax-rate_per_1000]
  c[, ymax := 100*cumsum(proportion),by=pair_id]
  c[, ymin := ymax-100*proportion]
  totals <- d[segment_order == 5L]
  stopifnot(all(abs(totals[operation == ops[1],ymax] - p$substitution_per_1000) < 1e-9),
            all(abs(totals[operation == ops[2],ymax] - p$anchored_indel_per_1000) < 1e-9),
            all(abs(c[component_order == 3L,ymax] - 100) < 1e-9))
  ex <- function() scale_x_continuous(limits=c(.5,n+.5),breaks=seq_len(n),labels=q,expand=c(0,0))

  # Use the operation-specific difference count, not either density
  # denominator, for the central paired proportions.
  sh <- d[, .(query=unique(query),qx=unique(qx),
              te_associated_count=sum(count[segment_order <= 2L]),
              all_difference_count=sum(count)),by=.(pair_id,operation)]
  stopifnot(nrow(sh)==2L*n,all(sh$all_difference_count>0),
            all(d[, .(ok=unique(total_operation_count)==sum(count)),by=.(pair_id,operation)]$ok))
  sh[, percent := 100*te_associated_count/all_difference_count]
  setorder(sh,qx,operation)
  fwrite(sh[,.(pair_id,query,tree_rank=qx,operation,te_associated_count,all_difference_count,percent)],
    file.path(MAP,"E_Plas26_TE_associated_shares.tsv"),sep="\t")
  ey <- function() scale_y_reverse(limits=c(n+.5,.5),expand=c(0,0))
  ex2 <- function(lim,br,left) {
    if(left) scale_x_reverse(limits=rev(lim),breaks=br,expand=c(0,0))
    else scale_x_continuous(limits=lim,breaks=br,expand=c(0,0))
  }
  eth2 <- th + theme(plot.background=element_blank(),plot.margin=margin(0,5,0,5,"pt"),
    axis.line.y=element_blank(),axis.text.y=element_blank(),axis.ticks.y=element_blank(),
    axis.title.x=element_text(size=5.8,margin=margin(t=2,unit="pt")))
  side <- function(op,xlab,lim,br,left) {
    z <- d[d$operation == op]
    g <- ggplot(z) + geom_vline(xintercept=br,colour="#E9E9E9",linewidth=.18) +
      geom_rect(aes(xmin=ymin,xmax=ymax,ymin=qx-.36,ymax=qx+.36,fill=segment)) +
      ex2(lim,br,left) + ey() +
      scale_fill_manual(values=catcols,labels=catlabs,breaks=cats,guide=guide_legend(nrow=1)) +
      labs(x=xlab,y=NULL) + eth2 + theme(legend.position="none")
    v <- ggplot_build(g)$data[[2L]]
    stopifnot(nrow(v)==5L*n,all(is.finite(v$xmax)),all(is.finite(v$xmin)))
    g
  }
  a <- side(ops[1],"Per 1,000 paired ACGT columns",c(0,60),c(0,20,40,60),TRUE)
  b <- side(ops[2],"Per 1,000 observed ACGT bases",c(0,25),c(0,10,20),FALSE)
  center <- function(op,left) {
    z <- sh[sh$operation == op]
    g <- ggplot(z) + geom_vline(xintercept=0,colour="#E9E9E9",linewidth=.18) +
      geom_rect(aes(xmin=0,xmax=percent,ymin=qx-.33,ymax=qx+.33),fill="#DD3125") +
      geom_text(aes(x=percent+2.7,y=qx,label=sprintf("%.1f",percent)),family="Arial",size=1.93,
        hjust=if(left) 1 else 0,colour="#252525") +
      ex2(c(0,75),c(0,25,50,75),left) + ey() + labs(x=NULL,y=NULL) + eth2
    v <- ggplot_build(g)$data[[2L]]
    stopifnot(nrow(v)==n,all(abs(abs(v$xmax-v$xmin)-z$percent)<1e-10))
    g
  }
  labels <- ggplot(data.table(query=q,qx=seq_len(n))) +
    geom_text(aes(x=0,y=qx,label=query),family="Arial",size=2.05,colour="#222222") +
    scale_x_continuous(limits=c(-1,1),expand=c(0,0)) + ey() + theme_void(base_family="Arial") +
    theme(plot.margin=margin(0,0,0,0,"pt"))
  eg <- aligned_matrix_row(list(a,center(ops[1],TRUE),labels,center(ops[2],FALSE),b))
  ttl <- function(s,bold=FALSE) textGrob(s,gp=gpar(fontfamily="Arial",fontsize=6.3,
    fontface=if(bold) "bold" else "plain",col="#252525"))
  grDevices::cairo_pdf(tmp <- tempfile(fileext=".pdf"),210/25.4,80/25.4,family="Arial")
  legend <- tryCatch({
    gt <- ggplotGrob(a + theme(legend.position="bottom",
      legend.key.width=unit(3.7,"mm"),legend.key.height=unit(2.6,"mm"),
      legend.spacing.x=unit(1.8,"mm"),legend.text=element_text(size=5.7)))
    i <- which(gt$layout$name=="guide-box-bottom")
    stopifnot(length(i)==1L,!inherits(gt$grobs[[i]],"zeroGrob"))
    gt$grobs[[i]]
  },finally={dev.off();unlink(tmp)})
  epanel <- combine_grid(c(54,43,16,43,54),c(5,5,82,8),
    list(shareTitle=ttl("TE-associated SV (% of differences)",TRUE),
      dlt=ttl("Substitution density",TRUE),slt=ttl("Substitutions"),qt=ttl("Query",TRUE),
      srt=ttl("Anchored indels"),drt=ttl("Anchored internal indel density",TRUE),
      dl=eg[[1]],sl=eg[[2]],query=eg[[3]],sr=eg[[4]],dr=eg[[5]],densityKey=legend),
    c(1,rep(2,5),rep(3,5),4),c(2,1:5,1:5,1),c(4,1:5,1:5,5))
  cv <- ggplot(c) + geom_rect(aes(xmin=qx-.38,xmax=qx+.38,ymin=ymin,ymax=ymax,fill=component)) +
    ex() + scale_y_continuous(limits=c(0,100+1e-8),breaks=c(0,50,100),expand=c(0,0)) +
    scale_fill_manual(values=ccols,labels=clabs,breaks=ccat,guide=guide_legend(nrow=1)) +
    labs(x="Query assembly",y="Observed ACGT (%)") + ETH +
    theme(axis.text.x=element_text(size=5.8,angle=55,hjust=1),axis.ticks.x=element_blank())
  z <- ggplot_build(cv)$data[[1L]]
  stopifnot(nrow(z) == 3L*n,all(is.finite(z$ymin)),all(is.finite(z$ymax)))
  list(main=epanel,coverage=cv)
}
Eblock <- make_E(ld,lc,ep)
header <- function(ref,tag=NULL) {
  lab <- textGrob(ref,x=unit(if(is.null(tag)) 2 else 20,"pt"),y=unit(1,"npc")-unit(1,"pt"),
    just=c("left","top"),gp=gpar(fontfamily="Arial",fontsize=8,fontface="bold"))
  if(is.null(tag)) lab else grobTree(blank_tag(tag),lab)
}

# A gets the largest share for two tracks and nine oriented-gene landmarks;
# B has five labels; C keeps 5 labeled cells per row.
abcw <- c(A=94,B=44,C=72)
abc_h <- 65
FA <- figA + plot_annotation(title=NULL,theme=tagtheme)
at <- FA[[1]]
txt <- which(vapply(at$layers,function(x) inherits(x$geom,"GeomText"),logical(1)))
stopifnot(length(txt)==1L,nrow(at$layers[[txt]]$data)==3L)
at$layers[[txt]]$data$x[3L] <- 135
FA[[1]] <- at
FA[[2]] <- FA[[2]] + guides(colour=guide_legend(nrow=2,byrow=TRUE),
                            linetype=guide_legend(nrow=2,byrow=TRUE))
FB <- figB + labs(title=NULL)
FC <- combine_grid(abcw["C"],c(abc_h-7,7),list(Cdata=figC+labs(title=NULL),Ckey=keyC),
                   1:2,c(1,1))
abc_core <- list(A=FA,B=FB,C=FC)

envelope <- function(d,id) {
  a <- d[slot == id & grepl("^panel",name)]
  # C has a separate key gtable which is not a data rectangle.
  if(id == "C") a <- a[grepl("::slot-Cdata\\.",path)]
  stopifnot(nrow(a)==if(id=="A") 2L else 1L)
  c(min(a$l),min(a$b),max(a$r),max(a$t))
}
probe <- combine_grid(abcw,abc_h,abc_core,rep(1,3),1:3)
mm_per_pt <- 25.4/72
pd <- measure_drawn(probe,sum(abcw),abc_h)
abc_box <- lapply(names(abcw),function(id) envelope(pd,id))
names(abc_box) <- names(abcw)
outer <- take_boxes(pd[grepl("^slot-[ABC]\\.",name)],names(abcw))
# A/B gtable margins stay fixed as the flexible data row grows.
# For C, add the same growth to its data row without growing its key band.
top_space <- sapply(names(abcw),function(id) outer[[id]][4]-abc_box[[id]][4])*mm_per_pt
bottom_space <- sapply(names(abcw),function(id) abc_box[[id]][2]-outer[[id]][2])*mm_per_pt
data_h <- max(sapply(abc_box,function(x) x[4]-x[2]))*mm_per_pt
slot_h <- data_h+top_space+bottom_space
abc_h_total <- 4+data_h+max(top_space)+max(bottom_space)
abc_core$C <- combine_grid(abcw["C"],c(slot_h["C"]-7,7),
  list(Cdata=figC+labs(title=NULL),Ckey=keyC),1:2,c(1,1))
abc <- lapply(names(abcw),function(id) {
  hh <- c(4,max(top_space)-top_space[id],slot_h[id],max(bottom_space)-bottom_space[id])
  combine_grid(abcw[id],hh,setNames(list(blank_tag(id),abc_core[[id]]),c("tag",paste0(id,"core"))),c(1,3),c(1,1))
})
names(abc) <- names(abcw)

rho_grob <- function(metric_id) {
  r <- fits[metric == metric_id][order(method),rho]
  lbl <- c("Spearman \u03c1:",sprintf("Whole-genome %.3f",r[1]),sprintf("Local %.3f",r[2]))
  grobTree(textGrob(lbl,x=unit(c(.20,.39,.65),"npc"),y=unit(.43,"npc"),hjust=0,
    gp=gpar(fontfamily="Arial",fontsize=6,col=c("#252525",unname(TREND)))))
}
W <- 210; EH <- 100; MH <- 79; SH <- 47; CH <- 46
PANEL <- file.path(OUT,"panels")
SUP <- file.path(OUT,"supplement_candidates")
for (id in names(abcw)) render_plot(abc[[id]],file.path(PANEL,id),abcw[id],abc_h_total)
DM <- combine_grid(c(28,77,77,28),MH,list(DI=matrow$DI,DC=matrow$DC),c(1,1),c(2,3))
DR <- combine_grid(c(105,105),4,list(rI=rho_grob(metrics[1]),rC=rho_grob(metrics[2])),c(1,1),c(1,2))
dh <- c(4,MH,7,4,SH)
Dparts <- list(Dtag=blank_tag("D"),DM=DM,DK=keyD,DR=DR,DS=DS)
Dtogether <- combine_grid(W,dh,Dparts,seq_along(dh),rep(1,length(dh)))
render_plot(Dtogether,file.path(PANEL,"D"),W,sum(dh))
Estand <- combine_grid(W,c(5,EH),list(Etag=header("PlasH1","E"),E=Eblock$main),1:2,c(1,1))
render_plot(Estand,file.path(PANEL,"E"),W,5+EH)
cov_stand <- combine_grid(W,c(5,CH),list(title=header("PlasH1 promoter coverage"),cov=Eblock$coverage),1:2,c(1,1))
render_plot(cov_stand,file.path(SUP,"Promoter_coverage_PlasH1"),W,5+CH)

hs <- c(abc_h_total,3,dh,3,5,EH)
parts <- c(abc,Dparts,list(Etag=header("PlasH1","E"),E=Eblock$main))
fig <- combine_grid(abcw,hs,parts,c(1,1,1,3:7,9,10),c(1:3,rep(1,7)),c(1:3,rep(3,7)))
w <- sum(abcw); h <- sum(hs)
stopifnot(w == 210)
dims <- measure_drawn(fig,w,h)
fwrite(dims,file.path(QA,"alignment_rectangles.tsv"),sep="\t")
p <- dims[grepl("^panel",name)]
abcs <- setNames(lapply(names(abcw),function(id) envelope(dims,id)),names(abcw))
edge_delta <- function(j) diff(range(vapply(abcs,function(x) x[j],numeric(1))))
stopifnot(edge_delta(2L)<.001,edge_delta(4L)<.001)
fwrite(data.table(edge=c("top","bottom"),max_delta_pt=c(edge_delta(4L),edge_delta(2L))),
  file.path(QA,"ABC_plot_edge_delta.tsv"),sep="\t")
mat <- take_boxes(p[slot=="DM"][order(l)],c("D_identity","D_coverage"))
scat <- take_boxes(p[slot=="DS"][order(l)],c("D_identity_distance","D_coverage_distance"))
ab <- take_boxes(p[slot=="A"][order(-t)],c("A_TE","A_SV"))
eids <- c("E_substitution_density","E_substitution_share","E_query","E_indel_share","E_indel_density")
es <- take_boxes(p[slot=="E"][order(l)],eids)
# A's envelope spans A_TE and A_SV, so audit those in a separate manifest
# to avoid falsely treating a parent rectangle as an overlapping panel.
aq <- file.path(QA,"A_tracks")
dir.create(aq,showWarnings=FALSE)
audit_geometry(ab,w,h,aq,cols=list(names(ab)))
audit_geometry(c(abcs,mat,scat,es),w,h,QA,rows=list(names(abcs),names(mat),names(scat),eids),
  exemptions=list(list(panels=c("A","B","C"),checks=c("panel-width","horizontal-gutter"),
    reason="Unequal columns accommodate two A profiles, compact B composition and C's row labels; keep the shared vertical data extent."),
  list(panels=eids[2:4],checks=c("panel-width","horizontal-gutter"),
    reason="The central percentages and shared query names use separate widths; the side density panels are comparable to each other in width.")))
render_plot(fig,file.path(OUT,"Figure5_assembled"),w,h)
cat(sprintf("Figure 5 v005: %g x %g mm; %d pairs per D metric; %d E pairs and %d separately shown coverage segments\n",
            w,h,nrow(D),nrow(ep),nrow(lc)))
print(sessionInfo())
