# Draw the selected Figure 4 and the complete supplementary matrix.
Sys.setlocale("LC_CTYPE",".UTF-8")
suppressPackageStartupMessages({library(data.table);library(scales)})
here=dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)),winslash="/"))
src=file.path(here,"source")
out=Sys.getenv("FIG4_BUILD",file.path(here,"rebuild"))
dir.create(out,recursive=TRUE,showWarnings=FALSE);setwd(out)
rd=function(n) fread(file.path(if(n=="TE_SV_palette") src else file.path(here,"..","..","02_\u7ed8\u56fe\u6570\u636e","Figure4"),paste0(n,".tsv")),encoding="UTF-8")
C=rd("fig4C_matrix");B=rd("fig4B_scatter");D=rd("fig4D_points");M=rd("fig4D_medians")
E=rd("fig4E_matrix");S=rd("fig4E_consistency");U=rd("unit_order")[order(top_to_bottom),unit_id]
pal=rd("TE_SV_palette");pal=setNames(pal$hex,pal$category_key)
groups=c("Gypsy","Copia","Other LTR","Helitron","TIR","LINE","SINE","Unclassified")
cls=c("single_element_boundary","partial_element","multi_element_segment","te_within_larger_event")
code=c("SEB","PE","MES","TWL")
models=function(a){
 t=unique(a[,.(model_id,display_name,display_group)])
 t=B[,.(model_id,sb=support_bp)][t,on="model_id"];t[order(match(display_group,groups),-sb,model_id)]
}
co=models(C);eo=models(E)
stopifnot(nrow(C)==160,uniqueN(C,by=c("model_id","structure_class"))==160,
 nrow(D)==160,uniqueN(D,by=c("model_id","structure_class"))==160,nrow(E)==1728,
 uniqueN(E,by=c("model_id","structure_class","unit_id"))==1728,
 nrow(S)==64,uniqueN(S,by=c("model_id","structure_class"))==64,length(U)==27,all(S$n_eval_units==26))
for(i in seq_len(nrow(S))){
 rr=S[i];ee=E[model_id==rr$model_id & structure_class==rr$structure_class]
 stopifnot(sum(ee$evaluable)==26)
 if(rr$direction %in% c("above","below"))stopifnot(sum(ee$evaluable==1 & ee$outside==rr$direction,na.rm=T)==rr$n_same_side)
 else stopifnot(is.na(rr$n_same_side))
}
stopifnot(S[direction=="undetermined",.N]==28, S[model_id=="panTE_00000184" & structure_class==cls[1],n_same_side]==21)
div=scales::col_numeric(c("#2D6A8F","#F7F7F7","#A6432B"),domain=c(-4,4))
heat=function(v)div(pmax(-4,pmin(4,v)))
ink="#25282B";grey="#525961";rule="#C4C9CC";mid="#F7F7F7"
esc=function(s)gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",as.character(s),fixed=T),fixed=T),fixed=T)
buf=new.env(); start=function(H){
 buf$x=c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="210mm" height="%gmm" viewBox="0 0 210 %g">',H,H),
 '<rect width="100%" height="100%" fill="white"/>')
}
put=function(s)buf$x=c(buf$x,s)
tx=function(x,y,s,pt=7,a="start",col=ink,b=F,rot=0){
 put(sprintf('<text xml:space="preserve" x="%.4f" y="%.4f" font-family="Arial" font-size="%.5f" text-anchor="%s" fill="%s" font-weight="%s"%s>%s</text>',x,y,pt*25.4/72,a,col,if(b)"bold" else "normal",if(rot)sprintf(' transform="rotate(%g %g %g)"',rot,x,y) else '',esc(s)))
}
box=function(x,y,w,h,col){put(sprintf('<rect x="%.3f" y="%.3f" width="%.3f" height="%.3f" fill="%s"/>',x,y,w,h,col))}
ln=function(x,y,u,v,col=rule,lw=.17,extra=""){put(sprintf('<line x1="%.3f" y1="%.3f" x2="%.3f" y2="%.3f" stroke="%s" stroke-width="%.3f" %s/>',x,y,u,v,col,lw,extra))}
dot=function(x,y,r,fill,stroke=fill,sw=.15){put(sprintf('<circle cx="%.3f" cy="%.3f" r="%.3f" fill="%s" stroke="%s" stroke-width="%.3f"/>',x,y,r,fill,stroke,sw))}
txtink=function(hex){v=col2rgb(hex)/255;v=ifelse(v<=.04045,v/12.92,((v+.055)/1.055)^2.4);if(sum(v*c(.2126,.7152,.0722))<.18)"white" else ink}
send=function(n,H){put('</svg>');x=paste(buf$x,collapse='\n');writeLines(enc2utf8(x),paste0(n,'.svg'),useBytes=T)
 raw=charToRaw(enc2utf8(x));rsvg::rsvg_pdf(raw,paste0(n,'.pdf'));rsvg::rsvg_png(raw,paste0(n,'.png'),width=3150)
 rsvg::rsvg_png(raw,paste0(n,'_preview.png'),width=950)}
title=function(x,y,l,s){tx(x,y,l,10,b=T);tx(x+5,y,s,8,b=T)}
keygrad=function(x,y,w){for(k in 0:99)box(x+k*w/100,y,w/100+.01,2.5,heat(-4+8*k/99))
 for(i in 0:2)tx(x+i*w/2,y+5.2,c("\u2264\u22124","0","\u2265+4")[i+1],6.4,c("start","middle","end")[i+1])}
start(295)
orig=readLines(file.path(src,"Figure4_prior.svg"),encoding="UTF-8")
tag=grep(">B</text>",orig,fixed=T);stopifnot(length(tag)==1,trimws(orig[tag+1])=="</g>")
put('<svg x="0" y="0" width="210" height="92" viewBox="0 0 595.28 260.79" preserveAspectRatio="none">')
put(orig[3:(tag+1)]);put('</g></svg>')
title(1.6,97.2,"C","Family models across structural classes")
tx(7,102.5,"Effect: log2(observed / expected)",7);keygrad(54,100,43)
xmax=max(co$sb)/1e6
{
 o=1;m=co;x=o+28;cw=12.5;top=111;rh=3.91;barx=x+4*cw+2;bw=17
 for(k in 1:4)tx(x+(k-.5)*cw,top-1.0,code[k],7.2,"middle",b=T)
 tx(barx+bw/2,top-1.0,"Support (Mb)",6.8,"middle")
 for(i in seq_len(nrow(m))){
  y=top+(i-1)*rh;id=m$model_id[i]
  if(i>1 && m$display_group[i]!=m$display_group[i-1])ln(o,y,o+98,y,"#7C8388",.21)
  box(o+.4,y+.10,1.05,rh-.2,pal[m$display_group[i]])
  tx(x-1,y+rh*.74,m$display_name[i],6.8,"end")
  box(barx,y+rh*.20,bw*m$sb[i]/1e6/xmax,rh*.6,"#78818A")
  for(k in 1:4){r=C[model_id==id & structure_class==cls[k]];z=r$reason=="zero_observed"
   fc=if(z)"#E6E7E8" else heat(r$log2_ratio);tc=txtink(fc);xx=x+(k-1)*cw
   box(xx+.06,y+.07,cw-.12,rh-.14,fc)
   star=if(r$outside %in% c("above","below") && is.finite(r$q) && r$q<.05)if(r$q<.01)"**" else "*" else ""
   if(z)dot(xx+cw*.45,y+rh/2,.55,"none",grey,.21) else
    tx(xx+cw*.44,y+rh*.74,sprintf("%.1f",if(abs(r$log2_ratio)<.05)0 else r$log2_ratio),6.9,"middle",tc)
   if(nzchar(star))tx(xx+cw-0.5,y+rh*.60,star,6.45,"end",tc,b=T)
  }
 }
 yy=top+nrow(m)*rh+.25;ln(barx,yy,barx+bw,yy)
 for(k in c(0,10,20)){xx=barx+bw*k/xmax;ln(xx,yy,xx,yy+.65);tx(xx,yy+3,k,6.5,"middle")}
}
title(107,97.2,"D","Within-group effects");title(107,189,"E","Concordant carrier assemblies")
gp=groups[groups%in%D$display_group];stopifnot(length(gp)==7)
set.seed(4);ids=unique(D$model_id);offs=setNames(runif(length(ids),-.21,.21),ids)
rad=function(bp)(.55+1.5*sqrt(log1p(bp/1e4)/log1p(2.5e7/1e4)))/2
for(g in seq_along(gp)){
 o=106.8+50.6*((g-1)%%2);top=100+20.8*((g-1)%/%2);dd=D[display_group==gp[g]]
 tx(o+4,top+2.4,paste0(gp[g]," (",uniqueN(dd$model_id),")"),7.0,b=T)
 xx=function(k)o+9+10*(k-1);yy=function(v) top+4.1+(4-v)*.64
 box(o+5.3,top+15.3,38.5,1.75,"#F0F1F2");ln(o+5.3,yy(0),o+44,yy(0),"#85898D",.16,'stroke-dasharray="0.8 0.7"')
 for(v in c(4,-12))tx(o+4.5,yy(v)+.65,if(v<0)"\u221212" else "4",6.2,"end",grey)
 for(id in unique(dd$model_id)){a=dd[model_id==id][match(cls,structure_class)]
  px=xx(1:4+offs[id]);py=ifelse(is.finite(a$log2_ratio),yy(a$log2_ratio),top+16.15)
  for(k in 1:3)if(all(is.finite(a$log2_ratio[k+(0:1)])))ln(px[k],py[k],px[k+1],py[k+1],pal[gp[g]],.23,'stroke-opacity=".66"')
  for(k in 1:4)if(is.finite(a$log2_ratio[k]))dot(px[k],py[k],rad(a$support_bp[k]),pal[gp[g]],ink,.08) else dot(px[k],py[k],.39,"none",grey,.17)
 }
 md=M[display_group==gp[g] & n_finite>=3 & is.finite(median_log2_ratio)]
 for(i in seq_len(nrow(md))){p=xx(match(md$structure_class[i],cls));q=yy(md$median_log2_ratio[i]);ln(p-2.0,q,p+2.0,q,ink,.45)}
 if(g%in%c(6,7))for(k in 1:4)tx(xx(k),top+19.4,code[k],6.5,"middle")
}
tx(158,168,"Support (B, D)",7,b=T)
for(k in 1:4){xx=158+k*10;bp=10^(k+3);dot(xx,172,rad(bp),"#AAB0B3",grey,.1);tx(xx,176,c("10 kb","100 kb","1 Mb","10 Mb")[k],6.35,"middle")}
tx(158,181,"Black bar: group median (n \u2265 3)",6.45)
ex=141;cw=15.6;top=197;rh=4.38
for(k in 1:4)tx(ex+cw*(k-.5),top-1.3,code[k],7.1,"middle",b=T)
for(i in seq_len(nrow(eo))){
 y=top+(i-1)*rh;id=eo$model_id[i];box(107.5,y+.15,1.05,rh-.3,pal[eo$display_group[i]])
 tx(ex-1.2,y+rh*.71,eo$display_name[i],6.9,"end")
 if(i>1 && i%%2==1)ln(107,y,ex+4*cw,y,"#757D82",.19)
 for(k in 1:4){r=S[model_id==id & structure_class==cls[k]]
  un=r$direction=="undetermined";lab=if(un)"\u2014" else paste0(if(r$direction=="above")"\u2191" else "\u2193",r$n_same_side,"/26")
  fc=if(un)"#E7E8E9" else grDevices::colorRampPalette(c("#F9FAFA",if(r$direction=="above")"#F6C6B4" else "#B7D5E3"))(27)[r$n_same_side+1]
  xx=ex+(k-1)*cw;box(xx+.1,y+.12,cw-.2,rh-.24,fc);tx(xx+cw*.5,y+rh*.70,lab,7.1,"middle",if(un)grey else ink)
 }
}
tx(108,271.2,"\u2191 enrichment     \u2193 depletion     \u2014 no overall direction",6.8)
ln(2,274.4,208,274.4)
for(i in seq_along(groups)){x=c(3,25,49,75,101,119,139,158)[i];box(x,277,2.0,2.0,pal[groups[i]]);tx(x+3.1,278.9,groups[i],6.9)}
tx(3,284.0,"SEB  single-element boundary       PE  partial element       MES  multi-element segment       TWL  TE within a larger event",7)
tx(3,289.0,"\u25CB  zero observed in sample      \u00D7  zero expected (B)       * q < 0.05, ** q < 0.01 (C)       D: log2(observed / expected), unclipped",6.9)
send("Figure4",295)

# Full material matrix at supplementary scale, no self-comparison imputed.
start(287);title(3,6,"","Family-model associations across individual assemblies")
sx=43;sw=5.33;sy=11;sh=3.62;cnt=0
for(i in seq_len(nrow(eo)))for(k in 1:4){
 idx=(i-1)*4+k;y=sy+(idx-1)*sh;id=eo$model_id[i];a=E[model_id==id & structure_class==cls[k]][match(U,unit_id)]
 stopifnot(!anyNA(a$unit_id));cnt=cnt+nrow(a)
 if(k==1){box(2.5,y,1.15,4*sh-.12,pal[eo$display_group[i]]);tx(5,y+2.7,eo$display_name[i],7.15,b=T)}
 tx(sx-1,y+2.68,code[k],6.6,"end",grey)
 if(k==1 && i>1)ln(3,y,204,y,"#767B7D",.2)
 for(j in seq_along(U)){xx=sx+(j-1)*sw;na=a$evaluable[j]==0;ze=a$reason[j]=="zero_observed"
  fc=if(na)"#BFBFBF" else if(ze)"#E5E5E5" else heat(a$log2_ratio[j]);box(xx+.045,y+.055,sw-.09,sh-.11,fc)
  if(na)ln(xx+1.55,y+sh/2,xx+sw-1.55,y+sh/2,ink,.3) else{
   if(ze)dot(xx+sw/2,y+sh/2,.45,"none",grey,.17)
   if(a$outside[j]%in%c("above","below"))dot(xx+sw-.8,y+.74,.46,ink,"white",.14)
  }
 }
 r=S[model_id==id & structure_class==cls[k]]
 lab=if(r$direction=="undetermined")"\u2014" else paste0(if(r$direction=="above")"\u2191" else "\u2193",r$n_same_side,"/26")
 tx(199,y+2.69,lab,7,"middle")
}
stopifnot(cnt==1728)
tx(199,9.3,"Concordant",6.8,"middle",b=T)
for(j in seq_along(U))tx(sx+sw*(j-.5)+.6,sy+64*sh+1.4,U[j],6.5,"end",ink,F,-64)
tx(3,265,"Effect: log2(O/E)",7.4,b=T);keygrad(29,262.6,42)
tx(81,265,"\u25CB  zero observed        \u2014 in grey cell: not evaluable",7)
dot(159,264,.58,ink,"white",.13);tx(161,265,"outside the 95% null range",7)
tx(3,272,"SEB  single-element boundary       PE  partial element       MES  multi-element segment       TWL  TE within a larger event",7)
tx(3,278,"Concordant: same-side departure among 26 evaluable carrier strata; dash in this column: no overall direction.",7)
send("Supplement_Figure4_material_matrix",287)
