library(grid)
root <- "A:/Populus_TE/09_Analysis_Results"
src <- file.path(root,"TE_SV_Exploratory_Pilot/DEL_TE_Boundary_v001")
gal <- file.path(root,"论文图件汇总_20261118")
out <- file.path(gal,"Figure5_DEL_EN_portrait_v3")
read <- function(f) read.delim(file.path(src,f), encoding="UTF-8",check.names=FALSE)
ef <- read("data/effects.tsv"); zz <- read("data/paired_null_summary_by_event.tsv.gz")
hh <- read.delim(file.path(gal,"Figure6_v002/D_chromosome_profile.tsv"),encoding="UTF-8")
ll <- head(read("followup_length_recovery/catalog_length.tsv"),4)
ff <- read("followup_crossing/summary.tsv")
keys <- c("inside","outside","shortgap_cross","single","multiple")
ff <- ff[match(keys,ff$metric),]
ev <- subset(read("followup_crossing/event_comparisons.tsv.gz"),positions>=8)
bins <- c(paste0("inside_",c("gt500","101_500","51_100","11_50","1_10")),"zero",paste0("outside_",c("1_10","11_50","51_100","101_500","gt500")))
getv <- function(cl,mo,bb){v<-subset(ef,class==cl & model==mo);v[match(bb,v$bin),]}
a1<-getv("all","local",bins);a2<-getv("other","joint_class",bins)
dd<-do.call(rbind,Map(function(cl,mo)getv(cl,mo,"within_50"),c("all","all","other","other"),c("local","joint","joint","joint_class")))
bb<-aggregate(cbind(obs,exp)~chrom,subset(zz,class=="other"&model=="joint_class"&bin %in% bins[4:8]),sum)
bb$excess<-bb$obs-bb$exp;bb$share<-100*bb$excess/sum(bb$excess);bb<-bb[order(-bb$share),]
sel<-keys[3:5];ev$d<-rowSums(ev[paste0("obs_",sel)])-rowSums(ev[paste0("exp_",sel)])
est<-function(df) weighted.mean(df$d,df$weight); theta<-est(ev)
loo<-sapply(unique(ev$chrom),function(ch)est(ev[ev$chrom!=ch,])); n<-length(loo)
err<-qt(.975,n-1)*sqrt((n-1)/n*sum((loo-mean(loo))^2))
gg<-rbind(ff[4:5,c("difference","lo","hi")],data.frame(difference=theta,lo=theta-err,hi=theta+err))*100
stopifnot(nrow(ev)==669,n==19,abs(theta-sum(ff$difference[3:5]))<1e-9,round(gg$lo[3],2)==4.14,round(gg$hi[3],2)==10.73,
  max(abs(colSums(ff[c("observed","expected")])-1))<1e-8,nrow(hh)==95,!anyDuplicated(hh[c("chr","band")]),nrow(bb)==19,round(bb$share[1],2)==10.12,abs(bb$share[1]/100-dd$max_chr_abs_excess_share[4])<1e-8,
  round(sum(bb$excess),1)==30556.6,all(round(dd$oe,2)==c(2.09,1.99,1.61,1.65)),round(a2$oe[6],2)==5.68,which.max(ll$share_excess)==2,which.max(ll$OE)==4)
red<-"#DD3125";mid<-"#677075";dark<-"#272B2D";rule<-"#C3C7C8";pale<-"#F8EFEC";coral<-"#E48D86"
u<-function(x)unit(x,"native")
txt<-function(x,y,s,pt=6,j="left",col=dark,b=FALSE,rot=0){
 grid.text(s,u(x),u(y),just=j,rot=rot,gp=gpar(fontfamily=if(grepl("[一-龥]",s))"Microsoft YaHei" else "Arial",fontsize=pt,fontface=if(b)"bold" else "plain",col=col))}
seg<-function(x,y,X,Y,col=rule,w=.5,lty=1)grid.segments(u(x),u(y),u(X),u(Y),gp=gpar(col=col,lwd=w*4/3,lty=lty,lineend="butt"))
rect<-function(x,y,X,Y,c)grid.rect(u((x+X)/2),u((y+Y)/2),u(X-x),u(Y-y),gp=gpar(fill=c,col=NA))
point<-function(x,y,c,r=.82)grid.circle(u(x),u(y),unit(r,"mm"),gp=gpar(fill=c,col=NA))
ci<-function(lo,hi,y,c){seg(lo,y,hi,y,c,.8);seg(lo,y-.65,lo,y+.65,c,.65);seg(hi,y-.65,hi,y+.65,c,.65)}
panel<-function(x,y,w,h,tag,title,pw=w,ph=h){pushViewport(viewport(x=unit(x,"mm"),y=unit(210-y,"mm"),just=c("left","top"),width=unit(pw,"mm"),height=unit(ph,"mm"),xscale=c(0,w),yscale=c(h,0)));txt(0,2,tag,9,b=TRUE);txt(5*w/pw,2,title,7.5,b=TRUE)}
draw<-function(){
 grid.newpage()
 panel(8,7,78,36,"A","Chromosome contributions to excess endpoints",179,46)
 sy<-function(v)28-1.85*v;xs<-seq(10.6,75.7,length.out=19)
 for(t in c(0,5,10)){seg(19*78/179,sy(t),78,sy(t));txt(19*78/179-.8,sy(t),paste0(t,"%"),j="right")}
 for(i in 1:19)rect(xs[i]-1.28,sy(bb$share[i]),xs[i]+1.28,28,if(i==1)red else mid)
 seg(19*78/179,sy(100/19),78,sy(100/19),dark,.6,2);txt(78,sy(100/19)-1.8,"1/19 = 5.3%",j="right");for(i in 1:19)txt(xs[i],30,as.integer(sub(".*Chr","",bb$chrom[i])),5.8,"centre");txt(9.5,6,"Chr4  10.1%",col=red)
 txt(40,34,"Chromosomes ranked by excess share; O/E 1.43–2.07",6,"centre");popViewport()

 # One physical grid for all paired panels; chart edges, not canvas edges, are shared.
 # Left column: chart x=27..94 mm; right column: x=122..187 mm.
 panel(8,57,86,44,"B","Endpoint distance to TE boundaries")
 x<-seq(21,84,length.out=11);sy<-function(v)30-(log2(v)-log2(.4))*24/log2(12/.4)
 rect((x[3]+x[4])/2,6,(x[8]+x[9])/2,30,pale)
 for(t in c(.5,1,2,4,8)){seg(19,sy(t),86,sy(t),if(t==1)mid else rule);txt(17.5,sy(t),as.character(t),j="right")}
 seg(19,6,86,6);seg(19,30,86,30);txt(9,18,"O/E",6.3,"centre",rot=90)
 for(i in 1:10){seg(x[i],sy(a1$oe[i]),x[i+1],sy(a1$oe[i+1]),mid,.9,2);seg(x[i],sy(a2$oe[i]),x[i+1],sy(a2$oe[i+1]),red,1.05)}
 for(i in 1:11){seg(x[i],sy(a2$jackkn_hi[i]),x[i],sy(a2$jackkn_lo[i]),red,.8);point(x[i],sy(a2$oe[i]),red,.6);txt(x[i],33,c(">500","101–500","51–100","11–50","1–10","0","1–10","11–50","51–100","101–500",">500")[i],5.3,"centre",rot=35)}
 txt(19,38,"Inside (bp)",5.7,col=mid);txt(86,38,"Outside (bp)",5.7,"right",mid)
 seg(10,43,14,43,mid,.8,2);txt(15,43,"All / local",5.7);seg(36,43,40,43,red);txt(41,43,"Other / matched",5.7);txt(86,43,"±50 bp: 1.65",5.7,"right",red,b=TRUE);popViewport()
 panel(99,57,88,44,"C","Boundary enrichment by chromosome")
 rows<-c("Edge","In 1–50","Out 1–50","In >50","Out >50");pal<-colorRampPalette(c("#376783","white","#C73726"))(201)
 for(i in 1:5){y<-6+(i-1)*4.8;txt(21.5,y+2.4,rows[i],j="right");for(k in 1:19){v<-hh$oe[hh$band==rows[i]&hh$chr==k];x<-23+(k-1)*65/19;rect(x,y,x+65/19-.06,y+4.78,pal[101+round(100*pmax(-3,pmin(3,log2(v)))/3)])}}
 txt(23,33,"Chr 1");txt(88,33,"Chr 19",j="right")
 for(i in 1:201)rect(43+(i-1)*.13,36,43+i*.13,38,pal[i]);txt(41,37,"O/E",j="right");for(i in 1:3)txt(c(43,56,69)[i],41,c("≤1/8","1","≥8")[i],j="centre");popViewport()
 panel(8,107,86,40,"D","Near-boundary enrichment by DEL set")
 sx<-function(v)19+(v-1)*55;ys<-c(10,16,22,28)
 seg(19,6,86,6);seg(19,32,86,32);seg(19,6,19,32,mid,.6,2)
 for(i in 1:4){co<-if(i==4)red else mid;y<-ys[i];txt(17.5,y,c("All / local","All / flank","Other / flank","Other / joint")[i],5.8,j="right",b=i==4);ci(sx(dd$jackkn_lo[i]),sx(dd$jackkn_hi[i]),y,co);point(sx(dd$oe[i]),y,co)}
 for(t in c(1,1.5,2))txt(sx(t),35,sprintf("%.1f",t),j="centre");txt(52.5,39,"Observed / expected",6.5,"centre");popViewport()
 panel(99,107,88,40,"E","Contribution and enrichment by DEL length")
 sx<-function(v)69+(v-1.2)*12.5;seg(23,6,88,6);seg(23,32,88,32)
 for(i in 1:4){y<-ys[i];if(i==2)rect(23,y-2.5,88,y+2.5,pale);co<-if(i==2)red else mid;txt(21.5,y,ll$size_bin[i],j="right",b=i==2);p<-100*ll$share_excess[i];rect(23,y-1.2,23+.75*p,y+1.2,co);txt(24+.75*p,y,sprintf("%.1f",p),5.7,col=co);ci(sx(ll$leave_one_min[i]),sx(ll$leave_one_max[i]),y,co);point(sx(ll$OE[i]),y,co)}
 for(t in c(0,25,50))txt(23+.75*t,35,t,j="centre");for(t in c(1.2,2,2.7))txt(sx(t),35,t,j="centre")
 txt(21.5,35,"bp",6,"right");txt(42,39,"Share of excess endpoints (%)",6.2,"centre");txt(79,39,"O/E",6.3,"centre");popViewport()
 panel(8,153,86,52,"F","Geometry of near-boundary deletions")
 cols<-c("#3E4850","#6E7C87","#5B7F96","#D2705F","#E8574B");labs<-c("Inside, no crossing","Outside, no crossing","Short-gap crossing","Single edge","Multiple edges")
 seg(19,6,86,6);seg(19,31,86,31)
 for(i in 1:2){y<-10+(i-1)*12;v<-100*ff[[c("observed","expected")[i]]];e<-19+.67*c(0,cumsum(v));txt(17.5,y+2.6,c("Observed","Matched")[i],6,"right");for(j in 1:5){rect(e[j],y,e[j+1],y+5.2,cols[j]);if(j>=3)txt(mean(e[j:(j+1)]),y+2.6,sprintf("%.1f",v[j]),5.8,"centre","white")}}
 for(t in c(0,50,100))txt(19+.67*t,34,paste0(t,"%"),j="centre")
 for(i in 1:5){x<-if(i<=3)10 else 56;y<-39+4*((i-1)%%3);rect(x,y-1,x+2,y+1,cols[i]);txt(x+3,y,labs[i],5.8)};popViewport()
 panel(99,153,88,52,"G","Crossing differences at matched distances")
 xx<-function(v)23+(v+6)*65/18
 glyph<-function(x,y,w,k){X<-function(a)x+w*a;seg(x,y,X(1),y,mid,.55)
 if(k==3){rect(X(.18),y-.75,X(.48),y+.75,coral);rect(X(.60),y-.75,X(.88),y+.75,coral)}else rect(X(.32),y-.75,X(.68),y+.75,coral)
 a<-c(.12,.12,.35)[k];b<-c(.51,.88,.76)[k];seg(X(a),y-1.4,X(b),y-1.4,dark,.75);for(n in c(a,b))seg(X(n),y-2,X(n),y-.85,dark,.65)}
 seg(23,6,88,6);seg(23,31,88,31);rect(23,15.5,88,20.5,pale);seg(xx(0),6,xx(0),31,mid,.6,2)
 for(i in 1:3){y<-c(10,18,26)[i];co<-c(mid,red,coral)[i];ci(xx(gg$lo[i]),xx(gg$hi[i]),y,co);point(xx(gg$difference[i]),y,co,.9)
 if(i<=2){glyph(1,y-1.3,18,i);txt(10,y+1.2,c("Single edge","Multiple edges")[i],5.6,"centre")}else{
 for(j in 1:3)glyph((j-1)*7,y-1.3,6.2,j);txt(10,y+1.4,"Any crossing",5.6,"centre",b=TRUE)}}
 for(t in c(-5,0,5,10))txt(xx(t),34,t,j="centre");txt(55.5,38,"Observed − matched (percentage points)",6.2,"centre")
 txt(1,43,"Any crossing pools single-edge, multiple-edge and short-gap events.",6)
 rect(1,46.3,4.5,47.7,coral);txt(6,47,"TE support",5.7);seg(24,47,28,47,dark,.8);for(i in c(24,28))seg(i,46.3,i,47.7,dark,.65);txt(30,47,"DEL interval",5.7);popViewport()
}
f<-file.path(out,"Figure5_DEL_EN_portrait_v3")
cairo_pdf(paste0(f,".pdf"),195/25.4,210/25.4,family="Arial");draw();dev.off()
svglite::svglite(paste0(f,".svg"),195/25.4,210/25.4);draw();dev.off()
ragg::agg_png(paste0(f,".png"),195,210,units="mm",res=300,background="white");draw();dev.off()
write.table(bb,file.path(out,"A_chromosome_shares.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(cbind(category=c("single","multiple","any_crossing"),gg),file.path(out,"G_contrasts_pp.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
