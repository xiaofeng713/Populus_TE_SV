# Redraw Figure 5 using the existing data preparation and panel definitions.
# Output independently of the published figure folder; numerical inputs are not changed.
where <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
dest <- dirname(normalizePath(where, winslash="/", mustWork=TRUE))
src_r <- file.path(dest,"../../绘图脚本/Figure5/plot.R")
lines <- readLines(src_r, encoding="UTF-8", warn=FALSE)
last <- which(startsWith(lines,'f<-file.path(out,'))
stopifnot(length(last)==1L)
src_text <- paste(lines[seq_len(last-1L)], collapse="\n")
replace <- function(old,new){
  stopifnot(lengths(regmatches(src_text,gregexpr(old,src_text,fixed=TRUE)))==1L)
  src_text <<- sub(old,new,src_text,fixed=TRUE)
}
replace('red<-"#DD3125";mid<-"#677075";dark<-"#272B2D";rule<-"#C3C7C8";pale<-"#F8EFEC";coral<-"#E48D86"',
        'red<-"#219FE2";mid<-"#677075";dark<-"#151719";rule<-"#E7EBED";pale<-"#E8F5FC";coral<-"#68BDEB"')
# Margins and plot-area coordinates are in physical mm. Opposite axes are not framed.
replace('x=unit(x,"mm"),y=unit(210-y,"mm")', 'x=unit((x-8)*1.075+9,"mm"),y=unit(222-y,"mm")')
replace('width=unit(pw,"mm"),height=unit(ph,"mm")', 'width=unit(pw*1.075,"mm"),height=unit(ph,"mm")')
replace('txt(0,2,tag,9,b=TRUE);txt(5*w/pw,2,title,7.5,b=TRUE)',
        'txt(0,2,tag,10,b=TRUE);txt(6*w/pw,2,title,7.5,b=TRUE)')
replace('panel(8,7,78,36,"A","Chromosome contributions to excess endpoints",179,46)',
        'panel(8,9,78,36,"A","Chromosome contributions to excess endpoints",179,47)')
replace('for(t in c(0,5,10)){seg(19*78/179,sy(t),78,sy(t));txt(19*78/179-.8,sy(t),paste0(t,"%"),j="right")}',
        'for(t in c(0,5,10)){seg(19*78/179,sy(t),78,sy(t));seg(19*78/179-.6,sy(t),19*78/179,sy(t),dark,.45);txt(19*78/179-1.1,sy(t),as.character(t),j="right")};txt(3.5,18,"Excess share (%)",6.4,"centre",rot=90)')
replace('txt(40,34,"Chromosomes ranked by excess share; O/E 1.43–2.07",6,"centre");popViewport()',
        'seg(19*78/179,6,19*78/179,28,dark,.55);seg(19*78/179,28,78,28,dark,.55);for(i in 1:19)seg(xs[i],28,xs[i],28.65,dark,.45);txt(43,34,"Chromosomes ranked by excess share",6.4,"centre");txt(78,34,"O/E 1.43–2.07",5.8,"right",mid);popViewport()')
replace('panel(8,57,86,44,','panel(8,61,86,44,'); replace('panel(99,57,88,44,','panel(99,61,88,44,')
replace('panel(8,107,86,40,','panel(8,113,86,40,'); replace('panel(99,107,88,40,','panel(99,113,88,40,')
replace('panel(8,153,86,52,','panel(8,162,86,52,'); replace('panel(99,153,88,52,','panel(99,162,88,52,')
replace('txt(17.5,sy(t),as.character(t),j="right")','seg(18.25,sy(t),19,sy(t),dark,.45);txt(17.5,sy(t),as.character(t),j="right")')
replace('seg(19,6,86,6);seg(19,30,86,30);','seg(19,6,19,30,dark,.55);seg(19,30,86,30,dark,.55);for(t in x)seg(t,30,t,30.8,dark,.45);')
replace('txt(23,33,"Chr 1");txt(88,33,"Chr 19",j="right")',
        'seg(23,6,23,30,dark,.55);seg(23,30,88,30,dark,.55);for(k in c(1,5,10,15,19)){at<-23+(k-.5)*65/19;seg(at,30,at,30.8,dark,.45);txt(at,33,k,5.8,"centre")};txt(56,43.4,"Chromosome",6.4,"centre")')
replace('43+(i-1)*.13,36,43+i*.13,38','43+(i-1)*.13,35,43+i*.13,37')
replace('txt(41,37,"O/E",j="right");for(i in 1:3)txt(c(43,56,69)[i],41',
        'txt(41,36,"O/E",j="right");for(i in 1:3)txt(c(43,56,69)[i],39.5')
replace('sx<-function(v)19+(v-1)*55;','sx<-function(v)19+(v-.9)*50;')
replace('seg(19,6,86,6);seg(19,32,86,32);seg(19,6,19,32,mid,.6,2)',
        'seg(19,6,19,32,dark,.55);seg(19,32,86,32,dark,.55);seg(sx(1),6,sx(1),32,mid,.55,2)')
replace('for(t in c(1,1.5,2))txt(sx(t),35,sprintf("%.1f",t),j="centre")',
        'for(t in c(1,1.5,2)){seg(sx(t),32,sx(t),32.8,dark,.45);txt(sx(t),35,sprintf("%.1f",t),j="centre")}')
replace('sx<-function(v)69+(v-1.2)*12.5;seg(23,6,88,6);seg(23,32,88,32)',
        'sx<-function(v)69+(v-1.2)*12.5')
replace('for(t in c(0,25,50))txt(23+.75*t,35,t,j="centre");for(t in c(1.2,2,2.7))txt(sx(t),35,t,j="centre")',
        'seg(23,6,23,32,dark,.55);seg(23,32,61,32,dark,.55);seg(68.5,32,88,32,dark,.55);for(t in c(0,25,50)){x<-23+.75*t;seg(x,32,x,32.8,dark,.45);txt(x,35,t,j="centre")};for(t in c(1.2,2,2.7)){x<-sx(t);seg(x,32,x,32.8,dark,.45);txt(x,35,t,j="centre")}')
replace('"#5B7F96","#D2705F","#E8574B"','"#5B7F96","#63BBEA","#219FE2"')
replace('seg(19,6,86,6);seg(19,31,86,31)','seg(19,6,19,31,dark,.55);seg(19,31,86,31,dark,.55)')
replace('for(t in c(0,50,100))txt(19+.67*t,34,paste0(t,"%"),j="centre")',
        'for(t in c(0,50,100)){x<-19+.67*t;seg(x,31,x,31.8,dark,.45);txt(x,34,paste0(t,"%"),j="centre")}')
replace('seg(23,6,88,6);seg(23,31,88,31);rect(23,15.5,88,20.5,pale);',
        'rect(23,15.5,88,20.5,pale);seg(23,6,23,31,dark,.55);seg(23,31,88,31,dark,.55);')
replace('for(t in c(-5,0,5,10))txt(xx(t),34,t,j="centre")',
        'for(t in c(-5,0,5,10)){seg(xx(t),31,xx(t),31.8,dark,.45);txt(xx(t),34,t,j="centre")}')
eval(parse(text=src_text, encoding="UTF-8"))
tmp <- file.path(dest,"QA","Figure5_R_original.pdf")
cairo_pdf(tmp,210/25.4,222/25.4,family="Arial"); draw(); invisible(dev.off())
svglite::svglite(file.path(dest,"Figure5.svg"),210/25.4,222/25.4); draw(); invisible(dev.off())
ragg::agg_png(file.path(dest,"Figure5.png"),210,222,units="mm",res=300,background="white"); draw(); invisible(dev.off())
