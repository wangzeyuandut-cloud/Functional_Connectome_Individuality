# Layout only, using saved Figure 2 plots and precomputed anatomical geometry.
suppressPackageStartupMessages({library(ggplot2);library(grid);library(ggtext);library(ggpubr)})
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
p <- readRDS(file.path(out, 'data', 'panels.rds'))
heat<-p$heat;violin<-p$violin;grad<-p$gradient;spectra<-p$spectra;p_prefrontal<-p$prefrontal
source(file.path(out,'harmonic_watercolor.R'))
# Colours from Overview_cohort_columns.R, including its hierarchy brackets.
blue <- '#38678A'
orange <- '#BC692D'
teal <- '#167B76'
coral <- '#BD6558'
hierarchy <- c(transmodal='#AD5349', intermediate='#AD6A26', unimodal='#38668F')
network_colours <- c(Vis=blue, SomMot='#C47767', DorsAttn='#79A478',
                     SalVentAttn='#69A4B2', Limbic='#A298AF', Cont='#D9AB7F', Default='#9C5574')
ink<-'#202B31';W<-14;H<-15.15
X<-function(x)x/W;Y<-function(y)y/H
sty <- theme(
 text=element_text(family='Helvetica', colour=ink),
 axis.line=element_line(colour=ink, linewidth=.48, lineend='butt'),
 axis.ticks=element_line(colour=ink, linewidth=.38, lineend='butt'),
 axis.ticks.length=unit(-1.1, 'mm'),
 axis.text=element_text(size=10, colour=ink),
 axis.text.x=element_text(size=10, face='plain', colour=ink, margin=ggplot2::margin(t=4)),
 axis.text.y=element_text(size=10, face='plain', colour=ink, margin=ggplot2::margin(r=4)),
 axis.title=element_text(size=10.5, face='plain'),
 axis.title.y=element_text(margin=ggplot2::margin(r=5)),
 plot.margin=ggplot2::margin(5,7,5,7),
 plot.title=element_text(size=10.4, face='bold', hjust=.5, margin=ggplot2::margin(b=8)),
 legend.title=element_text(size=10), legend.text=element_text(size=9)
)
matrix_titles <- c('Transmodal association', 'Transmodal antagonistic',
                   'Intermediate hierarchical', 'Higher unimodal', 'Lower unimodal')
violin_ticks <- list(c(.2, .5, .8), c(-1.2, -.6, 0), c(.4, .8, 1.2),
                     c(.3, .6, .9), c(.4, .8, 1.2))
power_step <- c(.1, .15, .03, .1, .2)
topology <- lapply(1:5, function(i) read_panel(sprintf('topology%d.png',i)))
for(k in 1:5){
 violin[[k]] <- violin[[k]] + scale_y_continuous(breaks=violin_ticks[[k]])
 power_scale <- spectra[[k]]$scales$get_scales('y')
 power_scale$breaks <- (0:3) * power_step[k]
 # Preserve the original sign convention and numerical scale of each heatmap.
 endpoints <- if (k == 2) c(teal, 'white') else c('white', coral)
 heat_scale <- heat[[k]]$scales$get_scales('fill')
 heat_scale$breaks <- scales::breaks_extended(n=3)
 heat_scale$palette <- scales::seq_gradient_pal(endpoints[1], endpoints[2])
 violin_scale <- violin[[k]]$scales$get_scales('fill')
 violin_scale$palette <- scales::manual_pal(c(orange, blue))
 spectra[[k]]$layers[[1]]$aes_params$colour <- unname(hierarchy[c(1, 1, 2, 3, 3)[k]])
 heat[[k]]<-heat[[k]]+labs(tag=NULL,title=NULL)+sty+theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.text=element_text(size=9))+guides(fill=guide_colourbar(title.position='left',barwidth=unit(.92,'in'),barheight=unit(.065,'in')))
 violin[[k]]<-violin[[k]]+labs(title=NULL,tag=NULL,x="Network topology",y="Connection weight")+sty
 if(!any(vapply(violin[[k]]$layers,function(z)inherits(z$geom,'GeomBoxplot'),logical(1))))violin[[k]]<-violin[[k]]+geom_boxplot(width=.15,fill='white',colour=ink,linewidth=.35,outlier.size=.8)
 peak <- spectra[[k]]$layers[[2]]$data
 label <- spectra[[k]]$layers[[3]]
 label$data$x <- peak$harmonic + 8
 label$data$y <- peak$power
 label$aes_params$hjust <- 0
 label$aes_params$size <- 3.6
 spectra[[k]]<-spectra[[k]]+labs(tag=NULL,x="Harmonic index")+sty+theme(plot.title=element_text(size=10.4,face='bold',hjust=.5,margin=ggplot2::margin(b=6)),axis.title=element_text(size=10),axis.text.x=element_text(size=9),axis.text.y=element_text(size=9),plot.margin=ggplot2::margin(5,4,5,4))
}
grad<-grad+labs(title=NULL,tag=NULL)+sty+theme(legend.text=element_text(size=10),legend.key.width=unit(.30,'cm'))
network_scale<-grad$scales$get_scales('colour')
network_scale$palette <- function(n) network_colours
network_scale$labels<-c(Vis='Vis',SomMot='SMN',DorsAttn='DAN',SalVentAttn='SN',Limbic='Limb',Cont='Cont',Default='DMN')
for(i in seq_along(grad$layers))if(inherits(grad$layers[[i]]$geom,'GeomLabel'))grad$layers[[i]]$aes_params$size<-3.1
harmonic_scale <- p_prefrontal$scales$get_scales('fill')
harmonic_scale$palette <- scales::manual_pal(unname(hierarchy))
p_prefrontal<-p_prefrontal+scale_x_discrete(labels=function(x) sub("[[:space:]]*\\(.*$", "", x))+labs(title=NULL,tag=NULL,y="Absolute prefrontal harmonic weight")+sty+theme(axis.text.x=element_text(size=9),axis.title.y=element_text(size=10.5))
show<-function(p,x,y,w,h)print(p,vp=viewport(x=X(x),y=Y(y),width=X(w),height=Y(h)),newpage=FALSE)
tag<-function(x,y,s,size=16)grid.text(s,X(x),Y(y),just='left',gp=gpar(fontfamily='Helvetica',fontsize=size,fontface='bold',col=ink))
render<-function(){
 grid.newpage()
 for(k in 1:5){
  show(heat[[k]],(k-.5)*2.8,13.49,2.60,2.58)
  grid.text(matrix_titles[k], X((k-.5)*2.8+.09), Y(14.94),
            gp=gpar(fontfamily='Helvetica', fontsize=10.4, fontface='bold', col=ink))
  show(violin[[k]],(k-.5)*2.8,8.42,2.55,2.24)
 }
 # Retain the intentional network-cartoon insertion band, at a reduced height.
 for(x in c(2.8,5.6,8.4,11.2))
  grid.lines(X(c(x,x)),Y(c(7.38,14.90)),gp=gpar(col='#E6EBED',lwd=.45))
 for(i in seq_along(topology)) place_panel(topology[[i]],(i-.5)*2.8,10.82,2.52,1.91,W,H)
 show(grad,2.95,3.64,5.65,5.43)
 tag(.46,6.53,'Functional gradient space',11.5)
 tag(6.19,7.03,'Power across structural connectome harmonics',11.5)
 for(k in 1:5)show(spectra[[k]],6.20+(k-.5)*1.50,5.80,1.46,1.932)
 for(i in 1:3){
  pushViewport(viewport(x=X(8.40),y=Y(c(3.76,2.58,1.40)[i]),width=X(4.35),height=Y(1.10)))
  draw_harmonic_row(c(3,6,13)[i],c('Transmodal (H3)','Intermediate (H6)','Unimodal (H13)')[i])
  popViewport()
 }
 show(p_prefrontal,12.20,2.55,3.10,3.28)
 # Overlay letters after plotting to avoid white plot backgrounds masking them.
 for(k in 1:5){tag((k-1)*2.8+.13,14.94,letters[k],14);tag((k-1)*2.8+.13,9.57,letters[k+10])}
 for(k in 1:5)tag((k-1)*2.8+.13,12.01,letters[k+5])
 tag(.13,6.53,'p')
 for(k in 1:5)tag(6.20+(k-1)*1.50,6.786,letters[k+16])
 for(i in 1:3)tag(6.16,c(4.27,3.09,1.91)[i],letters[21+i])
 tag(10.67,4.28,'y')
 tag(11.00,4.28,'Prefrontal weights',10.8)
}
quartz(type='pdf',file=file.path(out, 'Figure2_watercolor_q-u_labels.pdf'),width=W,height=H,family='Helvetica')
render();dev.off()
