# Figure 6 rendering and paired tests for panel e.
suppressPackageStartupMessages({library(ggplot2);library(grid)})
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
p<-readRDS(file.path(out,'data','source_panels.rds'));z<-readRDS(file.path(out,'data','source_story.rds'))
theme_set(theme_classic(base_size=12,base_family='Helvetica'))
ink<-'#202B31';bg<-c('#FAF4F0','#F7F3ED','#EFF4F6');W<-14;H<-11.5
sty<-theme(axis.line=element_line(colour=ink, linewidth=.48, lineend='butt'),
 axis.ticks=element_line(colour=ink, linewidth=.38, lineend='butt'),
 axis.ticks.length=unit(-1.1,'mm'),
 text=element_text(family='Helvetica',colour=ink),plot.title=element_blank(),plot.subtitle=element_blank(),plot.tag=element_blank(),axis.text=element_text(size=10,colour=ink),axis.title=element_text(size=10.5),axis.title.y=element_text(size=10.5,margin=margin(r=5)),axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),strip.text=element_text(size=10.5,face='bold'),strip.background=element_blank(),plot.margin=margin(7,7,7,7),legend.text=element_text(size=10),legend.title=element_blank(),legend.key.width=unit(7,'mm'),legend.box.spacing=unit(2.5,'mm'),legend.position='top')
set_palette <- function(plot, aesthetic, colours) {
  scale <- plot$scales$get_scales(aesthetic)
  stopifnot(!is.null(scale))
  force(colours)
  scale$palette <- function(n) colours
  plot
}
identity_colours <- c('Original FC'='#838383', 'Residual FC'='#167B76')
p$a <- set_palette(p$a,'fill',c(MDD='#A75C28',BD='#167B76',HC='#707070'))
for (panel in c('e','f')) p[[panel]] <- set_palette(p[[panel]],'colour',identity_colours)
style<-function(g){
 g<-g+sty+labs(title=NULL,subtitle=NULL,tag=NULL,caption=NULL)
 g$layers <- Filter(function(l) !inherits(l$geom,'GeomRect'),g$layers)
 for(i in seq_along(g$layers)){
  if(inherits(g$layers[[i]]$geom,'GeomLine'))g$layers[[i]]$aes_params$linewidth <- .55
  if(inherits(g$layers[[i]]$geom,'GeomPoint'))g$layers[[i]]$aes_params$size <- 2.2
 }
 ids<-which(vapply(g$layers,function(l)inherits(l$geom,'GeomRect'),logical(1)))
 for(i in seq_along(ids))g$layers[[ids[i]]]$aes_params$fill<-bg[min(i,3)]
 for(i in seq_along(g$layers))if(inherits(g$layers[[i]]$geom,'GeomText'))g$layers[[i]]$aes_params$size<-3.35
 g
}
A<-style(p$a)+labs(y='Hierarchical expression')+theme(panel.spacing=unit(6,'mm'))
# Separate comparison levels and lift stars above each line.
for(i in seq_along(A$layers)){
 ly<-A$layers[[i]]
 if((inherits(ly$geom,'GeomSegment')||inherits(ly$geom,'GeomText')) && is.data.frame(ly$data) && 'Comparison' %in% names(ly$data)){
  dd<-ly$data
  dd$y[dd$component=='Intermediate hierarchical' & dd$Comparison=='bd vs hc']<-.76
  if(inherits(ly$geom,'GeomText')){
   dd$y<-dd$y+ifelse(dd$component=='Transmodal association',.035,.027)
   A$layers[[i]]$aes_params$vjust<-0
  }
  A$layers[[i]]$data<-dd
 }
}
A$facet$params$labeller<-as_labeller(c('Transmodal association'='Transmodal association','Transmodal antagonistic'='Transmodal antagonistic','Intermediate hierarchical'='Intermediate hierarchical','Higher unimodal'='Higher unimodal','Lower unimodal'='Lower unimodal'))
A <- A + theme(strip.text=element_text(size=10,face='bold'))
for(i in seq_along(A$layers)) {
 if(inherits(A$layers[[i]]$geom,'GeomViolin')) A$layers[[i]]$geom_params$width <- .62
}
clinical <- set_palette(z$c$patches$plots[[1]], 'colour', c(HAMA='#804820', HAMD='#B56A32', SHAPS='#C48961'))
CT<-style(clinical)+labs(y=expression(atop('Correlation with', 'symptom improvement ('*italic(r)*')')))+theme(plot.margin=margin(7,7,0,7),legend.margin=margin(0,0,0,0))
clinical_sig <- CT$data[CT$data$p<.05,]
clinical_sig$star <- ifelse(clinical_sig$p<.001,'***',ifelse(clinical_sig$p<.01,'**','*'))
clinical_sig$label_y <- clinical_sig$r + ifelse(clinical_sig$score=='HAMD',.012,.022)
clinical_sig$label_x <- clinical_sig$x
clinical_sig$label_y[clinical_sig$x==1 & clinical_sig$score=='HAMD'] <- .222
clinical_sig$label_y[clinical_sig$x==1 & clinical_sig$score=='SHAPS'] <- .247
CT <- CT + geom_text(data=clinical_sig,aes(x=label_x,y=label_y,label=star,colour=score),
 inherit.aes=FALSE,size=4,family='Helvetica',show.legend=FALSE)
write.csv(clinical_sig,file.path(out,'data','panel_b_line_significance.csv'),row.names=FALSE)
hh<-z$c$data
hh$star<-ifelse(hh$p<.001,'***',ifelse(hh$p<.01,'**',ifelse(hh$p<.05,'*','')))
fn<-c('HAMA psychic','HAMA somatic','HAMD depression','HAMD anxiety','HAMD insomnia','HAMD somatic')
bubble_variant <- Sys.getenv('FIG6_BUBBLE_PALETTE','slate_ochre')
bubble_palettes <- list(
 ochre_teal=c('#167B76','#F3F1EB','#BC692D'),
 slate_coral=c('#38678A','#F4F2EE','#AD655D'),
 teal_mauve=c('#167B76','#F4F2EF','#806887'),
 slate_ochre=c('#38678A','#F4F2EE','#AD783F'),
 mauve_teal=c('#806887','#F3F2EE','#467F79'),
 ochre_slate=c('#BC692D','#F3F2EE','#52758F'),
 sage_rose=c('#6F9480','#F4F2EE','#A36C80'))
stopifnot(bubble_variant %in% names(bubble_palettes))
bubble_colours <- bubble_palettes[[bubble_variant]]
# Physical-size five-point stars, centred by their bounding boxes.
GeomFiveStar <- ggproto('GeomFiveStar',Geom,
 required_aes=c('x','y'), default_aes=aes(colour='white',size=1.45),
 draw_key=draw_key_blank,
 draw_panel=function(data,panel_params,coord) {
  xy <- coord$transform(data,panel_params)
  theta <- pi/2+(0:9)*pi/5
  radius <- rep(c(1,.42),5)
  sx <- cos(theta)*radius; sy <- sin(theta)*radius
  sx <- sx-mean(range(sx)); sy <- sy-mean(range(sy))
  grobs <- lapply(seq_len(nrow(xy)),function(i) polygonGrob(
   x=unit(xy$x[i],'npc')+unit(sx*xy$size[i]/2,'mm'),
   y=unit(xy$y[i],'npc')+unit(sy*xy$size[i]/2,'mm'),
   gp=gpar(fill=xy$colour[i],col=NA)))
  do.call(grobTree,grobs)
 })
CB<-ggplot(hh,aes(x,y))+
 annotate('rect',xmin=.5,xmax=2.5,ymin=.48,ymax=6.55,fill='#FAFAF9')+
 annotate('rect',xmin=2.5,xmax=3.5,ymin=.48,ymax=6.55,fill='#FAFAF9')+
 annotate('rect',xmin=3.5,xmax=5.5,ymin=.48,ymax=6.55,fill='#FAFAF9')+
 geom_point(aes(size=abs(r),fill=r),shape=21,colour='#FFFFFF',stroke=.45)+
 geom_text(aes(y=y-.31,label=sprintf('%+.2f',r)),size=3.25,colour=ink)+
 layer(data=hh[hh$p<.05,],geom=GeomFiveStar,stat='identity',position='identity',
   inherit.aes=TRUE,params=list(colour='white',size=1.8))+
 scale_size_area(max_size=10,limits=c(0,.25))+
 scale_fill_gradient2(low=bubble_colours[1],mid=bubble_colours[2],high=bubble_colours[3],midpoint=0,limits=c(-.25,.25),breaks=c(-.2,0,.2))+
 scale_x_continuous(breaks=1:5,labels=expression(italic(E)[plain('assoc')],italic(E)[plain('antag')],italic(E)[plain('inter')],italic(E)[plain('uni-high')],italic(E)[plain('uni-low')]),limits=c(.5,5.5),expand=c(0,0))+
 scale_y_continuous(breaks=1:6,labels=rev(fn),limits=c(.48,6.55),expand=c(0,0))+
 labs(x=NULL,y=NULL,fill=expression('Pearson’s '*italic(r)))+theme_minimal(base_family='Helvetica')+
 theme(panel.grid=element_blank(),axis.text=element_text(size=10.5,colour=ink),axis.text.x=element_text(size=10.2,lineheight=.98,margin=margin(t=8)),axis.text.y=element_text(margin=margin(r=9)),legend.position='bottom',legend.text=element_text(size=10.5),legend.title=element_text(size=10),plot.margin=margin(0,7,7,7))+
 guides(size='none',fill=guide_colorbar(title.position='left',barwidth=unit(25,'mm'),barheight=unit(2,'mm')))
interaction <- readRDS(file.path(out, "data", "source_interaction.rds"))
panel_theme <- theme_classic(base_size=12, base_family="Helvetica") + sty +
 theme(plot.subtitle=element_text(size=10.5, colour=ink, margin=margin(b=5)),
       axis.text.x=element_text(size=10), legend.text=element_text(size=10),
       legend.margin=margin(0,0,0,0), legend.key.width=unit(6,"mm"))
offset <- position_dodge(width=.16)
C <- ggplot(interaction$profile, aes(x, mean, group=visit, colour=visit)) +
 geom_line(position=offset, linewidth=.65) +
 geom_errorbar(aes(ymin=low,ymax=high),position=offset,width=.12,linewidth=.45) +
 geom_point(position=offset,size=2.4) +
 scale_colour_manual(values=c("8 weeks"="#BC692D","1 year"="#167B76")) +
 scale_x_continuous(breaks=1:5,labels=expression(italic(E)[plain('uni-low')],italic(E)[plain('uni-high')],italic(E)[plain('inter')],italic(E)[plain('antag')],italic(E)[plain('assoc')])) +
 labs(x=NULL,y="Absolute change\n(baseline SD units)",subtitle=NULL,colour=NULL) + panel_theme
weights <- read.csv(file.path(out,"data","fixed_gradient_weights.csv"))
idx <- match(round(interaction$paired$sa,6),round(weights$SA_z,6))
stopifnot(!anyNA(idx),!anyDuplicated(idx))
basis_names <- c("Lower unimodal","Higher unimodal","Intermediate","Antagonistic","Association")
interaction$paired$basis <- factor(weights$basis[idx],levels=basis_names)
D <- ggplot(interaction$trend,aes(sa,mean)) +
 geom_hline(yintercept=0,colour="grey65",linetype="dashed",linewidth=.4) +
 geom_ribbon(aes(ymin=low,ymax=high),fill="#E6EAEB") +
 geom_line(colour="#57666C",linewidth=.75) +
 geom_errorbar(data=interaction$paired,aes(ymin=low,ymax=high,colour=basis),width=.055,linewidth=.45,show.legend=FALSE) +
 geom_point(data=interaction$paired,aes(colour=basis),size=2.6) +
 scale_colour_manual(values=setNames(c("#4279A3","#B56D32","#8871A7","#298779","#AB5362"),basis_names),
  breaks=basis_names,labels=C$scales$get_scales("x")$labels) +
 scale_x_continuous(breaks=c(-1,0,1)) +
 labs(x="Standardized SA position", y="1 year − 8 weeks\n(baseline SD units)",
      subtitle=NULL) + panel_theme
D <- D + theme(legend.position="inside",legend.position.inside=c(.99,.065),
 legend.justification=c(1,0),legend.direction="vertical",legend.key.height=unit(8,"pt"),
 legend.key.width=unit(9,"pt"),legend.text=element_text(size=7.5),legend.background=element_blank())
C <- C + theme(plot.subtitle=element_text(size=10.5,face='bold',hjust=.5)) +
 annotate('text',x=3,y=1.22,label='*',size=4,colour=ink)
D <- D + theme(plot.subtitle=element_text(size=10.5,face='bold',hjust=.5)) +
 annotate('text',x=0,y=.20,label='**',size=4,colour=ink)
identity_axis <- theme(axis.title.y=ggtext::element_markdown(size=10.5, angle=90, lineheight=.9, margin=margin(r=5)))
paired <- readRDS(file.path(out,'data','ef_paired_metrics.rds'))
tests <- list()
bars <- list()
distributions <- list()
# For display, retain all off-diagonal cross-visit correlations as in Figure 3.
# The paired tests below use one summary per participant.
between <- readRDS(file.path(out,'data','ef_between_correlations.rds'))
for (v in c('8 weeks','1 year')) {
 d <- paired[paired$visit==v,]
 bars[[v]] <- data.frame(visit=v,representation=names(identity_colours),
   mean=100*colMeans(d[c('accuracy.original','accuracy.residual')]))
 for (metric in c('other','self')) {
  values <- d[paste(metric,c('original','residual'),sep='.')]
  displayed <- if(metric=='other') between[[v]] else values
  stopifnot(all(lengths(displayed)==if(metric=='other') nrow(d)*(nrow(d)-1) else nrow(d)),
            max(abs(vapply(displayed,mean,numeric(1))-colMeans(values)))<1e-10)
  distributions[[paste(v,metric)]] <- data.frame(visit=v,metric=metric,
    representation=rep(names(identity_colours),lengths(displayed)),r=unlist(displayed,use.names=FALSE))
 }
 for (rep in c('original','residual')) {
  test <- t.test(d[[paste0('self.',rep)]],d[[paste0('other.',rep)]],paired=TRUE)
  tests[[paste(v,rep)]] <- data.frame(visit=v,metric=rep,comparison='Within minus Between (r)',
    n=nrow(d),difference=unname(test$estimate),t=unname(test$statistic),df=unname(test$parameter),p=test$p.value)
 }
}
bars <- do.call(rbind,bars)
tests <- do.call(rbind,tests)
tests$stars <- as.character(cut(tests$p,c(-Inf,.001,.01,.05,Inf),labels=c('***','**','*','ns')))
tests$log10_p <- (log(2)+pt(-abs(tests$t),tests$df,log.p=TRUE))/log(10)
# Preserve extremely small probabilities in scientific notation.
exponent <- floor(tests$log10_p)
tests$p <- sprintf('%.8fe%d',10^(tests$log10_p-exponent),as.integer(exponent))
write.csv(tests,file.path(out,'data','results','Figure6_ef_paired_t_tests.csv'),row.names=FALSE)
identity_plot <- function(accuracy) {
 visits <- c('8 weeks','1 year')
 if(accuracy) {
  d <- bars
  d$x <- match(d$visit,visits) + ifelse(d$representation=='Original FC',-.18,.18)
 } else {
  sig <- tests
  sig$visit <- factor(sig$visit,levels=visits)
  obs <- do.call(rbind,distributions)
  obs$x <- match(obs$representation,names(identity_colours)) + ifelse(obs$metric=='self',-.18,.18)
  obs$visit <- factor(obs$visit,levels=visits)
  sig$x <- match(sig$metric,c('original','residual'))
  sig$y <- vapply(seq_len(nrow(sig)),function(i)
   max(obs$r[obs$visit==sig$visit[i] & obs$representation==names(identity_colours)[sig$x[i]]]),numeric(1))+.035
 }
 g <- if(accuracy) {
  ggplot(d,aes(x,mean)) + geom_col(aes(fill=representation),width=.32,alpha=.75) +
   geom_text(aes(label=sprintf('%.1f',mean)),vjust=-.35,size=3.45)
 } else {
  ggplot(obs,aes(x,r,group=x)) + geom_hline(yintercept=0,colour='#B7C1C5',linetype=3,linewidth=.3) +
   geom_violin(aes(fill=representation,alpha=metric),width=.34,scale='width',trim=TRUE,colour=ink,linewidth=.32) +
   scale_alpha_manual(values=c(self=.78,other=.27)) +
   geom_boxplot(width=.08,fill='white',colour=ink,linewidth=.30,outlier.shape=NA) +
  geom_segment(data=sig,aes(x=x-.18,xend=x+.18,y=y,yend=y),inherit.aes=FALSE,linewidth=.35) +
  geom_text(data=sig,aes(x=x,y=y+.01,label=stars),inherit.aes=FALSE,vjust=0,size=3.4)
 }
 g <- g +
  scale_fill_manual(values=identity_colours) +
  scale_x_continuous(breaks=1:2,labels=if(accuracy) visits else c('Original FC','Residual FC'),limits=c(.5,2.5),
   expand=expansion(mult=if(accuracy) .05 else 0)) +
  scale_y_continuous(limits=if(accuracy) c(0,100) else c(NA,max(sig$y)+.08)) +
  labs(x=NULL,y=if(accuracy) 'Top-1 identification (%)' else 'Cross-visit correlation (<i>r</i>)') +
  panel_theme + identity_axis + theme(legend.position='none',panel.spacing=unit(4,'mm'),
   axis.text.x=element_text(size=10,margin=margin(t=4)),
   strip.text=element_text(size=10,face='bold',margin=margin(t=2,b=5)))
 if(!accuracy) g <- g + facet_wrap(~visit,nrow=1,labeller=labeller(visit=function(x) paste('Baseline to',x)))
 g
}
E <- identity_plot(FALSE)
F <- identity_plot(TRUE)
show<-function(g,x,y,w,h)print(g,vp=viewport(x=x/W,y=y/H,width=w/W,height=h/H),newpage=FALSE)
render<-function(){
 grid.newpage()
 panel_heading('Baseline expression by diagnosis',.49,11.38,W,H)
 panel_heading('Association with symptom improvement',.49,8.45,W,H)
 show(A,7.05,9.98,13.65,2.22)
 # Align the five coordinates in the line chart and bubble matrix.
 gt<-ggplotGrob(CT)
 legend_top <- which(gt$layout$name=='guide-box-top')
 gt$grobs[[legend_top]] <- grobTree(gt$grobs[[legend_top]], vp=viewport(y=unit(.5,'npc')+unit(5,'pt')))
 gb<-ggplotGrob(CB)
 box_id <- which(gb$layout$name=='guide-box-bottom')
 guide <- gb$grobs[[box_id]]$grobs[[1]]
 guide$layout$b[guide$layout$name=='title'] <- guide$layout$b[guide$layout$name=='bar']
 gb$grobs[[box_id]]$grobs[[1]] <- guide
 ww<-unit.pmax(gt$widths,gb$widths);gt$widths<-ww;gb$widths<-ww
 # Move y-title next to the line panel, without moving bubble row labels.
 yi<-which(gt$layout$name=='ylab-l');gt$grobs[[yi]]<-nullGrob();al<-gt$layout[gt$layout$name=='axis-l',]
 gt<-gtable::gtable_add_grob(gt,gridtext::richtext_grob('Correlation with<br>symptom improvement (<i>r</i>)',x=unit(1,'npc')-unit(43,'pt'),rot=90,gp=gpar(fontfamily='Helvetica',fontsize=10.5,lineheight=.9,col=ink)),t=al$t,l=al$l,b=al$b,clip='off')
 pushViewport(viewport(x=3.08/W,y=7.20/H,width=6.5/W,height=2.12/H));grid.draw(gt);popViewport()
 pushViewport(viewport(x=3.08/W,y=3.37/H,width=6.5/W,height=4.75/H));grid.draw(gb);popViewport()
 show(C,8.62,6.48,3.54,2.92)
 show(D,12.20,6.48,3.32,2.92)
show(E,8.39,2.99,4.04,2.73)
 show(F,12.22,2.99,3.28,2.74)
 panel_heading('Cross-visit similarity',7.16,4.90,W,H)
 panel_heading('Cross-visit identification',10.78,4.90,W,H)
 # Place each heading beside its panel letter.
 for(i in 1:2) grid.text(c('Follow-up × functional basis','Follow-up × SA position')[i],
   x=c(7.14,10.76)[i]/W,
   y=8.41/H,just=c('left','top'),
   gp=gpar(fontfamily='Helvetica',fontface='bold',fontsize=12,col=ink))
 # The shade key identifies the two match types in panel e.
 for(i in 1:2){
  x <- c(7.22,8.76)[i]
  for(j in 1:2) grid.rect((x+.055*j)/W,4.48/H,width=unit(1.4,'mm'),height=unit(2.5,'mm'),
   gp=gpar(fill=adjustcolor(identity_colours[j],c(.78,.27)[i]),col=NA))
  grid.text(c('Within-individual','Between-individual')[i],(x+.20)/W,4.48/H,just='left',gp=gpar(fontfamily='Helvetica',fontsize=10,col=ink))
 }
 # Panel f key matches the fill opacity of the bars.
 for(i in 1:2){x<-c(10.98,12.08)[i];cc<-identity_colours[i]
 grid.rect((x+.115)/W,4.48/H,width=unit(2.8,"mm"),height=unit(2.5,"mm"),gp=gpar(fill=adjustcolor(cc,.75),col=NA))
 grid.text(c('Original FC','Residual connectivity')[i],(x+.25)/W,4.48/H,just='left',gp=gpar(fontfamily='Helvetica',fontsize=10,col=ink))}
 for(i in 1:6)grid.text(letters[i],c(.18,.18,6.86,10.48,6.86,10.48)[i]/W,c(11.38,8.45,8.45,8.45,4.90,4.90)[i]/H,just=c('left','top'),gp=gpar(fontfamily='Helvetica',fontface='bold',fontsize=16,col=ink))
}
figure_output <- Sys.getenv('FIG6_OUTPUT_PDF',file.path(out,'Figure6_refined.pdf'))
quartz(type='pdf',file=figure_output,width=W,height=H,family='Helvetica')
render();dev.off()
