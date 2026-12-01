# Assemble the decomposition and split-scan schematics with the saved results.
suppressPackageStartupMessages({library(ggplot2);library(grid)})
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
p<-readRDS(file.path(out,'data','Figure3_panels.rds'))
roi<-read.csv(file.path(out,'data','roi_results_labeled.csv'))
sums<-read.csv(file.path(out,'data','panel_e_delta_r.csv'))
blue<-'#38678A';orange<-'#BC692D';green<-'#167B76';ink<-'#202B31'
cols<-c('Original FC'='#838383','Five coefficients'=orange,'Residual FC'=green)
original_methods <- c('NMF','Joint-NMF','Semi-NMF','ICA','PCA','Gradient','Dictionary')
methods <- c('NMF','Gradient','PCA','Joint-NMF','Semi-NMF','Dictionary','ICA')
# Move the saved density vertices, boxes and annotation coordinates together.
reorder_method_positions <- function(data){
 for(column in intersect(c('x','xend'),names(data))){
  old_position <- round(data[[column]])
  data[[column]] <- data[[column]]-old_position+
   match(original_methods[old_position],methods)
 }
 data
}
p$e$data <- reorder_method_positions(p$e$data)
for(i in seq_along(p$e$layers)){
 if(is.data.frame(p$e$layers[[i]]$data))
  p$e$layers[[i]]$data <- reorder_method_positions(p$e$layers[[i]]$data)
}
W<-14;H<-11.65;X<-function(x)x/W;Y<-function(y)y/H
set_palette <- function(plot, aesthetic, colours) {
  scale <- plot$scales$get_scales(aesthetic)
  stopifnot(!is.null(scale))
  force(colours)
  scale$palette <- function(n) colours
  plot
}
for (panel in c('b','c','d')) p[[panel]] <- set_palette(p[[panel]], 'colour', cols)
for (panel in c('f','g')) {
 for (aesthetic in c('colour','fill'))
  p[[panel]] <- set_palette(p[[panel]], aesthetic, cols[c('Original FC','Residual FC')])
}
# Match panel e with translucent violins and narrow white box plots.
for (panel in c('f','g')) {
 width <- if (panel == 'f') .30 else .64
 box_width <- if (panel == 'f') .07 else .14
 p[[panel]]$mapping$colour <- NULL
 p[[panel]]$scales$scales <- Filter(function(scale) !('colour' %in% scale$aesthetics), p[[panel]]$scales$scales)
 annotations <- p[[panel]]$layers[-c(1,2)]
 p[[panel]]$layers <- list()
 p[[panel]] <- p[[panel]] +
  geom_violin(width=width, scale='width', trim=TRUE, alpha=.55,
              colour='#202020', linewidth=.35) +
  geom_boxplot(width=box_width, fill='white', colour='#202020',
               linewidth=.3, outlier.shape=NA)
 p[[panel]]$layers <- c(p[[panel]]$layers, annotations)
}
p$e <- set_palette(p$e,'fill',c('Within person'=orange,'Between people'=blue))
sty<-theme(axis.line=element_line(colour=ink, linewidth=.48, lineend='butt'),
 axis.ticks=element_line(colour=ink, linewidth=.38, lineend='butt'),
 axis.ticks.length=unit(-1.1,'mm'),
 text=element_text(family='Helvetica',colour=ink),axis.text=element_text(size=10,colour=ink),axis.title=element_text(size=10.5),axis.title.y=element_text(margin=margin(r=5)),plot.margin=margin(5,8,5,7),legend.text=element_text(size=10))
for(n in names(p))p[[n]]<-p[[n]]+labs(title=NULL,subtitle=NULL,tag=NULL)+sty
# Scale saved in-panel text to match the user's larger schematic labels.
for(n in names(p))for(j in seq_along(p[[n]]$layers)){
 ly<-p[[n]]$layers[[j]]
 if(inherits(ly$geom,'GeomText')){old<-ly$aes_params$size;if(!is.null(old))p[[n]]$layers[[j]]$aes_params$size<-old*1.13}
}
p$e<-p$e+labs(y=expression('Cross-half correlation ('*italic(r)*')'))+theme(axis.text.x=element_text(size=10))
e_x_scale <- p$e$scales$get_scales('x')
e_x_scale$labels <- c('Hierarchical\nexpression','Gradient','PCA','Joint-NMF','Semi-NMF','Dictionary','ICA')
e_fill_scale <- p$e$scales$get_scales('fill')
e_fill_scale$labels <- c('Within-individual','Between-individual')
txt<-function(x,y,s,size=9,col=ink,bold=FALSE,just='centre')grid.text(s,x,y,just=just,gp=gpar(fontfamily='Helvetica',fontsize=size,col=col,fontface=if(bold)'bold' else 'plain'))
ln<-function(x1,y1,x2,y2,col=ink,lwd=.6,arr=FALSE)grid.lines(c(x1,x2),c(y1,y2),gp=gpar(col=col,lwd=lwd),arrow=if(arr)arrow(length=unit(1.4,'mm')) else NULL)
pt<-function(x,y,col,r=1.5)grid.circle(x,y,r=unit(r,'mm'),gp=gpar(fill=col,col=NA))
thumb<-function(key,x,y,w){a<-mats[mats$matrix==key,]; n<-max(a$row); ar<-convertWidth(unit(1,"npc"),"in",valueOnly=TRUE)/convertHeight(unit(1,"npc"),"in",valueOnly=TRUE); rgb<-colorRamp(c('#297D94','white','#CC4540'))((a$scaled+1)/2); cc<-rgb(rgb[,1],rgb[,2],rgb[,3],maxColorValue=255);grid.rect(x+(a$column-.5)/n*w,y+(n-a$row+.5)/n*w*ar,width=w/n,height=w*ar/n,gp=gpar(fill=cc,col=NA));grid.rect(x+w/2,y+w*ar/2,width=w,height=w*ar,gp=gpar(fill=NA,col='#92999F',lwd=.4))}
legendrow<-function(labels,colors,x,y,size=8){for(i in seq_along(labels)){ln(x[i],y,x[i]+.018,y,colors[i],2);txt(x[i]+.025,y,labels[i],size,just='left')}}

# Stylized superior-view brain, not a subject-specific surface or measured tract map.
# ROI nodes use actual atlas R/A centroid projections; only a representative subset
# of connections is shown. The 399-edge counts refer to the original analysis.
brain_network <- function(kind){
  hx<-c(.47,.36,.22,.12,.075,.09,.17,.29,.40,.47,.48,.47)
  hy<-c(.94,.97,.91,.78,.59,.40,.22,.09,.07,.16,.45,.76)
  for(side in c(-1,1)){
    xx<-if(side==-1)hx else 1-hx
    grid.xspline(xx,hy,shape=1,open=FALSE,
      gp=gpar(fill=adjustcolor('#A9B7C3',.18),col=adjustcolor('#7F929F',.52),lwd=.65))
    # Light sulcal curves add anatomical context without obscuring edges.
    folds<-list(rbind(c(.21,.79),c(.31,.74),c(.40,.80)),
                rbind(c(.13,.60),c(.24,.65),c(.36,.59),c(.44,.65)),
                rbind(c(.14,.43),c(.24,.48),c(.34,.40),c(.44,.45)),
                rbind(c(.24,.24),c(.32,.32),c(.43,.27)))
    for(a in folds)grid.xspline(if(side==-1)a[,1] else 1-a[,1],a[,2],shape=1,
        gp=gpar(col=adjustcolor('#8B9CA8',.30),lwd=.5))
  }
  xy<-cbind(.5+.42*roi$R/max(abs(roi$R)),
             .5+.43*(roi$A-mean(range(roi$A)))/(diff(range(roi$A))/2))
  targets<-rbind(c(.27,.79),c(.17,.57),c(.28,.32),c(.40,.65),c(.39,.17),c(.35,.48),
                 c(.73,.79),c(.83,.57),c(.72,.32),c(.60,.65),c(.61,.17),c(.65,.48))
  chosen<-integer()
  for(j in 1:nrow(targets)){
    dist<-rowSums((xy-matrix(targets[j,],nrow(xy),2,byrow=TRUE))^2)
    dist[chosen]<-Inf;chosen<-c(chosen,which.min(dist))
  }
  pos<-xy[chosen,,drop=FALSE];seed<-4L
  if(kind==1) edges<-cbind(seed,setdiff(1:nrow(pos),seed)) else {
    # Reproducible, illustrative random edges with no common seed.
    set.seed(42);pairs<-t(combn(nrow(pos),2));edges<-pairs[sample(nrow(pairs),14),]
  }
  edge_col<-if(kind==1)adjustcolor(orange,.68) else adjustcolor(blue,.65)
  for(j in 1:nrow(edges))ln(pos[edges[j,1],1],pos[edges[j,1],2],pos[edges[j,2],1],pos[edges[j,2],2],edge_col,.8)
  for(j in 1:nrow(pos))grid.circle(pos[j,1],pos[j,2],r=unit(if(kind==1&&j==seed)1.55 else .95,'mm'),
      gp=gpar(fill=if(kind==1&&j==seed)orange else blue,col='white',lwd=.45))
}


show<-function(z,x,y,w,h)print(z,vp=viewport(x=X(x),y=Y(y),width=X(w),height=Y(h)),newpage=FALSE)
T<-function(x,y,s,sz=9,col=ink,b=FALSE,just='centre')txt(X(x),Y(y),s,sz,col,b,just)
L<-function(x,y,xx,yy,col=ink,arr=FALSE)ln(X(x),Y(y),X(xx),Y(yy),col,arr=arr)
legend_in <- function(labels,colors,x,y){
 for(i in seq_along(labels)){
  grid.rect(X(x[i]+.07),Y(y),width=X(.14),height=Y(.08),
            gp=gpar(fill=adjustcolor(colors[i],.55),col=NA))
  T(x[i]+.22,y,labels[i],10,just='left')
 }
}
# Full ordered between-individual pairs and diagonal within-individual matches.
representation_order <- c('coefficient_profile','residual_FC','original_FC')
representation_names <- c('Hierarchical\nexpression','Residual\nconnectivity','Original FC')
representation_colours <- setNames(c(orange,green,'#838383'),representation_names)
b_data <- readRDS(file.path(out,'data','panel_b_distributions.rds'))
b_data$representation <- factor(b_data$representation,levels=representation_order,labels=representation_names)
b_data$match <- factor(b_data$match,levels=c('Within-individual','Between-individual'))
b_data$x <- as.numeric(b_data$representation)+ifelse(b_data$match=='Within-individual',-.18,.18)
bc_theme <- theme_classic(base_family='Helvetica',base_size=11)+sty+
 theme(axis.text.x=element_text(size=10,colour=ink,margin=margin(t=5)),
       axis.text.y=element_text(size=10,colour=ink),
       legend.position='none',plot.margin=margin(5,9,5,8))
b_violin <- ggplot(b_data,aes(x,r,group=interaction(representation,match),fill=representation))+
 geom_hline(yintercept=0,colour='#DCE2E3',linewidth=.3,linetype=3)+
 geom_violin(aes(alpha=match),width=.32,scale='width',trim=TRUE,colour=ink,linewidth=.35)+
 geom_boxplot(width=.075,fill='white',colour=ink,linewidth=.3,outlier.shape=NA)+
 scale_fill_manual(values=representation_colours)+
 scale_alpha_manual(values=c('Within-individual'=.75,'Between-individual'=.27))+
 scale_x_continuous(breaks=1:3,labels=representation_names,limits=c(.50,3.50),expand=c(0,0))+
 scale_y_continuous(breaks=c(-1,0,1),limits=c(-1,1),expand=expansion(mult=c(.02,.04)))+
 labs(x=NULL,y=expression('Correlation ('*italic(r)*')'))+bc_theme
# Separate vertical spans show the difference between the two medians.
median_pairs <- p$b$data[match(representation_order,p$b$data$representation),]
median_pairs$x <- seq_len(nrow(median_pairs))
b_violin <- b_violin +
 geom_segment(data=median_pairs,
              aes(x=x+.40,xend=x+.40,y=median_self,yend=median_other_all),
              inherit.aes=FALSE,colour=ink,linewidth=.5) +
 geom_segment(data=median_pairs,
              aes(x=x+.37,xend=x+.43,y=median_self,yend=median_self),
              inherit.aes=FALSE,colour=ink,linewidth=.5) +
 geom_segment(data=median_pairs,
              aes(x=x+.37,xend=x+.43,y=median_other_all,yend=median_other_all),
              inherit.aes=FALSE,colour=ink,linewidth=.5) +
 geom_text(data=median_pairs,
           aes(x=x+.51,y=(median_self+median_other_all)/2,
               label=sprintf('Delta*italic(r) == "%.3f"',difference_of_medians)),
           inherit.aes=FALSE,colour=ink,size=3.15,angle=90,parse=TRUE)
b_x_scale <- b_violin$scales$get_scales('x')
b_x_scale$limits <- c(.50,3.65)
g_x_scale <- p$g$scales$get_scales('x')
f_x_scale <- p$f$scales$get_scales('x')
network_labels <- c(SalVentAttn='SN', DorsAttn='DAN', Default='DMN', Cont='Cont',
                    SomMot='SMN', Vis='Vis', Limbic='Limb')
f_x_scale$labels <- network_labels[names(f_x_scale$labels)]
stopifnot(length(f_x_scale$labels) == 7L, !anyNA(f_x_scale$labels))
sampling_labels <- c('Seed-based edges','Random whole-brain edges')
g_x_scale$labels <- sampling_labels
c_data <- p$c$data
c_data$representation <- factor(c_data$representation,levels=representation_order,labels=representation_names)
c_data$x <- as.numeric(c_data$representation)+ifelse(c_data$direction=='1to2',-.18,.18)
c_bars <- ggplot(c_data,aes(x,top1_credit,fill=representation))+
 geom_col(aes(alpha=direction),width=.30)+
 geom_text(aes(label=sprintf('%.1f',top1_credit)),vjust=-.7,size=3.0,colour=ink)+
 scale_fill_manual(values=representation_colours)+
 scale_alpha_manual(values=c('1to2'=.75,'2to1'=.27))+
 scale_x_continuous(breaks=1:3,labels=representation_names,limits=c(.50,3.50),expand=c(0,0))+
 scale_y_continuous(breaks=c(0,50,100),limits=c(0,113),expand=c(0,0))+
 labs(x=NULL,y='Accuracy (%)')+bc_theme

render<-function(){
 grid.newpage()
 place_panel(read_panel('decomposition.png'),4.52,10.36,8.10,2.39,W,H)
 place_panel(read_panel('split_scan.png'),11.23,10.36,5.11,2.36,W,H)
 T(.20,11.49,'a',16,b=TRUE,just='left')
 T(9.00,11.49,'b',16,b=TRUE,just='left')
 T(.78,9.10,'Cross-half correlations',12.5,b=TRUE,just='left')
 T(6.10,9.10,'Top-1 identification',12.5,b=TRUE,just='left')
 T(9.98,9.10,'Identification margin',12.5,b=TRUE,just='left')
 show(b_violin,2.78,7.67,5.08,2.10)
 show(c_bars,7.42,7.67,3.35,2.10)
 for(j in 1:2){
  xx <- c(1.12,3.20)[j]
  for(k in 1:3){
   grid.rect(X(xx+(k-2)*.075),Y(8.82),width=X(.07),height=Y(.09),
             gp=gpar(fill=adjustcolor(c(orange,green,'#838383')[k],c(.75,.27)[j]),col=NA))
  }
  T(xx+.17,8.82,c('Within-individual','Between-individual')[j],10,just='left')
  xx <- c(6.55,7.85)[j]
  for(k in 1:3){
   grid.rect(X(xx+(k-2)*.075),Y(8.82),width=X(.07),height=Y(.09),
             gp=gpar(fill=adjustcolor(c(orange,green,'#838383')[k],c(.75,.27)[j]),col=NA))
  }
  T(xx+.17,8.82,c('Half 1 to 2','Half 2 to 1')[j],10,just='left')
 }
 # The margin uses each participant's strongest competing match.
 p_margin <- p$d + labs(x=expression('Self-match '*italic(r)*' − highest non-self '*italic(r))) +
  theme(plot.margin=margin(5,8,5,7))
 p_margin$layers[[2]]$aes_params$colour <- ink
 p_margin$layers[[2]]$aes_params$linewidth <- .45
 show(p_margin,11.55,7.60,3.65,1.96)
 for(i in 1:3){
  xx <- c(10.10,11.45,12.55)[i]
  grid.rect(X(xx),Y(8.78),width=X(.14),height=Y(.08),
            gp=gpar(fill=c(orange,green,'#838383')[i],col=NA))
  T(xx+.13,8.78,c('Hierarchical','Residual','Original FC')[i],
    10,just='left')
 }
 # e: saved densities and white boxes, plus existing summary values.
 vp<-viewport(x=X(4.35),y=Y(4.82),width=X(8.40),height=Y(2.16))
 pushViewport(vp);gt<-ggplotGrob(p$e);grid.draw(gt)
 pn<-gt$layout[gt$layout$name=='panel',]
 pushViewport(viewport(layout=grid.layout(length(gt$heights),length(gt$widths),widths=gt$widths,heights=gt$heights)))
 pushViewport(viewport(layout.pos.col=pn$l:pn$r,layout.pos.row=pn$t:pn$b))
 xp<-deviceLoc(unit(((1:7)-.45)/7.1,'npc'),unit(.5,'npc'))$x
 xs<-convertX(xp,'in',valueOnly=TRUE)
 popViewport(3)
 ss<-sums[match(methods,sums$method),]
 T(1.05,3.55,expression('Median '*Delta*italic(r)),10,just='right')
 T(1.05,3.32,expression('Median within '*italic(r)),10,just='right')
 for(j in 1:2){vals<-ss[[c('delta_r','median_within')[j]]];yy<-c(3.55,3.32)[j];second<-sort(unique(vals),decreasing=TRUE)[2]
  for(i in 1:7){lab<-sprintf('%.3f',vals[i]);T(xs[i],yy,lab,10.5,b=vals[i]==max(vals));if(vals[i]==second){ww<-convertWidth(stringWidth(lab),'in',valueOnly=TRUE)*10.5/12;L(xs[i]-ww/2,yy-.065,xs[i]+ww/2,yy-.065)}}
 }
 legend_in(c('Within-individual','Between-individual'),c(orange,blue),c(2.55,4.85),6.10)
 show(p$f,4.35,1.38,8.40,2.06)
 legend_in(c('Original FC','Residual connectivity'),unname(cols[c(1,3)]),c(2.55,4.85),2.65)
 # Resolve group centres from the actual g plotting panel, including its margins.
 g_table <- ggplotGrob(p$g)
 pushViewport(viewport(x=X(11.25),y=Y(1.99),width=X(4.60),height=Y(2.94)))
 grid.draw(g_table)
 g_panel <- g_table$layout[g_table$layout$name=='panel',]
 pushViewport(viewport(layout=grid.layout(length(g_table$heights),length(g_table$widths),
                     widths=g_table$widths,heights=g_table$heights)))
 pushViewport(viewport(layout.pos.col=g_panel$l:g_panel$r,
                       layout.pos.row=g_panel$t:g_panel$b))
 g_range <- ggplot_build(p$g)$layout$panel_params[[1]]$x.range
 g_centres <- convertX(deviceLoc(unit((c(1.5,3.5)-g_range[1])/diff(g_range),'npc'),
                                 unit(.5,'npc'))$x,'in',valueOnly=TRUE)
 popViewport(3)
 for(k in 1:2){
  cx <- g_centres[k]
  T(cx,5.85,sampling_labels[k],10.5,b=TRUE)
  pushViewport(viewport(x=X(cx),y=Y(5.00),width=X(1.65),height=Y(1.40)))
  brain_network(k)
  popViewport()
  L(cx,4.23,cx,3.94,arr=TRUE)
 }
 g_labels <- c('Original FC','Residual connectivity')
 g_text_widths <- vapply(g_labels,function(label)
  convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily='Helvetica',fontsize=10))),
               'in',valueOnly=TRUE),numeric(1))
 g_item_widths <- .22+g_text_widths
 g_legend_left <- mean(g_centres)-(sum(g_item_widths)+.35)/2
 legend_in(g_labels,unname(cols[c(1,3)]),
           c(g_legend_left,g_legend_left+g_item_widths[1]+.35),.20)
 T(.51,6.10,'Method comparison',11.4,b=TRUE,just='left')
 T(.51,2.65,'Across networks',11.4,b=TRUE,just='left')
 T(9.00,6.10,'Edge sampling',11.4,b=TRUE,just='left')
 # Panel letters drawn last to avoid being obscured by plotting backgrounds.
 for(i in seq_along(letters[3:8])){
  T(c(.20,5.45,9.38,.20,.20,8.68)[i],c(9.10,9.10,9.10,6.10,2.65,6.10)[i],letters[i+2L],16,b=TRUE,just='left')
 }
}
pdf_path <- file.path(out,'Figure3_R.pdf')
temporary_pdf <- tempfile('Figure3_',fileext='.pdf')
quartz(type='pdf',file=temporary_pdf,width=W,height=H,family='Helvetica')
render()
dev.off()
stopifnot(file.copy(temporary_pdf,pdf_path,overwrite=TRUE))
unlink(temporary_pdf)
