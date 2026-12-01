
suppressPackageStartupMessages({library(ggplot2);library(grid)})
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
D<-file.path(out,'data');rd<-function(f)read.csv(file.path(D,f),check.names=FALSE)
# All statistical inputs are existing exported results. No fitting, matching,
# correlations, significance tests, smoothing or resampling are performed here.
k<-rd('Fig1n_CDI_Schaefer400.csv');methods<-rd('Fig3_p2_Reproducibility_Data.csv')
conv<-rd('Fig1p_SampleSize_Convergence.csv');site<-rd('Fig1q_CrossSite_Correlations.csv')
grp<-rd('Fig1o_CrossGroup_Correlations.csv');atlas<-rd('Fig1r_CrossAtlas_CDI.csv')
matchmat<-as.matrix(read.csv(file.path(D,'Fig1s_CrossAtlas_Matching_Matrix.csv'),row.names=1,check.names=FALSE))
blue<-'#38678A';orange<-'#BC692D';green<-'#167B76';ink<-'#202B31'
bkeys<-c('Base 2','Base Neg','Base 3','Base 1','Base 4')
bnames<-c('Transmodal association','Transmodal antagonistic','Intermediate hierarchical','Higher unimodal','Lower unimodal')
bshort<-c('Association','Antagonistic','Intermediate','Higher unimodal','Lower unimodal')
bcols<-setNames(c('#BD6558',green,orange,blue,'#806887'),bkeys)
bs<-function()scale_colour_manual(values=bcols,breaks=bkeys,labels=bshort)
base<-theme_classic(base_size=11,base_family='Helvetica')+theme(axis.line=element_line(colour=ink,linewidth=.48,lineend='butt'),axis.ticks=element_line(colour=ink,linewidth=.38,lineend='butt'),axis.ticks.length=unit(-1.1,'mm'),axis.text.x=element_text(margin=margin(t=4)),axis.text.y=element_text(margin=margin(r=4)),axis.text=element_text(size=10,colour=ink),axis.title=element_text(size=10.5,margin=ggplot2::margin(r=5)),plot.title=element_text(size=12.5,face='bold',hjust=0,margin=ggplot2::margin(b=8)),plot.tag=element_text(size=14,face='bold'),plot.tag.position=c(0,1),plot.margin=ggplot2::margin(4,8,5,6),legend.position='none',panel.grid=element_blank())
label<-function(title,tag,x=NULL,y=NULL)labs(title=title,tag=tag,x=x,y=y)
b<-ggplot(k,aes(k,feature))+geom_hline(yintercept=0,linewidth=.3,linetype=2,colour='#ABB3BA')+geom_vline(xintercept=4,linetype=2,linewidth=.3,colour='#777777')+geom_line(colour=green,linewidth=.55)+geom_point(shape=21,fill='white',colour=green,size=2.1,stroke=.65)+geom_point(data=k[k$k==4,],colour=green,size=2.1)+scale_x_continuous(breaks=3:8)+label('Selection of model order','b','Nonnegative bases (k)','Consistent-Distinctive Index')+base
# Display minimum and mean as distinct statistics, not confidence bounds.
mlabel<-c(nmf='Five bases',ica='ICA',semi_nmf='Semi-NMF',dict='Dictionary',joint_nmf_pos='Joint-NMF',pca='PCA')
methods$Method<-factor(methods$method,levels=methods$method)
c<-ggplot(methods,aes(Method))+geom_segment(aes(y=min,yend=mean,xend=Method),colour='#ABB3BA',linewidth=.65)+geom_point(aes(y=min,shape='Minimum'),colour=blue,size=2.5)+geom_point(aes(y=mean,shape='Mean'),colour=orange,size=2.5)+geom_text(aes(y=min,label=sprintf('%.3f',min)),vjust=1.7,size=3.4,colour=blue)+geom_text(aes(y=mean,label=sprintf('%.3f',mean)),vjust=-.80,size=3.4,colour='#955022')+scale_shape_manual(values=c(Minimum=16,Mean=1),breaks=c('Minimum','Mean'))+scale_x_discrete(labels=mlabel)+scale_y_continuous(limits=c(0,1),breaks=c(0,.25,.5,.75,1),expand=expansion(mult=c(0,.025)))+label('Component reproducibility','c',NULL,'Matched-component correlation')+base+theme(axis.text.x=element_text(size=8))
# Plotting changes only: every saved correlation is retained unchanged.
d<-ggplot(conv,aes(sample_num,feature,colour=group))+
 geom_hline(yintercept=c(.5,.75,1),colour='#E3E7E8',linewidth=.3)+
 geom_line(linewidth=.78,lineend='round')+geom_point(size=.75,alpha=.7)+
 geom_point(data=conv[conv$sample_num==max(conv$sample_num),],size=2,shape=21,fill='white',stroke=.8)+bs()+
 scale_x_continuous(breaks=c(20,100,200,300,400,500),expand=expansion(mult=c(.015,.035)))+
 scale_y_continuous(limits=c(0,1.015),breaks=c(0,.25,.5,.75,1),expand=c(0,0))+
 label('Convergence with sample size','d','Discovery sample size (N)','Basis correlation')+base
long<-function(z,id){do.call(rbind,lapply(bkeys,function(b)data.frame(z[,id,drop=FALSE],basis=b,value=z[[b]],check.names=FALSE)))}
sitelong<-long(site,c('Site','sample_remain'))
sitelong$x<-sitelong$sample_remain
sitekey<-aggregate(Site~sample_remain,site,function(s)paste(sub('Site ','',s),collapse='/'))
# Actual retained site sample sizes; no fit, no x jitter, no site-connecting line.
e<-ggplot(sitelong,aes(x,value,colour=basis))+
 geom_vline(data=sitekey,aes(xintercept=sample_remain),colour='#EEF0F1',linewidth=.22)+
 geom_hline(yintercept=c(0,.5,1),colour='#E3E7E8',linewidth=.3)+
 geom_point(aes(shape=basis),size=2.1,alpha=.93,stroke=.4)+scale_shape_manual(values=setNames(c(16,17,15,18,3),bkeys))+
 geom_text(data=sitekey,aes(sample_remain,1.07,label=paste0('S',Site)),inherit.aes=FALSE,size=2.35,colour='#66737C')+
 bs()+scale_x_continuous(breaks=c(50,100,200,300,400),expand=expansion(mult=c(.035,.045)))+
 scale_y_continuous(limits=c(-.1,1.12),breaks=c(0,.25,.5,.75,1),expand=c(0,0))+
 label('Cross-site generalizability','e','Retained sample size per site (N)','Basis correlation')+base
# Fixed horizontal offsets only, no random jitter or new statistics.
grouplong<-long(grp,'group');grouplong$x<-match(grouplong$group,c('Age','Sex','MDD','BD','HC'))+(match(grouplong$basis,bkeys)-3)*.12
f<-ggplot(grouplong,aes(x,value,colour=basis))+
 geom_hline(yintercept=c(.5,.75,1),colour='#E3E7E8',linewidth=.3)+
 geom_point(aes(shape=basis),size=2,alpha=.93)+scale_shape_manual(values=setNames(c(16,17,15,18,3),bkeys))+bs()+
 # n counts unique Site 1 participants with the relevant subgroup label; repeat scans count once.
 scale_x_continuous(breaks=1:5,labels=c('Age (≤25 / >25)','Sex (M / F)','MDD','BD','HC') |>
   paste(c('n = 271 / 245','n = 179 / 339','n = 231','n = 80','n = 160'),sep='\n'))+
 scale_y_continuous(limits=c(0,1.02),breaks=c(0,.5,1),expand=c(0,0))+
 label(NULL,NULL,NULL,'Basis correlation')+base
acols<-c('Schaefer 100'=blue,'Schaefer 200'=orange,'Schaefer 400'='#806887','Power 264'=green)
# Schaefer 400 is the exact existing panel-b series, not a new analysis.
atlas4<-rbind(atlas,data.frame(feature=k$feature,k=k$k,template='Schaefer 400'))
g<-ggplot(atlas4,aes(k,feature,colour=template))+geom_vline(xintercept=4,linetype=2,linewidth=.3,colour='#777777')+geom_hline(yintercept=0,linetype=2,linewidth=.3,colour='#ABB3BA')+geom_line(linewidth=.5)+geom_point(shape=21,fill='white',size=2,stroke=.6)+scale_colour_manual(values=acols)+scale_x_continuous(breaks=3:8)+label(NULL,NULL,'Nonnegative bases (k)','Consistent-Distinctive Index')+base+theme(legend.position='none')
hd<-expand.grid(x=1:4,y=1:4);hd$value<-as.vector(matchmat)
# as.vector() is column-major: first expand.grid coordinate is the matrix row.
hd<-data.frame(x=rep(1:4,each=4),y=rep(1:4,4),value=as.vector(matchmat))
hnames<-expression(italic(B)[assoc],italic(B)[inter],italic(B)['uni-high'],italic(B)['uni-low'])
h<-ggplot(hd,aes(x,y,fill=value))+geom_tile(colour='white',linewidth=.45)+geom_text(aes(label=sprintf('%.2f',value)),size=3)+scale_fill_gradient2(low=green,mid='white',high='#BD6558',limits=c(-1,1),breaks=c(-1,0,1))+scale_x_continuous(breaks=1:4,labels=hnames,expand=c(0,0))+scale_y_reverse(breaks=1:4,labels=hnames,expand=c(0,0))+coord_equal()+label(NULL,NULL,'Power 264','Schaefer 400')+base+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_text(size=7),axis.title=element_text(size=9),legend.position='right',legend.title=element_blank(),legend.text=element_text(size=7))+guides(fill=guide_colourbar(barheight=unit(21,'mm'),barwidth=unit(2,'mm')))
# Existing plotting materials from the same saved NMF bases used in Figure 2.
txt<-function(x,y,s,size=9,col=ink,bold=FALSE,just='centre')grid.text(s,x,y,just=just,gp=gpar(fontfamily='Helvetica',fontsize=size,col=col,fontface=if(bold)'bold' else 'plain'))
ln<-function(x1,y1,x2,y2,col='#8A939B',arr=FALSE)grid.lines(c(x1,x2),c(y1,y2),gp=gpar(col=col,lwd=.7),arrow=if(arr)arrow(length=unit(1.5,'mm')) else NULL)
heat<-function(mat,x,y,w,neg=FALSE){n<-nrow(mat);ar<-convertWidth(unit(1,'npc'),'in',valueOnly=TRUE)/convertHeight(unit(1,'npc'),'in',valueOnly=TRUE);v<-as.vector(mat);lim<-max(abs(v));cc<-if(neg)colorRamp(c('white',green))(abs(v)/lim) else colorRamp(c('white','#BD6558'))(pmax(0,v)/lim);grid.rect(x+(rep(1:n,each=n)-.5)/n*w,y+(n-rep(1:n,n)+.5)/n*w*ar,width=w/n,height=w*ar/n,gp=gpar(fill=rgb(cc[,1],cc[,2],cc[,3],maxColorValue=255),col=NA))}
# True atlas display geometry: superior projections of saved label volumes,
# plus Power's saved MNI centroids. These are illustrations, not statistics.
atlasgeom<-readRDS(file.path(D,'atlas_display_geometry.rds'))
atlasbrain<-function(n,col){
 pushViewport(viewport(xscale=c(-85,85),yscale=c(-110,85)))
 v<-atlasgeom$schaefer[[if(n=='Power')'400' else as.character(n)]]
 if(n=='Power'){
  grid.rect(unit(v$x,'native'),unit(v$y,'native'),width=unit(1,'native'),height=unit(1,'native'),gp=gpar(fill='#EEF1F3',col=NA))
  z<-atlasgeom$power
  grid.points(unit(z$x,'native'),unit(z$y,'native'),pch=16,size=unit(.6,'mm'),gp=gpar(col=adjustcolor(col,.64)))
 }else{
  # Label IDs control categorical tint only; no measured intensity is implied.
  pal<-colorRampPalette(c('#E4EBEF',col,'#B9CDD2'))(13)
  grid.rect(unit(v$x,'native'),unit(v$y,'native'),width=unit(1,'native'),height=unit(1,'native'),gp=gpar(fill=pal[(v$label*7)%%13+1],col=NA))
 }
 popViewport()
}
person<-function(x,y,col,scale=1){
 grid.circle(x,y+.026*scale,r=unit(1.25*scale,'mm'),gp=gpar(fill=col,col=NA))
 grid.roundrect(x,y-.002*scale,width=.014*scale,height=.032*scale,r=unit(.7,'mm'),gp=gpar(fill=col,col=NA))
 for(dx in c(-.004,.004))grid.lines(c(x+dx*scale,x+dx*scale),c(y-.01*scale,y-.037*scale),gp=gpar(col=col,lwd=1.8*scale,lineend='round'))
}
groupconcept<-function(){
 # Conceptual person icons, independent of measured participant data.
 for(j in 1:2){xx<-c(.072,.156)[j];person(xx-.01,.312,blue,.76);person(xx+.01,.312,orange,if(j==1).94 else .76)}
 txt(.072,.265,'Age',7.5);txt(.156,.265,'Sex',7.5)
 for(j in 1:3){xx<-.238+(j-1)*.035;grid.circle(xx,.308,r=unit(3.1,'mm'),gp=gpar(fill=c('#E2EDF4','#F4E9DC','#E0EEEA')[j],col=NA));txt(xx,.308,c('MDD','BD','HC')[j],6)}
 txt(.273,.265,'Clinical groups',7.5)
 ln(.043,.248,.300,.248,col='#DCE2E6')
}
fullbases<-readRDS(file.path(D,'existing_full_basis_matrices.rds'))
# Fixed 0..2 for positive bases and 0..-2 for the negative basis.
# Dense matrices are embedded at their native pixel resolution; typography stays vector.
fullheat<-function(m,x,y,w,neg=FALSE){
 limit<-2
 pal<-colorRampPalette(c('white',if(neg)green else '#BD6558'))(256)
 cols<-matrix(pal[1+round(pmin(abs(m)/limit,1)*255)],nrow(m),ncol(m))
 grid.raster(as.raster(cols),x=x,y=y,width=unit(w,'npc'),height=convertWidth(unit(w,'npc'),'in'),interpolate=FALSE)
 grid.rect(x,y,width=w,height=convertWidth(unit(w,'npc'),'in'),gp=gpar(fill=NA,col='#CBD2D7',lwd=.35))
}
bar<-function(x,y,neg=FALSE,w=.084,limit=2){
 pal<-colorRampPalette(c('white',if(neg)green else '#BD6558'))(100)
 grid.raster(as.raster(matrix(pal,nrow=1)),x,y,width=w,height=.003,interpolate=FALSE)
 grid.rect(x,y,width=w,height=.003,gp=gpar(fill=NA,col='#C9D1D4',lwd=.36))
 txt(x-w/2-.006,y,'0',10,just='right')
 txt(x+w/2+.006,y,if(neg) paste0('−',limit) else as.character(limit),10,just='left')
}
splitres<-readRDS(file.path(D,'split_half_matched_matrices.rds'))
splitheat<-function(k,x,y,w){
 m<-splitres$matrices[[as.character(k)]];hh<-w*10.5/14.0
 pal<-colorRampPalette(c(green,'white','#BD6558'))(256)
 for(i in seq_len(k))for(j in seq_len(k)){
  xx<-x+(j-(k+1)/2)*w/k;yy<-y+((k+1)/2-i)*hh/k
  grid.rect(xx,yy,width=w/k,height=hh/k,gp=gpar(fill=pal[1+round((m[i,j]+1)/2*255)],col='white',lwd=.25))
  txt(xx,yy,sprintf('%.2f',m[i,j]),if(k<=4)6 else 4.6)
 }
 for(i in seq_len(k))for(j in seq_len(k)){
  color<-if(i==j && m[i,j]==min(diag(m)))blue else if(i!=j && m[i,j]==max(m[row(m)!=col(m)]))orange else NA
  if(!is.na(color))grid.rect(x+(j-(k+1)/2)*w/k,y+((k+1)/2-i)*hh/k,width=w/k,height=hh/k,gp=gpar(fill=NA,col=color,lwd=1.3))
 }
 grid.rect(x,y,width=w,height=hh,gp=gpar(fill=NA,col=if(k==4)green else '#C9D1D6',lwd=if(k==4)1.5 else .4))
 txt(x,y+hh/2+.011,paste0('k = ',k,if(k==4)'  (selected)' else ''),8,bold=TRUE,col=if(k==4)green else ink)
 txt(x,y-hh/2-.008,sprintf('Index = %.3f',splitres$summary$index[splitres$summary$k==k]),6.5)
}
# A gtable row shares the exact x coordinates of the curve panel.
inline_selection<-function(){
 p<-b+labs(tag=NULL,title=NULL,subtitle=NULL,x='Nonnegative bases (k)')+theme(plot.title=element_text(size=10.5,face='bold',hjust=.5),plot.subtitle=element_text(size=8,hjust=.5))
 gt<-ggplotGrob(p);panel<-gt$layout[gt$layout$name=='panel',];axisrow<-gt$layout[gt$layout$name=='axis-b','b']
 xr<-ggplot_build(p)$layout$panel_params[[1]]$x.range
 children<-list();pal<-colorRampPalette(c(green,'white','#BD6558'))(256)
 for(kk in 3:8){m<-splitres$matrices[[as.character(kk)]];xx<-(kk-xr[1])/diff(xr);cols<-matrix(pal[1+round((m+1)/2*255)],nrow(m))
 # Vector tiles retain sharp boundaries at any PDF zoom.
 for(rr in 1:kk)for(cc in 1:kk)children<-c(children,list(rectGrob(
 x=unit(xx,'npc')+unit((cc-(kk+1)/2)*.40/kk,'in'),
 y=unit(.5,'npc')+unit(((kk+1)/2-rr)*.40/kk,'in'),
 width=unit(.40/kk,'in'),height=unit(.40/kk,'in'),
 gp=gpar(fill=cols[rr,cc],col=NA))))
 children<-c(children,list(rectGrob(x=xx,y=.50,width=unit(.40,'in'),height=unit(.40,'in'),gp=gpar(fill=NA,col=if(kk==4)green else '#C7D0D5',lwd=if(kk==4)1.5 else .4))))
 }
 gt<-gtable::gtable_add_rows(gt,unit(.50,'in'),pos=axisrow)
 gt<-gtable::gtable_add_grob(gt,gTree(children=do.call(gList,children)),t=axisrow+1,l=panel$l,r=panel$r,clip='off',name='matched-matrix-strip')
 gt
}
building<-function(x,y,col=blue){
 grid.roundrect(x,y,width=.025,height=.031,r=unit(.6,'mm'),gp=gpar(fill=adjustcolor(col,.12),col=col,lwd=.7))
 for(dx in c(-.006,.006))for(dy in c(-.008,0,.008))grid.rect(x+dx,y+dy,width=.0037,height=.0037*10.5/14.0,gp=gpar(fill=col,col=NA))
}
# Estimate the densities from all 1,521 correlations per basis.
windows <- read.csv(file.path(D,"sliding_window_correlations.csv"))
sliding <- ggplot(windows,aes(r,colour=basis))+
 geom_density(linewidth=.68,bounds=c(-1,1),key_glyph='path')+
 scale_colour_manual(values=bcols,breaks=bkeys,labels=expression(italic(B)[assoc],italic(B)[antag],italic(B)[inter],italic(B)['uni-high'],italic(B)['uni-low']))+
 scale_x_continuous(limits=c(.49,1),breaks=seq(.5,1,.1))+
 coord_cartesian(xlim=c(.49,1),expand=FALSE)+
 labs(x='Local cross-half correlation (r)',y='Density')+base+
 theme(legend.position='inside',legend.position.inside=c(.015,.98),legend.justification=c(0,1),
 legend.title=element_blank(),legend.key.width=unit(4,'mm'),legend.background=element_blank())
site_order <- with(site,Site[order(sample_remain,as.integer(sub("Site ","",Site)))])
sitelong$site_label <- factor(sitelong$Site,levels=site_order)
site_labels <- with(site,setNames(paste0(Site,"\n", "n = ",sample_remain),Site))
e <- ggplot(sitelong,aes(site_label,value,colour=basis,shape=basis))+
 geom_hline(yintercept=c(0,.5,1),colour='#E3E7E8',linewidth=.28)+
 geom_point(position=position_dodge(width=.50),size=1.85)+bs()+
 scale_shape_manual(values=setNames(c(16,17,15,18,3),bkeys))+
 scale_x_discrete(labels=site_labels)+scale_y_continuous(breaks=c(0,.5,1),limits=c(-.1,1.03))+
 labs(x=NULL,y='Basis correlation')+base+theme(axis.text.x=element_text(size=9.9))
# Physical layout matches the overview's 14-inch width, Helvetica typography,
# muted ink and clear, left-aligned hierarchy. Data objects above are unchanged.
W<-14;H<-13.15
page_height <- H + .48
X<-function(x)x/W;Y<-function(y)y/H
heading<-function(x,y,letter,title,size=12.5){
 txt(X(x),Y(y),letter,16,bold=TRUE,just='left')
 txt(X(x+.32),Y(y),title,size,bold=TRUE,just='left')
}
showplot<-function(p,x,y,w,h){print(p+labs(title=NULL,subtitle=NULL,tag=NULL),vp=viewport(x=X(x),y=Y(y),width=X(w),height=Y(h)),newpage=FALSE)}
render<-function(){grid.newpage()
 pushViewport(viewport(y=1,height=H/page_height,just=c("centre","top")))
 # Row 1: matrices and legends share fixed baselines.
 matrices<-c(fullbases[['400']],list(fullbases$antagonistic))
 for(i in 1:5){
  left<-.25+(i-1)*2.75;xx<-left+1.22
  txt(X(left),Y(12.96),letters[i],14,bold=TRUE,just='left')
  txt(X(xx),Y(12.96),c('Transmodal association','Intermediate hierarchical','Higher unimodal','Lower unimodal','Transmodal antagonistic')[i],10.4,bold=TRUE)
  fullheat(matrices[[i]],X(xx),Y(11.77),X(2.10),neg=i==5)
 }
 legend_centre <- .25 + 2*2.75 + 1.22
 legend_size <- 11.2
 bar(X(legend_centre-.80),Y(10.54),w=X(.76))
 bar(X(legend_centre+.80),Y(10.54),neg=TRUE,w=X(.76))
 txt(X(legend_centre),Y(10.33),"Connection weight",legend_size)
 # Row 2: aligned headings, wider density panel, matched plot heights.



 pushViewport(viewport(x=X(2.65),y=Y(8.18),width=X(4.90),height=Y(2.72)));grid.draw(inline_selection());popViewport()
 showplot(sliding+theme(legend.text=element_text(size=12),legend.key.height=unit(4.6,'mm')),7.25,8.34,3.95,2.32)
 showplot(d,11.55,8.34,4.35,2.32)
 # Row 3: group and site results form one matched module.


 # Align brackets to the actual group centres in the plot.
 group_plot <- ggplotGrob(f+labs(tag=NULL,title=NULL)+theme(axis.text.x=element_text(size=10)))
 pn <- group_plot$layout[group_plot$layout$name=="panel",]
 xr <- ggplot_build(f)$layout$panel_params[[1]]$x.range
 nx <- function(x)(x-xr[1])/diff(xr)
 group_plot <- gtable::gtable_add_rows(group_plot,unit(.53,"in"),pos=pn$t-1)
 top <- gTree(children=gList(
   textGrob(c("Between subgroups","Diagnostic groups versus full baseline sample"),
     x=unit(nx(c(1.5,4)),"npc"),y=.67,gp=gpar(fontfamily="Helvetica",fontsize=10,col=ink)),
   segmentsGrob(x0=unit(nx(c(.85,2.85)),"npc"),x1=unit(nx(c(2.15,5.15)),"npc"),
     y0=.25,y1=.25,gp=gpar(col="#87949A",lwd=.7)),
   segmentsGrob(x0=unit(nx(c(.85,2.15,2.85,5.15)),"npc"),x1=unit(nx(c(.85,2.15,2.85,5.15)),"npc"),
     y0=.25,y1=.16,gp=gpar(col="#87949A",lwd=.7))))
 group_plot <- gtable::gtable_add_grob(group_plot,top,t=pn$t,l=pn$l,r=pn$r)
 pushViewport(viewport(x=X(3.54),y=Y(5.34),width=X(6.56),height=Y(2.39)))
 grid.draw(group_plot);popViewport()
 showplot(e,10.52,5.32,6.58,2.40)
 # Shared full-name legend, antagonistic last.
 legend_order <- c(1,3,4,5,2)
 label_width <- vapply(bnames[legend_order],function(name){
  convertWidth(grobWidth(textGrob(name,gp=gpar(fontfamily='Helvetica',fontsize=legend_size))),'in',TRUE)
 },numeric(1))
 gap <- .35
 start <- (W-sum(label_width+.22)-4*gap)/2
 for(j in seq_along(legend_order)){
  i <- legend_order[j]
  ln(X(start),Y(3.97),X(start+.15),Y(3.97),bcols[i])
  grid.points(unit(X(start+.075),'npc'),unit(Y(3.97),'npc'),pch=c(16,17,15,18,3)[i],size=unit(1.55,'mm'),gp=gpar(col=bcols[i]))
  txt(X(start+.22),Y(3.97),bnames[i],legend_size,just='left')
  start <- start+.22+label_width[j]+gap
 }
 # Use a single visual row above k and m; keep l's atlas names on the axes.
 atlas_names <- names(acols)
 for(i in seq_along(atlas_names)){
  xx <- .97+(i-1)*1.08
  pushViewport(viewport(x=X(xx),y=Y(3.04),width=X(.72),height=Y(.72)))
  atlasbrain(c('100','200','400','Power')[i],acols[i]);popViewport()
  txt(X(xx),Y(2.59),atlas_names[i],10,col=acols[i])
 }
 showplot(g,2.52,1.13,4.58,2.67)
 matched_atlases <- c("Schaefer 400","Power 264")
 matched_x <- c(6.43,7.87)
 for(i in seq_along(matched_atlases)){
  pushViewport(viewport(x=X(matched_x[i]),y=Y(3.07),width=X(.64),height=Y(.64)))
  atlasbrain(c("400","Power")[i],acols[matched_atlases[i]])
  popViewport()
  txt(X(matched_x[i]),Y(2.70),matched_atlases[i],9.8,col=acols[matched_atlases[i]])
 }
 ln(X(6.80),Y(3.07),X(7.50),Y(3.07),col="#85939B")
 showplot(h+theme(axis.text=element_text(size=12),
                  axis.text.x=element_text(size=11.3,angle=0,hjust=.5),
                  axis.title=element_text(size=10.5),legend.text=element_text(size=10)),
          7.04,1.20,4.43,2.92)
 method_labels <- mlabel
 method_labels[c('nmf','dict')] <- c('Five\nbases','Dict.\nlearning')
 method_scale <- c$scales$get_scales('x')
 method_scale$labels <- method_labels
 showplot(c+theme(axis.text.x=element_text(size=10.1,angle=0,hjust=.5,vjust=.5)),
          11.59,1.40,4.43,3.35)
 grid.points(unit(X(c(11.05,12.07)),'npc'),unit(Y(c(3.18,3.18)),'npc'),
             pch=c(16,1),size=unit(1.9,'mm'),gp=gpar(col=c(blue,orange)))
 txt(X(11.16),Y(3.18),'Minimum',10,just='left')
 txt(X(12.18),Y(3.18),'Mean',10,just='left')
 # Section titles align with the leading letter and keep the plot area clear.
 headings <- c('Model order','Local reproducibility','Sample-size convergence',
               'Participant subgroups','Acquisition sites',
               'Model order by atlas','Cross-atlas correspondence','Method comparison')
 x <- c(.25,5.30,9.42,.25,7.30,.25,4.97,9.42)
 y <- c(rep(9.99,3),rep(6.65,2),rep(3.54,3))
 for(i in seq_along(headings)) txt(X(x[i]+.29),Y(y[i]),headings[i],11.4,bold=TRUE,just='left')
 # Draw panel letters last so plot backgrounds cannot obscure them.
 txt(X(.25),Y(9.99),'f',16,bold=TRUE,just='left')
 txt(X(5.30),Y(9.99),'g',16,bold=TRUE,just='left')
 txt(X(9.42),Y(9.99),'h',16,bold=TRUE,just='left')
 txt(X(.25),Y(6.65),'i',16,bold=TRUE,just='left')
 txt(X(7.30),Y(6.65),'j',16,bold=TRUE,just='left')
 for(i in 1:3) txt(X(c(.25,4.97,9.42)[i]),Y(3.54),c('k','l','m')[i],16,bold=TRUE,just='left')
 popViewport()
}
layout_pdf <- tempfile(fileext=".pdf")
if(Sys.info()[['sysname']]=='Darwin')quartz(type='pdf',file=layout_pdf,width=W,height=page_height,family='Helvetica') else cairo_pdf(layout_pdf,width=W,height=page_height,family='Helvetica')
render();dev.off()


# Export at 180 mm with vector text and the original layout proportions.
# Set FIGURE1_PYTHON to a Python executable with pypdf if needed.
candidates <- unique(c(Sys.getenv("FIGURE1_PYTHON"), Sys.which("python3")))
available <- Filter(function(exe) nzchar(exe) && file.exists(exe) &&
  system2(exe, c("-c", shQuote("import pypdf")), stdout=FALSE, stderr=FALSE)==0, candidates)
if(!length(available)) stop("Set FIGURE1_PYTHON to a Python executable with pypdf installed.")
resize <- paste(c(
 "from pypdf import PdfReader, PdfWriter",
 "import sys",
 "page = PdfReader(sys.argv[1]).pages[0]",
 "page.scale_by((180 * 72 / 25.4) / float(page.mediabox.width))",
 "writer = PdfWriter()",
 "writer.add_page(page)",
 "with open(sys.argv[2], 'wb') as output: writer.write(output)"
), collapse="\n")
staged <- tempfile(tmpdir=out,fileext=".pdf")
status <- system2(available[[1]],c("-c",shQuote(resize),shQuote(layout_pdf),shQuote(staged)))
if(status!=0 || !file.rename(staged,file.path(out,"Figure1.pdf"))) stop("Final PDF export failed.")
unlink(layout_pdf)
