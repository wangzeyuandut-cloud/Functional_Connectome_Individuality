library(grid)
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
D <- file.path(out, 'data')
blue<-'#38678A';orange<-'#BC692D';green<-'#167B76';coral<-'#BD6558';purple<-'#806887';ink<-'#202B31';grey<-'#586971';light<-'#DCE2E3'
bm<-readRDS(file.path(D,'network_basis_matrices.rds'));geo<-readRDS(file.path(D,'atlas_display_geometry.rds'));fc<-read.csv(file.path(D,'schematic_matrices.csv'));bold<-read.csv(file.path(D,'mean_BOLD_signal.csv'));co<-read.csv(file.path(D,'clinical_cohort.csv'));grad<-read.csv(file.path(D,'gradient_points.csv'));cent<-read.csv(file.path(D,'gradient_centroids.csv'));power<-read.csv(file.path(D,'harmonic_power.csv'))
T<-function(x,y,s,size=9,col=ink,b=FALSE,just='centre',rot=0)grid.text(s,x,y,just=just,rot=rot,gp=gpar(fontfamily='Helvetica',fontsize=size*1.13,col=col,fontface=if(b)'bold'else'plain'))
L<-function(x,y,x2,y2,col=grey,arr=FALSE,lwd=.7)grid.lines(c(x,x2),c(y,y2),gp=gpar(col=col,lwd=lwd),arrow=if(arr)arrow(length=unit(1.3,'mm'),type='open')else NULL)
C<-function(x,y,r=1,col=blue,edge='white')grid.circle(x,y,r=unit(r,'mm'),gp=gpar(fill=col,col=edge,lwd=.5))
R<-function(x,y,w,h,fill='#F0F4F6',edge=NA)grid.roundrect(x,y,w,h,r=unit(1,'mm'),gp=gpar(fill=fill,col=edge,lwd=.5))
head<-function(letter,title){T(.012,.975,letter,15,b=TRUE,just='left');T(.065,.975,title,12,b=TRUE,just='left')}
vp<-function(x,y,w,h)pushViewport(viewport(x=x,y=y,width=w,height=h))
# Vector heatmap: one PDF rectangle per original matrix cell, row 1 at top.
# Keep the previous palette and per-matrix display normalization unchanged.
H <- function(m,x,y,w=.5,neg=FALSE,signed=FALSE){
  v <- as.vector(m)
  q <- v/max(abs(v))
  z <- if(signed)(q+1)/2 else abs(q)
  pal <- colorRampPalette(if(signed)c(blue,'white',coral) else c('white',if(neg)green else coral))(256)
  fills <- pal[1+round(pmax(0,pmin(1,z))*255)]
  nr <- nrow(m); nc <- ncol(m)
  pushViewport(viewport(x=x,y=y,width=unit(w,'in'),height=unit(w,'in')))
  grid.rect(x=(rep(seq_len(nc),each=nr)-.5)/nc,
            y=1-(rep(seq_len(nr),times=nc)-.5)/nr,
            width=1/nc,height=1/nr,gp=gpar(fill=fills,col=NA))
  grid.rect(gp=gpar(fill=NA,col='#C9D3D8',lwd=.5))
  popViewport()
}

mat<-function(type){z<-fc[fc$matrix==type,];m<-matrix(0,24,24);m[cbind(z$row,z$column)]<-z$scaled;m}
brain<-function(x,y,w,h){vp(x,y,w,h);pushViewport(viewport(xscale=c(-85,85),yscale=c(-110,85)));v<-geo$schaefer[['400']];p<-colorRampPalette(c('#E8EFF2','#86AABC','#4E7D91'))(13);grid.rect(unit(v$x,'native'),unit(v$y,'native'),width=unit(1,'native'),height=unit(1,'native'),gp=gpar(fill=p[(v$label*7)%%13+1],col=NA));popViewport(2)}
arc<-function(x,y,rin,rout,a,b,col){ar<-convertWidth(unit(1,'npc'),'in',TRUE)/convertHeight(unit(1,'npc'),'in',TRUE);t<-seq(a,b,length.out=100)*pi/180;grid.polygon(x+c(rin*cos(t),rout*cos(rev(t))),y+ar*c(rin*sin(t),rout*sin(rev(t))),gp=gpar(fill=col,col=NA))}
scan<-function(x,y,col=blue){R(x,y,.125,.12,adjustcolor(col,.08),col);grid.circle(x-.012,y,r=unit(2.7,'mm'),gp=gpar(fill='white',col=col,lwd=.6));grid.polygon(c(x-.01,x+.025,x+.065,x+.025),c(y-.008,y-.061,y-.061,y-.008),gp=gpar(fill='white',col=col,lwd=.6))}
net<-function(x,y,type='star',col=blue,rad=.041){ar<-convertWidth(unit(1,'npc'),'in',TRUE)/convertHeight(unit(1,'npc'),'in',TRUE);ang<-seq(0,2*pi,length.out=6)[1:5];xx<-x+rad*cos(ang);yy<-y+rad*ar*sin(ang);if(type=='self'){for(i in 1:5){grid.circle(xx[i],yy[i],r=unit(1.9,'mm'),gp=gpar(fill='white',col=col,lwd=.8));C(xx[i],yy[i],.85,col)} }else{for(i in 1:5){if(type=='mesh'){for(j in i:5)L(xx[i],yy[i],xx[j],yy[j],adjustcolor(col,.55),lwd=.7)}else L(x,y,xx[i],yy[i],col,lwd=.8)};C(xx,yy,1.8,col);if(type=='star')C(x,y,2.5,col)}}

# Conceptual connectors are graphic paths, never fitted statistical relations.
curve<-function(x1,y1,x2,y2,col=light,lwd=1,arr=FALSE){t<-seq(0,1,length.out=70);x<-(1-t)^3*x1+3*(1-t)^2*t*(x1+(x2-x1)*.48)+3*(1-t)*t^2*(x1+(x2-x1)*.52)+t^3*x2;y<-(1-t)^3*y1+3*(1-t)^2*t*y1+3*(1-t)*t^2*y2+t^3*y2;grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lineend='round'),arrow=if(arr)arrow(length=unit(1.3,'mm'),type='open')else NULL)}
CH<-as.matrix(read.csv(file.path(D,'group_harmonics_100.csv')))
hbrain<-function(x,y,k,w=.09,h=.16){vp(x,y,w,h);pushViewport(viewport(xscale=c(-85,85),yscale=c(-110,85)));v<-geo$schaefer[['100']];z<-CH[v$label,k];z<-z/max(abs(CH[,k]));pal<-colorRampPalette(c(blue,'#F9F8F3',coral))(256);grid.rect(unit(v$x,'native'),unit(v$y,'native'),width=unit(1,'native'),height=unit(1,'native'),gp=gpar(fill=pal[1+round((z+1)*127.5)],col=NA));popViewport(2)}
person<-function(x,y,col=blue){C(x,y+.026,1.45,col);R(x,y-.008,.021,.041,col);L(x-.006,y-.025,x-.006,y-.051,col,lwd=1.3);L(x+.006,y-.025,x+.006,y-.051,col,lwd=1.3)}
quartz(type='pdf',file=file.path(out, 'Overview_cohort_columns.pdf'),width=14,height=13.06,family='Helvetica');grid.newpage()
# Preserve the original upper layout; extend only the bottom cards into the added canvas.
pushViewport(viewport(x=.5,y=1,height=11.4/13.06,width=1,just=c('centre','top')))
# Left top: real clinical cohort composition.
vp(.19,.73,.35,.50);head('a','Multisite cohort and follow-up')
co <- co[order(co$site),]
total <- sum(co$scans)
# Use a common scale for site comparisons and show visit counts beside it.
T(.03,.88,paste(format(total,big.mark=','),'scans across 10 sites'),13.4,b=TRUE,just='left')
T(.03,.777,'Scans by site',9.5,b=TRUE,just='left')
T(.685,.777,'Scans by visit',9.5,b=TRUE,just='left')
for(i in seq_len(nrow(co))){
 y <- .717-(i-1)*.034
 ww <- .35*co$scans[i]/max(co$scans)
 col <- if(co$site[i]==1) blue else '#BECED5'
 T(.086,y,co$site[i],7.3,col=if(co$site[i]==1)blue else grey,just='right')
 grid.rect(.11+ww/2,y,ww,.020,gp=gpar(fill=col,col=NA))
 T(.129+ww,y,format(co$scans[i],big.mark=','),7.3,col=if(i==1)blue else grey,just='left')
}
visits <- colSums(co[c('baseline','week8','year1')])
visits <- c(visits,total-sum(visits))
for(i in seq_along(visits)){
 y <- .713-(i-1)*.048
 T(.685,y,c('Baseline','8 weeks','1 year','Other')[i],8.5,just='left')
 T(.97,y,format(visits[i],big.mark=','),8.8,b=TRUE,just='right')
}
T(.685,.488,'Site 1 discovery cohort',8.9,b=TRUE,col=blue,just='left')
T(.685,.435,'518 participants',8.5,just='left')
L(.03,.363,.97,.363,light)
T(.03,.307,"Baseline diagnostic groups",10.3,b=TRUE,just="left")
counts <- colSums(co[c("MDD","BD","HC")])
edges <- .03+.94*c(0,cumsum(counts))/sum(counts)
for(i in seq_along(counts)){
 x <- mean(edges[i:(i+1)])
 grid.rect(x,.213,diff(edges)[i],.088,gp=gpar(fill=c("#A75C28","#167B76","#707070")[i],col="white"))
 T(x,.213,paste(counts[i],names(counts)[i]),9.1,col="white",b=TRUE)
}
T(.03,.086,"Clinical measures",9.3,b=TRUE,just="left")
T(.307,.086,"HAMD · HAMA · SHAPS",9.1,just="left")
popViewport()

L(.025,.465,.355,.465,col=light)
vp(.19,.207,.35,.486);head('c','Independent repeated-measures cohort')
# External repeated-measures design, above its fixed-basis projection.
# Show the factorial design instead of a second proportional ring.
T(.04,.829,'41 participants',11,b=TRUE,col=blue,just='left')
T(.97,.829,'492 scans',11,b=TRUE,col=blue,just='right')
T(.04,.703,'3 scanners',9.2,b=TRUE,just='left')
for(i in 1:3){
 x <- c(.19,.50,.81)[i]
 R(x,.617,.275,.070,'#EAF0F3')
 T(x,.617,c('IPCAS','PKU-GE','PKU-Siemens')[i],8.5)
}
T(.04,.517,'4 states',9.2,b=TRUE,just='left')
for(i in 1:4){
 x <- c(.141,.378,.615,.852)[i]
 R(x,.451,.216,.060,'#F1F3F3')
 T(x,.451,c('Rest','Sad recall','Rumination','Distraction')[i],7.7)
}

L(.055,.40,.97,.40,col=light)
pushViewport(viewport(x=.5,y=.465,width=1,height=1))
T(.012,.375,'d',15,b=TRUE,just='left')
T(.065,.375,'Projection onto fixed bases',12,b=TRUE,just='left')
ids<-c(1,3,4,5,2)
ee<-expression(italic(E)[assoc],italic(E)[inter],italic(E)['uni-high'],italic(E)['uni-low'],italic(E)[antag])
stack<-function(x,y,w){
 for(k in 5:1)H(bm[[ids[k]]],x+(3-k)*.017,y-(3-k)*.013,w,neg=k==5)
}
T(.142,.255,'Unseen FC',9,b=TRUE)
T(.82,.255,'Fixed bases',9,b=TRUE)
H(mat('original'),.142,.115,.68,signed=TRUE)
for(k in 5:1) H(bm[[ids[k]]],.813+(3-k)*.021,.115-(3-k)*.013,.55,neg=k==5)
L(.222,.115,.339,.115,arr=TRUE)
L(.707,.115,.642,.115,arr=TRUE)
R(.492,.115,.284,.129,'#E9EFF1')
T(.492,.115,'Least-squares\nprojection',9.5,b=TRUE)
L(.492,.046,.492,-.006,arr=TRUE)
R(.492,-.084,.726,.142,fill='#F5EEE5')
T(.492,-.046,'Hierarchical expression',9.5,b=TRUE)
for(k in 1:5) T(.492+(k-3)*.139,-.114,ee[k],10.4,col="black")
popViewport()
popViewport()
L(.377,-.127,.377,.962,col=light)
# One uninterrupted systems panel combines former b, c and d.
vp(.684,.501,.598,.95);T(.012,.9910526,'b',15,b=TRUE,just='left');T(.065,.9910526,'Shared bases and the cortical hierarchy',12,b=TRUE,just='left')
# One compact first row: discovery, fixed bases, and their two properties.
# Layered FC thumbnails represent a discovery cohort; same saved example reused.
# This stack is a cohort icon, not multiple claimed participant observations.
for(j in 3:1){xx<-.072+(j-1)*.010;yy<-.888+(j-1)*.012
 grid.rect(xx,yy,width=unit(.53,'in'),height=unit(.53,'in'),gp=gpar(fill='white',col=NA))
 H(mat('original'),xx,yy,.53,signed=TRUE)
}
T(.082,.953,'Discovery cohort',8.5,b=TRUE)
# Distribution exported from the user's without-GSR FC data with density().
mid_arrow <- function(left,right){
 mid <- (left+right)/2
 L(mid-.014,.902,mid+.014,.902,arr=TRUE)
}
half_width <- function(inches) convertWidth(unit(inches/2,'in'),'npc',valueOnly=TRUE)
mid_arrow(.092+half_width(.53),.261-.175/2)
dens<-read.csv(file.path(D,'fc_density_without_gsr.csv'))
vp(.261,.902,.175,.080)
xx<-(dens$fc-min(dens$fc))/diff(range(dens$fc))
yy<-dens$density/max(dens$density)*.87
for(positive in c(FALSE,TRUE)){
 keep<-if(positive)dens$fc>=0 else dens$fc<=0
 grid.polygon(c(xx[keep][1],xx[keep],tail(xx[keep],1)),c(0,yy[keep],0),gp=gpar(fill=adjustcolor(if(positive)coral else green,.62),col=NA))
}
grid.lines(xx,yy,gp=gpar(col=ink,lwd=.7))
zx<-(0-min(dens$fc))/diff(range(dens$fc))
grid.lines(c(zx,zx),c(0,.98),gp=gpar(col=grey,lty=2,lwd=.55))
L(0,0,1,0,col=grey,lwd=.5)
T(zx,-.10,'0',6.4,col=grey)
popViewport()
T(.261,.953,'FC distribution',8.5,b=TRUE)
T(.208,.827,'Negative FC\nGroup mean',7,col=green,b=TRUE)
# Anchor leaders inside the actual negative/positive density areas.
density_anchor<-function(z){c(.261-.175/2+.175*(z-min(dens$fc))/diff(range(dens$fc)),.902-.080/2+.080*.87*.55*approx(dens$fc,dens$density,xout=z)$y/max(dens$density))}
q<-density_anchor(-.15);L(.208,.842,q[1],q[2],col=green,arr=TRUE,lwd=.8)
T(.315,.827,'Positive FC\nNMF',7,col=coral,b=TRUE)
q<-density_anchor(.35);L(.315,.842,q[1],q[2],col=coral,arr=TRUE,lwd=.8)
mid_arrow(.261+.175/2,.428-half_width(.48))
for(j in 1:5){i<-c(1,3,4,5,2)[j];x<-.428+(j-1)*.073;H(bm[[i]],x,.907,.48,neg=i==2);T(x,.866,expression(italic(B)[assoc],italic(B)[inter],italic(B)['uni-high'],italic(B)['uni-low'],italic(B)[antag])[[j]],8)}
T(.574,.957,'Five functional bases',9.5,b=TRUE,col=orange)
label_width <- convertWidth(grobWidth(textGrob('Generalizability',gp=gpar(fontfamily='Helvetica',fontface='bold',fontsize=9.5*1.13))),'npc',valueOnly=TRUE)
group_shift <- .875-(.751+label_width/2)
T(.875,.957,'Generalizability',9.5,b=TRUE)
# Curves are specified on a 24-unit square for consistent optical sizes.
stroke <- '#486477'
outline <- gpar(col=stroke,fill=NA,lwd=1.16,lineend='round',linejoin='round')
path <- function(start,segments,fill=NA){
 pts <- matrix(start,nrow=1)
 for(v in segments){
  a<-tail(pts,1); t<-seq(0,1,length.out=15)[-1]
  nextpts<-outer((1-t)^3,as.numeric(a))+outer(3*(1-t)^2*t,v[1:2])+outer(3*(1-t)*t^2,v[3:4])+outer(t^3,v[5:6])
  pts<-rbind(pts,nextpts)
 }
 x<-pts[,1]/24;y<-1-pts[,2]/24
 if(is.na(fill))grid.lines(x,y,gp=outline) else grid.polygon(x,y,gp=gpar(col=stroke,fill=fill,lwd=1.16,linejoin='round'))
}
for(k in 1:3){
 y<-.920-(k-1)*.034
 pushViewport(viewport(x=.766+group_shift,y=y,width=unit(6.0,'mm'),height=unit(6.0,'mm')))
 if(k==1){
  grid.circle(.37,.69,.145,gp=outline)
  path(c(2,20),list(c(2,12,15.6,12,15.6,20)))
  path(c(15,4.5),list(c(20,4.2,21,11.2,16.4,12)))
  path(c(17.4,14.9),list(c(20.6,15.4,22,17.2,22,20)))
 }else if(k==2){
  grid.lines(c(.28,.28,.72,.72,.28),c(.12,.88,.88,.12,.12),gp=outline)
  grid.lines(c(.28,.09,.09,.28),c(.54,.54,.12,.12),gp=outline)
  grid.lines(c(.72,.91,.91,.72),c(.54,.54,.12,.12),gp=outline)
  grid.lines(c(.43,.43,.57,.57),c(.12,.31,.31,.12),gp=outline)
  grid.lines(c(.50,.50),c(.55,.75),gp=outline)
  grid.lines(c(.40,.60),c(.65,.65),gp=outline)
 }else{
  path(c(13.8,15.3),list(c(15,17.3,15.1,19.6,16.6,21.0),c(17.5,21.1,17.7,20.5,17.4,19.8),c(19.7,20.4,22.5,18.4,21.7,15.4),c(20.9,13.3,17.4,13.6,13.8,15.3)),fill='#EDF2F4')
  path(c(2.1,14.5),list(c(.4,13,1.2,10.3,2.7,9),c(2.9,6.4,5.3,5.0,7.3,5.0),c(9.0,3.1,12.3,3.2,14.0,4.2),c(16.7,3.6,19.0,5.3,19.9,6.7),c(22.4,7.7,23.6,10.1,23.0,12.1),c(24,14.4,22.4,16.2,20.0,16.2),c(16.5,16.1,14.9,16.6,12.8,17.5),c(9.8,19.1,7.7,18.2,7.3,16.0),c(5.9,16.5,3.6,16.6,2.1,14.5)),fill='#F5F8F9')
  path(c(7.4,15.6),list(c(7.7,12.5,10.4,12.5,12.4,12.0),c(14.9,11.4,16,11.6,17.1,10.2)))
  path(c(12.3,4.6),list(c(10.5,6.3,12.6,7.4,11.3,9.3)))
  path(c(3.7,10.6),list(c(5.8,11,6.3,9.6,7.2,9.2)))

 }
 popViewport()
 T(.802+group_shift,y,c('Populations','Acquisition sites','Brain atlases')[k],8.6,just='left')
}
# Biological organization follows the user's revised schematic.
# L(.331,.842,.331,.728,col=ink,arr=TRUE,lwd=.8)
# Lift biological organization toward the basis library.
vp(.5,.575,1,.88)
T(.095,.751,'Network topology',9,b=TRUE)
net(.095,.68,'star',coral,.039);T(.105,.605,'Transmodal',8)

net(.10,.53,'self',orange,.039);T(.10,.455,'Intermediate',8)

net(.10,.38,'mesh',blue,.039);T(.105,.305,'Unimodal',8)
# Original measured gradient coordinates; only the display viewport changes.
vp(.48,.55,.58,.44);pushViewport(viewport(xscale=c(-55,50),yscale=c(-20,35)))
npal<-c(Vis=blue,SomMot='#C47767',DorsAttn='#79A478',SalVentAttn='#69A4B2',Limbic='#A298AF',Cont='#D9AB7F',Default='#9C5574')
grid.points(unit(grad$G1,'native'),unit(grad$G2,'native'),pch=16,size=unit(2.05,'mm'),gp=gpar(col=adjustcolor(npal[grad$network],.74)))
grid.points(unit(cent$G1_coord,'native'),unit(cent$G2_coord,'native'),pch=21,size=unit(3,'mm'),gp=gpar(fill=ink,col='white'))
popViewport(2)
px<-.19+(cent$G1_coord+55)/105*.58;py<-.33+(cent$G2_coord+20)/55*.44
ly<-c(.714,.665,.608,.467,.397)
for(i in 1:5){L(.326,ly[i],px[i],py[i],col='#ABB8BD',lwd=.55);T(.320,ly[i],c('Transmodal\nassociation','Transmodal\nantagonistic','Intermediate\nhierarchical','Higher unimodal','Lower unimodal')[i],7.5,just='right')}
L(.205,.345,.205,.758,col=grey,arr=TRUE);T(.189,.56,'Sensory-association',8,col=grey,rot=90)
L(.258,.309,.758,.309,col=grey,arr=TRUE);T(.508,.291,'Visual-somatosensory',8,col=grey)
# Connect harmonics to hierarchy regions, NOT to a DTI schematic.
T(.87,.751,'Structural connectome harmonics',9,b=TRUE)
# A narrow bracket identifies a region spanning the relevant existing centroids.
region_x<-c(max(px[1:2])+.018,px[3]+.018,max(px[4:5])+.018)
region_y<-c(mean(py[1:2]),py[3],mean(py[4:5]))
for(i in 1:3){
 ids<-list(1:2,3,4:5)[[i]];low<-min(py[ids])-.009;high<-max(py[ids])+.009
 # White clearance and a stronger colored bracket preserve visibility over points.
 bx<-c(region_x[i]-.013,region_x[i],region_x[i],region_x[i]-.013)
 by<-c(low,low,high,high)
 grid.lines(bx,by,gp=gpar(col='white',lwd=3.5,linejoin='mitre'))
 grid.lines(bx,by,gp=gpar(col=c('#AD5349','#AD6A26','#38668F')[i],lwd=1.6,linejoin='mitre'))
}
# Vertical harmonic stack aligns each mode with its cortical hierarchy region.
for(i in 1:3){
 x<-.875;y<-c(.68,.53,.38)[i]
 curve(x-.066,y,region_x[i]+.005,region_y[i],col=adjustcolor(c(coral,orange,blue)[i],.72),lwd=.9)
 hbrain(x,y,c(3,6,13)[i],.116,.120)
 T(.875,y-.075,c('Transmodal','Intermediate','Unimodal')[i],7.5,col=grey)
}
popViewport()
T(.012,.346,"e",15,b=TRUE,just="left")
T(.065,.346,"Two properties of connectome individuality",12,b=TRUE,just="left")
vp(.503,.126,.966,.424)
load_table <- function(name) read.csv(file.path(D,paste0(name,".csv")))
sim <- load_table("panel_b_summary")
id <- load_table("identification_summary")
rep_order <- c("coefficient_profile","residual_FC","original_FC")
rows <- match(rep_order,sim$representation)
accuracy <- id$top1_credit[match(rep_order,id$representation)]
names(accuracy) <- rep_order
labs <- c("Hierarchical expression","Residual connectivity","Original FC")

# Both upper plots use the same rows and the same representation colours.
left <- .014
right <- .55
section <- function(x,y,label) T(x,y,label,11,b=TRUE,just="left")
txt <- function(x,y,label,size=8.6,colour=ink,just="left")
 T(x,y,label,size,col=colour,just=just)
ys <- c(.839,.760,.681)
section(left,.932,"Cross-half correlation (r)")
# Centre the combined marker-and-text legend within the left chart.
legend_labels <- c("Within-individual","Between-individual")
legend_widths <- vapply(legend_labels,function(label) {
  label_grob <- textGrob(label,gp=gpar(fontfamily="Helvetica",fontsize=8.5*1.13))
  convertWidth(grobWidth(label_grob),"npc",valueOnly=TRUE)
},numeric(1))
marker_radius <- convertWidth(unit(1.12,"mm"),"npc",valueOnly=TRUE)
text_offset <- marker_radius+.009
legend_gap <- .022
legend_width <- sum(legend_widths)+2*(marker_radius+text_offset)+legend_gap
marker_x <- (left+.473)/2-legend_width/2+marker_radius
for(k in seq_along(legend_labels)){
 C(marker_x,.540,1.12,if(k==1) ink else "white",ink)
 txt(marker_x+text_offset,.540,legend_labels[k],8.5)
 marker_x <- marker_x+text_offset+legend_widths[k]+legend_gap+marker_radius
}
section(.535,.932,"Top-1 identification accuracy (%)")
sx <- function(r) .217+.32*r
ax <- function(p) right+.351*p/100
for(r in c(0,.4,.8)){
 L(sx(r),.65,sx(r),.859,light,lwd=.55)
 txt(sx(r),.614,format(r,nsmall=1),8,grey,"centre")
}
representation_colour <- c(coefficient_profile=orange,residual_FC=green,original_FC="#979797")
for(i in 1:3){
 y <- ys[i]
 txt(left,y,labs[i],9.1)
 a <- sx(sim$median_self[rows[i]]); b <- sx(sim$median_other_all[rows[i]])
 tone <- representation_colour[[rep_order[i]]]
 L(b,y,a,y,tone,lwd=1.6)
 C(b,y,1.42,"white",tone); C(a,y,1.42,tone,tone)
 w<-ax(accuracy[i])-ax(0)
 grid.rect(right+w/2,y,w,.024,gp=gpar(fill=tone,col=NA))
 txt(.984,y,sprintf("%.1f%%",accuracy[i]),9,ink,"right")
}
L(left,.496,.985,.496,light,lwd=.7)
# Expand the lower plots vertically while anchoring their top at the row divider.
vp(.5,.5014,1,1.29)
section(left,.442,"Hierarchical expression")
section(.535,.442,"Residual connectivity")
basis <- c("Assoc","Antag","Inter","Uni-high","Uni-low")
ef <- load_table("rest_task")
clinical <- load_table("clinical_one_year_symptom_correlations")
stopifnot(identical(tolower(basis),ef$basis))
xs <- seq(.079,.397,length.out=5)
profile <- function(values,baseline,scale,col,symbol,line_type=1){
 yy <- baseline+scale*values
 grid.lines(xs,yy,gp=gpar(col=col,lwd=1.45,lty=line_type))
 grid.points(xs,yy,pch=symbol,size=unit(1.7,"mm"),gp=gpar(col=col,fill=col))
}

T(.019,.307,"Rest–task\n effect",8.5,rot=90)

T(.019,.142,"Symptom\n change (r)",8.5,rot=90)
for(i in 1:2){
 b<-c(.252,.092)[i]
 scale<-c(.205,.43)[i]
 tick<-c(.5,.2)[i]
 L(xs[1],b,xs[5],b,light,lwd=.7)
 txt(xs[1]-.016,b,"0",8,grey,"right")
 txt(xs[1]-.016,b+scale*tick,format(tick),8,grey,"right")
}
profile(ef$mean,.252,.205,representation_colour[["coefficient_profile"]],16)
scores<-c("HAMA","HAMD","SHAPS")
score_cols<-c("#804820","#B56A32","#C48961")
for(j in 1:3){
 s<-clinical[clinical$score==scores[j],]
 vals<-s$r[match(basis,s$component)]
 profile(vals,.092,.43,score_cols[j],c(16,17,15)[j],c(1,2,3)[j])
 end_y <- .092+.43*tail(vals,1)
 label_y<-c(.117,.159,.079)[j]
 L(xs[5]+.006,end_y,.413,label_y,score_cols[j],lwd=.65)
 txt(.419,label_y,scores[j],8.1)
}
basis_labels <- expression(italic(B)[plain("assoc")], italic(B)[plain("antag")],
                           italic(B)[plain("inter")], italic(B)[plain("uni-high")],
                           italic(B)[plain("uni-low")])
for(i in seq_along(xs)) T(xs[i],.038,basis_labels[i],9.4)
axis_colour <- "#374E5C"
T(xs[1],-.021,"Transmodal",9.2,col=axis_colour,b=TRUE)
T(xs[5],-.021,"Unimodal",9.2,col=axis_colour,b=TRUE)
T(xs[3],-.003,"SA axis",8.1,col=axis_colour)
L(xs[1]+.057,-.027,xs[5]-.047,-.027,col=axis_colour,arr=TRUE,lwd=1.55)
pairs<-subset(load_table("cross_state_identification"),representation=="Residual FC")
long<-subset(load_table("longitudinal_identification"),scope=="all" & representation=="residual")
values<-list(accuracy[["residual_FC"]],100*pairs$accuracy[pairs$state_A==pairs$state_B],
 100*pairs$accuracy[pairs$state_A!=pairs$state_B],
 100*long$accuracy[match("8 weeks",long$visit)],100*long$accuracy[match("1 year",long$visit)])
labels<-c("Scan halves","Same state","Different states","8 weeks","1 year")
T(.535,.358,"Identification accuracy (%)",8.7,just="left")
context_y <- .309 - (seq_along(labels)-1)*.057
state_y <- context_y[2:3]
T(.535,mean(state_y),"Across\nscanners",8.3,col=grey,just="left")
L(.613,state_y[1],.613,state_y[2],grey,lwd=.7)
for(y in state_y) L(.613,y,.621,y,grey,lwd=.7)
xp<-function(p) .77+.209*p/100
for(tick in c(0,50,100)){
 L(xp(tick),.067,xp(tick),.33,light)
 T(xp(tick),.039,as.character(tick),7.7)
}
for(i in 1:5){
 y<-context_y[i]
 T(if(i %in% 2:3) .63 else .535,y,labels[i],8.4,just="left")
 v<-values[[i]]
 if(length(v)==1) C(xp(v),y,1.3,green,green) else {
  L(xp(min(v)),y,xp(max(v)),y,green,lwd=2.6)
  for(k in range(v))L(xp(k),y-.009,xp(k),y+.009,green,lwd=1.2)
 }
}

popViewport()
dev.off()
