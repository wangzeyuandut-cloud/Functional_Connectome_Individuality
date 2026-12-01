# R-only atlas projections. Each visible voxel keeps its original parcel value.
# These are volumetric atlas projections, not inflated cortical surfaces.
library(grid)
library(RNifti)
harmonic_values <- as.matrix(read.csv(file.path(out,'data','group_harmonics_100.csv')))
stopifnot(identical(dim(harmonic_values),c(100L,100L)))
harmonic_views<-readRDS(file.path(out,'data','harmonic_view_geometry.rds'))
# Same watercolor palette as overview; original fixed -0.2 to 0.2 scale.
harmonic_palette <- colorRampPalette(c('#38678A','#F9F8F3','#BD6558'))(401)
hcolor <- function(z) harmonic_palette[1+round((pmax(-.2,pmin(.2,z))+.2)*1000)]
draw_harmonic_brain <- function(v,k,x,y,w,h){
 pushViewport(viewport(x=x,y=y,width=w,height=h,xscale=mean(range(v$y-v$width/2,v$y+v$width/2))+c(-108,108),yscale=c(-56,91)))
 grid.rect(unit(v$y,'native'),unit(v$z,'native'),width=unit(v$width,'native'),height=unit(1,'native'),gp=gpar(fill=hcolor(harmonic_values[v$label,k]),col=NA))
 popViewport()
}
draw_harmonic_row <- function(k,title,tag=NULL,standalone=FALSE){
 fs<-if(standalone)12 else 10.4
 if(!is.null(title))grid.text(title,.46,.93,gp=gpar(fontfamily='Helvetica',fontsize=fs,fontface='bold'))
 if(!is.null(tag))grid.text(tag,.018,.93,just='left',gp=gpar(fontfamily='Helvetica',fontsize=11,fontface='bold'))
 # Equal visible-outline gaps, rather than equally spaced uncentred viewports.
 brain_w <- .19
 spans <- vapply(harmonic_views,function(v)diff(range(v$y-v$width/2,v$y+v$width/2)),numeric(1))
 visible_w <- brain_w*spans/216
 gap <- .045
 left <- .47-(sum(visible_w)+3*gap)/2
 centres <- left+cumsum(visible_w)-visible_w/2+(0:3)*gap
 for(i in 1:4)draw_harmonic_brain(harmonic_views[[i]],k,centres[i],.47,brain_w,.567)
 # Vector legend, with enough separation from cortex and titles.
 zz<-seq(-.2,.2,length.out=200)
 grid.rect(.912,.20+(seq_along(zz)-.5)/200*.56,.010,.56/200,gp=gpar(fill=hcolor(zz),col=NA))
 for(z in c(-.2,0,.2))grid.text(format(z,trim=TRUE),.929,.20+(z+.2)/.4*.56,just='left',gp=gpar(fontfamily='Helvetica',fontsize=if(standalone)8 else 9))
 if(standalone)for(i in 1:4)grid.text(names(harmonic_views)[i],centres[i],.06,gp=gpar(fontfamily='Helvetica',fontsize=8,col='#67747D'))
}
harmonic_titles<-c('Harmonic 3 (Transmodal association & antagonistic)','Harmonic 6 (Intermediate hierarchical)','Harmonic 13 (Higher & lower unimodal)')
draw_harmonics_in_figure <- function(){
 for(i in 1:3){pushViewport(viewport(x=.59,y=c(.232,.140,.048)[i],width=.35,height=.087));draw_harmonic_row(c(3,6,13)[i],harmonic_titles[i],letters[21+i]);popViewport()}
}
