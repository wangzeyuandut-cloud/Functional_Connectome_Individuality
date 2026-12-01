read_panel <- function(name) {
  png::readPNG(file.path(Sys.getenv('NMF_STAGE'),name))
}

place_panel <- function(image,x,y,max_width,max_height,canvas_width,canvas_height) {
  ratio <- dim(image)[2]/dim(image)[1]
  width <- min(max_width,max_height*ratio)
  height <- width/ratio
  grid::grid.raster(image,x=x/canvas_width,y=y/canvas_height,
                    width=grid::unit(width,'in'),height=grid::unit(height,'in'),
                    interpolate=TRUE)
}

panel_heading <- function(label,x,y,width,height) {
  grid::grid.text(label,x=x/width,y=y/height,just=c('left','top'),
                  gp=grid::gpar(fontfamily='Helvetica',fontsize=12,
                                fontface='bold',col='#202B31'))
}

draw_repeated_measures <- function(x,y,w,h,canvas_width,canvas_height) {
  pushViewport(viewport(x=x/canvas_width,y=y/canvas_height,
                        width=w/canvas_width,height=h/canvas_height))
  on.exit(popViewport())
  ink <- '#202B31'; steel <- '#38678A'; green <- '#167B76'; coral <- '#BD6558'
  label <- function(x,y,text,size=10,bold=FALSE,just='left') {
    grid.text(text,x,y,just=just,gp=gpar(fontfamily='Helvetica',fontsize=size,
              col=ink,fontface=if(bold)'bold' else 'plain'))
  }
  path <- function(x,y,arr=FALSE) {
    grid.lines(x,y,arrow=if(arr)arrow(length=unit(1.15,'mm'),type='open'),
               gp=gpar(col=steel,lwd=.85))
  }
  card <- function(x,y,w,h,fill='#EEF2F4') {
    grid.roundrect(x,y,w,h,r=unit(.8,'mm'),gp=gpar(fill=fill,col=NA))
  }
  matrix_thumb <- function(m,x,y,inches,negative=FALSE,signed=FALSE) {
    m <- m/max(abs(m))
    z <- if(signed) (m+1)/2 else abs(m)
    colors <- colorRampPalette(if(signed)c(steel,'white',coral) else
                               c('white',if(negative)green else coral))(256)
    raster <- as.raster(matrix(colors[1+round(z*255)],nrow(m)))
    grid.raster(raster,x,y,width=unit(inches,'in'),height=unit(inches,'in'),
                interpolate=FALSE)
  }
  label(.024,.938,'Repeated-measures cohort',12,TRUE)
  label(.024,.715,'41 participants',11,TRUE)
  label(.024,.574,'Three scanners',9.8,TRUE)
  label(.024,.454,'IPCAS  ·  PKU-GE  ·  PKU-Siemens',9.4)
  label(.024,.302,'Four states',9.8,TRUE)
  label(.024,.181,'Rest  ·  Sad recall  ·  Rumination  ·  Distraction',9.4)
  grid.lines(c(.457,.457),c(.11,.84),gp=gpar(col='#CBD5D9',lwd=.55))
  label(.488,.938,'Projection onto fixed bases',12,TRUE)
  stage <- Sys.getenv('NMF_STAGE')
  # Show block-averaged thumbnails of the actual 100-parcel inputs.
  small_matrix <- function(edges) {
    stopifnot(length(edges)==4950)
    matrix <- matrix(0,100,100)
    matrix[upper.tri(matrix)] <- edges
    matrix <- matrix+t(matrix)
    block <- rep(1:20,each=5)
    rowsum(t(rowsum(matrix,block)),block)/25
  }
  fc <- read.csv(file.path(stage,'example_fc.csv'))$weight
  fit <- new.env()
  load(file.path(stage,'nmf_list_schaefer100_all8.rda'),envir=fit)
  positive <- NMF::basis(fit$nmf_list_schaefer100_all[[3]])[,c(1,2,4,3)]
  negative <- readRDS(file.path(stage,'five_basis_results.rds'))$neg_basis
  bases <- cbind(positive,negative)
  matrix_thumb(small_matrix(fc),.548,.61,.38,signed=TRUE)
  label(.548,.447,'Schaefer 100 FC',8.7,just='centre')
  for(i in seq_len(ncol(bases))) {
    matrix_thumb(small_matrix(bases[,i]),.521+.022*(i-1),.275,.24,negative=i==5)
  }
  label(.555,.13,'Fixed discovery bases',8.7,just='centre')
  card(.815,.46,.226,.28)
  path(c(.585,.637,.637,.696),c(.61,.61,.52,.52),arr=TRUE)
  path(c(.627,.661,.661,.696),c(.275,.275,.40,.40),arr=TRUE)
  label(.815,.49,'Hierarchical expression',9.2,TRUE,just='centre')
  label(.815,.405,'Residual connectivity',9.2,TRUE,just='centre')
}
