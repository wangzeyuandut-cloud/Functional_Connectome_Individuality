# Figure 4 with medians and BH-adjusted two-sided Wilcoxon paired signed-rank tests for panel b.
suppressPackageStartupMessages({library(ggplot2);library(grid)})
out <- Sys.getenv('NMF_STAGE')
stopifnot(dir.exists(out))
source(Sys.getenv('NMF_STYLE'))
p<-readRDS(file.path(out,'data','Figure4_panels.rds'))
p$B <- readRDS(file.path(out,'data','original_panels.rds'))$B
src <- file.path(out,'data','coefficients_all_samples.csv')
d <- read.csv(src)
d$V5 <- -d$V5
subjects <- sort(unique(d$subject))
stopifnot(length(subjects)==41, !anyDuplicated(d[c('site','subject','state')]))
sites <- c(IPCAS='IPCAS', GE='PKUGE', Siemens='PKUSIEMENS')
rows <- list()
for (pair in combn(names(sites),2,simplify=FALSE)) {
 for (state in levels(p$B$data$state)) {
  profile <- function(site) {
   z <- d[d$site==sites[[site]] & d$state==tolower(state),]
   stopifnot(setequal(z$subject,subjects))
   as.matrix(z[match(subjects,z$subject),paste0('V',1:5)])
  }
  C <- cor(t(profile(pair[1])),t(profile(pair[2])))
  stopifnot(all(is.finite(C)))
  same <- diag(C)
  bilateral <- (C+t(C))/2
  diag(bilateral) <- NA_real_
  other <- apply(bilateral,1,median,na.rm=TRUE)
  test <- wilcox.test(same,other,paired=TRUE,alternative='two.sided',exact=TRUE)
  rows[[length(rows)+1]] <- data.frame(pair=paste(pair,collapse=' / '),state=state,
   n=length(same),same=median(same),other=median(other),
   median_paired_difference=median(same-other),V=unname(test$statistic),p=test$p.value)
 }
}
results <- do.call(rbind,rows)
results$q_BH <- p.adjust(results$p, method='BH')
results$label <- ifelse(results$q_BH<.001,'***',ifelse(results$q_BH<.01,'**',ifelse(results$q_BH<.05,'*','ns')))
key <- function(x) paste(x$pair,x$state)
idx <- match(key(p$B$data),key(results))
stopifnot(nrow(results)==12, !anyDuplicated(key(results)), !anyNA(idx),
          all(results$n==41))
p$B$data$value <- ifelse(p$B$data$match=='same',results$same[idx],results$other[idx])
p$B$data$p <- results$p[idx]
p$B$data$q <- results$q_BH[idx]
p$B <- p$B + labs(y='Median correlation')
ann <- p$B$layers[[4]]$data
idx <- match(key(ann),key(results))
ann$same <- results$same[idx]
ann$other <- results$other[idx]
ann$p <- results$p[idx]
ann$q <- results$q_BH[idx]
ann$label <- results$label[idx]
p$B$layers[[4]]$data <- ann
p$B$layers[[4]]$mapping$label <- aes(label=label)$label
write.csv(results,file.path(out,'data','panel_b_signed_rank_BH.csv'),row.names=FALSE)
ink<-'#202B31'; W<-14; H<-13.4
set_palette <- function(plot, aesthetic, colours) {
  scale <- plot$scales$get_scales(aesthetic)
  stopifnot(!is.null(scale))
  force(colours)
  scale$palette <- function(n) colours
  plot
}
scanner <- c(IPCAS='#38678A', PKUGE='#BC692D', PKUSIEMENS='#167B76')
p$B <- set_palette(p$B,'colour',c(same='#BC692D',other='#38678A'))
p$C <- set_palette(p$C,'colour',c('Original FC'='#838383','Five-coefficient profile'='#BC692D','Residual FC'='#167B76'))
for (panel in c('D','F')) p[[panel]] <- set_palette(p[[panel]],'colour',scanner)
p$G <- set_palette(p$G,'colour',c('uni-high'='#38678A','uni-low'='#806887'))
effect_scale <- p$E$scales$get_scales('fill')
effect_scale$palette <- scales::div_gradient_pal('#38678A','white','#BD6558')
for(n in names(p)){
 p[[n]]<-p[[n]]+labs(title=NULL,subtitle=NULL,caption=NULL,tag=NULL)+theme(
 axis.line=element_line(colour=ink, linewidth=.48, lineend='butt'),
 axis.ticks=element_line(colour=ink, linewidth=.38, lineend='butt'),
 axis.ticks.length=unit(-1.1,'mm'),
 text=element_text(family='Helvetica',colour=ink),
 axis.text=element_text(size=10,colour=ink),axis.title=element_text(size=10.5),
 axis.title.y=element_text(size=10.5,margin=margin(r=5)),
 strip.text=element_text(size=10.5,face='bold'),strip.background=element_blank(),
 legend.text=element_text(size=10),legend.title=element_blank(),
 legend.position='top',legend.direction='horizontal',
 legend.key.width=unit(7,'mm'),legend.key.height=unit(3,'mm'),
 legend.box.spacing=unit(2.5,'mm'),legend.margin=margin(1,0,0,0),
 plot.margin=margin(7,9,6,7),panel.spacing=unit(5,'mm'))
 for(j in seq_along(p[[n]]$layers)){
  if(inherits(p[[n]]$layers[[j]]$geom,'GeomText'))p[[n]]$layers[[j]]$aes_params$size<-3.3
  if(inherits(p[[n]]$layers[[j]]$geom,'GeomPoint'))p[[n]]$layers[[j]]$aes_params$size<-2.2
  if(inherits(p[[n]]$layers[[j]]$geom,'GeomLine')) {
   p[[n]]$layers[[j]]$aes_params$linewidth <- .55
   p[[n]]$layers[[j]]$aes_params$alpha <- 1
  }
  if(inherits(p[[n]]$layers[[j]]$geom,'GeomErrorbar'))
   p[[n]]$layers[[j]]$aes_params$linewidth <- .42
 }
}
p$B<-p$B+theme(strip.text=element_text(size=10),panel.spacing=unit(4,'mm'),axis.text.x=element_text(size=10))
b_y_scale <- p$B$scales$get_scales('y')
b_y_scale$limits <- c(0,1)
b_y_scale$expand <- expansion(mult=c(0,.05))
p$B$layers <- Filter(function(layer) !inherits(layer$geom,'GeomHline'),p$B$layers)

p$C<-p$C+theme(axis.text.x=element_text(size=10,angle=0,hjust=.5))
c_x_scale <- p$C$scales$get_scales('x')
c_x_scale$labels <- function(x) gsub('[\r\n]+',' ',x)
p$D<-p$D+theme(panel.spacing=unit(5,'mm'))
p$D$facet$params$labeller <- as_labeller(c(
 V1='Transmodal association',V5='Transmodal antagonistic',
 V2='Intermediate hierarchical',V4='Higher unimodal',V3='Lower unimodal'))
p$D <- p$D + theme(strip.text=element_text(size=10,face='bold'))
e_basis_scale <- p$E$scales$get_scales('y')
e_basis_scale$labels <- expression(V1=italic(E)[plain('assoc')],V5=italic(E)[plain('antag')],
                          V2=italic(E)[plain('inter')],V4=italic(E)[plain('uni-high')],
                          V3=italic(E)[plain('uni-low')])
f_basis_scale <- p$F$scales$get_scales('x')
f_basis_scale$labels <- expression(assoc=italic(E)[plain('assoc')],antag=italic(E)[plain('antag')],
                          inter=italic(E)[plain('inter')],'uni-high'=italic(E)[plain('uni-high')],
                          'uni-low'=italic(E)[plain('uni-low')])
p$E <- p$E + labs(fill=expression("Paired Cohen’s "*italic(d)[z]))
p$F <- p$F + labs(y="Absolute rest–task<br>effect (|<i>d</i><sub>z</sub>|)") +
 theme(axis.title.y=ggtext::element_markdown(lineheight=1.0, margin=margin(r=5)))

p$E<-p$E+theme(legend.position='bottom',plot.margin=margin(7,9,1,7),legend.box.spacing=unit(4,'mm'),axis.line=element_blank(),axis.ticks=element_blank(),legend.title=element_text(size=10,margin=margin(r=8,b=10)),axis.text=element_text(size=10),panel.spacing=unit(4,'mm'))+
 guides(fill=guide_colourbar(barwidth=unit(36,'mm'),barheight=unit(2.5,'mm'),title.position='left'))
p$F<-p$F+theme(axis.text.x=element_text(size=10),legend.text=element_text(size=10))
p$G<-p$G+theme(strip.text=element_text(size=10),legend.text=element_text(size=10),panel.spacing=unit(4,'mm'))
# Match Figures 1-3 terminology, type and categorical legend conventions.
p$B <- p$B + labs(y=expression("Median correlation ("*italic(r)*")"))
b_colour <- p$B$scales$get_scales('colour')
b_colour$labels <- c(same='Within-individual',other='Between-individual')
p$B$facet$params$labeller <- as_labeller(c('IPCAS / GE'='IPCAS / PKU-GE',
 'IPCAS / Siemens'='IPCAS / PKU-Siemens','GE / Siemens'='PKU-GE / PKU-Siemens'))
p$C <- p$C + labs(y='Top-1 identification\naccuracy (%)')
c_colour <- p$C$scales$get_scales('colour')
c_colour$labels <- c('Original FC'='Original FC',
 'Five-coefficient profile'='Hierarchical expression','Residual FC'='Residual connectivity')
p$D <- p$D + labs(y='Mean-centred expression')
# Preserve the shared palette; redundant point shapes distinguish scanners.
site_labels <- c(IPCAS='IPCAS',PKUGE='PKU-GE',PKUSIEMENS='PKU-Siemens')
for (panel in c('D','F')) {
 for (j in seq_along(p[[panel]]$layers)) {
  layer <- p[[panel]]$layers[[j]]
  if (inherits(layer$geom,'GeomPoint') && is.null(layer$aes_params$colour))
   p[[panel]]$layers[[j]]$mapping$shape <- aes(shape=site)$shape
 }
 p[[panel]] <- p[[panel]] + scale_shape_manual(values=c(IPCAS=16,PKUGE=15,PKUSIEMENS=17),
   labels=site_labels,name=NULL) + guides(colour=guide_legend(order=1),shape=guide_legend(order=1))
}
# Reuse the Figure 1 hierarchy markers for the two unimodal components.
for (j in seq_along(p$G$layers)) if(inherits(p$G$layers[[j]]$geom,'GeomPoint'))
 p$G$layers[[j]]$mapping$shape <- aes(shape=basis)$shape
p$G <- p$G + scale_shape_manual(values=c('uni-high'=18,'uni-low'=3),
 labels=c('uni-high'='Higher unimodal','uni-low'='Lower unimodal'),name=NULL) +
 guides(shape='none',colour=guide_legend(override.aes=list(shape=c(18,3))))

# Panel g: untransformed coefficients and direct paired difference-in-differences.
g_results <- lapply(seq_along(site_labels), function(i) {
 site <- names(site_labels)[i]
 profile <- function(state, basis) {
  z <- d[d$site==site & d$state==state,]
  stopifnot(setequal(z$subject,subjects))
  z[match(subjects,z$subject),basis]
 }
 change <- function(basis) profile('dis',basis)-profile('sad',basis)
 contrast <- change('V3')-change('V4')
 test <- t.test(contrast,mu=0,alternative='two.sided')
 data.frame(site=unname(site_labels[i]),n=length(contrast),
  interaction=mean(contrast),ci_low=test$conf.int[1],ci_high=test$conf.int[2],t=unname(test$statistic),df=unname(test$parameter),p=test$p.value)
})
g_results <- do.call(rbind,g_results)
g_results$q_BH <- p.adjust(g_results$p,'BH')
g_results$significance <- ifelse(g_results$q_BH<.001,'***',ifelse(g_results$q_BH<.01,'**',ifelse(g_results$q_BH<.05,'*','ns')))
g_results$label <- ifelse(g_results$significance=='ns','',g_results$significance)
write.csv(g_results,file.path(out,'data','panel_g_interaction_BH.csv'),row.names=FALSE)
# Show observed condition means with ordinary t-based 95% confidence intervals.
g_summary <- do.call(rbind,lapply(names(site_labels),function(site) {
 do.call(rbind,lapply(c('V4','V3'),function(basis) {
  do.call(rbind,lapply(c('sad','dis'),function(state) {
   values <- d[d$site==site & d$state==state,basis]
   stopifnot(length(values)==41,all(is.finite(values)))
   halfwidth <- qt(.975,length(values)-1)*sd(values)/sqrt(length(values))
   data.frame(site=unname(site_labels[site]),basis=if(basis=='V4')'uni-high' else 'uni-low',
    state=if(state=='sad')'Sad' else 'Dis',n=length(values),mean=mean(values),
    lo=mean(values)-halfwidth,hi=mean(values)+halfwidth)
  }))
 }))
}))
g_summary$state <- factor(g_summary$state,c('Sad','Dis'))
g_summary$site <- factor(g_summary$site,unname(site_labels))
write.csv(g_summary,file.path(out,'data','panel_g_raw_means_CI.csv'),row.names=FALSE)
# Retain existing styles and shape mappings; replace all plotted response data.
p$G$data <- g_summary
p$G$layers <- Filter(function(layer) !inherits(layer$geom,'GeomHline'),p$G$layers)
g_span <- diff(range(c(g_summary$lo,g_summary$hi)))
g_star_y <- max(g_summary$hi)+.12*g_span
p$G <- p$G + labs(y='Hierarchical expression') +
 geom_text(data=g_results,aes(x=1.5,label=label),y=g_star_y,
 inherit.aes=FALSE,colour=ink,family='Helvetica',size=3.3) +
 coord_cartesian(ylim=c(min(g_summary$lo)-.06*g_span,g_star_y+.10*g_span))
writeLines(c('Panel g: raw hierarchical-expression coefficients; no SD scaling or midpoint centering.',
 'Points: arithmetic means of 41 participants; error bars: marginal 95% t confidence intervals (mean +/- t(0.975,40)*SD/sqrt(41)).',
 'Interaction contrast per participant = (V3_Dis - V3_Sad) - (V4_Dis - V4_Sad). V3: lower unimodal; V4: higher unimodal.',
 'Two-sided one-sample t-test of these 41 contrasts; equivalently, a paired t-test comparing the two component changes.',
 'For this complete 2-by-2 within-participant design, the interaction F statistic is t squared (df = 1,40).',
 'BH correction across the three scanner tests. * q < 0.05; ** q < 0.01; *** q < 0.001. No symbol for nonsignificance.',
 'Stars denote the interaction, not separate within-component state comparisons. Analysis remains exploratory.'),
 file.path(out,'data','panel_g_significance_notes.txt'))

# Unified annotation: only BH-adjusted significance, with identical thresholds.
star_label <- function(q) ifelse(q<.001,'***',ifelse(q<.01,'**',ifelse(q<.05,'*','')))
for (j in seq_along(p$B$layers)) if(inherits(p$B$layers[[j]]$geom,'GeomText'))
 p$B$layers[[j]]$data$label <- star_label(p$B$layers[[j]]$data$q)
for (j in seq_along(p$C$layers)) if(inherits(p$C$layers[[j]]$geom,'GeomText')) {
 p$C$layers[[j]]$data$label <- star_label(p$C$layers[[j]]$data$q_BH)
 write.csv(p$C$layers[[j]]$data,file.path(out,'data','panel_c_significance_BH.csv'),row.names=FALSE)
}
p$E$data$marker <- star_label(p$E$data$q_BH15)
p$E$data$label <- paste0(sprintf('%+.2f',p$E$data$dz),p$E$data$marker)
write.csv(p$E$data,file.path(out,'data','panel_e_significance_BH.csv'),row.names=FALSE)
writeLines(c('Figure 4 significance annotations',
 '* q < 0.05; ** q < 0.01; *** q < 0.001. All stars use BH-adjusted p values (q). No symbol means q >= 0.05.',
 'Panel b: two-sided paired Wilcoxon signed-rank tests; BH across 12 scanner-pair-by-state tests.',
 'Panel c: paired t-tests comparing original FC and residual connectivity identification; BH across 10 state-pair tests.',
 'Panel e: original contrast tests; BH across 15 basis-by-contrast tests separately within each scanner.',
 'Panel g: two-sided tests of the lower-versus-higher unimodal difference in Sad-to-Dis changes; BH across 3 scanners. Stars denote this interaction.',
 'Panel g is exploratory. See panel_g_significance_notes.txt for the exact contrast.',
 'Panel d: For each participant, scanner and component, expression was centred by subtracting the mean across the four states.',
 'Panels d and f: intervals and estimates only; no significance annotations.',
 'Leading + signs in panel e indicate positive effect sizes, not significance. Unadjusted-only significance markers have been removed.'),
 file.path(out,'data','Figure4_significance_notes.txt'))

# Retain neutral bars behind scanner profiles and pooled estimates.

show<-function(z,x,y,w,h)print(z,vp=viewport(x=x/W,y=y/H,width=w/W,height=h/H),newpage=FALSE)
render<-function(){
 grid.newpage()
 # The repeated-measures design and the two projection outputs.
 grid.text('a',.18/W,13.22/H,just=c('left','top'),
   gp=gpar(fontfamily='Helvetica',fontface='bold',fontsize=16,col=ink))
 draw_repeated_measures(3.80,11.85,7.03,2.55,W,H)
 panel_heading('Cross-scanner consistency',7.80,13.22,W,H)
 panel_heading('Cross-scanner identification',.49,10.22,W,H)
 panel_heading('Expression by mental state',.49,7.53,W,H)
 panel_heading('State contrasts',.49,4.58,W,H)
 panel_heading('Rest–task effect size',8.90,4.58,W,H)
 panel_heading('Unimodal responses',8.90,2.17,W,H)
 show(p$B,10.65,11.79,6.3,2.42)
 show(p$C,7.05,8.88,13.7,2.06)
 show(p$D,7.05,6.16,13.7,2.14)
 show(p$E,4.02,2.43,7.74,4.04)
 show(p$F,11.20,3.39,5.35,1.81)
 show(p$G,11.20,1.00,5.35,1.76)
 # Letters are independent of plotting margins and remain aligned to panel tops.
 for(i in 1:6)grid.text(letters[i+1],x=c(7.48,.18,.18,.18,8.58,8.58)[i]/W,
   y=c(13.22,10.22,7.53,4.58,4.58,2.17)[i]/H,just=c('left','top'),
   gp=gpar(fontfamily='Helvetica',fontface='bold',fontsize=16,col=ink))
}
if(Sys.info()[['sysname']]=='Darwin')quartz(type='pdf',file=file.path(out,'Figure4_R.pdf'),width=W,height=H,family='Helvetica') else cairo_pdf(file.path(out,'Figure4_R.pdf'),width=W,height=H,family='Helvetica')
render();dev.off()
