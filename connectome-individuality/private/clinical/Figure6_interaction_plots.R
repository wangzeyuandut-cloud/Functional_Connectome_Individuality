a <- grep('^--file=',commandArgs(),value=TRUE)
if(length(a) && file.exists(sub('^--file=','',a[1]))) setwd(dirname(normalizePath(sub('^--file=','',a[1]))))
source("Figure6_direct_interaction.R")
library(ggplot2)
library(grid)
summ <- function(x) {
 m <- mean(x); h <- qt(.975,length(x)-1)*sd(x)/sqrt(length(x))
 data.frame(mean=m,low=m-h,high=m+h)
}
axis <- w[order(w$SA_z), ]
labels <- c("Lower\nunimodal","Higher\nunimodal","Intermediate\nhierarchical","Transmodal\nantagonistic","Transmodal\nassociation")
S <- do.call(rbind,lapply(0:1,function(v) do.call(rbind,lapply(1:5,function(j)
 cbind(x=j,visit=c("8 weeks","1 year")[v+1],summ(long$change[long$basis==axis$basis[j]&long$year==v]))))))
S$visit <- factor(S$visit, levels=c("8 weeks","1 year"))
base <- theme_classic(base_size=12)+theme(plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=11),legend.position="bottom",plot.margin=margin(12,14,8,12))
pd <- position_dodge(.20)
A <- ggplot(S,aes(x,mean,colour=visit,group=visit))+geom_line(linewidth=.85,position=pd)+
 geom_errorbar(aes(ymin=low,ymax=high),width=.10,position=pd)+geom_point(size=3,position=pd)+
 scale_colour_manual(values=c("#287487","#BC683D"),name=NULL)+scale_x_continuous(breaks=1:5,labels=labels)+
 labs(title="a   Time × functional basis",subtitle="Five-level interaction   F(4, 146) = 2.76, P = 0.0299",x=NULL,y="Absolute change from baseline (baseline SD)")+base
key <- c("id","basis","sa")
pair <- merge(subset(long,year==0),subset(long,year==1),by=key)
pair$diff <- pair$change.y-pair$change.x
fit <- lm(diff~sa,data=pair)
V <- sandwich::vcovCL(fit,cluster=pair$id,type="HC0",cadjust=TRUE)
g <- data.frame(sa=seq(min(pair$sa),max(pair$sa),length.out=151))
X <- model.matrix(~sa,g);g$mean <- drop(X%*%coef(fit))
h <- qt(.975,146)*sqrt(rowSums((X%*%V)*X));g$low <- g$mean-h;g$high <- g$mean+h
D <- do.call(rbind,lapply(axis$SA_z,function(x)cbind(sa=x,summ(pair$diff[pair$sa==x]))))
B <- ggplot(g,aes(sa,mean))+geom_hline(yintercept=0,linetype=2,colour="grey55")+
 geom_ribbon(aes(ymin=low,ymax=high),fill="#D4E8EC")+geom_line(colour="#236778",linewidth=1)+
 geom_errorbar(data=D,aes(ymin=low,ymax=high),width=.05,colour="#3E4348")+geom_point(data=D,size=2.8)+
 labs(title="b   Time × SA position",subtitle="Linear interaction   β = 0.094 (95% CI 0.026–0.162), P = 0.00692",x="SA position (SD)     ·     unimodal to transmodal →",y="Paired difference in absolute change\n(1 year minus 8 weeks, baseline SD)")+base
draw <- function(){grid.newpage();pushViewport(viewport(layout=grid.layout(1,2)));print(A,vp=viewport(layout.pos.col=1));print(B,vp=viewport(layout.pos.col=2));popViewport()}
quartz(type="pdf",file="../data/results/Figure6_time_interactions.pdf",width=13,height=5.3);draw();dev.off()
png("../data/results/Figure6_time_interactions.png",width=2340,height=954,res=180,type="quartz");draw();dev.off()
