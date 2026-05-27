#==== Dependencies ====
library("tidyverse")

reddtimingoffset <- 7 # days to shift a carcass timing back to spawning/redd deposition day
allyears <- 2004:2023

outDirectory <- "./outDir/"
if(!dir.exists(outDirectory)) dir.create(outDirectory)
#==== FUNCTIONS ====
zr <- function(a,n=0){round(a,digits=n)}

zf <- function(a,b){par(mfrow=c(a,b))}

zplotfit <- function(x,y,xlab=NULL,ylab=NULL,addlegend=TRUE,col=1,pch=1,ablinecol="grey40",ylimm=NULL,illustrate=NULL,showmean=FALSE,force0int = FALSE,hilite=1.0){
  if(is.null(xlab))xlab <- deparse(substitute(x))
  if(is.null(ylab))ylab <- deparse(substitute(y))
  if(!is.null(ylimm)){  plot(x,y,ylab=ylab,xlab=xlab,col=col,pch=pch,ylim=ylimm) 
  } else {  plot(x,y,ylab=ylab,xlab=xlab,col=col,pch=pch) 
  }
  if(force0int){
    fit <- lm(y ~ 0 + x)
    r2 <- summary(fit)$r.squared
    p <- summary(fit)$coefficients[1,4]
    slp <- summary(fit)$coefficients[1,1]
    int <- 0
  }
  else {fit <- lm(y ~ x)
  r2 <- summary(fit)$r.squared
  p <- summary(fit)$coefficients[2,4]
  slp <- summary(fit)$coefficients[2,1]
  int <- summary(fit)$coefficients[1,1]
  }
  abline(fit,col=ablinecol)
  if(showmean) points(mean(x),mean(y),col="darkgreen",pch=16,cex=2)
  if(addlegend)legend("topleft",bty="n",legend=c(paste("R2=", round(r2,2)),
                                                 paste("p=", round(p,4)),
                                                 paste("slope=",signif(slp,3)),
                                                 paste("intercept=",signif(int,3)),
                                                 ifelse(is.null(illustrate),"",deparse(substitute(illustrate)))
  ),text.col=ifelse(round(r2,2) >= hilite,"blue",col))
  # print(summary(fit))
  if(!is.null(illustrate)){ # necessariy has to be of same dimensions as x and y. uses x and y to locate points
    cols <- rep(2,zl(x));cols[illustrate > median(illustrate)] <- 4;points(x,y,col=cols,pch=16)
  }
  return(c(r2=r2,p=p,meanx=mean(x),meany=mean(y),int=int))
}

zplotfitDF <- function(df=EachMetrics,x,y,xlab=NULL,ylab=NULL,addlegend=TRUE,col=1,pch=1,
         ylimm=NULL,xlimm=NULL,illustrate=NULL,showmean=FALSE,force0int = FALSE,
         hilite=1.0,linelwd=1,predinterval=FALSE,showlines=FALSE,pointlabels=NULL){
  # hilite will color the legend if the R2 value is greater than hilite
  # par(mar=c(5,5,1,1))
  if(is.null(xlab))xlab <- substitute(x)
  if(is.null(ylab))ylab <- substitute(y) # deparse(substitute(y))
  usex <- df[,names(df)==x]
  usey <- df[,names(df)==y]
  typee <- "point"
  if(!is.null(pointlabels)){
    typee <- "n"
    usez <- df[,names(df)==pointlabels]
  }
  if(!is.null(illustrate))useillustrate <- df[,names(df)==illustrate]
  if(!is.null(ylimm) & is.null(xlimm)){  plot(usex,usey,ylab=ylab,xlab=xlab,col=col,pch=pch,ylim=ylimm,type=typee) } 
  if(is.null(ylimm) & !is.null(xlimm)){ plot(usex,usey,ylab=ylab,xlab=xlab,col=col,pch=pch,xlim=xlimm,type=typee)  } 
  if(!is.null(ylimm) & !is.null(xlimm)){ plot(usex,usey,ylab=ylab,xlab=xlab,col=col,pch=pch,xlim=xlimm,ylim=ylimm,type=typee) }
  if(is.null(ylimm) & is.null(xlimm)){  plot(usex,usey,ylab=ylab,xlab=xlab,col=col,pch=pch,type=typee) }
  if(showlines)lines(usex,usey,lwd=0.5,col="grey50")
  if(!is.null(pointlabels)){text(usex,usey,usez)}
  # special hack for Anatone DF
  if(force0int){
    fit <- lm(usey ~ 0 + usex)
    r2 <- summary(fit)$r.squared
    p <- summary(fit)$coefficients[1,4]
    slp <- summary(fit)$coefficients[1,1]
    int <- 0
    
  }
  else {
    fit <- lm(usey ~ usex,na.action=na.omit)
    r2 <- summary(fit)$r.squared
    p <- summary(fit)$coefficients[2,4]
    slp <- summary(fit)$coefficients[2,1]
    int <- summary(fit)$coefficients[1,1]
    newx <- (min(usex) - 1) : (max(usex) + 1)
  }
  
  # if(y != "F"){
  {
    abline(fit,col="darkred",lwd=linelwd)
    if(showmean) points(mean(usex,na.rm=T),mean(usey,na.rm=T),col="darkgreen",pch=16,cex=2)
    if(addlegend  )legend("topleft",bty="n",legend=c(paste("R2=", round(r2,4)),
                                                     paste("p=", signif(p,6)),
                                                     paste("slope=",signif(slp,3)),
                                                     ifelse(is.null(illustrate),"",paste0("\"",illustrate,"\""," terciles shown")),
                                                     ifelse(is.null(illustrate),"",paste0("     w/ \"X\" at medians"))
    ),text.col=ifelse(round(r2,2) >= hilite,"blue",col))
  }
  if(!is.null(illustrate)){ # necessariy has to be of same dimensions as x and y. uses x and y to locate points
    test <- quantile(useillustrate,probs=c(0.3333333,0.66666667),na.rm=TRUE)
    cols <- rep("grey30",length(usex));
    cols[useillustrate < test[1]] <- "blue";
    cols[useillustrate >= test[2]] <- "orange";
    points(usex,usey,col=cols,pch=16)
    points(median(usex[useillustrate < test[1]],na.rm=T),median(usey[useillustrate < test[1]],na.rm=T),col="blue",cex=1.5,pch="X",font=2)
    points(median(usex[useillustrate < test[2] & useillustrate >= test[1]],na.rm=T),
           median(usey[useillustrate < test[2] & useillustrate >= test[1]],na.rm=T),col="grey30",cex=1.5,pch="X",font=2)
    points(median(usex[useillustrate > test[2]],na.rm=T),median(usey[useillustrate > test[2]],na.rm=T),col="orange",cex=1.5,pch="X",font=2)
  }
  return(c(r2=r2,p=p,meanx=mean(usex,na.rm=T),meany=mean(usey,na.rm=T),int=int))
}

zExpand <- function(raw=c(0,10,10,0),scal = 1){
  if(scal < 0){out <- rep(0,length(raw));return(out)}
  out <- raw
  tot <- sum(raw)*scal
  # step through each day, add up extra carcasses (proportion on date/ total) until summed to one, then remove from total
  tally <- 0
  tallytally <- 0
  for(j in 1:length(raw)){
    tally <- tally + raw[j]*scal
    if(tally > -1){
      out[j] <- ceiling(tally) ; tally <- tally-ceiling(tally);
    } else {print(paste("Tally",tally))}
  }
  return(out)
}

zAdjust <- function(obs=rawcarcasses,ccmat=cc){
  x1 <- sum(obs[,2])
  x2 <- sum(obs[,3])
  x3 <- sum(obs[,4])
  x4 <- sum(obs[,5])
  # Compute which stay
  A1 <- x1
  A2 <- (x2 - x2*ccmat[2,2]) 
  A3 <- (x3 - x3*ccmat[3,3]-x3*ccmat[3,2])
  A4 <- x4 -  x4*ccmat[4,4] - x4*ccmat[4,3] - x4*ccmat[4,2]
  # Move fish upstream
  A1 <- A1 + x2*ccmat[2,2] + x3*ccmat[3,2] + x4*ccmat[4,2]
  A2 <- A2 + x3*ccmat[3,3] + x4*ccmat[4,3]
  A3 <- A3 + x4*ccmat[4,4]
  
  return(c(A1,A2,A3,A4))
}

zridges <- function(usescale=40,maxyr = 2024,minyr=2004,type="",use1=aerial2,t1="",
                    hist=NULL,colo =NULL,xlimm=NULL,localaxis=NULL,use2=NULL){
  # use2 introduced to overplot aerial and carcass
  par(mar=c(4.5,3,3,1),mgp=c(2.5,1,0))
  cexx <- par()$cex*1.0
  if(type=="png")cexx <- par()$cex*1.2
  if(type=="pdf")cexx <- par()$cex*1.2
  cexaxis <- cexx*0.9
  yrz <- minyr:maxyr
  totalz <- rep(0,length(yrz)) ; for(y in yrz){totalz[match(y,yrz)] <- sum(use1$N[use1$year==y])}
  # 108 is earliest survey DOY in carcass or aerial
  
  #  if(is.null(xlimm))xlimm <- c(89,250) # printed by zdraw. Maximize space on plot
  if(is.null(xlimm))xlimm <- c(113,249) # printed by zdraw. Maximize space on plot
  
  if(is.null(colo))colo <- "darkgreen"
  plot(0,0,xlim=xlimm,ylim=c(minyr,maxyr+1),axes=FALSE,xlab="",ylab="",cex=cexx,xaxs="i", yaxs="i");
  abline(v=c(90,121,152,182,213,244),lwd=1,lty=2,col="grey90")
  axis(1,at=c(90,121,152,182,213,244),labels=c("Apr 1","May 1","Jun 1","Jul 1","Aug 1","Sep 1"),cex.axis=cexaxis*1)
  j <- 0 + minyr-2004
  for(y in yrz){
    if(usescale=="local"){ drawscale <- ceiling(max(10,max(use1$N[use1$year==y])*1.4)/10)*10 } 
    if(usescale=="limited"){ drawscale <- ifelse(max(use1$N[use1$year==y]) > 40,300,50) }
    if(is.numeric(usescale)){drawscale=usescale}
    # print(drawscale) ; print(paste(y,"drawscale",drawscale,max(use1$N[use1$year==y])))
    zdraw(usedraw=use1[use1$year==y,],scaleit=drawscale,y=y,hist=hist,colo=colo[1],xlimm=xlimm,localaxis=TRUE,cexaxis=cexaxis,
          overplot=ifelse(is.null(use2),FALSE,TRUE))
    if(!is.null(use2)){
      zdraw(usedraw=use2[use2$year==y,],scaleit=drawscale,y=y,hist=hist,colo=colo[2],xlimm=xlimm,localaxis=TRUE,cexaxis=cexaxis)
    }
    abline(h=y)
  }
  mtext(t1,3,cex=1.5,line=3)
  text(rep(116,length(yrz)),yrz+0.5,yrz,cex=cexx,adj=0) ; # paste0(yrz,"\nN =",totalz)
}

zdraw <- function(usedraw,scaleit=30,y=year,hist=NULL,colo=NULL,xlimm=NULL,localaxis=NULL,cexaxis=1,overplot=FALSE){
  if(is.null(xlimm)) I <- 118:243 else I <- min(xlimm):max(xlimm)
  j <- j + 1
  yy <- usedraw$N[I]
  # print(paste(y,min(usedraw$doy[usedraw$N > 0]),max(usedraw$doy[usedraw$N > 0])))
  yy <- y +yy/scaleit
  a <- min(50+j*10,255); 
  b <- 100 
  cc <-  max(250-j*10,10)
  if(is.null(colo))colo <- rgb(a,b,cc,150,NULL,255)
  if(is.null(hist)){
    polygon(c(I,rev(I)),c(rep(y,length(I)),rev(yy)),col=colo,border=colo )
    lines(I,yy,col=coll)
  } else{
    for(i in 1:length(I)){  
      arrows(I[i],y,I[i],yy[i],length=0,col=colo,lwd=2,lend=2) 
    }
  }
  if(!is.null(localaxis) & !overplot){# draw the y axis
    if(scaleit== 50) {axlabs <- c(0,10,20,30,40); textcol="blue"} else {axlabs=c(0,50,100,150,200,250) ; textcol="black"}
    ats <- y + axlabs/scaleit
    # cat(y," ");cat(max(usedraw$N[I])," "); cat(max(yy)," ") ; cat(max(axlabs)," ") ; cat(max(ats),par()$usr[4],"\n")
    axis(2,at=ats,labels=axlabs,las=2,cex.axis=cexaxis,col.axis=textcol) # needs to be only on the year range specific areas
  }
}

#==== Read files ====
ccmatrix <- read.table("carcass.conversion.matrix.csv",sep=",",row.names=NULL,as.is=TRUE,header=TRUE)
x <- read.csv("carcasses.2004.2023.csv")  
x <- x %>% mutate(year=year(as.Date(mdy(Date))))
print(head(x))

#==== Process the raw carcass files to get adjusted numbers ====
annualtotalscarcass <- NULL
for(year in allyears){
  annualtotalscarcass <- rbind.data.frame(annualtotalscarcass,cbind.data.frame(year,raw=sum(x$SumOfCount[x$year==year])))
}
print("Annualtotals from carcasses");print(annualtotalscarcass)

carcassraw <- list()
carcassrawsections <- NULL
carcassAdjustsections <- NULL
for(year in allyears){
  w <- x[x$year==year,]
  w1 <- w %>% mutate(Date2 = as.Date(mdy(Date))) %>% select(-Date) %>% rename(Date=Date2)
  xx <- w1 %>% group_by(year,Date,Section) %>% summarise(SumOfCount= sum(SumOfCount))%>% pivot_wider(names_from = Section,
        values_from=SumOfCount,values_fill=0) %>% 
        mutate(Day=yday(Date)) %>% ungroup() %>% select(-c(year,Date))
  # Order the data for consistency 
  if(match("4",names(xx),nomatch=0) == 0){xx <- bind_cols(xx,`4`=0)}
  xx <- xx %>% relocate(`1`,.after = `Day`)
  xx <- xx %>% relocate(`2`,.after = `1`)
  xx <- xx %>% relocate(`3`,.after = `2`)
  xx <- xx %>% relocate(`4`,.after = `3`)
  carcassraw[[as.character(year)]] <- xx
  x2 <- cbind.data.frame("year"=year,"one"=sum(xx$`1`),"two"=sum(xx$`2`),"three"=sum(xx$'3'),"four"=ifelse('4' %in% names(xx),sum(xx$`4`),0))
  carcassrawsections <- rbind.data.frame(carcassrawsections,x2) 
  j <- round(zAdjust(obs=x2,cc=ccmatrix))
  carcassAdjustsections <- rbind.data.frame(carcassAdjustsections,cbind.data.frame("year"=year,"one"=j[1],"two"=j[2],"three"=j[3],"four"=j[4]))
}
carcassrawsections$Total= rowSums(carcassrawsections[,-1])
carcassAdjustsections$Total= rowSums(carcassAdjustsections[,-1])
print(names(carcassraw))
print(cbind(carcassrawsections, carcassAdjustsections))

#==== Generate carcassexpand list ====

carcassexpand <- list() 
expand.raw.diffs <- NULL

outDirectory <- "./outDir/"
for(year in allyears){ 
  use<- carcassraw[[as.character(year)]] %>% rename(RKM483='1') %>% rename(RKM479='2' ) %>% rename(RKM474='3') %>% rename(RKM454='4')
  
  holdDat <- cbind.data.frame(Year=year,X1=NA,X2=NA,X3=NA,X4=NA,Totals=NA)
    new <- zAdjust(use,cc=ccmatrix)
    holdDat[1,2:5] <-new
    holdDat[1,6] <-sum(new)
    newuse <- use
    for(colu in 2:ncol(use)){
      surveyraw <- sum(use[,colu])
      expp <- holdDat[holdDat$Year == year,colu]
      scalar <- 0
      if(surveyraw > 0) scalar <- expp/surveyraw
      if(scalar > 0){
        newuse[[colu]] <- zExpand(use[[colu]] ,scalar) 
      } else {
        newuse[[colu]]        <- rep(0,length=length(newuse[[colu]]))
      }
    }
    # find blank rows
    newuse2 <- newuse[!apply(newuse[,-1] == 0, 1, all),]  # works
    newuse2[[1]] <- newuse2[[1]]-reddtimingoffset
    carcassexpand[[as.character(year)]] <- newuse2
    write_csv(newuse2,paste0(outDirectory,"carcassExpand.",year,".csv"))

    if(year==min(allyears))print(paste("year","raw","expand"))
    print(paste(year,sum(use[,-1]),sum(newuse2[,-1]),sum(use[,-1]) - sum(newuse2[,-1])))
    expand.raw.diffs <- rbind.data.frame(expand.raw.diffs,cbind.data.frame(year,raw=sum(use[,-1]),expand=sum(newuse2[,-1]),diff=sum(use[,-1]) - sum(newuse2[,-1])))
}
print(summary(expand.raw.diffs))

#==== Load the aerial redds ====
  load("usereddsaerial.Rdata",verbose = TRUE)


#=== Tally aerial by in/out of carcass area (RKM444 or above) ====
# RKM names in aerial redd  data are locations used WITHIN the reaches. Compare to table 1 in manuscript
allabove <- allbelow <- 0
for(year in allyears){
  junk <- usereddsaerial[[as.character(year)]]
  junk <- junk[,-1]
  above<- sum(junk[,match(c("RKM483","RKM479","RKM470","RKM450"),names(junk),nomatch=0)])
  below<- sum(junk[,match(c("RKM440","RKM430","RKM415") ,names(junk),nomatch=0)])
  print(paste(year,above,below,round(below/(above+below),3)))
  allabove <- allabove + above
  allbelow<- allbelow + below
}
print(paste(allabove,allbelow,allbelow/(allabove+allbelow)))

#=== Process aerial ====
allspawn <- gaps <- annualtotalsaerial <-  aerialsections <- NULL
for(y in allyears){ 
  rr <- usereddsaerial[[as.character(y)]]
  rrbyday <- as_tibble(rr) %>%  group_by(Day) %>% transmute(N = sum(across(starts_with("RKM"))))
  newgaps <- rrbyday$Day[2:length(rrbyday$Day)] - rrbyday$Day[1:(length(rrbyday$Day)-1)]
  allspawn[[as.character(y)]] <- rrbyday
  gaps <- c(gaps,newgaps)
  annualtotalsaerial <- rbind.data.frame(annualtotalsaerial,
                              cbind.data.frame(y,raw=sum(rrbyday$N)))
  aerialsections <- rbind.data.frame(aerialsections,cbind.data.frame( year=y,"R1"=sum(rr$RKM483),"R2"=sum(rr$RKM479),"R3"=sum(rr$RKM470),"R4"=sum(rr$RKM450)))
}
print("Annual Totals Aerial");print(annualtotalsaerial)
print(aerialsections)

#==== Aerial process to spread out across an entire year, than back fill =====
aerial1 <- aerial2 <- NULL
for(year in allyears){
  aerial1 <- rbind.data.frame(aerial1,cbind.data.frame(year=year,allspawn[[as.character(year)]]))
  aerial2 <- rbind.data.frame(aerial2,cbind.data.frame(year=rep(year,365),doy=1:365,N=0))
}
for(i in 1:nrow(aerial1)){
  I <- aerial2$year == aerial1$year[i] & aerial2$doy==aerial1$Day[i]; 
  aerial2$N[I] <- aerial1$N[i];
}

for(y in allyears){
  aerial2$cumN[aerial2$year == y] <- cumsum(aerial2$N[aerial2$year == y]) 
}

LCL <- UCL <- LCL95 <- UCL95 <- MedianAer <- MedianAerDate <- rep(NA,length(allyears))
for(year in allyears){
  print(year)
  i <- year-min(allyears) +1
  mx <- max(aerial2$cumN[aerial2$year==year])
  LCL[i] <- min(aerial2$doy[aerial2$year==year & aerial2$cumN >= 0.1*mx])
  UCL[i] <- max(aerial2$doy[aerial2$year==year & aerial2$cumN <= 0.9*mx])
  low <- max(aerial2$doy[aerial2$year==year & aerial2$cumN <= 0.5*mx])
  hi <- min(aerial2$doy[aerial2$year==year & aerial2$cumN >= 0.5*mx])
  MedianAer[i] <- mean(low,hi)
  junk <- as.Date(paste0(year-1,"-12-31")) + days(MedianAer[i])
  MedianAerDate[i] <- paste(month(junk,label=TRUE,abbr=TRUE),day(junk)) 
  LCL95[i] <- min(aerial2$doy[aerial2$year==year & aerial2$cumN >= 0.025*mx])
  UCL95[i] <- max(aerial2$doy[aerial2$year==year & aerial2$cumN <= 0.975*mx])
}


#==== Process Carcasses ====
allspawnCar <- allnormalized <- allmeans <- allstds <- alljunk <- NULL
for(y in allyears){ 
  rr <- carcassexpand[[as.character(y)]]
  rrbyday <- as_tibble(rr) %>%  group_by(Day) %>% transmute(N = sum(across(starts_with("RKM"))))
  allspawnCar[[as.character(y)]] <- rrbyday
  junk <- rep(rrbyday$Day,rrbyday$N)
  thismean <- mean(junk)
  thisstd <- sqrt(var(junk))
  junk2 <- (junk-thismean)/thisstd
  allnormalized <- rbind.data.frame(allnormalized,cbind.data.frame("year"=y,"Nday"=rrbyday$Day - thismean,"N"=rrbyday$N,"rawDay"= rrbyday$Day))
  allmeans <- c(allmeans,thismean)
  allstds <- c(allstds,thisstd)
  alljunk <- c(alljunk,junk)
}
allGstd <- sqrt(var(allnormalized$Nday))
allGmean <- mean(allmeans)

carcass1 <- carcass2 <- NULL
for(year in allyears){
  carcass1 <- rbind.data.frame(carcass1,cbind.data.frame(year=year,allspawnCar[[as.character(year)]]))
  carcass2 <- rbind.data.frame(carcass2,cbind.data.frame(year=rep(year,365),doy=1:365,N=0))
}
for(i in 1:nrow(carcass1)){
  I <- carcass2$year == carcass1$year[i] & carcass2$doy==carcass1$Day[i]; 
  carcass2$N[I] <- carcass1$N[i];
}
carcass2$cumN <- NA
# carcass3.1 formerly used here. change back to carcass2
MedianCar <- MedianCarDate <- LCLc <- UCLc <- LCLc95 <- UCLc95 <- inferredCarRedds <- rep(NA,length(allyears))
for(year in allyears){
  carcass2$cumN[carcass2$year==year] <- cumsum(carcass2$N[carcass2$year==year])
  i <- year-min(allyears)+1
  mx <- max(carcass2$cumN[carcass2$year==year])
  inferredCarRedds[i] <- mx
  LCLc[i] <- min(carcass2$doy[carcass2$year==year & carcass2$cumN >= 0.1*mx])
  UCLc[i] <- max(carcass2$doy[carcass2$year==year & carcass2$cumN <= 0.9*mx])
  # median is a little tricky. want the mean day if the median value is on multiple days
  # Find maximum day below the median and minimum day above the median and average the gap
  low <- max(carcass2$doy[carcass2$year==year & carcass2$cumN <= 0.5*mx])
  hi <- min(carcass2$doy[carcass2$year==year & carcass2$cumN >= 0.5*mx])
  MedianCar[i] <- mean(low,hi)
  junk <- as_date(paste0(year-1,"-12-31")) + days(MedianCar[i])
  MedianCarDate[i] <- paste(month(junk,label=TRUE,abbr=TRUE),day(junk)) 
  LCLc95[i] <- min(carcass2$doy[carcass2$year==year & carcass2$cumN >= 0.025*mx])
  UCLc95[i] <- max(carcass2$doy[carcass2$year==year & carcass2$cumN <= 0.975*mx])
}

#==== Additional diagnostics  ====
results <-cbind.data.frame("year"=allyears,"MedianAerial"=MedianAer,"MedianAerDate"=MedianAerDate,"MedianCarcass"=MedianCar,"MedianCarcassDate"=MedianCarDate,
                           "DiffsMedian"=MedianAer-MedianCar, "Aerial95"=UCL95-LCL95,"Carcass95"=UCLc95-LCLc95,
                           "AerialUCL95"=UCL95,"AerialLCL95"=LCL95,"CarcassUCL95"=UCLc95,"CarcassLCL95"=LCLc95,
                           "Diffs95"= (UCL95-LCL95) - (UCLc95-LCLc95),aerialcount=annualtotalsaerial[,2],carcasscount=annualtotalscarcass$raw,
                       adjust=inferredCarRedds,delta=inferredCarRedds-annualtotalscarcass$raw,
                       car.aer.ratio=annualtotalscarcass$raw/annualtotalsaerial$raw)

print(results)
summary(results)
summary(abs(results$DiffsMedian))
summary(abs(results$Diffs95))

# SD inferredCarRedds
print(sqrt(var(results$adjust)))
print(sqrt(var(results$carcasscount)))
print(sqrt(var(results$aerialcount)))
print(sqrt(var(results$MedianAerial)))
print(sqrt(var(results$MedianCarcass)))
print(sqrt(var(results$Aerial95)))
print(sqrt(var(results$Carcass95)))

write.csv(results,file="results.csv",row.names=F)
shortR <- (results[,c(1,4,6,8,11,12,13)])

#==== Draw fig with  counts in timeseries ====
for(fig in  c("pdf", "","png" )){  
  if(fig == "pdf") pdf(file="./counttimeseries.pdf",width=8,height=6)
  if(fig == "png") png(file="./counttimeseries.png",width=800,height=600)
  x <- aerialsections
  x[x<0] = 0
  x1 <-t(x[,c(5:2)])
  xc <- carcassAdjustsections
  xc[xc<0] = 0
  xc1 <-t(xc[,c(5:2)])
  # intersperse the two  matrices
  xx<- xxfake <- NULL
  for(i in 1:ncol(x1)){xx <- cbind(xx,x1[,i],xc1[,i])}
  # make a fake to hack the density
  for(i in 1:ncol(x1)){xxfake <- cbind(xxfake,c(0,0,0,0),xc1[,i])}
  xx0 <- rbind(xx,matrix(0,nrow=4,ncol=40))
  for(i in seq(2,40,by=2)){
    xx0[5:8,i] <- xx0[1:4,i]
    xx0[1:4,i] <- c(0,0,0,0)
  }
  
  colos <- c("blue1","palegreen2","rosybrown2","grey90","blue4","aquamarine4","rosybrown3","grey70")
  par(mfrow=c(1,1))
  par(mar=c(3,4,1.2,1))
  par(mgp=c(3,1,0.1))
  spacespace <- 1
  otherspace <- 0.05
  par(lwd=1,cex=1.5)
  densityy <- 20
  barplot(xx0,border="grey50",col=colos,ylim=c(-5,3000),space=c(spacespace,otherspace),ylab="Counts")
  par(lwd=2);
  barplot(xxfake,border=NA,col="grey30",ylim=c(-5,3000),space=c(spacespace,otherspace),ylab="",density=densityy,add=TRUE,axes=FALSE)
  par(lwd=1)
  legend("topright",bty="n",fill=rev(colos[1:4]),inset=c(0.39,0.1),cex=1.4,title.cex=1,legend=c(" "," "," "," "),
         title="Aerial\nSurvey",title.adj=0,y.intersp = 0.9)
  legend("topright",bty="n",fill=rev(colos[5:8]),inset=c(0.3,0.1),cex=1.4,title.cex=1,legend=c(" "," "," "," "),
         title=" \n ",title.adj = 1,y.intersp = 0.9)
  legend("topright",bty="n",fill="black",density=densityy,inset=c(0.3,0.1),cex=1.4,title.cex=1,legend=c(" "," "," "," "),
         title=" \n ",title.adj = 1,y.intersp = 0.9)
  legend("topright",bty="n",inset=c(0.3,0.1),cex=1.4,title.cex=1,legend=c(" "," "," "," "),
         title="Estimated  \nDistribution",title.adj = 1,y.intersp = 1)
  legend("topright",bty="n",inset=c(0.45,0.09),cex=1,legend=c("Reach 1","Reach 2","Reach 3","Reach 4"),
         title=" \n ",adj=0,y.intersp = 1.25)  
  axis(1,labels=allyears,at=(allyears-(2003.35))*(2 + spacespace + otherspace))
  text(10,2920,"Spatial Distributions of Redds",adj=0,cex=1.4)
  box(which="outer")

  if(fig=="pdf" | fig == "png") dev.off()
}
par(mgp=c(3,1,0))


#==== Draw Survey histogram Panel Figure. Side-by-side years. Toggle comments for alternative Y-axis ranges ====
for(fig in   c("","png","pdf")){  # )){    #  
  # usescale=65
  if(1){
    usescale="limited"
    if(fig == "pdf")  pdf(file="bothdistrib.varyY.pdf",width=12,height=16)
    if(fig == "png")  png(file="bothdistrib.varyY.png",width=900,height=1200)
  }
  if(0){
    usescale = 300
    if(fig == "pdf")  pdf(file="bothdistrib.pdf",width=12,height=16)
    if(fig == "png")  png(file="bothdistrib.png",width=900,height=1200)
  }
  par(mfrow=c(1,4))
  par(mar=c(4.5,5,2,1),mgp=c(2.5,1,0))
  par(cex=1)
  par(oma=c(0,2,0,0))
  cexaxis <- 1 *par()$cex ; cexoutside <- par()$cex ;  cexpanel <-  1.2*par()$cex
  if(fig == "pdf"){
    cexaxis <- 1 *par()$cex ; cexoutside <- 1.5*par()$cex ;  cexpanel <-  1.5*par()$cex
  }
  
  # For shading
  usecol <- rgb(10,10,10,3,NULL,25)
  coll1 <- coll2 <- NULL
  coll1 <- rgb(5,10,5,20,NULL,25)
  coll2 <- rgb(10,5,10,20,NULL,25)
  usehist="hist" ; # else usehist=NULL
  
  want <- 2014:2023 ; I <- aerial2$year >= min(want) & aerial2$year <= max(want)
  zridges(usescale=usescale,maxyr=max(want),minyr=min(want),type=fig,use1 =aerial2[I,] ,t1 = "", colo=coll1,hist=usehist)
  #polygon(c(LCL[match(want,allyears)],rev(UCL[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  polygon(c(LCL95[match(want,allyears)],rev(UCL95[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  lines(MedianAer[match(want,allyears)],want)
  
  mtext("(a) Redds from\nAerial Surveys ",line=0.5,adj=.4,cex=cexpanel)
  
 want <- 2014:2023 ; I <- carcass2$year >= min(want) & carcass2$year <= max(want)
  zridges(usescale=usescale,maxyr=max(want),minyr=min(want),type=fig,use1 = carcass2[I,] ,t1 ="", colo=coll2,hist=usehist)
  #polygon(c(LCLc[match(want,allyears)],rev(UCLc[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  polygon(c(LCLc95[match(want,allyears)],rev(UCLc95[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  lines(MedianCar[match(want,allyears)],want)
  
  mtext("(b) Estimated Redds\nfrom Carcass Surveys",line=0.5,adj=.1,cex=cexpanel)
  
   want <- 2004:2013 ; I <- aerial2$year >= min(want) & aerial2$year <= max(want)
  zridges(usescale=usescale,maxyr=max(want),minyr=min(want),type=fig,use1 =aerial2[I,] ,t1 = "",colo=coll1,hist=usehist)
  #polygon(c(LCL[match(want,allyears)],rev(UCL[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  polygon(c(LCL95[match(want,allyears)],rev(UCL95[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  lines(MedianAer[match(want,allyears)],want)
  mtext("(c) Redds from\nAerial Surveys ",line=0.5,adj=.4,cex=cexpanel)
  
  
  want <- 2004:2013 ; I <- carcass2$year >= min(want) & carcass2$year <= max(want)
  zridges(usescale=usescale,maxyr=max(want),minyr=min(want),type=fig,use1 = carcass2[I,] ,t1 ="", colo=coll2,hist=usehist)
  #polygon(c(LCLc[match(want,allyears)],rev(UCLc[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  polygon(c(LCLc95[match(want,allyears)],rev(UCLc95[match(want,allyears)])),c(want,rev(want)),col=usecol,border=usecol)
  lines(MedianCar[match(want,allyears)],want)

    mtext("(d) Estimated Redds\nfrom Carcass Surveys",line=0.5,adj=.1,cex=cexpanel)
  
    mtext("Date",side=1,outer=TRUE,line=-2,cex=cexoutside)
    mtext("Counts",side=2,outer=TRUE,line=0,cex=cexoutside)
    if(fig != "") dev.off()
}


#==== compare trends patterns between the surveys ====
# extra material 
aerialsections$Total=aerialsections$R1 + aerialsections$R2 + aerialsections$R3 + aerialsections$R4 
  
allout <- cbind.data.frame(carcassAdjustsections[,-6],aerialsections[,-1])
zf(2,2); par(mar=c(5,5,1,1))
zplotfitDF(df=allout,"one","R1",pointlabels="year" ) ;abline(0,1) 
zplotfitDF(df=allout,"two","R2",pointlabels="year"  ) ;abline(0,1) 
zplotfitDF(df=allout,"three","R3",pointlabels="year"  );abline(0,1) 
zplotfitDF(df=allout,"four","R4",pointlabels="year" );abline(0,1) 

zf(2,2); par(mar=c(5,5,1,1))
zplotfitDF(df=allout,"one","R1",pointlabels="year"  ,xlim=c(0,1400),ylim=c(0,1400)) ;abline(0,1) 
zplotfitDF(df=allout,"two","R2",pointlabels="year"  ,xlim=c(0,1400),ylim=c(0,1400)) ;abline(0,1) 
zplotfitDF(df=allout,"three","R3",pointlabels="year"  ,xlim=c(0,400),ylim=c(0,400));abline(0,1) 
zplotfitDF(df=allout,"four","R4",pointlabels="year"  ,xlim=c(0,400),ylim=c(0,400));abline(0,1) 

zplotfit(carcassAdjustsections$Total,aerialsections$Total,pch=16)
zplotfit(carcassAdjustsections$Total,aerialsections$Total,pch=16,col=0)
text(carcassAdjustsections$Total,aerialsections$Total,carcassAdjustsections$year)
