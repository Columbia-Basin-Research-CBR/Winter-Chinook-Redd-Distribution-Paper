
#==== Generate EACH DRIFT YEAR carcassexpand list ====
# uncertainty.drift

# ==== Functions ====
zgrab <- function(rels=NULL,recs=NULL,out ="data",yrs=NULL,samplesize=1) # seeks the value or vector from the drift
{ 
  if(!is.null(yrs)){ # skip the other stuff Get  the year and put the pivot table back to gether
    x <- drift %>% filter(Year==yrs) %>% pivot_wider(names_from="Recaptured",values_from=value)
    return(x)
  }
  # rels = 1 ;  recs = 2 ; yrs = T
  if(!is.null(rels))  {rels <- paste0("Rel",rels)} 
  if(!is.null(recs))  {recs <- paste0("Recap",recs)} 
  I <- drift$Release == rels & drift$Recaptured == recs
  x <- drift$value[I]
  df <- drift[I,]
  
  if(out=="stats")
    return(c("mean"=mean(x,na.rm=TRUE),"N"=length(x),"NAs" = length(x[is.na(x)]),"median"=median(x,na.rm=TRUE),"var"=var(x,na.rm=TRUE)))
  if(out=="data")  return(x)
  if(out=="df") return(df)
  if(out=="sample")  return(sample(x[!is.na(x)],size=samplesize,replace=T))
  
}

zgrabyr <- function(y,cctemp=cctemplate){  # special to grab the drift matrix for the year and return it to look like the grandmean one: ccmatrix
  grabcc <- zgrab(1,2,yrs=y)[,-c(1,2)]
  useccmatrix <- cctemp
  useccmatrix[] <- cbind.data.frame("Recaptured"=c("Section1","Section2","Section3","Section4"),as.matrix(t(as.matrix(grabcc))))
  return(useccmatrix)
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

# === read and prepare ====
library(tidyverse)
drift0 <- read_csv("allyear.ffs.drift.dat.csv")
summary(drift0)
# Modify drift0 so it can be called in the legacy zAdjust and zExpand functions. Format like ccmatrix
jj <- drift0 %>% rename(TagIn1=Rel1) %>% rename(TagIn2=Rel2) %>% rename(TagIn3 = Rel3) %>% rename(TagIn4 = Rel4)
jj$Recaptured[jj$Recaptured== "Recap1"] <- "Section1"
jj$Recaptured[jj$Recaptured== "Recap2"] <- "Section2"
jj$Recaptured[jj$Recaptured== "Recap3"] <- "Section3"
jj$Recaptured[jj$Recaptured== "Recap4"] <- "Section4"
jj[is.na(jj)] <- 0
ccmatrix.multiyear <- jj
write.csv(ccmatrix.multiyear,"ccmatrix.multiyear.csv")

drift <- pivot_longer(drift0,cols=3:6,names_to="Release") %>% select(Year,Release,Recaptured,value)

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
useccmatrix <- NULL
carcassAdjustsections.driftlist <- list()
  cctemplate <- ccmatrix
  driftyears <- c(2012:2021)

  for(driftyear in driftyears){

      carcassraw <- list()
      carcassrawsections <- NULL
      thisadjust <- NULL # WAS
      # setup as a list 
      useccmatrix <- NULL
      useccmatrix <- zgrabyr(y=driftyear,cctemp=cctemplate)
        for(year in allyears){
          w <- x[x$year==year,]
          w1 <- w %>% mutate(Date2 = as.Date(mdy(Date))) %>% select(-Date) %>% rename(Date=Date2)
          xx <- w1 %>% group_by(year,Date,Section) %>% summarise(SumOfCount= sum(SumOfCount))%>% pivot_wider(names_from = Section,
                        values_from=SumOfCount,values_fill=0) %>% mutate(Day=yday(Date)) %>% ungroup() %>% select(-c(year,Date))
          # Order the data for consistency 
          if(match("4",names(xx),nomatch=0) == 0){xx <- bind_cols(xx,`4`=0)}
          xx <- xx %>% relocate(`1`,.after = `Day`)
          xx <- xx %>% relocate(`2`,.after = `1`)
          xx <- xx %>% relocate(`3`,.after = `2`)
          xx <- xx %>% relocate(`4`,.after = `3`)
          carcassraw[[as.character(year)]] <- xx
          x2 <- cbind.data.frame("year"=year,"one"=sum(xx$`1`),"two"=sum(xx$`2`),"three"=sum(xx$'3'),"four"=ifelse('4' %in% names(xx),sum(xx$`4`),0))
          carcassrawsections <- rbind.data.frame(carcassrawsections,x2) 
          j <- round(zAdjust(obs=x2,ccmat=useccmatrix))
          thisadjust <- rbind.data.frame(thisadjust,cbind.data.frame("year"=year,"one"=j[1],"two"=j[2],"three"=j[3],"four"=j[4]))
        }
    carcassrawsections$Total= rowSums(carcassrawsections[,-1])
    thisadjust$Total= rowSums(thisadjust[,-1])
    # print(names(carcassraw))
    # print(cbind(carcassrawsections, thisadjust))
    carcassAdjustsections.driftlist[[as.character(driftyear)]] <- thisadjust
  }

# This must loop through each of the drift years  and each of the data years, as before

for(driftyear in driftyears){
  useccmatrix[] <- zgrabyr(y=driftyear,cctemp=cctemplate)
  usecarcassexpand <- list()
  expand.raw.diffs <- NULL
  for(year in allyears){ 
    use<- carcassraw[[as.character(year)]] %>% rename(RKM483='1') %>% rename(RKM479='2' ) %>% rename(RKM474='3') %>% rename(RKM454='4')
    
    holdDat <- cbind.data.frame(Year=year,X1=NA,X2=NA,X3=NA,X4=NA,Totals=NA)
    new <- zAdjust(use,cc=useccmatrix)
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
    usecarcassexpand[[as.character(year)]] <- newuse2
    write.csv(newuse2,paste0(outDirectory,"carcassExpand",year,".driftyear",driftyear,".csv"))
    
    if(year==min(allyears))print(paste("year","raw","expand"))
    print(paste(year,sum(use[,-1]),sum(newuse2[,-1]),sum(use[,-1]) - sum(newuse2[,-1])))
    expand.raw.diffs <- rbind.data.frame(expand.raw.diffs,cbind.data.frame(year,raw=sum(use[,-1]),expand=sum(newuse2[,-1]),diff=sum(use[,-1]) - sum(newuse2[,-1])))
  }
  assign(paste0("carcassexpand.drift.",driftyear),usecarcassexpand)
  print(summary(expand.raw.diffs))
}

  

#==== Process EACH DRIFT YEAR Carcasses ====
  for(driftyear in driftyears){
    allspawnCar <- allnormalized <- allmeans <- allstds <- alljunk <- NULL
    what <- eval(as.name(paste0("carcassexpand.drift.",driftyear)))
    for(y in allyears){
      rr <- what[[as.character(y)]]
      rrbyday <- as_tibble(rr) %>%  group_by(Day) %>% transmute(N = sum(across(starts_with("RKM"))))
      allspawnCar[[as.character(y)]] <- rrbyday
      junk <- rep(rrbyday$Day,rrbyday$N)
      thismean <- mean(junk)
      thisstd <- sqrt(var(junk))
      junk2 <- (junk-thismean)/thisstd
      allnormalized <- rbind.data.frame(allnormalized,cbind.data.frame("year"=y,"Nday"=rrbyday$Day - thismean,"N"=rrbyday$N))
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
    
    #==== Additional diagnostics Date removed, is non-numeric
    results <-cbind.data.frame("year"=allyears,"MedianCarcass"=MedianCar,"Carcass95"=UCLc95-LCLc95,
                               "raw"=annualtotalscarcass$raw,"adjust"=inferredCarRedds,"delta"=inferredCarRedds-annualtotalscarcass$raw)
    
    assign(paste0("results.",driftyear),results)
    write.csv(results,file=paste0(outDirectory,"results",driftyear,".csv"),row.names=F)
    
  } # end each driftyear
  
  
  

#==== Aggregate metrics across the results.2xxx dataframes ====
  library(abind)
  results.array <- abind(results.2012,results.2013,results.2014,results.2015,
                         results.2016,results.2017,
                         results.2018,results.2019,results.2020,results.2021,
                         along=3)
  # Examine and evaluate 
  cell_means <- cell_std <- results.array[,,1]
  # loop the 10 drift years and aggregate mean and sd
  for(irow in 1:nrow(cell_means)){
    for(jcol in 2:ncol(cell_means)){
      cell_means[irow,jcol] <- mean(results.array[irow,jcol,])   
      cell_std[irow,jcol] <- sd(results.array[irow,jcol,])   
    }
  } 
  CAS.driftarray <- array(
    data = unlist(carcassAdjustsections.driftlist, use.names = FALSE),
    dim  = c(
      nrow(carcassAdjustsections.driftlist[[1]]),
      ncol(carcassAdjustsections.driftlist[[1]]),
      length(carcassAdjustsections.driftlist)
    ),
    dimnames = list(
      rownames(carcassAdjustsections.driftlist[[1]]),
      colnames(carcassAdjustsections.driftlist[[1]]),
      paste0("df", seq_along(carcassAdjustsections.driftlist))
    )
  )
  # Examine and evaluate 
  spatial_means <- spatial_std <- CAS.driftarray[,,1]
  # loop the 10 drift years and aggregate mean and sd
  for(irow in 1:nrow(spatial_means)){
    for(jcol in 2:ncol(spatial_means)){
      spatial_means[irow,jcol] <- mean(CAS.driftarray[irow,jcol,])   
      spatial_std[irow,jcol] <- sd(CAS.driftarray[irow,jcol,])   
    }
  }
  spatial_means <- as.data.frame(spatial_means)
  spatial_std <- as.data.frame(spatial_std)
  print(cbind(spatial_means,spatial_std,carcassAdjustsections))
  print(cbind(cell_means,cell_std,shortR))
  
  #==== try to summarize the driftyear results

  confidence.spatial.alldrift <- cbind.data.frame("year"=spatial_means$year,"one"=zr(spatial_means$one),"oneSD"=zr(spatial_std$one),
                   "two"=zr(spatial_means$two),"twoSD"=zr(spatial_std$two),
                   "three"=zr(spatial_means$three),"threeSD"=zr(spatial_std$three),
                   "four"=zr(spatial_means$four),"fourSD"=zr(spatial_std$four),carcassAdjustsections)
  print(confidence.spatial.alldrift)
  write.csv(confidence.spatial.alldrift,"confidence.spatial.alldrift.csv")

  # Compute CV for the counts
  j <- confidence.spatial.alldrift
  # j <- confidence.spatial.not20162017
  print(cbind.data.frame(year=j$year,cv1=j$oneSD/j$one,cv2=j$twoSD/j$two,cv3=j$threeSD/j$three,cv4=j$fourSD/j$four),digits=3)
  