
# catch and habitat data
catch <- read.csv("all_data_through_2026/2026-10-21-CatchALL.csv")

##drop data prior to 1998 - matches catch rate analsysis
#catch <- catch[catch$year>1997,]

##create habitat quality variable
categories=data.frame(code=1:9,
                      name=c('bedrock',
                             'boulder',
                             'rubble',
                             'gravel',
                             'sand',
                             'silt',
                             'clay',
                             'detritus',
                             'none'))

categories$hab.type=c(3,3,3,3,2,1,3,1,-99)

catch$sub.major.hab.type=categories$hab.type[match(catch$sub.major,categories$code)]
catch$sub.minor1.hab.type=categories$hab.type[match(catch$sub.minor1,categories$code)]
catch$sub.minor2.hab.type=categories$hab.type[match(catch$sub.minor2,categories$code)]

catch$prop_TypeI=NA
catch$prop_TypeII=NA
catch$prop_TypeIII=NA

rank_weights=c(0.60,0.30,0.10) #major, minor 1, minor 2
total_habitats=c()
for(i in 1:nrow(catch)){
  type_1_sum=sum(c((catch$sub.major.hab.type[i]==1)*rank_weights[1], 
                   (catch$sub.minor1.hab.type[i]==1)*rank_weights[2],
                   (catch$sub.minor2.hab.type[i]==1)*rank_weights[3]),na.rm=T)
  
  type_2_sum=sum(c((catch$sub.major.hab.type[i]==2)*rank_weights[1], 
                   (catch$sub.minor1.hab.type[i]==2)*rank_weights[2],
                   (catch$sub.minor2.hab.type[i]==2)*rank_weights[3]),na.rm=T)
  
  type_3_sum=sum(c((catch$sub.major.hab.type[i]==3)*rank_weights[1], 
                   (catch$sub.minor1.hab.type[i]==3)*rank_weights[2],
                   (catch$sub.minor2.hab.type[i]==3)*rank_weights[3]),na.rm=T)
  
  total_habitats[i]=sum(c(type_1_sum,type_2_sum,type_3_sum),na.rm=T)
  catch$prop_TypeI[i]=type_1_sum/total_habitats[i]
  catch$prop_TypeII[i]=type_2_sum/total_habitats[i]
  catch$prop_TypeIII[i]=type_3_sum/total_habitats[i]
  
}

habitat.class.scores=c(1,0.275,0) #type I, type II,type III
catch$habitat.quality.score=catch$prop_TypeI*habitat.class.scores[1] + 
  catch$prop_TypeII*habitat.class.scores[2]

##apply clay as major substrate rule
catch$habitat.quality.score[catch$sub.major==7 & catch$hab.type==3]<-0

##missing substrate data with habitat 3 assignment, change to 0 score
catch$habitat.quality.score[is.na(catch$sub.major)==T & catch$hab.type==3]<-0
catch$habitat.quality.score.scaled=scale(catch$habitat.quality.score)

saveRDS(catch,'catchHQ.rds')
