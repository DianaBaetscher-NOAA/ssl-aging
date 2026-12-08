library(ggplot2)
library(tidyverse)
library(ggpmisc)

#Read data 
df = read.csv('SSL_bioinformatics_July2026/Data_3_CpG_scores_dr.csv')
df <- df[, c(1:3,11:12,17,20:22,26:29,31)]
#Remove rows that had any Nan
df <- na.omit(df)

#Data in vectors
Sex=df$Sex
Pop=df$Location1
Age=df$Age
C1=df$MDGA2_58_ratio
C2=df$MDGA2_73_ratio
C3=df$HSPA2_41_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$SLC12A5_93_ratio
C7=df$OTP_62_ratio
C8=df$SLC12A5_54_ratio
C9=df$HSPA2_60_ratio
C10=df$MDGA2_40_ratio

#Removed from clock
#C11=df$HCN1_24_ratio 
#C12=df$HSPA2_34_ratio
#C13=df$SLC12A5_59_ratio
#C14=df$MDGA2_45_ratio
#C15=df$IGF2BP3_58_ratio 

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C10,na.action = na.omit)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)

#Plotting for multiple linear regression
pdata<-data.frame(Age,predictions)
ggplot(pdata,aes(y=predictions,x=Age, color=Pop))+geom_smooth(method="lm", fill = NA)+
  geom_point(shape=1, size=4)+xlab('Known age')+ylab('Predicted age')+
  stat_poly_eq(formula = y ~ x, aes(label = after_stat(eq.label))) +
  xlim(5, 25)+ylim(5, 25)


##Subset the data to maximum age of males, repeat analysis
#df <- subset(df, Age < 16.5,)

#Data in vectors
Sex=df$Sex
Pop=df$Location1
Age=df$Age
C1=df$MDGA2_58_ratio
C2=df$MDGA2_73_ratio
C3=df$HSPA2_41_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$SLC12A5_93_ratio
C7=df$OTP_62_ratio
C8=df$SLC12A5_54_ratio
C9=df$HSPA2_60_ratio
C10=df$MDGA2_40_ratio

#Removed from clock
#C11=df$HCN1_24_ratio 
#C12=df$HSPA2_34_ratio
#C13=df$SLC12A5_59_ratio
#C14=df$MDGA2_45_ratio
#C15=df$IGF2BP3_58_ratio 

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C10,na.action = na.omit)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)

#Plotting for multiple linear regression
pdata<-data.frame(Age,predictions)
ggplot(pdata,aes(y=predictions,x=Age, color=Pop))+geom_smooth(method="lm", fill = NA)+
  geom_point(shape=1, size=4)+xlab('Known age')+ylab('Predicted age')+
  stat_poly_eq(formula = y ~ x, aes(label = after_stat(eq.label))) +
  xlim(5, 18)+ylim(5, 18)