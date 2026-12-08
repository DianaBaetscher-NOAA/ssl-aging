library(ggplot2)

#Read data 
df = read.csv('SSL_bioinformatics_July2026/Data_3_CpG_scores.csv')
#Remove rows that had any Nan
df <- na.omit(df)
#Remove column 'Sex' - number 2
df <- subset(df, select = -c(2))

#Data in vectors
Age=df$Age
C1=df$MDGA2_58_ratio
C2=df$HSPA2_41_ratio
C3=df$MDGA2_73_ratio
C4=df$SLC12A5_61_ratio
C5=df$SLC12A5_64_ratio
C6=df$OTP_62_ratio
C7=df$SLC12A5_54_ratio
C8=df$HSPA2_60_ratio
C9=df$MDGA2_40_ratio
C10=df$HSPA2_34_ratio
#C11=df$HCN1_24_ratio.  #Removed from clock
C12=df$SLC12A5_59_ratio

#Multiple regression of all points
modelM=lm(formula=Age~C1+C2+C3+C4+C5+C6+C7+C8+C9+C10+C12,na.action = na.omit)
predictions <- predict(modelM)
modelp=lm(formula=predictions~Age)
summary(modelp)
coeff=summary(modelp)$coefficients
yInt=coeff[1,1]
yIntP=coeff[1,4]
R2=summary(modelp)$adj.r.squared

#Plotting for multiple linear regression
pdata<-data.frame(Age,predictions)
ggplot(pdata,aes(y=predictions,x=Age))+geom_smooth(method="lm")+
  geom_point(shape=1, color="darkred", size=4)+xlab('Known age')+ylab('Predicted age')+
  xlim(5, 25)+ylim(5, 25)

#Perform LOOCV to get range of predictions around regression
removeOne <- function(dat,x) {
  list=seq(1,dat)
  x=x-1
  v1=c(list[1:x])
  x=x+2
  v2=c(list[x:length(list)])
  data=c(v1,v2)
  return (data)}

scale1=yInt/max(Age)
scaling=1+(1-R2)+scale1
scaling2=1+(1-R2)

nSamples=length(Age)
predictions2 <- c(1:nSamples)
for (z in 1:nSamples)
  {
  indices=removeOne(nSamples,z)
  modelM=lm(formula=Age[indices]~C1[indices]+C2[indices]+C3[indices]+C4[indices]+C5[indices]+C6[indices]+C7[indices]+C8[indices]+C9[indices]+C10[indices]+C12[indices])
  newdata=data.frame(C1=C1[z],C2=C2[z],C3=C3[z],C4=C4[z],C6=C6[z],C7=C7[z],C8=C8[z],C9=C9[z],C10=C10[z],C12=C12[z])
  p=predict(modelM,newdata)
  predictions2[z]=p 
  }

differences <- c(1:nSamples)
for (z in 1:nSamples)
{
  diff=Age[z]-predictions2[z]
  if (diff<0){diff=diff*-1}
  differences[z]=diff
}
differences
summary(differences)
s = sd(differences)
t_star = qt(0.975, nSamples-1)
t.test(differences, conf.level=0.95)

x_bar = mean(differences)
mean=toString(signif(x_bar,4))
n = length(differences)
s = sd(differences)
ci_upper = x_bar + t_star*s/sqrt(n)
ci_lower = x_bar - t_star*s/sqrt(n)

for (z in 1:length(differences))
  {if (differences[z]<0){differences[z]=differences[z]*-1}
}
s = sd(differences)
t_star = qt(0.975, n-1)
LSD=signif(t_star*sqrt(2*s),4)
LSD=toString(LSD)

modelp2=lm(formula=predictions2~Age)
pred <- predict(modelp2) 

fit <- data.frame(x1=min(Age), y1=min(pred), x2=max(Age), y2=max(pred))
highL <- data.frame(x1=min(Age), y1=min(pred)+ci_lower, x2=max(Age), y2=max(pred)+ci_upper)
lowL <- data.frame(x1=min(Age), y1=min(pred)-ci_lower, x2=max(Age), y2=max(pred)-ci_upper)

#Plotting
pdata2<-data.frame(Age,predictions2)
ggplot(pdata,aes(y=predictions2,x=Age),show.legend = FALSE)+
  geom_point(shape=1, color="darkred", size=4)+
  xlab('Known age of n-1 samples')+
  ylab('Predicted age of each left out sample')+
  xlim(5, 25)+ylim(5, 25)+
  geom_segment(aes(x=x1,y=y1,xend=x2,yend=y2,colour = 'fit'),data=fit,show.legend = FALSE)+
  geom_segment(aes(x=x1,y=y1,xend=x2,yend=y2,colour = 'bound'),data=lowL,show.legend = FALSE)+
  geom_segment(aes(x=x1,y=y1,xend=x2,yend=y2,colour = 'bound'),data=highL,show.legend = FALSE)+
  scale_color_manual(values = c("fit" = "red", 'bound' = "blue"))


