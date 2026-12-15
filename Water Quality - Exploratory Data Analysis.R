#the objective of this script is to describe long-term water quality effects from prescribed fire.

library(tidyverse)
library(paletteer)

library(lme4)
library(rstatix)
library(performance)
library(lmerTest)   #calculates approximate p-values
#library(marginaleffects) #didn't work
#library(visreg)          #didn't work
library(sjPlot)      
library(interactions)
library(performance)
library(jtools)
# import data -------------------------------------------------------------

LIMSP_Provisional_Data_Tidy <-read_csv("./Data/LIMSP_Provisional_Data_Tidy.csv")
Flow_and_Stage <- read_csv("Data/Flow and Stage.csv")

# Tidy Data ---------------------------------------------------------------

Long_term_tidy <- LIMSP_Provisional_Data_Tidy %>%
filter(`COLLECT_DATE`> "2025-06-01",MATRIX=="SW") %>% 
mutate(VALUE=VALUE*1000) %>%   # convert to ug/ml
mutate(Flag=if_else(VALUE>70,"Outlier",NA)) %>% #flag outliers  
mutate(Year=year(`COLLECT_DATE`),Date=as.Date(`COLLECT_DATE`))  %>%
mutate(DEPTH=if_else(Date=="2026-06-16" & STATION=="Burn_B",0.09,DEPTH) )  

flow_stage_wide <- Flow_and_Stage %>%
filter(!STATION %in% c("G380E_H","G380B_H","G384C_H","G381B_T","G381E_T")) %>%   
mutate(Date=as.Date(DAILY_DATE)) %>%
select(`Flow.way.Location`,Date,`Flow (cfs)`,`Stage (NAVD88 ft)`)  %>%
group_by(`Flow.way.Location`,Date) %>%
summarise(`Daily Flow`=sum(`Flow (cfs)`,na.rm=T),`Daily Stage`=mean(`Stage (NAVD88 ft)`,na.rm=T)) %>%
pivot_wider(names_from=`Flow.way.Location`, values_from = c(`Daily Flow`,`Daily Stage`)) %>%
select(where(~ !all(is.na(.)))) 

WQ_flow_stage <- Long_term_tidy %>%
left_join(flow_stage_wide,by="Date") %>%
mutate(across(20:25, ~ scale(., center = TRUE, scale = TRUE), .names = "{.col}_centered_scaled")) %>%   #scale and center predictors                               #remove special characters
mutate(across(26:31, ~ as.numeric(.x))) 

colnames(WQ_flow_stage) <- str_remove_all(colnames(WQ_flow_stage), "\\[|\\]")

Daily_mean <- WQ_flow_stage  %>%
filter(is.na(Flag)) %>%  
group_by(Date,TEST_NAME) %>%
summarise(`daily mean`=mean(VALUE))

Difference_from_daily_mean <- WQ_flow_stage %>%
filter(is.na(Flag)) %>%  
left_join(Daily_mean,by=c("Date","TEST_NAME")) %>%
rowwise() %>%
mutate(`Diff_from_daily_mean`=VALUE-`daily mean`)  %>%
mutate(Burn=if_else(Treatment %in% c("Burn","Burn/Herbicide"),"Yes","No")) %>%
mutate(Herbicide=if_else(Treatment %in% c("Herbicide","Burn/Herbicide"),"Yes","No"))

Long_term_tidy_fig_data <- Long_term_tidy %>%
mutate(Year=year(COLLECT_DATE),`Label Date`=ISOdate(3000,month(COLLECT_DATE),day(COLLECT_DATE))) 

Difference_from_daily_mean_fig_data <- Difference_from_daily_mean  %>%
mutate(Year=year(COLLECT_DATE),`Label Date`=ISOdate(3000,month(COLLECT_DATE),day(COLLECT_DATE))) 



shared_plot_components<- list(scale_fill_manual(values = c("#56C0BFFF", "#8EE5B0FF", "#F6D25CFF", "#D5752DFF", "#5E1A0AFF")),
                              scale_color_manual(values = c("#56C0BFFF", "#8EE5B0FF", "#F6D25CFF", "#D5752DFF", "#5E1A0AFF")),
                              theme_bw(base_size = 16),
                              theme(axis.text.x = element_text(angle = 45, hjust = 1)))


# Distribution of data ----------------------------------------------------

#Distribution of differences from daily mean
ggplot(filter(Difference_from_daily_mean,TEST_NAME=="TPO4"), aes(x = Diff_from_daily_mean)) + coord_cartesian(xlim = c(-20,20))+
  #geom_histogram(binwidth = 2, fill = "lightblue", color = "black") +
  geom_density(color = "black",fill="lightblue", linewidth = .5) +
  stat_function(fun = dcauchy, 
                args = list(location = 0, scale = 2.8), 
                color = "red", 
                linewidth = 1.2)+
  stat_function(
    fun = dnorm, 
    args = list(mean = mean(filter(Difference_from_daily_mean,TEST_NAME=="TPO4")$Diff_from_daily_mean), sd = sd(filter(Difference_from_daily_mean,TEST_NAME=="TPO4")$Diff_from_daily_mean)), 
    color = "green", 
    linewidth = 1.2
  )+
  stat_function(fun = dbeta, args = list(shape1 = 10, shape2 = 50), color = "purple", linewidth = 1) 


  
# test for differences between treatments ------------------
TP_mod_data <-filter(WQ_flow_stage,TEST_NAME=="TPO4") %>%
mutate(Burn=if_else(Treatment %in% c("Burn","Burn/Herbicide"),"Yes","No")) %>%
  mutate(Herbicide=if_else(Treatment %in% c("Herbicide","Burn/Herbicide"),"Yes","No"))

TP_LM <- lm(VALUE ~ Burn+Herbicide, data = TP_mod_data )   #simple linear model
summary(TP_LM )

TP_LM_int <- lm(VALUE ~ Burn*Herbicide, data = TP_mod_data )   #simple linear model with interaction
summary(TP_LM_int )
summ(TP_LM_int )

TP_LM_depth <- lm(VALUE ~ Burn+Herbicide+DEPTH, data = TP_mod_data )   #linear model depth
summary(TP_LM_depth)
summ(TP_LM_depth)

TP_mm_RI <- lmer(VALUE ~ Burn+Herbicide  + (1 | STATION), data = TP_mod_data) #mixed effects model with random intercept
summary(TP_mm_RI)
summ(TP_mm_RI)

TP_mm_RI_RS <- lmer(VALUE ~ Burn*Herbicide  + (1 +Burn| STATION), data = TP_mod_data) #mixed effects model with random intercept and slope
summary(TP_mm_RI_RS)

TP_mm_int <- lmer(VALUE ~ Burn*Herbicide+DEPTH+`Daily Flow_Outflow_centered_scaled`+ `Daily Stage_Outflow_centered_scaled` + (1 | STATION), data = TP_mod_data) #mixed effects model with random intercept and interaction
summary(TP_mm_int)

Complete_trips <- TP_mod_data %>%
group_by(Date)  %>%
summarise(n=n())  

friedman_data <- TP_mod_data %>%
mutate(STATION = str_replace_all(STATION, "[^[:alnum:] ]", "_")) %>%
left_join(Complete_trips,by="Date") %>%
filter(n==12)
  
TP_friedman_result <- friedman.test(VALUE ~ Date | STATION, data = friedman_data )   #fails when there is missing data
friedman_effsize(VALUE ~ Date | STATION, data = friedman_data)
pairwise_diff <- pairwise_wilcox_test(VALUE ~  STATION,paired = TRUE, data = friedman_data, p.adjust.method = "bonferroni")

TP_aov <- aov(VALUE~Treatment,data=TP_mod_data)
summary(TP_aov)


# Test for differences using the differences from the daily mean ----------
#https://interactions.jacob-long.com/articles/interactions#generalized-linear-models-mixed-models-et-al-


#LM 
Diff_TP_LM <- lm(Diff_from_daily_mean ~ Burn+Herbicide, data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))   #simple linear model
summary(Diff_TP_LM)
summ(Diff_TP_LM)
cat_plot(Diff_TP_LM, pred = Burn, modx = Herbicide,plot.points = TRUE)

#LM interaction
Diff_TP_LM_int <- lm(Diff_from_daily_mean ~ Burn*Herbicide, data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))   #simple linear model with interaction
summary(Diff_TP_LM_int)
summ(Diff_TP_LM_int)
r2(Diff_TP_LM_int)
cat_plot(Diff_TP_LM_int, pred = Burn, modx = Herbicide,interval = TRUE,plot.points = T)
tidy(Diff_TP_LM_int, conf.int = TRUE)

#mixed model with random intercept
Diff_TP_MM_RI <- lmer(Diff_from_daily_mean ~ Burn+Herbicide + (1 | STATION), data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))
summary(Diff_TP_MM_RI)
summ(Diff_TP_MM_RI,confint = TRUE, digits = 3)
r2(Diff_TP_MM_RI)
cat_plot(Diff_TP_MM_RI, pred = Burn, modx = Herbicide,geom = "point",interval = TRUE,plot.points = T)

# Random intercept and random slope
Diff_TP_MM_RI_RS <- lmer(Diff_from_daily_mean ~ Burn+Herbicide + (1+Burn| STATION), data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))
summary(Diff_TP_MM_RI_RS)
r2(Diff_TP_MM_RI_RS)
cat_plot(Diff_TP_MM_RI, pred = Burn,modx = Herbicide,geom = "point",interval = TRUE,plot.points = T)

#mixed model interaction with random intercept
Diff_TP_MM_RI_INT <- lmer(Diff_from_daily_mean ~ Burn*Herbicide + (1 | STATION), data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))
summary(Diff_TP_MM_RI_INT)
r2(Diff_TP_MM_RI_INT)
cat_plot(Diff_TP_MM_RI_INT, pred = Burn, modx = Herbicide,geom = "point",interval = TRUE,plot.points = T)

#LM interaction +Depth
Diff_TP_LM_int_Depth <- lm(Diff_from_daily_mean ~ Burn*Herbicide+DEPTH, data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))   #simple linear model with interaction
summary(Diff_TP_LM_int_Depth)
summ(Diff_TP_LM_int_Depth)
r2(Diff_TP_LM_int_Depth)
cat_plot(Diff_TP_LM_int_Depth, pred = DEPTH, modx = Burn,interval = TRUE,plot.points = T)


#mixed model interaction with random intercept +Depth
Diff_TP_MM_RI_INT_DEPTH <- lmer(Diff_from_daily_mean ~ Burn*Herbicide*DEPTH+ (1 | STATION), data = filter(Difference_from_daily_mean,TEST_NAME=="TPO4"))
summary(Diff_TP_MM_RI_INT_DEPTH)
r2(Diff_TP_MM_RI_INT_DEPTH)
cat_plot(Diff_TP_MM_RI_INT_DEPTH, pred = DEPTH, modx = Herbicide, mod2 = Burn,geom = "point",interval = T,plot.points = T)

AIC(Diff_TP_LM)
AIC(Diff_TP_MM_RI_INT)
AIC(Diff_TP_MM_RI_RS)
AIC(Diff_TP_LM_int)
# QC figures --------------------------------------------------------------
QC_Data <-  LIMSP_Provisional_Data_Tidy %>%
filter(`COLLECT_DATE`> "2025-01-01",MATRIX=="DI",TEST_NAME %in% c("TPO4","TDPO4","SRP"))

#Blanks time series 
ggplot(QC_Data ,aes(`COLLECT_DATE`,VALUE,color=TEST_NAME,fill=TEST_NAME))+coord_cartesian(ylim=c(0,0.005))+
geom_point(shape=21,size=3)+facet_wrap(year(COLLECT_DATE)~TEST_NAME,scales="free_x",nrow=2)+scale_fill_paletteer_d("nbapalettes::heat_vice") +
scale_color_paletteer_d("nbapalettes::heat_vice")+labs(y="Concentration (mg/L)")+theme_bw()


# P Time series -----------------------------------------------------------

#P forms  post-burn
ggplot(filter(Long_term_tidy_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4"),is.na(Flag)),aes(`Label Date`,VALUE,color=Treatment,fill=Treatment,shape=Treatment))+
shared_plot_components+scale_x_datetime(date_labels = "%b",date_breaks = "1 month",expand = expansion(mult = 0.03))+geom_jitter(size=3.5,color="black",shape=21)+geom_smooth(se=F)+
facet_grid(Year~TEST_NAME,scales="free_x") +labs(x="Month",y=expression(P~Forms~(mu~g/L)))+theme_bw(base_size = 16)+theme(legend.position = "bottom")

ggsave(plot = last_plot()  ,filename="./Figures/P Forms Time Series.jpeg",width =12, height =7, units = "in")  #presentation size

ggsave(plot = last_plot()  ,filename="./Figures/P Forms Time Series Manuscript.jpeg",width =8, height =6, units = "in")  #manuscript size


#P forms difference from daily mean
ggplot(filter(Difference_from_daily_mean_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4"),is.na(Flag)),aes(`Label Date`,`Diff_from_daily_mean`,color=Treatment,fill=Treatment,shape=Treatment))+geom_jitter(size=3.5,color="black",shape=21)+
shared_plot_components+scale_x_datetime(date_labels = "%b",date_breaks = "1 month",expand = expansion(mult = 0.03))+geom_smooth(se=F)+facet_grid(Year~TEST_NAME,scales="free_x") +labs(x="Date",y=expression(mu~g/L))+coord_cartesian(ylim = c(-15,15))

ggsave(plot = last_plot()  ,filename="./Figures/P Forms Time Series Diff_from_daily_mean.jpeg",width =16, height =9, units = "in")  #presentation size

ggsave(plot = last_plot()  ,filename="./Figures/P Forms Time Series Diff_from_daily_mean manuscript.jpeg",width =8, height =6, units = "in")  #presentation size


# Boxplots ----------------------------------------------------------------
#Boxplots by year 
ggplot(filter(Long_term_tidy_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4"),is.na(Flag)),aes(Treatment,VALUE,fill=Treatment))+
  shared_plot_components+geom_boxplot()+
  facet_grid(Year~TEST_NAME,scales="free_x") +labs(y=expression(P~Forms~(mu~g/L)))

#Boxplots all data
ggplot(filter(Long_term_tidy_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4"),is.na(Flag)),aes(Treatment,VALUE,fill=Treatment))+
  shared_plot_components+geom_boxplot()+
  facet_wrap(~TEST_NAME,scales="free_x",nrow=1) +labs(y=expression(P~Forms~(mu~g/L)))
# Depth figs --------------------------------------------------

#Depth vs Difference from Concentration
ggplot(filter(Difference_from_daily_mean_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4")),aes(`Daily Stage_Outflow`,VALUE,color=Treatment,fill=Treatment,shape=Treatment))+
shared_plot_components+geom_smooth(se=F)+facet_grid(Year~TEST_NAME,scales="free_x") +labs(x="Depth",y=expression(mu~g/L))

#Depth vs Difference from Daily Mean
ggplot(filter(Difference_from_daily_mean_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4")),aes(`Daily Stage_Outflow`,`Diff_from_daily_mean`,color=Treatment,fill=Treatment,shape=Treatment))+
shared_plot_components+geom_smooth(se=F)+facet_grid(Year~TEST_NAME,scales="free_x") +labs(x="Depth",y=expression(mu~g/L))+coord_cartesian(ylim = c(-15,15))

#Stage time series
ggplot(Flow_and_Stage,aes(DAILY_DATE,`Stage (NAVD88 ft)`,color=STATION,fill=STATION))+geom_line()+geom_point()+facet_wrap(~Flow.way.Location,nrow=3) +theme_bw()


# Flow figs ---------------------------------------------------

#Flow time series all stations
ggplot(Flow_and_Stage,aes(DAILY_DATE,`Flow (cfs)`,color=SITE,fill=SITE))+geom_line()+geom_point()+facet_wrap(~Flow.way.Location,nrow=3) +theme_bw()

#Flow time series at inflow
ggplot(Difference_from_daily_mean_fig_data,aes(Date,`Daily Flow_Inflow`,fill="Inflow"))+geom_line()+geom_point() +theme_bw()

#Flow time series at Midflow
ggplot(Difference_from_daily_mean_fig_data,aes(Date,`Daily Flow_Midflow`,fill="Midflow"))+geom_line()+geom_point() +theme_bw()

#Flow time series at Outflow
ggplot(Difference_from_daily_mean_fig_data,aes(Date,`Daily Flow_Outflow`,fill="Outflow"))+geom_line()+geom_point() +theme_bw()


#flow vs Concentration outflow
ggplot(filter(Difference_from_daily_mean_fig_data,TEST_NAME %in% c("DOP","PP","SRP","TPO4")),aes(`Daily Flow_Outflow`,VALUE,color=Treatment,fill=Treatment,shape=Treatment))+
geom_point()+geom_smooth(se=F)+facet_wrap(Year~TEST_NAME,nrow=2)+geom_smooth(aes(`Daily Flow_Outflow`,VALUE),color="grey20",fill="grey20",se=F,inherit.aes = F)  +theme_bw()

#flow vs Concentration midlfow
ggplot(filter(Difference_from_daily_mean_fig_data,TEST_NAME %in% c("DOP","PP","SRP","TPO4")),aes(`Daily Flow_Midflow`,VALUE,color=Treatment,fill=Treatment,shape=Treatment))+
geom_point()+geom_smooth(se=F)+facet_wrap(Year~TEST_NAME,nrow=2) +theme_bw()+geom_smooth(aes(`Daily Flow_Midflow`,VALUE),color="grey20",fill="grey20",se=F,inherit.aes = F)

#flow vs Concentration Inflow
ggplot(filter(WQ_flow_stage,TEST_NAME %in% c("DOP","PP","SRP","TPO4")),aes(`Daily Flow_Inflow`,VALUE,color=Treatment,fill=Treatment,shape=Treatment))+
geom_point()+geom_smooth(se=F)+facet_wrap(Year~TEST_NAME,nrow=2) +theme_bw()+geom_smooth(aes(`Daily Flow_Inflow`,VALUE),color="grey20",fill="grey20",se=F,inherit.aes = F)




# Flow Weighted -----------------------------------------------------------


# Herbicide C vs other Herbicide sites ------------------------------------

ggplot(filter(Long_term_tidy_fig_data ,TEST_NAME %in% c("DOP","PP","SRP","TPO4"),is.na(Flag),Treatment=="Herbicide" ),aes(`Label Date`,VALUE,color=STATION,fill=STATION,shape=Treatment))+
  shared_plot_components+scale_x_datetime(date_labels = "%b",date_breaks = "1 month",expand = expansion(mult = 0.03))+geom_smooth(se=F)+geom_jitter(size=3.5,color="black",shape=21)+
  facet_grid(Year~TEST_NAME,scales="free_x") +labs(x="Date",y=expression(P~Forms~(mu~g/L)))

