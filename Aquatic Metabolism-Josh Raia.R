# Calculate aquatic metabolism based on Staehr et al. 2010 method

library(tidyverse)
library(readr)
library(lubridate)
library(scales)
library(paletteer)
library(suntools)
library(dplyr)

# Import data -------------------------------------------------------------
Sonde_Long_Tidy <- read.csv("./Data/Sonde Long Tidy.csv") 


# Tidy to metabolism friendly format --------------------------------------

Metabolism_wide <- Sonde_Long_Tidy %>%
filter(is.na(Flag)) %>% #remove flagged data
pivot_wider(names_from = "Parameter",values_from = "Value")  %>%
group_by(Deployement,Treatment,Site,Date, Hour ) %>%
summarise(`DO`=mean(`ODO MG/L`,na.rm=T),`pH`=mean(`PH`,na.rm=T),`TEMP °C`=mean(`TEMP °C`,na.rm=T),`SPCOND µS/CM`=mean(`SPCOND µS/CM`,na.rm=T)) %>%   #Sonde parameters averaged by hour
mutate(`Date Time`=ISOdatetime(year(Date), month(Date), day(Date), Hour, 30, 0, tz = ""),Date=as.Date(Date, tz = "UTC")) %>%
mutate(Sunrise=sunriset(matrix(c(-80.6784,26.3752 ), nrow = 1),`Date Time`,direction='sunrise',POSIXct.out=TRUE)$time) %>%            #Sunrise time
mutate(Sunset=sunriset(matrix(c(-80.6784,26.3752 ), nrow = 1),`Date Time`,direction='sunset',POSIXct.out=TRUE)$time) %>%              #Sunset time
mutate(Dayfraction=(Sunset-Sunrise)/24) %>%                                                                                           #Fraction of day that is daytime
mutate(`Daytime`=if_else(`Date Time`>Sunrise &`Date Time`<Sunset,1,NA))   %>%                                                         # Is daytime 
mutate(`Nighttime`=if_else(`Date Time`< Sunrise |`Date Time`> Sunset,1,NA)) %>%                                                       # Is Nighttime
mutate(Day=case_when(`Date Time` > as.POSIXct("2026-07-15 06:39:37") & `Date Time` < as.POSIXct("2026-07-16 06:40:06")  ~ NA,    #categorize days by continuous periods of night and daylight rather than by date
                     `Date Time` > as.POSIXct("2026-07-16 06:40:06") & `Date Time` < as.POSIXct("2026-07-17 06:40:35")  ~ "Day 1",
                     `Date Time` > as.POSIXct("2026-07-17 06:40:35") & `Date Time` < as.POSIXct("2026-07-18 06:41:05")  ~ "Day 2",
                     `Date Time` > as.POSIXct("2026-07-18 06:41:05") & `Date Time` < as.POSIXct("2026-07-19 06:41:34")  ~ "Day 3",
                     `Date Time` > as.POSIXct("2026-07-19 06:41:34") & `Date Time` < as.POSIXct("2026-07-20 06:42:04")  ~ "Day 4",
                     `Date Time` > as.POSIXct("2026-07-20 06:42:04") & `Date Time` < as.POSIXct("2026-07-21 06:42:34")  ~ "Day 5",
                     `Date Time` > as.POSIXct("2026-07-21 06:42:34") & `Date Time` < as.POSIXct("2026-07-22 06:43:04")  ~ "Day 6",
                     `Date Time` > as.POSIXct("2026-11-18 06:43:49") & `Date Time` < as.POSIXct("2026-11-19 06:44:34")  ~ NA,
                     `Date Time` > as.POSIXct("2026-11-19 06:44:34") & `Date Time` < as.POSIXct("2026-11-20 06:45:18")  ~ "Day 1",
                     `Date Time` > as.POSIXct("2026-11-20 06:45:18") & `Date Time` < as.POSIXct("2026-11-21 06:46:03")  ~ "Day 2",
                     `Date Time` > as.POSIXct("2026-11-21 06:46:03") & `Date Time` < as.POSIXct("2026-11-22 06:46:48")  ~ "Day 3",
                     `Date Time` > as.POSIXct("2026-11-22 06:46:48") & `Date Time` < as.POSIXct("2026-11-23 06:47:33")  ~ "Day 4",
                     `Date Time` > as.POSIXct("2026-11-23 06:47:33") & `Date Time` < as.POSIXct("2026-11-24 06:48:18")  ~ "Day 5",
                     `Date Time` > as.POSIXct("2026-11-24 06:48:18") & `Date Time` < as.POSIXct("2026-11-25 06:49:03")  ~ "Day 6",
                     `Date Time` > as.POSIXct("2026-11-25 06:49:03") & `Date Time` < as.POSIXct("2026-11-26 06:49:48")  ~ "Day 7",
                     `Date Time` > as.POSIXct("2026-11-26 06:49:48") & `Date Time` < as.POSIXct("2026-11-27 06:50:33")  ~ "Day 8",
                     `Date Time` > as.POSIXct("2026-11-27 06:50:33") & `Date Time` < as.POSIXct("2026-11-28 06:51:18")  ~ "Day 9",
                     `Date Time` > as.POSIXct("2026-11-28 06:51:18") & `Date Time` < as.POSIXct("2026-11-29 06:52:02")  ~ "Day 10",
                     `Date Time` > as.POSIXct("2026-11-29 06:52:02") & `Date Time` < as.POSIXct("2026-11-30 06:52:46")  ~ "Day 11",
                     `Date Time` > as.POSIXct("2026-11-30 06:52:46") & `Date Time` < as.POSIXct("2026-12-01 06:53:31")  ~ "Day 12",
       .default = NA)) %>%
filter(!is.na(Day))                                                      #include complete days only

#Model data
WNDS_Rotenberger <- read.csv("./Data/WNDS Rotenberger.csv",  skip = 34)


# Step 1.) Depth of mixing layer ------------------------------------------
#Calculate from the water column depth of the site
Metabolism_wide <- Metabolism_wide %>% 
mutate(`Water Depth`=0.5) #placeholder use field measurements  


# Step 2.) Calculate 100% Oxygen Saturation  ------------------------------
Metabolism_wide <- Metabolism_wide %>% 
mutate(Salinity= 0.00064*`SPCOND µS/CM`,Kelvin=`TEMP °C`+273.15) %>%  # Is this approximate method of Salinity calculation good enough compared to PSS-78? Test calculation resulted in 0.02 ppt difference.
mutate(`C(ml O2/L)`=(-173.4292+249.6339*(100/Kelvin))+143.3483*log(Kelvin/100)-21.8492*(Kelvin/100)+ Salinity*(-.033096+0.014259*(Kelvin/100)-0.0017*(Kelvin/100)^2)) %>% #Oxygen sat equation correctly matches source Weiss 1970 
mutate(`O2 Sat`=exp(`C(ml O2/L)`)*1.423)    #Compare this to the table version


# Step 3.) Measured DO (mg/L) ------------------------------------------------------


# Step 4.) Calculate the Schmidt number -----------------------------------
Metabolism_wide <- Metabolism_wide %>%
mutate(`Schmidt Number`=1800.6-120.1*(`TEMP °C`)+3.7818*(`TEMP °C`)^2-0.0476*(`TEMP °C`)^3) #Updated Schmidt Equation
# Old equation mutate(`Schmidt Number`=0.0476*(`TEMP °C`)^3+3.7818*(`TEMP °C`)^2-120.1*(`TEMP °C`)+1800.6) #Potential PROBLEM HERE, also an updated Sc euqation exits in Wanninkhoft 2014  


# Step 5.) Calculate Piston Velocity --------------------------------------
#import data
WNDS_Rotenberger <- read.csv("./Data/WNDS Rotenberger.csv",  skip = 34)

#tidy weather data 
WNDS_Rotenberger_tidy <- WNDS_Rotenberger %>%
mutate(`Date Time`=ymd_hms(TIMESTAMP)) %>% 
mutate(Date=as.Date(`Date Time`, tz = "UTC"),Hour=hour(`Date Time`)) %>%
group_by(Date,Hour) %>%
summarise(`Wind 10m`=mean(VALUE,na.rm=T)) %>%    #calculate average hourly wind speed 
mutate(`Date Time`=ISOdatetime(year(Date), month(Date), day(Date), Hour, 30, 0, tz =  "UTC")) %>%
ungroup() %>%  
select(`Date Time`,`Wind 10m`)

#join wind data with metabolism data
Metabolism_wide <- Metabolism_wide %>%
left_join(WNDS_Rotenberger_tidy, by=c("Date Time")) %>%
mutate(`Wind 10m`=`Wind 10m`*0.44704) %>%      #convert mph to meter per sec  
mutate(`Wind 1m`=`Wind 10m`/((1^-0.15)*1.4125))  #calculate wind at 1m (will update with actual measured wind data)


#calculate piston velocity 
Metabolism_wide <- Metabolism_wide %>% 
mutate(k600=(2.07+.215*`Wind 10m`^1.7)/100)  %>%   #calculate k600
mutate(k=k600*(`Schmidt Number`/600)^-.5)         #calculate k


# Step 6.) Calculate oxygen exchange --------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
mutate(`F(g O2 m^-2 h^-1)`=k*(`DO`-`O2 Sat`))  # EQ matches Smith 1985 reference  


# Step 8.) Calculate Hourly NAP -----------------------------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
ungroup() %>%
mutate(`Change in O2`=DO-lag(DO))  %>%
mutate(`NAP Hourly`=`Change in O2`-`F(g O2 m^-2 h^-1)`/1)


# Step 9.) Calculate daytime NAP ------------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
group_by(Deployement, Day,Site,Daytime) %>%
mutate(`NAP Daytime 1`=mean(`NAP Hourly`,na.rm=T)*Daytime) %>%
group_by(Day,Site) %>%
mutate(Deployement,`NAP Daytime 2`=mean(`NAP Daytime 1`,na.rm=T)) %>% #Changed 'NEP Daytime 1' to 'NAP Daytime 1'
mutate(`Daily NAP`=mean(`NAP Daytime 2`,na.rm=T)*mean(as.numeric(Dayfraction),na.rm=T)*24) #Changed 'NEP Daytime 2' to 'NAP Daytime 2'


# Step 10.) Calculate Respiration -----------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
group_by(Deployement,Day,Site,Daytime) %>%
mutate(`R Nighttime 1`=mean(`NAP Hourly`,na.rm=T)*if_else(is.na(Daytime),1,NA)) %>%  # PROBLEM - many negative R values, which isn't physically possible 
group_by(Deployement,Day,Site) %>%
mutate(`R Nighttime 2`=mean(`R Nighttime 1`,na.rm=T)) %>%
mutate(`Daytime R`=mean(`R Nighttime 2`,na.rm=T)*mean(as.numeric(Dayfraction),na.rm=T)*24) %>%
mutate(`Day R`=mean(`R Nighttime 2`,na.rm=T)*24)


# Step 11.) Calculate GPP ----------------------------------------------------------------

Metabolism_wide <- Metabolism_wide %>% 
mutate(GPP=`Daily NAP`+`Daytime R`)  # PROBLEM - many negative GPP values, which isn't physically possible 


# Step 12.) Calculate NAP -------------------------------------------------

Metabolism_wide <- Metabolism_wide %>% 
mutate(NAP=GPP-`Day R`) #




# Step 13.) Convert from cubic meters to square meters --------------------

Metabolism_wide <- Metabolism_wide %>% 
mutate(`NAP sq meter`=NAP*`Water Depth`) # Multiply by water depth to get sq m

# Daily stats -------------------------------------------------------------
Daily_metabolism <- Metabolism_wide %>% 
group_by(Deployement,Treatment,Site,Date) %>%
summarise(n(),NAP=mean(`NAP`,na.rm=T),GPP=mean(`GPP`,na.rm=T),R=mean(`Day R`,na.rm=T),`NAP sq meter`=mean(`NAP sq meter`,na.rm=T))  


write.csv(Metabolism_wide,file="./Data/Metabolism_wide.csv",row.names = F)

# Visualize ---------------------------------------------------------------


#Deployment 1 vs Deployment 2 daily R 
ggplot(Daily_metabolism,aes(Treatment,R,fill=Deployement))+geom_boxplot(color="black")+theme_bw()


#Deployment 1 vs Deployment 2 daily NAP 
ggplot(Daily_metabolism,aes(Treatment,`NAP sq meter`,fill=Deployement))+geom_boxplot(color="black")+theme_bw(base_size = 16)+theme(legend.position = "bottom")+
scale_fill_manual(values = c("#56C0BFFF", "#D5752DFF"))+labs(y = expression(NAP ~ (g~O^2 ~ m^-2 ~d^-1)),fill="Deployment")

ggsave(plot = last_plot(),filename="./Figures/Daily NAP.jpg",width =7, height =8, units = "in")

#Deployment 1 vs Deployment 2 daily GPP 
ggplot(Daily_metabolism,aes(Treatment,GPP,fill=Deployement))+geom_boxplot(color="black")+theme_bw()

#Gas Exchange by site
ggplot(Metabolism_wide,aes(Treatment,`F(g O2 m^-2 h^-1)`,fill=Deployement))+geom_boxplot(color="black")+theme_bw()

#Gas Exchange by hour
ggplot(filter(Metabolism_wide,Site !="Burn C"),aes(Hour,`F(g O2 m^-2 h^-1)`,fill=Treatment,color=Treatment))+geom_point(color="black",shape=21)+theme_bw()+facet_wrap(~Deployement)+geom_smooth()

#DO by hour
ggplot(filter(Metabolism_wide,Site !="Burn C"),aes(Hour,DO,fill=Treatment,color=Treatment))+geom_point(color="black",shape=21)+theme_bw()+facet_wrap(~Deployement)+geom_smooth()


#Times series Dayfraction
ggplot(Metabolism_wide,aes(`Date Time`,`Dayfraction`,color=Treatment,fill=Treatment))+
geom_point(shape=21)+theme_bw()+#geom_smooth(span=.1)+
scale_x_datetime(date_breaks="24 hours",date_labels="%a")


#Time series Gas Exchange by treatment
ggplot(Metabolism_wide,aes(`Date Time`,`F(g O2 m^-2 h^-1)`,color=Treatment,fill=Treatment))+
geom_point(shape=21)+theme_bw()+geom_smooth(span=.1)+
scale_x_datetime(date_breaks="4 hours",date_labels="%I%p")

#Time series DO by site
ggplot(Metabolism_wide,aes(`Date Time`,DO,color=Site,fill=Site))+geom_point()+theme_bw()+facet_wrap(~Deployement,scales = "free_x")

#Time series NAP by site
ggplot(Daily_metabolism,aes(`Date`,NAP,color=Site,fill=Site))+geom_boxplot()+theme_bw()+facet_wrap(~Deployement,scales = "free_x")

#Boxplot daily NEP by treatment
ggplot(Daily_metabolism,aes(Site,NAP,fill=Site))+geom_boxplot(color="black")+theme_bw()+facet_wrap(~Deployement,scales = "free_x") # WHy is this plotting NAP?

#boxplot daily GPP by site
ggplot(Daily_metabolism,aes(Site,GPP,fill=Site))+geom_boxplot(color="black")+theme_bw()+facet_wrap(~Deployement,scales = "free_x")

#boxplot daily GPP by treatment
ggplot(Daily_metabolism,aes(Treatment,GPP,fill=Treatment))+geom_boxplot(color="black")+theme_bw()

# Sensitivity Analysis ------------------------------------------------------

library(sensitivity)

# 1. Parameters and bounds

class(Metabolism_wide)
param_names <-c("O2 Sat","Schmidt number","k600","k","F(g O2 m^-2 h^-1)","dayfraction")

# Min value, value-based padded (-20% min)* for each parameter
    # *Dayfraction upper-lower determined by longest and shortest day (summer-winter solstice, sunrise-sunset) per year based on GAISMA.com data for West Palm Beach
# Order: (O2 sat, Schmidt number, k600, k, F(g O2 m^-2 h^-1), dayfraction)
lower_bounds <- c(5.164656,32.64178,0.01656968,0.02081785,-1.259736,0.4256944)

# Max value value-baased padded (+ 20%)* for each parameter
    # *Dayfraction upper-lower determined by longest and shortest day (summer-winter solstice, sunrise-sunset) per year based on GAISMA.com data for West Palm Beach
# Order: (O2 sat, Schmidt number, k600, k, F(g O2 m^-2 h^-1), dayfraction)
upper_bounds <- c(9.855409,505.1983,0.08281614,0.2254846, 0.83934,0.5805555)

Kelvin <- mean(Metabolism_wide$`Kelvin`,na.rm=T)
Salinity <- 0.00064*629.3962
`C(ml O2/L)` <- (-173.4292+249.6339*(100/Kelvin))+143.3483*log(Kelvin/100)-21.8492*(Kelvin/100)+ Salinity*(-.033096+0.014259*(Kelvin/100)-0.0017*(Kelvin/100)^2)

# 2. Model function, returns NEP per row 
metab_model <- function(x) {
  # Environmental constants for NAP model for reproducibility 
  `Wind 10m` <- mean(Metabolism_wide$`Wind 10m`,na.rm=T)
  `Wind 1m` <- mean(Metabolism_wide$`Wind 1m`,na.rm=T)
  `Meaured_Wind` <- c((seq(.1,10,.1)), height=c(seq(.5,10,1)))
   DO <- mean(Metabolism_wide$`DO`,na.rm=T)
  `Water Depth` <- 0.05
   Kelvin <- mean(Metabolism_wide$`Kelvin`,na.rm=T)
  `TEMP °C` <- mean(Metabolism_wide$`TEMP °C`,na.rm=T)
   Salinity <- 0.00064*629.3962
  `SPCOND µS/CM` <- mean(Metabolism_wide$`SPCOND µS/CM`,na.rm=T)
  `C(ml O2/L)` <- 1.67046998696524
  
  apply(x, 1, function(row),{
    names(row) <- c("O2 Sat","Schmidt number","k600","k","F(g O2 m^-2 h^-1)","dayfraction")
    with(as.list(row),{
        
        mutate(`O2 Sat`=exp(`C(ml O2/L)`)*1.423) 
    })
  })
}

# Equation functions ----------------------------------

# O2 saturation
o2sat_weiss70 <- function(T_C){
  `SPCOND µS/CM` <- mean(Metabolism_wide$`SPCOND µS/CM`,na.rm=T)
  Salinity <- 0.00064*`SPCOND µS/CM`
  Kelvin <- T_C+273.15
  `C(ml O2/L)`=(-173.4292+249.6339*(100/Kelvin))+143.3483*log(Kelvin/100)-21.8492*(Kelvin/100)+ Salinity*(-.033096+0.014259*(Kelvin/100)-0.0017*(Kelvin/100)^2)
  `O2 Sat`= exp(`C(ml O2/L)`)*1.423
  `O2 Sat`
}

# Schmidt number Sc(Kelvin)
Schmidt_number <- function(T_C){
  1800.6-120.1*(`TEMP °C`)+3.7818*(`TEMP °C`)^2-0.0476*(`TEMP °C`)^3
}

# k from k600 and Sc
k_from_k600 <- function(k600_mph, Sc){
  k600_mph * (Sc/600)^(-0.5)
}

# U10 -> k600 (Cole & Caraco 1998 Eq. 7), with U10_eff = U10 * a (Eq. 6)
k600_from_U10 <- function(U10, a = 1) {
  U10_eff <- U10 * a
  (2.07 + 0.215 * (U10_eff ^ 1.7)) / 100  # m h^-1
}


# ---------- 8 parameter model: returns daily NEP (g O2 m^-3 d^-1) ----------------------------------------
# Parameters per row (in order): O2sat_factor, U10, a, k600_mph, RdayRnight, zmix_m, T_C, Dayfraction

DO_average <- Metabolism_wide %>%
  mutate(Sunset_num = hour(Sunset) + (minute(Sunset) / 60) + (second(Sunset) / 3600)) %>%
  mutate(Sunrise_num = hour(Sunrise) + (minute(Sunrise) / 60) + (second(Sunrise) / 3600)) %>%
  mutate(Time = hour(`Date Time`) + (minute(`Date Time`) / 60) + (second(`Date Time`) / 3600)) %>%
  mutate(Day=if_else(Time<=Sunset_num & Time>Sunrise_num, "Day", "Night")) %>%
  group_by(Day) %>% # Can expand to include treatment (and/or additional factors) for more detailed analysis in the future 
  summarise(n(),DO_AVG=mean(DO,na.rm=T))

GPP_hr_pos <- Metabolism_wide[Metabolism_wide$GPP >0,]
GPP_hr_avg <- mean(GPP_hr_pos$GPP, na.rm=T)
print(GPP_hr_avg)

metab_model_base6 <- function(x) {
  # Constants
  O2_meas_day <- 2.368119 # Average DO for day across all treatments
  O2_meas_night <- 1.814697 # Average DO for night across all treatments 
  GPP_hr_base <- -5.60771 # Average of positive GPP values 
  R_night_hr_base <- #PROBLEM - all night respiration values are negative 
    
    
    apply(x,1,function(row)){
      names(row)<-
        c("O2sat_factor","k600_mph","RdayRnight","Zmix_m","T_C","Dayfraction")
      with(as.list(row),{
        # O2 saturation and Schmidt number
        `O2 Sat` <- o2sat_weiss70(T_C) * O2sat_factor # Eq. 2 (+ factor)
        Sc <- Schmidt_number(T_C) # Eq. 5
        
        #  via Sc (Eq. 8)
        k_mph <- k_from_k600(k600_mph, Sc)
        
        # Time parition
        day_h <- 24 * Dayfraction
        night_h <- 24 * (1 - Dayfraction)
        
        # Respiration hours
        R_day_hr <- R_night_hr_base * RdayRnight
        
        # Atmosphere flux totals (Eq. 9), volumetric via Zmix
        F_day_gm2 <- k_mph * (O2_meas_day - `O2 Sat`) * days_h
        F_night_gm2 <- k_mph * (O2_meas_night - `O2 Sat`) * night_h
        F_vol_total <- (F_day_gm2 + F_night_gm2) / Zmix_m # g O2 m^-3 d^-1 
        
        # Biology totals
        NEP_day_vol <- day_h * (GPP_hr_base - R_day_hr)
        NEP_night_vol <- night_h * (-R_night_hr_base)
        
        # Net ecosystem production 
        NEP_total <- NEP_day_vol + NEP_night_vol - F_vol_total
        return(NEP_total)
      })
    }
}

# Factor names (8 parameter model)
factors <- c("O2sat_factor","U10", "a","RdayRnight","Zmix_m","T_C","Dayfraction")


# Lower bound testing constraints
lower_bounds <- c(0.90, 0.0, 1.0, 1, 0.1, 22.351, 0.4256944)
# O2 = -10% based on error/uncertainty in saturation/calibration
# U10 = zero wind
# alpha = height 10 m
# RdayRnight = equal ratio between respiration during the day and night
# zmix = minmum amount of water needed for flow in STAs
# T_C = -10% min temperature (24.851) in Metabolsim_wide 
# Dayfraction = calculated from shortest day (winter solstice, sunrise-sunset) per year based on GAISMA.com data for West Palm Beach

# Upper bound testing constraints
upper_bounds <- c(1.10, 10, 1.995, 2, 0.72, 43.01, 0.5805555)
# O2 = +10% based on error/uncertainty in saturation/calibration
# U10 = wind speed of 10 m which is + 60% max 10M wind speed in Metabolism_wide
# alpha = height of 0.1 m 
# RdayRnight = respiration during the day is double respiraiton during the night 
# zmix = +20% of max DCS (60cm) observed (10/21/2026) during ground truthing of STA 3/4 fire plots
# T_C = +10% max temperature (39.10425) in Metabolism_wide
# Dayfraction = calculated from longest day (summer-winter solstice, sunrise-sunset) per year based on GAISMA.com data for West Palm Beach


# Morris deisgn:
set.seed(42)
design <- list(type = "oat", levels = 8, grid.jump = 4)
r <- 10 # trajectories 

sa_base6 <- morris(
  model = metab_model_base6,
  factors = factors,
  r = r,
  design = design, 
  binf = lower_bounds,
  bsup = upper_bounds,
  scale = TRUE
)

# Elementary effects (r x p)
dim(sa_base6$ee) # expectation is 10 x 6

# Morris statistics
mu <- apply(sa_base6$ee, 2, mean)
mu_star <- apply(sa_base6$ee, 2, function(x) mean(abs(x)))
sigma <- apply(sa_base6$ee, 2, sd)

round(rbind(mu = mu, mu_star = mu_star, sigma = sigma), 3)

plot(sa_base6)
barplot(mu_star, las = 2, main = expression(mu*~"(importance)"))
barplot(sigma, las = 2, main = expression(sigma~"(nonlinearity/interactions)"))

# Wetland metabolism in function form --------------------------------------


#create function to calculate GPP,R,NAP
Wetland_metabolism <- function(Sonde_DF,Weather_DF,Mixing_Depth,Wind_factor) {
  
  Weather_DF_tidy <- Weather_DF %>%
  mutate(`Date Time`=ymd_hms(TIMESTAMP)) %>% 
  mutate(Date=as.Date(`Date Time`, tz = "UTC"),Hour=hour(`Date Time`)) %>%
  group_by(Date,Hour) %>%
  summarise(`Wind 10m`=mean(VALUE,na.rm=T)) %>%    #calculate average hourly wind speed 
  mutate(`Date Time`=ISOdatetime(year(Date), month(Date), day(Date), Hour, 30, 0, tz =  "UTC")) %>%
  ungroup() %>%  
  select(`Date Time`,`Wind 10m`)
  
  
  
  
  #join wind data with metabolism data
  DF1 <- Sonde_DF %>% 
    mutate(`Water Depth`=0.5) %>%
    mutate(Salinity= 0.00064*`SPCOND µS/CM`,Kelvin=`TEMP °C`+273.15) %>%  # Is this approximate method of Salinity calculation good enough compared to PSS-78? Test calculation resulted in 0.02 ppt difference.
    mutate(`C(ml O2/L)`=(-173.4292+249.6339*(100/Kelvin))+143.3483*log(Kelvin/100)-21.8492*(Kelvin/100)+ Salinity*(-.033096+0.014259*(Kelvin/100)-0.0017*(Kelvin/100)^2)) %>% #Oxygen sat equation correctly matches source Weiss 1970 
    mutate(`O2 Sat`=exp(`C(ml O2/L)`)*1.423) %>%
    mutate(`Schmidt Number`=1800.6-120.1*(`TEMP °C`)+3.7818*(`TEMP °C`)^2-0.0476*(`TEMP °C`)^3) %>%
    left_join(Weather_DF_tidy, by=c("Date","Date Time")) %>%
    mutate(`Wind 10m`=`Wind 10m`*0.44704*Wind_factor) %>%                                                                                                                                 #convert mph to meter per sec  
    mutate(`Wind 1m`=`Wind 10m`/((1^-0.15)*1.4125)) %>%                                                                                                                       #calculate wind at 1m (will update with actual measured wind data)
    mutate(k600=(2.07+.215*`Wind 10m`^1.7)/100)  %>%                                                                                                                          #calculate k600
    mutate(k=k600*(`Schmidt Number`/600)^-.5)  %>%                                                                                                                            #calculate piston velocity
    mutate(`F(g O2 m^-2 h^-1)`=k*(`O2 Sat`-`DO`))  %>%                                                                                                                        #Gas Flux EQ matches Smith 1985 reference  
    ungroup() %>%
    mutate(`Change in O2`=DO-lag(DO))  %>%                                                                                                                                    #calculate change in O2
    mutate(`Change in O2 (Lag DO -DO)`=lag(DO)-DO)  %>% 
    mutate(`NAP Hourly`=`Change in O2`-`F(g O2 m^-2 h^-1)`/`Mixing_Depth`) %>%                                                                                                             #O2 change minus gas exchange/mixing depth
    group_by(Day,Site,Daytime) %>%
    mutate(`NAP Daytime 1`=mean(`NAP Hourly`,na.rm=T)*Daytime) %>%
    group_by(Day,Site) %>%
    mutate(`mean Daily change in O2`=mean(`Change in O2`,na.rm=T))  %>%                     #check daily average change in 02
    mutate(`NAP Daytime 2`=mean(`NAP Daytime 1`,na.rm=T)) %>% #Changed 'NEP Daytime 1' to 'NAP Daytime 1'
    mutate(`NAP Daytime`=mean(`NAP Daytime 2`,na.rm=T)*mean(as.numeric(Dayfraction),na.rm=T)*24) %>% #Changed 'NEP Daytime 2' to 'NAP Daytime 2'
    group_by(Day,Site,Nighttime) %>%
    mutate(`R Nighttime 1`=mean(`NAP Hourly`,na.rm=T)*Nighttime) %>%  # PROBLEM - many negative R values, which isn't physically possible 
    group_by(Day,Site) %>%
    mutate(`R Nighttime 2`=mean(`R Nighttime 1`,na.rm=T)) %>%
    mutate(`R Daytime`=mean(`R Nighttime 2`,na.rm=T)*mean(as.numeric(Dayfraction),na.rm=T)*24) %>%
    mutate(`R Day`=mean(`R Nighttime 2`,na.rm=T)*24) %>%
    mutate(GPP=`NAP Daytime`+`R Daytime`) %>% # PROBLEM - many negative GPP values, which isn't physically possible 
    mutate(NAP=GPP-`R Day`) %>%#Is this supposed to be NEP? not NAP
    mutate(`GPP/R Ratio`=GPP/`R Day`)
}  

Metabolism_mixing_depths   <-   bind_rows(mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,.25,1),`Mixing Depth`="0.25m"),
                                          mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,.5,1),`Mixing Depth`="0.5m"),
                                          mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,1,1),`Mixing Depth`="1m"),
                                          mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,2,1),`Mixing Depth`="2m"))

Metabolism_wind_factor  <-   bind_rows(mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,.25,.5),`Mixing Depth`="1",`Wind Factor`="0.5x"),
                                       mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,.5,1),`Mixing Depth`="1",`Wind Factor`="1x"),
                                       mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,1,2),`Mixing Depth`="1",`Wind Factor`="2x"),
                                       mutate(Wetland_metabolism(Metabolism_wide,WNDS_Rotenberger,2,4),`Mixing Depth`="1",`Wind Factor`="4x"))


# Visualize Different Mixing Depths using wetland metabolism function-----------------------------------------------
Date_lines <- as.POSIXct(c("2026-07-16 00:00:00", "2026-07-17 00:00:00", "2026-07-18 00:00:00","2026-07-19 00:00:00","2026-07-20 00:00:00","2026-07-21 00:00:00","2026-07-22 00:00:00"))

#Gas exchange
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`F(g O2 m^-2 h^-1)` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#change in O2
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`Change in O2` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#NAP hourly with DO time series with start and end of each day marked
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`NAP Hourly` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#NAP daytime with DO time series with start and end of each day marked
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`NAP Daytime` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#Respiration daytime
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`R Daytime` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#Respiration average per day
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`R Day` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#GPP 
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`GPP` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#GPP to R ratio 
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`GPP/R Ratio` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+coord_cartesian(ylim=c(-5,5))+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")


#NAP
ggplot(Metabolism_mixing_depths,aes(`Date Time`,`NAP` ,fill=`Mixing Depth`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

Metabolism_mixing_depths_Summary_Stats <- Metabolism_mixing_depths %>% group_by(Site,`Mixing Depth`) %>% 
  summarise(`Records`=sum(!is.na(`NAP`)),`Days`=`Records`/24, `Gas Exchange`=mean(`F(g O2 m^-2 h^-1)`,na.rm=T),`Hourly NAP`=mean(`NAP Hourly`,na.rm=T),
            `NAP Daytime`=mean(`NAP Daytime`,na.rm=T),`R daytime`=mean(`R Daytime`,na.rm=T),`R day`=mean(`R Day`,na.rm=T),`GPP`=mean(`GPP`,na.rm=T),`NAP`=mean(`NAP`,na.rm=T))

Metabolism_mixing_depths_Summary_Stats_Long <- Metabolism_mixing_depths_Summary_Stats %>% pivot_longer(names_to = "Parameter",values_to = "Value",5:11)

ggplot(Metabolism_mixing_depths_Summary_Stats_Wide,aes(" ",Value ,fill=`Parameter`))+facet_grid(`Mixing Depth`~Site)+geom_point(shape=21,size=4)+theme_bw()+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)


# Visualize different wind factors using wetland metabolism function----------------------------------------

#Gas exchange
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`F(g O2 m^-2 h^-1)` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")



#NAP with DO time series with start and end of each day marked
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`NAP Hourly` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#NAP Day
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`NAP` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")


#GPP 
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`GPP` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#GPP to R ratio 
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`GPP/R Ratio` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  geom_point(shape=21,color="black")+theme_bw()+coord_cartesian(ylim=c(-5,5))+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")

#Respiration
ggplot(Metabolism_wind_factor ,aes(`Date Time`,`Day R` ,fill=`Wind Factor`))+facet_wrap(~Site,nrow=4)+
  #geom_point(aes(`Date Time`,`NAP Daytime 1` ,fill=`Mixing Depth`),shape=22)+
  geom_point(shape=21,color="black")+theme_bw()+
  #geom_vline(xintercept = Date_lines, color = "black", linetype = "dashed", linewidth = .5)+
  geom_vline(aes(xintercept = as.POSIXct(Sunrise)), color = "green", linetype = "dashed", linewidth = .75)+
  geom_vline(aes(xintercept = as.POSIXct(Sunset)), color = "orange", linetype = "dashed", linewidth = .75)+
  geom_hline(yintercept = 0, color = "black", linewidth = .75)+
  geom_line(aes(`Date Time`,DO,color=Site))+
  scale_x_datetime(date_breaks="24 hours",date_labels="%a")







