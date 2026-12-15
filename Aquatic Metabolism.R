# Calculate aquatic metabolism based on Staehr et al. 2010 method

library(tidyverse)
library(readr)
library(lubridate)
library(scales)
library(paletteer)
library(suntools)
library(dplyr)

# Import data -------------------------------------------------------------
Sonde_Long_Tidy <- read.csv("/Users/joshuaraia/Downloads/CattailWindProject/data/sonde_long_tidy.csv") 
head(Sonde_Long_Tidy)

# Tidy to metabolism friendly format --------------------------------------

Metabolism_wide <- Sonde_Long_Tidy %>%
filter(is.na(Flag)) %>% #remove flagged data
pivot_wider(names_from = "Parameter",values_from = "Value")  %>%
group_by(Treatment,Site,Date, Hour ) %>%
summarise(`DO`=mean(`ODO MG/L`,na.rm=T),`pH`=mean(`PH`,na.rm=T),`TEMP °C`=mean(`TEMP °C`,na.rm=T),`SPCOND µS/CM`=mean(`SPCOND µS/CM`,na.rm=T)) %>%
mutate(`Date Time`=ISOdatetime(year(Date), month(Date), day(Date), Hour, 30, 0, tz = ""),Date=as.Date(Date, tz = "America/New_York"))
head(Metabolism_wide)

# Step 1.) Depth of mixing layer ------------------------------------------
#Calculate from the water column depth of the site
Metabolism_wide <- Metabolism_wide %>% 
mutate(`Water Depth`=0.5) #placeholder use field measurements  
head(Metabolism_wide)

# Step 2.) Calculate 100% Oxygen Saturation  ------------------------------
Metabolism_wide <- Metabolism_wide %>% 
mutate(Salinity= 0.00064*`SPCOND µS/CM`,Kelvin=`TEMP °C`+273.15) %>%  # Is this approximate method of Salinity calculation good enough compared to PSS-78? Test calculation resulted in 0.02 ppt difference.
mutate(`C(ml O2/L)`=(-173.4292+249.6339*(100/Kelvin))+143.3483*log(Kelvin/100)-21.8492*(Kelvin/100)+ Salinity*(-.033096+0.014259*(Kelvin/100)-0.0017*(Kelvin/100)^2)) %>% #Oxygen sat equation correctly matches source Weiss 1970 
mutate(`O2 Sat`=exp(`C(ml O2/L)`)*1.423)    #Compare this to the table version
head(Metabolism_wide)

# Step 3.) Measured DO (mg/L) ------------------------------------------------------


# Step 4.) Calculate the Schmidt number -----------------------------------
Metabolism_wide <- Metabolism_wide %>%
mutate(`Schmidt Number`=1800.6-120.1*(`TEMP °C`)+3.7818*(`TEMP °C`)^2-0.0476*(`TEMP °C`)^3) #Updated Schmidt Equation
# Old equation mutate(`Schmidt Number`=0.0476*(`TEMP °C`)^3+3.7818*(`TEMP °C`)^2-120.1*(`TEMP °C`)+1800.6) #Potential PROBLEM HERE, also an updated Sc euqation exits in Wanninkhoft 2014  


# Step 5.) Calculate Piston Velocity --------------------------------------
#import data
WNDS_Rotenberger <- read.csv("/Users/joshuaraia/Downloads/CattailWindProject/data/WNDS_Rotenberger.csv",  skip = 34)

#tidy weather data 
WNDS_Rotenberger_tidy <- WNDS_Rotenberger %>%
mutate(`Date Time`=ymd_hms(TIMESTAMP)) %>% 
filter(`Date Time`>"2026-07-14 14:15:00",`Date Time`<"2026-07-23 14:15:00") %>%
mutate(Date=as.Date(`Date Time`, tz = "GMT"),Hour=hour(`Date Time`)) %>%
group_by(Date,Hour) %>%
summarise(`Wind 10m`=mean(VALUE,na.rm=T)) %>%    #calculate average hourly wind speed 
mutate(`Date Time`=ISOdatetime(year(Date), month(Date), day(Date), Hour, 30, 0, tz =  "America/New_York")) %>%
select(`Date Time`,`Wind 10m`)

#join wind data with metabolism data
Metabolism_wide <- Metabolism_wide %>%
left_join(WNDS_Rotenberger_tidy, by=c("Date","Date Time")) %>%
mutate(`Wind 10m`=`Wind 10m`*0.44704) %>%      #convert mph to meter per sec  
mutate(`Wind 1m`=`Wind 10m`/((1^-0.15)*1.4125))  #calculate wind at 1m (will update with actual measured wind data)
glimpse(Metabolism_wide)

#calculate piston velocity 
Metabolism_wide <- Metabolism_wide %>% 
mutate(k600=(2.07+.215*`Wind 10m`^1.7)/100)  %>%   #calculate k600
mutate(k=k600*(`Schmidt Number`/600)^-.5)         #calculate k

wind_test <-data.frame(`Measured_Wind` = c(seq(.1,10,.1)), height=c(seq(.5,10,1))) %>%
rowwise() %>%   
mutate(alpha=1.4125*height^-.15) %>%                        # Piston velocity EQ matches source reference 
mutate(`Calculated wind at 10m`=`Measured_Wind`*alpha) %>%
mutate(`k600 (cm/h)`=(2.07+.215*`Calculated wind at 10m`^1.7))
  
ggplot(filter(wind_test,height==0.5),aes(`Measured_Wind`,`Calculated wind at 10m`,color=as.factor(height)))+geom_line()+theme_bw()+labs(color="height")
ggplot(wind_test,aes(`Measured_Wind`,`k600 (cm/h)`,color=as.factor(height)))+geom_point()+geom_line()+theme_bw()


# Step 6.) Calculate oxygen exchange --------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
mutate(`F(g O2 m^-2 h^-1)`=k*(`O2 Sat`-`DO`))  # EQ matches Smith 1985 reference
colnames(Metabolism_wide)

# Step 7.) Determine Daytime Fraction -----------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
mutate(Sunrise=sunriset(matrix(c(-80.6784,26.3752 ), nrow = 1),`Date Time`,direction='sunrise',POSIXct.out=TRUE)$time) %>%
mutate(Sunset=sunriset(matrix(c(-80.6784,26.3752 ), nrow = 1),`Date Time`,direction='sunset',POSIXct.out=TRUE)$time) %>%
mutate(Dayfraction=(Sunset-Sunrise)/24) %>%
mutate(`Daylight`=if_else(`Date Time`>Sunrise &`Date Time`<Sunset,1,NA))  #What is the purpose of "Daylight Column"? Values are either 1 or empty. 
colnames(Metabolism_wide)


# Step 8.) Calculate Hourly NAP -----------------------------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
ungroup() %>%
mutate(`Change in O2`=DO-lag(DO))  %>%
mutate(`NAP Hourly`=`Change in O2`-`F(g O2 m^-2 h^-1)`/.5)
colnames(Metabolism_wide)
glimpse(Metabolism_wide)

# Step 9.) Calculate daytime NAP ------------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
group_by(Date,Site,Daylight) %>%
mutate(`NAP Daytime 1`=mean(`NAP Hourly`,na.rm=T)*Daylight) %>%
group_by(Date,Site) %>%
mutate(`NAP Daytime 2`=mean(`NAP Daytime 1`,na.rm=T)) %>% #Changed 'NEP Daytime 1' to 'NAP Daytime 1'
mutate(`Daily NAP`=mean(`NAP Daytime 2`,na.rm=T)*mean(as.numeric(Dayfraction),na.rm=T)*24) #Changed 'NEP Daytime 2' to 'NAP Daytime 2'

# Step 10.) Calculate Respiration -----------------------------------------
Metabolism_wide <- Metabolism_wide %>% 
group_by(Date,Site,Daylight) %>%
mutate(`R Nighttime 1`=mean(`NAP Hourly`,na.rm=T)*if_else(is.na(Daylight),1,NA)) %>%  # PROBLEM - many negative R values, which isn't physically possible 
group_by(Date,Site) %>%
mutate(`R Nighttime 2`=mean(`R Nighttime 1`,na.rm=T)) %>%
mutate(`Daytime R`=mean(`R Nighttime 2`,na.rm=T)*mean(1-as.numeric(Dayfraction),na.rm=T)*24) %>%
mutate(`Day R`=mean(`R Nighttime 2`,na.rm=T)*24)

# Step 11.) Calculate GPP ----------------------------------------------------------------

Metabolism_wide <- Metabolism_wide %>% 
mutate(GPP=`Daily NAP`+`Daytime R`)  # PROBLEM - many negative GPP vaues, which isn't physically possible 



# Step 12.) Calculate NEP -------------------------------------------------

Metabolism_wide <- Metabolism_wide %>% 
mutate(NAP=GPP-`Day R`) #Is this supposed to be NEP? not NAP



# Daily stats -------------------------------------------------------------
Daily_metabolism <- Metabolism_wide %>% 
group_by(Treatment,Site,Date) %>%
filter(Date >"2026-07-15",Date<"2026-07-22")  %>%
summarise(n(),NAP=mean(`NAP`,na.rm=T),GPP=mean(`GPP`,na.rm=T))  
colnames(Metabolism_wide)
Metabolism_wide

# Visualize ---------------------------------------------------------------

#Times series Dayfraction
ggplot(Metabolism_wide,aes(`Date Time`,`Dayfraction`,color=Treatment,fill=Treatment))+
  geom_point(shape=21)+theme_bw()+geom_smooth(span=.1)+
  scale_x_datetime(date_breaks="24 hours",date_labels="%I%p")

#Time series Gas Exchange by site
ggplot(Metabolism_wide,aes(`Date Time`,`F(g O2 m^-2 h^-1)`,color=Site,fill=Site))+geom_point(shape=21)+theme_bw()

#Time series Gas Exchange by treatment
ggplot(Metabolism_wide,aes(`Date Time`,`F(g O2 m^-2 h^-1)`,color=Treatment,fill=Treatment))+
geom_point(shape=21)+theme_bw()+geom_smooth(span=.1)+
scale_x_datetime(date_breaks="4 hours",date_labels="%I%p")

#Time series Hourly NAP by treatment
ggplot(Metabolism_wide,aes(`Date Time`,`NAP Hourly`,color=Treatment,fill=Treatment))+
geom_ribbon(aes(`Date Time`,ymax=Daylight*5,ymin = Daylight*-4),color="grey80",fill="grey80",na.rm=T)+geom_point(shape=21)+theme_bw()+geom_smooth(span=.1)+
scale_x_datetime(date_breaks="4 hours",date_labels="%I%p")+coord_cartesian(y=c(-4,5))

#Time series NAP by site
ggplot(Daily_metabolism,aes(`Date`,NAP,color=Site,fill=Site))+geom_point(shape=21)+theme_bw()

#Boxplot daily NEP by treatment
ggplot(Daily_metabolism,aes(Site,NAP,fill=Site))+geom_boxplot(color="black")+theme_bw() # WHy is this plotting NAP?

#boxplot daily GPP by treatment
ggplot(Daily_metabolism,aes(Site,GPP,fill=Site))+geom_boxplot(color="black")+theme_bw()

# Sensitivity Analysis ------------------------------------------------------

library(sensitivity)

# Equation functions -------------------------------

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
  1800.6-120.1*(Metabolism_wide$`TEMP °C`)+3.7818*(Metabolism_wide$`TEMP °C`)^2-0.0476*(Metabolism_wide$`TEMP °C`)^3
}

# k from k600 and Sc
k_from_k600 <- function(k600_mph, Sc){
  Metabolism_wide$k600 * (Sc/600)^(-0.5)
}

# U10 -> k600 (Cole & Caraco 1998 Eq. 7), with U10_eff = U10 * a (Eq. 6)
k600_from_U10eff <- function(U10, a = 1) {
  U10_eff <- U10 * a
  (2.07 + 0.215 * (U10_eff ^ 1.7)) / 100  # m h^-1
}


# 7 parameter model: returns daily NEP (g O2 m^-3 d^-1) ------------
# Parameters per row (in order): O2sat_factor, U10, a, RdayRnight, zmix_m, T_C, Dayfraction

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

mean(Metabolism_wide$`R Nighttime 2`, na.rm = T)

metab_model_7 <- function(X) {
  # Constants
  O2_meas_day <- 2.368119 # Mean DO for day across all treatments
  O2_meas_night <- 1.814697 # Mean DO for night across all treatments 
  GPP_hr_base <- 5.60771 # Mean of positive GPP values, PROBLEM - almost all GPP values are negative which is theoretically impossible 
  R_night_hr_base <- -0.6461171 # Mean `R Nighttime 2`, PROBLEM - all night respiration values are negative 
 
  apply(X,1,function(row){
      names(row)<-
        c("O2sat_factor","U10","a","RdayRnight","Zmix_m","T_C","Dayfraction")
      with(as.list(row),{
        # O2 saturation and Schmidt number
        `O2 Sat` <- o2sat_weiss70(T_C) * O2sat_factor # Eq. 2 (+ factor)
        Sc <- Schmidt_number(T_C) # Eq. 5
        
        # Eq. 7 + eq. 6 
        k600_mph <- k600_from_U10eff(U10, a)
        
        #  via Sc (Eq. 8)
        k_mph <- k_from_k600(k600_mph, Sc)
        
        # Time parition
        day_h <- 24 * Dayfraction
        night_h <- 24 * (1 - Dayfraction)
        
        # Respiration hours
        R_day_hr <- R_night_hr_base * RdayRnight
        
        # Atmosphere flux totals (Eq. 9), volumetric via Zmix
        F_day_gm2 <- k_mph * (O2_meas_day - `O2 Sat`) * day_h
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
  )
}


# Factor names (7 parameter model)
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

max(Metabolism_wide$`Wind 10m`, na.rm = TRUE)
# Result = 6.238 

# Morris design:
set.seed(42)
design <- list(type = "oat", levels = 8, grid.jump = 4)
r <- 50 # trajectories 

sa_7parameter <- morris(
  model = metab_model_7,
  factors = factors,
  r = r,
  design = design, 
  binf = lower_bounds,
  bsup = upper_bounds,
  scale = TRUE
)

# Elementary effects (r x p)
dim(sa_7parameter$ee) # expectation is 50 x 7 x 400 

# Morris statistics
mu <- apply(sa_7parameter$ee, 2, function(X) mean(X, na.rm=TRUE))
mu_star <- apply(sa_7parameter$ee, 2, function(X) mean(abs(X), na.rm=TRUE))
sigma <- apply(sa_7parameter$ee, 2, function(X) sd(X, na.rm = TRUE))

round(rbind(mu = mu, mu_star = mu_star, sigma = sigma), 3)

par(mar = c(4,4,4,2))
plot(sa_7parameter, 
     xlim = c(1,4.5), 
     ylim = c(1.5,6),
     main = "Morris Analysis: Sigma vs Mu-star")
par(mar = c(9,4,4,2))
barplot(mu_star, las = 2,
  col = c("#fbb4ae","#b3cde3","#ccebc5","#decbe4","#fed9a6","#ffffcc","#e5d8bd"), 
  ylim = c(0,5))
title(main = "Morris Metabolism Rankings",font.lab = 2, cex.lab = 1.5)
title(ylab ="Mu-star", font.lab = 2, cex.lab = 1.2)
title(xlab = "Aquatic Metabolism Parameters", line = 7, font.lab = 2, cex.lab = 1.2)
barplot(sigma, las = 2, 
        main = expression(sigma~"(nonlinearity/interactions)"),
        ylim = c(0,8),
        ylab = "sigma",
        col = c("#fbb4ae","#b3cde3","#ccebc5","#decbe4","#fed9a6","#ffffcc","#e5d8bd"))
title(xlab = "Aquatic Metabolism Parameters", line = 7, cex.lab = 1.2)

# 6 Parameter model - Wind Uncertainty -----------------------------
# returns daily NEP (g O2 m^-3 d^-1)
# parameters: 
# - Hours of Daylight in a 24 hr Period
# - O2 Saturation Estimation Inaccuracy
# - Ratio of Respiration Rate During Day vs.Night
# - Temperaure (C) 
# - Uncertainty in Wind Speed measured at 10m (m/s)
# - Water Mixing Depth (m)
morris_with_labels 

# Since wind was already measured at 10m at Rottenberger the alpha terms appears to be unnecessary 

k600_from_U10 <- function(U10) {
  (2.07 + 0.215 * (U10 ^ 1.7)) / 100  # m h^-1
}

metab_model_6 <- function(X) {
  # Constants
  O2_meas_day <- 2.368119 # Mean DO for day across all treatments
  O2_meas_night <- 1.814697 # Mean DO for night across all treatments 
  GPP_hr_base <- 5.60771 # Mean of positive GPP values, PROBLEM - almost all GPP values are negative which is theoretically impossible 
  R_night_hr_base <- -0.6461171 # Mean `R Nighttime 2`, PROBLEM - all night respiration values are negative 
  
  apply(X,1,function(row){
    names(row)<-
      c("O2sat_factor","U10","RdayRnight","Zmix_m","T_C","Dayfraction")
    with(as.list(row),{
      # O2 saturation and Schmidt number
      `O2 Sat` <- o2sat_weiss70(T_C) * O2sat_factor # Eq. 2 (+ factor)
      Sc <- Schmidt_number(T_C) # Eq. 5
      
      # Eq. 7 + eq. 6 
      k600_mph <- k600_from_U10(U10)
      
      #  via Sc (Eq. 8)
      k_mph <- k_from_k600(k600_mph, Sc)
      
      # Time parition
      day_h <- 24 * Dayfraction
      night_h <- 24 * (1 - Dayfraction)
      
      # Respiration hours
      R_day_hr <- R_night_hr_base * RdayRnight
      
      # Atmosphere flux totals (Eq. 9), volumetric via Zmix
      F_day_gm2 <- k_mph * (O2_meas_day - `O2 Sat`) * day_h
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
  )
}

# Factor names (6 parameter model)
factors_6 <- c("O2sat_factor","U10","RdayRnight","Zmix_m","T_C","Dayfraction")

# Lower bound testing constraints
lower_bounds_6 <- c(0.90, 0.0, 1, 0.1, 22.351, 0.4256944)

# Upper bound testing constraints
upper_bounds_6 <- c(1.10, 10, 2, 0.72, 43.01, 0.5805555)

# Morris design:
install.packages("pracma")
library(pracma)
set.seed(42)
design <- list(type = "oat", levels = 8, grid.jump = 4)
r <- 150 # trajectories 

sa_6parameter <- morris(
  model = metab_model_6,
  factors = factors_6,
  r = c(r,1000),
  design = design, 
  binf = lower_bounds_6,
  bsup = upper_bounds_6,
  scale = TRUE
)

dim(sa_6parameter$ee) 

mu_6 <- apply(sa_6parameter$ee, 2, function(X) mean(X, na.rm=TRUE))
mu_star_6 <- apply(sa_6parameter$ee, 2, function(X) mean(abs(X), na.rm=TRUE))
sigma_6 <- apply(sa_6parameter$ee, 2, function(X) sd(X, na.rm = TRUE))

round(rbind(mu = mu_6, mu_star = mu_star_6, sigma = sigma_6), 3)

# NEW AI GENERATED CODE TRYING TO FIND CONVERGENCE -----------------------------------------------------
#Collapse the 70 time steps into one mean |ee| per trajectory [100 x 6]
ee_traj <- apply(abs(sa_6parameter$ee), c(1, 2), mean, na.rm = TRUE)

# 3. Track parameter rankings as trajectories increase from 10 to 100
steps <- seq(10, r, by = 5)
rank_history <- sapply(steps, function(n) {
  mu_star_sub <- colMeans(ee_traj[1:n, ], na.rm = TRUE)
  rank(-mu_star_sub) # Rank 1 = highest mu*
})
rownames(rank_history) <- factors_6
colnames(rank_history) <- paste0("r=", steps)

# Print the ranking table across trajectory counts
print(rank_history)

matplot(steps, t(rank_history), type = "b", pch = 19, lty = 1, lwd = 2,
        ylim = c(6.5, 0.5), yaxt = "n",
        xlab = "Number of Trajectories (r)", ylab = "Parameter Rank (1 = Most Influential)",
        main = "Parameter Ranking Convergence")
axis(2, at = 1:6, labels = 1:6, las = 1)
legend("bottomright", legend = factors_6, col = 1:6, lty = 1, pch = 19, cex = 0.8)

mu_star_history <- sapply(steps, function(n) {
  colMeans(ee_traj[1:n, ], na.rm = TRUE)
})
matplot(steps, t(mu_star_history), type = "l", lwd = 2,
        xlab = "Trajectories (r)", ylab = "mu* Value",
        main = "Convergence of mu* Values")
legend("bottomright", legend = factors_6, col = 1:6, lty = 1, lwd = 2, cex = 0.8)

#New part 2 

ee_traj <- apply(abs(sa_6parameter$ee), c(1, 2), mean, na.rm = TRUE)

# 3. Randomly shuffle the 150 trajectories so 1:n is a true random subsample
set.seed(42)
shuffled_idx <- sample(nrow(ee_traj))
ee_traj_shuffled <- ee_traj[shuffled_idx, ]

# 4. Recompute cumulative mu* on the shuffled trajectories
steps <- seq(10, nrow(ee_traj), by = 5)
mu_star_history <- sapply(steps, function(n) {
  colMeans(ee_traj_shuffled[1:n, ], na.rm = TRUE)
})

matplot(steps, t(mu_star_history), type = "l", lwd = 2,
        xlab = "Trajectories (r)", ylab = "mu* Value",
        main = "True Convergence of mu* (Shuffled Trajectories)")
legend("bottomright", legend = factors_6, col = 1:6, lty = 1, lwd = 2, cex = 0.8)

# Compare median (50%) vs 95th percentile vs max for each parameter
round(apply(ee_traj, 2, quantile, probs = c(0.50, 0.90, 0.95, 1.0)), 2)

# Find which trajectory index caused the massive Dayfraction spike
which.max(ee_traj[, "Dayfraction"])

chi_6 <- apply(ee_traj, 2, median)
round(rbind(mu_star = colMeans(ee_traj), median_ee = chi_6), 3)

# Signed mean EE per trajectory [150 x 6]
ee_signed_traj <- apply(sa_6parameter$ee, c(1, 2), mean)

# True Morris mu, mu*, and sigma across trajectories
mu_true      <- colMeans(ee_signed_traj)
mu_star_true <- colMeans(ee_traj)
sigma_true   <- apply(ee_signed_traj, 2, sd)

round(rbind(mu = mu_true, mu_star = mu_star_true, sigma = sigma_true), 3)

# Each trajectory has (k + 1) = 7 rows in sa_6parameter$X
traj_idx <- 148
rows <- ((traj_idx - 1) * 7 + 1):(traj_idx * 7)
round(sa_6parameter$X[rows, ], 3)

# Elementary effects across all 70 time steps for Dayfraction in Trajectory 148
round(sa_6parameter$ee[148, "Dayfraction", ], 2)

# Bootstrap 95% confidence intervals from your existing 150 trajectories
set.seed(42)
boot_mustar <- replicate(1000, {
  idx <- sample(nrow(ee_traj), replace = TRUE)
  colMeans(ee_traj[idx, ])
})

# Print mean and 95% CI for mu*
round(rbind(
  mean   = rowMeans(boot_mustar),
  ci_low = apply(boot_mustar, 1, quantile, 0.025),
  ci_high= apply(boot_mustar, 1, quantile, 0.975)
), 2)

# Ensure trajectory-level matrices exist
ee_signed_traj <- apply(sa_6parameter$ee, c(1, 2), mean, na.rm = TRUE)
ee_abs_traj    <- apply(abs(sa_6parameter$ee), c(1, 2), mean, na.rm = TRUE)

set.seed(42)
n_boot <- 1000
n_traj <- nrow(ee_abs_traj)

# Run 1,000 paired bootstrap resamples across trajectories
boot_list <- replicate(n_boot, {
  idx <- sample(n_traj, replace = TRUE)
  cbind(
    mu_star   = colMeans(ee_abs_traj[idx, ]),
    median_ee = apply(ee_abs_traj[idx, ], 2, median),
    sigma     = apply(ee_signed_traj[idx, ], 2, sd)
  )
}, simplify = "array")

# Helper function to format "Estimate (CI_low - CI_high)"
format_ci <- function(boot_matrix, point_est) {
  ci_low  <- apply(boot_matrix, 1, quantile, probs = 0.025)
  ci_high <- apply(boot_matrix, 1, quantile, probs = 0.975)
  sprintf("%.2f (%.2f - %.2f)", point_est, ci_low, ci_high)
}

# Build publication-ready summary table
pub_table <- data.frame(
  Parameter = colnames(ee_abs_traj),
  mu_star_CI   = format_ci(boot_list[, "mu_star", ],   colMeans(ee_abs_traj)),
  median_ee_CI = format_ci(boot_list[, "median_ee", ], apply(ee_abs_traj, 2, median)),
  sigma_CI     = format_ci(boot_list[, "sigma", ],     apply(ee_signed_traj, 2, sd)),
  row.names = NULL
)

print(pub_table)

library(ggplot2)
library(dplyr)
library(patchwork)

# 1. Compute trajectory-level Morris metrics & 95% Bootstrap CIs -----------
ee_signed_traj <- apply(sa_6parameter$ee, c(1, 2), mean, na.rm = TRUE)
ee_abs_traj    <- apply(abs(sa_6parameter$ee), c(1, 2), mean, na.rm = TRUE)

set.seed(42)
n_boot <- 1000
n_traj <- nrow(ee_abs_traj)

boot_list <- replicate(n_boot, {
  idx <- sample(n_traj, replace = TRUE)
  cbind(
    mu_star   = colMeans(ee_abs_traj[idx, ]),
    median_ee = apply(ee_abs_traj[idx, ], 2, median),
    sigma     = apply(ee_signed_traj[idx, ], 2, sd)
  )
}, simplify = "array")

plain_labels <- c(
  O2sat_factor = "O2 Sat. Estimation Inaccuracy",
  U10          = "Wind Speed at 10m",
  RdayRnight   = "Ratio Respiration Day vs. Night",
  Zmix_m       = "Mixing Depth (Zmix)",
  T_C          = "Water Temp. (T)",
  Dayfraction  = "Hours Daylight per 24 hrs"
)

summary_df <- data.frame(
  parameter     = colnames(ee_abs_traj),
  label         = plain_labels[colnames(ee_abs_traj)],
  mu_star       = colMeans(ee_abs_traj),
  mu_star_low   = apply(boot_list[, "mu_star", ], 1, quantile, probs = 0.025),
  mu_star_high  = apply(boot_list[, "mu_star", ], 1, quantile, probs = 0.975),
  median_ee     = apply(ee_abs_traj, 2, median),
  median_low    = apply(boot_list[, "median_ee", ], 1, quantile, probs = 0.025),
  median_high   = apply(boot_list[, "median_ee", ], 1, quantile, probs = 0.975),
  sigma         = apply(ee_signed_traj, 2, sd),
  sigma_low     = apply(boot_list[, "sigma", ], 1, quantile, probs = 0.025),
  sigma_high    = apply(boot_list[, "sigma", ], 1, quantile, probs = 0.975)
) %>%
  arrange(desc(mu_star)) %>%
  mutate(label = factor(label, levels = rev(label)))

# Colorblind-safe Okabe-Ito palette
pal <- c(
  "Mixing Depth (Zmix)" = "#0072B2",
  "Hours Daylight per 24 hrs"        = "#CC79A7",
  "Water Temp. (T)"     = "#009E73",
  "O2 Sat. Estimation Inaccuracy"      = "#111111",
  "Wind Speed at 10m"    = "#D55E00",
  "Ratio Respiration Day vs. Night"       = "#E69F00"
)

theme_pub <- theme_classic(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 11.5, hjust = 0),
    axis.title       = element_text(face = "bold", size = 10.5),
    axis.text        = element_text(color = "black", size = 9.5),
    legend.position  = "none",
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4)
  )

# 2. Panel A: Morris mu* vs. sigma with 2D 95% Bootstrap Error Bars --------

# Define quadrant dividers using the median across the 6 parameters
mu_thresh    <- median(summary_df$mu_star)
sigma_thresh <- median(summary_df$sigma)

# Zoomed axis limits that comfortably fit all 95% CIs and the sigma = mu* line
x_min <- 3.0; x_max <- 6.3
y_min <- 3.5; y_max <- 13.8

p_a <- ggplot(summary_df, aes(x = mu_star, y = sigma, color = label)) +
  # 4-Quadrant reference dividers (dashed grey lines at parameter medians)
  geom_vline(xintercept = mu_thresh, linetype = "dotted", color = "grey40", linewidth = 0.7) +
  geom_hline(yintercept = sigma_thresh, linetype = "dotted", color = "grey40", linewidth = 0.7) +
  
  # Linearity reference line (sigma = mu*)
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.65) +
  annotate("text", x = 5.65, y = 5.45,
           label = "sigma == mu^'*'", parse = TRUE, angle = 24, color = "grey45", size = 3.2) +
  
  # Subtle corner labels for the 4 Morris quadrants
  annotate("text", x = x_min + 0.05, y = y_max - 0.1, hjust = 0, vjust = 3,
           label = "Lower relative mu*\nStronger non-linear/interaction", size = 2.6, color = "grey45", fontface = "italic") +
  annotate("text", x = x_max - 0.05, y = y_max - 0.1, hjust = 1, vjust = 3,
           label = "Higher relative mu*\nStrongest non-linear/interaction", size = 2.6, color = "grey45", fontface = "italic") +
  annotate("text", x = x_min + 0.05, y = y_min + 0.1, hjust = 0, vjust = -0.5,
           label = "Lower relative mu*\nMore linear / additive", size = 2.6, color = "grey45", fontface = "italic") +
  annotate("text", x = x_max - 0.05, y = y_min + 0.1, hjust = 1, vjust = -0.5,
           label = "Higher relative mu*\nMore linear / additive", size = 2.6, color = "grey45", fontface = "italic") +
  
  # 95% Bootstrap CIs & points
  geom_errorbar(aes(ymin = sigma_low, ymax = sigma_high), width = 0.06, alpha = 0.5, linewidth = 0.65) +
  geom_errorbarh(aes(xmin = mu_star_low, xmax = mu_star_high), height = 0.18, alpha = 0.5, linewidth = 0.65)+
  geom_point(size = 3.2) +
  ggrepel::geom_text_repel(
    aes(label = label),
    size = 3.0,
    fontface = "bold",
    box.padding = 0.55,
    point.padding = 0.35,
    min.segment.length = 0,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_color_manual(values = pal) +
  coord_cartesian(xlim = c(x_min, x_max), ylim = c(y_min, y_max)) +
  labs(
    title = "A. Morris Quadrant & Interaction Structure (95% CI)",
    x = expression(bold(mu^"*"~"(Mean |Elementary Effect|)")),
    y = expression(bold(sigma~"(SD of Elementary Effects)"))
  ) +
  theme_pub

# 3. Panel B: Mean (mu*) vs. Median |EE| with 95% Bootstrap Error Bars -----
# Slight vertical dodge separates the two error bars cleanly for each parameter
dodge_offset <- 0.16

p_b <- ggplot(summary_df, aes(color = label)) +
  # Median |EE| point + 95% CI (shifted slightly down)
  geom_errorbarh(
    aes(y = as.numeric(label) - dodge_offset, xmin = median_low, xmax = median_high),
    height = 0.12, linewidth = 0.7, alpha = 0.75
  ) +
  geom_point(
    aes(x = median_ee, y = as.numeric(label) - dodge_offset, shape = "Median |EE| (95% CI)"),
    size = 3.2
  ) +
  # Mean mu* point + 95% CI (shifted slightly up)
  geom_errorbarh(
    aes(y = as.numeric(label) + dodge_offset, xmin = mu_star_low, xmax = mu_star_high),
    height = 0.12, linewidth = 0.7, alpha = 0.75
  ) +
  geom_point(
    aes(x = mu_star, y = as.numeric(label) + dodge_offset, shape = "Mean mu* (95% CI)"),
    size = 3.2
  ) +
  scale_y_continuous(
    breaks = seq_along(levels(summary_df$label)),
    labels = levels(summary_df$label)
  ) +
  scale_color_manual(values = pal, guide = "none") +
  scale_shape_manual(
    name = NULL,
    values = c("Median |EE| (95% CI)" = 16, "Mean mu* (95% CI)" = 17)
  ) +
  labs(
    title = "B. Baseline vs. Tail-Driven Sensitivity (95% CI)",
    x = "Absolute Elementary Effect (NEP Units)",
    y = NULL
  ) +
  theme_pub +
  theme(
    legend.position = c(0.95, 0.18),
    legend.background = element_rect(fill = alpha("white", 0.88), color = "grey80", linewidth = 0.3),
    legend.text = element_text(size = 7.5)
  )

# 4. Panel C: Shuffled Trajectory Convergence ------------------------------
set.seed(42)
ee_shuffled <- ee_abs_traj[sample(nrow(ee_abs_traj)), ]
steps <- seq(10, nrow(ee_shuffled), by = 5)

conv_df <- lapply(steps, function(n) {
  data.frame(
    r         = n,
    parameter = colnames(ee_shuffled),
    label     = plain_labels[colnames(ee_shuffled)],
    mu_star   = colMeans(ee_shuffled[1:n, ])
  )
}) %>% bind_rows()

p_c <- ggplot(conv_df, aes(x = r, y = mu_star, color = label)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = pal, name = NULL) +
  labs(
    title = "C. Trajectory Convergence (Shuffled Order)",
    x = "Number of Trajectories (r)",
    y = expression(bold(Cumulative~mu^"*"))
  ) +
  theme_pub +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 9),
    legend.key.width = unit(1.2, "cm")
  )

# 5. Combine & Export High-Resolution Figure -------------------------------
final_fig <- (p_a | p_b) / p_c +
  plot_layout(heights = c(1.15, 1))

print(final_fig)

ggsave("morris_sensitivity_bootstrap_multipanel.png", final_fig, width = 15.5, height = 9.8, dpi = 300)
ggsave("morris_sensitivity_bootstrap_multipanel.pdf", final_fig, width = 10.5, height = 7.8)

# Temportal plot ---------------

# 1. Reconstruct exact 15-minute timestamps starting at 14:15 ---------------
n_cols <- dim(sa_6parameter$ee)[3] # 1050 steps
start_time <- as.POSIXct("2024-07-01 14:15:00", tz = "UTC") # Date placeholder; exact time preserved
timestamps <- seq(from = start_time, by = "15 min", length.out = n_cols)

# Verify start and end times
cat("Start:", format(min(timestamps), "%H:%M"),
    "| End:", format(max(timestamps), "%H:%M"),
    "| Calendar Days spanned:", length(unique(as.Date(timestamps))), "\n")

# Calendar deployment day (Day 1 = 14:15–23:45; Days 2–11 = full 24h; Day 12 = 00:00–12:30)
cal_day_num <- as.integer(as.Date(timestamps) - as.Date(start_time)) + 1
cal_day <- factor(paste0("Day ", cal_day_num), levels = paste0("Day ", sort(unique(cal_day_num))))

# Diurnal time-of-day blocks
hour_of_day <- as.numeric(format(timestamps, "%H"))
diurnal_block <- cut(
  hour_of_day,
  breaks = c(-1, 5, 11, 17, 24),
  labels = c(
    "Night\n(00:00-05:45)",
    "Morning\n(06:00-11:45)",
    "Afternoon\n(12:00-17:45)",
    "Evening\n(18:00-23:45)"
  )
)

# 2. Helper function to compute Morris metrics across any time grouping ----
calc_block_sens <- function(group_factor) {
  lapply(levels(group_factor), function(lvl) {
    cols <- which(group_factor == lvl)
    ee_sub <- sa_6parameter$ee[, , cols, drop = FALSE]
    
    ee_signed_traj <- apply(ee_sub, c(1, 2), mean, na.rm = TRUE)
    ee_abs_traj    <- apply(abs(ee_sub), c(1, 2), mean, na.rm = TRUE)
    
    data.frame(
      block     = factor(lvl, levels = levels(group_factor)),
      n_steps   = length(cols),
      parameter = colnames(ee_abs_traj),
      mu_star   = colMeans(ee_abs_traj),
      median_ee = apply(ee_abs_traj, 2, median),
      sigma     = apply(ee_signed_traj, 2, sd)
    )
  }) %>% bind_rows()
}

daily_df   <- calc_block_sens(cal_day)
diurnal_df <- calc_block_sens(diurnal_block)

# 3. Clean labels & Okabe-Ito palette --------------------------------------
plain_labels <- c(
  O2sat_factor = "O2 Sat. Factor",
  U10          = "Wind Speed (U10)",
  RdayRnight   = "Rday : Rnight",
  Zmix_m       = "Mixing Depth (Zmix)",
  T_C          = "Water Temp. (T)",
  Dayfraction  = "Day Fraction"
)

pal <- c(
  "Mixing Depth (Zmix)" = "#0072B2",
  "Day Fraction"        = "#CC79A7",
  "Water Temp. (T)"     = "#009E73",
  "O2 Sat. Factor"      = "#111111",
  "Wind Speed (U10)"    = "#D55E00",
  "Rday : Rnight"       = "#E69F00"
)

daily_df$label   <- plain_labels[daily_df$parameter]
diurnal_df$label <- plain_labels[diurnal_df$parameter]

theme_pub <- theme_classic(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 11.5),
    plot.subtitle    = element_text(size = 9.2, color = "grey35"),
    axis.title       = element_text(face = "bold", size = 10.5),
    axis.text        = element_text(color = "black", size = 9.5),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4)
  )

# 4. Panel A: Calendar Day Trajectory Across Deployment --------------------
p_day <- ggplot(daily_df, aes(x = block, y = mu_star, color = label, group = label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  scale_color_manual(values = pal, name = NULL) +
  labs(
    title = "A. Daily Sensitivity Across Deployment (Start 14:15)",
    subtitle = "Day 1 starts 14:15 (39 steps); Days 2-11 full 24h (96 steps); Day 12 ends 12:30 (51 steps)",
    x = NULL,
    y = expression(bold(mu^"*"~"(Mean |Elementary Effect|)"))
  ) +
  theme_pub +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

# 5. Panel B: Diurnal Cycle Sensitivity (Night vs. Day Windows) ------------
p_diurnal <- ggplot(diurnal_df, aes(x = block, y = mu_star, color = label, group = label)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 3.0) +
  scale_color_manual(values = pal, name = "Parameter") +
  labs(
    title = "B. Diurnal Sensitivity Shifts (6-Hour Windows)",
    subtitle = "Comparing baseline nighttime gas exchange vs. daytime metabolic heating",
    x = NULL,
    y = NULL
  ) +
  theme_pub +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 9)
  )

# Combine & Export
temporal_fig <- p_day | p_diurnal + plot_layout(widths = c(1.35, 1))
print(temporal_fig)

ggsave("morris_temporal_diurnal_sensitivity.png", temporal_fig, width = 16.5, height = 4.8, dpi = 300)

# NEW ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

library(ggplot2)
str(mu_star_6)
sigma_6
morris_with_labels <- data.frame(x = mu_star_6, y = sigma_6, z = mu_6, group = c("Hours of Daylight in a 24 hr Period", "O2 Saturation Estimation Inaccuracy","Ratio of Respiration Rate During Day vs.Night","Temperaure (\u00B0C)","Wind Speed at 10m (m/s)","Water Mixing Depth (m)" ))
morris_with_labels 

ggplot(morris_with_labels , aes(x = x, y = y, z = z, fill = group)) +
  geom_point(
    shape = 21,        # Circle shape that supports both fill and border color
    colour = "black",  # Outline color
    size = 5,          # Point size
    stroke = 0.8       # Thickness of the black outline
  ) +
  labs(
    x = "Mu-star",
    y = "Sigma",
    title = "Morris Analysis: Mu-star vs. Sigma",
    fill = "Aquatic Metabolism Parameters"  # Legend title
  ) +
  geom_vline(xintercept = 3.25, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = 6.25, linetype = "dashed", color = "gray50") +
  # Add quadrant labels using annotate()
  annotate("text", x = 3.5, y = 6.75, label = "Important Non-linear", color = "blue", size = 4) +
  annotate("text", x = 3, y = 6.75, label = "Non-linear", color = "blue", size = 4) +
  annotate("text", x = 3, y = 5.75, label = "Lower Importance", color = "blue", size = 4) +
  annotate("text", x = 3.5, y = 5.75, label = "Important Linear Effects", color = "blue", size = 4) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5)
  )

ggsave(
  filename = "Morris_SigmaVsMustar_6para.png",  # Also supports .tiff, .jpeg, or .pdf
  dpi = 300,                 # Sets resolution to 300 DPI
  bg = "white"               # Prevents transparent backgrounds from turning black
)

#6 Parameter model - Gas Transfer Velocity Uncertainty -----------------------------
  # returns daily NEP (g O2 m^-3 d^-1)
  # parameters: 
  # - Hours of Daylight in a 24 hr Period (Dayfraction)
  # - O2 Saturation Estimation Inaccuracy (O2sat_factor)
  # - Ratio of Respiration Rate During Day vs.Night (RdayRnight)
  # - Temperaure (T_C)
  # - Uncertainty in Gas Transfer Velocity (K600_mph)
  # - Water Mixing Depth (m) (Zmix_m)
  

metab_model_k600 <- function(X) {
  
  # Constants
  O2_meas_day <- 2.368119 # Mean DO for day across all treatments
  O2_meas_night <- 1.814697 # Mean DO for night across all treatments 
  GPP_hr_base <- 5.60771 # Mean of positive GPP values, PROBLEM - almost all GPP values are negative which is theoretically impossible 
  R_night_hr_base <- -0.6461171 # Mean `R Nighttime 2`, PROBLEM - all night respiration values are negative 
  
  apply(X,1,function(row){
    names(row)<-
      c("O2sat_factor","k600_mph","RdayRnight","Zmix_m","T_C","Dayfraction")
    with(as.list(row),{
      # O2 saturation and Schmidt number
      `O2 Sat` <- o2sat_weiss70(T_C = X$T_C) * X$O2sat_factor
  
      Sc <- Schmidt_number(T_C) # Eq. 5
      
      #  via Sc (Eq. 8)
      k_mph <- k_from_k600(k600_mph, Sc)
      
      # Time parition
      day_h <- 24 * Dayfraction
      night_h <- 24 * (1 - Dayfraction)
      
      # Respiration hours
      R_day_hr <- R_night_hr_base * RdayRnight
      
      # Atmosphere flux totals (Eq. 9), volumetric via Zmix
      F_day_gm2 <- k_mph * (O2_meas_day - `O2 Sat`) * day_h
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
  )
}

# Factor names (6 parameter model)
factors_6 <- c("O2sat_factor","k600_mph","RdayRnight","Zmix_m","T_C","Dayfraction")

print((max(Metabolism_wide$k600, na.rm = T) *0.2) + max(Metabolism_wide$k600, na.rm = T))
print((min(Metabolism_wide$k600, na.rm = T) *0.2) + min(Metabolism_wide$k600, na.rm = T))
  
# Lower bound testing constraints
lower_bounds_6 <- c(0.90, 0.02485452, 1, 0.1, 22.351, 0.4256944)

# Upper bound testing constraints
upper_bounds_6 <- c(1.10, 0.08281614, 2, 0.72, 43.01, 0.5805555)

# Morris design:
set.seed(42)
design <- list(type = "oat", levels = 8, grid.jump = 4)
r <- 50 # trajectories 

sa_6parameter <- morris(
  model = metab_model_6,
  factors = factors_6,
  r = r,
  design = design, 
  binf = lower_bounds_6,
  bsup = upper_bounds_6,
  scale = TRUE
)

dim(sa_6parameter$ee) 

mu_6 <- apply(sa_6parameter$ee, 2, function(X) mean(X, na.rm=TRUE))
mu_star_6 <- apply(sa_6parameter$ee, 2, function(X) mean(abs(X), na.rm=TRUE))
sigma_6 <- apply(sa_6parameter$ee, 2, function(X) sd(X, na.rm = TRUE))

round(rbind(mu = mu_6, mu_star = mu_star_6, sigma = sigma_6), 3)
  
library(ggplot2)
str(mu_star_6)
sigma_6
morris_with_labels <- data.frame(x = mu_star_6, y = sigma_6, z = mu_6, group = c("O2 Saturation Estimation Inaccuracy","Gas-transfer Velocity","Ratio of Respiration Rate During Day vs.Night","Water Mixing Depth (m)","Temperaure (\u00B0C)","Hours of Daylight in a 24 hr Period" ))
morris_with_labels 

ggplot(morris_with_labels , aes(x = x, y = y, z = z, fill = group)) +
  geom_point(
    shape = 21,        # Circle shape that supports both fill and border color
    colour = "black",  # Outline color
    size = 5,          # Point size
    stroke = 0.8       # Thickness of the black outline
  ) +
  labs(
    x = "Mu-star",
    y = "Sigma",
    title = "Morris Analysis: Mu-star vs. Sigma",
    fill = "Aquatic Metabolism Parameters"  # Legend title
  ) +
  geom_vline(xintercept = 0.15, linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = 0.3, linetype = "dashed", color = "gray50") +
  # Add quadrant labels using annotate()
  #annotate("text", x = 0.25, y = 0.5, label = "Important Non-linear", color = "blue", size = 4) +
  #annotate("text", x = 0.25, y = 0.75, label = "Non-linear", color = "blue", size = 4) +
  #annotate("text", x = 0, y = 0.75, label = "Lower Importance", color = "blue", size = 4) +
  #annotate("text", x = 0.25, y = 0.75, label = "Important Linear Effects", color = "blue", size = 4) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5)
  )

ggsave(
  filename = "Morris_SigmaVsMustar_6para.png",  # Also supports .tiff, .jpeg, or .pdf
  dpi = 300,                 # Sets resolution to 300 DPI
  bg = "white"               # Prevents transparent backgrounds from turning black
)
