# First simulation: Donga baseline and annual outcomes
# Keep the plot inputs from each run and draw the figures after the analysis.
regional_plots <- list()
regional_figure_args <- list()

# ---- DongaInc1.R ----
# Compare annual incidence with the observed series.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  itn_usage_2=0.1,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=lambda_1*(S_under2+S_25)
    dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 17145, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[1L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[2L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[3L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[4L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[5L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[6L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[7L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[8L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[9L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[10L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[11L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[12L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[13L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[14L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}




















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[15L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[16L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      if (times < day_2025)
      {
        if (times>10584 && times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=prop_smc
          
        }
        else
        {
          prop_smc=0
        }
        if (times>5840){
          prop_iptp=prop_iptp
        }
        else
        {
          prop_iptp=0
        }
        if (times>10950){
          irs=irs
          irs_eff=irs_eff
        }
      }
      else if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% in 2025
        pseek = 0.53 # 53% in 2025
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% in 2026
        pseek = 0.68 # 68% in 2026
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else {  # times >= day_2027
        itn = 0.73  # 75% in 2027
        pseek = 0.83 # 83% in 2027
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      
      
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}




run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  
        prop_iptp = 0.65 
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  
        prop_iptp = 0.80 
      } else if (times >= day_2027) {
        itn = 0.73  
        prop_iptp = 0.95 
      } else {
        itn = itn
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      else if (times>12410)
      {
        itn_usage_2=0.9
        itn_eff=0.95
        irs=irs
        irs_eff=irs_eff
      }
      else
      {
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% ITN in 2025
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% ITN in 2026
        prop_smc = 1 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.73  # 75% ITN in 2027
        prop_smc = 1 # 100% SMC in 2027
      } else {
        prop_smc = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > day_2025) {
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      else
      {
        itn_usage_2 = itn_usage_2
        itn_eff = itn_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
}



run_scenario45 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.54  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.54  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.54  # 45% IRS in 2027
      } else {
        irs = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      if (times > day_2025) {
        irs_eff = 0.95
      }else
      {irs_eff=irs_eff}
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}



run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.45  # 45% ITN in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.55  # 60% ITN in 2026
      } else if (times >= day_2027) {
        itn = 0.65 # 75% ITN in 2027
      } else {
        itn = itn  # Keep baseline coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_smc = 0.8
      } else if (times >= day_2026) {
        prop_smc = 0.9 
      } 
      else if (times >= day_2027) {
        prop_smc = 1}
      else {
        prop_smc = 0  # No SMC before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_iptp = 0.6  # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        prop_iptp = 0.7  # 80% IPTp in 2026
      } else if (times >= day_2027) {
        prop_iptp = 0.8  # 95% IPTp in 2027
      } else {
        prop_iptp = prop_iptp  # Maintain previous value before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        pseek = 0.5  # 53% treatment seeking in 2025
      } else if (times >= day_2026 & times < day_2027) {
        pseek = 0.6  # 68% treatment seeking in 2026
      } else if (times >= day_2027) {
        pseek = 0.7  # 83% treatment seeking in 2027
      } else {
        pseek = pseek  # Keep previous coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.53  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.53  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.53  # 45% IRS in 2027
      } else {
        irs = 0  # No IRS before 2025
      }
      
      if (times > day_2025) {
        irs_eff = 0.95
        itn_usage_2=0.9
        itn_eff = 0.95
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      if (times>10584 && times<12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        
      }
      else
      {
        prop_smc=0
      }
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
      }
      if (times>10950){
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc1"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}




results_df1 <- data.frame(
  Time = run_baseline5(parameters)$time,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_1 = run_scenario15(parameters)$value,
  Scenario_3 = run_scenario35(parameters)$value,
  Scenario_4 = run_scenario45(parameters)$value,
  Scenario_5 = run_scenario55(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_1_Lower = run_scenario15(parameters)$value * 0.90,
  Scenario_1_Upper = run_scenario15(parameters)$value * 1.10,
  Scenario_3_Lower = run_scenario35(parameters)$value * 0.90,
  Scenario_3_Upper = run_scenario35(parameters)$value * 1.10,
  Scenario_4_Lower = run_scenario45(parameters)$value * 0.90,
  Scenario_4_Upper = run_scenario45(parameters)$value * 1.10,
  Scenario_5_Lower = run_scenario55(parameters)$value * 0.90,
  Scenario_5_Upper = run_scenario55(parameters)$value * 1.10
)

regional_plots[[17L]] <- {
ggplot(results_df1, aes(x = start_year + (Time / 365))) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_1_Lower, ymax = Scenario_1_Upper, fill = "Scenario 1: ITN+ACT"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_4_Lower, ymax = Scenario_4_Upper, fill = "Scenario 4: IRS"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_5_Lower, ymax = Scenario_5_Upper, fill = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_1, color = "Scenario 1: ITN+ACT"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_4, color = "Scenario 4: IRS"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_5, color = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), linewidth = 0.7) +
  
  labs(
    title = "Malaria Incidence Rate among children under 5: Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Incidence rate",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",           # Blue
    "Scenario 1: ITN+ACT" = "#ff7f0e",  # Orange
    "Scenario 3: ITN+SMC" = "#d62728",      # Red
    "Scenario 4: IRS" = "purple",             # Purple
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"   # Brown
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",           
    "Scenario 1: ITN+ACT" = "#ff7f0e",
    "Scenario 3: ITN+SMC" = "#d62728",
    "Scenario 4: IRS" = "purple",
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"
  )) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),  # Adjust legend text size
    legend.key.size = unit(0.7, "cm"),      # Increase the size of legend keys
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm') # Increase space between legend items
  )
}

# ---- Donga.R ----
# Run the reference malaria simulation for Donga.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  itn_usage_2=0.1,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=lambda_1*(S_under2+S_25)
    dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 20075, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[18L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[19L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[20L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[21L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[22L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[23L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[24L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[25L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[26L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[27L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[28L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[29L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[30L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[31L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}




















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[32L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in Donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[33L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in Donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      if (times < day_2025)
      {
        if (times>10584 && times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=prop_smc
          
        }
        else
        {
          prop_smc=0
        }
        if (times>5840){
          prop_iptp=prop_iptp
        }
        else
        {
          prop_iptp=0
        }
        if (times>10950){
          irs=irs
          irs_eff=irs_eff
        }
      }
      else if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% in 2025
        pseek = 0.53 # 53% in 2025
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% in 2026
        pseek = 0.68 # 68% in 2026
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else {  # times >= day_2027
        itn = 0.73  # 75% in 2027
        pseek = 0.83 # 83% in 2027
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      
      
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
  
}




run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  
        prop_iptp = 0.65 
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  
        prop_iptp = 0.80 
      } else if (times >= day_2027) {
        itn = 0.73  
        prop_iptp = 0.95 
      } else {
        itn = itn
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      else if (times>12410)
      {
        itn_usage_2=0.9
        itn_eff=0.95
        irs=irs
        irs_eff=irs_eff
      }
      else
      {
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% ITN in 2025
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% ITN in 2026
        prop_smc = 1 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.73  # 75% ITN in 2027
        prop_smc = 1 # 100% SMC in 2027
      } else {
        prop_smc = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > day_2025) {
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      else
      {
        itn_usage_2 = itn_usage_2
        itn_eff = itn_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
}



run_scenario45 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.54  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.54  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.54  # 45% IRS in 2027
      } else {
        irs = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      if (times > day_2025) {
        irs_eff = 0.95
      }else
      {irs_eff=irs_eff}
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}



run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
day_2025 = 12410  # 2025
day_2026 = 12775  # 2026
day_2027 = 13140  # 2027

if (times >= day_2025 & times < day_2026) {
  itn = 0.45  # 45% ITN in 2025
} else if (times >= day_2026 & times < day_2027) {
  itn = 0.55  # 60% ITN in 2026
} else if (times >= day_2027) {
  itn = 0.65 # 75% ITN in 2027
} else {
  itn = itn  # Keep baseline coverage before 2025
}

if (times >= day_2025 & times < day_2026) {
  prop_smc = 0.8
} else if (times >= day_2026) {
  prop_smc = 0.9 
} 
else if (times >= day_2027) {
  prop_smc = 1}
else {
  prop_smc = 0  # No SMC before 2025
}

if (times >= day_2025 & times < day_2026) {
  prop_iptp = 0.6  # 65% IPTp in 2025
} else if (times >= day_2026 & times < day_2027) {
  prop_iptp = 0.7  # 80% IPTp in 2026
} else if (times >= day_2027) {
  prop_iptp = 0.8  # 95% IPTp in 2027
} else {
  prop_iptp = prop_iptp  # Maintain previous value before 2025
}

if (times >= day_2025 & times < day_2026) {
  pseek = 0.5  # 53% treatment seeking in 2025
} else if (times >= day_2026 & times < day_2027) {
  pseek = 0.6  # 68% treatment seeking in 2026
} else if (times >= day_2027) {
  pseek = 0.7  # 83% treatment seeking in 2027
} else {
  pseek = pseek  # Keep previous coverage before 2025
}

if (times >= day_2025 & times < day_2026) {
  irs = 0.53  # 15% IRS in 2025
} else if (times >= day_2026 & times < day_2027) {
  irs = 0.53  # 30% IRS in 2026
} else if (times >= day_2027) {
  irs = 0.53  # 45% IRS in 2027
} else {
  irs = 0  # No IRS before 2025
}

if (times > day_2025) {
  irs_eff = 0.95
  itn_usage_2=0.9
  itn_eff = 0.95
}
seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October

P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
  S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
  S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
  E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
  E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
  E_adult3 + A_adult3 + R_adult3 +
  P_iptp0+P_iptp1+P_iptp2+P_iptp3

Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
+ C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)

lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))

dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25

dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510

dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1

dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2

dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3

dCInc1=lambda_1*(S_under2+S_25)
dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)

list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
       dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
       dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
       dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
       dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
       dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
       dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
       dCInc1, dCInc2,dIncidence))

    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      if (times>10584 && times<12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        
      }
      else
      {
        prop_smc=0
      }
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
      }
      if (times>10950){
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Inc2"))%>%filter(time >= 6935& time <= 20075) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}




results_df1 <- data.frame(
  Time = run_baseline5(parameters)$time,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_1 = run_scenario15(parameters)$value,
  Scenario_2 = run_scenario25(parameters)$value,
  Scenario_3 = run_scenario35(parameters)$value,
  Scenario_4 = run_scenario45(parameters)$value,
  Scenario_5 = run_scenario55(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_1_Lower = run_scenario15(parameters)$value * 0.90,
  Scenario_1_Upper = run_scenario15(parameters)$value * 1.10,
  Scenario_2_Lower = run_scenario25(parameters)$value * 0.90,
  Scenario_2_Upper = run_scenario25(parameters)$value * 1.10,
  Scenario_3_Lower = run_scenario35(parameters)$value * 0.90,
  Scenario_3_Upper = run_scenario35(parameters)$value * 1.10,
  Scenario_4_Lower = run_scenario45(parameters)$value * 0.90,
  Scenario_4_Upper = run_scenario45(parameters)$value * 1.10,
  Scenario_5_Lower = run_scenario55(parameters)$value * 0.90,
  Scenario_5_Upper = run_scenario55(parameters)$value * 1.10
)

regional_plots[[34L]] <- {
ggplot(results_df1, aes(x = start_year + (Time / 365))) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_1_Lower, ymax = Scenario_1_Upper, fill = "Scenario 1: ITN+ACT"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_2_Lower, ymax = Scenario_2_Upper, fill = "Scenario 2: ITN+IPTp"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_4_Lower, ymax = Scenario_4_Upper, fill = "Scenario 4: IRS"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_5_Lower, ymax = Scenario_5_Upper, fill = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_1, color = "Scenario 1: ITN+ACT"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_2, color = "Scenario 2: ITN+IPTp"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_4, color = "Scenario 4: IRS"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_5, color = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), linewidth = 0.7) +
  
  labs(
    title = "Malaria Incidence Rate: Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Incidence rate",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",           # Blue
    "Scenario 1: ITN+ACT" = "#ff7f0e",  # Orange
    "Scenario 2: ITN+IPTp" = "#2ca02c",       # Green
    "Scenario 3: ITN+SMC" = "#d62728",      # Red
    "Scenario 4: IRS" = "purple",             # Purple
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"   # Brown
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",           
    "Scenario 1: ITN+ACT" = "#ff7f0e",
    "Scenario 2: ITN+IPTp" = "#2ca02c",
    "Scenario 3: ITN+SMC" = "#d62728",
    "Scenario 4: IRS" = "purple",
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"
  )) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),  # Adjust legend text size
    legend.key.size = unit(0.7, "cm"),      # Increase the size of legend keys
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm') # Increase space between legend items
  )
}

# ---- DongaPrevalence.R ----
# Compare simulated and observed prevalence.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  itn_usage_2=0.1,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=lambda_1*(S_under2+S_25)
    dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 17145, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[35L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[36L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[37L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[38L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[39L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[40L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[41L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[42L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[43L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[44L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[45L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[46L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[47L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[48L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}




















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[49L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[50L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      if (times < day_2025)
      {
        if (times>10584 && times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=prop_smc
          
        }
        else
        {
          prop_smc=0
        }
        if (times>5840){
          prop_iptp=prop_iptp
        }
        else
        {
          prop_iptp=0
        }
        if (times>10950){
          irs=irs
          irs_eff=irs_eff
        }
      }
      else if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% in 2025
        pseek = 0.53 # 53% in 2025
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% in 2026
        pseek = 0.68 # 68% in 2026
        itn_usage_2 = 0.9
        itn_eff = 0.95
      } else {  # times >= day_2027
        itn = 0.73  # 75% in 2027
        pseek = 0.83 # 83% in 2027
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      
      
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}




run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  
        prop_iptp = 0.65 
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  
        prop_iptp = 0.80 
      } else if (times >= day_2027) {
        itn = 0.73  
        prop_iptp = 0.95 
      } else {
        itn = itn
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      else if (times>12410)
      {
        itn_usage_2=0.9
        itn_eff=0.95
        irs=irs
        irs_eff=irs_eff
      }
      else
      {
        itn_usage_2=itn_usage_2
        itn_eff=itn_eff
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.43  # 45% ITN in 2025
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.58  # 60% ITN in 2026
        prop_smc = 1 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.73  # 75% ITN in 2027
        prop_smc = 1 # 100% SMC in 2027
      } else {
        prop_smc = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > day_2025) {
        itn_usage_2 = 0.9
        itn_eff = 0.95
      }
      else
      {
        itn_usage_2 = itn_usage_2
        itn_eff = itn_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
}



run_scenario45 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.54  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.54  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.54  # 45% IRS in 2027
      } else {
        irs = 0  # Default before 2025
      }
      
      if (times > 5840) {
        prop_iptp = prop_iptp
      } else {
        prop_iptp = 0
      }
      
      if (times > 10584) {
        prop_smc = prop_smc
      } else {
        prop_smc = 0
      }
      
      if (times > day_2025) {
        irs_eff = 0.95
      }else
      {irs_eff=irs_eff}
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}



run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.45  # 45% ITN in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.55  # 60% ITN in 2026
      } else if (times >= day_2027) {
        itn = 0.65 # 75% ITN in 2027
      } else {
        itn = itn  # Keep baseline coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_smc = 0.8
      } else if (times >= day_2026) {
        prop_smc = 0.9 
      } 
      else if (times >= day_2027) {
        prop_smc = 1}
      else {
        prop_smc = 0  # No SMC before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_iptp = 0.6  # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        prop_iptp = 0.7  # 80% IPTp in 2026
      } else if (times >= day_2027) {
        prop_iptp = 0.8  # 95% IPTp in 2027
      } else {
        prop_iptp = prop_iptp  # Maintain previous value before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        pseek = 0.5  # 53% treatment seeking in 2025
      } else if (times >= day_2026 & times < day_2027) {
        pseek = 0.6  # 68% treatment seeking in 2026
      } else if (times >= day_2027) {
        pseek = 0.7  # 83% treatment seeking in 2027
      } else {
        pseek = pseek  # Keep previous coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.53  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.53  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.53  # 45% IRS in 2027
      } else {
        irs = 0  # No IRS before 2025
      }
      
      if (times > day_2025) {
        irs_eff = 0.95
        itn_usage_2=0.9
        itn_eff = 0.95
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      if (times>10584 && times<12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        
      }
      else
      {
        prop_smc=0
      }
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
      }
      if (times>10950){
        irs=irs
        irs_eff=irs_eff
      }
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
      
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_b*Ct_510+zeta_a*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult 
      + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1
      +zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3) +lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                       S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  df1<-df1 %>%
    filter(variable %in% c("Prevalence"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}




results_df1 <- data.frame(
  Time = run_baseline5(parameters)$time,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_1 = run_scenario15(parameters)$value,
  Scenario_3 = run_scenario35(parameters)$value,
  Scenario_4 = run_scenario45(parameters)$value,
  Scenario_5 = run_scenario55(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_1_Lower = run_scenario15(parameters)$value * 0.90,
  Scenario_1_Upper = run_scenario15(parameters)$value * 1.10,
  Scenario_3_Lower = run_scenario35(parameters)$value * 0.90,
  Scenario_3_Upper = run_scenario35(parameters)$value * 1.10,
  Scenario_4_Lower = run_scenario45(parameters)$value * 0.90,
  Scenario_4_Upper = run_scenario45(parameters)$value * 1.10,
  Scenario_5_Lower = run_scenario55(parameters)$value * 0.90,
  Scenario_5_Upper = run_scenario55(parameters)$value * 1.10
)

regional_plots[[51L]] <- {
ggplot(results_df1, aes(x = start_year + (Time / 365))) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_1_Lower, ymax = Scenario_1_Upper, fill = "Scenario 1: ITN+ACT"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_4_Lower, ymax = Scenario_4_Upper, fill = "Scenario 4: IRS"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_5_Lower, ymax = Scenario_5_Upper, fill = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_1, color = "Scenario 1: ITN+ACT"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_4, color = "Scenario 4: IRS"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_5, color = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), linewidth = 0.7) +
  
  labs(
    title = "Malaria Prevalence from 2 to 10: Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Prevalence",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",           # Blue
    "Scenario 1: ITN+ACT" = "#ff7f0e",  # Orange
    "Scenario 3: ITN+SMC" = "#d62728",      # Red
    "Scenario 4: IRS" = "purple",             # Purple
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"   # Brown
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",           
    "Scenario 1: ITN+ACT" = "#ff7f0e",
    "Scenario 3: ITN+SMC" = "#d62728",
    "Scenario 4: IRS" = "purple",
    "Scenario 5: ITN+ACT+SMC+IPTp+IRS" = "#8c564b"
  )) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),  # Adjust legend text size
    legend.key.size = unit(0.7, "cm"),      # Increase the size of legend keys
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm') # Increase space between legend items
  )
}

# ---- Donga_allclinicalcases.R ----
# Compare the clinical case series under the intervention scenarios.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    itn_usage= itn_donga$Userate
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
    dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 21900, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[52L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[53L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[54L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[55L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[56L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[57L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[58L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[59L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[60L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[61L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[62L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[63L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[64L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[65L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}




















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[66L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in Donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[67L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in Donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      seasonal_smc = smc_season(times) * prop_smc
      if (times>10584){
        prop_smc=0.5 # Apply SMC only from July to October
      }
      else
      {
        prop_smc=0
      }
      
      if (times>5840){
        prop_iptp=0.5
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate2"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
}









run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      }
      else
      {
        seasonal_smc=0
      }
      
      if (times>5840){
        prop_iptp=0.5
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate2"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
  
}

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      }
      else
      {
        seasonal_smc=0
      }
      
      if (times>5840){
        prop_iptp=0.5
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate2"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
}



results_df1 <- data.frame(
  Time = run_baseline5(parameters)$year,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_2 = run_scenario25(parameters)$value,
  Scenario_5 = run_scenario55(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_2_Lower = run_scenario25(parameters)$value * 0.90,
  Scenario_2_Upper = run_scenario25(parameters)$value * 1.10,
  Scenario_5_Lower = run_scenario55(parameters)$value * 0.90,
  Scenario_5_Upper = run_scenario55(parameters)$value * 1.10
)
scenario2_after2025 <- results_df1 %>% filter(Time >= 2010)
scenario5_after2025 <- results_df1 %>% filter(Time >= 2010)
regional_plots[[68L]] <- {
ggplot(results_df1, aes(x = Time)) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  
  geom_ribbon(data = scenario2_after2025, aes(ymin = Scenario_2_Lower, ymax = Scenario_2_Upper, fill = "Scenario 2: ITN+IPTp"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = scenario5_after2025, aes(ymin = Scenario_5_Lower, ymax = Scenario_5_Upper, fill = "Scenario 5: ITN+ACT+SMC+IPTp+IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), linewidth = 0.7) +
  geom_line(data = scenario5_after2025, aes(y = Scenario_5, color = "Scenario 4: ITN+IPTp+IRS"), linewidth = 0.7) +
  
  geom_point(aes(y = Baseline, color = "Baseline"), size = 1.5) +
  geom_point(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), size = 1.5) +
  geom_point(data = scenario5_after2025, aes(y = Scenario_5, color = "Scenario 4: ITN+IPTp+IRS"), size = 1.5) +
  
  labs(
    title = "Malaria Incidence Rate (All clinical cases): Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Incidence rate (All clinical cases per 1000)",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 2: ITN" = "#2ca02c",
    "Scenario 4: ITN+IPTp+IRS" = "#8c564b"
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 2: ITN" = "#2ca02c",
    "Scenario 4: ITN+IPTp+IRS" = "#8c564b"
  )) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.7, "cm"),
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm')
  )+ scale_y_continuous(limits = c(0, NA), expand = c(0, 0))
}

# ---- Donga_clinicalCU5.R ----
# Focus on clinical outcomes in children under five.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  itn_usage_2=0.1,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    itn_usage= itn_donga$Userate
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
    dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 21900, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[69L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[70L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[71L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[72L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[73L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[74L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[75L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[76L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[77L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[78L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", 
                                  sheet = "Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[79L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[80L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[81L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[82L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}




















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[83L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in Donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[84L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in Donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}



























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
      if (times>day_2020){
        prop_smc=0.7 # Apply SMC only from July to October
      }
      else
      {
        prop_smc=0
      }
      
      if (times>day_2007){
        prop_iptp=0.5
      }else{prop_iptp=0}
      if (times >= day_2025 & times < day_2026) {
        itn = 0.7
        rho=1/180
        rho1=1/365
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.8
        rho=1/180
        rho1=1/365
      } else if (times >= day_2027) {
        itn = 0.9
        rho=1/180
        rho1=1/365
      }
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      seasonal_smc = smc_season(times) * prop_smc
      
     
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate1"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
        if (times>day_2020){
          prop_smc=0.7 # Apply SMC only from July to October
        }
        else
        {
          prop_smc=0
        }

        if (times>day_2007){
          prop_iptp=0.5
        }else{prop_iptp=0}

        if (times >= day_2025 & times < day_2026) {
          itn = 0.7
          prop_smc = 0.8
          rho=1/180
          rho1=1/365
        } else if (times >= day_2026 & times < day_2027) {
          itn = 0.8
          prop_smc = 0.85
          rho=1/180
          rho1=1/365
        } else if (times >= day_2027) {
          itn = 0.9
          prop_smc = 0.85
          rho=1/180
          rho1=1/365
        }
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      seasonal_smc = smc_season(times) * prop_smc
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate1"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  }

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      }
      else
      {
        seasonal_smc=0
      }
      
      if (times>5840){
        prop_iptp=0.5
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("IncidenceRate1"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
}



results_df1 <- data.frame(
  Time = run_baseline5(parameters)$year,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_2 = run_scenario25(parameters)$value,
  Scenario_3 = run_scenario35(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_2_Lower = run_scenario25(parameters)$value * 0.90,
  Scenario_2_Upper = run_scenario25(parameters)$value * 1.10,
  Scenario_3_Lower = run_scenario35(parameters)$value * 0.90,
  Scenario_3_Upper = run_scenario35(parameters)$value * 1.10
)
scenario2_after2025 <- results_df1 %>% filter(Time >= 2010)
scenario3_after2025 <- results_df1 %>% filter(Time >= 2010)
regional_plots[[85L]] <- {
ggplot(results_df1, aes(x = Time)) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  
  geom_ribbon(data = scenario2_after2025, aes(ymin = Scenario_2_Lower, ymax = Scenario_2_Upper, fill = "Scenario 2: ITN"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = scenario3_after2025, aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), linewidth = 0.7) +
  geom_line(data = scenario3_after2025, aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  
  geom_point(aes(y = Baseline, color = "Baseline"), size = 1.5) +
  geom_point(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), size = 1.5) +
  geom_point(data = scenario3_after2025, aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), size = 1.5) +
  
  labs(
    title = "Malaria Incidence Rate (Clinical cases) among CU5: Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Incidence rate (Clinical cases among CU5 per 1000)",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 2: ITN" = "#2ca02c",
    "Scenario 3: ITN+SMC" = "#d62728"
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 2: ITN" = "#2ca02c",
    "Scenario 3: ITN+SMC" = "#d62728"
  )) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.7, "cm"),
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm')
  )+ scale_y_continuous(limits = c(0, NA), expand = c(0, 0))
}










library(ggplot2)
library(grid)
library(scales)

p_donga_cu5 <- ggplot(results_df1, aes(x = Time)) +
  

geom_ribbon(
  aes(
    ymin = Baseline_Lower,
    ymax = Baseline_Upper,
    fill = "Baseline"
  ),
  alpha = 0.18,
  colour = NA,
  show.legend = FALSE
) +
  
  geom_ribbon(
    data = scenario2_after2025,
    aes(
      x = Time,
      ymin = Scenario_2_Lower,
      ymax = Scenario_2_Upper,
      fill = "Scenario 2: ITN"
    ),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  
  geom_ribbon(
    data = scenario3_after2025,
    aes(
      x = Time,
      ymin = Scenario_3_Lower,
      ymax = Scenario_3_Upper,
      fill = "Scenario 3: ITN + SMC"
    ),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  

geom_line(
  aes(
    y = Baseline,
    colour = "Baseline"
  ),
  linewidth = 1.2
) +
  
  geom_line(
    data = scenario2_after2025,
    aes(
      x = Time,
      y = Scenario_2,
      colour = "Scenario 2: ITN"
    ),
    linewidth = 1.2
  ) +
  
  geom_line(
    data = scenario3_after2025,
    aes(
      x = Time,
      y = Scenario_3,
      colour = "Scenario 3: ITN + SMC"
    ),
    linewidth = 1.2
  ) +
  

geom_point(
  aes(
    y = Baseline,
    colour = "Baseline"
  ),
  size = 2.6
) +
  
  geom_point(
    data = scenario2_after2025,
    aes(
      x = Time,
      y = Scenario_2,
      colour = "Scenario 2: ITN"
    ),
    size = 2.6
  ) +
  
  geom_point(
    data = scenario3_after2025,
    aes(
      x = Time,
      y = Scenario_3,
      colour = "Scenario 3: ITN + SMC"
    ),
    size = 2.6
  ) +
  

labs(
  x = "Year",
  y = "Malaria incidence among children under five\n(cases per 1,000 population)",
  colour = NULL,
  fill = NULL
) +
  

scale_colour_manual(
  values = c(
    "Baseline" = "#1F77B4",
    "Scenario 2: ITN" = "#2CA02C",
    "Scenario 3: ITN + SMC" = "#D62728"
  ),
  breaks = c(
    "Baseline",
    "Scenario 2: ITN",
    "Scenario 3: ITN + SMC"
  )
) +
  
  scale_fill_manual(
    values = c(
      "Baseline" = "#1F77B4",
      "Scenario 2: ITN" = "#2CA02C",
      "Scenario 3: ITN + SMC" = "#D62728"
    )
  ) +
  

scale_y_continuous(
  limits = c(0, NA),
  expand = expansion(mult = c(0, 0.04)),
  labels = label_number(
    accuracy = 1,
    big.mark = ","
  )
) +
  
  scale_x_continuous(
    breaks = pretty_breaks(n = 7),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  

guides(
  colour = guide_legend(
    nrow = 1,
    byrow = TRUE,
    override.aes = list(
      linewidth = 1.6,
      size = 4
    )
  ),
  fill = "none"
) +
  

theme_classic(base_size = 12) +
  
  theme(
    
    plot.title = element_blank(),
    
    axis.title.x = element_text(
      size = 13,
      face = "bold",
      margin = margin(t = 10)
    ),
    
    axis.title.y = element_text(
      size = 13,
      face = "bold",
      margin = margin(r = 10)
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.6,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.5,
      colour = "black"
    ),
    
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 10.5,
      colour = "black"
    ),
    
    legend.key.width = unit(1.15, "cm"),
    legend.key.height = unit(0.55, "cm"),
    legend.spacing.x = unit(0.30, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    
    plot.margin = margin(
      t = 10,
      r = 12,
      b = 10,
      l = 10
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

regional_plots[[86L]] <- {
p_donga_cu5
}

regional_figure_args[[1L]] <- list(
  filename = "Fig_Donga_CU5_Scenarios.tiff",
  plot = p_donga_cu5,
  device = "tiff",
  width = 7.5,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

# ---- Donga_reportedcases.R ----
# Compare the reported malaria case series with the model output.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the net coverage input for this region.
itn_donga <- read_excel("itn_donga.xlsx")
tau_donga <- read_excel("tau_donga.xlsx")
rho_donga <- read_excel("rho_donga.xlsx")

# Set the parameters for the reference simulation.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05, 
  omega1=0.1,
  p_a = 0.2, 
  p_a4=0.2,
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_eff=0.65,
  BR=0.046900,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  alpha=0.2/365,
  alpha2=0.2/365,
  alpha1=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.25,
  zeta_a1=0.25,
  a = 0.45,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15 ,  #mortality rate: mosquito
  epsilon=1/20,
  epsilon1=1/10,
  tau_sev=1/10,
  tau_sev1=1/10,
  r_sev=1/5,
  r_sev1=1/10,
  mu_sev1=0.1/30,
  mu_sev2=0.15/50,
  zeta_b=0.1,
  amp1 = 0.1,
  phi1 = 2.5,
  amp2 = 0.1,
  phi2= 6.5
)



# Set the starting sizes of the human and mosquito compartments.
state <- c(
  S_under2 = 23626.63, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=23626.63, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 23626.63, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 410178, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)


# Set the part of the year when seasonal malaria chemoprevention is active.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
irs_donga <- read_excel("irs_donga.xlsx")
# Calculate the rates of change for the model compartments and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_donga$Value3
    tau_t=tau_donga$Time
    itn_usage= itn_donga$Userate
    rho_a=rho_donga$Value3
    rho_t=rho_donga$Time
    itn_cov = itn_donga$Value1 
    itn_t =itn_donga$Time
    irs_cov = irs_donga$Value1 
    pseek1=irs_donga$Value2
    irs_t =irs_donga$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    if (times>10584){
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
    }
    else
    {
      seasonal_smc=0
    }
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
    }
    P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
      S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
      S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
      S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
    seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
    
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
    dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
    dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
    dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
    dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
    dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
    dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
    dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
    dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
    dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
    dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
    dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
    dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
    dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
    dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
    dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
    dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
    dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
    dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
    dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
    
    dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
    dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
    dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
    dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
    dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
    dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
    dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
    dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
    dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
    
    dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
    dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
    dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
    dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
    dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
    dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
    dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
    dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
    dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
    dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
    dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
    dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
    dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
    dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
    dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
    dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
    
    list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
           dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
           dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
           dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}

start_year <- 1991

# Use daily time steps before aggregating the results by year.
times <- seq(1, 21900, by = 1)  

# Solve the reference model from the initial state.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

regional_plots[[87L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+C_510+Ct_510+Ct_25+Sev_25+Sev_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         # Take differences of the cumulative counters to get new events per step.
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



regional_plots[[88L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



regional_plots[[89L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
regional_plots[[90L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


regional_plots[[91L]] <- {
df1 %>% 
  filter(variable %in% c("P")) %>% 
  ggplot()+
  geom_line(aes(x = time, y=value))+
  theme_minimal() +
  labs(title = "Populations", y =("population")) +
  ylim(0, 120000000)
}


output_df_annual <- output_df %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
regional_plots[[92L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                  S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


regional_plots[[93L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence1",, x=("year"), y =("new infections"))
}

regional_plots[[94L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence22",, x=("year"), y =("new infections"))
}

regional_plots[[95L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence2", x=("year"), y =("new infections"))
}

regional_plots[[96L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria prevalence", x=("year"), y =("new infections"))
}

# Read the observed prevalence series for comparison with the simulation.
prevalence_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/prevalence_donga.xlsx")
clinic1<-as.numeric(prevalence_donga$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed clinical case data for this region.
clinical_data_donga <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", 
                                  sheet = "Donga")
clinic<-as.numeric(clinical_data_donga$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


regional_plots[[97L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


regional_plots[[98L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in donga region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands: match the simulated and observed years before calculating residuals.
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

# Summarise the residuals used to draw the bands.
stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[99L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Incidence with Confidence Intervals",
    x = "Year", y = "Incidence",
    colour = "Legend"
  ) +
  theme_minimal()
}





filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[100L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
  geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "#1f77b4"
  ) +
  
  scale_colour_manual(
    values = c("Simulated" = "red", "Observed" = "black")
  ) +
  
  labs(
    title = "Malaria Prevalence with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}



incidence_stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual, na.rm = TRUE),
    sd_residual   = sd(residual, na.rm = TRUE),
    lower_ci      = mean_residual - 1.96 * sd_residual,
    upper_ci      = mean_residual + 1.96 * sd_residual
  )

merged_data <- merged_data %>%
  mutate(
    lower_bound = pmax(
      0,
      simulated_value + incidence_stats$lower_ci
    ),
    upper_bound = simulated_value + incidence_stats$upper_ci
  )
print(stats)


prevalence_stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual, na.rm = TRUE),
    sd_residual   = sd(residual, na.rm = TRUE),
    lower_ci      = mean_residual - 1.96 * sd_residual,
    upper_ci      = mean_residual + 1.96 * sd_residual
  )

merged1_data <- merged1_data %>%
  mutate(
    lower_bound = pmax(
      0,
      simulated_value + prevalence_stats$lower_ci
    ),
    upper_bound = simulated_value + prevalence_stats$upper_ci
  )


p4 <- ggplot(merged1_data, aes(x = year)) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    fill = "red",
    alpha = 0.20
  ) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    fill = "blue",
    alpha = 0.20
  ) +
  geom_line(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      y = simulated_value,
      colour = "Fitted (2010–2018)"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      y = simulated_value,
      colour = "Fitted (2010–2018)"
    ),
    size = 3
  ) +
  
  geom_line(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      y = simulated_value,
      colour = "Validated (2019–2022)"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    data = merged1_data %>% filter(year >= 2019),
    aes(
      y = simulated_value,
      colour = "Validated (2019–2022)"
    ),
    size = 3
  ) +
  
  geom_line(
    aes(
      y = clinic1,
      colour = "Observed"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    aes(
      y = clinic1,
      colour = "Observed"
    ),
    size = 3
  ) +
  
  scale_colour_manual(
    values = c(
      "Observed" = "black",
      "Fitted (2010–2018)" = "red",
      "Validated (2019–2022)" = "blue"
    ),
    breaks = c(
      "Observed",
      "Fitted (2010–2018)",
      "Validated (2019–2022)"
    )
  ) +
  
  scale_x_continuous(
    breaks = seq(2010, 2022, by = 2),
    limits = c(2010, 2022),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Prevalence per 100 children",
    colour = NULL
  ) +
  
  theme_classic(
    base_family = "Arial",
    base_size = 10
  ) +
  
  theme(
    plot.title = element_blank(),
    
    axis.title = element_text(
      size = 13,
      colour = "black",
      face = "plain"
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.5
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 12,
      colour = "black"
    ),
    
    legend.key.width = unit(1.6, "cm"),
    legend.key.height = unit(0.8, "cm"),
    
    legend.spacing.x = unit(0.5, "cm"),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = 2,
        size = 5
      )
    )
  )
regional_plots[[101L]] <- {
p4
}



incidence_stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual, na.rm = TRUE),
    sd_residual   = sd(residual, na.rm = TRUE),
    lower_ci      = mean_residual - 1.96 * sd_residual,
    upper_ci      = mean_residual + 1.96 * sd_residual
  )

merged_data <- merged_data %>%
  mutate(
    lower_bound = pmax(
      0,
      simulated_value + incidence_stats$lower_ci
    ),
    upper_bound = simulated_value + incidence_stats$upper_ci
  )


prevalence_stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual, na.rm = TRUE),
    sd_residual   = sd(residual, na.rm = TRUE),
    lower_ci      = mean_residual - 1.96 * sd_residual,
    upper_ci      = mean_residual + 1.96 * sd_residual
  )

merged1_data <- merged1_data %>%
  mutate(
    lower_bound = pmax(
      0,
      simulated_value + prevalence_stats$lower_ci
    ),
    upper_bound = simulated_value + prevalence_stats$upper_ci
  )


p_inc1 <- ggplot(merged_data, aes(x = year)) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    fill = "red",
    alpha = 0.20
  ) +
  
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    fill = "blue",
    alpha = 0.20
  ) +
  geom_line(
    data = merged_data %>% filter(year <= 2018),
    aes(
      y = simulated_value,
      colour = "Fitted (2010–2018)"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    data = merged_data %>% filter(year <= 2018),
    aes(
      y = simulated_value,
      colour = "Fitted (2010–2018)"
    ),
    size = 3
  ) +
  
  geom_line(
    data = merged_data %>% filter(year >= 2018),
    aes(
      y = simulated_value,
      colour = "Validated (2019–2022)"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    data = merged_data %>% filter(year >= 2019),
    aes(
      y = simulated_value,
      colour = "Validated (2019–2022)"
    ),
    size = 3
  ) +
  
  geom_line(
    aes(
      y = clinic,
      colour = "Observed"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    aes(
      y = clinic,
      colour = "Observed"
    ),
    size = 3
  ) +
  
  scale_colour_manual(
    values = c(
      "Observed" = "black",
      "Fitted (2010–2018)" = "red",
      "Validated (2019–2022)" = "blue"
    ),
    breaks = c(
      "Observed",
      "Fitted (2010–2018)",
      "Validated (2019–2022)"
    )
  ) +
  
  scale_x_continuous(
    breaks = seq(2010, 2022, by = 2),
    limits = c(2010, 2022),
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  labs(
    x = "Year",
    y = "Incidence rate per 1000",
    colour = NULL
  ) +
  
  theme_classic(
    base_family = "Arial",
    base_size = 10
  ) +
  
  theme(
    plot.title = element_blank(),
    
    axis.title = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.5
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 12,
      colour = "black"
    ),
    
    legend.key.width = unit(1.6, "cm"),
    legend.key.height = unit(0.8, "cm"),
    legend.spacing.x = unit(0.5, "cm"),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = 2,
        size = 5
      )
    )
  )
regional_plots[[102L]] <- {
p_inc1
}
library(patchwork)
p_donga<-p4/p_inc1





p_donga <- (p4 / p_inc1) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 18,
      face = "bold",
      colour = "black"
    )
  )


regional_plots[[103L]] <- {
p_donga
}

regional_figure_args[[2L]] <- list(
  filename = "Fig_Donga_Model_Fit.tiff",
  plot = p_donga,
  device = "tiff",
  width = 7.5,
  height = 9,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)


















filtered1_data <- df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%
  filter(year >= 2010 & year <= 2022)

merged1_data <- filtered1_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed4, by = "year") %>% # Join with observed data
  mutate(residual = clinic1 - simulated_value) # Calculate residuals

stats <- merged1_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[104L]] <- {
ggplot(merged1_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged1_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged1_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic1, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic1, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged1_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged1_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Prevalence in Donga with Confidence Intervals",
    x = "Year", y = "Prevalence",
    colour = "Legend"
  ) +
  theme_minimal()
}










filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%
  filter(year >= 2010 & year <= 2022)

merged_data <- filtered_data %>%
  select(year, simulated_value = value) %>% # Adjust column name for simulated data
  inner_join(observed5, by = "year") %>% # Join with observed data
  mutate(residual = clinic - simulated_value) # Calculate residuals

stats <- merged_data %>%
  summarise(
    mean_residual = mean(residual),
    sd_residual = sd(residual),
    lower_ci = mean_residual - 1.96 * sd_residual,
    upper_ci = mean_residual + 1.96 * sd_residual
  )

print(stats)

regional_plots[[105L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"), 
    data = merged_data %>% filter(year <= 2018), size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"), 
    data = merged_data %>% filter(year >= 2018), size = 2
  ) +
  
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), size = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "red"
  ) +
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2, fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    title = "Malaria Incidence rate in Donga with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Intervention scenarios: use the same simulation grid for each comparison.
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
        if (times >= day_2025 & times < day_2026) {
          itn = 0.7
          pseek = 0.48
          rho=1/180
          rho1=1/365
        } else if (times >= day_2026 & times < day_2027) {
          itn = 0.8
          pseek = 0.58
          rho=1/180
          rho1=1/365
        } else if (times >= day_2027) {
          itn = 0.9
          pseek = 0.68
          rho=1/180
          rho1=1/365
        }
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      }
      else
      {
        seasonal_smc=0
      }

      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("Inc22"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
  
}


run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
      day_2028 = 13505  # 2028 in days
      day_2029 = 13870  # 2029 in days
      
      
    
        if (times>day_2020 & times < day_2025 ){
          prop_smc=0.7 # Apply SMC only from July to October
        }else
        {
          prop_smc=0
        }
        
        if (times>day_2007 & times < day_2025){
          prop_iptp=0.5
        }else
        {
          prop_iptp=0
        }
      
        if (times >= day_2025 & times < day_2026) {
          itn = 0.7 
          prop_smc = 0.8
          prop_iptp = 0.6 
          pseek = 0.6
          irs = 0.54
          rho=1/365
          rho1=1/365
        } else if (times >= day_2026 & times < day_2027) {
          itn = 0.8
          prop_smc = 0.85
          prop_iptp = 0.7
          pseek = 0.7
          irs = 0.54
          rho=1/365
          rho1=1/365
        } 
        else if (times >= day_2028) {
          itn = 0.9
          prop_smc = 0.85
          prop_iptp = 0.7
          pseek = 0.8
          irs = 0.54
          rho=1/365
          rho1=1/365
        }
        
        
      tau_a=tau_donga$Value4
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      seasonal_smc = smc_season(times) * prop_smc
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("Inc22"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
  
}

# Keep the baseline for comparison with the intervention runs.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_donga$Value3
      tau_t=tau_donga$Time
      itn_usage= itn_donga$Userate
      rho_a=rho_donga$Value3
      rho_t=rho_donga$Time
      itn_cov = itn_donga$Value1 
      itn_t =itn_donga$Time
      irs_cov = irs_donga$Value1 
      pseek1=irs_donga$Value2
      irs_t =irs_donga$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      }
      else
      {
        seasonal_smc=0
      }
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
      }
      P<- S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a1*A_510 + C_510+zeta_b*Ct_510+zeta_a1*A_25 + C_25+zeta_b*Ct_25+zeta_a*A_under2 +zeta_b*Ct_under2+ C_under2+ zeta_a*A_adult + C_adult+ zeta_b*Ct_adult+ zeta_a*A_adult1 + C_adult1+ zeta_b*Ct_adult1+zeta_a*A_adult2 + C_adult2+zeta_b*Ct_adult2+zeta_a*A_adult3+Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2
      seas <- (1 + amp1 * (cos(2 * pi * times / 365 - phi1))^peak +   amp2 * (cos(4* pi * times / 365 - phi2))^peak)
      
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2+gamma_smc*P_smc2 - r_smc * seasonal_smc * S_under2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*(C_under2)-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a4) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a4) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25+gamma_smc*P_smc25 - r_smc * seasonal_smc * S_25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega1 * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega1 * p_a * E_25 - delta1 * A_25+gamma1*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega1 * (1 - p_a) *(1-pseek)* E_25-gamma1*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon1*Sev_25-nu*C_25
      dCt_25=omega1 * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev1+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev1*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega1 * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega1 * p_a * E_510 - delta1 * A_510+gamma1*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega1 * (1 - p_a) *(1-pseek)* E_510 -gamma1*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon1*Sev_510-nu*C_510
      dCt_510=omega1 * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon1 + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev1+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev1*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*(C_adult) - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) *(1-pseek)* E_adult -gamma*C_adult-mu_h*C_adult+alpha*C_510+epsilon*Sev_adult-nu*C_adult
      dCt_adult=omega * (1 - p_a) *pseek* E_adult - tau * Ct_adult-mu_h*Ct_adult+alpha*Ct_under2
      dSev_adult=nu*C_adult - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult+alpha*Sev_under2
      dH_adult=tau_sev*Sev_adult - (r_sev+ mu_sev2 + mu_h)*H_adult+alpha*H_under2
      dT_adult <- tau*Ct_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult+r_sev*H_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*(C_adult1)-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)*(1-pseek)* E_adult1 -gamma*C_adult1-mu_h*C_adult1+epsilon*Sev_adult1-nu*C_adult1
      dCt_adult1=omega * (1 - p_a) *pseek* E_adult1 - tau * Ct_adult1-mu_h*Ct_adult1
      dSev_adult1=nu*C_adult1 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult1
      dH_adult1=tau_sev*Sev_adult1 - (r_sev+ mu_sev2 + mu_h)*H_adult1
      dT_adult1 <- tau * Ct_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 +r_sev*H_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*(C_adult2)-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) *(1-pseek)* E_adult2 - gamma * C_adult2-mu_h*C_adult2+epsilon*Sev_adult2-nu*C_adult2
      dCt_adult2=omega * (1 - p_a) *pseek* E_adult2 - tau * Ct_adult2-mu_h*Ct_adult2
      dSev_adult2=nu*C_adult2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_adult2
      dH_adult2=tau_sev*Sev_adult2 - (r_sev+ mu_sev2 + mu_h)*H_adult2
      dT_adult2 <- tau * Ct_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=omega * (1 - p_a) *pseek* (E_under2+ E_25) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25)
      dCInc2=omega * (1 - p_a) *pseek* (E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2) + omega * (1 - p_a) *(1-pseek)*(E_under2+ E_25+ E_510+ E_adult+ E_adult1+ E_adult2)
      dIncidence<-tau * (Ct_under2+Ct_25+Ct_510+Ct_adult+Ct_adult1+Ct_adult2)+tau_sev*(Sev_under2+Sev_25+Sev_510+Sev_adult+Sev_adult1+Sev_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2,dCt_under2, dSev_under2, dH_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dCt_25, dSev_25, dH_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 ,dCt_510, dSev_510, dH_510, dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dCt_adult, dSev_adult, dH_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1,dCt_adult1, dSev_adult1, dH_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dCt_adult2, dSev_adult2, dH_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  
  output <- ode(y = state, times = times, func = model, parms = params)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
  
  
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 +Ct_under2+ Sev_under2+ H_under2+ T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult+ Ct_adult+Sev_adult+H_adult+ T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + Ct_adult1+Sev_adult1+H_adult1+T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + Ct_adult2+Sev_adult2+H_adult2+T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510+Sev_25+Sev_510+Ct_25+Ct_510)/(S_25 + E_25 + A_25 + C_25 + Ct_25+ Sev_25+ H_25 +T_25 + R_25 +P_smc25+
                                                                                                                    S_510 + E_510 + A_510 + C_510+Ct_510+Sev_510+H_510 + T_510 + R_510),
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
  
  
  df1_annual<-df1_annual %>%
    filter(variable %in% c("Inc22"))%>%filter(year >= 2010& year <= 2050) %>%
    group_by(variable) %>%
    return(df1_annual)
  
}



results_df1 <- data.frame(
  Time = run_baseline5(parameters)$year,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_1 = run_scenario15(parameters)$value,
  Scenario_5 = run_scenario55(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.90,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.10,  # 5% upper
  Scenario_1_Lower = run_scenario15(parameters)$value * 0.90,
  Scenario_1_Upper = run_scenario15(parameters)$value * 1.10,
  Scenario_5_Lower = run_scenario55(parameters)$value * 0.90,
  Scenario_5_Upper = run_scenario55(parameters)$value * 1.10
)
scenario1_after2025 <- results_df1 %>% filter(Time >= 2010)
scenario5_after2025 <- results_df1 %>% filter(Time >= 2010)
regional_plots[[106L]] <- {
ggplot(results_df1, aes(x = Time)) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  
  geom_ribbon(data = scenario1_after2025, aes(ymin = Scenario_1_Lower, ymax = Scenario_1_Upper, fill = "Scenario 1: ITN+ACT"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = scenario5_after2025, aes(ymin = Scenario_5_Lower, ymax = Scenario_5_Upper, fill = "Scenario 4: ITN+ACT+SMC+IPTp+IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(data = scenario1_after2025, aes(y = Scenario_1, color = "Scenario 1: ITN+ACT"), linewidth = 0.7) +
  geom_line(data = scenario5_after2025, aes(y = Scenario_5, color = "Scenario 4: ITN+ACT+IPTp+IRS"), linewidth = 0.7) +
  
  geom_point(aes(y = Baseline, color = "Baseline"), size = 1.5) +
  geom_point(data = scenario1_after2025, aes(y = Scenario_1, color = "Scenario 1: ITN+ACT"), size = 1.5) +
  geom_point(data = scenario5_after2025, aes(y = Scenario_5, color = "Scenario 4: ITN+ACT+IPTp+IRS"), size = 1.5) +
  geom_point(data = observed5, aes(x = year, y = incidence, colour = "Observed incidence"), size = 2) +
  geom_line(data = observed5, aes(x = year, y = incidence, colour = "Observed incidence"), size = 1) +
  
  labs(
    title = "Malaria Incidence Rate (Estimate of all reported treated cases): Baseline vs Scenarios in Donga Region",
    x = "Time (years)",
    y = "Incidence rate (Estimate of all reported treated cases per 1000)",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 1: ITN+ACT" = "#ff7f0e",
    "Scenario 4: ITN+ACT+IPTp+IRS" = "#8c564b",
    "Observed incidence" = "black"
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",
    "Scenario 1: ITN+ACT" = "#ff7f0e",
    "Scenario 4: ITN+ACT+IPTp+IRS" = "#8c564b"
  )) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.7, "cm"),
    legend.position = "bottom",
    legend.spacing.x = unit(0.5, 'cm')
  )+ scale_y_continuous(limits = c(0, NA), expand = c(0, 0))
}








library(ggplot2)
library(grid)
library(scales)

p_donga <- ggplot(results_df1, aes(x = Time)) +
  
  geom_ribbon(
    aes(
      ymin = Baseline_Lower,
      ymax = Baseline_Upper,
      fill = "Baseline"
    ),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  
  geom_ribbon(
    data = scenario1_after2025,
    aes(
      x = Time,
      ymin = Scenario_1_Lower,
      ymax = Scenario_1_Upper,
      fill = "Scenario 1: ITN + ACT"
    ),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  
  geom_ribbon(
    data = scenario5_after2025,
    aes(
      x = Time,
      ymin = Scenario_5_Lower,
      ymax = Scenario_5_Upper,
      fill = "Scenario 4: ITN + ACT + SMC + IPTp + IRS"
    ),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  
  geom_line(
    aes(
      y = Baseline,
      colour = "Baseline"
    ),
    linewidth = 1.2
  ) +
  
  geom_line(
    data = scenario1_after2025,
    aes(
      x = Time,
      y = Scenario_1,
      colour = "Scenario 1: ITN + ACT"
    ),
    linewidth = 1.2
  ) +
  
  geom_line(
    data = scenario5_after2025,
    aes(
      x = Time,
      y = Scenario_5,
      colour = "Scenario 4: ITN + ACT + SMC + IPTp + IRS"
    ),
    linewidth = 1.2
  ) +
  
  geom_point(
    aes(
      y = Baseline,
      colour = "Baseline"
    ),
    size = 2.6
  ) +
  
  geom_point(
    data = scenario1_after2025,
    aes(
      x = Time,
      y = Scenario_1,
      colour = "Scenario 1: ITN + ACT"
    ),
    size = 2.6
  ) +
  
  geom_point(
    data = scenario5_after2025,
    aes(
      x = Time,
      y = Scenario_5,
      colour = "Scenario 4: ITN + ACT + SMC + IPTp + IRS"
    ),
    size = 2.6
  ) +
  
  geom_line(
    data = observed5,
    aes(
      x = year,
      y = incidence,
      colour = "Observed incidence"
    ),
    linewidth = 1.1
  ) +
  
  geom_point(
    data = observed5,
    aes(
      x = year,
      y = incidence,
      colour = "Observed incidence"
    ),
    size = 3
  ) +
  
  labs(
    x = "Year",
    y = "Malaria incidence\n(reported treated cases per 1,000 population)",
    colour = NULL,
    fill = NULL
  ) +
  
  scale_colour_manual(
    values = c(
      "Observed incidence" = "#000000",
      "Baseline" = "#1F77B4",
      "Scenario 1: ITN + ACT" = "#FF7F0E",
      "Scenario 4: ITN + ACT + SMC + IPTp + IRS" = "#8C564B"
    ),
    breaks = c(
      "Observed incidence",
      "Baseline",
      "Scenario 1: ITN + ACT",
      "Scenario 4: ITN + ACT + SMC + IPTp + IRS"
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Baseline" = "#1F77B4",
      "Scenario 1: ITN + ACT" = "#FF7F0E",
      "Scenario 4: ITN + ACT + SMC + IPTp + IRS" = "#8C564B"
    )
  ) +
  
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.04)),
    labels = label_number(
      accuracy = 1,
      big.mark = ","
    )
  ) +
  
  scale_x_continuous(
    breaks = pretty_breaks(n = 7),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(
        linewidth = 1.6,
        size = 4
      )
    ),
    fill = "none"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_blank(),
    
    axis.title.x = element_text(
      size = 13,
      face = "bold",
      margin = margin(t = 10)
    ),
    
    axis.title.y = element_text(
      size = 13,
      face = "bold",
      margin = margin(r = 10)
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.6,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.5,
      colour = "black"
    ),
    
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 10.5,
      colour = "black"
    ),
    
    legend.key.width = unit(1.15, "cm"),
    legend.key.height = unit(0.55, "cm"),
    legend.spacing.x = unit(0.3, "cm"),
    legend.spacing.y = unit(0.15, "cm"),
    
    plot.margin = margin(
      t = 10,
      r = 12,
      b = 10,
      l = 10
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

regional_plots[[107L]] <- {
p_donga
}


regional_figure_args[[3L]] <- list(
  filename = "Fig_Donga_Scenario1.tiff",
  plot = p_donga,
  device = "tiff",
  width = 7.5,
  height = 6.5,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

# Plots and figure exports
print(regional_plots[[1L]])
print(regional_plots[[2L]])
print(regional_plots[[3L]])
print(regional_plots[[4L]])
print(regional_plots[[5L]])
print(regional_plots[[6L]])
print(regional_plots[[7L]])
print(regional_plots[[8L]])
print(regional_plots[[9L]])
print(regional_plots[[10L]])
print(regional_plots[[11L]])
print(regional_plots[[12L]])
print(regional_plots[[13L]])
print(regional_plots[[14L]])
print(regional_plots[[15L]])
print(regional_plots[[16L]])
print(regional_plots[[17L]])
print(regional_plots[[18L]])
print(regional_plots[[19L]])
print(regional_plots[[20L]])
print(regional_plots[[21L]])
print(regional_plots[[22L]])
print(regional_plots[[23L]])
print(regional_plots[[24L]])
print(regional_plots[[25L]])
print(regional_plots[[26L]])
print(regional_plots[[27L]])
print(regional_plots[[28L]])
print(regional_plots[[29L]])
print(regional_plots[[30L]])
print(regional_plots[[31L]])
print(regional_plots[[32L]])
print(regional_plots[[33L]])
print(regional_plots[[34L]])
print(regional_plots[[35L]])
print(regional_plots[[36L]])
print(regional_plots[[37L]])
print(regional_plots[[38L]])
print(regional_plots[[39L]])
print(regional_plots[[40L]])
print(regional_plots[[41L]])
print(regional_plots[[42L]])
print(regional_plots[[43L]])
print(regional_plots[[44L]])
print(regional_plots[[45L]])
print(regional_plots[[46L]])
print(regional_plots[[47L]])
print(regional_plots[[48L]])
print(regional_plots[[49L]])
print(regional_plots[[50L]])
print(regional_plots[[51L]])
print(regional_plots[[52L]])
print(regional_plots[[53L]])
print(regional_plots[[54L]])
print(regional_plots[[55L]])
print(regional_plots[[56L]])
print(regional_plots[[57L]])
print(regional_plots[[58L]])
print(regional_plots[[59L]])
print(regional_plots[[60L]])
print(regional_plots[[61L]])
print(regional_plots[[62L]])
print(regional_plots[[63L]])
print(regional_plots[[64L]])
print(regional_plots[[65L]])
print(regional_plots[[66L]])
print(regional_plots[[67L]])
print(regional_plots[[68L]])
print(regional_plots[[69L]])
print(regional_plots[[70L]])
print(regional_plots[[71L]])
print(regional_plots[[72L]])
print(regional_plots[[73L]])
print(regional_plots[[74L]])
print(regional_plots[[75L]])
print(regional_plots[[76L]])
print(regional_plots[[77L]])
print(regional_plots[[78L]])
print(regional_plots[[79L]])
print(regional_plots[[80L]])
print(regional_plots[[81L]])
print(regional_plots[[82L]])
print(regional_plots[[83L]])
print(regional_plots[[84L]])
print(regional_plots[[85L]])
print(regional_plots[[86L]])
do.call(ggplot2::ggsave, regional_figure_args[[1L]])
print(regional_plots[[87L]])
print(regional_plots[[88L]])
print(regional_plots[[89L]])
print(regional_plots[[90L]])
print(regional_plots[[91L]])
print(regional_plots[[92L]])
print(regional_plots[[93L]])
print(regional_plots[[94L]])
print(regional_plots[[95L]])
print(regional_plots[[96L]])
print(regional_plots[[97L]])
print(regional_plots[[98L]])
print(regional_plots[[99L]])
print(regional_plots[[100L]])
print(regional_plots[[101L]])
print(regional_plots[[102L]])
print(regional_plots[[103L]])
do.call(ggplot2::ggsave, regional_figure_args[[2L]])
print(regional_plots[[104L]])
print(regional_plots[[105L]])
print(regional_plots[[106L]])
print(regional_plots[[107L]])
do.call(ggplot2::ggsave, regional_figure_args[[3L]])
