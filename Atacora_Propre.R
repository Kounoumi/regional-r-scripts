# First simulation: Atacora baseline and annual outcomes
# Keep each figure with its current inputs; draw and save the figures at the end.
atacora_plots <- list()
atacora_figure_args <- list()

# ---- AtacoraInc1.R ----
# Track Inc1 from the cumulative CInc1 counter and compare the annual series with the observations.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 17145, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[1L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[2L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[3L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[4L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[5L]] <- {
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
atacora_plots[[6L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[7L]] <- {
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

atacora_plots[[8L]] <- {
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

atacora_plots[[9L]] <- {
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

atacora_plots[[10L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[11L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[12L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[13L]] <- {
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

atacora_plots[[14L]] <- {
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

atacora_plots[[15L]] <- {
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
    title = "Malaria Prevalence in Atacora with Confidence Intervals",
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

atacora_plots[[16L]] <- {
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
    title = "Malaria Incidence rate in Atacora with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.45  # 45% in 2025
        pseek = 0.53 # 53% in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% in 2026
        pseek = 0.68 # 68% in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% in 2027
        pseek = 0.83 # 83% in 2027
      }
      if (times>10584 && times<=12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        itn_usage_2=0.9
        itn_eff=0.95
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        itn = 0.45  # 45% ITN in 2025
        prop_iptp = 0.65 # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_iptp = 0.80 # 80% IPTp in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_iptp = 0.95 # 95% IPTp in 2027
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
      }
      else
      {
        itn_usage_2=0.9
        itn_eff=0.95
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_smc = 1.00 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_smc = 1.00 # 100% SMC in 2027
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.15  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.30  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.45  # 45% IRS in 2027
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        itn = 0.60  # 60% ITN in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
      } else {
        itn = itn  # Keep baseline coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_smc = 0.85  # 85% SMC in 2025
      } else if (times >= day_2026) {
        prop_smc = 1.00  # 100% SMC from 2026 onward
      } else {
        prop_smc = 0  # No SMC before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_iptp = 0.65  # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        prop_iptp = 0.80  # 80% IPTp in 2026
      } else if (times >= day_2027) {
        prop_iptp = 0.95  # 95% IPTp in 2027
      } else {
        prop_iptp = prop_iptp  # Maintain previous value before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        pseek = 0.53  # 53% treatment seeking in 2025
      } else if (times >= day_2026 & times < day_2027) {
        pseek = 0.68  # 68% treatment seeking in 2026
      } else if (times >= day_2027) {
        pseek = 0.83  # 83% treatment seeking in 2027
      } else {
        pseek = pseek  # Keep previous coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.15  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.30  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.45  # 45% IRS in 2027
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



# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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

atacora_plots[[17L]] <- {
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
    title = "Malaria Incidence Rate among children under 5: Baseline vs Scenarios in Atacora Region",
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


# ---- ACTatacorascenario.R ----
# Compare the ACT scenarios with the baseline using the same starting population and time grid.


# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario15 <- function(params) {
  # Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584 && times<12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        itn=0.9
        itn_usage_2=0.9
        itn_eff=0.95
        pseek=1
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
      dC_under2 = omega * (1 - p_a) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) *(1-pseek)* E_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon*Sev_25-nu*C_25
      dCt_25=omega * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) *(1-pseek)* E_510 -gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon*Sev_510-nu*C_510
      dCt_510=omega * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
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
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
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
  # Solve the model from the initial state using the parameters for this run.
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>%
    group_by(variable) %>%
    return(df1)
  
  
}




run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584){
        prop_smc=prop_smc
      }
      else
      {
        prop_smc=0
      }
      if (times>5840&& times<10950){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=1
        itn=0.9
        itn_usage_2=0.9
        itn_eff=0.95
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
      dC_under2 = omega * (1 - p_a) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) *(1-pseek)* E_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon*Sev_25-nu*C_25
      dCt_25=omega * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) *(1-pseek)* E_510 -gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon*Sev_510-nu*C_510
      dCt_510=omega * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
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
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>%
    group_by(variable) %>%
    return(df1)
  
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      if (times>10584 && times<12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=1
        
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
        itn=0.9
        itn_usage_2=0.9
        itn_eff=0.95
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
      dC_under2 = omega * (1 - p_a) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) *(1-pseek)* E_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon*Sev_25-nu*C_25
      dCt_25=omega * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) *(1-pseek)* E_510 -gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon*Sev_510-nu*C_510
      dCt_510=omega * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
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
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>%
    group_by(variable) %>%
    return(df1)
  
}



run_scenario45 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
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
        irs=0.9
        irs_eff=0.95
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
      dC_under2 = omega * (1 - p_a) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) *(1-pseek)* E_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon*Sev_25-nu*C_25
      dCt_25=omega * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) *(1-pseek)* E_510 -gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon*Sev_510-nu*C_510
      dCt_510=omega * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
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
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}


# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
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
      dC_under2 = omega * (1 - p_a) *(1-pseek)* E_under2 -gamma*C_under2-alpha2*C_under2-mu_h*C_under2-nu*C_under2+epsilon*Sev_under2
      dCt_under2=omega * (1 - p_a) *pseek* E_under2 - tau * Ct_under2-alpha2*Ct_under2-mu_h*Ct_under2
      dSev_under2=nu*C_under2 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_under2-alpha2*Sev_under2
      dH_under2=tau_sev*Sev_under2 - (r_sev+ mu_sev2 + mu_h)*H_under2-alpha2*H_under2
      dT_under2 = tau * Ct_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2+r_sev*H_under2 -rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*(C_25)-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) *(1-pseek)* E_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2+epsilon*Sev_25-nu*C_25
      dCt_25=omega * (1 - p_a) *pseek* E_25 - tau * Ct_25-alpha1*Ct_25-mu_h*Ct_25+alpha2*Ct_under2
      dSev_25=nu*C_25 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_25-alpha1*Sev_25+alpha2*Sev_under2
      dH_25=tau_sev*Sev_25 - (r_sev+ mu_sev2 + mu_h)*H_25-alpha1*H_25+alpha2*H_under2
      dT_25 = tau * Ct_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25+r_sev*H_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*(C_510)-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) *(1-pseek)* E_510 -gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25+epsilon*Sev_510-nu*C_510
      dCt_510=omega * (1 - p_a) *pseek* E_510 - tau * Ct_510-alpha*Ct_510-mu_h*Ct_510+alpha1*Ct_25
      dSev_510=nu*C_510 - (epsilon + tau_sev + mu_sev1 + mu_h)*Sev_510-alpha*Sev_510+alpha1*Sev_25
      dH_510=tau_sev*Sev_510 - (r_sev+ mu_sev2 + mu_h)*H_510-alpha*H_510+alpha1*H_under2
      dT_510 = tau * Ct_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510+r_sev*H_510-alpha*R_510-mu_h*R_510+alpha1*R_510
      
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
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}




results_df1 <- data.frame(
  Time = run_baseline5(parameters)$time,  # Assuming year is in the Inc2 results
  Baseline = run_baseline5 (parameters)$value,  # Adjust based on your output
  Scenario_1 = run_scenario15 (parameters)$value, # Adjust based on your output
  Scenario_2 = run_scenario25 (parameters)$value, # Adjust based on your output
  Scenario_3 = run_scenario35 (parameters)$value, # Adjust based on your output
  Scenario_4 = run_scenario45 (parameters)$value # Adjust based on your output
  
  
  
  
)

atacora_plots[[18L]] <- {
ggplot(results_df1, aes(x = start_year + (Time / 365))) +
  geom_line(aes(y = Baseline, color = "Baseline")) +
  geom_line(aes(y = Scenario_1, color = "Scenario 1: ITN+Treatment")) +
  geom_line(aes(y = Scenario_2, color = "Scenario 2: ITN+IPTp")) +
  geom_line(aes(y = Scenario_3, color = "Scenario 3: ITN+SMC")) +
  geom_line(aes(y = Scenario_4, color = "Scenario 4: IRS")) +
  labs(title = "Malaria incidence: Baseline vs Scenarios in Atacora Region",
       x = "Time (years)",
       y = "Incidence",
       color = "Scenario") +
  scale_color_manual(values = c("Baseline" = "#1f77b4",          # Blue
                                "Scenario 1: ITN+Treatment" = "#ff7f0e",  # Orange
                                "Scenario 2: ITN+IPTp" = "#2ca02c",
                                "Scenario 3: ITN+SMC" = "#d62728" ,
                                "Scenario 4: IRS" = "purple"
                                
                                
  )) # Red
}
theme_minimal()







results_df1 <- data.frame(
  Time = run_baseline5(parameters)$time,  # Assuming year is in the Time results
  Baseline = run_baseline5(parameters)$value,
  Scenario_1 = run_scenario15(parameters)$value,
  Scenario_2 = run_scenario25(parameters)$value,
  Scenario_3 = run_scenario35(parameters)$value,
  Scenario_4 = run_scenario45(parameters)$value,
  Baseline_Lower = run_baseline5(parameters)$value * 0.95,  # 5% lower
  Baseline_Upper = run_baseline5(parameters)$value * 1.05,  # 5% upper
  Scenario_1_Lower = run_scenario15(parameters)$value * 0.95,
  Scenario_1_Upper = run_scenario15(parameters)$value * 1.05,
  Scenario_2_Lower = run_scenario25(parameters)$value * 0.95,
  Scenario_2_Upper = run_scenario25(parameters)$value * 1.05,
  Scenario_3_Lower = run_scenario35(parameters)$value * 0.95,
  Scenario_3_Upper = run_scenario35(parameters)$value * 1.05,
  Scenario_4_Lower = run_scenario45(parameters)$value * 0.95,
  Scenario_4_Upper = run_scenario45(parameters)$value * 1.05
)
library(ggplot2)
atacora_plots[[19L]] <- {
ggplot(results_df1, aes(x = start_year + (Time / 365))) +
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_1_Lower, ymax = Scenario_1_Upper, fill = "Scenario 1: ITN+Treatment"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_2_Lower, ymax = Scenario_2_Upper, fill = "Scenario 4: ITN+IPTp"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(aes(ymin = Scenario_4_Lower, ymax = Scenario_4_Upper, fill = "Scenario 4: IRS"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_1, color = "Scenario 1: ITN+Treatment"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_2, color = "Scenario 2: ITN+IPTp"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  geom_line(aes(y = Scenario_4, color = "Scenario 4: IRS"), linewidth = 0.7) +
  
  labs(
    title = "Malaria Incidence: Baseline vs Scenarios in Atacora Region",
    x = "Time (years)",
    y = "Incidence rate",
    color = "Scenario",
    fill = "Uncertainty"
  ) +
  
  scale_color_manual(values = c(
    "Baseline" = "#1f77b4",           # Blue
    "Scenario 1: ITN+Treatment" = "#ff7f0e",  # Orange
    "Scenario 2: ITN+IPTp" = "#2ca02c",       # Green
    "Scenario 3: ITN+SMC" = "#d62728",      # Red
    "Scenario 4: IRS" = "purple"             # Purple
  )) +
  scale_fill_manual(values = c(
    "Baseline" = "#1f77b4",           # Blue (lighter for shading)
    "Scenario 1: ITN+Treatment" = "#ff7f0e",
    "Scenario 2: ITN+IPTp" = "#2ca02c",
    "Scenario 3: ITN+SMC" = "#d62728",
    "Scenario 4: IRS" = "purple"
  )) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),  # Reduce text size in the legend
    legend.key.size = unit(0.5, "cm"),      # Reduce the size of legend keys
    legend.position = "bottom"
  )
}



# ---- AtacoraPrevalence.R ----
# Compare simulated and observed prevalence and keep the incidence series for the scenario analysis.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 17145, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[20L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[21L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[22L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[23L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[24L]] <- {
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
atacora_plots[[25L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[26L]] <- {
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

atacora_plots[[27L]] <- {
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

atacora_plots[[28L]] <- {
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

atacora_plots[[29L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[30L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[31L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[32L]] <- {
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

atacora_plots[[33L]] <- {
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

atacora_plots[[34L]] <- {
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
    title = "Malaria Prevalence in Atacora with Confidence Intervals",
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

atacora_plots[[35L]] <- {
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
    title = "Malaria Incidence rate in Atacora with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.45  # 45% in 2025
        pseek = 0.53 # 53% in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% in 2026
        pseek = 0.68 # 68% in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% in 2027
        pseek = 0.83 # 83% in 2027
      }
      if (times>10584 && times<=12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        itn_usage_2=0.9
        itn_eff=0.95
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        itn = 0.45  # 45% ITN in 2025
        prop_iptp = 0.65 # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_iptp = 0.80 # 80% IPTp in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_iptp = 0.95 # 95% IPTp in 2027
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
      }
      else
      {
        itn_usage_2=0.9
        itn_eff=0.95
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_smc = 1.00 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_smc = 1.00 # 100% SMC in 2027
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.15  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.30  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.45  # 45% IRS in 2027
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
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        itn = 0.60  # 60% ITN in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
      } else {
        itn = itn  # Keep baseline coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_smc = 0.85  # 85% SMC in 2025
      } else if (times >= day_2026) {
        prop_smc = 1.00  # 100% SMC from 2026 onward
      } else {
        prop_smc = 0  # No SMC before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        prop_iptp = 0.65  # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        prop_iptp = 0.80  # 80% IPTp in 2026
      } else if (times >= day_2027) {
        prop_iptp = 0.95  # 95% IPTp in 2027
      } else {
        prop_iptp = prop_iptp  # Maintain previous value before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        pseek = 0.53  # 53% treatment seeking in 2025
      } else if (times >= day_2026 & times < day_2027) {
        pseek = 0.68  # 68% treatment seeking in 2026
      } else if (times >= day_2027) {
        pseek = 0.83  # 83% treatment seeking in 2027
      } else {
        pseek = pseek  # Keep previous coverage before 2025
      }
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.15  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.30  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.45  # 45% IRS in 2027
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



# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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

atacora_plots[[36L]] <- {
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
    title = "Malaria Prevalence among children from 2 to 10: Baseline vs Scenarios in Atacora Region",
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


# ---- Atacora_fitting.R ----
# Compare the model with the data over 2010-2018 and check the fit against the later 2019-2022 period.
  library(deSolve)
  library(readxl)
  library(tidyverse)
  library(readxl)
  # Read the Atacora net coverage input. The other intervention inputs are read where they are used.
  itn_atacora <- read_excel("itn-atacora.xlsx")
  tau_atacora <- read_excel("tau_atacora.xlsx")
  rho_atacora <- read_excel("rho_atacora.xlsx")
  itn1_atacora <- read_excel("itn1_atacora.xlsx")
  
  # Set the parameter values for this run. The scenario functions below use their own parameter vectors.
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
    p_a = 0.2,         
    r_smc = 1/30,      
    prop_smc = 0.7,    
    r_iptp = 1/30,      
    prop_iptp = 0.5 ,    
    amp=0.5,
    phi=2/12, 
    peak=3,
    itn_cov_1=0.7,
    itn_eff=0.5,
    itn_usage_1=0.5,
    irs_cov=0.5,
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
    a = 0.5,  #Human biting rate
    b = 0.5,  #transmission efficiency M->H
    c=0.5,    #transmission efficiency H->M
    gamma_m = 1/10,  #incubation rate: mosquito
    m=3,  #mosquito-human ratio
    gamma = 1/5,       
    delta = 0.01,
    delta1=0.01,
    mu_m = 1/15    #mortality rate: mosquito
    
  )
  
  
  
  
  
  # Set the initial sizes of the human and mosquito compartments before solving the model.
  state <- c(
    S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 10000, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
    S_25=46573.07, E_25=10000,  A_25=10000,  C_25=10000, T_25=10000,  R_25=10000, P_smc25=0,
      S_510= 46573.07, E_510=10000, A_510=10000, C_510=10000 , T_510=10000, R_510=10000,
    S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 100000, T_adult = 10000, R_adult = 10000,P_iptp0=0,
    E_adult1 = 0, A_adult1 = 10000, C_adult1 = 100000, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
    E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
    E_adult3 = 0, A_adult3 = 10000, R_adult3 = 10000,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
  # Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
  smc_season <- function(time) {
    day_of_year <- time %% 365
    if (day_of_year >= 180 && day_of_year <= 300) {
      return(1)  # SMC is active during July to October
    } else {
      return(0)  # No SMC outside July to October
    }
  }
  # Read the indoor residual spraying coverage for Atacora.
  irs_atacora <- read_excel("irs_atacora.xlsx")
  # Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      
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
      P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
        S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
        S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
        E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0+P_iptp1+P_iptp2+P_iptp3
      
      Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
      seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
  
      lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
      
      dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
      dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
      dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
      dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
      dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
      dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
      dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
      dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
      dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
      dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
      dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
      dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
      dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
      dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
      
      dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
      dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
      dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
      dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
      dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
      dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
      
      dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
      dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
      dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
      dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
      dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
      dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
      dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
      dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
      dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
      dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
      dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
      dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
      dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
      
      dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
      dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
      dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
      dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
      dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
      dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
      
      dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
      dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
      dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
      dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
      
      dCInc1=lambda_1*(S_under2+S_25+S_510)
      dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
      dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
      
      list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
             dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
             dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
             dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
             dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
             dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
             dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
             dCInc1, dCInc2,dIncidence))
      
    })
  }
  start_year <- 1991
  
  # Set the daily solver grid. The output is grouped by year later for comparison with the observations.
  times <- seq(1, 15320, by = 1)  
  
  # Solve the model from the initial state using the parameters for this run.
  output <- ode(y = state, times = times, func = model, parms = parameters)
  
  output_df <- as.data.frame(output)
  
  output_df <- output_df %>%
    mutate(year = start_year + (time / 365))
  
atacora_plots[[37L]] <- {
  output_df %>%
    pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model", x = "Time", y = "Population")
}
  
  
  df1<-as_tibble(as.data.frame(output_df)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                    S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
           Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
atacora_plots[[38L]] <- {
  df1 %>%
    filter(variable %in% c("Inc1")) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}
atacora_plots[[39L]] <- {
  df1 %>%
    filter(variable %in% c("Inc2")) %>% filter(time >= 12410& time <= 15320) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[40L]] <- {
  df1 %>%
    filter(variable %in% c("Inc22")) %>% filter(time >= 12410& time <= 15320) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
  
  
atacora_plots[[41L]] <- {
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
atacora_plots[[42L]] <- {
  output_df_annual %>%
    pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
    ggplot(aes(x = year, y = value, color = variable)) +
    geom_line() +
    facet_wrap(~ variable, scales = "free") +
    theme_minimal() +
    labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}
  
  df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                     S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
           # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
           IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
    pivot_longer(names_to = "variable", cols = !1)
  
  
atacora_plots[[43L]] <- {
  df1_annual %>%
    filter(variable %in% c("IncidenceRate1")) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
    geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}
  
atacora_plots[[44L]] <- {
  df1_annual %>%
    filter(variable %in% c("Inc22")) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
    geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}
  
atacora_plots[[45L]] <- {
  df1_annual %>%
    filter(variable %in% c("IncidenceRate2")) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
    geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
  
atacora_plots[[46L]] <- {
  df1_annual %>%
    filter(variable %in% c("Prevalence")) %>% 
    group_by(variable) %>% 
    ggplot()+
    geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
    geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
    theme_minimal() +
    theme(legend.position = "none") +
    labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
  
  # Read the observed prevalence series used in the comparison plots.
  prevalence_atacora<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
  clinic1<-as.numeric(prevalence_atacora$Value)
  clinic1_2010_2018 <- clinic1[1:9]
  clinic1_2019_2022<-clinic1[10:13]
  observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
  observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)
  
  # Read the observed case data from the Atacora worksheet.
  clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
  clinic<-as.numeric(clinical_data_atacora$Value)
  clinic_2010_2018 <- clinic[1:9]
  clinic_2019_2022<-clinic[10:13]
  observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
  observed4<-data.frame(year = 2010:2022, prevalence = clinic1)
  
  
  observed5<-data.frame(year = 2010:2022, incidence = clinic)
  
  observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)
  
atacora_plots[[47L]] <- {
  df1_annual %>%
    filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
    ggplot(mapping = aes(x = year, y = value, colour = variable)) +
    geom_line() +
    geom_point() +
    geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
    geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
    labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
    theme_minimal()
}
  
  
atacora_plots[[48L]] <- {
  df1_annual %>%
    filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
    ggplot(mapping = aes(x = year, y = value, colour = variable)) +
    geom_line() +
    geom_point() +
    geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
    geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
    labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
    theme_minimal()
}
  
  Inc22_data <- df1_annual %>%filter(variable == "Inc22") %>%filter(year >= 2010 & year <= 2018)
  pre_data <- df1_annual %>%filter(variable == "Prevalence") %>%filter(year >= 2010 & year <= 2018)
  
  rmse <- sqrt(mean((observed$incidence - Inc22_data$value)^2))
  rmse1 <- sqrt(mean((observed1$prevalence - pre_data$value)^2))
  
  
# Confidence bands and comparisons with observed data
  filtered_data <- df1_annual %>%
    filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)
  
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
  
atacora_plots[[49L]] <- {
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
      values = c("Simulated" = "red", "Observed" = "#1f77b4")
    ) +
  
    labs(
      title = "Malaria Incidence with Confidence Intervals",
      x = "Year", y = "Incidence",
      colour = "Legend"
    ) +
    theme_minimal()
}
  
  
  
  
  
  
  
  
  library(dplyr)
  library(ggplot2)
  
  # Split the comparison by period so the fit and the later years can be plotted separately.
  data_2010_2018 <- merged_data %>%
    filter(year >= 2010 & year <= 2018)
  
  data_2019_2022 <- merged_data %>%
    filter(year >= 2019 & year <= 2022)
  
  summary(data_2010_2018) # Ensure simulated and observed values are present for all years
  summary(data_2019_2022)
  
  plot_2010_2018 <- ggplot(data_2010_2018, aes(x = year)) +
    geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
    geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
    geom_point(aes(y = clinic_2010_2018, colour = "Observed"), size = 2) +
    geom_line(aes(y = clinic_2010_2018, colour = "Observed"), size = 1) +
  
    geom_ribbon(
      aes(
        ymin = simulated_value + stats$lower_ci,
        ymax = simulated_value + stats$upper_ci
      ),
      alpha = 0.2, fill = "#1f77b4"
    ) +
  
    scale_colour_manual(values = c("Simulated" = "red", "Observed" = "#1f77b4")) +
    labs(
      title = "Malaria Incidence rate in atacora with Confidence Intervals",
      x = "Year", y = "Incidence rate ",
      colour = "Legend"
    ) +
    theme_minimal()
  
  plot_2019_2022 <- ggplot(data_2019_2022, aes(x = year)) +
    geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
    geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
    geom_point(aes(y = clinic_2019_2022, colour = "Observed"), size = 2) +
    geom_line(aes(y = clinic_2019_2022, colour = "Observed"), size = 1) +
  
    geom_ribbon(
      aes(
        ymin = simulated_value + stats$lower_ci,
        ymax = simulated_value + stats$upper_ci
      ),
      alpha = 0.2, fill = "#1f77b4"
    ) +
  
    scale_colour_manual(values = c("Simulated" = "red", "Observed" = "#1f77b4")) +
    labs(
      title = "Malaria Incidence rate in atacora with Confidence Intervals",
      x = "Year", y = "Incidence rate",
      colour = "Legend"
    ) +
    theme_minimal()
  
atacora_plots[[50L]] <- {
  plot_2010_2018
}
atacora_plots[[51L]] <- {
  plot_2019_2022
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
  
atacora_plots[[52L]] <- {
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
      values = c("Simulated" = "red", "Observed" = "#1f77b4")
    ) +
  
    labs(
      title = "Malaria Incidence with Confidence Intervals",
      x = "Year", y = "Prevalence",
      colour = "Legend"
    ) +
    theme_minimal()
}
  
  
  library(dplyr)
  library(ggplot2)
  
  data1_2010_2018 <- merged1_data %>%
    filter(year >= 2010 & year <= 2018)
  
  data1_2019_2022 <- merged1_data %>%
    filter(year >= 2019 & year <= 2022)
  
  summary(data1_2010_2018) # Ensure simulated and observed values are present for all years
  summary(data1_2019_2022)
  
  plot1_2010_2018 <- ggplot(data1_2010_2018, aes(x = year)) +
    geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
    geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
    geom_point(aes(y = clinic1_2010_2018, colour = "Observed"), size = 2) +
    geom_line(aes(y = clinic1_2010_2018, colour = "Observed"), size = 1) +
  
    geom_ribbon(
      aes(
        ymin = simulated_value + stats$lower_ci,
        ymax = simulated_value + stats$upper_ci
      ),
      alpha = 0.2, fill = "#1f77b4"
    ) +
  
    scale_colour_manual(values = c("Simulated" = "red", "Observed" = "#1f77b4")) +
    labs(
      title = "Malaria Prevalence in Atacora with Confidence Intervals",
      x = "Year", y = "Prevalence",
      colour = "Legend"
    ) +
    theme_minimal()
  
  plot1_2019_2022 <- ggplot(data1_2019_2022, aes(x = year)) +
    geom_line(aes(y = simulated_value, colour = "Simulated"), size = 1) +
    geom_point(aes(y = simulated_value, colour = "Simulated"), size = 2) +
  
    geom_point(aes(y = clinic1_2019_2022, colour = "Observed"), size = 2) +
    geom_line(aes(y = clinic1_2019_2022, colour = "Observed"), size = 1) +
  
    geom_ribbon(
      aes(
        ymin = simulated_value + stats$lower_ci,
        ymax = simulated_value + stats$upper_ci
      ),
      alpha = 0.2, fill = "#1f77b4"
    ) +
  
    scale_colour_manual(values = c("Simulated" = "red", "Observed" = "#1f77b4")) +
    labs(
      title = "Malaria Prevalence in Atacora with Confidence Intervals",
      x = "Year", y = "Prevalence",
      colour = "Legend"
    ) +
    theme_minimal()
  
atacora_plots[[53L]] <- {
  plot1_2010_2018
}
atacora_plots[[54L]] <- {
  plot1_2019_2022
}
  
  
  
  
  
  
  
  
  
  # Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
  run_scenario1 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.95
          itn_usage_2=0.95
          itn_eff=0.95
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          itn_eff=itn_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25+S_510)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario2 <- function(params) {
    
        model <- function(times, x, parms) {
          with(as.list(c(x, parms)), {
            seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
            
            
            tau_a=tau_atacora$Value2
            tau_t=tau_atacora$Time
            
            rho_a=rho_atacora$Value
            rho_t=rho_atacora$Time
            itn_cov = itn_atacora$Value1 
            itn_t =itn_atacora$Time
            irs_cov = irs_atacora$Value1 
            irs_t =irs_atacora$Time
            irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
            tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
            rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
            
            itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
            if(times>12410){
              itn=0.92
              itn_usage_2=0.92
              irs=0.92
              itn_eff=0.92
              irs_eff=0.92
            }else
            {
              itn=itn
              itn_usage_2=itn_usage_2
              irs=irs
              itn_eff=itn_eff
              irs_eff=irs_eff
            }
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
            P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
              S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
              S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
              S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
              E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
              E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
              E_adult3 + A_adult3 + R_adult3 +
              P_iptp0+P_iptp1+P_iptp2+P_iptp3
            
            Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
            seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
            lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
            lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
            
            dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
            dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
            dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
            dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
            dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
            dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
            dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
            dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
            dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
            dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
            dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
            dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
            dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
            dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
            
            dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
            dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
            dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
            dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
            dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
            dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
            
            dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
            dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
            dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
            dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
            dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
            dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
            dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
            dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
            dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
            dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
            dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
            dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
            dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
            
            dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
            dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
            dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
            dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
            dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
            dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
            
            dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
            dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
            dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
            dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
            
            dCInc1=lambda_1*(S_under2+S_25+S_510)
            dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
            dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
            
            list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
                   dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
                   dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
                   dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
                   dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
                   dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
                   dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
                   dCInc1, dCInc2,dIncidence))
            
          })
        }
        output <- ode(y = state, times = times, func = model, parms = params)
        
        output_df <- as.data.frame(output)
        
        output_df <- output_df %>%
          mutate(year = start_year + (time / 365))
        
        
        
        df1<-as_tibble(as.data.frame(output_df)) %>% 
          mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
                   S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
                   S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
                   S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
                   E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
                   E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
                   E_adult3 + A_adult3 + R_adult3 +
                   P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                              S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
                 Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
          pivot_longer(names_to = "variable", cols = !1)
        
        
        df1<-df1 %>%
          filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time  <= 15320) %>% 
          group_by(variable) %>% 
          return(df1)
        
      }
  
  run_scenario3 <- function(params) {
        model <- function(times, x, parms) {
          with(as.list(c(x, parms)), {
            seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
            
            
            tau_a=tau_atacora$Value2
            tau_t=tau_atacora$Time
            
            rho_a=rho_atacora$Value
            rho_t=rho_atacora$Time
            itn_cov = itn_atacora$Value1 
            itn_t =itn_atacora$Time
            irs_cov = irs_atacora$Value1 
            irs_t =irs_atacora$Time
            irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
            tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
            rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
            
            itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
            if (times>10584){
              seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
            }
            else
            {
              seasonal_smc=0
            }
            
            if (times>5840& times<12410){
              prop_iptp=0.5
            }
            else if (times>12410){
              prop_iptp=1
            }
            else
            {
              prop_iptp=0
            }
            P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
              S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
              S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
              S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
              E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
              E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
              E_adult3 + A_adult3 + R_adult3 +
              P_iptp0+P_iptp1+P_iptp2+P_iptp3
            
            Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
            seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
            lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
            lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
            
            dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
            dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
            dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
            dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
            dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
            dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
            dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
            dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
            dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
            dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
            dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
            dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
            dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
            dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
            
            dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
            dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
            dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
            dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
            dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
            dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
            
            dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
            dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
            dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
            dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
            dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
            dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
            dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
            dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
            dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
            dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
            dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
            dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
            dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
            
            dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
            dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
            dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
            dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
            dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
            dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
            
            dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
            dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
            dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
            dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
            
            dCInc1=lambda_1*(S_under2+S_25+S_510)
            dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
            dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
            
            list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
                   dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
                   dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
                   dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
                   dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
                   dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
                   dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
                   dCInc1, dCInc2,dIncidence))
            
          })
        }
        output <- ode(y = state, times = times, func = model, parms = params)
        
        output_df <- as.data.frame(output)
        
        output_df <- output_df %>%
          mutate(year = start_year + (time / 365))
        
        
        
        df1<-as_tibble(as.data.frame(output_df)) %>% 
          mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
                   S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
                   S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
                   S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
                   E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
                   E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
                   E_adult3 + A_adult3 + R_adult3 +
                   P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                              S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
                 Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
          pivot_longer(names_to = "variable", cols = !1)
        
        
        df1<-df1 %>%
          filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>% 
          group_by(variable) %>% 
          return(df1)
        
      }
  # Run the reference case used to measure changes under the intervention scenarios.
  run_baseline <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
       
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25+S_510)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc2"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  
  
  
  
  
  
  
  
  results_df <- data.frame(
    Time = run_baseline(parameters)$time,  # Assuming year is in the Inc2 results
    Baseline = run_baseline(parameters)$value,  # Adjust based on your output
    Scenario_1 = run_scenario1(parameters)$value,  # Adjust based on your output
    Scenario_2 = run_scenario2(parameters)$value,   # Adjust based on your output
    Scenario_3 = run_scenario3(parameters)$value   # Adjust based on your output
  )
  
  
  
  
atacora_plots[[55L]] <- {
  ggplot(results_df, aes(x = start_year + (Time / 365))) +
    geom_line(aes(y = Baseline, color = "Baseline")) +
    geom_line(aes(y = Scenario_1, color = "Scenario 1: Increased ITN")) +
    geom_line(aes(y = Scenario_2, color = "Scenario 2: Increased ITN and IRS")) +
    geom_line(aes(y = Scenario_3, color = "Scenario 3: Increased IPTp coverage")) +
    labs(title = "Malaria Incidence rate: Baseline vs Scenarios in Atacora region",
         x = "Time (years)",
         y = "Incidence rate",
         color = "Scenario") +
    scale_color_manual(values = c("Baseline" = "#0072B2",                # Blue
                                  "Scenario 1: Increased ITN" = "#d62728" ,   # Orange
                                  "Scenario 2: Increased ITN and IRS" = "#2ca02c", # Green
                                  "Scenario 3: Increased IPTp coverage" = "#E69F00"
                                  )) # Red
}
  theme_minimal()
  
  
  
  
  
  
  
  run_scenario15 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn1_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.95
          itn_usage_2=0.95
          itn_eff=0.95
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          itn_eff=itn_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario25 <- function(params) {
    
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.92
          itn_usage_2=0.92
          irs=0.92
          itn_eff=0.92
          irs_eff=0.92
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          irs=irs
          itn_eff=itn_eff
          irs_eff=irs_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time  <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario35 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        
        if (times>10584& times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=0.9 
        }
        else
        {
          prop_smc=0
        }
        if (times>10584){
          seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        }
        else
        {
          seasonal_smc=0
        }
        
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  run_baseline5 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  
  
  
  results_df1 <- data.frame(
    Time = run_baseline5(parameters)$time,  # Assuming year is in the Inc2 results
    Baseline = run_baseline5 (parameters)$value,  # Adjust based on your output
    Scenario_1 = run_scenario15 (parameters)$value,  # Adjust based on your output
    Scenario_2 = run_scenario25 (parameters)$value,   # Adjust based on your output
    Scenario_3 = run_scenario35 (parameters)$value   # Adjust based on your output
  )
  
atacora_plots[[56L]] <- {
  ggplot(results_df1, aes(x = start_year + (Time / 365))) +
    geom_line(aes(y = Baseline, color = "Baseline")) +
    geom_line(aes(y = Scenario_1, color = "Scenario 1: Increased ITN")) +
    geom_line(aes(y = Scenario_2, color = "Scenario 2: Increased ITN and IRS")) +
    geom_line(aes(y = Scenario_3, color = "Scenario 3: Increased SMC coverage")) +
    labs(title = "Malaria Incidence (Inc1): Baseline vs Scenarios in ATacora Region",
         x = "Time (years)",
         y = "Incidence (Inc1)",
         color = "Scenario") +
    scale_color_manual(values = c("Baseline" = "#1f77b4",          # Blue
                                  "Scenario 1: Increased ITN" = "#ff7f0e",  # Orange
                                  "Scenario 2: Increased ITN and IRS" = "#2ca02c",          # Green
                                  "Scenario 3: Increased SMC coverage" = "#d62728")) # Red
}
  theme_minimal()
  
  
  
  
  
  
  
  
  run_scenario15 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn1_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.95
          itn_usage_2=0.95
          itn_eff=0.95
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          itn_eff=itn_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario25 <- function(params) {
    
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.92
          itn_usage_2=0.92
          irs=0.92
          itn_eff=0.92
          irs_eff=0.92
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          irs=irs
          itn_eff=itn_eff
          irs_eff=irs_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time  <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario35 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        
        if (times>10584& times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=0.9 
        }
        else
        {
          prop_smc=0
        }
        if (times>10584){
          seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        }
        else
        {
          seasonal_smc=0
        }
        
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  run_baseline5 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Inc1"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  
  
  
  results_df1 <- data.frame(
    Time = run_baseline5(parameters)$time,  # Assuming year is in the Inc2 results
    Baseline = run_baseline5 (parameters)$value,  # Adjust based on your output
    Scenario_1 = run_scenario15 (parameters)$value,  # Adjust based on your output
    Scenario_2 = run_scenario25 (parameters)$value,   # Adjust based on your output
    Scenario_3 = run_scenario35 (parameters)$value   # Adjust based on your output
  )
  
atacora_plots[[57L]] <- {
  ggplot(results_df1, aes(x = start_year + (Time / 365))) +
    geom_line(aes(y = Baseline, color = "Baseline")) +
    geom_line(aes(y = Scenario_1, color = "Scenario 1: Increased ITN")) +
    geom_line(aes(y = Scenario_2, color = "Scenario 2: Increased ITN and IRS")) +
    geom_line(aes(y = Scenario_3, color = "Scenario 3: Increased SMC coverage")) +
    labs(title = "Malaria Incidence among children under five: Baseline vs Scenarios in ATacora Region",
         x = "Time (years)",
         y = "Incidence rate per 1000",
         color = "Scenario") +
    scale_color_manual(values = c("Baseline" = "#1f77b4",          # Blue
                                  "Scenario 1: Increased ITN" = "#ff7f0e",  # Orange
                                  "Scenario 2: Increased ITN and IRS" = "#2ca02c",          # Green
                                  "Scenario 3: Increased SMC coverage" = "#d62728")) # Red
}
  theme_minimal()
  
  
  
  
  
  
  
  
  run_scenario15 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn1_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.95
          itn_usage_2=0.95
          itn_eff=0.95
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          itn_eff=itn_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Prevalence"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario25 <- function(params) {
    
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        if(times>12410){
          itn=0.92
          itn_usage_2=0.92
          irs=0.92
          itn_eff=0.92
          irs_eff=0.92
        }else
        {
          itn=itn
          itn_usage_2=itn_usage_2
          irs=irs
          itn_eff=itn_eff
          irs_eff=irs_eff
        }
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Prevalence"))%>%filter(time >= 12410& time  <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  run_scenario35 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
        itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
        
        if (times>10584& times<12410){
          prop_smc=prop_smc
        }
        else if (times>12410){
          prop_smc=0.9 
        }
        else
        {
          prop_smc=0
        }
        if (times>10584){
          seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        }
        else
        {
          seasonal_smc=0
        }
        
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Prevalence"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  run_baseline5 <- function(params) {
    model <- function(times, x, parms) {
      with(as.list(c(x, parms)), {
        seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
        
        tau_a=tau_atacora$Value2
        tau_t=tau_atacora$Time
        
        rho_a=rho_atacora$Value
        rho_t=rho_atacora$Time
        itn_cov = itn_atacora$Value1 
        itn_t =itn_atacora$Time
        irs_cov = irs_atacora$Value1 
        irs_t =irs_atacora$Time
        irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
        tau <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
        rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
        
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
        P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
          S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
          S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
          S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
          E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
          E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
          E_adult3 + A_adult3 + R_adult3 +
          P_iptp0+P_iptp1+P_iptp2+P_iptp3
        
        Infectious= zeta_a*A_510 + C_510+zeta_a*A_25 + C_25+zeta_a*A_under2 + C_under2+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
        seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
        lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
        
        dS_under2 = mu_b*P-lambda_1 * S_under2 - r_smc * seasonal_smc * S_under2+gamma_smc*P_smc2+rho*R_under2-mu_h*S_under2-alpha2*S_under2
        dE_under2 = lambda_1 * S_under2 - omega * E_under2-alpha2*E_under2-mu_h*E_under2- r_smc * seasonal_smc * E_under2
        dA_under2 = omega * p_a * E_under2 - delta * A_under2+gamma*C_under2-alpha2*A_under2-mu_h*A_under2
        dC_under2 = omega * (1 - p_a) * E_under2 - tau * C_under2-gamma*C_under2-alpha2*C_under2-mu_h*C_under2
        dT_under2 = tau * C_under2-r*T_under2-alpha2*T_under2-mu_h*T_under2
        dR_under2 = delta * A_under2+r*T_under2-rho*R_under2-r_smc * seasonal_smc * R_under2-alpha2*R_under2-mu_h*R_under2
        dP_smc2= r_smc * seasonal_smc * S_under2-gamma_smc*P_smc2+r_smc * seasonal_smc * R_under2-mu_h*P_smc2+r_smc * seasonal_smc * E_under2
        dS_25 = -lambda_1 * S_25 - r_smc * seasonal_smc * S_25+gamma_smc*P_smc25+rho1*R_25-mu_h*S_25-alpha1*S_25+alpha2*S_under2
        dE_25 = lambda_1 * S_25 - omega * E_25-alpha1*E_25-mu_h*E_25- r_smc * seasonal_smc * E_25+alpha2*E_under2
        dA_25 = omega * p_a * E_25 - delta1 * A_25+gamma*C_25-alpha1*A_25-mu_h*A_25+alpha2*A_under2
        dC_25 = omega * (1 - p_a) * E_25 - tau * C_25-gamma*C_25-alpha1*C_25-mu_h*C_25+alpha2*C_under2
        dT_25 = tau * C_25-r*T_25-alpha1*T_25-mu_h*T_25+alpha2*T_under2
        dR_25 = delta1 * A_25+r*T_25-rho1*R_25-r_smc * seasonal_smc * R_25-alpha1*R_25-mu_h*R_25+alpha2*R_under2
        dP_smc25= r_smc * seasonal_smc * S_25-gamma_smc*P_smc25+r_smc * seasonal_smc * R_25-mu_h*P_smc25+r_smc * seasonal_smc * E_25
        
        dS_510 = -lambda_1 * S_510 +rho1*R_510-mu_h*S_510-alpha*S_510+alpha1*S_25
        dE_510 = lambda_1 * S_510 - omega * E_510-alpha*E_510-mu_h*E_510+alpha1*E_25
        dA_510 = omega * p_a * E_510 - delta1 * A_510+gamma*C_510-alpha*A_510-mu_h*A_510+alpha1*A_25
        dC_510 = omega * (1 - p_a) * E_510 - tau * C_510-gamma*C_510-alpha*C_510-mu_h*C_510+alpha1*C_25
        dT_510 = tau * C_510-r*T_510-alpha*T_510-mu_h*T_510+alpha1*T_25
        dR_510 = delta1 * A_510+r*T_510-rho1*R_510-alpha1*R_510-mu_h*R_510+alpha2*R_510
        
        dS_adult <- -lambda_2*S_adult + alpha*S_510 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
        dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_510 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
        dA_adult <- omega*Pa0*E_adult + alpha*A_510 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
        dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_510
        dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_510
        dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_510+ gamma_iptp*P_iptp1
        dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
        dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
        dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
        dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
        dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
        dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
        dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
        
        dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
        dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
        dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
        dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
        dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
        dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
        
        dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
        dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
        dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
        dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
        
        dCInc1=lambda_1*(S_under2+S_25)
        dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)+lambda_1*(S_under2+S_25+S_510)
        dIncidence<-tau * (C_under2+C_25+C_510+C_adult+C_adult1+C_adult2)
        
        list(c(dS_under2, dE_under2, dA_under2, dC_under2, dT_under2, dR_under2,dP_smc2,
               dS_25, dE_25,  dA_25,  dC_25, dT_25,  dR_25, dP_smc25,
               dS_510, dE_510, dA_510, dC_510 , dT_510, dR_510,
               dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
               dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
               dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
               dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
               dCInc1, dCInc2,dIncidence))
        
      })
    }
    output <- ode(y = state, times = times, func = model, parms = params)
    
    output_df <- as.data.frame(output)
    
    output_df <- output_df %>%
      mutate(year = start_year + (time / 365))
    
    
    
    df1<-as_tibble(as.data.frame(output_df)) %>% 
      mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
               S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
               S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
               S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
               E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
               E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
               E_adult3 + A_adult3 + R_adult3 +
               P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                          S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
             Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = (c(0, diff(CInc2))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
      pivot_longer(names_to = "variable", cols = !1)
    
    
    df1<-df1 %>%
      filter(variable %in% c("Prevalence"))%>%filter(time >= 12410& time <= 15320) %>% 
      group_by(variable) %>% 
      return(df1)
    
  }
  
  
  
  
  results_df1 <- data.frame(
    Time = run_baseline5(parameters)$time,  # Assuming year is in the Inc2 results
    Baseline = run_baseline5 (parameters)$value,  # Adjust based on your output
    Scenario_1 = run_scenario15 (parameters)$value,  # Adjust based on your output
    Scenario_2 = run_scenario25 (parameters)$value,   # Adjust based on your output
    Scenario_3 = run_scenario35 (parameters)$value   # Adjust based on your output
  )
  
atacora_plots[[58L]] <- {
  ggplot(results_df1, aes(x = start_year + (Time / 365))) +
    geom_line(aes(y = Baseline, color = "Baseline")) +
    geom_line(aes(y = Scenario_1, color = "Scenario 1: Increased ITN")) +
    geom_line(aes(y = Scenario_2, color = "Scenario 2: Increased ITN and IRS")) +
    geom_line(aes(y = Scenario_3, color = "Scenario 3: Increased SMC coverage")) +
    labs(title = "Malaria Prevalence among children from 2 to 10 years: Baseline vs Scenarios in Atacora Region",
         x = "Time (years)",
         y = "Prevalence",
         color = "Scenario") +
    scale_color_manual(values = c("Baseline" = "#1f77b4",          # Blue
                                  "Scenario 1: Increased ITN" = "#ff7f0e",  # Orange
                                  "Scenario 2: Increased ITN and IRS" = "#2ca02c",          # Green
                                  "Scenario 3: Increased SMC coverage" = "#d62728")) # Red
}
  theme_minimal()
  
  
  
  
  
  
  


# ---- atacoraACT.R ----
# Use the Atacora reference simulation to compare the ACT scenarios.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 17145, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[59L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[60L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[61L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[62L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[63L]] <- {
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
atacora_plots[[64L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[65L]] <- {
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

atacora_plots[[66L]] <- {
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

atacora_plots[[67L]] <- {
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

atacora_plots[[68L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[69L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[70L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[71L]] <- {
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

atacora_plots[[72L]] <- {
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

atacora_plots[[73L]] <- {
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
    title = "Malaria Prevalence in Atacora with Confidence Intervals",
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

atacora_plots[[74L]] <- {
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
    title = "Malaria Incidence rate in Atacora with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}
























# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.45  # 45% in 2025
        pseek = 0.53 # 53% in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% in 2026
        pseek = 0.68 # 68% in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% in 2027
        pseek = 0.83 # 83% in 2027
      }
      if (times>10584 && times<=12410){
        prop_smc=prop_smc
      }
      else if (times>12410){
        prop_smc=prop_smc
        itn_usage_2=0.9
        itn_eff=0.95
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}




run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        itn = 0.45  # 45% ITN in 2025
        prop_iptp = 0.65 # 65% IPTp in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_iptp = 0.80 # 80% IPTp in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_iptp = 0.95 # 95% IPTp in 2027
      }
      if (times>5840&& times<12410){
        prop_iptp=prop_iptp
      }
      else
      {
        itn_usage_2=0.9
        itn_eff=0.95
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
}









run_scenario35 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
        prop_smc = 0.85 # 85% SMC in 2025
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.60  # 60% ITN in 2026
        prop_smc = 1.00 # 100% SMC in 2026
      } else if (times >= day_2027) {
        itn = 0.75  # 75% ITN in 2027
        prop_smc = 1.00 # 100% SMC in 2027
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
}



run_scenario45 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      day_2025 = 12410  # 2025
      day_2026 = 12775  # 2026
      day_2027 = 13140  # 2027
      
      if (times >= day_2025 & times < day_2026) {
        irs = 0.15  # 15% IRS in 2025
      } else if (times >= day_2026 & times < day_2027) {
        irs = 0.30  # 30% IRS in 2026
      } else if (times >= day_2027) {
        irs = 0.45  # 45% IRS in 2027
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}







run_scenario55 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
  itn = 0.60  # 60% ITN in 2026
} else if (times >= day_2027) {
  itn = 0.75  # 75% ITN in 2027
} else {
  itn = itn  # Keep baseline coverage before 2025
}

if (times >= day_2025 & times < day_2026) {
  prop_smc = 0.85  # 85% SMC in 2025
} else if (times >= day_2026) {
  prop_smc = 1.00  # 100% SMC from 2026 onward
} else {
  prop_smc = 0  # No SMC before 2025
}

if (times >= day_2025 & times < day_2026) {
  prop_iptp = 0.65  # 65% IPTp in 2025
} else if (times >= day_2026 & times < day_2027) {
  prop_iptp = 0.80  # 80% IPTp in 2026
} else if (times >= day_2027) {
  prop_iptp = 0.95  # 95% IPTp in 2027
} else {
  prop_iptp = prop_iptp  # Maintain previous value before 2025
}

if (times >= day_2025 & times < day_2026) {
  pseek = 0.53  # 53% treatment seeking in 2025
} else if (times >= day_2026 & times < day_2027) {
  pseek = 0.68  # 68% treatment seeking in 2026
} else if (times >= day_2027) {
  pseek = 0.83  # 83% treatment seeking in 2027
} else {
  pseek = pseek  # Keep previous coverage before 2025
}

if (times >= day_2025 & times < day_2026) {
  irs = 0.15  # 15% IRS in 2025
} else if (times >= day_2026 & times < day_2027) {
  irs = 0.30  # 30% IRS in 2026
} else if (times >= day_2027) {
  irs = 0.45  # 45% IRS in 2027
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
    group_by(variable) %>%
    return(df1)
  
  
  
}



# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      tau_a=tau_atacora$Value2
      tau_t=tau_atacora$Time
      
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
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
    filter(variable %in% c("Inc2"))%>%filter(time >= 12045& time <= 17145) %>%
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

atacora_plots[[75L]] <- {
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
    title = "Malaria Incidence Rate: Baseline vs Scenarios in Atacora Region",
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


# ---- atacoraInc22.R ----
# Use changes in the cumulative Incidence counter to calculate Inc22 for the annual comparisons.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    itn_usage= itn_atacora$Userate
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 21900, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[76L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[77L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[78L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[79L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[80L]] <- {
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
atacora_plots[[81L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[82L]] <- {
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

atacora_plots[[83L]] <- {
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

atacora_plots[[84L]] <- {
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

atacora_plots[[85L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", 
                                    sheet = "Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[86L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[87L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[88L]] <- {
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
p4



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

atacora_plots[[89L]] <- {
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
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}





atacora_plots[[90L]] <- {
ggplot(merged_data, aes(x = year)) +
  geom_line(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"),
    data = merged_data %>% filter(year <= 2018),
    linewidth = 1
  ) +
  geom_line(
    aes(y = simulated_value, colour = "Validated (2019-2022)"),
    data = merged_data %>% filter(year >= 2018),
    linewidth = 1
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Fitted (2010-2018)"),
    data = merged_data %>% filter(year <= 2018),
    size = 2
  ) +
  geom_point(
    aes(y = simulated_value, colour = "Validated (2019-2022)"),
    data = merged_data %>% filter(year >= 2018),
    size = 2
  ) +
  geom_point(aes(y = clinic, colour = "Observed"), size = 2) +
  geom_line(aes(y = clinic, colour = "Observed"), linewidth = 1) +
  
  geom_ribbon(
    data = merged_data %>% filter(year <= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2,
    fill = "red"
  ) +
  
  geom_ribbon(
    data = merged_data %>% filter(year >= 2018),
    aes(
      ymin = simulated_value + stats$lower_ci,
      ymax = simulated_value + stats$upper_ci
    ),
    alpha = 0.2,
    fill = "blue"
  ) +
  
  scale_colour_manual(
    values = c(
      "Fitted (2010-2018)" = "red",
      "Validated (2019-2022)" = "blue",
      "Observed" = "black"
    )
  ) +
  
  labs(
    x = "Year",
    y = "Incidence rate",
    colour = "Legend"
  ) +
  
  theme_minimal(base_size = 14)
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
p_inc1

p_atacora<-p4/p_inc1



library(patchwork)

p_atacora <- (p4 / p_inc1) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 18,
      face = "bold",
      colour = "black"
    )
    )
  

atacora_plots[[91L]] <- {
p_atacora
}

atacora_figure_args[[1L]] <- list(
  filename = "Fig_Atacora_Model_Fit.tiff",
  plot = p_atacora,
  device = "tiff",
  width = 7.5,
  height = 9,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)










# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario15 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
        if (times>day_2020 & times<=day_2025){
          prop_smc=0.3# Apply SMC only from July to October
        }else if(times<=day_2020)
        {
          prop_smc=0.3
        }
        
        if (times>day_2007){
          prop_iptp=0.5
        }
        else if(times<=day_2007)
        {
          prop_iptp=0
        }
      
      
        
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
        
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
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
        if (times>day_2020 & times<=day_2025){
          prop_smc=0.3 # Apply SMC only from July to October
        }else if (times<day_2020)
        {
          prop_smc=0.3
        }
        
        if (times>day_2007 & times<=day_2025){
          prop_iptp=0.5
        }
        else if (times<day_2007)
        {
          prop_iptp=0
        }
      
     
        if (times >= day_2025 & times < day_2026) {
          itn = 0.7 
          prop_smc = 0.7
          prop_iptp = 0.6 
          pseek = 0.6
          irs = 0.1
          rho=1/365
          rho1=1/365
        } else if (times >= day_2026 & times < day_2027) {
          itn = 0.8
          prop_smc = 0.85
          prop_iptp = 0.7
          pseek = 0.7
          irs = 0.2
          rho=1/365
          rho1=1/365
        } 
        else if (times >= day_2027) {
          itn = 0.9
          prop_smc = 0.85
          prop_iptp = 0.7
          pseek = 0.8
          irs = 0.3
          rho=1/365
          rho1=1/365
        }
        
        
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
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




# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_atacora$Value3
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=0.5
      }
      else
      {
        prop_iptp=0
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
atacora_plots[[92L]] <- {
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
    title = "Malaria Incidence Rate (Estimate of reported treated cases): Baseline vs Scenarios in Atacora Region",
    x = "Time (years)",
    y = "Incidence rate (Estimate of reported treated cases per 1000)",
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

p_atacora <- ggplot(results_df1, aes(x = Time)) +
  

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

atacora_plots[[93L]] <- {
p_atacora
}

atacora_figure_args[[2L]] <- list(
  filename = "Fig_Atacora_Scenario1.tiff",
  plot = p_atacora,
  device = "tiff",
  width = 7.5,
  height = 6.5,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

# ---- atacoraallclinical.R ----
# Compare the clinical case series across age groups under the intervention scenarios.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    itn_usage= itn_atacora$Userate
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 21900, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[94L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[95L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[96L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[97L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[98L]] <- {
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
atacora_plots[[99L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[100L]] <- {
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

atacora_plots[[101L]] <- {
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

atacora_plots[[102L]] <- {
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

atacora_plots[[103L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora<- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[104L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[105L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[106L]] <- {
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

atacora_plots[[107L]] <- {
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

atacora_plots[[108L]] <- {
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
    title = "Malaria Prevalence in Atacora with Confidence Intervals",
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

atacora_plots[[109L]] <- {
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
    title = "Malaria Incidence rate in Atacora with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}

























# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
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
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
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



# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_atacora$Value3
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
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
atacora_plots[[110L]] <- {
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
    title = "Malaria Incidence Rate (Estimate of all clinical cases): Baseline vs Scenarios in Atacora Region",
    x = "Time (years)",
    y = "Incidence rate (Estimate of all clinical cases per 1000)",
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

# ---- atacoraclinicalCU5.R ----
# Compare clinical cases in children under five across the intervention scenarios.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
tau_atacora <- read_excel("tau_atacora.xlsx")
rho_atacora <- read_excel("rho_atacora.xlsx")
itn1_atacora <- read_excel("itn1_atacora.xlsx")

# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=0.0000205,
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
  prop_smc = 0.3,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=3,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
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
  a = 0.5,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  tau=1/3,
  m=3,  #mosquito-human ratio
  gamma = 1/5,
  gamma1=1/5,
  delta = 0.01,
  delta1=0.01,
  mu_m = 1/15,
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





# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under2 = 46573.07, E_under2 = 10000, A_under2 = 10000, C_under2 = 5000,Ct_under2=5000, Sev_under2=0, H_under2=0, T_under2 = 10000, R_under2 = 10000,P_smc2=0,
  S_25=46573.07, E_25=10000,  A_25=10000,  C_25=5000,Ct_25=5000,Sev_25=0, H_25=0,  T_25=10000,  R_25=10000, P_smc25=0,
  S_510= 46573.07, E_510=10000, A_510=10000, C_510=5000 ,Ct_510=5000, Sev_510=0,H_510=0, T_510=10000, R_510=10000,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 50000,Ct_adult=50000,Sev_adult=0,H_adult=0, T_adult = 10000, R_adult = 0,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 50000, Ct_adult1=50000, Sev_adult1=0, H_adult1=0, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, Ct_adult2=50000, Sev_adult2=0,H_adult2=0,T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 0,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(times) {
  month <- (times %% 365) %/% 30.5 + 1 # Convert time to month (approx)
  if (month >= 7 & month <= 10) {
    return(1) # SMC is active
  } else {
    return(0) # SMC is inactive
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    tau_a=tau_atacora$Value3
    tau_t=tau_atacora$Time
    itn_usage= itn_atacora$Userate
    rho_a=rho_atacora$Value
    rho_t=rho_atacora$Time
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    pseek1=irs_atacora$Value3
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
    rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
    pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
    itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
    itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
    
    
    if (times>5840){
      prop_iptp=prop_iptp
    }
    else
    {
      prop_iptp=0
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

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 21900, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[111L]] <- {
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
         Inc1 = (c(0, diff(CInc1))/P)*1000, Inc2 = ((c(0, diff(CInc2)))/P)*1000, Inc22=((c(0, diff(Incidence)))/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[112L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}



atacora_plots[[113L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[114L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% #filter(time >= 12410& time <= 17145) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[115L]] <- {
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
atacora_plots[[116L]] <- {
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
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=(Inc22/P)*1000) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[117L]] <- {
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

atacora_plots[[118L]] <- {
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

atacora_plots[[119L]] <- {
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

atacora_plots[[120L]] <- {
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

# Read the observed prevalence series used in the comparison plots.
prevalence_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/prevalence_atacora.xlsx")
clinic1<-as.numeric(prevalence_atacora$Value)
clinic1_2010_2018 <- clinic1[1:9]
clinic1_2019_2022<-clinic1[10:13]
observed1<-data.frame(year = 2010:2018, prevalence = clinic1_2010_2018)
observed2<-data.frame(year = 2019:2022, prevalence = clinic1_2019_2022)

# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/KOUNOUMI_SARA_MEDEKON_DESKTOP/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", 
                                    sheet = "Atacora")
clinic<-as.numeric(clinical_data_atacora$Value)
clinic_2010_2018 <- clinic[1:9]
clinic_2019_2022<-clinic[10:13]
observed3<-data.frame(year = 2019:2022, prevalence = clinic_2019_2022)
observed4<-data.frame(year = 2010:2022, prevalence = clinic1)


observed5<-data.frame(year = 2010:2022, incidence = clinic)

observed<-data.frame(year = 2010:2018, incidence = clinic_2010_2018)


atacora_plots[[121L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010& year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed5, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}


atacora_plots[[122L]] <- {
df1_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed4, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Prevalence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





# Confidence bands and comparisons with observed data
filtered_data <- df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022)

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

atacora_plots[[123L]] <- {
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

atacora_plots[[124L]] <- {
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

atacora_plots[[125L]] <- {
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
    title = "Malaria Prevalence in Atacora with Confidence Intervals",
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

atacora_plots[[126L]] <- {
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
    title = "Malaria Incidence rate in Atacora with Confidence Intervals",
    x = "Year", y = "Incidence rate",
    colour = "Legend"
  ) +
  theme_minimal()
}

























# Run each intervention scenario on the same time grid so the annual outputs can be compared.
# Intervention scenarios and baseline
run_scenario25 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      day_2025 = 12410  # 2025 in days
      day_2026 = 12775  # 2026 in days
      day_2027 = 13140  # 2027 in days
      day_2020 = 10584
      day_2007 = 5840
      if (times>day_2020 & times<=day_2025){
        prop_smc=0.3 # Apply SMC only from July to October
      }else if (times<day_2020)
      {
        prop_smc=0.3
      }
      
      if (times>day_2007 & times<=day_2025){
        prop_iptp=0.5
      }else if (times<day_2007)
      {prop_iptp=0}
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
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      seasonal_smc = smc_season(times) * prop_smc # Apply SMC only from July to October
      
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
      if (times>day_2020 & times<=day_2025){
        prop_smc=0.3 # Apply SMC only from July to October
      }else if (times<day_2020)
      {
        prop_smc=0.3
      }
      
      if (times>day_2007 & times<=day_2025){
        prop_iptp=0.5
      }else if (times<day_2007)
        {prop_iptp=0}
      
      if (times >= day_2025 & times < day_2026) {
        itn = 0.7
        prop_smc = 0.8
        rho=1/365
        rho1=1/365
      } else if (times >= day_2026 & times < day_2027) {
        itn = 0.8
        prop_smc = 0.85
        rho=1/365
        rho1=1/365
      } else if (times >= day_2027) {
        itn = 0.9
        prop_smc = 0.85
        rho=1/365
        rho1=1/365
      }
      tau_a=tau_atacora$Value4
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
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




# Run the reference case used to measure changes under the intervention scenarios.
run_baseline5 <- function(params) {
  model <- function(times, x, parms) {
    with(as.list(c(x, parms)), {
      tau_a=tau_atacora$Value3
      tau_t=tau_atacora$Time
      itn_usage= itn_atacora$Userate
      rho_a=rho_atacora$Value
      rho_t=rho_atacora$Time
      itn_cov = itn_atacora$Value1 
      itn_t =itn_atacora$Time
      irs_cov = irs_atacora$Value1 
      pseek1=irs_atacora$Value3
      irs_t =irs_atacora$Time
      irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
      nu <- approx(x = tau_t, y = tau_a, xout = times, rule = 2)$y
      rho1 <- approx(x = rho_t, y = rho_a, xout = times, rule = 2)$y
      pseek <- approx(x = irs_t, y = pseek1, xout = times, rule = 2)$y
      itn_usage_2 <- approx(x = itn_t, y = itn_usage, xout = times, rule = 2)$y
      itn <- approx(x = itn_t, y = itn_cov, xout = times, rule = 2)$y
      
      
      if (times>5840){
        prop_iptp=prop_iptp
      }
      else
      {
        prop_iptp=0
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
atacora_plots[[127L]] <- {
ggplot(results_df1, aes(x = Time)) +
  
  geom_ribbon(aes(ymin = Baseline_Lower, ymax = Baseline_Upper, fill = "Baseline"), alpha = 0.2, show.legend = FALSE) +
  
  geom_ribbon(data = scenario2_after2025, aes(ymin = Scenario_2_Lower, ymax = Scenario_2_Upper, fill = "Scenario 2: ITN+IPTp"), alpha = 0.2, show.legend = FALSE) +
  geom_ribbon(data = scenario3_after2025, aes(ymin = Scenario_3_Lower, ymax = Scenario_3_Upper, fill = "Scenario 3: ITN+SMC"), alpha = 0.2, show.legend = FALSE) +
  
  geom_line(aes(y = Baseline, color = "Baseline"), linewidth = 0.7) +
  geom_line(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), linewidth = 0.7) +
  geom_line(data = scenario3_after2025, aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), linewidth = 0.7) +
  
  geom_point(aes(y = Baseline, color = "Baseline"), size = 1.5) +
  geom_point(data = scenario2_after2025, aes(y = Scenario_2, color = "Scenario 2: ITN"), size = 1.5) +
  geom_point(data = scenario3_after2025, aes(y = Scenario_3, color = "Scenario 3: ITN+SMC"), size = 1.5) +
  
  labs(
    title = "Malaria Incidence Rate (Estimate of clinical cases among CU5): Baseline vs Scenarios in Atacora Region",
    x = "Time (years)",
    y = "Incidence rate (Estimate of clinical cases among CU5 per 1000)",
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

p_atacora_cu5 <- ggplot(results_df1, aes(x = Time)) +
  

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
  y = "Malaria incidence among children under five\n(clinical cases per 1,000 population)",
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

atacora_plots[[128L]] <- {
p_atacora_cu5
}


atacora_figure_args[[3L]] <- list(
  filename = "Fig_Atacora_CU5_Scenarios.tiff",
  plot = p_atacora_cu5,
  device = "tiff",
  width = 7.5,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white",
  limitsize = FALSE
)

# ---- atacorasuite.R ----
# Continue the Atacora calibration with numerical optimisation and ABC rejection sampling.

clinic<-as.integer(clinic_2010_2018)
clinic1<-as.integer(clinic1_2010_2018)

# Solve the model with the trial parameters and compare the simulated incidence with the observed series.
L1_patch1 <- function(fit_parms_patch1, times, Inc2, initial_conditions, fixed_parms_patch1) {
  parms <- c(fit_parms_patch1, fixed_parms_patch1)
  out <- ode(y = state, times = times, func = model, parms = parms)
  output_df <- as.data.frame(out)
  output_df <- output_df %>% mutate(year = as.numeric(start_year + (time / 365)))
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  simulated <- as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(
      P = S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 + P_smc2 +
        S_25 + E_25 + A_25 + C_25 + T_25 + R_25 + P_smc25 +
        S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
        S_adult + E_adult + A_adult + C_adult + T_adult + R_adult + 
        E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
        E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
        E_adult3 + A_adult3 + R_adult3 +
        P_iptp0 + P_iptp1 + P_iptp2 + P_iptp3,
      Prevalence = 100 * (C_25 + A_25 + C_510 + A_510) / 
        (S_25 + E_25 + A_25 + C_25 + T_25 + R_25 + P_smc25 +
           S_510 + E_510 + A_510 + C_510 + T_510 + R_510),
      # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
      Inc1 = c(0, diff(CInc1)), 
      Inc2 = c(0, diff(CInc2)),
      Inc22 = c(0, diff(Incidence)),  
      IncidenceRate2 = (Inc2 / P) * 1000, 
      IncidenceRate1 = (Inc1 / P) * 1000
    ) %>% 
    pivot_longer(names_to = "variable", cols = -1) %>% 
    filter(year >= 2010 & year <= 2018)
  
  odeI_patch1 <- simulated %>% filter(variable == "Inc22") %>% pull(value)
  
  ode2 <- simulated %>% filter(variable == "Prevalence") %>% pull(value)
  # Use the modelled counts as the Poisson means for the observed clinical counts.
  l1<- dpois(clinic, lambda = odeI_patch1, log = TRUE)
  l2<- dpois(clinic1, lambda = ode2, log = TRUE)
  print(list(odeI_patch1 = odeI_patch1, ode2=ode2, l2=l2, l1 = l1))
  likelihood=l1+l2
  return(-sum(likelihood))
}



upper <- rep(Inf, 10)
lower <- rep(0, 10)
fit_parms_patch1 <- parameters[35:44] # Only adjust specific parameters for patch 1
fixed_parms_patch1 <- parameters[1:34] # Keep the remaining parameters fixed


# Search for fitted parameter values while holding the fixed parameters at their specified values.
optim_result_patch1 <- optim(
  set.seed(123),
  par = fit_parms_patch1,
  fn = L1_patch1,
  times = times,
  Inc2 = clinic,
  initial_conditions = state,
  fixed_parms = fixed_parms_patch1,
  method = "BFGS"
)

optim_result_patch1 <- optim(
  par = fit_parms_patch1,
  fn = L1_patch1,
  method = "L-BFGS-B",
  lower = lower,
  upper = upper,
  times = times,
  Inc2 = clinic,
  initial_conditions = state,
  fixed_parms = fixed_parms_patch1
)

optimized_fit_parms_patch1 <- optim_result_patch1$par

# Put the fitted and fixed values back into one vector for the next model run.
optimized_parms_patch1 <- c(optimized_fit_parms_patch1, fixed_parms_patch1)
print(optimized_parms_patch1)

loss_value_patch1 <- L1_patch1(
  fit_parms = optimized_fit_parms_patch1, 
  times = times, 
  Inc2 = clinic,
  initial_conditions = state, 
  fixed_parms = fixed_parms_patch1
)
print(loss_value_patch1)

output_patch1 <- ode(y = state, times = times, func = model, parms = optimized_parms_patch1)


output_fit <- as.data.frame(output_patch1)

output_fit <- output_fit %>% mutate(year = as.numeric(start_year + (time / 365)))
output_fit_annual <- output_fit%>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))

df1_fit_annual<-as_tibble(as.data.frame(output_fit_annual)) %>% 
  mutate(P= S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3, Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                      S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=Inc22)%>% 
  pivot_longer(names_to = "variable", cols = !1)



atacora_plots[[129L]] <- {
df1_fit_annual %>% 
  filter(variable %in% c("Inc22")) %>% filter(year >= 2010 & year <= 2018) %>% 
  group_by(variable) %>% 
  ggplot(df1_fit_annual, mapping = aes(x = year, y = value, colour = variable)) + 
  geom_line()+geom_point()+
  geom_point(observed, mapping = aes(x=year, y=clinic, colour = "black"))+
  geom_line(observed, mapping = aes(x=year, y=clinic, colour = "black"))
}

atacora_plots[[130L]] <- {
df1_fit_annual %>%
  filter(variable %in% c("Prevalence")) %>%filter(year >= 2010 & year <= 2018) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed1, aes(x = year, y = clinic1, colour = "Observed")) +
  geom_line(data = observed1, aes(x = year, y = clinic1, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}





























library(triangle)
# Draw trial parameter values from the triangular distributions.
make_params <- function(BR = rtriangle(1, 0.0001, 0.90, 0.0394), 
                        itn_eff=rtriangle(1, 0.001, 0.9, 0.5),
                        irs_eff=rtriangle(1, 0.001, 0.9, 0.7),
                        irs_cov=rtriangle(1, 0.001, 0.90, 0.5),
                        itn_cov_2=rtriangle(1, 0.001, 0.90, 0.2),
                        itn_usage_2=rtriangle(1, 0.001, 0.90, 0.1),
                        omega=rtriangle(1, 0.001, 0.9, 0.05),
                        prop_iptp=rtriangle(1, 0.001, 0.90, 0.8),
                        prop_pregnant=rtriangle(1, 0.000188, 0.90, 0.000188),
                        delta=rtriangle(1, 0.001, 0.90, 0.01),
                        gamma=rtriangle(1, 0.000188, 0.9, 0.2),
                        tau=rtriangle(1, 0.000188, 0.9, 0.333)
                        
){
  fixed_params <- list(mu_h=2.289863e-05,
                       mu_b=0.0000947,       
                       rho=1/30,
                       rho_0 = 1/30,
                       rho_1 = 1/180,
                       rho_2 = 1/(1*365),
                       rho_3 = 1/(2*365),
                       Pa0 = 0.05,
                       Pa1 = 0.3,
                       Pa2 = 0.7,      
                       p_a = 0.2,         
                       r_smc = 1/30,      
                       prop_smc = 0.7,    
                       r_iptp = 1/30,      
                       prop_iptp = 0.8 ,    
                       amp=0.5,
                       phi=1,
                       peak=3,
                       itn_cov_1=0.7,
                       itn_usage_1=0.5,
                       gamma_iptp=1/210,
                       gamma_smc=1,
                       alpha=0.2/365,
                       r=1/7
  )
  calibrated_params <- list(BR = BR, itn_eff=itn_eff, irs_eff=irs_eff, irs_cov=irs_cov, itn_cov_2=itn_cov_2, itn_usage_2=itn_usage_2,
                            omega=omega, prop_iptp=prop_iptp, prop_pregnant=prop_pregnant, delta=delta, gamma=gamma, tau=tau
  )
  return(list(fixed = fixed_params, calibrated = calibrated_params))}
# Compare observed and simulated values only for years present in both series.
calculate_distance <- function(observed, simulated) {  common_year <- intersect(observed$year, simulated$year)
observed <- observed[observed$year %in% common_year, ]
simulated <- simulated[simulated$year %in% common_year, ]
rmse <- sum(sqrt(((observed$incidence - simulated$Inc2)^2)))
return(rmse)}

run_model_and_calculate_distance <- function(parameters) {
  # Solve the model from the initial state using the parameters for this run.
  output  <- ode(times = times, y = state, func = model, parms = parameters)
  output_df <- as.data.frame(output) 
  output_df <- output_df %>% mutate(year = as.numeric(start_year + (time / 365)))
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  simulated<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3,
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)))
  simulated  <- simulated %>% filter(year >= 2010 & year <= 2018)
  
  distance <- calculate_distance(observed, simulated)
  return(distance)}
# Keep the proposed parameter sets whose distance is below the tolerance.
abc_rejection <- function(n_samples, epsilon) {
  accepted_params <- list()
  accepted_distances <- numeric()
  for (i in 1:n_samples) {
    params <- make_params()   
    all_params <- c(params$fixed, params$calibrated)   
    distance <- run_model_and_calculate_distance(all_params)
    if (!is.na(distance) && distance <= epsilon) {
      accepted_params[[length(accepted_params) + 1]] <- all_params
      accepted_distances <- c(accepted_distances, distance)
    }
    if (i %% 10 == 0) {
      cat("Completed", i, "iterations\n")
    } }
  return(list(params = accepted_params, distances = accepted_distances))
}
set.seed(123)
abc_results <- abc_rejection(n_samples = 100, epsilon = 1000000)

output_fit<- ode(y = state, times = times, func = model, parms = abc_results$params[[1]])

output_fit <- as.data.frame(output_fit)

output_fit <- output_fit %>%
  mutate(year = start_year + (time / 365))
output_fit_annual <- output_fit %>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))
df1_fit_annual<-as_tibble(as.data.frame(output_fit_annual)) %>% 
  mutate(P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3,
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2))) %>% 
  pivot_longer(names_to = "variable", cols = !1)
clinic<-as.numeric(clinical_data_atacora$Clinical_cases)
observed <- data.frame(year = 2010:2018, incidence = clinic)

atacora_plots[[131L]] <- {
df1_fit_annual %>% 
  filter(variable %in% c("Inc2")) %>%     
  group_by(variable) %>% 
  ggplot(df1_annual, mapping = aes(x = year, y = value, colour = variable)) + 
  geom_line()+geom_point()+
  geom_point(observed, mapping = aes(x=year, y=clinic, colour = "black"))+
  geom_line(observed, mapping = aes(x=year, y=clinic, colour = "black"))
}



























clinic<-as.numeric(clinical_data_atacora$Clinical_cases)

L1_patch1 <- function(fit_parms_patch1, times, Inc2, initial_conditions, fixed_parms_patch1) {
  
  parms <- c(fit_parms_patch1, fixed_parms_patch1)
  
  out <- ode(y = state, times = times, func = model, parms = parms)
  output_df <- as.data.frame(out)
  
  output_df <- output_df %>% mutate(year = as.numeric(start_year + (time / 365)))
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  
  simulated<-as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3,
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)))
  simulated  <- simulated %>% filter(year >= 2010 & year <= 2018)
  
  odeI_patch1 <- simulated$Inc2
  res <- (Inc2 - odeI_patch1)
  return(sum(res^2))
}

fit_parms_patch1 <- parameters1[7:35] # Only adjust specific parameters for patch 1
fixed_parms_patch1 <- parameters1[1:6] # Keep the remaining parameters fixed


optim_result_patch1 <- optim(
  par = fit_parms_patch1,
  fn = L1_patch1,
  times = times,
  Inc2 = clinic,
  initial_conditions = state,
  fixed_parms = fixed_parms_patch1,
  method = "Nelder-Mead",  # ou "SANN" pour une recherche stochastique
  control = list(maxit = 500)
)

optimized_fit_parms_patch1 <- optim_result_patch1$par

optimized_parms_patch1 <- c(optimized_fit_parms_patch1, fixed_parms_patch1)
print(optimized_parms_patch1)

loss_value_patch1 <- L1_patch1(
  fit_parms = optimized_fit_parms_patch1, 
  times = times, 
  Inc2 = clinic,
  initial_conditions = state, 
  fixed_parms = fixed_parms_patch1
)
print(loss_value_patch1)

output_patch1 <- ode(y = state, times = times, func = model, parms = optimized_parms_patch1)
output_fit <- as.data.frame(output_patch1)

output_fit <- output_fit %>% mutate(year = as.numeric(start_year + (time / 365)))
output_fit_annual <- output_fit%>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))

df1_fit_annual<-as_tibble(as.data.frame(output_fit_annual)) %>% 
  mutate(P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
           S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
           S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
           E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3,
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2))) %>% 
  pivot_longer(names_to = "variable", cols = !1)
clinic<-as.numeric(clinical_data_atacora$Clinical_cases)

observed <- data.frame(year = 2010:2018, incidence = clinic)


atacora_plots[[132L]] <- {
df1_fit_annual %>% 
  filter(variable %in% c("Inc2")) %>% #filter(year >= 2010 & year <= 2018) %>% 
  group_by(variable) %>% 
  ggplot(df1_fit_annual, mapping = aes(x = year, y = value, colour = variable)) + 
  geom_line()+geom_point()+
  geom_point(observed, mapping = aes(x=year, y=clinic, colour = "black"))+
  geom_line(observed, mapping = aes(x=year, y=clinic, colour = "black"))
}























evaluate_incidence <- function(parms, initial_conditions, times) {
  out <- ode(y = state, times = times, func = model, parms = parms)
  output_df <- as.data.frame(out)
  
  output_df <- output_df %>% mutate(year = as.numeric(start_year + (time / 365)))
  
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  
  simulated <- as_tibble(as.data.frame(output_df_annual)) %>% 
    mutate(P<- S_under2 + E_under2 + A_under2 + C_under2 + T_under2 + R_under2 +P_smc2+
             S_25 + E_25 + A_25 + C_25 + T_25 + R_25 +P_smc25+
             S_510 + E_510 + A_510 + C_510 + T_510 + R_510 +
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
             E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
             E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
             E_adult3 + A_adult3 + R_adult3 +
             P_iptp0+P_iptp1+P_iptp2+P_iptp3,Prevalence=100*(C_25+A_25+C_510+A_510)/(S_25+ E_25+  A_25+  C_25+ T_25+  R_25+ P_smc25+
                                                                                       S_510+ E_510+ A_510+ C_510 + T_510+ R_510),
           Inc22 = c(0, diff(Incidence)))
  
  simulated <- simulated %>% filter(year >= 2010 & year <= 2018)
  return(simulated$Prevalence)
}

base_inc2 <- evaluate_incidence(parameters, state, times)

sensitivity_results <- data.frame(Parameter = names(parameters), Sensitivity = NA)

perturbation <- 0.1

for (i in seq_along(parameters)) {
  perturbed_params <- parameters
  perturbed_params[i] <- parameters[i] * (1 + perturbation)
  
  perturbed_inc2 <- evaluate_incidence(perturbed_params, state, times)
  
  sensitivity_results$Sensitivity[i] <- mean((perturbed_inc2 - base_inc2) / base_inc2 * 100, na.rm = TRUE)
}

library(ggplot2)

atacora_plots[[133L]] <- {
ggplot(sensitivity_results, aes(x = reorder(Parameter, Sensitivity), y = Sensitivity)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Parameter Sensitivity Analysis based on Inc2",
       x = "Parameter",
       y = "Sensitivity (% change in Inc2)")
}

























library(lhs)          # For Latin Hypercube Sampling
library(deSolve)      # For solving ODE
library(dplyr)        # For data manipulation
library(ggplot2)      # For visualization

parameter_ranges <- list(
  peak = c(parameters["peak"] * 0.9, parameters["peak"] * 1.1),
  BR = c(parameters["BR"] * 0.9, parameters["BR"] * 1.1),
  gamma = c(parameters["gamma"] * 0.9, parameters["gamma"] * 1.1),
  omega = c(parameters["omega"] * 0.9, parameters["omega"] * 1.1),
  Pa0 = c(parameters["Pa0"] * 0.9, parameters["Pa0"] * 1.1)
)

num_samples <- 1000

lhs_sample <- randomLHS(num_samples, length(parameter_ranges))

sampled_parameters <- as.data.frame(
  mapply(function(range, values) {
    range[1] + values * (range[2] - range[1])
  }, parameter_ranges, split(lhs_sample, col(lhs_sample)))
)

colnames(sampled_parameters) <- names(parameter_ranges)

evaluate_model <- function(param_set, state, times) {
  params <- parameters
  params[names(param_set)] <- param_set
  out <- ode(y = state, times = times, func = model, parms = params)
  output_df <- as.data.frame(out)
  output_df <- output_df %>%
    mutate(year = floor(start_year + (time / 365))) %>%
    group_by(year) %>%
    summarize(Inc2 = c(0, diff(CInc2)), .groups = "drop")
  return(mean(output_df$Inc2, na.rm = TRUE))  # Return the average incidence
}

results <- apply(sampled_parameters, 1, function(param_set) {
  evaluate_model(param_set, state, times)
})

sensitivity_data <- cbind(sampled_parameters, Inc2 = results)

pairs(sensitivity_data, main = "Multivariate Sensitivity Analysis")

library(corrplot)
cor_matrix <- cor(sensitivity_data)
corrplot(cor_matrix, method = "circle")

























library(lhs)          # For Latin Hypercube Sampling
library(deSolve)      # For solving ODE
library(dplyr)        # For data manipulation
library(ggplot2)      # For visualization

parameter_ranges <- list(
  mu_h = c(parameters["mu_h"] * 0.9, parameters["mu_h"] * 1.1),
  mu_b = c(parameters["mu_b"] * 0.9, parameters["mu_b"] * 1.1),
  gamma = c(parameters["gamma"] * 0.9, parameters["gamma"] * 1.1),
  delta = c(parameters["delta"] * 0.9, parameters["delta"] * 1.1),
  rho = c(parameters["rho"] * 0.9, parameters["rho"] * 1.1),
  rho_0 = c(parameters["rho_0"] * 0.9, parameters["rho_0"] * 1.1),
  rho_1 = c(parameters["rho_1"] * 0.9, parameters["rho_1"] * 1.1),
  rho_2 = c(parameters["rho_2"] * 0.9, parameters["rho_2"] * 1.1),
  rho_3 = c(parameters["rho_3"] * 0.9, parameters["rho_3"] * 1.1),
  Pa0 = c(parameters["Pa0"] * 0.9, parameters["Pa0"] * 1.1),
  Pa1 = c(parameters["Pa1"] * 0.9, parameters["Pa1"] * 1.1),
  Pa2 = c(parameters["Pa2"] * 0.9, parameters["Pa2"] * 1.1),
  omega = c(parameters["omega"] * 0.9, parameters["omega"] * 1.1),
  p_a = c(parameters["p_a"] * 0.9, parameters["p_a"] * 1.1),
  r_smc = c(parameters["r_smc"] * 0.9, parameters["r_smc"] * 1.1),
  prop_smc = c(parameters["prop_smc"] * 0.9, parameters["prop_smc"] * 1.1),
  r_iptp = c(parameters["r_iptp"] * 0.9, parameters["r_iptp"] * 1.1),
  prop_iptp = c(parameters["prop_iptp"] * 0.9, parameters["prop_iptp"] * 1.1),
  amp = c(parameters["amp"] * 0.9, parameters["amp"] * 1.1),
  phi = c(parameters["phi"] * 0.9, parameters["phi"] * 1.1),
  peak = c(parameters["peak"] * 0.9, parameters["peak"] * 1.1),
  itn_cov_1 = c(parameters["itn_cov_1"] * 0.9, parameters["itn_cov_1"] * 1.1),
  itn_eff = c(parameters["itn_eff"] * 0.9, parameters["itn_eff"] * 1.1),
  itn_usage_1 = c(parameters["itn_usage_1"] * 0.9, parameters["itn_usage_1"] * 1.1),
  irs_cov = c(parameters["irs_cov"] * 0.9, parameters["irs_cov"] * 1.1),
  irs_eff = c(parameters["irs_eff"] * 0.9, parameters["irs_eff"] * 1.1),
  BR = c(parameters["BR"] * 0.9, parameters["BR"] * 1.1),
  tau = c(parameters["tau"] * 0.9, parameters["tau"] * 1.1),
  gamma_iptp = c(parameters["gamma_iptp"] * 0.9, parameters["gamma_iptp"] * 1.1),
  gamma_smc = c(parameters["gamma_smc"] * 0.9, parameters["gamma_smc"] * 1.1),
  itn_cov_2 = c(parameters["itn_cov_2"] * 0.9, parameters["itn_cov_2"] * 1.1),
  itn_usage_2 = c(parameters["itn_usage_2"] * 0.9, parameters["itn_usage_2"] * 1.1),
  alpha = c(parameters["alpha"] * 0.9, parameters["alpha"] * 1.1),
  prop_pregnant = c(parameters["prop_pregnant"] * 0.9, parameters["prop_pregnant"] * 1.1),
  r = c(parameters["r"] * 0.9, parameters["r"] * 1.1)
)

num_samples <- 1000

lhs_sample <- randomLHS(num_samples, length(parameter_ranges))

sampled_parameters <- as.data.frame(
  mapply(function(range, values) {
    range[1] + values * (range[2] - range[1])
  }, parameter_ranges, split(lhs_sample, col(lhs_sample)))
)

colnames(sampled_parameters) <- names(parameter_ranges)

evaluate_model <- function(param_set, state, times) {
  params <- parameters
  params[names(param_set)] <- param_set
  out <- ode(y = state, times = times, func = model, parms = params)
  output_df <- as.data.frame(out)
  output_df <- output_df %>%
    mutate(year = floor(start_year + (time / 365))) %>%
    group_by(year) %>%
    summarize(Inc2 = c(0, diff(CInc2)), .groups = "drop")
  return(mean(output_df$Inc2, na.rm = TRUE))  # Return the average incidence
}

results <- apply(sampled_parameters, 1, function(param_set) {
  evaluate_model(param_set, state, times)
})

sensitivity_data <- cbind(sampled_parameters, Inc2 = results)

pairs(sensitivity_data, main = "Multivariate Sensitivity Analysis")
dev.list()  # Check active devices
dev.off()   # Close all active devices, if necessary
library(corrplot)
cor_matrix <- cor(sensitivity_data)
corrplot(cor_matrix, method = "circle")

library(corrplot)

corrplot(
  cor_matrix,
  method = "color",                        # Use full tiles instead of circles
  col = colorRampPalette(c("red", "white", "blue"))(200),  # Vibrant red to blue gradient
  cl.lim = c(-1, 1),                       # Ensure color range spans from -1 to 1
  tl.col = "black",                        # Make text color black for better readability
  tl.srt = 45,                             # Rotate text for clarity
  number.cex = 0.7,                        # Reduce size of numbers if displayed
  addgrid.col = NA                         # Remove gridlines for a cleaner look
)



# ---- poisson_atacora.R ----
# Fit the model to the Atacora clinical counts with a Poisson likelihood.
library(deSolve)
library(readxl)
library(tidyverse)
library(readxl)
# Read the Atacora net coverage input. The other intervention inputs are read where they are used.
itn_atacora <- read_excel("itn-atacora.xlsx")
# Set the parameter values for this run. The scenario functions below use their own parameter vectors.
parameters <- c(
  mu_h=2.289863e-05,
  mu_b=0.0000947,
  gamma = 1/5,       
  delta = 0.01,      
  rho=1/30,
  rho_0 = 1/30,
  rho_1 = 1/180,
  rho_2 = 1/(1*365),
  rho_3 = 1/(2*365),
  Pa0 = 0.05,
  Pa1 = 0.3,
  Pa2 = 0.7,
  omega = 0.05,       
  p_a = 0.2,         
  r_smc = 1/30,      
  prop_smc = 0.7,    
  r_iptp = 1/30,      
  prop_iptp = 0.5 ,    
  amp=0.5,
  phi=1,
  peak=3,
  itn_cov_1=0.7,
  itn_eff=0.5,
  itn_usage_1=0.5,
  irs_cov=0.5,
  irs_eff=0.65,
  BR=0.046900,
  tau=1/3,
  gamma_iptp=1/210,
  gamma_smc=1/120,
  itn_cov_2=0.2,
  itn_usage_2=0.1,
  alpha=0.2/365,
  prop_pregnant=0.000188,
  r=1/7,
  zeta_a=0.2,
  a = 0.25,  #Human biting rate
  b = 0.5,  #transmission efficiency M->H
  c=0.5,    #transmission efficiency H->M
  gamma_m = 1/10,  #incubation rate: mosquito
  mu_m = 1/15,    #mortality rate: mosquito
  m=3  #mosquito-human ratio
  
)


# Set the initial sizes of the human and mosquito compartments before solving the model.
state <- c(
  S_under5 = 139719.2, E_under5 = 10000, A_under5 = 10000, C_under5 = 10000, T_under5 = 10000, R_under5 = 10000,P_smc=0,
  S_adult = 428524, E_adult = 10000, A_adult = 10000, C_adult = 100000, T_adult = 10000, R_adult = 10000,P_iptp0=0,
  E_adult1 = 0, A_adult1 = 10000, C_adult1 = 100000, T_adult1 = 0, R_adult1 = 0,P_iptp1=0,
  E_adult2 = 0, A_adult2 = 10000, C_adult2 = 100000, T_adult2 = 0, R_adult2 = 0,P_iptp2=0,
  E_adult3 = 0, A_adult3 = 10000, R_adult3 = 10000,P_iptp3=0,CInc1=0, CInc2=0, Incidence=0)
# Turn seasonal malaria chemoprevention on only during the scheduled part of the year.
smc_season <- function(time) {
  day_of_year <- time %% 365
  if (day_of_year >= 180 && day_of_year <= 300) {
    return(1)  # SMC is active during July to October
  } else {
    return(0)  # No SMC outside July to October
  }
}
# Read the indoor residual spraying coverage for Atacora.
irs_atacora <- read_excel("irs_atacora.xlsx")
# Calculate the rates of change for the age-specific human compartments, mosquito compartments, and cumulative outcomes.
model <- function(times, x, parms) {
  with(as.list(c(x, parms)), {
    itn_cov = itn_atacora$Value1 
    itn_t =itn_atacora$Time
    irs_cov = irs_atacora$Value1 
    irs_t =irs_atacora$Time
    irs <- approx(x = irs_t, y = irs_cov, xout = times, rule = 2)$y
    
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
    P<- S_under5 + E_under5 + A_under5 + C_under5 + T_under5 + R_under5 +P_smc+
      S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ 
      E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
      E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
      E_adult3 + A_adult3 + R_adult3 +
      P_iptp0+P_iptp1+P_iptp2+P_iptp3
    
    Infectious= zeta_a*A_under5 + C_under5+ zeta_a*A_adult + C_adult+ zeta_a*A_adult1 + C_adult1+zeta_a*A_adult2 + C_adult2+zeta_a*A_adult3
    seas <- 1 + amp * cos(2 * pi * (times / 365 - phi))^peak
    lambda_1 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    lambda_2 = seas*(1 - itn * itn_eff * itn_usage_2) * (1 - irs * irs_eff)*(a^2*b*c*m*Infectious/P)/(a*c*Infectious/P+mu_m)*(gamma_m/(gamma_m+mu_m))
    
    dS_under5 = mu_b*P-lambda_1 * S_under5 - r_smc * seasonal_smc * S_under5+gamma_smc*P_smc+rho*R_under5-mu_h*S_under5-alpha*S_under5
    dE_under5 = lambda_1 * S_under5 - omega * E_under5-alpha*E_under5-mu_h*E_under5- r_smc * seasonal_smc * E_under5
    dA_under5 = omega * p_a * E_under5 - delta * A_under5+gamma*C_under5-alpha*A_under5-mu_h*A_under5
    dC_under5 = omega * (1 - p_a) * E_under5 - tau * C_under5-gamma*C_under5-alpha*C_under5-mu_h*C_under5
    dT_under5 = tau * C_under5-r*T_under5-alpha*T_under5-mu_h*T_under5
    dR_under5 = delta * A_under5+r*T_under5-rho*R_under5-r_smc * seasonal_smc * R_under5-alpha*R_under5-mu_h*R_under5
    dP_smc= r_smc * seasonal_smc * S_under5-gamma_smc*P_smc+r_smc * seasonal_smc * R_under5-mu_h*P_smc+r_smc * seasonal_smc * E_under5
    dS_adult <- -lambda_2*S_adult + alpha*S_under5 + rho_0*R_adult + gamma_iptp*P_iptp0 - r_iptp*prop_iptp*prop_pregnant*S_adult - mu_h*S_adult
    dE_adult <- lambda_2 * S_adult - omega*E_adult + alpha*E_under5 - r_iptp*prop_iptp*prop_pregnant*E_adult - mu_h*E_adult
    dA_adult <- omega*Pa0*E_adult + alpha*A_under5 + gamma*C_adult - r_iptp*prop_iptp*prop_pregnant*A_adult - mu_h*A_adult - delta*A_adult
    dC_adult <- omega * (1 - Pa0) * E_adult - tau * C_adult-gamma*C_adult-mu_h*C_adult+alpha*C_under5
    dT_adult <- tau*C_adult - r * T_adult - mu_h*T_adult + alpha*T_under5
    dR_adult <- delta*A_adult + r * T_adult-rho_0*R_adult-r_iptp*prop_iptp*prop_pregnant*R_adult-mu_h*R_adult-lambda_2*R_adult+rho_1*R_adult1+ alpha*R_under5+ gamma_iptp*P_iptp1
    dP_iptp0=r_iptp*prop_iptp*prop_pregnant*(S_adult+E_adult+A_adult)-mu_h*P_iptp0-gamma_iptp*P_iptp0
    dE_adult1 <- lambda_2*R_adult - omega*E_adult1-r_iptp*prop_iptp*prop_pregnant*E_adult1-mu_h*E_adult1
    dA_adult1 <- omega * Pa1* E_adult1 - delta*A_adult1+gamma*C_adult1-r_iptp*prop_iptp*prop_pregnant*A_adult1-mu_h*A_adult1
    dC_adult1 <- omega * (1 - Pa1)* E_adult1 - tau * C_adult1-gamma*C_adult1-mu_h*C_adult1
    dT_adult1 <- tau * C_adult1 - r * T_adult1-mu_h*T_adult1
    dR_adult1 <- delta * A_adult1 + r * T_adult1-lambda_2*R_adult1+rho_2*R_adult2-mu_h*R_adult1-rho_1*R_adult1+ gamma_iptp*P_iptp2-r_iptp*prop_iptp*prop_pregnant*R_adult1
    dP_iptp1=r_iptp*prop_iptp*prop_pregnant*(R_adult+E_adult1+A_adult1)-mu_h*P_iptp1-gamma_iptp*P_iptp1
    
    dE_adult2 <- lambda_2*R_adult1-omega*E_adult2-r_iptp*prop_iptp*prop_pregnant*E_adult2-mu_h*E_adult2
    dA_adult2 <- omega * Pa2  * E_adult2 - delta * A_adult2+gamma*C_adult2-r_iptp*prop_iptp*prop_pregnant*A_adult2-mu_h*A_adult2
    dC_adult2 <- omega * (1 - Pa2) * E_adult2 - gamma * C_adult2-tau*C_adult2-mu_h*C_adult2
    dT_adult2 <- tau * C_adult2 - r * T_adult2-mu_h*T_adult2
    dR_adult2 <- delta * A_adult2+r*T_adult2-lambda_2*R_adult2+rho_3*R_adult3-mu_h*R_adult2-r_iptp*prop_iptp*prop_pregnant*R_adult2-rho_2*R_adult2+ gamma_iptp*P_iptp3
    dP_iptp2=r_iptp*prop_iptp*prop_pregnant*(R_adult1+E_adult2+A_adult2)-mu_h*P_iptp2-gamma_iptp*P_iptp2
    
    dE_adult3 <- lambda_2 * R_adult2+lambda_2*R_adult3 - omega * E_adult3-r_iptp*prop_iptp*prop_pregnant*E_adult3-mu_h*E_adult3
    dA_adult3 <- omega * E_adult3 - delta * A_adult3-r_iptp*prop_iptp*prop_pregnant*A_adult3-mu_h*A_adult3
    dR_adult3 <- delta * A_adult3 - rho_3 * R_adult3-mu_h*R_adult3-r_iptp*prop_iptp*prop_pregnant*R_adult3-lambda_2*R_adult3
    dP_iptp3=r_iptp*prop_iptp*prop_pregnant*(R_adult2+E_adult3+A_adult3+R_adult3)-mu_h*P_iptp3-gamma_iptp*P_iptp3
    
    dCInc1=lambda_1*S_under5
    dCInc2=lambda_2*(S_adult+R_adult+R_adult1+R_adult2+R_adult3)
    dIncidence<-tau * (C_adult+C_adult1+C_adult2)
    list(c(dS_under5, dE_under5, dA_under5, dC_under5, dT_under5, dR_under5,dP_smc,
           dS_adult, dE_adult, dA_adult, dC_adult, dT_adult, dR_adult,dP_iptp0,
           dE_adult1, dA_adult1, dC_adult1, dT_adult1, dR_adult1,dP_iptp1,
           dE_adult2, dA_adult2, dC_adult2, dT_adult2, dR_adult2,dP_iptp2,
           dE_adult3, dA_adult3, dR_adult3,dP_iptp3,
           dCInc1, dCInc2,dIncidence))
    
  })
}
start_year <- 1991

# Set the daily solver grid. The output is grouped by year later for comparison with the observations.
times <- seq(1, 15320, by = 1)  

# Solve the model from the initial state using the parameters for this run.
output <- ode(y = state, times = times, func = model, parms = parameters)

output_df <- as.data.frame(output)

output_df <- output_df %>%
  mutate(year = start_year + (time / 365))

atacora_plots[[134L]] <- {
output_df %>%
  pivot_longer(cols = -c(time, year), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model", x = "Time", y = "Population")
}


df1<-as_tibble(as.data.frame(output_df)) %>% 
  mutate(P= S_under5 + E_under5 + A_under5 + C_under5 + T_under5 + R_under5+P_smc+
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3,
         # Take differences of the cumulative counters to get new events per time step. Start the series at zero.
         Inc1 = c(0, diff(CInc1))/P, Inc2 = c(0, diff(CInc2))/P, Inc22=c(0, diff(Incidence))/P) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[135L]] <- {
df1 %>%
  filter(variable %in% c("Inc1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}
atacora_plots[[136L]] <- {
df1 %>%
  filter(variable %in% c("Inc2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}
atacora_plots[[137L]] <- {
df1 %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = start_year + (time / 365), y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


atacora_plots[[138L]] <- {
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
atacora_plots[[139L]] <- {
output_df_annual %>%
  pivot_longer(cols = -year, names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = year, y = value, color = variable)) +
  geom_line() +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  labs(title = "SEIR model (aggregated by year)", x = "Year", y = "Population")
}

df1_annual<-as_tibble(as.data.frame(output_df_annual)) %>% 
  mutate(P= S_under5 + E_under5 + A_under5 + C_under5 + T_under5 + R_under5 +
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3,
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)),Inc22=c(0, diff(Incidence)),
         IncidenceRate2 = (Inc2 / P)*1000, IncidenceRate1 = (Inc1 / P)*1000, Inc22=Inc22) %>% 
  pivot_longer(names_to = "variable", cols = !1)


atacora_plots[[140L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate1")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}

atacora_plots[[141L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence",, x=("year"), y =("new infections"))
}

atacora_plots[[142L]] <- {
df1_annual %>%
  filter(variable %in% c("IncidenceRate2")) %>% 
  group_by(variable) %>% 
  ggplot()+
  geom_line(aes(x = year, y=value, colour = as_factor(variable)))+
  geom_point(aes(x = year, y=value, colour = as_factor(variable)))+
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Malaria Incidence", x=("year"), y =("new infections"))
}


# Read the observed case data from the Atacora worksheet.
clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/incidence_calculee.xlsx", sheet="Atacora")
clinic<-as.numeric(clinical_data_atacora$Value_1)
observed<-data.frame(year = 2010:2022, incidence = clinic)
atacora_plots[[143L]] <- {
df1_annual %>%
  filter(variable %in% c("Inc22")) %>%filter(year >= 2010 & year <= 2022) %>% 
  ggplot(mapping = aes(x = year, y = value, colour = variable)) +
  geom_line() +
  geom_point() +
  geom_point(data = observed, aes(x = year, y = clinic, colour = "Observed")) +
  geom_line(data = observed, aes(x = year, y = clinic, colour = "Observed")) +
  labs(title = "Malaria Incidence in Atacora region", x = "Year", y =("new infections"), colour = "Legend") +
  theme_minimal()
}

clinical_data_atacora <- read_excel("C:/Users/MDKKOU001/OneDrive - University of Cape Town/Desktop/Data/Data-metapopulation/MAP_data/clinical_data.xlsx", sheet="Atacora")

clinic<-as.integer(as.numeric(clinical_data_atacora$Clinical_cases))

# Solve the model with the trial parameters and compare the simulated incidence with the observed series.
L1_patch1 <- function(fit_parms_patch1, times, Inc2, initial_conditions, fixed_parms_patch1) {
  parms <- c(fit_parms_patch1, fixed_parms_patch1)
  out <- ode(y = state, times = times, func = model, parms = parms)
  output_df <- as.data.frame(out)
  output_df <- output_df %>% mutate(year = as.numeric(start_year + (time / 365)))
  output_df_annual <- output_df %>%
    group_by(year = floor(start_year + (time / 365))) %>%
    summarize(across(-time, mean))
  simulated<-as_tibble(as.data.frame(output_df_annual)) %>%
    mutate(P= S_under5 + E_under5 + A_under5 + C_under5 + T_under5 + R_under5 +P_smc+
             S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +E_adult3 + A_adult3 + R_adult3 +P_iptp0+P_iptp1+P_iptp2+P_iptp3,
           Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2)))
  simulated  <- simulated %>% filter(year >= 2010 & year <= 2022)
  odeI_patch1 <- simulated$Inc2
  # Use the modelled counts as the Poisson means for the observed clinical counts.
  l1<- dpois(clinic, lambda = odeI_patch1, log = TRUE)
  print(list(odeI_patch1 = odeI_patch1, res = res, l1 = l1))
  return(-sum(l1))
}



lower<- c(2.000000e-01, 3.333333e-01,0.65, 1.000000e-02, 0.026900)
upper<- c(3.000000e-01, 4.333333e-01, 8.000000e-01, 1.500000e-02, 2.750000e-02)

fit_parms_patch1 <- parameters[31:35] # Only adjust specific parameters for patch 1
fixed_parms_patch1 <- parameters[1:30] # Keep the remaining parameters fixed



# Search for fitted parameter values while holding the fixed parameters at their specified values.
optim_result_patch1 <- optim(
  par = fit_parms_patch1,
  fn = L1_patch1,
  method = "L-BFGS-B",
  lower = lower,
  upper = upper,
  times = times,
  Inc2 = clinic,
  initial_conditions = state,
  fixed_parms = fixed_parms_patch1
)

optimized_fit_parms_patch1 <- optim_result_patch1$par

# Put the fitted and fixed values back into one vector for the next model run.
optimized_parms_patch1 <- c(optimized_fit_parms_patch1, fixed_parms_patch1)
print(optimized_parms_patch1)

loss_value_patch1 <- L1_patch1(
  fit_parms = optimized_fit_parms_patch1, 
  times = times, 
  Inc2 = clinic,
  initial_conditions = state, 
  fixed_parms = fixed_parms_patch1
)
print(loss_value_patch1)


output_patch1 <- ode(y = state, times = times, func = model, parms = parameters, method = "lsoda", atol = 1e-6, rtol = 1e-6)

output_fit <- as.data.frame(output_patch1)

output_fit <- output_fit %>% mutate(year = as.numeric(start_year + (time / 365)))
output_fit_annual <- output_fit%>%
  group_by(year = floor(start_year + (time / 365))) %>%
  summarize(across(-time, mean))

df1_fit_annual<-as_tibble(as.data.frame(output_fit_annual)) %>% 
  mutate(P= S_under5 + E_under5 + A_under5 + C_under5 + T_under5 + R_under5 +P_smc+
           S_adult + E_adult + A_adult + C_adult + T_adult + R_adult+ E_adult1 + A_adult1 + C_adult1 + T_adult1 + R_adult1 +
           E_adult2 + A_adult2 + C_adult2 + T_adult2 + R_adult2 +
           E_adult3 + A_adult3 + R_adult3 +
           P_iptp0+P_iptp1+P_iptp2+P_iptp3,
         Inc1 = c(0, diff(CInc1)), Inc2 = c(0, diff(CInc2))) %>% 
  pivot_longer(names_to = "variable", cols = !1)
clinic<-as.numeric(clinical_data_atacora$Clinical_cases)

observed <- data.frame(year = 2010:2022, incidence = clinic)


atacora_plots[[144L]] <- {
df1_fit_annual %>% 
  filter(variable %in% c("Inc2")) %>% #filter(year >= 2010 & year <= 2022) %>% 
  group_by(variable) %>% 
  ggplot(df1_fit_annual, mapping = aes(x = year, y = value, colour = variable)) + 
  geom_line()+geom_point()+
  geom_point(observed, mapping = aes(x=year, y=clinic, colour = "black"))+
  geom_line(observed, mapping = aes(x=year, y=clinic, colour = "black"))
}




# Plots and figure exports
print(atacora_plots[[1L]])
print(atacora_plots[[2L]])
print(atacora_plots[[3L]])
print(atacora_plots[[4L]])
print(atacora_plots[[5L]])
print(atacora_plots[[6L]])
print(atacora_plots[[7L]])
print(atacora_plots[[8L]])
print(atacora_plots[[9L]])
print(atacora_plots[[10L]])
print(atacora_plots[[11L]])
print(atacora_plots[[12L]])
print(atacora_plots[[13L]])
print(atacora_plots[[14L]])
print(atacora_plots[[15L]])
print(atacora_plots[[16L]])
print(atacora_plots[[17L]])
print(atacora_plots[[18L]])
print(atacora_plots[[19L]])
print(atacora_plots[[20L]])
print(atacora_plots[[21L]])
print(atacora_plots[[22L]])
print(atacora_plots[[23L]])
print(atacora_plots[[24L]])
print(atacora_plots[[25L]])
print(atacora_plots[[26L]])
print(atacora_plots[[27L]])
print(atacora_plots[[28L]])
print(atacora_plots[[29L]])
print(atacora_plots[[30L]])
print(atacora_plots[[31L]])
print(atacora_plots[[32L]])
print(atacora_plots[[33L]])
print(atacora_plots[[34L]])
print(atacora_plots[[35L]])
print(atacora_plots[[36L]])
print(atacora_plots[[37L]])
print(atacora_plots[[38L]])
print(atacora_plots[[39L]])
print(atacora_plots[[40L]])
print(atacora_plots[[41L]])
print(atacora_plots[[42L]])
print(atacora_plots[[43L]])
print(atacora_plots[[44L]])
print(atacora_plots[[45L]])
print(atacora_plots[[46L]])
print(atacora_plots[[47L]])
print(atacora_plots[[48L]])
print(atacora_plots[[49L]])
print(atacora_plots[[50L]])
print(atacora_plots[[51L]])
print(atacora_plots[[52L]])
print(atacora_plots[[53L]])
print(atacora_plots[[54L]])
print(atacora_plots[[55L]])
print(atacora_plots[[56L]])
print(atacora_plots[[57L]])
print(atacora_plots[[58L]])
print(atacora_plots[[59L]])
print(atacora_plots[[60L]])
print(atacora_plots[[61L]])
print(atacora_plots[[62L]])
print(atacora_plots[[63L]])
print(atacora_plots[[64L]])
print(atacora_plots[[65L]])
print(atacora_plots[[66L]])
print(atacora_plots[[67L]])
print(atacora_plots[[68L]])
print(atacora_plots[[69L]])
print(atacora_plots[[70L]])
print(atacora_plots[[71L]])
print(atacora_plots[[72L]])
print(atacora_plots[[73L]])
print(atacora_plots[[74L]])
print(atacora_plots[[75L]])
print(atacora_plots[[76L]])
print(atacora_plots[[77L]])
print(atacora_plots[[78L]])
print(atacora_plots[[79L]])
print(atacora_plots[[80L]])
print(atacora_plots[[81L]])
print(atacora_plots[[82L]])
print(atacora_plots[[83L]])
print(atacora_plots[[84L]])
print(atacora_plots[[85L]])
print(atacora_plots[[86L]])
print(atacora_plots[[87L]])
print(atacora_plots[[88L]])
print(atacora_plots[[89L]])
print(atacora_plots[[90L]])
print(atacora_plots[[91L]])
do.call(ggplot2::ggsave, atacora_figure_args[[1L]])
print(atacora_plots[[92L]])
print(atacora_plots[[93L]])
do.call(ggplot2::ggsave, atacora_figure_args[[2L]])
print(atacora_plots[[94L]])
print(atacora_plots[[95L]])
print(atacora_plots[[96L]])
print(atacora_plots[[97L]])
print(atacora_plots[[98L]])
print(atacora_plots[[99L]])
print(atacora_plots[[100L]])
print(atacora_plots[[101L]])
print(atacora_plots[[102L]])
print(atacora_plots[[103L]])
print(atacora_plots[[104L]])
print(atacora_plots[[105L]])
print(atacora_plots[[106L]])
print(atacora_plots[[107L]])
print(atacora_plots[[108L]])
print(atacora_plots[[109L]])
print(atacora_plots[[110L]])
print(atacora_plots[[111L]])
print(atacora_plots[[112L]])
print(atacora_plots[[113L]])
print(atacora_plots[[114L]])
print(atacora_plots[[115L]])
print(atacora_plots[[116L]])
print(atacora_plots[[117L]])
print(atacora_plots[[118L]])
print(atacora_plots[[119L]])
print(atacora_plots[[120L]])
print(atacora_plots[[121L]])
print(atacora_plots[[122L]])
print(atacora_plots[[123L]])
print(atacora_plots[[124L]])
print(atacora_plots[[125L]])
print(atacora_plots[[126L]])
print(atacora_plots[[127L]])
print(atacora_plots[[128L]])
do.call(ggplot2::ggsave, atacora_figure_args[[3L]])
print(atacora_plots[[129L]])
print(atacora_plots[[130L]])
print(atacora_plots[[131L]])
print(atacora_plots[[132L]])
print(atacora_plots[[133L]])
print(atacora_plots[[134L]])
print(atacora_plots[[135L]])
print(atacora_plots[[136L]])
print(atacora_plots[[137L]])
print(atacora_plots[[138L]])
print(atacora_plots[[139L]])
print(atacora_plots[[140L]])
print(atacora_plots[[141L]])
print(atacora_plots[[142L]])
print(atacora_plots[[143L]])
print(atacora_plots[[144L]])
