#Inflation Path Simulation via Monte Carlo 
#Author: Sara El Fellah 
library(tidyverse)
install.packages("forecast")
library(ggplot2)
install.packages("scales")
install.packages("lubridate")
library(forecast)
library(scales)
library(lubridate)
set.seed(42)
#1. Collect CPI Data 
install.packages("fredr")
library(fredr)
fredr_set_key("e0d43a4510853b57f406c0fa58ce0645")
cpi_raw <- fredr(
  series_id = "CPIAUCSL",
  observation_start = as.Date("2000-01-01"),
  units = "pc1"
)
collect_cpi_data <- function(start_date="2000-01-02",n_months=288){
  dates <- seq(as.Date(start_date),by="month",length.out=n_months)
  set.seed(123)
  cpi<-numeric(n_months)
  cpi[1] <- 168.8 
  phi <- 0.997; drift <- 0.18; sigma <- 0.35
  for(i in 2:n_months){
    shock <- 0 
    if(i %in% 104:116) shock <- -0.4
    if(i %in% 254:272) shock <- 0.6 
    cpi[i] <- drift + phi * cpi[i-1] + rnorm(1,mean=shock,sd=sigma)
  }
  tibble(date=dates,cpi=cpi)
}
cpi_data <- cpi_raw%>%
  arrange(date)%>%
  rename(inflation=value)%>%
  drop_na()
#2. Fit ARIMA
inflation_ts <- ts(cpi_data$inflation,start=c(2001,1),frequency=12)
arima_fit <- auto.arima(inflation_ts,seasonal=FALSE,
                        stepwise=FALSE,approximation=FALSE)
summary(arima_fit)
sigma_resid <- sd(residuals(arima_fit))
#3 Monte Carlo Simulation 
N_SIMS <- 10000
N_HORIZON <- 24
simulate_paths <- function(n_sims,n_horizon,fit,sigma,seed=42){
  set.seed(seed)
  paths <- matrix(NA,nrow=n_sims,ncol=n_horizon)
  for(s in 1:n_sims){
    sim <- simulate(fit,nsim=n_horizon,future=TRUE,
                    bootstrap=FALSE,innov=rnorm(n_horizon,0,sigma))
    paths[s, ] <- as.numeric(sim)
  }
  paths
}
sim_paths <- simulate_paths(N_SIMS,N_HORIZON,arima_fit,sigma_resid)
last_date <- max(cpi_data$date)
future_dates <- seq(last_date%m+%months(1),by="month",length.out=N_HORIZON)
#Fan Chart Percentile Bands 
percentiles <- c(0.05,0.10,0.25,0.50,0.75,0.90,0.95)
fan_data <- as.data.frame(t(apply(sim_paths,2,quantile,probs=percentiles)))
colnames(fan_data) <- paste0("p",percentiles*100)
fan_data$date <- future_dates
#4. Risk Metrics 
inf_12m <- sim_paths[, 12]
median_12m <- median(inf_12m)
var_10 <- quantile(inf_12m,0.10)
var_90 <- quantile(inf_12m,0.90)
prob_above_3 <- mean(inf_12m > 3.0) *100
prob_above_5 <- mean(inf_12m > 5.0)*100
prob_below_0 <- mean(inf_12m < 0.0)*100
cat("===Risk Metrics (12-Month Horizon)===\n")
cat(sprintf("Median forecast:     %.2f%%\n",median_12m))
cat(sprintf("10th pct (VaR down): %.2f%%\n",var_10))
cat(sprintf("90th pct (VaR up):   %.2f%%\n",var_90))
cat(sprintf("P(inflation > 3%%):  %.1f%%\n",prob_above_3))
cat(sprintf("P(inflation > 5%%):  %.1f%%\n",prob_above_5))
cat(sprintf("P(deflation < 0%%):  %.1f%%\n",prob_below_0))
#5. Plots 
dir.create("plots",showWarnings=FALSE)
theme_quant <- theme_minimal(base_size=13) + 
  theme(plot.title=element_text(face="bold",size=15),
        plot.subtitle = element_text(color = "grey40"),
        panel.grid.minor = element_blank())
#Plot 1: Historical Inflation 
p1 <- ggplot(cpi_data,aes(x=date,y=inflation))+
  geom_line(color="#2C3E80",linewidth=0.8)+
  geom_hline(yintercept=2,linetype="dashed",color="#E74C3C")+
  annotate("text",x=as.Date("2002-01-01"),y=2.4,
                            label="Fed 2% target", color="#E74C3C",size=3.5)+
             labs(title="U.S CPI Inflation (YoY)",x=NULL,y="Inflation(%)")+
             scale_x_date(date_breaks = "3 years",date_labels = "%Y")+
             theme_quant
ggsave("plots/01_historical_inflation.png",p1,width=10,height=5,dpi=150)           
p1
#Plot 2: Fan Chart 
sample_idx <- sample(1:N_SIMS,200)
spaghetti_df <- map_dfr(sample_idx,function(i){
  tibble(date=future_dates,inflation=sim_paths[i, ],sim=i)
})
p2 <- ggplot()+
  geom_line(data=tail(cpi_data,48),aes(x=date,y=inflation),
            color="#2C3E80",linewidth=0.9)+
  geom_line(data=spaghetti_df,aes(x=date,y=inflation,group=sim),
            color="#95A5C8",alpha=0.08,linewidth=0.3)+
  geom_ribbon(data=fan_data,aes(x=date,ymin=p5,ymax=p95),
              fill="#3498DB",alpha=0.12)+
  geom_ribbon(data=fan_data,aes(x=date,ymin=p10,ymax=p90),
              fill="#3498DB",alpha=0.18)+
  geom_ribbon(data=fan_data,aes(x=date,ymin=p25,ymax=p75),
              fill="#3498DB",alpha=0.28)+
  geom_line(data=fan_data,aes(x=date,y=p50),
            color="#E74C3C",linewidth=1.1)+
  geom_vline(xintercept=as.numeric(last_date),linetype="dotted")+
  labs(title="Monte Carlo Inflation Fan Chart",
       subtitle = "10,000 paths | Bands: 50/80/90% SI | Red=median",
       x=NULL,y="Inflation(%)")+
  scale_x_date(date_breaks = "1 year",date_labels="%Y")+
  theme_quant
ggsave("plots/02_montecarlo_fan_chart.png",p2,width=12,height=6,dpi=150)
p2
