


library(tidyverse)
library(readr)
library(janitor)
library(scales)
library(rstanarm)
theme_set(theme_minimal()  +theme_prism()+theme(legend.position = "bottom")) # theme for ggplot+theme_pr

unlogit <- function(x){exp(x)/(1+exp(x))}

get_LOD <- function(df, thr = 0.9){
  op = df[which.min(abs(df$x50_percent - thr)),1]
  return(op)
}

dat <- read_csv("data/RDT_data.csv") 


cols <- c("darkorchid3", "dodgerblue2", "cyan2")

#### RDT 1 ####
##### HRP2 line #####

ggplot(dat, aes(x = hrp2_pg_ml, y = pfhrp2ldh_hrp2_line)) +
  geom_point() +
  scale_x_log10()


table(dat$pf_pv_positivity)

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2ldh_hrp2_line), !is.na(hrp2_pg_ml)) %>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. falciparum"))

# logistic regression model
rdt1_hrp2 <- stan_glm(pfhrp2ldh_hrp2_line ~ log10(hrp2_pg_ml), data = dat_mod1,
                      family = binomial(link = "logit"),
                      iter = 10000,
                      chains = 1,
                      prior = normal(0, 3),
                      prior_intercept = normal(0, 3))

# predict over the model
new_df = data.frame(hrp2_pg_ml = 10^seq(-2, 5.5, by = 0.005))


#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_1 = posterior_linpred(rdt1_hrp2, newdata = new_df) %>% t()
pred_summary = apply(preds_1, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt1_hrp2_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt1_hrp2_preds, "model_outputs/rdt1_hrp2_predspos_only.RDS")

dat_agg = dat %>% 
  group_by(hrp2_pg_ml, pfhrp2ldh_hrp2_line) %>% 
  count()

options(scipen = 999)
p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2ldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  theme_bw()

##### pfLDH line #####

ggplot(dat, aes(x = pfldh_pg_ml, y = pfhrp2ldh_pfldh_line)) +
  geom_point() +
  scale_x_log10()

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2ldh_pfldh_line), !is.na(pfldh_pg_ml))%>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. falciparum"))

# logistic regression model
rdt1_pfldh <- stan_glm(pfhrp2ldh_pfldh_line ~ log10(pfldh_pg_ml), data = dat_mod1,
                       family = binomial(link = "logit"),
                       iter = 10000,
                       chains = 1,
                       prior = normal(0, 3),
                       prior_intercept = normal(0, 3))

log10(range(dat_mod1$pfldh_pg_ml))
# predict over the model
new_df = data.frame(pfldh_pg_ml = 10^seq(-2, 5.8, by = 0.005))

#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_2 = posterior_linpred(rdt1_pfldh, newdata = new_df) %>% t()
pred_summary = apply(preds_2, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt1_pfldh_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt1_pfldh_preds, "model_outputs/rdt1_pfldh_predspos_only.RDS")


dat_agg = dat %>% 
  group_by(pfldh_pg_ml, pfhrp2ldh_pfldh_line) %>% 
  count()

options(scipen = 999)
p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfhrp2ldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 350)), labels = c(1, 10, 350)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  geom_hline(yintercept = 0.9) +
  theme_bw()

ggarrange(p1, p2)
ggsave("plots/NEW_model_fits_hrp2pfldh.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")


#### RDT2 ####
##### HRP2 line #####

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2pvldh), !is.na(hrp2_pg_ml))%>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. falciparum"))


# logistic regression model
rdt2_hrp2 <- stan_glm(pfhrp2pvldh_hrp2_line ~ log10(hrp2_pg_ml), data = dat_mod1,
                      family = binomial(link = "logit"),
                      iter = 10000,
                      chains = 1,
                      prior = normal(0, 3),
                      prior_intercept = normal(0, 3))

# predict over the model
new_df = data.frame(hrp2_pg_ml = 10^seq(-2, 5.5, by = 0.005))


#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_1 = posterior_linpred(rdt2_hrp2, newdata = new_df) %>% t()
pred_summary = apply(preds_1, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt2_hrp2_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt2_hrp2_preds, "model_outputs/rdt2_hrp2_predspos_only.RDS")

dat_agg = dat %>% 
  group_by(hrp2_pg_ml, pfhrp2pvldh_hrp2_line) %>% 
  count()

ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2pvldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

##### pvLDH line #####

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2pvldh), !is.na(pvldh_pg_ml))%>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. vivax"))


log10(range(dat$pvldh_pg_ml, na.rm=TRUE))

# logistic regression model
rdt2_pvldh <- stan_glm(pfhrp2pvldh_pvldh_line ~ log10(pvldh_pg_ml), data = dat_mod1,
                       family = binomial(link = "logit"),
                       iter = 10000,
                       chains = 1,
                       prior = normal(0, 3),
                       prior_intercept = normal(0, 3))

# predict over the model
log10(range(dat$pvldh_pg_ml, na.rm=TRUE))
new_df = data.frame(pvldh_pg_ml = 10^seq(-2, 6, by = 0.005))

#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_1 = posterior_linpred(rdt2_pvldh, newdata = new_df) %>% t()
pred_summary = apply(preds_1, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt2_pvldh_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt2_pvldh_preds, "model_outputs/rdt2_pvldh_predspos_only.RDS")

dat_agg = dat %>% 
  group_by(pvldh_pg_ml, pfhrp2pvldh_pvldh_line) %>% 
  count()

ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfhrp2pvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

#### RDT 3 ####

##### pfLDH line #####

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2pvldh), !is.na(pvldh_pg_ml))%>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. falciparum"))

log10(range(dat$pfldh_pg_ml, na.rm=TRUE))

# logistic regression model
rdt3_pfldh <- stan_glm(pfldhpvldh_pfldh_line ~ log10(pfldh_pg_ml), data = dat_mod1,
                       family = binomial(link = "logit"),
                       iter = 10000,
                       chains = 1,
                       prior = normal(0, 3),
                       prior_intercept = normal(0, 3))

# predict over the model
log10(range(dat$pfldh_pg_ml, na.rm=TRUE))
new_df = data.frame(pfldh_pg_ml = 10^seq(-2, 5.8, by = 0.005))

#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_1 = posterior_linpred(rdt3_pfldh, newdata = new_df) %>% t()
pred_summary = apply(preds_1, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt3_pfldh_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt3_pfldh_preds, "model_outputs/rdt3_pfldh_predspos_only.RDS")

dat_agg = dat %>% 
  group_by(pfldh_pg_ml, pfldhpvldh_pfldh_line) %>% 
  count()

ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfldhpvldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

##### pvLDH line #####

dat_mod1 = dat %>% 
  filter(!is.na(pfhrp2pvldh), !is.na(pvldh_pg_ml))%>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. vivax"))


log10(range(dat$pvldh_pg_ml, na.rm=TRUE))

# logistic regression model
rdt3_pvldh <- stan_glm(pfldhpvldh_pvldh_line ~ log10(pvldh_pg_ml), data = dat_mod1,
                       family = binomial(link = "logit"),
                       iter = 10000,
                       chains = 1,
                       prior = normal(0, 3),
                       prior_intercept = normal(0, 3))

# predict over the model
log10(range(dat$pvldh_pg_ml, na.rm=TRUE))
new_df = data.frame(pvldh_pg_ml = 10^seq(-2, 6, by = 0.005))

#### make posterior predictions and find median and 2.5 and 97.5 quantiles
preds_1 = posterior_linpred(rdt3_pvldh, newdata = new_df) %>% t()
pred_summary = apply(preds_1, MARGIN = 1, FUN = quantile, probs = c(0.025, 0.5, 0.975)) %>% 
  t()

# join to input data and convert back to 0-1 values 
rdt3_pvldh_preds = bind_cols(new_df, pred_summary) %>% 
  as_tibble() %>% 
  clean_names() %>% 
  mutate(x2_5_percent = unlogit(x2_5_percent),
         x50_percent = unlogit(x50_percent),
         x97_5_percent = unlogit(x97_5_percent))

saveRDS(rdt3_pvldh_preds, "model_outputs/rdt3_pvldh_predspos_only.RDS")

dat_agg = dat %>% 
  group_by(pvldh_pg_ml, pfldhpvldh_pvldh_line) %>% 
  count()

ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfldhpvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()


library(tidyverse)
library(readr)
library(janitor)
library(pbixr)
library(scales)
library(rstanarm)
options(scipen = 999)
list.files("model_outputs/")
theme_set(theme_minimal()  +theme_prism()+theme(legend.position = "bottom")) # theme for ggplot+theme_pr

dat =read_csv("data/RDT_data.csv")

cols <- c("darkorchid3", "dodgerblue2", "cyan2")


rdt1_hrp2_preds = readRDS("model_outputs/rdt1_hrp2_predspos_only.RDS")
rdt1_pfldh_preds = readRDS("model_outputs/rdt1_pfldh_preds.RDS")

rdt2_hrp2_preds = readRDS("model_outputs/rdt2_hrp2_preds.RDS")
rdt2_pvldh_preds = readRDS("model_outputs/rdt2_pvldh_preds.RDS")

rdt3_pfldh_preds = readRDS("model_outputs/rdt3_pfldh_preds.RDS")
rdt3_pvldh_preds = readRDS("model_outputs/rdt3_pvldh_preds.RDS")


#### RDT 1 ####

dat_agg = dat %>% 
  group_by(hrp2_pg_ml, pfhrp2ldh_hrp2_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2ldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  theme_bw()


dat_agg = dat %>% 
  group_by(pfldh_pg_ml, pfhrp2ldh_pfldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfhrp2ldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 350)), labels = c(1, 10, 350)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  #geom_hline(yintercept = 0.9) +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("HRP2/pfLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/model_fits_hrp2pfldh.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")


#### RDT 2 ####

dat_agg = dat %>% 
  group_by(hrp2_pg_ml, pfhrp2pvldh_hrp2_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2pvldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

dat_agg = dat %>% 
  group_by(pvldh_pg_ml, pfhrp2pvldh_pvldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfhrp2pvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("HRP2/pvLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/model_fits_hrp2pvldh.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")


#### RDT 3 ####

dat_agg = dat %>% 
  group_by(pfldh_pg_ml, pfldhpvldh_pfldh_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfldhpvldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()


dat_agg = dat %>% 
  group_by(pvldh_pg_ml, pfldhpvldh_pvldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfldhpvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("pfLDH/pvLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/model_fits_pfldhpvldh.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")



options(scipen = 999)
list.files("model_outputs/")
theme_set(theme_minimal()  +theme_prism()+theme(legend.position = "bottom")) # theme for ggplot+theme_pr

dat <- read_csv("data/RDT_data.csv") %>% 
  filter(qpcr_spp != "Negative")

RDT_achides_joined_new_stc_new_29Oct2025_LAE

dat <- read_csv("data/RDT_data.csv") %>% 
  filter(qpcr_spp != "Negative")
dat_pf = dat %>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. falciparum"))


dat_pv = dat %>% 
  filter(pf_pv_positivity %in% c("Mixed", "P. vivax"))

cols <- c("darkorchid3", "dodgerblue2", "cyan2")
cols2 <- c("darkorchid3","orchid1", "dodgerblue2","navy", "cyan2", "cyan4")


rdt1_hrp2_preds = readRDS("model_outputs/rdt1_hrp2_predspos_only.RDS")
rdt1_pfldh_preds = readRDS("model_outputs/rdt1_pfldh_predspos_only.RDS")

rdt2_hrp2_preds = readRDS("model_outputs/rdt2_hrp2_predspos_only.RDS")
rdt2_pvldh_preds = readRDS("model_outputs/rdt2_pvldh_predspos_only.RDS")

rdt3_pfldh_preds = readRDS("model_outputs/rdt3_pfldh_predspos_only.RDS")
rdt3_pvldh_preds = readRDS("model_outputs/rdt3_pvldh_predspos_only.RDS")


#### RDT 1 ####

dat_agg = dat_pf %>% 
  group_by(hrp2_pg_ml, pfhrp2ldh_hrp2_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2ldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  theme_bw()


dat_agg = dat_pf %>% 
  group_by(pfldh_pg_ml, pfhrp2ldh_pfldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfhrp2ldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt1_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt1_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 350)), labels = c(1, 10, 350)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on HRP2/pfLDH RDT)") +
  scale_x_log10() +
  #geom_hline(yintercept = 0.9) +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("HRP2/pfLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/NEW_model_fits_hrp2pfldh_POS.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")


#### RDT 2 ####

dat_agg = dat_pf %>% 
  group_by(hrp2_pg_ml, pfhrp2pvldh_hrp2_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = hrp2_pg_ml, y = pfhrp2pvldh_hrp2_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_hrp2_preds, aes(x = hrp2_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_hrp2_preds,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[1], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity (HRP2 line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

dat_agg = dat_pv %>% 
  group_by(pvldh_pg_ml, pfhrp2pvldh_pvldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfhrp2pvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt2_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt2_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on HRP2/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("HRP2/pvLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/NEW_model_fits_hrp2pvldh_POS.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")


#### RDT 3 ####

dat_agg = dat_pf %>% 
  group_by(pfldh_pg_ml, pfldhpvldh_pfldh_line) %>% 
  count()

p1 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pfldh_pg_ml, y = pfldhpvldh_pfldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pfldh_preds, aes(x = pfldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pfldh_preds,aes(x = pfldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[2], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity (pfLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()


dat_agg = dat_pv %>% 
  group_by(pvldh_pg_ml, pfldhpvldh_pvldh_line) %>% 
  count()

p2 <- ggplot() +
  geom_point(data = dat_agg, aes(x = pvldh_pg_ml, y = pfldhpvldh_pvldh_line, size = sqrt(n)),
             shape = 1) +
  geom_line(data = rdt3_pvldh_preds, aes(x = pvldh_pg_ml, y = x50_percent)) +
  geom_ribbon(data = rdt3_pvldh_preds,aes(x = pvldh_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent),
              fill = cols[3], alpha = 0.3) +
  scale_size_continuous("Number of samples", breaks = sqrt(c(1, 10, 800)), labels = c(1, 10, 800)) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity (pvLDH line on pfLDH/pvLDH RDT)") +
  scale_x_log10() +
  theme_bw()

ppp = ggarrange(p1, p2)

annotate_figure(ppp, top = text_grob("pfLDH/pvLDH RDT", 
                                     color = "firebrick3", face = "bold", size = 18))
ggsave("plots/NEW_model_fits_pfldhpvldh_POS.tiff", dpi=300, height=5, width=12.3, units="in", compression = "lzw")




# estimating the 90% probability of positivity values 

rdt1_hrp2_preds = readRDS("model_outputs/rdt1_hrp2_predspos_only.RDS")
rdt1_pfldh_preds = readRDS("model_outputs/rdt1_pfldh_predspos_only.RDS")

rdt2_hrp2_preds = readRDS("model_outputs/rdt2_hrp2_predspos_only.RDS")
rdt2_pvldh_preds = readRDS("model_outputs/rdt2_pvldh_predspos_only.RDS")

rdt3_pfldh_preds = readRDS("model_outputs/rdt3_pfldh_predspos_only.RDS")
rdt3_pvldh_preds = readRDS("model_outputs/rdt3_pvldh_predspos_only.RDS")


thresh_fun <- function(df, thresh = 0.9){
  est = df[which.min(abs(df$x50_percent - thresh)),1]
  lower = df[which.min(abs(df$x97_5_percent - thresh)),1]
  upper = df[which.min(abs(df$x2_5_percent  - thresh)),1]
  return(c(est, lower, upper))
}


rdt1_hrp2_preds_90 = thresh_fun(rdt1_hrp2_preds)
rdt1_pfldh_preds_90 = thresh_fun(rdt1_pfldh_preds)
rdt2_hrp2_preds_90 = thresh_fun(rdt2_hrp2_preds)
rdt2_pvldh_preds_90 = thresh_fun(rdt2_pvldh_preds)
rdt3_pfldh_preds_90 = thresh_fun(rdt3_pfldh_preds)
rdt3_pvldh_preds_90 = thresh_fun(rdt3_pvldh_preds)

bind_cols(unlist(rdt1_hrp2_preds_90),
          unlist(rdt1_pfldh_preds_90),
          unlist(rdt2_hrp2_preds_90),
          unlist(rdt2_pvldh_preds_90),
          unlist(rdt3_pfldh_preds_90),
          unlist(rdt3_pvldh_preds_90)) %>% 
  t()

hrp2_lims = c(rdt1_hrp2_preds_90[1], rdt2_hrp2_preds_90[1])
pfldh_lims = c(rdt1_pfldh_preds_90[1], rdt3_pfldh_preds_90[1])
pvldh_lims = c(rdt2_pvldh_preds_90[1], rdt3_pvldh_preds_90[1])


#### compare lines side-by-side ####
##### HRP2 #####
rdt1_hrp2_preds_x <- rdt1_hrp2_preds %>% mutate(RDT = "HRP2/pfLDH")
rdt2_hrp2_preds_x <- rdt2_hrp2_preds %>% mutate(RDT = "HRP2/pvLDH")

hrp2_all = bind_rows(rdt1_hrp2_preds_x, rdt2_hrp2_preds_x)

combo_1 <- ggplot() +
  geom_ribbon(data = hrp2_all,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent,
                                  fill = RDT), alpha = 0.3)  +
  geom_line(data = hrp2_all, aes(x = hrp2_pg_ml, y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[1:2]) +
  scale_color_manual(values = cols2[1:2]) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("HRP2 lines") +
  scale_x_log10() + 
  geom_hline(yintercept = 0.9,linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(hrp2_lims),linetype = "dashed", color = "grey40") +
  theme_pubr()


combo_1

##### pfLDH #####
rdt1_pfldh_preds_x <- rdt1_pfldh_preds %>% mutate(RDT = "HRP2/pfLDH")
rdt3_pfldh_preds_x <- rdt3_pfldh_preds %>% mutate(RDT = "pfLDH/pvLDH")

pfldh_all = bind_rows(rdt1_pfldh_preds_x, rdt3_pfldh_preds_x)

combo_2 <- ggplot() +
  geom_ribbon(data = pfldh_all,aes(x = pfldh_pg_ml , ymin = x2_5_percent, ymax = x97_5_percent,
                                   fill = RDT), alpha = 0.2)  +
  geom_line(data = pfldh_all, aes(x = pfldh_pg_ml , y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[3:4]) +
  scale_color_manual(values = cols2[3:4]) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("pfLDH lines") +
  geom_hline(yintercept = 0.9, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(pfldh_lims),linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  theme_pubr()


##### pvLDH #####
rdt2_pvldh_preds_x <- rdt2_pvldh_preds %>% mutate(RDT = "HRP2/pvLDH")
rdt3_pvldh_preds_x <- rdt3_pvldh_preds %>% mutate(RDT = "pfLDH/pvLDH")

pvldh_all = bind_rows(rdt2_pvldh_preds_x, rdt3_pvldh_preds_x)

combo_3 <- ggplot() +
  geom_ribbon(data = pvldh_all,aes(x = pvldh_pg_ml , ymin = x2_5_percent, ymax = x97_5_percent,
                                   fill = RDT), alpha = 0.2)  +
  geom_line(data = pvldh_all, aes(x = pvldh_pg_ml , y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[5:6]) +
  scale_color_manual(values = cols2[5:6]) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("pvLDH lines") +
  geom_hline(yintercept = 0.9,linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(pvldh_lims),linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  theme_pubr()

ggarrange(combo_1, combo_2, combo_3, ncol =3, legend = "bottom")

ggsave("plots/NEW_model_fits_combos_pos_new_antigen_concentration_new_2026.tiff", dpi=600, height=5, width=12, units="in", compression = "lzw")
ggsave("plots/NEW_model_fits_combos_pos_new_antigen_concentration_new_2026.pdf", dpi=600, height=5, width=12)





# estimating the 95% probability of positivity values 

rdt1_hrp2_preds = readRDS("model_outputs/rdt1_hrp2_predspos_only.RDS")
rdt1_pfldh_preds = readRDS("model_outputs/rdt1_pfldh_predspos_only.RDS")

rdt2_hrp2_preds = readRDS("model_outputs/rdt2_hrp2_predspos_only.RDS")
rdt2_pvldh_preds = readRDS("model_outputs/rdt2_pvldh_predspos_only.RDS")

rdt3_pfldh_preds = readRDS("model_outputs/rdt3_pfldh_predspos_only.RDS")
rdt3_pvldh_preds = readRDS("model_outputs/rdt3_pvldh_predspos_only.RDS")


thresh_fun <- function(df, thresh = 0.95){
  est = df[which.min(abs(df$x50_percent - thresh)),1]
  lower = df[which.min(abs(df$x97_5_percent - thresh)),1]
  upper = df[which.min(abs(df$x2_5_percent  - thresh)),1]
  return(c(est, lower, upper))
}


rdt1_hrp2_preds_90 = thresh_fun(rdt1_hrp2_preds)
rdt1_pfldh_preds_90 = thresh_fun(rdt1_pfldh_preds)
rdt2_hrp2_preds_90 = thresh_fun(rdt2_hrp2_preds)
rdt2_pvldh_preds_90 = thresh_fun(rdt2_pvldh_preds)
rdt3_pfldh_preds_90 = thresh_fun(rdt3_pfldh_preds)
rdt3_pvldh_preds_90 = thresh_fun(rdt3_pvldh_preds)

bind_cols(unlist(rdt1_hrp2_preds_90),
          unlist(rdt1_pfldh_preds_90),
          unlist(rdt2_hrp2_preds_90),
          unlist(rdt2_pvldh_preds_90),
          unlist(rdt3_pfldh_preds_90),
          unlist(rdt3_pvldh_preds_90)) %>% 
  t()

hrp2_lims = c(rdt1_hrp2_preds_90[1], rdt2_hrp2_preds_90[1])
pfldh_lims = c(rdt1_pfldh_preds_90[1], rdt3_pfldh_preds_90[1])
pvldh_lims = c(rdt2_pvldh_preds_90[1], rdt3_pvldh_preds_90[1])


#### compare lines side-by-side ####
##### HRP2 #####
rdt1_hrp2_preds_x <- rdt1_hrp2_preds %>% mutate(RDT = "HRP2/pfLDH")
rdt2_hrp2_preds_x <- rdt2_hrp2_preds %>% mutate(RDT = "HRP2/pvLDH")

hrp2_all = bind_rows(rdt1_hrp2_preds_x, rdt2_hrp2_preds_x)

combo_1 <- ggplot() +
  geom_ribbon(data = hrp2_all,aes(x = hrp2_pg_ml, ymin = x2_5_percent, ymax = x97_5_percent,
                                  fill = RDT), alpha = 0.3)  +
  geom_line(data = hrp2_all, aes(x = hrp2_pg_ml, y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[1:2]) +
  scale_color_manual(values = cols2[1:2]) +
  labs(x = "HRP2 concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("HRP2 lines") +
  scale_x_log10() + 
  geom_hline(yintercept = 0.95,linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(hrp2_lims),linetype = "dashed", color = "grey40") +
  theme_pubr()


combo_1

##### pfLDH #####
rdt1_pfldh_preds_x <- rdt1_pfldh_preds %>% mutate(RDT = "HRP2/pfLDH")
rdt3_pfldh_preds_x <- rdt3_pfldh_preds %>% mutate(RDT = "pfLDH/pvLDH")

pfldh_all = bind_rows(rdt1_pfldh_preds_x, rdt3_pfldh_preds_x)

combo_2 <- ggplot() +
  geom_ribbon(data = pfldh_all,aes(x = pfldh_pg_ml , ymin = x2_5_percent, ymax = x97_5_percent,
                                   fill = RDT), alpha = 0.2)  +
  geom_line(data = pfldh_all, aes(x = pfldh_pg_ml , y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[3:4]) +
  scale_color_manual(values = cols2[3:4]) +
  labs(x = "pfLDH concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("pfLDH lines") +
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(pfldh_lims),linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  theme_pubr()


##### pvLDH #####
rdt2_pvldh_preds_x <- rdt2_pvldh_preds %>% mutate(RDT = "HRP2/pvLDH")
rdt3_pvldh_preds_x <- rdt3_pvldh_preds %>% mutate(RDT = "pfLDH/pvLDH")

pvldh_all = bind_rows(rdt2_pvldh_preds_x, rdt3_pvldh_preds_x)

combo_3 <- ggplot() +
  geom_ribbon(data = pvldh_all,aes(x = pvldh_pg_ml , ymin = x2_5_percent, ymax = x97_5_percent,
                                   fill = RDT), alpha = 0.2)  +
  geom_line(data = pvldh_all, aes(x = pvldh_pg_ml , y = x50_percent, color = RDT), linewidth = 1) +
  scale_fill_manual(values = cols2[5:6]) +
  scale_color_manual(values = cols2[5:6]) +
  labs(x = "pvLDH concentration (pg/mL)", y = "Probability of RDT positivity") +
  ggtitle("pvLDH lines") +
  geom_hline(yintercept = 0.95,linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = unlist(pvldh_lims),linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  theme_pubr()

ggarrange(combo_1, combo_2, combo_3, ncol =3, legend = "bottom")


