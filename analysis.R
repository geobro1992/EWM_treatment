library(readr)
library(readxl)
library(robustbase)
library(ggeffects)
library(ggplot2)
library(ggdist)
library(ggpubr)
library(ggrepel)
library(ggforce)
library(RColorBrewer)
library(tidyverse)
library(MASS)
library(rstatix)
library(lubridate)
library(rasterdiv)
library(glmtoolbox)
library(emmeans)
library(multcomp)
library(MuMIn)
library(report)
library(qpcR)
library(viridis)

# load in data files
load("data_prep.RData")

# IDs of treated lakes
trt.lakes = unique(trts$WBIC)

#################
# 1. AOR analysis
#################

####################################
# extract and summarize species data

wi_foo = wi_foo_update
  
spp_dat = wi_foo[,-c(2:43, 240:241)]
  
spp_dat = spp_dat %>% 
    group_by(WBIC) %>%
    summarise(across(everything(), mean)) 
  
spp_dat[spp_dat == 0] = NA
spp_dat = as.data.frame(spp_dat)
  
  
##################
# invasion status
  
inv.status = vector()
  
for(j in 1:length(spp_dat[,1])){
    
  if((is.na(spp_dat$`Myriophyllum spicatum or M sibiricum X spicatum`[j]))) 
      inv.status[j] = "uninvaded" 
    else 
      if((spp_dat$WBIC[j] %in% trt.lakes & !is.na(spp_dat$`Myriophyllum spicatum or M sibiricum X spicatum`[j]))) 
        inv.status[j] = "invaded_treated" 
      else 
        if((!spp_dat$WBIC[j] %in% trt.lakes & !is.na(spp_dat$`Myriophyllum spicatum or M sibiricum X spicatum`[j]))) 
          inv.status[j] = "invaded_untreated" 
  }
  
  
spp_dat = spp_dat %>%
    dplyr::select(-WBIC)
  
  
####################
# evenness by status
  
n.com = spp_dat %>%
  dplyr::select(any_of(natives))
  
n.com[is.na(n.com)] = 0
  
pielous.evenness <- function(species_counts) {
    # 2. Calculate Species Richness (S) - number of species with counts > 0
    S <- sum(species_counts > 0)
    # 3. Calculate Relative Abundances (p_i)
    p_i <- species_counts[species_counts > 0] / sum(species_counts)
    # 4. Calculate Shannon Diversity (H')
    H_prime <- -sum(p_i * log(p_i))
    # 5. Calculate Pielou's Evenness (J')
    J_prime <- H_prime / log(S)
    
    print(J_prime)
    
  }
  
p.e = apply(n.com, 1, function(x) pielous.evenness(x))
  
df = data.frame(inv.status, p.e = as.numeric(p.e))
  
df %>% group_by(inv.status) %>%
    summarise(mean = mean(p.e, na.rm = T), sd = sd(p.e, na.rm = T), n = sum(!is.na(p.e)))
  

##########################
# AOR regression by status
  
spp_dat = split(spp_dat, f = inv.status)
  
aor_dat = data.frame(occupancy = lapply(spp_dat, FUN = function(x) apply(x, 2, FUN = function(y) sum(!is.na(y)))),
                       abundance = lapply(spp_dat, FUN = function(x) apply(x, 2, FUN = function(y) mean(y, na.rm = T))))
  
  
aor_dat$spp = row.names(aor_dat)
  
abs = aor_dat %>% dplyr::select(spp, abundance.invaded_treated, abundance.invaded_untreated, abundance.uninvaded) %>% 
    gather(key = "invaded", value = "abundance", -spp)
  
occ = aor_dat %>% dplyr::select(spp, occupancy.invaded_treated, occupancy.invaded_untreated, occupancy.uninvaded) %>% 
    gather(key = "invaded", value = "occupancy", -spp) %>% dplyr::select(occupancy)
  
abs$occupancy = occ$occupancy
  
abs[is.na(abs)] = 0
  
  
abs$n.sites = NA
  
for(j in 1:length(abs$spp)){
    
    if((abs$invaded[j] == "abundance.uninvaded")) 
      abs$n.sites[j] = length(spp_dat$uninvaded$Bryophyta)
    else 
      if((abs$invaded[j] == "abundance.invaded_treated"))
        abs$n.sites[j] = length(spp_dat$invaded_treated$Bryophyta)
      else
        if((abs$invaded[j] == "abundance.invaded_untreated"))
          abs$n.sites[j] = length(spp_dat$invaded_untreate$Bryophyta)
        
  }
  
abs = merge(abs, spp_info, by.x = "spp", by.y = "Scientific.Name")
  
abs = abs[which(abs$Native.Status == "Native"), ]

abs$invaded = as.factor(abs$invaded)
levels(abs$invaded) = c("Treated", "Untreated", "Uninvaded")
abs$invaded = fct_rev(abs$invaded)
abs = abs[abs$occupancy > 0, ]


m.all <- glmrob(cbind(occupancy, n.sites-occupancy) ~ abundance * invaded, family = binomial, data = abs, maxit = 1000)
  
  
plot(ggpredict(m.all, terms = c("abundance [all]", "invaded"))) + 
    theme_Publication() + 
    ggtitle("") + 
    xlab("Abundance") + xlim(0, 0.35) +
    ylab("Occupancy") +
    geom_point(data = abs, aes(x = abundance, y = occupancy / n.sites, fill = invaded, col = invaded)) +
    scale_color_brewer(palette = "Dark2") + scale_fill_brewer(palette = "Dark2")+
    theme(legend.title = element_blank())
  


######################
# 2. pre-post analysis
######################


########################
# filter and format data

wi_foo_update = wi_foo_update %>% 
  filter(yr >= 2015)

trts = trts %>%
  filter(StartYear >= 2015)

# filter foo surveys that have been treated
pi.trt = wi_foo_update %>% filter(WBIC %in% trts$WBIC)
pi.trt$WBIC = as.character(pi.trt$WBIC)

# merge
df = left_join(pi.trt, trts, by = "WBIC", relationship = "many-to-many")
df$StartYear = as.numeric(df$StartYear)

# calculate time since treatment and time since invasion
df$lag = df$yr - df$StartYear
df$YSI = df$StartYear - df$Year.First.Found

# separate out pre and post treatment surveys
pre = df %>% filter(lag < 0)
post = df %>% filter(lag >= 0)

post = post %>% group_by(WBIC, yr) %>%
  arrange(WBIC, lag) %>%
  slice_head(n = 1) %>%
  ungroup() %>% filter(WBIC %in% pre$WBIC)

pre = pre %>% group_by(WBIC) %>%
  arrange(WBIC, lag) %>%
  slice_tail(n = 1) %>%
  ungroup() %>% filter(WBIC %in% post$WBIC) %>% 
  left_join(dplyr::select(post, WBIC), by = "WBIC") %>%
  mutate(lag = post$lag)

# extract just the native species
pre.n = pre %>%
  dplyr::select(any_of(natives))

post.n = post %>%
  dplyr::select(any_of(natives))

# remove missing species
post.n = post.n[,-(which(colSums(pre.n[ ,1:ncol(pre.n)], na.rm = T) == 0))]
pre.n = pre.n[,-(which(colSums(pre.n[ ,1:ncol(pre.n)], na.rm = T) == 0))]


# get pre-post difference in EWM, native abundance, and native richness
ewm_result <- dplyr::select(post,`Myriophyllum spicatum or M sibiricum X spicatum`) - dplyr::select(pre,`Myriophyllum spicatum or M sibiricum X spicatum`)
pre$trt.effect = ifelse(ewm_result$`Myriophyllum spicatum or M sibiricum X spicatum` < 0, 1, 0)

nab_result <- post.n - pre.n
pre$nab.effect = ifelse(rowSums(nab_result, na.rm = T) < 0, 1, 0)

com_result <- rowSums(post.n > 0, na.rm = T) - rowSums(pre.n > 0)
pre$com.effect = ifelse(com_result < 0, 1, 0)


# pre-treatment metrics
pre$preEWM = pre$`Myriophyllum spicatum or M sibiricum X spicatum`
pre$pre.richness = rowSums(dplyr::select(pre.n,`Bidens beckii`:`Zizania sp`) > 0, na.rm =T)
pre$pre.nab = rowSums(dplyr::select(pre.n,`Bidens beckii`:`Zizania sp`), na.rm =T)


############################################
# ecological predictors of treatment success

lchem_wide = pivot_wider(lchem, names_from = DNR_PARAMETER_DESCRIPTION, values_from = RESULT_AMT, values_fn = function(x) mean(x, na.rm = T))

df = left_join(pre, lsize, by = "WBIC")
df = left_join(df, lchem_wide, by = "WBIC")
df$chem = as.factor(df$`Standardized Name`)
df = df %>% drop_na(chem)
df$chem = fct_recode(df$chem,
                     "24D" = "Triclopyr; 2,4-D",
                     "24D" = "2,4-D",
                     "DiquatEndothall" = "Endothall",
                     "DiquatEndothall" = "Diquat",
                     "DiquatEndothall" = "Diquat;Endothall",
                     "FlorpyrauxifenBenzyl" = "Florpyrauxifen-benzyl")

df = df %>% filter(chem == "24D" | chem == "FlorpyrauxifenBenzyl" | chem == "DiquatEndothall")


#####################
# logisitc regression

# top models for each response variable
mtop = glm(formula = trt.effect ~ p.area + chem + lag + YSI +  
             lag:YSI +
             offset(preEWM), 
           family = binomial(link = "logit"), data = df)

mtop2 = glm(formula = nab.effect ~ preEWM * p.area + offset(pre.nab), family = binomial(link = "logit"), data = df)

mtop3 = glm(formula = com.effect ~ lag * p.area + chem, family = binomial(link = "logit"), data = df)


#####################
# model validation

report(mtop)
report(mtop2)
report(mtop3)

hltest(mtop)
hltest(mtop2)
hltest(mtop3)

em_means <- emmeans(mtop, "chem")
pairs(em_means, adjust = "holm")

em_means <- emmeans(mtop3, "chem")
pairs(em_means, adjust = "holm")


# plotting
# model predictions
plot(ggpredict(mtop, terms = c("lag [0:5]", "YSI [40, 1]", "p.area [0.1, 1]"), ci_level = 0.95)) + 
  theme_Publication() + 
  ggtitle("") + 
  xlab("Years since treatment") +
  ylab("Probability that EWM abundance\n is lower post-treatment") + ylim(0, 1) + 
  theme(legend.position = "top") +
  labs(color = "Years since invasion") +
  guides(colour = guide_legend(title.position = "top")) + 
  scale_fill_Publication() + scale_colour_Publication()

plot(ggpredict(mtop, terms = c("chem"), ci_level = 0.95)) + 
  theme_Publication() + 
  ggtitle("") + 
  xlab("Chemical used") +
  ylab("Probability that EWM abundance\n is lower post-treatment") + ylim(0, 1) 

plot(ggpredict(mtop3, terms = c("chem"), ci_level = 0.95)) + 
  theme_Publication() + 
  ggtitle("") + 
  xlab("Chemical used") +
  ylab("Probability that native richness\n is lower post-treatment") + ylim(0, 1) 



########################
# YSI ~ t.area contours

# predictions for contours
p1 = ggpredict(mtop, terms = c("YSI [0:50]", "p.area [all]", "chem [FlorpyrauxifenBenzyl]"), ci_level = NA)
p1$group = as.numeric(as.character(p1$group))
p1 = p1 %>% filter(group >= 0.1 & group <= 1)

p1d = ggpredict(mtop, terms = c("YSI [0:50]", "p.area [all]", "chem [24D]"), ci_level = NA)
p1d$group = as.numeric(as.character(p1d$group))
p1d = p1d %>% filter(group >= 0.1 & group <= 1)

p1e = ggpredict(mtop, terms = c("YSI [0:50]", "p.area [all]", "chem [DiquatEndothall]"), ci_level = NA)
p1e$group = as.numeric(as.character(p1e$group))
p1e = p1e %>% filter(group >= 0.1 & group <= 1)


p2 = ggpredict(mtop2, terms = c("p.area [all]"), ci_level = NA)
p2 = p2 %>% filter(x >= 0.1 & x <= 1)
p2 = data.frame(t.area = rep(p2$x, length(unique(p1$x))), p = rep(p2$predicted, length(unique(p1$x))))



# EWM plot - FlorpyrauxifenBenzyl
pred.dat = data.frame(cb = p1$predicted, t.area = p1$group, YSI = p1$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)

# EWM plot - 24D
pred.dat = data.frame(cb = p1d$predicted, t.area = p1d$group, YSI = p1d$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

filled.contour(unique(p1d$group), unique(p1d$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)

# EWM plot - Diquot/Endothall
pred.dat = data.frame(cb = p1e$predicted, t.area = p1e$group, YSI = p1e$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)


filled.contour(unique(p1e$group), unique(p1e$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1e$group), unique(p1e$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)



# native plot
pred.dat = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)


##########
#SOS plots

# SOS - 24D  
pred.dat = data.frame(cb = p1d$predicted - p2$p, t.area = p1d$group, YSI = p1d$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1d$predicted, t.area = p1d$group, YSI = p1d$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)

filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
  points(df$p.area, df$YSI, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.5, drawlabels = F, lty = "dashed")
  
}
)


# SOS - FlorpyrauxifenBenzyl
pred.dat = data.frame(cb = p1$predicted - p2$p, t.area = p1$group, YSI = p1$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1$predicted, t.area = p1$group, YSI = p1$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
      points(df$p.area, df$YSI, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.5, drawlabels = F, lty = "dashed")
  
}
)


# SOS - Diquot/Endothall
pred.dat = data.frame(cb = p1e$predicted - p2e$p, t.area = p1e$group, YSI = p1e$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2e$p, t.area = p1e$group, YSI = p1e$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1e$predicted, t.area = p1e$group, YSI = p1e$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Years since invasion"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
      points(df$p.area, df$YSI, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.3, drawlabels = F, lty = "dashed")
  
}
)



#################
# preEWM ~ t.area

# predictions for contours
p1 = ggpredict(mtop, terms = c("preEWM [all]", "p.area [all]", "chem [FlorpyrauxifenBenzyl]"), ci_level = NA)
p1$group = as.numeric(as.character(p1$group))
p1 = p1 %>% filter(group >= 0.1 & group <= 1)

p1d = ggpredict(mtop, terms = c("preEWM [all]", "p.area [all]", "chem [24D]"), ci_level = NA)
p1d$group = as.numeric(as.character(p1d$group))
p1d = p1d %>% filter(group >= 0.1 & group <= 1)

p1e = ggpredict(mtop, terms = c("preEWM [all]", "p.area [all]", "chem [DiquatEndothall]"), ci_level = NA)
p1e$group = as.numeric(as.character(p1e$group))
p1e = p1e %>% filter(group >= 0.1 & group <= 1)

p2 = ggpredict(mtop2, terms = c("preEWM [all]", "p.area [all]"), ci_level = NA)
p2$group = as.numeric(as.character(p2$group))
p2 = p2 %>% filter(group >= 0.1 & group <= 1)



# EWM plot - 24D
pred.dat = data.frame(cb = p1$predicted, t.area = p1$group, EWM = p1$x)
pred.dat = pred.dat %>% spread(EWM, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)

# EWM plot - FlorpyrauxifenBenzyl
pred.dat = data.frame(cb = p1d$predicted, t.area = p1d$group, YSI = p1d$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

filled.contour(unique(p1d$group), unique(p1d$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)


# EWM plot - Diquot/Endothall
pred.dat = data.frame(cb = p1e$predicted, t.area = p1e$group, YSI = p1e$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)


filled.contour(unique(p1e$group), unique(p1e$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1e$group), unique(p1e$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)



# native plot
pred.dat = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, zlim = c(0,1), plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, drawlabels = T)
  
}
)


## SOS - 24D
pred.dat = data.frame(cb = p1d$predicted - p2$p, t.area = p1d$group, YSI = p1d$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1d$predicted, t.area = p1d$group, YSI = p1d$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, ylim = c(0, 0.45), zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
    points(df$p.area, df$preEWM, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.5, drawlabels = F, lty = "dashed")
  
}
)


# SOS - FlorpyrauxifenBenzyl
pred.dat = data.frame(cb = p1$predicted - p2$p, t.area = p1$group, YSI = p1$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2$p, t.area = p1$group, YSI = p1$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1$predicted, t.area = p1$group, YSI = p1$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, ylim = c(0, 0.45), zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
      points(df$p.area, df$YSI, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.5, drawlabels = F, lty = "dashed")
  
}
)


# SOS - Diquot/Endothall
pred.dat = data.frame(cb = p1e$predicted - p2$p, t.area = p1e$group, YSI = p1e$x)
pred.dat = pred.dat %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat  =as.matrix(pred.dat)

pred.dat2 = data.frame(cb = p2$p, t.area = p1e$group, YSI = p1e$x)
pred.dat2 = pred.dat2 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat2  =as.matrix(pred.dat2)

pred.dat3 = data.frame(cb = p1e$predicted, t.area = p1e$group, YSI = p1e$x)
pred.dat3 = pred.dat3 %>% spread(YSI, cb) %>% dplyr::select(-t.area)
pred.dat3  =as.matrix(pred.dat3)


filled.contour(unique(p1$group), unique(p1$x), pred.dat, ylim = c(0, 0.45), zlim = c(-0.6,0.6), color.palette = magma, plot.title = title(main = "", xlab = "Proportion of lake treated", ylab = "Invader abundance"), plot.axes = {
  axis(1)
  axis(2)
  contour(unique(p1$group), unique(p1$x), pred.dat, add = TRUE, lwd = 2, levels = 0, drawlabels = F)
      points(df$p.area, df$YSI, col = "gray", pch = 16, cex = 0.5)
      contour(unique(p1$group), unique(p1$x), pred.dat2, add = TRUE, lwd = 2, levels = 0.25, drawlabels = F, lty = "dashed")
      contour(unique(p1d$group), unique(p1d$x), pred.dat3, add = TRUE, lwd = 2, levels = 0.3, drawlabels = F, lty = "dashed")
  
}
)
