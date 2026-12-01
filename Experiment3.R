##########
# Set-Up #
##########

# Remove pre-loaded variables/references for a clean slate
rm(list=ls())
# Load necessary packages 
library(plyr)
library(dplyr)
library(ggplot2)
library(lmerTest)
library(ggsignif)
library(lattice)
library(tidyverse)
library(grid)

################
# SSE Function #
################
# summarySE for mean, sd, se, and ci
summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  require(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  # Rename the "mean" column    
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the mean
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval: 
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

######################
# Data Pre-Processing#
######################

# Specify columns and read in the data, and the list of critical regions
cols = c("time","subj","type","square","null","cond","item","wordnumber","word", "foil","Value","correct","rt","fulltext")
data = read.csv('Exp3Results.csv', header = 1, sep = ',', comment.char = '#', col.names = cols)

# Format Critical parts of sub-experiment
data$correct = as.character(ifelse(data$correct == "yes", 1,0))
data$item <- as.numeric(data$item)
# Extract data for trials by subexpt
exp3.data = subset(data, substr(cond, 0,4) == "exp.") 

# Convert hash to subject number 
exp3.data <- exp3.data %>%
  mutate(subj = paste(subj, time),
         subj = factor(subj, levels = unique(subj),
                       labels = 1:length(unique(subj))))

# change classifications of columns so we can more easily work with them
exp3.data$time <- as.numeric(as.character(exp3.data$time))
exp3.data$subj <- as.character(exp3.data$subj)
exp3.data$rt <- as.numeric(as.character(exp3.data$rt))
exp3.data$cond <- as.factor(exp3.data$cond)
exp3.data$wordnumber <- as.numeric(as.character(exp3.data$wordnumber))
#take everything off the label except condition letter
exp3.data$cond = substring(exp3.data$cond, 5) 

#calculate error rate:
# proportion incorrect
error_rate <- mean(exp3.data$correct == "0")

#keep only correct responses
exp3.data <- exp3.data %>%
  filter(correct == "1")

exp3.data <- exp3.data %>% 
  # just to make sure we are only looking at the four conditions
  filter(cond %in% c("a","b","c","d")) %>% 
  # assign contrasts (scaled sum coded)
  mutate(PronounMatch_c = ifelse(cond %in% c("a","c"), -1/2, 1/2), 
         ClauseType_c = ifelse(cond %in% c("a","b"), -1/2, 1/2),
         PronounMatch = ifelse(cond %in% c("a", "c"), "Match", "Mismatch"), 
         ClauseType = ifelse(cond%in% c("a", "b"), "ARC", "RRC"),
  )

# remove outliers using standard outlier removal for maze

exp3.fastslow <- exp3.data %>%
  filter((rt<100 | rt>10000)) # drops unusually fast (<100 ms) or unusually slow (>10,000 ms) RTs

exp3.data <- exp3.data %>%
  filter(!(rt<100 | rt>10000)) #this resulted in no observations removed at the critical region

# log transform RTs
exp3.data <- exp3.data %>%
  mutate(LogRT = log(rt))

##########################
# Descriptive Statistics #
##########################

# sse summary tables
reflexive_sse_log <- summarySE(data = subset(exp3.data, wordnumber==10), 
                        measurevar = "LogRT", 
                        groupvars = c("PronounMatch","ClauseType"),
                        na.rm = TRUE)

reflexive_sse <- summarySE(data = subset(exp3.data, wordnumber==10), 
                               measurevar = "rt", 
                               groupvars = c("PronounMatch","ClauseType"),
                               na.rm = TRUE)

all_sse <- summarySE(data = exp3.data, 
                     measurevar = "rt", 
                     groupvars = c("PronounMatch","ClauseType","wordnumber"),
                     na.rm = TRUE)

adj_sse <- summarySE(data = subset(exp3.data, wordnumber==4), 
                           measurevar = "rt", 
                           groupvars = c("ClauseType"),
                           na.rm = TRUE)

# plot

plots_theme <- theme_classic(base_size = 30) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_blank(),
    
    panel.grid.major.y = element_line(
      color = "grey90",
      linewidth = 0.5,
      linetype = "solid"
    ),
    
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank()
  )

plot_reflexive <- function(data, ylab = "Mean RT (ms)") {
  ggplot(data, aes(x = ClauseType, y = mean, color = PronounMatch)) +
    geom_errorbar(
      aes(ymin = mean - se, ymax = mean + se),
      width = 0.12,
      linewidth = 1.5,
      position = position_dodge(width = 0.35)
    ) +
    geom_point(
      size = 2.6,
      position = position_dodge(width = 0.35)
    ) +
    scale_color_manual(values = c("Match" = "#E76F51", 
                                  "Mismatch" = "#6A4C93")) +
    labs(x = "Adjective Information Structure", y = ylab) +
    plots_theme
}

plot_reflexive_log <- function(data, ylab = "Mean log RT") {
  ggplot(data, aes(x = ClauseType, y = mean, color = PronounMatch)) +
    geom_errorbar(
      aes(ymin = mean - se, ymax = mean + se),
      width = 0.12,
      linewidth = 0.6,
      position = position_dodge(width = 0.35)
    ) +
    geom_point(
      size = 2.6,
      position = position_dodge(width = 0.35)
    ) +
    scale_color_manual(values = c("Match" = "#E76F51", 
                                  "Mismatch" = "#6A4C93")) +
    labs(x = "Adjective Information Structure", y = ylab) +
    plots_theme
}

plot_adj <- function(data, ylab = "Mean RT (ms)") {
  ggplot(data, aes(x = ClauseType, y = mean)) +
    geom_errorbar(
      aes(ymin = mean - se, ymax = mean + se),
      width = 0.12,
      linewidth = 1.5,
      position = position_dodge(width = 0.35)
    ) +
    geom_point(
      size = 2.6,
      position = position_dodge(width = 0.35)
    ) +
    labs(x = "Adjective Information Structure", y = ylab) +
    plots_theme
}

p <- plot_reflexive(reflexive_sse)
p_log <- plot_reflexive_log(reflexive_sse_log)
p_adj <- plot_adj(adj_sse)

p
p_log
p_adj


# plot all regions

exp3_sentence <- ggplot(all_sse, aes(x=wordnumber, y=mean, color=PronounMatch)) + 
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=.1) +
  geom_line(aes(linetype = ClauseType)) + 
  geom_point()+
  scale_linetype_manual(values=c("solid", "dotted"))+
  scale_color_manual(values = c("Match" = "#E76F51", 
                                "Mismatch" = "#6A4C93")) +
  labs(title="Experiment 3: ARC vs. RRC",x="Region", y = "Mean RT (ms)")+
  scale_y_continuous(breaks = c(0:1500*100)) +
  scale_x_continuous(breaks = c(0:14*1),
                     labels = c("The","cashier(,)","who","was","handsome(,)",
                                "earned","a","promotion","after", "committing","himself/herself","to","excellent","customer","service.")) +
  theme(axis.text.x = element_text(size=9, angle =90),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.grid.major.y = element_line(
          color = "grey90",
          linewidth = 0.5,
          linetype = "solid"
        ),
        
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank()
  )

exp3_sentence


########################
# Statistical Modeling #
########################

exp3.mdl <- lmer(LogRT ~ PronounMatch_c * ClauseType_c+ (1 | subj) + (1 | item), data = subset(exp3.data, wordnumber==10), 
                 REML=F,control = lmerControl(optimizer = "bobyqa"))
summary(exp3.mdl) 




exp5b.mdl <- lmer(
  LogRT ~ ProMatch * ClauseType + (1 | subj) + (1 | item),
  data = subset(exp6.data, wordnumber==10),
  REML = FALSE
)

summary(exp5b.mdl)

exp5b_adj.mdl <- lmer(
  LogRT ~ ClauseType + (1 | subj) + (1 | item),
  data = subset(exp6.data, wordnumber==4),
  REML = FALSE
)

summary(exp5b_adj.mdl)

library(emmeans)

emm <- emmeans(exp5b.mdl, ~ ProMatch * ClauseType)

contrast(emm, interaction = "pairwise", by = "ClauseType")

#extract mismatch effect:
pairs(emm, by = "ClauseType")

#compare GMME across structures
contrast(emm, 
         interaction = c("pairwise", "pairwise"))

library(simr)

# e.g., increase from 100 to 150 subjects
m_ext <- extend(exp5b.mdl, along="subj", n=200)

# Run simulation: 1000 simulations, testing the 3-way interaction coefficient
power_sim <- powerSim(m_ext,
                      nsim = 1000,
                      test = fixed("ProMatch:ClauseType", "t"))
summary(power_sim)

#mismatch plot:

# 1. Subset to reflexive region
exp6_ref <- exp6.data %>%
  filter(wordnumber == 10)

# 2. Compute participant-level means
effects_subj <- exp6_ref %>%
  group_by(subj, Clause, Pronoun) %>%
  summarise(mean_rt = mean(rt, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Pronoun, values_from = mean_rt) %>%
  mutate(effect = Mismatch - Match) %>%
  filter(!is.na(effect))

# 3. Summarise for plotting
effects_summary <- effects_subj %>%
  group_by(Clause) %>%
  summarise(
    n = n(),
    mean_effect = mean(effect),
    se = sd(effect) / sqrt(n),
    ci = qt(.975, df = n - 1) * se,
    .groups = "drop"
  )

ggplot(effects_summary, aes(x = Clause, y = mean_effect)) +
  geom_col(width = .6) +
  geom_errorbar(aes(ymin = mean_effect - ci,
                    ymax = mean_effect + ci),
                width = .2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "Structure Type",
    y = "Mismatch Effect (ms)",
    title = "Gender mismatch effect at reflexive region"
  ) +
  theme_classic(base_size = 14)

ggplot(effects_summary, aes(x = Clause, y = mean_effect)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_effect - ci,
                    ymax = mean_effect + ci),
                width = .15) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "Structure Type",
    y = "Mismatch Effect (ms)",
    title = "Gender mismatch effect at reflexive region"
  ) +
  theme_classic(base_size = 14) 
