library(interval)
library(survival)
library(ggplot2)

load("Hemophilia_R_fits.RData")

################################################################################
#### R: interval-censored NPMLE
################################################################################
ic <- data.frame()
for (i in 1:length(fit.ic$strata)) {
    f <- fit.ic[i]
    group <- sub("^group=", "", names(fit.ic$strata)[i])
    tmp <- data.frame(Time = f$intmap[2, ],
                      Survival = 1 - cumsum(f$pf),
                      Group = group,
                      Method = "R: interval NPMLE")
    ic <- rbind(ic, tmp[is.finite(tmp$Time), ])
}

################################################################################
#### R: naive Kaplan-Meier
################################################################################
km <- data.frame(
    Time = fit.km$time,
    Survival = fit.km$surv,
    Group = rep(sub("^group=", "", names(fit.km$strata)), fit.km$strata),
    Method = "R: naive Kaplan-Meier"
)

################################################################################
#### SAS: PROC ICLIFETEST output
################################################################################
sas <- read.csv("hemophilia_SAS_survival.csv")
sas <- data.frame(
    Time = suppressWarnings(as.numeric(sas$RightBoundary)),
    Survival = sas$SurvProb,
    Group = sas$Group,
    Method = "SAS: interval NPMLE"
)
sas <- sas[is.finite(sas$Time) & !is.na(sas$Survival), ]

################################################################################
#### Common ggplot2 figure
################################################################################
groups <- c("No", "Low", "Medium", "High")
methods <- c("R: interval NPMLE", "R: naive Kaplan-Meier",
             "SAS: interval NPMLE")

start <- expand.grid(Group = groups, Method = methods)
start$Time <- 0
start$Survival <- 1

plot.data <- rbind(start, ic, km, sas)
plot.data$Group <- factor(plot.data$Group, levels = groups)
plot.data$Method <- factor(plot.data$Method, levels = methods)
plot.data <- plot.data[order(plot.data$Method, plot.data$Group,
                             plot.data$Time), ]

p <- ggplot(plot.data, aes(x = Time, y = Survival, color = Group)) +
    geom_step(linewidth = 0.8) +
    facet_wrap(~ Method, nrow = 1) +
    scale_color_manual(values = c(No = "#333333", Low = "#2875B9",
                                  Medium = "#218A75", High = "#C55B5B")) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
    coord_cartesian(xlim = c(0, 57), ylim = c(0, 1)) +
    labs(x = "Time", y = "Survival probability", color = "Dose group") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_blank(),
          panel.grid.minor = element_blank())

print(p)
ggsave("Hemophilia_Figure1_3.pdf", p, width = 12, height = 4.3)
ggsave("Hemophilia_Figure1_3.png", p, width = 12, height = 4.3, dpi = 300)
