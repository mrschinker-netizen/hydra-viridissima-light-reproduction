# Reproductive efficacy of Hydra viridissima under different lighting conditions
# ZOO 612 capstone (UW-Madison): data, figures and exploratory ANOVAs
#
# Requires: ggplot2      Run: Rscript hydra_light_analysis.R
# Figures are saved to ./figures
#
# Day 7 note
#   Day 7.0 = counts observed on day 7, BEFORE 16 hydrae were added to each group
#   Day 7.5 = plotting label for the same day AFTER the addition
#   The reported ANOVAs label both as "day 7":
#     - counts of non-budding adults, budding adults and juveniles use day 7.5
#     - percentages and total individuals use day 7.0
#   Section 3 reproduces the reported results; section 4 uses day 7.5 throughout.
#
# One container per light condition, observed repeatedly: observations are not
# independent, so p-values are descriptive only.

library(ggplot2)

# 1. Data ---------------------------------------------------------------------
days   <- c(0, 7, 7.5, 11, 14, 18)
groups <- c("Constant light", "12hr light", "Dark")

hydra <- data.frame(
  Day    = rep(days, times = 3),
  Light  = factor(rep(groups, each = 6), levels = groups),
  Adults = c(11, 5, 21, 24,  1,  0,      # all adults, including budding
             11, 4, 20, 11, 11,  5,
             11, 8, 24, 21,  8,  1),
  Budding = c(0, 4, 4, 8, 0, 0,
              0, 1, 1, 0, 1, 0,
              0, 0, 0, 1, 3, 0),
  # Dark, day 7.5: 0 reflects a juvenile removed after being misidentified as a
  # flatworm (see Table 1 caption)
  Babies = c(0, 0, 0, 7,  0,  0,
             0, 0, 0, 6,  8,  0,
             0, 1, 0, 8, 13, 41)
)
hydra$Total <- hydra$Adults + hydra$Babies
# The original total-individuals figure used 25 (not 24) for dark, day 7.5
hydra$Total[hydra$Light == "Dark" & hydra$Day == 7.5] <- 25

safe_prop <- function(x, n) ifelse(n == 0, 0, x / n)   # 0/0 entered as 0
hydra$PropBudding <- safe_prop(hydra$Budding, hydra$Adults)  # of adults
hydra$PropBabies  <- safe_prop(hydra$Babies, hydra$Total)    # of all individuals

# 2. Figures ------------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)
cols <- c("Constant light" = "forestgreen", "12hr light" = "firebrick",
          "Dark" = "royalblue")

line_plot <- function(data, y, title, ylab, file) {
  p <- ggplot(data, aes(x = Day, y = .data[[y]], colour = Light)) +
    geom_line() +
    scale_colour_manual(values = cols) +
    labs(title = title, x = "Time (days)", y = ylab, colour = "Light treatment") +
    theme_bw()
  ggsave(file.path("figures", file), p, width = 7, height = 4.5, dpi = 300)
}

line_plot(hydra, "Total", "Total individuals over time",
          "Number of individuals", "fig1_total.png")

long <- rbind(
  data.frame(hydra[c("Day", "Light")], Stage = "Adults", Count = hydra$Adults),
  data.frame(hydra[c("Day", "Light")], Stage = "Juveniles", Count = hydra$Babies)
)
fig2 <- ggplot(long, aes(Day, Count, colour = Light, linetype = Stage)) +
  geom_line() +
  scale_colour_manual(values = cols) +
  scale_linetype_manual(values = c(Adults = "solid", Juveniles = "dashed")) +
  labs(title = "Adults and juveniles over time", x = "Time (days)",
       y = "Number of individuals", colour = "Light treatment") +
  theme_bw()
ggsave("figures/fig2_adults_juveniles.png", fig2, width = 7, height = 4.5, dpi = 300)

later <- subset(hydra, Day >= 11 | Day == 7)    # excludes days 0 and 7.5
line_plot(later, "PropBabies", "Proportion of juveniles over time",
          "Proportion of all individuals", "fig3_prop_juveniles.png")
line_plot(hydra, "Budding", "Budding adults over time",
          "Number of individuals", "fig4_budding.png")
line_plot(later, "PropBudding", "Proportion of adults budding over time",
          "Proportion of adults", "fig5_prop_budding.png")

# 3. Reported ANOVAs ----------------------------------------------------------
# Days 7, 11, 14, 18. Day is numeric (1 df); Light is a factor (2 df).
# Sequential (Type I) sums of squares, one model per response.

take_days <- function(d7) {
  d <- subset(hydra, Day %in% c(d7, 11, 14, 18))
  d$Day[d$Day == d7] <- 7
  d
}
post <- take_days(7.5)
pre  <- take_days(7)

# Counts (post-addition day 7). The reported juvenile ANOVA used 1 juvenile for
# dark, day 7.
post$NonBudding <- post$Adults - post$Budding
post$Juveniles  <- post$Babies
post$Juveniles[post$Light == "Dark" & post$Day == 7] <- 1
cat("\n===== Reported: counts =====\n")
print(summary(aov(cbind(NonBudding, Budding, Juveniles) ~ Day + Light, data = post)))

# Percentages and totals (pre-addition day 7), rounded as originally entered
reported <- data.frame(
  Day   = pre$Day,
  Light = pre$Light,
  PropBudding = c(0.8, 0.3333, 0, 0,   0.25, 0, 0.0909, 0,
                  0, 0.0476, 0.375, 0),
  PropBabies  = c(0, 0.2258, 0, 0,     0, 0.3529, 0.4211, 0,
                  0.111111, 0.2759, 0.6190, 0.9762),
  Total = pre$Total
)
cat("\n===== Reported: percentages and totals =====\n")
print(summary(aov(cbind(PropBudding, PropBabies, Total) ~ Day + Light, data = reported)))

# 4. Sensitivity: post-addition day 7 for every response ----------------------
post$Total[post$Light == "Dark" & post$Day == 7] <- 24
post$PropBabies <- safe_prop(post$Babies, post$Total)
cat("\n===== Sensitivity: day 7.5 throughout (Table 1 values) =====\n")
print(summary(aov(cbind(NonBudding, Budding, Babies, PropBudding, PropBabies, Total)
                  ~ Day + Light, data = post)))

sessionInfo()
