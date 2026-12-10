
rm(list = ls())
set.seed(999)
# This code is useful for the Figure 1 a-c; conceptual representation of TPCs.
library(tidyverse)
temp <- seq(0, 60, length.out = 300)
# Broad thermal optimum with left skew
broad <- ifelse(
  temp <= 41,
  exp(-((temp - 41)/19)^2),  
  exp(-((temp - 41)/5)^2))

broad <- (broad / max(broad)) * 0.7 # scale the height

# Slightly left-skewed Gaussian-like curve
normal <- ifelse(
  temp <= 35,
  exp(-((temp - 35)/15)^2),
  exp(-((temp - 35)/5)^2))

normal <- normal / max(normal)

# Strongly left-skewed curve
left <- dlnorm(55 - temp, meanlog = 2.35, sdlog = 0.65)
left <- left / max(left)

df <- bind_rows(
  tibble(temp, performance = broad, curve = "Broad optimum"),
  tibble(temp, performance = normal, curve = "Gaussian-like"),
  tibble(temp, performance = left, curve = "Left-skewed"))

df <- df %>%
  mutate(curve = factor(curve,
                        levels = c("Gaussian-like",  "Broad optimum", "Left-skewed"))) %>%
  arrange(curve)


ggplot(df, aes(temp, performance, fill = curve, colour = curve)) +
  annotate("rect",
           xmin = -Inf, xmax = (min(df$temp) + max(df$temp)) / 1/1.65,
           ymin = -Inf, ymax = Inf,
           fill = "#0072B2", alpha = 0.12) +
  annotate("rect",
           xmin = (min(df$temp) + max(df$temp)) / 1/1.65, xmax = Inf,
           ymin = -Inf, ymax = Inf,
           fill = "orange", alpha = 0.12) +
  geom_area(alpha = 0.7, position = "identity") + # alpha = 0.5
  geom_line(linewidth = 0.7) +
  #facet_wrap(~ curve, nrow = 1) +
  scale_fill_manual(values = c(
    "Broad optimum" = "#009E73",
    "Left-skewed" = "#D55E00",
    "Gaussian-like" = "#0072B2")) +
  scale_colour_manual(values = c(
    "Broad optimum" = "#009E73",
    "Left-skewed" = "#D55E00",
    "Gaussian-like" = "#0072B2")) +
  theme_void() +
  theme(legend.position = "none")


ggplot(df, aes(temp, performance, fill = curve, colour = curve)) +
  annotate("rect",
           xmin = -Inf, xmax = (min(df$temp) + max(df$temp)) / 1/1.65,
           ymin = -Inf, ymax = Inf,
           fill = "#0072B2", alpha = 0.12) +
  annotate("rect",
           xmin = (min(df$temp) + max(df$temp)) / 1/1.65, xmax = Inf,
           ymin = -Inf, ymax = Inf,
           fill = "orange", alpha = 0.12) +
  geom_area(alpha = 0.7, position = "identity") + # alpha = 0.5
  geom_line(linewidth = 0.7) +
  facet_wrap(~ curve, nrow = 1) +
  scale_fill_manual(values = c(
    "Broad optimum" = "#009E73",
    "Left-skewed" = "#D55E00",
    "Gaussian-like" = "#0072B2")) +
  scale_colour_manual(values = c(
    "Broad optimum" = "#009E73",
    "Left-skewed" = "#D55E00",
    "Gaussian-like" = "#0072B2")) +
  theme_void() +
  theme(legend.position = "none")


 


####################################################################################
 
