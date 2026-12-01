library(ggplot2)
library(dplyr)
library(patchwork)

dir <- "digitizedplots/"

read_curve <- function(file, label) {
  read.csv(paste0(dir, file))[, c("time", "survival")] %>%
    mutate(curve = label)
}

# Keynote-564
k564_os <- bind_rows(
  read_curve("k564_os_placebo.csv", "Placebo"),
  read_curve("k564_os_pembro.csv",  "Pembrolizumab")
)
k564_dfs <- bind_rows(
  read_curve("k564_dfs_placebo.csv", "Placebo"),
  read_curve("k564_dfs_pembro.csv",  "Pembrolizumab")
)

# Litespark-022
ls_os <- bind_rows(
  read_curve("ls022_os_pembro_placebo.csv", "Placebo"),
  read_curve("ls022_os_pembro_bel.csv",     "Pembrolizumab + Bel")
)
ls_dfs <- bind_rows(
  read_curve("ls_dfs_pembro_placebo.csv", "Placebo"),
  read_curve("ls_dfs_pembro_bel.csv",     "Pembrolizumab + Bel")
)

# Strategy colors
strategy_colors <- c(
  "Placebo"             = "#4A7EBB",
  "Pembrolizumab"       = "#E69F00",
  "Pembrolizumab + Bel" = "#780606"
)

plot_curve <- function(data, title, subtitle) {
  ggplot(data, aes(x = time, y = survival, color = curve)) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(values = strategy_colors) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(
      x = "Time (months)",
      y = "Survival Probability (%)",
      title = title,
      subtitle = subtitle,
      color = ""
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 14)
    )
}

p_k_os  <- plot_curve(k564_os,  "Overall Survival",       "Keynote-564")
p_k_dfs <- plot_curve(k564_dfs, "Disease-Free Survival",  "Keynote-564")
p_l_os  <- plot_curve(ls_os,    "Overall Survival",       "Litespark-022")
p_l_dfs <- plot_curve(ls_dfs,   "Disease-Free Survival",  "Litespark-022")

# Separate files: OS and DFS (Keynote-564 left, Litespark-022 right)
os_combined <- (p_k_os + p_l_os) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

dfs_combined <- (p_k_dfs + p_l_dfs) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(paste0(dir, "os_curves.png"),  plot = os_combined,
       width = 12, height = 5, dpi = 300)
ggsave(paste0(dir, "dfs_curves.png"), plot = dfs_combined,
       width = 12, height = 5, dpi = 300)

# Sanity check: endpoints should match the papers
# KN-564 OS ~79% placebo / ~86% pembro at ~74 mo
bind_rows(
  k564_os  %>% mutate(set = "K564 OS"),
  k564_dfs %>% mutate(set = "K564 DFS"),
  ls_os    %>% mutate(set = "LS022 OS"),
  ls_dfs   %>% mutate(set = "LS022 DFS")
) %>%
  group_by(set, curve) %>%
  slice_tail(n = 1) %>%
  select(set, curve, time, survival)
