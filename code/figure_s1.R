# Observed values, with equal weight per mouse at each visit.
trajectory <- bw |>
  pivot_longer(matches("^bw_[0-9]+$"), names_to = "day", values_to = "weight") |>
  group_by(mID) |>
  mutate(change = 100 * (weight / weight[day == "bw_0"] - 1),
         day = as.integer(sub("bw_", "", day))) |>
  ungroup() |>
  filter(!is.na(change))
visits <- m |>
  pivot_longer(matches("^(pellets|fecal_moist)_(14|30)dpi$"),
               names_to = c(".value", "day"), names_pattern = "(.*)_(14|30)dpi") |>
  mutate(day = paste(day, "dpi"), Sex = recode_factor(Sex, F = "Female", M = "Male"))
style <- list(theme_classic(base_size = 10),
              theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                    legend.position = "none", plot.margin = margin(8, 8, 8, 10)),
              scale_colour_manual(values = TX_COL))
a <- ggplot(trajectory, aes(day, change, colour = Tx)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  stat_summary(fun = mean, geom = "line", linewidth = .65, show.legend = FALSE) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = .7, show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", size = 1.6) +
  facet_wrap(~ GT) + scale_x_continuous(breaks = c(0, 6, 14, 22, 30)) +
  labs(x = "Days after injection", y = "Weight change (%)") + style
observations <- function(field, label, by_sex = FALSE) {
  z <- filter(visits, !is.na(.data[[field]]))
  z$group <- if (by_sex) z$Sex else interaction(z$GT, z$Tx, sep = "\n", lex.order = TRUE)
  ggplot(z, aes(group, .data[[field]])) +
    geom_quasirandom(aes(colour = Tx, shape = Sex, group = group), width = .29,
                     size = 1.7, alpha = .85) +
    stat_summary(fun = mean, geom = "point", shape = 95, size = 6) +
    facet_wrap(~ day) + labs(x = NULL, y = label) + style +
    theme(axis.text.x = element_text(size = 7.5))
}
s1 <- plot_grid(
  a + treatment_legend(c(0.98, 0.03), size = 8),
  observations("pellets", "Pellets per 60 min"),
  observations("fecal_moist", "Water content (%)"),
  observations("fecal_moist", "Water content (%)", by_sex = TRUE) +
    treatment_legend(size = 8),
  ncol = 2, labels = LETTERS[1:4], label_size = 12
)
ggsave("results/figure_s1.pdf", s1, width = 7.2, height = 5.6, device = cairo_pdf)
ggsave("results/figure_s1.png", s1, width = 7.2, height = 5.6, dpi = 400, bg = "white")
