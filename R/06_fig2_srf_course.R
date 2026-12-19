# 06_fig2_srf_course.R — Figure 2: subretinal fluid at every visit after PDT (Sankey diagram, all eyes).
# Descriptive: number and % of the eyes measured at the visit; no model.
#
# Input : data/processed/pdt_long.rds
# Output: results/<mode>/fig2_srf_course.{png,tif}, fig2_srf_course_values.csv

source("R/functions/setup.R", encoding = "UTF-8")
source("R/functions/figures.R", encoding = "UTF-8")
suppressMessages(library(dplyr))

sa <- srf_categories(readRDS(file.path(dir_data, "pdt_long.rds")))
fig <- srf_sankey(sa, width = 0.55, expand_x = c(0.07, 0.07),
                  label = function(n, pct, stratum) ifelse(n < 4, "", ifelse(stratum == "na", n, sprintf("%d (%.0f%%)", n, pct)))) +
  labs(x = sprintf("Time After PDT (N = %d Eyes)", n_distinct(sa$eye_id))) +
  theme(legend.box.margin = margin(t = 2), plot.margin = margin(4, 4, 4, 4, "mm"))
save_figure(fig, "fig2_srf_course", height = 135)

n <- srf_counts(sa)
write_values("fig2_srf_course",
  values("A", paste(n$visit_lab, srf_labels[as.character(n$cat)], sep = ": "), "eyes", n$n),
  with(filter(n, cat != "na"), values("A", paste(visit_lab, srf_labels[as.character(cat)], sep = ": "), "% of measured eyes", pct)))
