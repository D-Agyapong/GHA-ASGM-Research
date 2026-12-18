
# Install any missing packages, then load them
packages <- c("dplyr", "ggplot2", "scales", "patchwork")

library(dplyr)
library(ggplot2)

# 1. Load dataset 
Pra <- read.csv("path/data.csv)"
)

Ankobra <- read.csv("path/data.csv")

Tano <- read.csv("path/data.csv")


# 2. Define predictor groups
geology_terms <- c(
  "Upper Birimian", "Tarkwaian quartzites", "birimian",
  "Granite and Epidiorites", "Voltaian",
  "Granodiorites", "sandstone", "Coastal sands,dunes.",
  "Granite", "Lower Birimian", "Mixed geologies",
  "Basic intrusive rocks", "Alluvial deposits", "Superficial deposits"
)

soil_terms <- c(
  "clay", "Sandy clay loam", "sandy clay",
  "loam", "loamy sand", "silt loam", "Sandy loam"
)

# Enter the baseline (reference) categories used in each catchment's model.
# Use the category labels you want displayed on the plots.
reference_categories <- list(
  Pra = c("Vegetation", "Sandy loam", "Birimian"),
  Ankobra = c("Vegetation", "Sandy clay loam", "Lower Birimian"),
  Tano = c("Vegetation", "Sandy clay loam", "Birimian")
)


p_levels <- c(
  "p < 0.001", "p < 0.01", "p < 0.05", "p ≥ 0.05"
)

# Prepare coefficients and add rows for the specified reference categories
prepare_effects <- function(df, reference_terms = character(0)) {
  
  df <- df %>%
    mutate(term = trimws(term))
  
  reference_terms <- trimws(reference_terms)
  missing_references <- setdiff(reference_terms, df$term)
  
  # Add reference rows if they are absent from the regression-results CSV
  if (length(missing_references) > 0) {
    reference_rows <- tibble::tibble(
      term = missing_references,
      estimate = 1,
      conf.low = 1,
      conf.high = 1,
      p.value = NA_real_
    )
    
    df <- bind_rows(df, reference_rows)
  }
  
  df %>%
    filter(term != "(Intercept)") %>%
    mutate(
      is_reference = term %in% reference_terms,
      
      # A reference category has OR = 1 and no p-value
      estimate = if_else(is_reference, 1, estimate),
      conf.low = if_else(is_reference, 1, conf.low),
      conf.high = if_else(is_reference, 1, conf.high),
      p.value = if_else(is_reference, NA_real_, p.value)
    ) %>%
    rename(
      Odd_ratio = estimate,
      Odd_ratio_CI_low = conf.low,
      Odd_ratio_CI_high = conf.high
    ) %>%
    mutate(
      group = case_when(
        tolower(term) %in% tolower(geology_terms) ~ "Geology",
        tolower(term) %in% tolower(soil_terms) ~ "Soil texture",
        TRUE ~ "Other"
      ),
      group = factor(
        group,
        levels = c("Geology", "Soil texture", "Other")
      ),
      p_cat = case_when(
        is_reference ~ NA_character_,
        is.na(p.value) ~ NA_character_,
        p.value < 0.001 ~ "p < 0.001",
        p.value < 0.01 ~ "p < 0.01",
        p.value < 0.05 ~ "p < 0.05",
        TRUE ~ "p ≥ 0.05"
      ),
      p_cat = factor(p_cat, levels = p_levels)
    )
}

pra_effects <- prepare_effects(pra_df, reference_categories$Pra)
ankobra_effects <- prepare_effects(ankobra_df, reference_categories$Ankobra)
tano_effects <- prepare_effects(tano_df, reference_categories$Tano)

# Shared x-axis limits for comparison
all_effects <- bind_rows(
  pra_effects, ankobra_effects, tano_effects
)

or_values <- c(
  all_effects$Odd_ratio,
  all_effects$Odd_ratio_CI_low,
  all_effects$Odd_ratio_CI_high
)

if (any(!is.finite(or_values) | or_values <= 0)) {
  stop("Inspect the results: ORs and confidence limits must be finite and positive.")
}

x_limits <- range(c(1, or_values))

# 4. Function to plot one catchment
make_plot <- function(df, catchment_name) {
  
  # Order groups from top to bottom
  term_order <- df %>%
    mutate(
      plot_term = if_else(
        is_reference,
        paste0(term, " * "),
        term
      )
    ) %>%
    distinct(plot_term, group) %>%
    arrange(group, plot_term) %>%
    pull(plot_term)
  
  df <- df %>%
    mutate(
      plot_term = if_else(
        is_reference,
        paste0(term, " * "),
        term
      ),
      plot_term = factor(plot_term, levels = rev(term_order))
    )
  
  ggplot(df, aes(x = Odd_ratio, y = plot_term)) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed",
      colour = "grey50"
    ) +
    geom_errorbar(
      aes(
        xmin = Odd_ratio_CI_low,
        xmax = Odd_ratio_CI_high
      ),
      orientation = "y",
      width = 0.2,
      linewidth = 0.7,
      colour = "grey30"
    ) +
    geom_point(
      aes(colour = p_cat, shape = group),
      size = 5,
      show.legend = TRUE
    ) +
    scale_x_log10(
      name = "Odds ratio (95% CI)",
      limits = x_limits,
      breaks = scales::breaks_log(n = 6)
    ) +
    scale_colour_manual(
      name = "p-value",
      values = c(
        "p < 0.001" = "red",
        "p < 0.01" = "orange",
        "p < 0.05" = "gold",
        "p ≥ 0.05" = "grey70"
      ),
      limits = p_levels,
      drop = FALSE,
      na.value = "black"
    ) +
    scale_shape_manual(
      name = "Group",
      values = c(
        "Geology" = 16,
        "Soil texture" = 15,
        "Other" = 17
      ),
      limits = c("Geology", "Soil texture", "Other"),
      drop = FALSE
    ) +
    labs(title = catchment_name, y = NULL) +
    theme(
      plot.title = element_text(
        face = "bold", hjust = 0.5, size = 15
      ),
      axis.text.y = element_text(size = 16),
      axis.text.x = element_text(size = 16),
      
      # Major gridlines in both directions
      panel.grid.major = element_line(
        colour = "grey85",
        linewidth = 0.4
      ),
      
      # Keep minor gridlines hidden
      panel.grid.minor = element_blank(),
      
      legend.position = "bottom"
    )
}

# 5. Create and display the plots separately
p_pra <- make_plot(pra_effects, "Pra")
p_ankobra <- make_plot(ankobra_effects, "Ankobra")
p_tano <- make_plot(tano_effects, "Tano")

# 1. Apply the same appearance and legends to every plot
## 1. Outline the entire plot, not just the data panel
border_style <- theme(
  plot.background = element_rect(
    fill = "white",
    colour = "black",
    linewidth = 0.8
  ),
  panel.background = element_rect(
    fill = "white", colour = NA
  ),
  panel.border = element_blank(),
  
  panel.grid.major = element_line(
    colour = "grey90", linewidth = 0.3
  ),
  panel.grid.minor = element_blank(),
  
  legend.position = "right",
  legend.direction = "vertical",
  legend.box = "vertical",
  legend.background = element_blank(),
  legend.key = element_rect(
    fill = "white", colour = NA
  ),
  plot.margin = margin(12, 12, 12, 12)
)

p_pra <- p_pra + border_style
p_ankobra <- p_ankobra + border_style
p_tano <- p_tano + border_style

# 2. Retain the legend from Ankobra only.
# This prevents duplicate Group legends.
p_pra <- p_pra + guides(colour = "none", shape = "none")
p_tano <- p_tano + guides(colour = "none", shape = "none")

p_ankobra <- p_ankobra +
  guides(
    colour = guide_legend(
      order = 1,
      ncol = 1,
      override.aes = list(shape = 16)
    ),
    shape = guide_legend(
      order = 2,
      ncol = 1,
      override.aes = list(colour = "black")
    )
  )



# 3. Layout:
# Pra        Ankobra
# Tano       Shared legend
plot_areas <- c(
  patchwork::area(t = 1, l = 1, b = 1, r = 1),
  patchwork::area(t = 1, l = 2, b = 1, r = 2),
  patchwork::area(t = 2, l = 1, b = 2, r = 1),
  patchwork::area(t = 2, l = 2, b = 2, r = 2)
)

p_ankobra <- p_ankobra +
  theme(
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 16),
    legend.key.size = grid::unit(0.8, "cm")
  )


# 1. Extract the shared legend from Ankobra
legend_source <- p_ankobra +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.background = element_blank(),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 16)
  )

plot_grob <- ggplot2::ggplotGrob(legend_source)

# Locate the non-empty legend (compatible with different ggplot2 versions)
legend_indices <- grep("^guide-box", plot_grob$layout$name)

legend_indices <- legend_indices[
  !vapply(
    plot_grob$grobs[legend_indices],
    function(g) inherits(g, "zeroGrob"),
    logical(1)
  )
]

if (length(legend_indices) == 0) {
  stop("No legend found in p_ankobra.")
}

legend_grob <- plot_grob$grobs[[legend_indices[1]]]

# 2. Put the legend in a bordered cell
legend_panel <- patchwork::wrap_elements(
  full = legend_grob
) +
  theme(
    plot.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.8
    ),
    plot.margin = margin(12, 12, 12, 12)
  )

# 3. Hide legends in the three catchment plots
pra_panel <- p_pra + theme(legend.position = "none")
ankobra_panel <- p_ankobra + theme(legend.position = "none")
tano_panel <- p_tano + theme(legend.position = "none")

# Dark axis labels and titles
dark_text <- theme(
  axis.text = element_text(colour = "black", size = 14),
  axis.text.x = element_text(colour = "black", size = 14),
  axis.text.y = element_text(colour = "black", size = 14),
  axis.title = element_text(colour = "black", size = 14),
  plot.title = element_text(colour = "black", face = "bold"),
  plot.tag = element_text(colour = "black", face = "bold")
)

pra_panel <- pra_panel + dark_text
ankobra_panel <- ankobra_panel + dark_text
tano_panel <- tano_panel + dark_text

combined_plot <- patchwork::wrap_plots(
  pra_panel,
  ankobra_panel,
  tano_panel,
  legend_panel,
  ncol = 2,
  guides = "keep"
)

print(combined_plot)


# 3. Save
ggsave(
  "C:/Users/DAGYAPO/OneDrive - UvA/prediction/odds_ratios_three_catchments.png",
  plot = combined_plot,
  width = 30,
  height = 25,
  units = "in",
  dpi = 300,
  bg = "white"
)
