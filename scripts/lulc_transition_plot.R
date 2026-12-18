# Load required packages

library(ggplot2)
library(readr)   
library(dplyr)
library(tidyr)
library(corrplot)
library(ggalluvial)
library(forcats)
library(patchwork)

lulc <- read_delim("path/data.csv", delim = ";", show_col_types = FALSE)
str(lulc)

transition <- read_delim("path/data.csv", delim = ";", show_col_types = FALSE)
str(transition)


transition_long <- transition |>
  rename(
    Catchment  = Catchment       
  ) |>
  mutate(
    Period     = trimws(Period),
    start_year = as.numeric(sub("-.*", "", Period)),   
    end_year   = as.numeric(sub(".*-", "", Period)),   
    Area_sqkm  = Area
  )

compute_change_signed <- function(transition_long, catchment_name,
                                  from_year = 2020, to_year = 2024) {
  
  df <- transition_long |>
    dplyr::filter(
      Catchment == catchment_name,
      From_Class != To_Class,
      start_year == from_year,
      end_year == to_year
    )
  
  # Gross gains into each class
  gains <- df |>
    dplyr::group_by(Class = To_Class, Source = From_Class) |>
    dplyr::summarise(
      change_sqkm = sum(Area_sqkm),
      .groups = "drop"
    )
  
  # Gross losses from each class
  losses <- df |>
    dplyr::group_by(Class = From_Class, Source = To_Class) |>
    dplyr::summarise(
      change_sqkm = -sum(Area_sqkm),
      .groups = "drop"
    )
  
  dplyr::bind_rows(gains, losses) |>
    dplyr::group_by(Class) |>
    dplyr::mutate(net_sqkm = sum(change_sqkm)) |>
    dplyr::ungroup()
}

plot_panel_b_box <- function(transition_long, catchment_name,
                             from_year = 2020, to_year = 2024) {
  
  change <- compute_change_signed(
    transition_long = transition_long,
    catchment_name = catchment_name,
    from_year = from_year,
    to_year = to_year
  )
  
  # Controls the bottom-to-top class order in the plot
  class_levels <- c("ASGM", "Built-up", "Vegetation", "Waterbody")
  
  cols_b <- c(
    Vegetation = "lightgreen",   
    Waterbody = "#1F78c8",          
    "Built-up"  = "grey",        
    ASGM     = "red" 
  )
  
  # Transition bars
  change_plot <- change |>
    dplyr::mutate(
      Class = factor(Class, levels = class_levels),
      Source = factor(Source, levels = class_levels)
    )
  
  # One net-change value and box per land-cover class
  net_df <- change_plot |>
    dplyr::distinct(Class, net_sqkm) |>
    dplyr::mutate(
      y = as.numeric(Class),
      xmin = pmin(0, net_sqkm),
      xmax = pmax(0, net_sqkm),
      ymin = y - 0.35,
      ymax = y + 0.35
    )
  
  ggplot2::ggplot(
    change_plot,
    ggplot2::aes(x = change_sqkm, y = Class, fill = Source)
  ) +
    
    # Gross transition gains (right) and losses (left)
    ggplot2::geom_col(
      width = 0.90,
      colour = "black",
      linewidth = 0.25
    ) +
    
    # Zero-change reference line
    ggplot2::geom_vline(
      xintercept = 0,
      colour = "black",
      linewidth = 0.8
    ) +
    
    # Net-change box: from zero to the net-change value
    # Net-change box
    ggplot2::geom_rect(
      data = net_df,
      inherit.aes = FALSE,
      ggplot2::aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        colour = "Net change"
      ),
      fill = NA,
      linewidth = 1.1
    ) +
    
    # Net-change point
    ggplot2::geom_point(
      data = net_df,
      inherit.aes = FALSE,
      ggplot2::aes(
        x = net_sqkm,
        y = Class,
        colour = "Net change"
      ),
      size = 3.5
    ) +
    
    ggplot2::scale_fill_manual(
      values = cols_b,
      drop = FALSE
    ) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = c("Net change" = "black")
    ) +
    ggplot2::labs(
      x = "Land-cover change (sq km)",
      y = "Land-cover class",
      fill = "Class"
    ) +
    
    ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 15),
      axis.title = ggplot2::element_text(size = 15),
      axis.text = ggplot2::element_text(size = 15),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold",
        size = 15
      )
    )
}



p_b_pra <- plot_panel_b_box(transition_long, "Pra", from_year = 2020, to_year = 2024)
p_b_pra
p_b_Ankobra <- plot_panel_b_box(transition_long, "Ankobra", from_year = 2020, to_year = 2024)
p_b_Ankobra
p_b_tano <- plot_panel_b_box(transition_long, "Tano", from_year = 2020, to_year = 2024)
p_b_tano


p_pra <- plot_panel_b_box(
  transition_long, "Pra",
  from_year = 2020, to_year = 2024
) +
  labs(title = "Pra")

p_ankobra <- plot_panel_b_box(
  transition_long, "Ankobra",
  from_year = 2020, to_year = 2024
) +
  labs(title = "Ankobra")

p_tano <- plot_panel_b_box(
  transition_long, "Tano",
  from_year = 2020, to_year = 2024
) +
  labs(title = "Tano")

# Force common legend types into a single vertical column.
vertical_guides <- guides(
  fill = guide_legend(ncol = 1, direction = "vertical"),
  colour = guide_legend(ncol = 1, direction = "vertical"),
  linetype = guide_legend(ncol = 1, direction = "vertical"),
  shape = guide_legend(ncol = 1, direction = "vertical")
)

p_pra <- p_pra + vertical_guides
p_ankobra <- p_ankobra + vertical_guides
p_tano <- p_tano + vertical_guides

# Plots layout and legend position
layout_design <- "
AB
CD
"

p_combined <- (
  p_pra + p_ankobra + p_tano + patchwork::guide_area() +
    patchwork::plot_layout(
      design = layout_design,
      widths = c(1, 1),
      heights = c(1, 1),
      guides = "collect"
    )
) &
  ggplot2::theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    plot.tag = ggplot2::element_text(face = "bold", size = 16),
    plot.margin = ggplot2::margin(
      t = 15, r = 20, b = 15, l = 20, unit = "pt"
    )
  )

print(p_combined)


# 2. Keep only ASGM and compute factorial increase (2020 = 1) 
asgm_factor <- lulc %>%
  filter(Class == "ASGM") %>%
  mutate(Year = as.integer(Year)) %>%
  group_by(Catchment) %>%
  mutate(
    baseline_2020 = Area_sq_km[Year == 2020][1],           
    factor_ASGM   = Area_sq_km / baseline_2020             
  ) %>%
  ungroup()

print(asgm_factor)

# 3. Line plot: factorial increase in ASGM over time 
p_factor_asgm <- ggplot(
  asgm_factor,
  aes(
    x     = Year,
    y     = factor_ASGM,
    color = Catchment,
    group = Catchment
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  scale_x_continuous(breaks = sort(unique(asgm_factor$Year))) +
  scale_y_continuous(limits = c(1, NA)) +
  scale_color_manual(
    values = c(
      "Ankobra" = "#F8766D",  
      "Pra"     = "#00BA38",  
      "Tano"    = "#619CFF"   
    )
  ) +
  labs(
    x     = "Year",
    y     = "Factorial increase in ASGM",
    color = "Catchment"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right"
  )

print(p_factor_asgm)

# 2. Write table to CSV -----------------------------------------------------
write_csv(asgm_factor, "ASGM_factorial_increase_table.csv")
