# Figure S6: Full 16 representative TE family models x 27 assemblies x 4 structure classes
# (1,728 cells) freshly plotted from Figure4/fig4E_matrix.tsv and fig4E_consistency.tsv

source("A:/Populus_TE/论文撰写_20261119/补充材料_交付包/04_绘图与制表脚本/common_theme.R")

cat("=== Generating Figure S6 ===\n")

mat4e  <- read_tsv(file.path(DATA_DIR, "Figure4/fig4E_matrix.tsv"), show_col_types = FALSE)
cons4e <- read_tsv(file.path(DATA_DIR, "Figure4/fig4E_consistency.tsv"), show_col_types = FALSE)
uord4  <- read_tsv(file.path(DATA_DIR, "Figure4/unit_order.tsv"), show_col_types = FALSE) %>%
  arrange(top_to_bottom)

# Canonical display order of the 16 representative models (grouped by TE superfamily)
grp_ord <- c("Gypsy", "Copia", "Other LTR", "Helitron", "TIR", "LINE", "SINE", "Unclassified")
mod_info <- mat4e %>%
  distinct(model_id, display_name, display_group) %>%
  mutate(grp_rank = match(display_group, grp_ord)) %>%
  left_join(read_tsv(file.path(DATA_DIR, "Figure4/fig4B_scatter.tsv"), show_col_types = FALSE) %>%
              select(model_id, tot_bp = support_bp), by = "model_id") %>%
  arrange(grp_rank, desc(tot_bp))

mode_levels <- c("SEB", "PE", "MES", "TWL")
row_grid <- expand_grid(model_id = mod_info$model_id, mode = mode_levels) %>%
  left_join(mod_info, by = "model_id") %>%
  mutate(
    row_id = paste0(display_name, " | ", mode),
    y_idx  = rev(row_number())
  )

mat_plot <- mat4e %>%
  mutate(
    mode = recode(structure_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    unit_id = factor(unit_id, levels = uord4$unit_id),
    x_idx   = as.integer(unit_id),
    log2_cap = pmax(-4, pmin(4, log2_ratio)),
    is_zero  = (evaluable == 1) & !is.na(obs_share_raw) & (obs_share_raw == 0),
    is_out   = (evaluable == 1) & (outside %in% c("above", "below"))
  ) %>%
  left_join(row_grid %>% select(model_id, mode, y_idx, row_id), by = c("model_id", "mode"))

cons_plot <- cons4e %>%
  mutate(
    mode = recode(structure_class,
      "single_element_boundary" = "SEB",
      "partial_element"         = "PE",
      "multi_element_segment"   = "MES",
      "te_within_larger_event"  = "TWL"
    ),
    lbl = case_when(
      direction == "above" ~ sprintf("\u2191 %d/%d", n_same_side, n_eval_units),
      direction == "below" ~ sprintf("\u2193 %d/%d", n_same_side, n_eval_units),
      TRUE ~ "\u2014"
    )
  ) %>%
  left_join(row_grid %>% select(model_id, mode, y_idx), by = c("model_id", "mode"))

# Superfamily left sidebar coordinates (4 rows per model)
mod_blocks <- row_grid %>%
  group_by(model_id, display_name, display_group) %>%
  summarise(ymin = min(y_idx) - 0.45, ymax = max(y_idx) + 0.45, ymid = mean(y_idx), .groups = "drop")

sep_lines <- mod_blocks$ymin[-nrow(mod_blocks)] - 0.05

x_codes <- unname(UNIT_TO_CODE[uord4$unit_id])
ref_x <- which(uord4$unit_id == "HR9_Plas_H1")

pS6 <- ggplot(mat_plot, aes(x = x_idx, y = y_idx)) +
  # Evaluable tiles
  geom_tile(data = filter(mat_plot, evaluable == 1), aes(fill = log2_cap), colour = "white", linewidth = 0.16) +
  # Reference column (not evaluable)
  geom_tile(data = filter(mat_plot, evaluable == 0), fill = "#D9D9D9", colour = "white", linewidth = 0.16) +
  geom_text(data = filter(mat_plot, evaluable == 0), label = "\u2014", size = PT_L4, colour = "#555555") +
  # Zero observed open circle
  geom_point(data = filter(mat_plot, is_zero), shape = 1, size = 0.85, stroke = 0.35, colour = "#333333") +
  # Outside 95% null filled dot (top-right corner of cell)
  geom_point(data = filter(mat_plot, is_out), aes(x = x_idx + 0.28, y = y_idx + 0.25),
             shape = 16, size = 0.65, colour = "#111111") +
  # Left superfamily color strip
  geom_rect(data = mod_blocks,
            aes(xmin = -5.7, xmax = -5.25, ymin = ymin, ymax = ymax, fill = NULL),
            fill = unname(PAL_TE[mod_blocks$display_group]), inherit.aes = FALSE) +
  # Model name labels (left of mode labels)
  geom_text(data = mod_blocks, aes(x = -5.0, y = ymid, label = display_name),
            hjust = 0, size = PT_L4, fontface = "bold", colour = COL_INK, inherit.aes = FALSE) +
  # Mode labels (SEB/PE/MES/TWL)
  geom_text(data = row_grid, aes(x = 0.30, y = y_idx, label = mode),
            hjust = 1, size = PT_L4, colour = "#444444", inherit.aes = FALSE) +
  # Right concordant summary column
  geom_text(data = cons_plot, aes(x = 27.8, y = y_idx, label = lbl),
            hjust = 0, size = PT_L4, colour = COL_INK, inherit.aes = FALSE) +
  annotate("text", x = 27.8, y = 65.4, label = "Concordant", hjust = 0, size = PT_L4, fontface = "bold", colour = COL_INK) +
  geom_hline(yintercept = sep_lines, colour = "#999999", linewidth = 0.22) +
  scale_fill_gradientn(
    colours = c("#1F5FA0", "#7EB2DC", "#F7F7F7", "#E88972", "#B2182B"),
    limits = c(-4, 4), breaks = c(-4, -2, 0, 2, 4),
    labels = c("<=-4", "-2", "0", "+2", ">=+4"),
    na.value = "#EEF0F3",
    name = expression(log[2]*"(O/E), capped at "*symbol("\261")*"4")
  ) +
  scale_x_continuous(
    breaks = seq_along(x_codes), labels = x_codes,
    limits = c(-5.9, 30.8), expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(0.3, 66.2), expand = c(0, 0)) +
  labs(
    title = "Per-assembly structural preference matrix for 16 representative TE family models across 26 query assemblies",
    subtitle = "1,728 cells (16 models x 27 units x 4 modes); black dot = outside assembly 95% null; open circle = zero observed in fixed sample; grey dash = PlasH1 ref (not evaluable)",
    x = NULL, y = NULL
  ) +
  theme_pub(base_size = 6.8) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = FONT_L4_DENSE),
    legend.position = "bottom",
    legend.key.width = unit(28, "mm"),
    legend.key.height = unit(2.8, "mm"),
    plot.title = element_text(size = FONT_L2_TITLE),
    plot.subtitle = element_text(size = FONT_L4_DENSE)
  )

save_supp_fig(pS6, "FigureS6", width_mm = 210, height_mm = 282)
