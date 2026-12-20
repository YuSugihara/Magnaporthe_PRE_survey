#!/usr/bin/env Rscript
# Step 3.1: Rectangular Biopython-midpoint-rooted BUSCO species phylogeny with node rotation,
# pastel clade shading, straight horizontal clade dividers + large italic clade names,
# SH-like support nodes, and a unified lower-left vertical legend + scale bar.

suppressPackageStartupMessages({
  library(optparse)
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(svglite)
})

sanitize_svg_for_affinity <- function(svg_path) {
  raw_txt <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  raw_txt <- gsub("<defs>\\s*<clipPath\\b[\\s\\S]*?</clipPath>\\s*</defs>\\s*", "", raw_txt, perl = TRUE)
  raw_txt <- gsub("\\s*clip-path=['\"][^'\"]*['\"]", "", raw_txt, perl = TRUE)
  raw_txt <- gsub("\\s*textLength=['\"][^'\"]*['\"]", "", raw_txt, perl = TRUE)
  raw_txt <- gsub("\\s*lengthAdjust=['\"][^'\"]*['\"]", "", raw_txt, perl = TRUE)
  m <- gregexpr("<(?:line|polyline|polygon|path|rect|circle)\\b[^>]*>", raw_txt, perl = TRUE)
  tags <- regmatches(raw_txt, m)[[1]]
  if (length(tags) > 0) {
    tags <- vapply(tags, function(tg) {
      if (grepl("\\bfill\\s*[:=]", tg, perl = TRUE)) {
        return(tg)
      }
      if (grepl("style='", tg, fixed = TRUE)) {
        tg <- sub("style='", "style='fill: none; ", tg, fixed = TRUE)
      } else if (grepl('style="', tg, fixed = TRUE)) {
        tg <- sub('style="', 'style="fill: none; ', tg, fixed = TRUE)
      }
      sub("^(<(?:line|polyline|polygon|path|rect|circle)\\b)", "\\1 fill='none'", tg, perl = TRUE)
    }, character(1), USE.NAMES = FALSE)
    regmatches(raw_txt, m) <- list(tags)
  }
  writeLines(strsplit(raw_txt, "\n", fixed = TRUE)[[1]], svg_path)
}

option_list <- list(
  make_option(c("--tree"), type = "character",
              default = "03_species_phylogeny/data/results/3.0_busco_supermatrix_midpoint.tree"),
  make_option(c("--metadata"), type = "character",
              default = "01_genome_annotation/data/inputs/1.0_genome_metadata.tsv"),
  make_option(c("--pre-matrix"), type = "character",
              default = "02_pre_effector_survey/data/results/2.3_pre_matrix_wide.tsv"),
  make_option(c("--output-prefix"), type = "character",
              default = "03_species_phylogeny/data/results/3.1_magnaporthe_pre_phylogeny_rectangular"),
  make_option(c("--width"), type = "double", default = 12.2),
  make_option(c("--height"), type = "double", default = 18.8),
  make_option(c("--dpi"), type = "integer", default = 300)
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(dirname(opt$`output-prefix`), recursive = TRUE, showWarnings = FALSE)

clade_bg_colors <- c(
  "Oryza" = "#A8CF8E",
  "Setaria" = "#EAE78A",
  "Brachiaria 2" = "#C8935E",
  "Triticum" = "#B9A8E8",
  "Lolium" = "#8FD3E8",
  "Eleusine" = "#F7C8A0",
  "Eragrostis" = "#F2E68A",
  "Stenotaphrum" = "#F09A8E",
  "Brachiaria 1" = "#B88856",
  "M. grisea" = "#D2D5DA",
  "M. pennisetigena" = "#95E6CE"
)

pre_colors <- c(
  "Intact" = "#0072B2",
  "Disrupted" = "#D97757",
  "Incomplete (assembly)" = "#D4D8DD",
  "Missing" = "#FFFFFF"
)

meta <- read_tsv(opt$metadata, show_col_types = FALSE) %>%
  mutate(Tree_Tip_ID = paste0(NCBI_Assembly_Accession, "_sordariomycetes_odb12"))
pmat <- read_tsv(opt$`pre-matrix`, show_col_types = FALSE)

# Load midpoint-rooted, DP-node-rotated tree WITHOUT re-ladderizing
tr <- ape::read.tree(opt$tree)
n_tips <- length(tr$tip.label)

tip_df <- meta %>%
  select(label = Tree_Tip_ID, NCBI_Assembly_Accession, Isolate_ID, Clade_Label, Host_Lineage) %>%
  mutate(
    Tip_Font = "plain",
    Display_Label = Isolate_ID
  )

sup_vals <- suppressWarnings(as.numeric(c(rep(NA, n_tips), tr$node.label)))

p_tree_base <- ggtree(tr, layout = "rectangular", ladderize = FALSE, size = 0.50, color = "#222222") %<+%
  (tip_df %>% select(label, Display_Label, Tip_Font, Clade_Label))

p_tree_base$data$support <- sup_vals[p_tree_base$data$node]

tip_coords <- p_tree_base$data %>%
  filter(isTip) %>%
  arrange(y) %>%
  select(node, label, x, y, Display_Label, Tip_Font, Clade_Label) %>%
  left_join(tip_df %>% select(-Display_Label, -Tip_Font, -Clade_Label), by = "label") %>%
  left_join(pmat %>% select(-Isolate_ID, -Host_Lineage, -Clade_Label), by = "NCBI_Assembly_Accession") %>%
  mutate(run_id = cumsum(Clade_Label != lag(Clade_Label, default = "")))

max_x <- max(tip_coords$x)
r_tip_label <- max_x + 0.0012
r_band_end <- max_x + 0.0114

clade_spans <- tip_coords %>%
  group_by(run_id, Clade_Label) %>%
  summarise(
    y_min = min(y),
    y_max = max(y),
    y_mid = (min(y) + max(y)) / 2,
    .groups = "drop"
  ) %>%
  mutate(
    r_bg_start = r_tip_label - 0.0008
  )

bound_y <- sort(unique(c(clade_spans$y_min - 0.5, n_tips + 0.5)))

# Unified lower-left vertical legend coordinates inside empty region (x in 0.0005..0.025, y in 2..35)
leg_x0 <- 0.0008
leg_sw_w <- 0.0028
leg_sw_h <- 2.05
leg_df <- tibble(
  Status = names(pre_colors),
  fill_col = unname(pre_colors),
  y_mid = c(28.6, 25.4, 22.2, 19.0)
)

p_tree <- p_tree_base +
  # Soft pastel clade background bands behind tip branches & tip names (moved to layer 1 below)
  geom_rect(
    data = clade_spans %>% mutate(Clade_Label = factor(Clade_Label, levels = names(clade_bg_colors))),
    aes(xmin = r_bg_start, xmax = r_band_end, ymin = y_min - 0.5, ymax = y_max + 0.5, fill = Clade_Label),
    alpha = 0.45,
    color = NA,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = clade_bg_colors, guide = "none") +
  # SH-like >= 0.95 node markers (white-rimmed black circle)
  geom_nodepoint(
    aes(subset = !isTip & !is.na(support) & support >= 0.95),
    shape = 21, size = 2.05, fill = "#111111", color = "#FFFFFF", stroke = 0.35
  ) +
  geom_tiplab(
    aes(label = Display_Label, fontface = Tip_Font),
    size = 3.25, align = TRUE, linetype = "dotted", linesize = 0.22,
    color = "#111111", offset = 0.0012, hjust = 0
  ) +
  # Unified lower-left vertical legend + branch support key + 0.01 scale bar
  annotate("text", x = leg_x0, y = 32.0, label = "PRE status", hjust = 0, vjust = 0.5,
           size = 5.3, fontface = "bold", color = "#111111") +
  geom_rect(
    data = leg_df,
    aes(xmin = leg_x0, xmax = leg_x0 + leg_sw_w, ymin = y_mid - leg_sw_h / 2, ymax = y_mid + leg_sw_h / 2),
    fill = leg_df$fill_col, color = "#222222", linewidth = 0.45, inherit.aes = FALSE
  ) +
  geom_text(
    data = leg_df,
    aes(x = leg_x0 + leg_sw_w + 0.0012, y = y_mid, label = Status),
    hjust = 0, vjust = 0.5, size = 4.85, color = "#111111", inherit.aes = FALSE
  ) +
  # Branch support key directly beneath status swatches (SH-like local support >= 0.95)
  geom_point(
    data = tibble(x = leg_x0 + leg_sw_w / 2, y = 14.3),
    aes(x = x, y = y),
    shape = 21, size = 2.9, fill = "#111111", color = "#FFFFFF", stroke = 0.40, inherit.aes = FALSE
  ) +
  annotate("text", x = leg_x0 + leg_sw_w + 0.0012, y = 14.3,
           label = "Branch support \u2265 0.95", hjust = 0, vjust = 0.5,
           size = 4.75, color = "#111111") +
  # 0.01 branch-length scale bar directly below legend
  annotate("segment", x = leg_x0, xend = leg_x0 + 0.01, y = 7.6, yend = 7.6, linewidth = 0.70, color = "#111111") +
  annotate("segment", x = leg_x0, xend = leg_x0, y = 6.9, yend = 8.3, linewidth = 0.60, color = "#111111") +
  annotate("segment", x = leg_x0 + 0.01, xend = leg_x0 + 0.01, y = 6.9, yend = 8.3, linewidth = 0.60, color = "#111111") +
  annotate("text", x = leg_x0 + 0.005, y = 9.9, label = "0.01", hjust = 0.5, vjust = 0.5,
           size = 5.0, color = "#111111") +
  scale_x_continuous(limits = c(0, r_band_end + 0.0005), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.4, n_tips + 4.8), expand = c(0, 0)) +
  theme(
    plot.margin = margin(t = 12, r = 0, b = 4, l = 8),
    panel.background = element_rect(fill = "#FFFFFF", color = NA)
  )

# Put pastel background rect behind tree branches/labels (specifically layer 1)
nl_t <- length(p_tree$layers)
rect_idx_t <- which(sapply(p_tree$layers, function(l) inherits(l$geom, "GeomRect")))[1]
if (!is.na(rect_idx_t) && rect_idx_t > 1) {
  p_tree$layers <- p_tree$layers[c(rect_idx_t, setdiff(seq_len(nl_t), rect_idx_t))]
}

pre_cols <- paste0("PRE", 1:7)
pre_long <- tip_coords %>%
  select(y, Isolate_ID, all_of(pre_cols)) %>%
  pivot_longer(cols = all_of(pre_cols), names_to = "PRE", values_to = "Status") %>%
  mutate(
    x_pos = match(PRE, pre_cols),
    Status = factor(Status, levels = names(pre_colors))
  )

# Heatmap with extended horizontal clade divider lines and italic clade labels
div_x_end <- 12.6
clade_lbl_x <- 7.72

p_mat <- ggplot() +
  geom_tile(
    data = pre_long,
    aes(x = x_pos, y = y, fill = Status),
    width = 0.96, height = 0.96, color = "#D6DAE0", linewidth = 0.18
  ) +
  scale_fill_manual(values = pre_colors, breaks = names(pre_colors), guide = "none") +
  # Bold outer heatmap frame
  annotate("rect", xmin = 0.52, xmax = 7.48, ymin = 0.5, ymax = n_tips + 0.5,
           fill = NA, color = "#111111", linewidth = 0.65) +
  # Straight horizontal divider lines across heatmap AND extended straight out to the right
  geom_segment(
    data = tibble(y = bound_y),
    aes(x = 0.52, xend = 7.48, y = y, yend = y),
    color = "#111111", linewidth = 0.55
  ) +
  geom_segment(
    data = tibble(y = bound_y),
    aes(x = 7.48, xend = div_x_end, y = y, yend = y),
    color = "#222222", linewidth = 0.42
  ) +
  # Italicized clade and outgroup labels (compact size for single-tip Eragrostis band)
  geom_text(
    data = clade_spans %>% mutate(lbl_size = ifelse(Clade_Label == "Eragrostis", 3.65, 4.95)),
    aes(x = clade_lbl_x, y = y_mid, label = Clade_Label, size = lbl_size),
    hjust = 0, vjust = 0.5, fontface = "italic", color = "#111111"
  ) +
  scale_size_identity() +
  # Top column headers: "PRE effectors" + "1..7" + "Lineage"
  annotate("text", x = 4.0, y = n_tips + 3.4, label = "PRE effectors",
           size = 5.0, fontface = "bold", color = "#111111") +
  annotate("text", x = 1:7, y = rep(n_tips + 1.55, 7), label = as.character(1:7),
           size = 4.6, fontface = "bold", color = "#111111") +
  annotate("text", x = clade_lbl_x, y = n_tips + 3.4, label = "Lineage",
           hjust = 0, size = 5.0, fontface = "bold", color = "#111111") +
  scale_x_continuous(limits = c(0.45, div_x_end + 0.15), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.4, n_tips + 4.8), expand = c(0, 0)) +
  theme_void() +
  theme(
    plot.margin = margin(t = 12, r = 10, b = 4, l = 2)
  )

final_plot <- (p_tree | p_mat) +
  plot_layout(widths = c(1.0, 0.85))

out_png <- paste0(opt$`output-prefix`, ".png")
out_pdf <- paste0(opt$`output-prefix`, ".pdf")
out_svg <- paste0(opt$`output-prefix`, ".svg")

ggsave(out_png, final_plot, width = opt$width, height = opt$height, dpi = opt$dpi, bg = "#FFFFFF")
ggsave(out_pdf, final_plot, width = opt$width, height = opt$height, bg = "#FFFFFF", device = cairo_pdf)
svglite::svglite(out_svg, width = opt$width, height = opt$height, bg = "white")
print(final_plot)
dev.off()
sanitize_svg_for_affinity(out_svg)

cat("Saved rectangular phylogeny:", out_png, "\n")
