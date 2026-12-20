#!/usr/bin/env Rscript
# Step 3.2: Circular Biopython-midpoint-rooted BUSCO species phylogeny with node rotation,
# pastel clade shading, outer italicized clade labels, outer-to-inner PRE1-PRE7 rings,
# and a unified bottom-left vertical legend + scale bar.

suppressPackageStartupMessages({
  library(optparse)
  library(ape)
  library(ggtree)
  library(ggnewscale)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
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
              default = "03_species_phylogeny/data/results/3.2_magnaporthe_pre_phylogeny_circular"),
  make_option(c("--width"), type = "double", default = 12.4),
  make_option(c("--height"), type = "double", default = 12.2),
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
  select(label = Tree_Tip_ID, NCBI_Assembly_Accession, Isolate_ID, Clade_Label) %>%
  mutate(
    Tip_Font = "plain",
    Display_Label = Isolate_ID
  )

sup_vals <- suppressWarnings(as.numeric(c(rep(NA, n_tips), tr$node.label)))

y_min_lim <- -4.5
y_max_lim <- n_tips + 0.5
rot_deg <- 165

p_base <- ggtree(
  tr,
  layout = "fan",
  open.angle = 18,
  ladderize = FALSE,
  size = 0.44,
  color = "#222222"
) %<+% (tip_df %>% select(label, Display_Label, Tip_Font, Clade_Label))

p_base$data$support <- sup_vals[p_base$data$node]

tip_coords <- p_base$data %>%
  filter(isTip) %>%
  arrange(y) %>%
  select(node, label, x, y, Display_Label, Tip_Font, Clade_Label) %>%
  left_join(tip_df %>% select(label, NCBI_Assembly_Accession, Isolate_ID), by = "label") %>%
  left_join(pmat %>% select(-Isolate_ID, -Host_Lineage, -Clade_Label), by = "NCBI_Assembly_Accession") %>%
  mutate(run_id = cumsum(Clade_Label != lag(Clade_Label, default = "")))

max_x <- max(tip_coords$x)
r_tip_label <- max_x + 0.0050
r_ring_inner <- max_x + 0.0340
ring_w <- 0.0046
r_ring_outer <- r_ring_inner + 7 * ring_w
r_outer_lim <- r_ring_outer + 0.044
r_min_lim <- -0.012

clade_spans <- tip_coords %>%
  group_by(run_id, Clade_Label) %>%
  summarise(
    y_min = min(y),
    y_max = max(y),
    y_mid = (min(y) + max(y)) / 2,
    n_members = n(),
    tips = list(node),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    mrca_node = if (n_members > 1) ape::getMRCA(tr, tip_coords$label[tip_coords$node %in% tips]) else tips[[1]],
    mrca_x = p_base$data$x[p_base$data$node == mrca_node][1],
    r_bg_start = case_when(
      Clade_Label %in% c("M. grisea", "M. pennisetigena") ~ max(0.024, mrca_x - 0.003),
      n_members == 1 ~ 0.025,
      TRUE ~ max(0.015, mrca_x - 0.003)
    )
  ) %>%
  ungroup()

y_to_cart_deg <- function(y_val) {
  (rot_deg + 360 * (y_val - y_min_lim) / (y_max_lim - y_min_lim)) %% 360
}

radial_text_geom <- function(y_val) {
  cart <- y_to_cart_deg(y_val)
  cart_signed <- ifelse(cart > 180, cart - 360, cart)
  is_right <- (cart_signed >= -90 & cart_signed <= 90)
  tibble(
    cart_signed = cart_signed,
    text_angle = ifelse(is_right, cart_signed, ifelse(cart_signed > 90, cart_signed - 180, cart_signed + 180)),
    text_hjust = ifelse(is_right, 0, 1)
  )
}

# Natural PRE1 (outermost/left at 9 o'clock) -> PRE7 (innermost/right at 9 o'clock) ordering
pre_cols <- paste0("PRE", 1:7)
pre_long <- tip_coords %>%
  select(y, Isolate_ID, all_of(pre_cols)) %>%
  pivot_longer(cols = all_of(pre_cols), names_to = "PRE", values_to = "Status") %>%
  mutate(
    pre_idx = match(PRE, pre_cols),
    x_pos = r_ring_outer - (pre_idx - 0.5) * ring_w,
    Status = factor(Status, levels = names(pre_colors))
  )

extended_div_clades <- c("M. pennisetigena", "M. grisea", "Brachiaria 1", "Stenotaphrum", "Eragrostis")
bound_y <- sort(unique(c(clade_spans$y_min - 0.5, n_tips + 0.5)))
divider_df <- tibble(
  y = bound_y,
  r_start = sapply(bound_y, function(yb) {
    if (yb <= 0.6 || yb >= n_tips + 0.4) return(r_ring_inner)
    c1 <- clade_spans %>% filter(abs((y_max + 0.5) - yb) < 0.01)
    c2 <- clade_spans %>% filter(abs((y_min - 0.5) - yb) < 0.01)
    min(c(c1$r_bg_start, c2$r_bg_start, r_ring_inner))
  }),
  r_end = sapply(bound_y, function(yb) {
    c1 <- clade_spans %>% filter(abs((y_max + 0.5) - yb) < 0.01)
    c2 <- clade_spans %>% filter(abs((y_min - 0.5) - yb) < 0.01)
    adj <- c(c1$Clade_Label, c2$Clade_Label)
    if (any(adj %in% extended_div_clades)) r_ring_outer + 0.029 else r_ring_outer + 0.015
  })
)

# Outer italicized clade labels across all 11 clades
narrow_radial_clades <- c("M. pennisetigena", "M. grisea", "Brachiaria 1", "Stenotaphrum", "Eragrostis", "Brachiaria 2", "Setaria")
clade_lbl_geom <- radial_text_geom(clade_spans$y_mid)
clade_lbl_df <- clade_spans %>%
  mutate(
    cart_signed = clade_lbl_geom$cart_signed,
    is_radial = Clade_Label %in% narrow_radial_clades,
    r_label = case_when(
      is_radial ~ r_ring_outer + 0.0055,
      TRUE ~ r_ring_outer + 0.0075
    ),
    lbl_angle = ifelse(is_radial, clade_lbl_geom$text_angle, 0),
    lbl_hjust = case_when(
      is_radial ~ clade_lbl_geom$text_hjust,
      cart_signed > -65 & cart_signed < 65 ~ 0,
      cart_signed > 115 | cart_signed < -115 ~ 1,
      TRUE ~ 0.5
    ),
    lbl_vjust = case_when(
      is_radial ~ 0.5,
      cart_signed >= 65 & cart_signed <= 115 ~ 0,
      cart_signed <= -65 & cart_signed >= -115 ~ 1,
      TRUE ~ 0.5
    )
  )

pre_hdr_df <- tibble(
  x = r_ring_outer - (seq_len(7) - 0.5) * ring_w,
  y = -0.5,
  lbl = as.character(1:7)
)

tip_geom <- radial_text_geom(tip_coords$y)
tip_lbl_df <- tip_coords %>%
  mutate(
    lbl_angle = tip_geom$text_angle,
    lbl_hjust = tip_geom$text_hjust
  )

p_circ <- p_base +
  geom_rect(
    data = clade_spans %>% mutate(Clade_Label = factor(Clade_Label, levels = names(clade_bg_colors))),
    aes(xmin = r_bg_start, xmax = r_ring_inner - 0.0005, ymin = y_min - 0.5, ymax = y_max + 0.5, fill = Clade_Label),
    alpha = 0.56,
    color = NA,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = clade_bg_colors, guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_segment(
    data = tip_lbl_df,
    aes(x = x, xend = r_tip_label - 0.0008, y = y, yend = y),
    linetype = "dotted",
    linewidth = 0.20,
    color = "#666666",
    inherit.aes = FALSE
  ) +
  # SH-like >= 0.95 node points (white-rimmed black circle)
  geom_nodepoint(
    aes(subset = !isTip & !is.na(support) & support >= 0.95),
    shape = 21, size = 1.45, fill = "#111111", color = "#FFFFFF", stroke = 0.25
  ) +
  geom_text(
    data = tip_lbl_df,
    aes(x = r_tip_label, y = y, label = Display_Label, fontface = Tip_Font, angle = lbl_angle, hjust = lbl_hjust),
    size = 2.50,
    color = "#111111",
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = divider_df,
    aes(x = r_start, xend = r_end, y = y, yend = y),
    linewidth = 0.42,
    color = "#222222",
    inherit.aes = FALSE
  ) +
  geom_tile(
    data = pre_long,
    aes(x = x_pos, y = y, fill = Status),
    width = ring_w,
    height = 1.0,
    color = "#D6DAE0",
    linewidth = 0.16,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = pre_colors, breaks = names(pre_colors), guide = "none") +
  geom_segment(
    data = tibble(x = c(r_ring_inner, r_ring_outer), xend = c(r_ring_inner, r_ring_outer), y = 0.5, yend = n_tips + 0.5),
    aes(x = x, xend = xend, y = y, yend = yend),
    linewidth = 0.40, color = "#222222", inherit.aes = FALSE
  ) +
  geom_text(
    data = pre_hdr_df,
    aes(x = x, y = y, label = lbl),
    angle = 0,
    size = 3.6,
    fontface = "bold",
    color = "#111111",
    vjust = 0.5,
    inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x = (r_ring_inner + r_ring_outer) / 2,
    y = -2.35,
    label = "PRE",
    size = 4.9,
    fontface = "bold",
    color = "#111111"
  ) +
  # Uniform unboxed italicized clade labels for all 11 lineages
  geom_text(
    data = clade_lbl_df,
    aes(x = r_label, y = y_mid, label = Clade_Label, angle = lbl_angle, hjust = lbl_hjust, vjust = lbl_vjust),
    size = 5.05,
    fontface = "italic",
    color = "#111111",
    inherit.aes = FALSE
  ) +
  scale_y_continuous(limits = c(y_min_lim, y_max_lim), expand = c(0, 0)) +
  xlim(r_min_lim, r_outer_lim) +
  theme(
    aspect.ratio = 1,
    plot.margin = margin(t = 2, r = 2, b = 2, l = 2),
    panel.background = element_rect(fill = "#FFFFFF", color = NA)
  )

p_circ <- rotate_tree(p_circ, rot_deg)

# Move pastel background geom_rect behind tree branches
n_layers <- length(p_circ$layers)
rect_idx <- which(sapply(p_circ$layers, function(l) inherits(l$geom, "GeomRect")))[1]
if (!is.na(rect_idx) && rect_idx > 1) {
  p_circ$layers <- p_circ$layers[c(rect_idx, setdiff(seq_len(n_layers), rect_idx))]
}

# Bottom-left inset panel (PRE status + branch support key + 0.01 scale bar)
gb <- ggplot_build(p_circ)
r_range <- gb$layout$panel_params[[1]]$r.range
inset_w <- 0.34  # fraction of square p_circ panel width
inset_h <- 0.30
# CoordPolar maps diff(r_range) onto donut width 0.40 of panel width, so 0.01 radial units is:
bar_npc_in_panel <- 0.40 * (0.01 / diff(r_range))
bar_x_in_inset <- bar_npc_in_panel / inset_w

leg_df <- tibble(
  Status = names(pre_colors),
  fill_col = unname(pre_colors),
  y = c(0.73, 0.60, 0.47, 0.34)
)

p_leg <- ggplot() +
  annotate("text", x = 0.02, y = 0.87, label = "PRE status", hjust = 0, vjust = 0.5,
           size = 5.5, fontface = "bold", color = "#111111") +
  geom_rect(
    data = leg_df,
    aes(xmin = 0.02, xmax = 0.115, ymin = y - 0.045, ymax = y + 0.045),
    fill = leg_df$fill_col, color = "#222222", linewidth = 0.45
  ) +
  geom_text(
    data = leg_df,
    aes(x = 0.145, y = y, label = Status),
    hjust = 0, vjust = 0.5, size = 5.05, color = "#111111"
  ) +
  geom_point(
    data = tibble(x = 0.0675, y = 0.195),
    aes(x = x, y = y),
    shape = 21, size = 3.0, fill = "#111111", color = "#FFFFFF", stroke = 0.35
  ) +
  annotate("text", x = 0.145, y = 0.195, label = "Branch support \u2265 0.95",
           hjust = 0, vjust = 0.5, size = 4.9, color = "#111111") +
  annotate("segment", x = 0.02, xend = 0.02 + bar_x_in_inset, y = 0.048, yend = 0.048,
           linewidth = 0.70, color = "#111111") +
  annotate("segment", x = 0.02, xend = 0.02, y = 0.024, yend = 0.072,
           linewidth = 0.60, color = "#111111") +
  annotate("segment", x = 0.02 + bar_x_in_inset, xend = 0.02 + bar_x_in_inset, y = 0.024, yend = 0.072,
           linewidth = 0.60, color = "#111111") +
  annotate("text", x = 0.02 + bar_x_in_inset / 2, y = 0.105, label = "0.01",
           hjust = 0.5, vjust = 0.5, size = 5.1, color = "#111111") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void() +
  theme(plot.background = element_rect(fill = "transparent", color = NA))

final_circ <- p_circ +
  inset_element(
    p_leg,
    left = 0.012,
    bottom = 0.012,
    right = 0.012 + inset_w,
    top = 0.012 + inset_h,
    align_to = "panel"
  )

out_png <- paste0(opt$`output-prefix`, ".png")
out_pdf <- paste0(opt$`output-prefix`, ".pdf")
out_svg <- paste0(opt$`output-prefix`, ".svg")

ggsave(out_png, final_circ, width = opt$width, height = opt$height, dpi = opt$dpi, bg = "#FFFFFF")
ggsave(out_pdf, final_circ, width = opt$width, height = opt$height, bg = "#FFFFFF", device = cairo_pdf)
svglite::svglite(out_svg, width = opt$width, height = opt$height, bg = "white")
print(final_circ)
dev.off()
sanitize_svg_for_affinity(out_svg)

cat(sprintf("Saved circular phylogeny (%s; 0.01 scale bar = %.4f panel NPC)\n", out_png, bar_npc_in_panel))
