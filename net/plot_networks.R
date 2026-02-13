#!/usr/bin/env Rscript

# Simple correlation network plotter using ggplot2 + ggnetwork

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(igraph)
  library(ggplot2)
  library(ggnetwork)
  library(ggrepel)
  library(scales)
  library(tibble)
})

args_full <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_full[grep("^--file=", args_full)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."))
setwd(root_dir)

args <- commandArgs(trailingOnly = TRUE)
get_arg_value <- function(flag, default = NULL) {
  flag_eq <- paste0(flag, "=")
  idx_eq <- which(startsWith(args, flag_eq))
  if (length(idx_eq) > 0) {
    return(sub(flag_eq, "", args[idx_eq[1]]))
  }
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) {
    return(args[idx + 1])
  }
  default
}
flag_present <- function(flag) {
  any(args == flag)
}

resolve_path <- function(path) {
  if (grepl("^(/|[A-Za-z]:[\\/])", path)) {
    return(path)
  }
  file.path(root_dir, path)
}

nodes_path <- resolve_path(get_arg_value(
  "--nodes",
  file.path("net", "node.txt")
))
edges_path <- resolve_path(get_arg_value(
  "--edges",
  file.path("net", "edge.txt")
))
default_output_dir <- file.path("net", "ggnetwork_plots")
output_dir_arg <- get_arg_value("--output-dir", default_output_dir)
output_dir <- resolve_path(output_dir_arg)
output_prefix <- get_arg_value("--output-prefix", "genus_spearman")
layout_name <- get_arg_value("--layout", "fruchterman_reingold")
layout_names_raw <- get_arg_value("--layouts", NULL)
diet_layouts_raw <- get_arg_value("--diet-layouts", NULL)
all_layouts_flag <- flag_present("--all-layouts")
multi_panel_flag <- flag_present("--multi-panel")
style_name <- tolower(get_arg_value("--style", "default"))
write_svg <- !flag_present("--no-svg")
write_pdf <- !flag_present("--no-pdf")
write_tables <- !flag_present("--no-tables")
batch_dir_arg <- get_arg_value("--batch-dir", NULL)
batch_glob <- get_arg_value("--batch-glob", "*")
nodes_pattern <- get_arg_value("--nodes-pattern", "_nodes\\.(csv|tsv|txt)$")
edges_pattern <- get_arg_value("--edges-pattern", "_edges\\.(csv|tsv|txt)$")
batch_prefix <- get_arg_value("--batch-prefix", output_prefix)
diet_output_arg <- get_arg_value(
  "--diet-output-dir",
  file.path("net", "ggnetwork_plots_diet", "diet_networks")
)
diet_output_dir <- resolve_path(diet_output_arg)
batch_dir <- if (!is.null(batch_dir_arg) && batch_dir_arg != "") {
  resolve_path(batch_dir_arg)
} else {
  NULL
}

all_layouts <- c(
  "circle", "nicely", "fruchterman_reingold", "kamada_kawai",
  "lgl", "drl", "graphopt", "mds", "spectral", "random", "on_sphere"
)

if (!is.null(layout_names_raw)) {
  layout_names <- strsplit(layout_names_raw, ",")[[1]]
  layout_names <- trimws(layout_names)
  layout_names <- layout_names[layout_names != ""]
  if (!length(layout_names)) {
    stop("--layouts provided but no layout names found.")
  }
} else if (all_layouts_flag) {
  layout_names <- all_layouts
} else {
  layout_names <- layout_name
}
layout_names <- unique(layout_names)

read_table_auto <- function(path) {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    return(readr::read_csv(path, show_col_types = FALSE))
  }
  readr::read_tsv(path, show_col_types = FALSE)
}

first_existing <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit)) hit[[1]] else NA_character_
}

pick_col <- function(df, candidates, required = FALSE) {
  for (candidate in candidates) {
    if (candidate %in% names(df)) {
      return(df[[candidate]])
    }
  }
  if (required) {
    stop("Missing required columns: ", paste(candidates, collapse = " / "))
  }
  NULL
}

build_nodes_table <- function(nodes_path) {
  nodes_raw <- read_table_auto(nodes_path)

  node_name <- pick_col(nodes_raw, c("name", "id"), required = TRUE)
  node_label <- pick_col(nodes_raw, c("node_label", "name", "id"))
  if (is.null(node_label)) {
    node_label <- node_name
  }
  node_size <- pick_col(nodes_raw, c("node_size", "size"), required = TRUE)
  node_group <- pick_col(nodes_raw, c("node_group", "group"))
  if (is.null(node_group)) {
    node_group <- NA_character_
  }
  node_group_color <- pick_col(nodes_raw, c("node_group_color", "groupcolor"))
  if (is.null(node_group_color)) {
    node_group_color <- NA_character_
  }

  tibble::tibble(
    name = as.character(node_name),
    node_label = as.character(node_label),
    node_size = as.numeric(node_size),
    node_group = as.character(node_group),
    node_group_color = as.character(node_group_color)
  )
}

render_network <- function(nodes_path, edges_path, output_dir, output_prefix,
                            layout_names_local = layout_names,
                            multi_panel = multi_panel_flag) {
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
nodes <- build_nodes_table(nodes_path)

edges_raw <- read_table_auto(edges_path)
has_corr <- "corr" %in% names(edges_raw)
has_precomputed <- all(
  c("corr_sign", "abs_corr", "edge_linewidth", "edge_alpha") %in%
    names(edges_raw)
)
if (!has_corr && !has_precomputed) {
  stop("Edges file must include 'corr' or precomputed edge columns.")
}

edges <- edges_raw |>
  dplyr::mutate(
    corr_sign = if ("corr_sign" %in% names(edges_raw)) {
      corr_sign
    } else {
      dplyr::if_else(corr >= 0, "Positive", "Negative")
    },
    abs_corr = if ("abs_corr" %in% names(edges_raw)) {
      abs_corr
    } else {
      abs(corr)
    },
    edge_linewidth = if ("edge_linewidth" %in% names(edges_raw)) {
      edge_linewidth
    } else {
      scales::rescale(abs_corr, to = c(0.3, 1.6))
    },
    edge_alpha = if ("edge_alpha" %in% names(edges_raw)) {
      edge_alpha
    } else {
      scales::rescale(abs_corr, to = c(0.35, 1))
    }
  )

# Build graph + layout
nodes$name <- as.character(nodes$name)
edges$from <- as.character(edges$from)
edges$to <- as.character(edges$to)

edges <- edges[
  edges$from %in% nodes$name & edges$to %in% nodes$name,
  ,
  drop = FALSE
]

g <- igraph::graph_from_data_frame(
  d = edges,
  vertices = nodes,
  directed = FALSE
)
get_layout_fun <- function(layout_name) {
  switch(
    layout_name,
    fruchterman_reingold = igraph::layout_with_fr,
    circle = igraph::layout_in_circle,
    nicely = igraph::layout_nicely,
    kamada_kawai = igraph::layout_with_kk,
    drl = igraph::layout_with_drl,
    lgl = igraph::layout_with_lgl,
    mds = igraph::layout_with_mds,
    graphopt = igraph::layout_with_graphopt,
    random = igraph::layout_randomly,
    on_sphere = igraph::layout_on_sphere,
    spectral = if (exists("layout_with_spectral", where = asNamespace("igraph"), inherits = FALSE)) {
      igraph::layout_with_spectral
    } else {
      warning("layout_with_spectral not available; falling back to layout_with_mds.")
      igraph::layout_with_mds
    },
    stop("Unsupported layout: ", layout_name)
  )
}

layout_names_local <- unique(layout_names_local)
if (length(layout_names_local) > 1 && !multi_panel) {
  for (name in layout_names_local) {
    render_network(nodes_path, edges_path, output_dir, output_prefix,
                   layout_names_local = name, multi_panel = FALSE)
  }
  return(invisible(NULL))
}

is_finite_layout <- function(mat) {
  if (is.null(dim(mat)) || ncol(mat) < 2) return(FALSE)
  all(is.finite(mat[, 1])) && all(is.finite(mat[, 2]))
}

net_df_list <- lapply(layout_names_local, function(name) {
  layout_fun <- get_layout_fun(name)
  set.seed(20251113)
  layout_mat <- layout_fun(g)
  if (!is_finite_layout(layout_mat)) {
    warning("Layout '", name, "' produced non-finite coordinates; falling back to 'nicely'.")
    layout_mat <- igraph::layout_nicely(g)
  }
  net_df <- ggnetwork(g, layout = layout_mat)
  net_df$layout <- name
  net_df
})
net_df <- dplyr::bind_rows(net_df_list)
net_df$layout <- factor(net_df$layout, levels = layout_names_local)
net_df <- net_df |>
  dplyr::filter(
    is.finite(.data$x),
    is.finite(.data$y),
    is.na(.data$xend) | is.finite(.data$xend),
    is.na(.data$yend) | is.finite(.data$yend)
  )
if (!nrow(net_df)) {
  warning("No finite coordinates to plot for layout(s): ",
          paste(layout_names_local, collapse = ", "))
  return(invisible(NULL))
}

# Palette
group_palette <- nodes |>
  dplyr::filter(!is.na(node_group), !is.na(node_group_color)) |>
  dplyr::distinct(node_group, node_group_color) |>
  tibble::deframe()

if (!length(group_palette)) {
  groups <- unique(stats::na.omit(nodes$node_group))
  group_palette <- scales::hue_pal()(length(groups))
  names(group_palette) <- groups
}

if (style_name == "nature") {
  default_base_font <- 9
  default_label_font <- 3.2
  default_legend_font <- 9
  default_dpi <- 600
  default_font_family <- "Arial"
} else {
  default_base_font <- 12
  default_label_font <- 2.2
  default_legend_font <- default_base_font
  default_dpi <- 400
  default_font_family <- NULL
}

base_font_size <- as.numeric(get_arg_value("--base-font-size", default_base_font))
label_font_size <- as.numeric(get_arg_value("--label-font-size", default_label_font))
legend_font_size <- as.numeric(get_arg_value("--legend-font-size", default_legend_font))
plot_dpi <- as.numeric(get_arg_value("--dpi", default_dpi))
font_family <- get_arg_value("--font-family", default_font_family)
edge_curvature <- as.numeric(get_arg_value("--edge-curvature", 0))
base_family <- if (is.null(font_family) || is.na(font_family) || font_family == "") {
  "sans"
} else {
  font_family
}

panel_cols <- as.integer(get_arg_value("--panel-cols", NA))
panel_rows <- as.integer(get_arg_value("--panel-rows", NA))
if (length(layout_names_local) > 1) {
  if (is.na(panel_cols) && is.na(panel_rows)) {
    panel_cols <- ceiling(sqrt(length(layout_names_local)))
  }
  if (is.na(panel_cols)) {
    panel_cols <- ceiling(length(layout_names_local) / panel_rows)
  }
  if (is.na(panel_rows)) {
    panel_rows <- ceiling(length(layout_names_local) / panel_cols)
  }
} else {
  panel_cols <- 1
  panel_rows <- 1
}

if (style_name == "nature") {
  default_panel_width <- if (length(layout_names_local) > 1) 5.2 else 5.2
  default_panel_height <- if (length(layout_names_local) > 1) 3.6 else 3.8
} else {
  default_panel_width <- if (length(layout_names_local) > 1) 7 else 14
  default_panel_height <- if (length(layout_names_local) > 1) 6 else 11
}
panel_width_in <- as.numeric(get_arg_value("--panel-width", default_panel_width))
panel_height_in <- as.numeric(get_arg_value("--panel-height", default_panel_height))
plot_width_in <- as.numeric(get_arg_value("--width", panel_width_in * panel_cols))
plot_height_in <- as.numeric(get_arg_value("--height", panel_height_in * panel_rows))

node_df <- net_df |>
  dplyr::distinct(layout, name, .keep_all = TRUE)

label_bounds_expand <- as.numeric(get_arg_value("--label-bounds-expand", 0.08))
expand_limits <- function(range_vals, expand) {
  if (!is.finite(expand) || expand < 0) {
    expand <- 0
  }
  span <- diff(range_vals)
  if (!is.finite(span) || span == 0) {
    span <- 1
  }
  pad <- span * expand
  range_vals + c(-pad, pad)
}
x_bounds <- expand_limits(range(net_df$x, na.rm = TRUE), label_bounds_expand)
y_bounds <- expand_limits(range(net_df$y, na.rm = TRUE), label_bounds_expand)

plot_obj <- ggplot2::ggplot(net_df, ggplot2::aes(x = x, y = y)) +
  ggnetwork::geom_edges(
    ggplot2::aes(
      xend = xend,
      yend = yend,
      colour = corr_sign,
      linewidth = edge_linewidth,
      alpha = edge_alpha
    ),
    curvature = edge_curvature
  ) +
  ggnetwork::geom_nodes(
    data = node_df,
    ggplot2::aes(fill = node_group, size = node_size),
    shape = 21,
    stroke = 0.4,
    colour = "grey20"
  ) +
  ggrepel::geom_text_repel(
    data = node_df,
    ggplot2::aes(label = node_label),
    colour = "grey15",
    size = label_font_size,
    xlim = x_bounds,
    ylim = y_bounds,
    seed = 20251113,
    box.padding = 0.4,
    point.padding = 0.2,
    segment.color = "grey60",
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(values = group_palette, na.translate = FALSE) +
  ggplot2::scale_colour_manual(
    values = c("Positive" = "#FB8072", "Negative" = "#8DD3C7")
  ) +
  ggplot2::scale_linewidth_identity(guide = "none") +
  ggplot2::scale_size_continuous(range = c(3, 9), guide = "none") +
  ggplot2::scale_alpha_identity(guide = "none") +
  ggplot2::coord_cartesian(xlim = x_bounds, ylim = y_bounds, expand = FALSE) +
  ggplot2::theme_void(base_size = base_font_size, base_family = base_family) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0),
    plot.subtitle = ggplot2::element_text(margin = ggplot2::margin(b = 8)),
    legend.text = ggplot2::element_text(size = legend_font_size),
    legend.title = ggplot2::element_text(size = legend_font_size),
    strip.text = ggplot2::element_text(size = base_font_size, face = "bold"),
    legend.position = "bottom"
  )

if (length(layout_names_local) > 1) {
  plot_obj <- plot_obj + ggplot2::facet_wrap(~layout, ncol = panel_cols)
}

layout_suffix <- if (length(layout_names_local) == 1) {
  layout_names_local[[1]]
} else {
  paste0("multi_panel_", panel_cols, "x", panel_rows)
}

png_file <- file.path(
  output_dir,
  paste0(output_prefix, "_", layout_suffix, ".png")
)
svg_file <- file.path(
  output_dir,
  paste0(output_prefix, "_", layout_suffix, ".svg")
)
pdf_file <- file.path(
  output_dir,
  paste0(output_prefix, "_", layout_suffix, ".pdf")
)

# Save plot
png(
  filename = png_file,
  width = plot_width_in,
  height = plot_height_in,
  units = "in",
  res = plot_dpi
)
print(plot_obj)
dev.off()

if (write_pdf) {
  grDevices::pdf(
    file = pdf_file,
    width = plot_width_in,
    height = plot_height_in,
    useDingbats = FALSE
  )
  print(plot_obj)
  dev.off()
}

if (write_svg && requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(svg_file, width = plot_width_in, height = plot_height_in)
  print(plot_obj)
  dev.off()
}

# Save processed tables
if (write_tables) {
  readr::write_csv(nodes, file.path(output_dir, "nodes_processed.csv"))
  readr::write_csv(edges, file.path(output_dir, "edges_processed.csv"))
}

message("Saved: ", png_file)
message("All outputs written to: ", output_dir)
}

spearman_cor_with_p <- function(mat) {
  taxa <- rownames(mat)
  corr <- stats::cor(t(mat), method = "spearman", use = "pairwise.complete.obs")
  n_obs <- ncol(mat)
  t_stat <- corr * sqrt((n_obs - 2) / pmax(1e-12, 1 - corr^2))
  pvals <- 2 * stats::pt(-abs(t_stat), df = n_obs - 2)
  diag(pvals) <- 0
  dimnames(pvals) <- dimnames(corr) <- list(taxa, taxa)
  list(corr = corr, p = pvals)
}

render_diet_networks <- function(nodes_df, output_dir, layout_names) {
  abundance_path <- first_existing(c(
    file.path(root_dir, "allsample.all.reabundance.tsv"),
    file.path(root_dir, "16s", "allsample.all.reabundance.tsv")
  ))
  group_path <- first_existing(c(
    file.path(root_dir, "treat2_group.txt"),
    file.path(root_dir, "16s", "treat2_group.txt")
  ))

  if (is.na(abundance_path) || is.na(group_path)) {
    message("Diet-specific plots skipped (missing reabundance or treat2 group file).")
    return(invisible(NULL))
  }

  abund <- suppressMessages(readr::read_tsv(abundance_path, show_col_types = FALSE))
  groups <- readr::read_tsv(group_path, show_col_types = FALSE)

  taxonomy_cols <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
  sample_cols <- setdiff(names(abund), taxonomy_cols)
  sample_to_group <- tibble::deframe(groups)
  sample_groups <- sample_to_group[sample_cols]
  keep_samples <- names(sample_groups[!is.na(sample_groups)])
  abund_mat <- as.matrix(abund[, keep_samples, drop = FALSE])
  rownames(abund_mat) <- abund$Genus

  diets <- sort(unique(stats::na.omit(sample_groups)))
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  for (diet in diets) {
    diet_samples <- keep_samples[sample_groups[keep_samples] == diet]
    if (!length(diet_samples)) next

    sub_mat <- abund_mat[, diet_samples, drop = FALSE]
    taxa_keep <- intersect(rownames(sub_mat), nodes_df$name)
    sub_mat <- sub_mat[taxa_keep, , drop = FALSE]
    if (nrow(sub_mat) < 2) {
      message("Diet ", diet, ": fewer than 2 taxa after filtering; skipping.")
      next
    }

    cor_res <- spearman_cor_with_p(sub_mat)
    corr <- cor_res$corr
    pvals <- cor_res$p

    upper <- which(upper.tri(corr), arr.ind = TRUE)
    corr_cutoff <- 0.6
    max_edges <- 1000
    edges_diet <- tibble::tibble(
      from = rownames(corr)[upper[, 1]],
      to = colnames(corr)[upper[, 2]],
      corr = corr[upper],
      pvalue = pvals[upper]
    ) |>
      dplyr::filter(!is.na(corr)) |>
      dplyr::mutate(
        corr_sign = dplyr::if_else(corr >= 0, "Positive", "Negative"),
        abs_corr = abs(corr),
        edge_linewidth = scales::rescale(abs_corr, to = c(0.3, 1.6)),
        edge_alpha = scales::rescale(abs_corr, to = c(0.35, 1))
      ) |>
      dplyr::filter(!is.na(pvalue), pvalue <= 0.05, abs_corr >= corr_cutoff) |>
      dplyr::arrange(dplyr::desc(abs_corr)) |>
      dplyr::slice_head(n = max_edges)

    node_names <- union(edges_diet$from, edges_diet$to)
    nodes_diet <- nodes_df |>
      dplyr::filter(.data$name %in% node_names)
    if (!nrow(nodes_diet)) next

    edges_diet <- edges_diet |>
      dplyr::filter(.data$from %in% nodes_diet$name, .data$to %in% nodes_diet$name)
    if (!nrow(edges_diet)) next

    diet_dir <- file.path(output_dir, paste0("diet-", diet))
    dir.create(diet_dir, showWarnings = FALSE, recursive = TRUE)

    diet_nodes_path <- file.path(diet_dir, paste0("diet-", diet, "_nodes.csv"))
    diet_edges_path <- file.path(diet_dir, paste0("diet-", diet, "_edges.csv"))
    readr::write_csv(nodes_diet, diet_nodes_path)
    readr::write_csv(edges_diet, diet_edges_path)

    render_network(
      diet_nodes_path,
      diet_edges_path,
      diet_dir,
      paste0("diet-", diet, "_", output_prefix),
      layout_names_local = layout_names
    )
  }
}

if (!is.null(batch_dir)) {
  if (!dir.exists(batch_dir)) {
    stop("Batch directory not found: ", batch_dir)
  }
  dataset_dirs <- Sys.glob(file.path(batch_dir, batch_glob))
  dataset_dirs <- dataset_dirs[file.info(dataset_dirs)$isdir]
  if (!length(dataset_dirs)) {
    stop("No dataset folders found in: ", batch_dir)
  }

  for (dataset_dir in dataset_dirs) {
    nodes_files <- sort(list.files(dataset_dir, pattern = nodes_pattern, full.names = TRUE))
    edges_files <- sort(list.files(dataset_dir, pattern = edges_pattern, full.names = TRUE))
    if (!length(nodes_files) || !length(edges_files)) {
      warning("Skipping ", dataset_dir, ": missing nodes or edges file.")
      next
    }
    dataset_prefix <- if (is.null(batch_prefix) || batch_prefix == "") {
      basename(dataset_dir)
    } else {
      paste0(basename(dataset_dir), "_", batch_prefix)
    }
    render_network(nodes_files[[1]], edges_files[[1]], dataset_dir, dataset_prefix)
  }
} else {
  render_network(nodes_path, edges_path, output_dir, output_prefix)
}

if (!flag_present("--skip-diet")) {
  diet_layouts <- if (!is.null(diet_layouts_raw)) {
    parts <- strsplit(diet_layouts_raw, ",")[[1]]
    parts <- trimws(parts)
    parts[parts != ""]
  } else if (all_layouts_flag) {
    all_layouts
  } else {
    c("circle", "nicely", "fruchterman_reingold", "kamada_kawai")
  }
  if (!length(diet_layouts)) {
    diet_layouts <- c("circle", "nicely", "fruchterman_reingold", "kamada_kawai")
  }
  nodes_for_diet <- build_nodes_table(nodes_path)
  render_diet_networks(nodes_for_diet, diet_output_dir, diet_layouts)
}
