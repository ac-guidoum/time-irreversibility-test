## Packages, parallel computing and ggplot2 theme.
## Called by all the scripts, which are run from this folder.

pkgs <- c("ggplot2", "patchwork", "future", "future.apply", "parallel",
          "data.table", "scales")

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Please install the missing packages first: ",
       paste(missing, collapse = ", "),
       "\n  install.packages(c(\"", paste(missing, collapse = "\", \""), "\"))")
}
invisible(lapply(pkgs, library, character.only = TRUE))

## parallel computing: all Monte Carlo loops use future.apply
n_cores <- max(1L, parallel::detectCores() - 1L)
future::plan(future::multisession, workers = n_cores)
options(future.globals.maxSize = 2 * 1024^3)

## output folders (figures and tables of the manuscript)
path_fig <- file.path("..", "Figures")
path_tab <- file.path("..", "Tables")
path_res <- "results"
for (d in c(path_fig, path_tab, path_res)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## ggplot2 theme
## final width of a two-column AIP figure (inches); all text is at least 8 pt
FIG_WIDTH <- 6.69
theme_paper <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.major     = element_line(color = "grey80", linewidth = 0.5),
      panel.grid.minor     = element_line(color = "grey90", linewidth = 0.25),
      panel.border         = element_rect(color = "black", fill = NA, linewidth = 0.75),
      panel.spacing        = unit(0, "lines"),
      legend.position      = "top",
      legend.justification = "center",
      legend.box           = "horizontal",
      legend.key.width     = unit(1.2, "cm"),
      legend.text          = element_text(size = 10, face = "bold.italic"),
      legend.margin        = margin(t = 0, r = 0, b = -4, l = 0),
      legend.box.spacing   = unit(0.3, "cm"),
      axis.title           = element_text(size = 10, face = "bold"),
      axis.text            = element_text(size = 9, color = "grey20"),
      plot.margin          = unit(c(0.05, 0.1, 0.05, 0.05), "cm"),
      strip.text           = element_text(size = 10.5, face = "bold.italic",
                                          margin = margin(3, 1, 3, 1)),
      strip.background     = element_rect(fill = "#f0f0f0", color = "black", linewidth = 0.75)
    )
}
theme_set(theme_paper())

## colors shared by all figures: rises / surplus / symmetry test, falls / deficit / A-DFA
COL_UP   <- "#d95f02"
COL_DOWN <- "#1b9e77"

## colors of the shaded zones: transparent, so that the grid remains visible
COL_ZONES  <- c(blue = "#76acdd", orange = "#f4922c", green = "#87c379", red = "#e05f54")
ALPHA_ZONE <- 0.35
zone_fill  <- function(cols) scale_fill_manual(values = unname(COL_ZONES[cols]))

cat(sprintf("Packages loaded; parallel plan: multisession with %d workers.\n", n_cores))
