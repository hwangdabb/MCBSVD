# Shared paths, reported-run loader, and plotting helpers for real-data scripts.
# Source from the repository root; load_run(draws = TRUE) also reads the posterior draws.

source("scripts/paths.R")
WORK_DIR <- PATHS$root
MAIN_DIR <- PATHS$core

# The reported run has run index 5 and is saved as mcbsvd_run.RData. fit.R can
# add independent chains (nchain > 1) with run indices 6, 7, ..., saved as
# mcbsvd_run_chain<index>.RData for between-chain diagnostics; the reported
# estimates and figures always use the reported run.
REPORTED_RUN <- 5L
run_file <- function(id)
  file.path(PATHS$real, if(id == REPORTED_RUN) "mcbsvd_run.RData" else sprintf("mcbsvd_run_chain%d.RData", id))

# Load the reported run; read posterior draws only when requested.
load_run <- function(draws = FALSE, summary = TRUE){
  d   <- list(run = WORK_DIR,
              results = PATHS$real,
              figures = PATHS$diag_real,
              chains  = PATHS$real)
  dir.create(d$figures, recursive = TRUE, showWarnings = FALSE)

  e <- new.env()
  load(file.path(PATHS$data, "realdata_input.RData"), envir = e)
  load(file.path(d$results, "mcbsvd_fit.RData"), envir = e)
  out <- list(Y = e$Y, cell_type = e$cell_type, ests = e$ests, rh = e$rh,
              nchain = e$nchain, dirs = d, mode = e$mode)
  out$ref <- which(vapply(out$ests, `[[`, numeric(1), "chain") == REPORTED_RUN)
  stopifnot(length(out$ref) == 1L)

  if(summary){
    s <- new.env(); load(file.path(d$results, "mcbsvd_summary.RData"), envir = s)
    out$V_embed <- s$V_embed        # V D^1/2, the reported cell coordinates
    out$U_embed <- s$U_embed        # U D^1/2, the reported gene coordinates
    out$V_ortho <- s$V_ortho        # the raw semi-orthogonal columns
    out$U_full  <- s$U_full
    out$d_ref   <- s$d_ref
  }
  if(draws){
    g <- new.env(); load(run_file(REPORTED_RUN), envir = g)
    out$draws <- g$pp
  }
  out
}

# Shared cell-type colours for all real-data figures.
CELLTYPE_COLOURS <- c(
  alpha              = "tomato1",
  beta               = "palegreen3",   
  delta              = "blue1",
  gamma              = "gold2",
  endothelial        = "wheat2",
  activated_stellate = "sienna",
  quiescent_stellate = "lightblue3",
  acinar             = "mediumpurple1",
  ductal             = "lightpink2"
)

celltype_pal <- function(ct){
  lv  <- if(is.factor(ct)) levels(ct) else sort(unique(as.character(ct)))
  out <- CELLTYPE_COLOURS[lv]
  names(out) <- lv
  miss <- is.na(out)
  if(any(miss)){
    warning(sprintf("no colour for: %s", paste(lv[miss], collapse = ", ")))
    out[miss] <- "grey60"
  }
  out
}

# Clusters are not cell types. Colouring them from a separate set stops a
# reader from reading a cluster as a type because the colour matched.
CLUSTER_COLOURS <- c("azure3", "burlywood", "brown", "yellowgreen", "tan2",
                     "violetred", "seagreen1", "lightskyblue1", "royalblue2","red",
                     "cadetblue", "yellow2")
cluster_pal <- function(k) setNames(rep_len(CLUSTER_COLOURS, k), as.character(seq_len(k)))

# ------------------------------------------------------------
# Two small plotting helpers used in more than one script.
# ------------------------------------------------------------
thm_bw <- function(base = 10)
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

# Points are drawn in data order, so beta's 872 cells bury delta and gamma
# where the clouds overlap. Drawing the rarer types last makes them visible.
rare_last <- function(d, col = "type"){
  n <- table(d[[col]])
  d[order(n[as.character(d[[col]])], decreasing = TRUE), , drop = FALSE]
}

strip_titles <- function(p){
  if(inherits(p, "patchwork")){
    (p & labs(title = NULL, subtitle = NULL)) +
      plot_annotation(title = NULL, subtitle = NULL)
  } else {
    p + labs(title = NULL, subtitle = NULL)
  }
}

save_two <- function(name, plot, width, height, dpi = 300, dir = fig_dir){
  ggsave(file.path(dir, sprintf("%s_title.png", name)), plot, width = width, height = height, dpi = dpi)
  ggsave(file.path(dir, sprintf("%s.png", name)), strip_titles(plot), width = width, height = height, dpi = dpi)
}
