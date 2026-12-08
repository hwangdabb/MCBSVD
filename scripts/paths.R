# Shared paths relative to the repository root (the working directory).
# Sourced by the workflow scripts; fitting scripts create diagnostic/log folders as needed.
root <- normalizePath(".", mustWork = TRUE)
if (!file.exists(file.path(root, "mcbsvd", "mcbsvd.cpp")))
  stop("Set the working directory to the repository root before running this script.")

PATHS <- list(
  root = root,
  core = file.path(root, "mcbsvd"),
  data = file.path(root, "data"),
  grid = file.path(root, "results", "simulation", "grid"),
  uniform = file.path(root, "results", "simulation", "uniform"),
  estimation = file.path(root, "results", "simulation", "estimation"),
  multichain = file.path(root, "results", "simulation", "multichain"),
  zinbwave = file.path(root, "results", "simulation", "zinbwave"),
  real = file.path(root, "results", "real_data"),
  figures = file.path(root, "output", "figures"),
  tables = file.path(root, "output", "tables"),
  table_estimation = file.path(root, "output", "tables"),
  table_multichain = file.path(root, "output", "tables"),
  table_zinbwave = file.path(root, "output", "tables"),
  diag_grid = file.path(root, "results", "diagnostics", "grid"),
  diag_uniform = file.path(root, "results", "diagnostics", "uniform"),
  diag_estimation = file.path(root, "results", "diagnostics", "estimation"),
  diag_multichain = file.path(root, "results", "diagnostics", "multichain"),
  diag_zinbwave = file.path(root, "results", "diagnostics", "zinbwave"),
  diag_real = file.path(root, "results", "diagnostics", "real_data"),
  logs = file.path(root, "results", "logs"),
  log_real = file.path(root, "results", "logs", "real_data")
)
# Full fitting scripts create their diagnostic and log directories when needed.
for (d in PATHS[!grepl("^(diag_|logs$|log_real$)", names(PATHS))])
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
