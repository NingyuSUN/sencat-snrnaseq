# Derive a run configuration from the authors' config_doxo_example.yaml, changing only the named entries.
# Usage: Rscript r_make_config.R base.yaml out.yaml key=value [key=value ...]   (cond_keep / condition_order: comma list)
args <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(args[1])
for (kv in args[-(1:2)]) {
  k <- sub("=.*$", "", kv)
  v <- sub("^[^=]*=", "", kv)
  cfg[[k]] <- if (k %in% c("cond_keep", "condition_order")) as.list(strsplit(v, ",", fixed = TRUE)[[1]]) else if (v %in% c("true", "false")) v == "true" else v
}
yaml::write_yaml(cfg, args[2])
cat("config written:", args[2], "\n")
