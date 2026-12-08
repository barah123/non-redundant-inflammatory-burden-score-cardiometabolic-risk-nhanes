# Download the raw Parquet files needed for the primary analysis
# (2015-2016 + 2017-March 2020 + 2021-2023) from the Hugging Face NHANES
# mirror (jamesjiadazhan/NHANES). Idempotent: skips files already cached
# under data_raw/.

source(here::here("nhanes_inflammation_project", "R", "00_config.R"))

needed_fields <- c("demo", "cbc", "hscrp", "bmx", "bpx", "ghb", "glu",
                   "hdl", "trigly", "dr1tot", "dii", "hei2020", "ahei", "smq", "paq")

for (cycle_name in names(CYCLES)) {
  cycle <- CYCLES[[cycle_name]]
  message("Downloading cycle: ", cycle_name)
  for (field in needed_fields) {
    remote_path <- cycle[[field]]
    local_path <- ensure_downloaded(remote_path)
    size_kb <- round(file.size(local_path) / 1024, 1)
    message("  ", field, " -> ", local_path, " (", size_kb, " KB)")
  }
}

message("Data extraction complete. Raw files cached under: ", RAW_DIR)
