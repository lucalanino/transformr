# One-time setup

required_packages <- c(
  "bslib",
  "digest",
  "glmnet",
  "gt",
  "gtsummary",
  "hardhat",
  "here",
  "patchwork",
  "probably",
  "randomForest",
  "ranger",
  "shiny",
  "tidymodels",
  "tidyverse",
  "webshot2",
  "xgboost"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ",
    paste(missing_packages, collapse = ", "),
    ". Install with: install.packages(c(",
    paste0('"', missing_packages, '"', collapse = ", "),
    "))",
    call. = FALSE
  )
}

source_repo <- "https://raw.githubusercontent.com/papaemmelab/IPSSMstudy/main/data"
files <- c("df_clinical.tsv", "df_cna.tsv", "df_mut.tsv", "maf.tsv")

# non-blocking sha check
expected_sha256 <- c(
  df_clinical.tsv = "769b6a05dceb55f90f1de29bb0fa40b4ed46f0ce5488206a1989f4cc6e5197ba",
  df_cna.tsv = "93f0de60f9b37a46ea2e75fecd4f222ed2f35b916606bab9b72957e9e0ae41ca",
  df_mut.tsv = "12f0ee9a4f62ac05335b2cb4319714148a65f779083d9fe86163ff8cdaf847aa",
  maf.tsv = "d625538162e055123b81e369ea86aefa138682b195a25425e5adf9fb4599a10f"
)

dest_dir <- here::here("data", "raw")
dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

for (output_dir in c(
  here::here("data", "processed"),
  here::here("figures"),
  here::here("models")
)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}

for (f in files) {
  dest <- file.path(dest_dir, f)
  if (file.exists(dest)) {
    message(f, " already present, skipping")
  } else {
    message("Downloading ", f, "...")
    download.file(file.path(source_repo, f), dest, mode = "wb", quiet = TRUE)
  }

  actual_sha256 <- digest::digest(dest, algo = "sha256", file = TRUE)
  if (actual_sha256 != expected_sha256[[f]]) {
    warning(
      f,
      " sha256 does not match the copy this pipeline was validated ",
      "against (expected ",
      expected_sha256[[f]],
      ", got ",
      actual_sha256,
      "). The upstream file may have been updated - results downstream ",
      "could differ slightly.",
      call. = FALSE,
      immediate. = TRUE
    )
  }
}

message("Done. Raw data is in ", dest_dir, "; output directories are ready.")
