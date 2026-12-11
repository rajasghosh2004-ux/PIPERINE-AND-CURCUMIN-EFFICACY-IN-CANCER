## =====================================================================
##  Consolidate breast cancer treatment-cost data from 4 Excel workbooks
##  - every sheet of every file is read
##  - from the mixed breast cancer / leukaemia file only breast cancer
##    data are kept (by sheet name, title text, column names or rows)
##  - result: one dataframe `breast_merged`, saved as .xlsx and .csv
## =====================================================================

pkgs <- c("readxl", "dplyr", "writexl")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(dplyr); library(writexl)

dl <- "C:/Users/PARTHIB/Downloads"
files <- c(
  mbc_2011_2021   = file.path(dl, "MBC_Treatment_Costs_2011_2021.xlsx"),
  mixed_bc_leuk   = file.path(dl, "Breast_Cancer_Leukemia_Treatment_Costs.xlsx"),
  india_2024      = file.path(dl, "Breast_Cancer_Costs_India_2024.xlsx"),
  wilkinson_2023  = file.path(dl, "BC_Treatment_Costs_Wilkinson2023.xlsx")
)
missing <- files[!file.exists(files)]
if (length(missing)) stop("File(s) not found:\n", paste(missing, collapse = "\n"))

## keyword patterns
has_cs <- function(x, pat_ci, pat_cs) {       # case-sensitive for acronyms
  grepl(pat_ci, x, ignore.case = TRUE, perl = TRUE) |
    grepl(pat_cs, x, perl = TRUE)
}
is_breast <- function(x) has_cs(x, "breast|mammary|tamoxifen|trastuzumab|letrozole|anastrozole|mastectomy|lumpectomy",
                                "\\b(MBC|EBC|TNBC|HER2|HR\\+)")
is_leuk   <- function(x) has_cs(x, "leuk|leuc|lymphoblastic|myeloid|lymphocytic|lymphoma|imatinib|ibrutinib|venetoclax",
                                "\\b(AML|ALL|CLL|CML|SLL|APL)\\b")

## ---- helpers ----------------------------------------------------------
clean_names <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x[is.na(x) | x == ""] <- paste0("col_", which(is.na(x) | x == ""))
  make.unique(x, sep = "_")
}

## reads one sheet; finds the header row; keeps any title text above it
read_sheet <- function(path, sheet) {
  raw <- suppressMessages(read_excel(path, sheet = sheet, col_names = FALSE,
                                     col_types = "text"))
  if (nrow(raw) == 0) return(NULL)
  raw <- raw[rowSums(!is.na(raw)) > 0, colSums(!is.na(raw)) > 0, drop = FALSE]
  if (nrow(raw) < 2) return(NULL)
  filled <- rowSums(!is.na(raw))
  hdr <- which(filled >= 0.6 * max(filled))[1]
  context <- if (hdr > 1) paste(unlist(raw[1:(hdr - 1), ]), collapse = " ") else ""
  context <- gsub("NA", "", context, fixed = TRUE)
  orig_names <- as.character(unlist(raw[hdr, ]))
  df <- raw[(hdr + 1):nrow(raw), , drop = FALSE]
  names(df) <- clean_names(orig_names)
  df <- as.data.frame(df[rowSums(!is.na(df)) > 0, , drop = FALSE],
                      stringsAsFactors = FALSE)
  attr(df, "context")    <- context
  attr(df, "orig_names") <- orig_names
  df
}

## decides what to keep from one sheet of the mixed workbook
breast_only_sheet <- function(df, sheet) {
  ctx <- paste(sheet, attr(df, "context"))
  ctx_b <- is_breast(ctx); ctx_l <- is_leuk(ctx)
  if (ctx_b && !ctx_l) return(list(df = df, rule = "whole sheet (breast cancer sheet)"))
  if (ctx_l && !ctx_b) return(list(df = df[0, ], rule = "dropped (leukaemia sheet)"))
  
  ## wide layout: separate columns for breast cancer and leukaemia
  cn <- attr(df, "orig_names")
  col_b <- is_breast(cn); col_l <- is_leuk(cn) & !col_b
  if (any(col_l) || any(col_b)) {
    if (any(col_l)) df <- df[, !col_l, drop = FALSE]
    if (any(col_b) || any(col_l))
      return(list(df = df, rule = sprintf("kept breast columns, dropped %d leukaemia column(s)",
                                          sum(col_l))))
  }
  
  ## long layout: one row per cancer / item
  row_txt <- apply(df, 1, function(r) paste(r[!is.na(r)], collapse = " | "))
  rb <- is_breast(row_txt); rl <- is_leuk(row_txt)
  if (any(rb | rl)) {
    ## rows that carry no cancer label (e.g. continuation rows) inherit the
    ## label of the last labelled row above them
    lab <- ifelse(rb & !rl, "B", ifelse(rl & !rb, "L", NA))
    for (i in seq_along(lab)) if (is.na(lab[i]) && i > 1) lab[i] <- lab[i - 1]
    keep <- !is.na(lab) & lab == "B"
    return(list(df = df[keep, , drop = FALSE],
                rule = sprintf("row filter: %d breast row(s) of %d", sum(keep), nrow(df))))
  }
  list(df = df, rule = "no cancer label found; sheet kept (check it)")
}

read_workbook <- function(path, dataset, mixed = FALSE) {
  sh <- excel_sheets(path)
  out <- lapply(sh, function(s) {
    d <- read_sheet(path, s)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    if (mixed) {
      res <- breast_only_sheet(d, s)
      message(sprintf("  [mixed] sheet '%s': %s", s, res$rule))
      d <- res$df
      if (nrow(d) == 0) return(NULL)
    }
    d$source_file  <- basename(path)
    d$source_sheet <- s
    d$dataset      <- dataset
    d
  })
  bind_rows(out)
}

## ---- read, filter, merge ---------------------------------------------
data_list <- list()
for (nm in names(files)) {
  message("Reading ", basename(files[[nm]]))
  d <- read_workbook(files[[nm]], nm, mixed = (nm == "mixed_bc_leuk"))
  if (is.null(d) || nrow(d) == 0) {
    warning("No rows kept from ", basename(files[[nm]])); next
  }
  message(sprintf("  -> %d rows, %d data columns", nrow(d), ncol(d) - 3))
  data_list[[nm]] <- d
}

breast_merged <- bind_rows(data_list)

breast_merged <- breast_merged %>%
  relocate(dataset, source_file, source_sheet) %>%
  mutate(across(-c(dataset, source_file, source_sheet), function(x) {
    num <- suppressWarnings(as.numeric(gsub("[,$\u20ac\u00a3\u20b9 ]|Rs\\.?|INR|A\\$|US\\$", "", x)))
    if (sum(!is.na(x)) > 0 && all(!is.na(num[!is.na(x)]))) num else x
  }))

breast_merged <- breast_merged[, colSums(!is.na(breast_merged)) > 0]

## ---- check and save ---------------------------------------------------
print(table(breast_merged$dataset))
str(breast_merged)

write_xlsx(breast_merged, file.path(dl, "Breast_Cancer_Costs_Merged.xlsx"))
write.csv(breast_merged, file.path(dl, "Breast_Cancer_Costs_Merged.csv"),
          row.names = FALSE, na = "")
message("Saved Breast_Cancer_Costs_Merged.xlsx and .csv to ", dl)