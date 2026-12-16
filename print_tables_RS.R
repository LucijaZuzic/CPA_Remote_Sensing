# Clear environment
rm(list = ls())

## LaTeX Table Generation Script (strict Quantity (unit) headings)

library(tidyverse)
filter <- dplyr::filter
select <- dplyr::select

getCurrentFileLocation <- function() {
  this_file <- commandArgs() %>%
    tibble::enframe(name = NULL) %>%
    tidyr::separate(col = value, into = c("key", "value"), sep = "=", fill = "right") %>%
    dplyr::filter(key == "--file") %>%
    dplyr::pull(value)
  if (length(this_file) == 0) {
    if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
      this_file <- rstudioapi::getSourceEditorContext()$path
    } else {
      return(getwd())
    }
  }
  return(dirname(this_file))
}

setwd(getCurrentFileLocation())

format_latex_var <- function(val) {
  val_chr <- as.character(val)
  dplyr::case_when(
    val_chr %in% c("horizontal_error", "horizontal error") ~ "$\\tilde{e}_H$",
    val_chr == "Bx"   ~ "$\\tilde{B}_x$",
    val_chr == "By"   ~ "$\\tilde{B}_y$",
    val_chr == "Bz"   ~ "$\\tilde{B}_z$",
    val_chr == "VTEC" ~ "$\\widetilde{\\mathrrm{VTEC}}$",
    val_chr == "ap"   ~ "$ap$",
    val_chr == "Kp"   ~ "$Kp$",
    TRUE              ~ str_replace_all(val_chr, "_", " ")
  )
}

df_to_iop_table <- function(df, caption = "Table Caption", label = "tab:my_label",
                            digits = 2, col_formats = NULL, col_headers = NULL, file_out = NULL) {
  nc <- ncol(df)
  col_spec <- paste0(rep("c", nc), collapse = "")
  if (!is.null(col_headers) && length(col_headers) == nc) {
    headers <- paste0(col_headers, collapse = " & ")
  } else {
    headers <- paste0(str_replace_all(colnames(df), "_", " "), collapse = " & ")
  }
  
  rows <- apply(df, 1, function(row) {
    formatted_cells <- sapply(seq_along(row), function(i) {
      col_name <- colnames(df)[i]
      val      <- row[i]
      if (!is.null(col_formats) && col_name %in% names(col_formats)) {
        rule <- col_formats[[col_name]]
        if (is.function(rule)) return(rule(val))
        if (rule == "string")  return(format_latex_var(val))
        if (rule == "integer") return(paste0("$", format(as.integer(val), big.mark = ",", trim = TRUE), "$"))
        digits_val <- suppressWarnings(as.integer(sub("%.([0-9]+)f.*", "\\1", rule)))
        if (is.na(digits_val)) digits_val <- digits
        return(paste0("$", formatC(as.numeric(val), format = "f", digits = digits_val, big.mark = ","), "$"))
      }
      as.character(val)
    })
    paste0(paste0(formatted_cells, collapse = " & "), " \\\\")
  })
  
  latex_output <- sprintf(
    "\\begin{table}
\\caption{%s}\\label{%s}
\\begin{tabular}{@{}%s@{}}
\\toprule
%s \\\\
\\midrule
%s
\\botrule
\\end{tabular}
\\end{table}",
    caption, label, col_spec, headers, paste0(rows, collapse = "\n")
  )
  
  if (!is.null(file_out)) writeLines(latex_output, file_out)
  return(latex_output)
}

epoch_bin_sec <- 300
cause_cols    <- c("Bx", "By", "Bz", "VTEC", "ap")

Response_Delay_Summary_df <- map_dfr(cause_cols, function(comp) {
  out_dir <- paste0("CPD_Darwin_2014_", comp, "_", epoch_bin_sec)
  read_csv(file.path(out_dir, paste0("Response_Delay_Summary_Statistics_", epoch_bin_sec, ".csv")),
           show_col_types = FALSE)
})

df_to_iop_table(
  df = Response_Delay_Summary_df %>%
    select(Cause_Component, Onset_CPs, Median_CI95_Width_s, N_Pairs, Arithmetic_Mean_s, Std_Deviation_s, Min_s),
  caption = "Validated onset change points ($M_C$), median posterior CI95 width ($W_{95\\%}/\\text{s}$), linked onset pairs ($N_{\\text{obs}}$), arithmetic mean, SD, and Min of GPS $\\tilde{e}_H$ onset response delays ($\\tau_{1,C} \\to \\tau_{1,E}$, $x = 14,400\\text{ s}$).",
  label = "tab:Response_Delay_Summary_Statistics_300_1",
  col_headers = c("Cause Component", "Onset CPs", "Median CI95 Width (s)",
                  "Linked Pairs", "Arithmetic Mean (s)", "SD (s)", "Min (s)"),
  col_formats = list(
    "Cause_Component"     = "string",
    "Onset_CPs"           = "integer",
    "Median_CI95_Width_s" = "%.2f",
    "N_Pairs"             = "integer",
    "Arithmetic_Mean_s"   = "%.2f",
    "Std_Deviation_s"     = "%.2f",
    "Min_s"               = "%.2f"
  ),
  file_out = "Response_Delay_Summary_Statistics_Part1.tex"
)

df_to_iop_table(
  df = Response_Delay_Summary_df %>%
    select(Cause_Component, Q1_s, Median_s, Q3_s, Max_s, IQR_s),
  caption = "Q1, median, Q3, Max, and IQR of directional onset response delays ($\\tau_{1,C} \\to \\tau_{1,E}$, $x = 14,400\\text{ s}$) for the 2014 Darwin-Kakadu dataset.",
  label = "tab:Response_Delay_Summary_Statistics_300_2",
  col_headers = c("Cause Component", "Q1 (s)", "Median (s)", "Q3 (s)", "Max (s)", "IQR (s)"),
  col_formats = list(
    "Cause_Component" = "string",
    "Q1_s"            = "%.2f",
    "Median_s"        = "%.2f",
    "Q3_s"            = "%.2f",
    "Max_s"           = "%.2f",
    "IQR_s"           = "%.2f"
  ),
  file_out = "Response_Delay_Summary_Statistics_Part2.tex"
)