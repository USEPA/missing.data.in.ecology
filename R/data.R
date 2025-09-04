#' National Wetland Condition Assessment (NWCA) 2016 Data
#'
#' @description A subset of data from USEPA's 2016 NWCA.
#'
#' @format An \code{data.frame} with 962 rows and 7 columns:
#'
#' \itemize{
#'   \item VMMI: The vegetation multi-metric index (numeric from 0 to 100)
#'   \item WT: The wetland type (Herbaceous or Woody).
#'   \item SH: A soil hardening score (numeric from 0 to 424).
#'   \item SAMPLEABLE_H2o: Whether there is surface water at the wetland available
#'     for sampling (Yes or N, for No).
#'   \item NTL_RESULT: The total nitrogen in the surface water at the wetland. NA
#'     if no surface water is present.
#'   \item XCOORD: The x-coordinate from a NAD83 projection (EPSG: 5070).
#'   \item YCOORD: The y-coordinate from a NAD83 projection (EPSG: 5070).
#' }
#' @source Raw data can be found at https://www.epa.gov/national-aquatic-resource-surveys/data-national-aquatic-resource-surveys
"nwca2016"
