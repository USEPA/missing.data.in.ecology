library(tidyverse)
library(here)
library(devtools)

nwca2016 <- read_csv(here("inst", "data", "nwca2016_full.csv"))

sum(is.na(nwca2016$VMMI_2016))

nwca2016 <- nwca2016 %>%
  mutate(PALT_SOHARD = as.numeric(PALT_SOHARD)) %>%
  filter(!is.na(VMMI_2016), !is.na(as.numeric(PALT_SOHARD)))
# removing 5 observations with NA values unrelated to the data (e.g., MCAR)
# so that a fully observed data set could be used to compare to for simulations

nwca2016 <- nwca2016 %>%
  mutate(WT = case_when(
    WETCLS_GRP %in% c("EH", "PRLH") ~ "Herbaceous",
    WETCLS_GRP %in% c("EW", "PRLW") ~ "Woody"
  )) %>%
  mutate(PALT_SOHARD = as.numeric(PALT_SOHARD)) %>%
  select(VMMI = VMMI_2016, WT, SH = PALT_SOHARD, SAMPLEABLE_H2O, NTL_RESULT, NTL_COND, WGT_TP, LON_DD83, LAT_DD83, XCOORD, YCOORD)

write_csv(nwca2016, here("inst", "data", "nwca2016.csv"))

use_data(nwca2016, overwrite = TRUE)
