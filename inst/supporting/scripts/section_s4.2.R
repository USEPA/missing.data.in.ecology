library(tidyverse)
library(here)
library(spmodel)

dat_full <- read_csv(here("inst", "data", "nwca2016.csv"), guess_max = Inf)

dat <- dat_full %>%
  mutate(SAMPLEABLE_WATER = if_else(SAMPLEABLE_H2O == "Yes", 1, 0)) %>%
  mutate(IS_WOODY = if_else(WT %in% c("Woody"), 1, 0)) %>%
  mutate(NTL_RESULT = if_else(is.na(NTL_RESULT), 0, log(NTL_RESULT))) %>%
  select(VMMI, IS_WOODY, SAMPLEABLE_WATER, NTL_RESULT,
         SH, XCOORD, YCOORD) %>%
  mutate(SH = as.numeric(SH))


lmod <- splm(VMMI ~ SH + IS_WOODY + SAMPLEABLE_WATER + SAMPLEABLE_WATER:NTL_RESULT ,
             data = dat, spcov_type = "none")
summary(lmod)
# same as
# summary(lm(VMMI ~ SH + IS_WOODY + SAMPLEABLE_WATER + SAMPLEABLE_WATER:NTL_RESULT, data = dat))
spmod <- splm(VMMI ~ SH + IS_WOODY + SAMPLEABLE_WATER + SAMPLEABLE_WATER:NTL_RESULT ,
             data = dat, spcov_type = "exponential", xcoord = "XCOORD", ycoord = "YCOORD")
summary(spmod)
glances(lmod, spmod)
loocv(lmod)
loocv(spmod)
write_csv(tidy(lmod, conf.int = TRUE), str_c(here("inst", "supporting", "output"), "/fixed_contingency.csv"))
write_csv(tidy(spmod, conf.int = TRUE), str_c(here("inst", "supporting", "output"), "/fixed_contingency_spmod.csv"))
