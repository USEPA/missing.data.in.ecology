DEPRECATED - This repository has been archived and is no longer maintained. The code is provided for historical reference and may contain unpatched or unknown vulnerabilities. It should not be used in production systems.

[![DOI](https://zenodo.org/badge/1049227838.svg)](https://doi.org/10.5281/zenodo.17101243)

# missing.data.in.ecology

### A Supplementary R Package to "Missing data in ecology: Syntheses, clarifications, and considerations."

##### Michael Dumelle<sup>1</sup>, Rob Trangucci<sup>2</sup>, Amanda M. Nahlik<sup>1</sup>, Anthony R. Olsen<sup>1</sup>, Kathryn M. Irvine<sup>3</sup>, Karen Blocksom<sup>1</sup>, Jay M. Ver Hoef<sup>4</sup>, Claudio Fuentes<sup>2</sup> 

##### <sup>1</sup>United States Environmental Protection Agency, Office of Research and Development, Corvallis, OR, USA.
##### <sup>2</sup>Department of Statistics, Oregon State University, Corvallis, OR, USA
##### <sup>3</sup>United States Geological Survey, Bozeman, MT, USA.
##### <sup>4</sup>Marine Mammal Laboratory, Alaska Fisheries Science Center, NOAA Fisheries, Seattle, WA, USA

##### For correspondence, please email Michael Dumelle at Dumelle.Michael@epa.gov

### Abstract

In ecology and related sciences, missing data are common and occur in a variety of different contexts. When missing data are not handled properly, subsequent statistical estimates tend to be biased, inefficient, and lack proper confidence interval coverage. Missing data are often grouped into three categories: Missing completely at random (MCAR), missing at random (MAR), and missing not at random (MNAR). We review each category and compare their benefits and drawbacks. We review several approaches to handling missing data including complete case analysis, imputation, inverse probability weighting, and data augmentation, among others. We clarify what types of variables should accompany imputation methods and how those variables are influenced by the analysis methods. Additionally, we discuss missing data that lack a formal basis for measurement and hence, are fundamentally different from MCAR, MAR, and MNAR missing data. Throughout, we motivate concepts and numeric examples using both simulated data and data from the United States Environmental Protection Agency's 2016 National Wetland Condition Assessment. We conclude by providing five considerations for ecologists and other scientists handling missing data.

### Package Overview

This supplementary R package contains all files used to generate components of the manuscript.

### Installation and Accessing Package Files

To install the supplementary R package, either install the tarball provided alongside the submission or run
```r
install.packages("remotes") # if you don't already have remotes installed
remotes::install_github("USEPA/missing.data.in.ecology")
```

The package must be installed to view any of the files we discuss throughout this `README` on your machine. This package does not have to be installed to view any of these files if you want to look at them interactively using this GitHub repository.

You can view the path of the installed package by running
```r
system.file(package = "missing.data.in.ecology")
```

At that path, you can view manuscript figures, R scripts, and R output organized by manuscript sections.

### Disclaimer

The views expressed in this manuscript are those of the authors and do not necessarily represent the views or policies of the U.S. Environmental Protection Agency. Any mention of trade names, products, or services does not imply an endorsement by the U.S. government or the U.S. Environmental Protection Agency. The U.S. Environmental Protection Agency does not endorse any commercial products, services, or enterprises.
