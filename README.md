# Irish Sea Fish Bioturbation

This repository contains code and data necessary to replicate data analysis and figures in the manuscript *"Multi-decadal changes in fish-mediated bioturbation potential in a heavily exploited sea "* by Mara Fischer, Julie Hawkins, Ceri Lewis, and Callum Roberts.

### Abstract: 

Benthic marine organisms mediate biogeochemical processes across the sediment-water interface through sediment reworking, or bioturbation. While most bioturbation research has focused on infaunal invertebrates, the contribution of demersal fish remains poorly quantified at ecosystem or seascape scales. Here, we apply a trait-based bioturbation index to 37 years of fishery-independent trawl survey data (1988-2024) to evaluate muti-decadal spatiotemporal shifts in community-level fish bioturbation potential (fishBPc) across the heavily exploited Irish Sea. While regional fishBPc remained relatively stable over time, this aggregate stability masked pronounced local divergence. Sites exhibiting declines in fishBPc over time were dominated by a single functional group and two flatfish species, whereas sites with increasing fishBPc were characterised by a more even spread across bioturbation modes and taxa, including substantial contributions by larger-bodied elasmobranchs. This contrast between regional stability and local functional erosion suggests that ecosystem-scale estimates can mask substantial changes in the species and functional groups underpinning potential sediment reworking. Incorporating trait-based functional indicators into fisheries management offers a scalable approach for ecosystem-based management to detect localised loss of functional redundancy before key benthic processes are compromised.
 

## Navigation

Irish_Sea_bioturbation_script.R - script to tidy raw data, run the analyses, and generate manuscript figures

- [Raw data](https://github.com/mfischer-edi/Irish-Sea-bioturbation/tree/main/raw_data): Contains data necessary to run the script
- [Processed data](https://github.com/mfischer-edi/Irish-Sea-bioturbation/tree/main/processed_data): Contains merged and tidied datasets ready for analysis
- [Outputs](https://github.com/mfischer-edi/Irish-Sea-bioturbation/tree/main/outputs): Contains outputs from the script

## Requirements

### Software

R version 4.4.2 or higher

### Packages

`tidyverse, maps, sf, patchwork, cowplot, vegan, glmmTMB, DHARMa, mgcv, visreg, visibly, emmeans, ggrepel, ggeffects, purr, broom, rnaturalearth, rnaturalearthdata, RColorBrewer, viridis`

*Contact: Mara Fischer, m.fischer2@exeter.ac.uk*

----
This work is licensed under a [Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License](https://creativecommons.org/licenses/by-nc-nd/4.0/).
