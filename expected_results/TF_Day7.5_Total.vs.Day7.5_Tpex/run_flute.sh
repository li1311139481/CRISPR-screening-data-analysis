#!/bin/bash
set -euo pipefail
'Rscript' '/cluster/facility/hlhuang/zifeng001/ZF141_SJ_day7_14_screening/final/CRISPR-screening-data-analysis/scripts/mageck_flute.R' '/cluster/facility/hlhuang/zifeng001/ZF141_SJ_day7_14_screening/final/CRISPR-screening-data-analysis/TF_Day7.5_Total.vs.Day7.5_Tpex' 'Day7.5_Tpex_1,Day7.5_Tpex_2,Day7.5_Total_1,Day7.5_Total_2,Day7.5_Total_3' 'Day7.5_Total.vs.Day7.5_Tpex'
