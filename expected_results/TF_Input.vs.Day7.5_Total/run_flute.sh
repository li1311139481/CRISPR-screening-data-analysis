#!/bin/bash
set -euo pipefail
'Rscript' '/cluster/facility/hlhuang/zifeng001/ZF141_SJ_day7_14_screening/final/CRISPR-screening-data-analysis/scripts/mageck_flute.R' '/cluster/facility/hlhuang/zifeng001/ZF141_SJ_day7_14_screening/final/CRISPR-screening-data-analysis/TF_Input.vs.Day7.5_Total' 'Day7.5_Total_1,Day7.5_Total_2,Day7.5_Total_3,Input_1,Input_2' 'Input.vs.Day7.5_Total'
