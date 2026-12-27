#!/bin/sh
# Quick check: complete computation of the fast figures and tables, and the first data sets of every setting of the simulations.
# Usage: sh check_all.sh [cores] [sets]        default: 2 cores, 1 data set of every setting.  The comparisons with the paper are in check_all.log.
cd "$(dirname "$0")" || exit 1
CORES=${1:-2}; SETS=${2:-1}; : > check_all.log
for t in "Figure 1" "Figure 2" "Table S15" "Table S16" "Table S17" "Table S19" "Table S20"; do echo "== $t" | tee -a check_all.log; Rscript "$t/run.R" cores=$CORES >> check_all.log 2>&1 || echo "FAILED: $t" | tee -a check_all.log; done
for t in "Table 1" "Table 2" "Table 3" "Table S2" "Table S3" "Table S4" "Table S5" "Table S6" "Table S9" "Table S10" "Table S11" "Table S12" "Table S13" "Table S14" "Table S18"; do echo "== $t" | tee -a check_all.log; Rscript "$t/run.R" cores=$CORES sets=$SETS >> check_all.log 2>&1 || echo "FAILED: $t" | tee -a check_all.log; done
echo; grep -E "^==|largest difference|agree in all|FAILED|Error" check_all.log
