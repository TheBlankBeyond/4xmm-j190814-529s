#!/bin/bash
# gunzip PPS products and group source spectra to >=1 count/bin. Usage: 02_prep_xmm.sh <data/xmm>
: "${HEADAS:?Initialize HEASoft first}"; export HEADASNOQUERY=1 HEADASPROMPT=/dev/null
cd $1; for f in *.FTZ; do n=${f%.FTZ}.fits; [ -s $n ] || gunzip -c $f > $n; done
for f in *SRSPEC*.fits; do ftgrouppha infile=$f outfile=${f%.fits}_g1.pha grouptype=min groupscale=1 clobber=yes; done; ls *_g1.pha | wc -l
