#!/bin/bash
# Downloads XMM PPS spectral products and XRISM Xtend cleaned events/aux files. Usage: 01_download.sh <datadir>
D=$1; S3=https://nasa-heasarc.s3.amazonaws.com; H=https://heasarc.gsfc.nasa.gov/FTP
cd $D/xmm
# source numbers matched by position in the EPIC summary source list (see results/xmm_source_match.json)
for spec in "0830450101 0014" "0085200301 000F" "0085200401 000D" "0085200501 000C"; do set -- $spec
  for f in $(grep -E "(SRSPEC|BGSPEC|SRCARF)$2.FTZ" list_$1.txt | grep -E "PN|M1|M2"); do [ -s $(basename $f) ] || curl -s -O $S3/$f; done; done
cd $D/xrism
for o in 300013010 300013020 300013030; do
  for f in xtend/event_cl/xa${o}xtd_p0300000a0_cl.evt.gz auxil/xa${o}.ehk.gz xtend/event_uf/xa${o}xtd_p0300000a0.bimg.gz xtend/products/xa${o}xtd_p0300000a0.rmf.gz xtend/event_uf/xa${o}xtd_a0exp.fits.gz; do
   [ -s $(basename $f) ] || curl -s -O $H/xrism/data/obs/3/$o/$f; done; done
echo DONE
