#!/bin/bash
# XRISM Xtend: extract source/background spectra, RMF (xtdrmf), exposure map (xaexpmap), ARF (xaarfgen ray tracing).
# Usage: 04_xrism_extract.sh <ws3 dir> <obsid> <numphoton> [reuse_raytrace_from_obsid]
W=$1; O=$2; NPH=$3; RT=${4:-$O}
: "${HEADAS:?Initialize HEASoft first}"; export HEADASNOQUERY=1 HEADASPROMPT=/dev/null
export CALDB=$W/data/caldb CALDBCONFIG=$W/data/caldb/caldb.config CALDBALIAS=$W/data/caldb/alias_config.fits
export PFILES="$W/data/xrism/work/pf_$O;$HEADAS/syspfiles"; mkdir -p $W/data/xrism/work/pf_$O
cd $W/data/xrism/work
RA=287.0589562; DEC=7.0076513
printf 'fk5\ncircle(%s,%s,70")\n' $RA $DEC > src.reg
printf 'fk5\nannulus(%s,%s,110",190")\n' $RA $DEC > bkg.reg
set -x
if [ ! -s src_$O.pha ]; then
rm -f src_$O.pha bkg_$O.pha
xselect <<EOF > xsel_$O.log 2>&1
ws3$O
read event cl_$O.evt .
yes
filter region src.reg
extract spectrum
save spectrum src_$O.pha
clear region
filter region bkg.reg
extract spectrum
save spectrum bkg_$O.pha
exit
no
EOF
fi
[ -s xtd_$O.rmf ] || xtdrmf infile=src_$O.pha outfile=xtd_$O.rmf rmfparam=CALDB clobber=yes > xtdrmf_$O.log 2>&1
[ -s expo_$O.fits ] || xaexpmap ehkfile=$O.ehk gtifile=cl_$O.evt instrume=XTEND badimgfile=$O.bimg pixgtifile=NONE outfile=expo_$O.fits outmaptype=EXPOSURE delta=20.0 numphi=1 stopsys=SKY instmap=CALDB qefile=CALDB contamifile=CALDB vigfile=CALDB clobber=yes > xaexpmap_$O.log 2>&1
[ -s xtd_$O.arf ] || ( time xaarfgen xrtevtfile=raytrace_$RT.fits source_ra=$RA source_dec=$DEC telescop=XRISM instrume=XTEND emapfile=expo_$O.fits regmode=RADEC regionfile=src.reg sourcetype=POINT rmffile=xtd_$O.rmf erange="0.3 18.0 0 0" outfile=xtd_$O.arf numphoton=$NPH minphoton=100 teldeffile=CALDB qefile=CALDB contamifile=CALDB obffile=CALDB fwfile=CALDB onaxisffile=CALDB onaxiscfile=CALDB mirrorfile=CALDB obstructfile=CALDB frontreffile=CALDB backreffile=CALDB pcolreffile=CALDB scatterfile=CALDB imgfile=NONE seed=7 clobber=yes mode=h ) > xaarfgen_$O.log 2>&1
ftgrouppha infile=src_$O.pha outfile=src_${O}_g1.pha grouptype=min groupscale=1 clobber=yes
ls -la src_$O.pha bkg_$O.pha xtd_$O.rmf expo_$O.fits xtd_$O.arf
