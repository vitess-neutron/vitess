#!/bin/sh
[ -z "$V" ] && V=/tmp/vitess/MODULES
[ -z "$P" ] && P=/tmp/vitess/tests/module_tests/Test_Source-ISIS-6
[ -z "$L" ] && L=/tmp/vitess7c81e52vpipelog
[ -z "${SUFFIX}" ] && SUFFIX="_`uname -s`_`uname -m`"
GSL_RNG_SEED=1
export GSL_RNG_SEED
GSL_RNG_TYPE=ran3
export GSL_RNG_TYPE

$V/source${SUFFIX} -S2 -NISIS --Z1 --U1.0e-26 --G0 --T0 --B10000 --P$P --N1 --L${L}01 -R50 -a$P/IsisTS2hydrogen.mod -n1e3 -m1 -M20 -d1 -D200 -w3 -h3 -i0 -s200 -f0 -F20 -X0 -Y0 -V1 -P0 -k0 | \
$V/compare${SUFFIX} --Z1 --U1.0e-25 --G0 --T0 --B10000 --P$P --N2 --L${L}02 -A$P/source-ISIS-6_ref.dat -r1e-5 | \
$V/writeout${SUFFIX} --Z1 --U1.0e-26 --G0 --T0 --B10000 --P$P --N3 --L${L}03 -A$P/source-ISIS-6_out.dat -a1 -h0 -f1 -F0 -S0 -I1.0 -c111111111 -C-1 --Fno_file
RES=$?
rm -f $P/result.txt
cat ${L}?? >> $P/result.txt
rm ${L}*
exit $RES
