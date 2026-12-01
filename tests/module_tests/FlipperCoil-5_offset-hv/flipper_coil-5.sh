#!/bin/sh
[ -z "$V" ] && V=/tmp/vitess/MODULES
[ -z "$P" ] && P=/tmp/vitess/tests/module_tests/Test_FlipperCoil-5
[ -z "$L" ] && L=/tmp/vitess7b83a0dvpipelog
[ -z "${SUFFIX}" ] && SUFFIX="_`uname -s`_`uname -m`"

$V/read_in${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N1 --L${L}01 -f1 -F1 -A$P/flipper_coil-5_in.dat -a1.0 -b0.0 -d0.0 -R1 -J0 -I1.0 -C-1 -t0 | \
$V/flipper_coil${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N2 --L${L}02 -k5 -l0 -m0 -y0 -i0.1 -j0.1 -X10 -Y10 -V10 -G0 -H3.01327 -t0.005 -N10 -p10 -r0 -s0 | \
$V/compare${SUFFIX} --Z1 --U1.0e-25 --G0 --T0 --B10000 --P$P --N3 --L${L}03 -A$P/flipper_coil-5_ref.dat -r1e-5 | \
$V/writeout${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N4 --L${L}04 -A$P/flipper_coil-5_out.dat -a1 -h0 -f1 -F0 -S0 -I1.0 -c111111111 -C-1 --Fno_file
RES=$?
rm -f $P/result.txt
cat ${L}?? >> $P/result.txt
rm ${L}*
exit $RES
