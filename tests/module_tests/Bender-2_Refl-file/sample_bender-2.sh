#!/bin/sh
[ -z "$V" ] && V=/tmp/vitess/MODULES
[ -z "$P" ] && P=/tmp/vitess/tests/module_tests/Test_Bender-2
[ -z "$L" ] && L=/tmp/vitess7c6a7d8vpipelog
[ -z "${SUFFIX}" ] && SUFFIX="_`uname -s`_`uname -m`"

$V/read_in${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N1 --L${L}01 -f1 -F1 -A$P/bender-2_in.dat -a1.0 -b0.0 -d0.0 -R1 -J0 -I1.0 -C-1 -t0 | \
$V/bender${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N2 --L${L}02 -h5 -H5 -s0.05 -l100 -R186 -b0 -B2 -d0 -e0 -E2 -f0 -i$P/mirr0.dat -m$P/mirr2linear.dat -k$P/mirr0.dat -I$P/mirr0.dat -M$P/mirr2linear.dat -K$P/mirr0.dat -u$P/bender.dat -g0 -c6 -z1 -w1 -r0 -a0 -y0 -o2 -p0 -V0 -t0 | \
$V/compare${SUFFIX} --Z1 --U1.0e-25 --G0 --T0 --B10000 --P$P --N3 --L${L}03 -A$P/bender-2_ref.dat -r1e-5 | \
$V/writeout${SUFFIX} --Z1 --U1.0e-25 --G1 --T0 --B10000 --P$P --N4 --L${L}04 -A$P/bender-2_out.dat -a1 -h0 -f1 -F0 -S0 -I1.0 -c111111111 -C-1 --Fno_file
RES=$?
rm -f $P/result.txt
cat ${L}?? >> $P/result.txt
rm ${L}*
exit $RES
