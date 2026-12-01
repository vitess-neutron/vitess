#!/bin/sh
[ -z "$V" ] && V=/tmp/vitess/MODULES
[ -z "$P" ] && P=/tmp/vitess/tests/module_tests/Test_Source-ESS-8
[ -z "$L" ] && L=/tmp/vitess7c85b13vpipelog
[ -z "${SUFFIX}" ] && SUFFIX="_`uname -s`_`uname -m`"
GSL_RNG_SEED=1
export GSL_RNG_SEED
GSL_RNG_TYPE=ran3
export GSL_RNG_TYPE

$V/source${SUFFIX} -S3 --Z1 --U1.0e-26 --G0 --T0 --B10000 --P$P --N1 --L${L}01 -v6 -R14 -p2.857 -NESS -L2.0 -E2.0 -a$P/EssButterflyS11_user.mod -n1e3 -l1 -m1 -t0 -M10 -T10 -d1 -b0.0 -c0.0 -y0.5 -z0.5 -D200 -w2 -h2 -u5.0 -U0.0 -BS11 -s200 -X0 -Y0 -V1 -P0 -A0 -k0 | \
$V/compare${SUFFIX} --Z1 --U1.0e-25 --G0 --T0 --B10000 --P$P --N2 --L${L}02 -A$P/source-ESS-8_ref.dat -r1e-5 | \
$V/writeout${SUFFIX} --Z1 --U1.0e-26 --G0 --T0 --B10000 --P$P --N3 --L${L}03 -A$P/source-ESS-8_out.dat -a1 -h0 -f1 -F0 -S0 -I1.0 -c111111111 -C-1 --Fno_file
RES=$?
rm -f $P/result.txt
cat ${L}?? >> $P/result.txt
rm ${L}*
exit $RES
