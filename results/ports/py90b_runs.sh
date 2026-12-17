P=/home/claude/ports/nist90b_py/python; B=/home/claude/refcode/SP800-90B_EntropyAssessment/bin
run(){ name=$1; shift; s=$(date +%s.%N); timeout 10800 python3 "$@" > py90b_$name.log 2>&1; rc=$?; e=$(date +%s.%N); echo "$name rc=$rc t=$(echo "$e-$s"|bc)"; }
cd $P
run noniid_1bit noniid_main.py $B/truerand_1bit.bin 1 -v
run noniid_8bit noniid_main.py $B/truerand_8bit.bin 8 -v
run restart_8bit restart.py $B/truerand_8bit.bin 8 7.0 -v
run iid_1bit iid_main.py $B/truerand_1bit.bin 1 -v
run iid_8bit iid_main.py $B/truerand_8bit.bin 8 -v
