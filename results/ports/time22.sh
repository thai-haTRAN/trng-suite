B=/home/claude/refcode/SP800-90B_EntropyAssessment/bin/truerand_8bit.bin
w(){ name=$1; shift; s=$(date +%s.%N); "$@" > time_$name.log 2>&1; rc=$?; e=$(date +%s.%N); echo "$name rc=$rc wall=$(echo "$e-$s"|bc)" >> times22.txt; }
rm -f times22.txt
cd /home/claude/sts/sts-2.1.2/sts-2.1.2 && w sts212 bash -c "printf '0\n$B\n1\n0\n8\n1\n' | OMP_NUM_THREADS=1 ./assess 1000000"
cd /tmp && rm -rf s3t && mkdir s3t && w stsv3 /home/claude/ports/arcetri_sts/src/sts -F r -i 8 -S 1000000 -T 1 -w /tmp/s3t $B
cd /home/claude/ports_bench
w suite python3 /home/claude/newcode/trng_suite.py $B --parts 22 --max-seq 8 --json /tmp/suite22.json
for p in dj nistrng stevenang; do w $p python3 run_port22.py $p $B bin 8 tim_$p.json; done
