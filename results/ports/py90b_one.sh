# usage: py90b_one.sh NAME TIMEOUT_S script args...
P=/home/claude/ports/nist90b_py/python
name=$1; to=$2; shift 2; cd $P
s=$(date +%s.%N); timeout $to python3 "$@" > /home/claude/ports_bench/py90b_$name.log 2>&1; rc=$?; e=$(date +%s.%N)
echo "$name rc=$rc t=$(echo "$e-$s"|bc)" >> /home/claude/ports_bench/py90b_times.txt
