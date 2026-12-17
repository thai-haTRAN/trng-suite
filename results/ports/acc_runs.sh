D=/home/claude/sts/sts-2.1.2/sts-2.1.2/data
for p in stevenang nistrng dj; do
 for d in pi e sqrt2 sqrt3 sha1; do
  fmt=ascii; [ $d = sha1 ] && fmt=bin
  timeout 7200 python3 run_port22.py $p $D/data.$d $fmt 1 acc_${p}_$d.json > acc_${p}_$d.log 2>&1
  echo "$p $d $?"
 done
done
