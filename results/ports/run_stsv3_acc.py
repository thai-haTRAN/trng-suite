import subprocess, os, json, tempfile
D='/home/claude/sts/sts-2.1.2/sts-2.1.2/data'; S='/home/claude/ports/arcetri_sts/src/sts'
names={'DFT':'FFT'}
for d in ['pi','e','sqrt2','sqrt3','sha1']:
    w=tempfile.mkdtemp()
    fmt = 'r' if d=='sha1' else 'a'
    subprocess.run([S,'-F',fmt,'-i','1','-S','1000000','-T','1','-s','-w',w,f'{D}/data.{d}'],capture_output=True)
    res=dict(port='stsv3',file=d,tests={})
    for t in os.listdir(w):
        f=os.path.join(w,t,'results.txt')
        if os.path.isfile(f):
            p=[float(x) if x!='__INVALID__' else float('nan') for x in open(f).read().split()]
            res['tests'][names.get(t,t)]=dict(t=0,p=[p],err=None)
    json.dump(res,open(f'acc_stsv3_{d}.json','w'),indent=1)
