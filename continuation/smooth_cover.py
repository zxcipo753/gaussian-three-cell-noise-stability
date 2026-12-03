"""Continuous interval cover with validated quadrature and optional eigenvalue bounds."""
import argparse,csv,os,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from spectral import operator_upper
from smooth_temple import upper

def check(job):
    a,b,scale,mode,typ=job
    with tempfile.TemporaryDirectory() as d:
        block=Path(d)/'blocks'
        cmd=[os.environ.get('SMOOTH','/tmp/ssc-smooth'),str(a),str(b),str(scale),mode,str(block)]
        h=float(subprocess.check_output(cmd,text=True).split()[-1])
        v=h if typ=='hs' else (upper(cmd,block,h,improve=typ=='linear') if typ in ('temple','linear') else operator_upper(block,h))
    return a,b,mode,scale,h,v,typ,int(v<(4 if typ=='hs' else 2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('lo','hi','step','scale'):p.add_argument(k,type=int)
    p.add_argument('mode');p.add_argument('type',choices=['hs','spectral','temple','linear']);p.add_argument('out')
    p.add_argument('--workers',type=int,default=5)
    o=p.parse_args()
    jobs=[(a,min(o.hi,a+o.step),o.scale,o.mode,o.type) for a in range(o.lo,o.hi,o.step)]
    with ThreadPoolExecutor(o.workers) as pool,open(o.out,'w',newline='') as f:
        w=csv.writer(f);w.writerow(['lo','hi','mode','scale','hs_squared_upper','bound','test','pass'])
        while jobs:
            nxt=[]
            for row in pool.map(check,jobs):
                w.writerow(row);f.flush()
                a,b=row[:2]
                if not row[-1] and b-a>10:
                    m=(a+b)//2
                    nxt.extend([(a,m,o.scale,o.mode,o.type),(m,b,o.scale,o.mode,o.type)])
            jobs=nxt
