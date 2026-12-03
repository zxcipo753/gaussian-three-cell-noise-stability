"""Dyadic subdivision of rational rho slabs. Accept only directed interval bounds."""
import argparse,csv,os,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from spectral import operator_upper

def run(args):
    a,b,mode,filename,depth=args
    # Finer space enclosures near loss of the continuous inequality.
    scale=(512 if a<150000 else 256) if a<440000 else 512
    if mode=='basic' and b>480000:scale=1024
    if mode in ('sharp','hs-mix','op-mix') and a>=522000:scale=1024
    if mode in ('hs-mix','op-mix') and a>=541000:scale=2048
    if mode=='op':scale=512 if a<540000 else 1024
    if depth>=2:scale=max(scale,512)
    if depth>=4:scale=max(scale,1024)
    if depth>=6:scale=max(scale,2048)
    with tempfile.TemporaryDirectory() as d:
        blockfile=Path(d)/'blocks.bin'
        cmd=[os.environ.get('RADIAL','/tmp/ssc-radial'),str(a),str(b),str(scale),'sharp' if mode=='op' else mode]
        if mode in ('op','op-mix'):cmd.append(str(blockfile))
        h=float(subprocess.check_output(cmd,text=True).split()[-1])
        bound=operator_upper(blockfile,h) if mode in ('op','op-mix') else h
    return a,b,mode,scale,h,bound,depth

def main():
    p=argparse.ArgumentParser()
    for k in ['lo','hi','step']:p.add_argument(k,type=int)
    p.add_argument('mode',choices=['basic','sharp','op','D','hs-mix','op-mix'])
    p.add_argument('out')
    p.add_argument('--workers',type=int,default=4)
    o=p.parse_args()
    work=[(a,min(a+o.step,o.hi),o.mode,o.out,0) for a in range(o.lo,o.hi,o.step)]
    with open(o.out,'w',newline='') as f,ThreadPoolExecutor(o.workers) as pool:
        w=csv.writer(f);w.writerow(['lo','hi','mode','scale','hs_squared_upper','bound','depth','pass'])
        while work:
            nextpass=[]
            for a,b,mode,scale,h,v,depth in pool.map(run,work):
                ok=v<(2 if mode in ('op','op-mix') else 4)
                w.writerow([a,b,mode,scale,h,v,depth,int(ok)]);f.flush()
                if not ok and b-a>1 and depth<7:
                    m=(a+b)//2
                    nextpass.extend([(a,m,mode,o.out,depth+1),(m,b,mode,o.out,depth+1)])
            print('refinements',len(nextpass),flush=True)
            work=nextpass
if __name__=='__main__':main()
