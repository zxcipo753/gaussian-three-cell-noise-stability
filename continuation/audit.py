"""Check the interval chains. With --replay, rebuild and recompute all accepted boxes."""
import argparse,csv,os,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from smooth_cover import check
import smooth_cover
from spectral import operator_upper
ROOT=Path(__file__).resolve().parent
GROUPS=[
 ('bridge',62500,500000,['bridge']),
 ('fixed sharp HS',500000,537700,['upper-hs','original-fine','original-last']),
 ('mixed HS',529000,553000,['mixed-hs','hs-fine','hs-last']),
 ('direct spectrum',546000,566000,['spectral']),
 ('Temple',566000,568800,['temple-cover','temple-fine']),
 ('affine trial',568800,570200,['linear-cover','linear-last','linear-end'])]
def records():
    unique={}
    for title,lo,hi,files in GROUPS:
        rows=[]
        for name in files:
            with open(ROOT/(name+'.csv')) as f:
                for row in csv.DictReader(f):
                    if row['pass']!='1':continue
                    a,b=int(row['lo']),int(row['hi']);v=float(row['bound'])
                    if a>=lo and b<=hi:
                        typ=row.get('test','hs')
                        assert a<b and v<(4 if typ=='hs' else 2)
                        key=(a,b,int(row['scale']),row['mode'],typ)
                        rows.append((a,b,v));unique[key]=(v,name)
        rows.sort()
        assert rows[0][0]==lo and rows[-1][1]==hi
        assert all(x[1]==y[0] for x,y in zip(rows,rows[1:])),(title,rows)
        print(f'{title}: [{lo},{hi}]/1000000, {len(rows)} boxes, maximum {max(v for _,_,v in rows):.17g}',flush=True)
    intervals=sorted((k[0],k[1]) for k in unique)
    end=62500
    for a,b in intervals:
        assert a<=end
        end=max(end,b)
    assert end==570200
    return list(unique.items())
def replay(item):
    (a,b,n,mode,typ),(reported,name)=item
    if name in ('bridge','mixed-hs','upper-hs'):
        h=float(subprocess.check_output([os.environ['RADIAL'],str(a),str(b),str(n),mode],text=True).split()[-1])
    else:
        *_,h,_,_=check((a,b,n,mode,typ))
    assert h<(4 if typ=='hs' else 2), (a,b,n,mode,typ,h)
    return abs(h-reported)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--replay',action='store_true');p.add_argument('--workers',type=int,default=3)
    o=p.parse_args();os.chdir(ROOT);jobs=records()
    if o.replay:
        with tempfile.TemporaryDirectory() as d:
            for var,src in [('RADIAL','radial'),('SMOOTH','smooth')]:
                binary=str(Path(d)/src)
                subprocess.run(['c++','-std=c++20','-O3','-fno-fast-math','-ffp-contract=off',src+'.cpp','-o',binary],check=True)
                os.environ[var]=binary
            with ThreadPoolExecutor(o.workers) as pool:
                errors=list(pool.map(replay,jobs))
            print('replayed',len(errors),'boxes; maximum difference from recorded bound',max(errors),flush=True)
