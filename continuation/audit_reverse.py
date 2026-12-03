"""Replay the numerical barriers and the exact balance of the universal witnesses."""
from pathlib import Path
import os,subprocess,sys,tempfile,hashlib
from verify_trial import check
from lower_hs import lower
from obstruction import eig_lower
root=Path(__file__).resolve().parent
def main():
    os.chdir(root)
    for line in Path('INPUTS.sha256').read_text().splitlines():
        h,name=line.split()
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
    for f,s in [('trial-575.bin',16),('trial-571-dense.bin',32),('trial-571-64.bin',64)]:
        print(f,s,flush=True);check(f,s)
    with tempfile.TemporaryDirectory() as d:
        for src in ('smooth','universal','universal_gauss'):
            subprocess.run(['c++','-std=c++20','-O3','-fno-fast-math','-ffp-contract=off',src+'.cpp','-o',str(Path(d)/src)],check=True)
        block=str(Path(d)/'blocks')
        for r,m,fn,threshold in [(539200,'sharp',lower,4.00170),(554400,'hs-mix',lower,4.00137),
                                 (500000,'D',lambda p:eig_lower(p)[0][0],2.4948),
                                 (571400,'op-fine',lambda p:eig_lower(p)[0][0],2.00035)]:
            subprocess.check_output([str(Path(d)/'smooth'),str(r),str(r),'16',m,block])
            value=fn(block);assert value>threshold
            print(m,r,'lower',value,flush=True)
        for exe,args,threshold in [
            ('universal',[573000,573000,8192,'trial-575.bin'],.0006277),
            ('universal_gauss',[572500,572500,'trial-575.bin'],.00015250),
            ('universal_gauss',[571300,571300,'trial-571-dense.bin',32],.00014606),
            ('universal_gauss',[571110,571110,'trial-571-64.bin',64],.0000030462),
            ('universal_gauss',[571140,571142,'trial-571-64.bin',64],.000067990)]:
            s=subprocess.check_output([str(Path(d)/exe),*map(str,args)],text=True)
            assert float(s.split()[-1])>threshold
            print(s.strip(),flush=True)
if __name__=='__main__':main()
