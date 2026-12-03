import sys,tempfile,subprocess
from pathlib import Path
from temple import temple
with tempfile.TemporaryDirectory() as w:
 p=Path(w)/'block'
 args=sys.argv[1:]
 h=float(subprocess.check_output(['/tmp/ssc-radial',*args,str(p)],text=True).split()[-1])
 print(*args,h,temple(args,p,h),flush=True)
