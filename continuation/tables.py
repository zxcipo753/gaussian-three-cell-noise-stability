"""Export rigorous positive Laplace and exponential enclosures for the radial verifier."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'half'))
import certify as c
c.BASIC=True
c.COARSE,c.FINE=c.exp_tables()
grid,tables=c.make_tables()
with open('tables.bin','wb') as out:
    for t in (c.COARSE,c.FINE):
        t.lo.tofile(out);t.hi.tofile(out)
    np.array([len(grid)],dtype=np.int32).tofile(out)
    grid.tofile(out)
    for t in tables:
        t.lo.tofile(out);t.hi.tofile(out)
    np.array(c.bounds((9-c.iv.sqrt(3)*c.iv.pi)/(4*c.iv.pi**2))).tofile(out)
