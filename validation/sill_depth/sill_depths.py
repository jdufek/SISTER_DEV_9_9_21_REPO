"""sill_depths.py -- depth of each sill top below the ground surface from INTRUSION_LOCATION.
Usage: python3 sill_depths.py JSURF DIR ...   (sill top row jtop; depth = (JSURF - jtop) * 225 m, 0 = top rock row)"""
import sys
import numpy as np
js = int(sys.argv[1])
for d in sys.argv[2:]:
    rows = [l.split() for l in open(f'{d}/INTRUSION_LOCATION') if not l.startswith('#')][1:]
    a = np.array(rows, float)
    jt = a[:, 4]
    dep = (js - jt) * 0.225
    h, e = np.histogram(dep, bins=np.arange(0, 50, 5))
    print(f'{d}: {len(a)} sills in 400 steps; sill top depth {dep.min():.2f}-{dep.max():.2f} km; '
          f'highest top row {int(jt.max())} (JSURF {js}); count per 5 km bin from the surface: {list(h)}')
