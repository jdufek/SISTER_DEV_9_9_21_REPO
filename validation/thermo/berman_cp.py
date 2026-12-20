"""Berman (1988) heat capacities (coefficients as in MELTS sol_struct_data.h): Cp = k0 + k1 T^-0.5 + k2 T^-2 + k3 T^-3
(J/mol/K, T in K), per kg, and the ratio cp(T)/cp(Ts) used below the solidus (2026-12-19)."""
import numpy as np
M={'albite':(393.64,-24.155e2,-78.928e5,107.064e7,262.22),'anorthite':(439.37,-37.341e2,0,-31.702e7,278.21),
   'sanidine':(381.37,-19.410e2,-120.373e5,183.643e7,278.33),'quartz':(80.01,-2.403e2,-35.467e5,49.157e7,60.08),
   'diopside':(305.41,-16.049e2,-71.660e5,92.184e7,216.55),'hedenbergite':(307.89,-15.973e2,-69.925e5,93.522e7,248.09),
   'forsterite':(238.64,-20.013e2,0,-11.624e7,140.69),'fayalite':(248.93,-19.239e2,0,-13.910e7,203.77),
   'pargasite':(1267.25,-66.5434e2,-303.787e5,391.353e7,835.8),'phlogopite':(610.37988,-20.83781e2,-215.33008e5,284.1040896e7,417.26),
   'ilmenite':(150.00,-4.416e2,-33.237e5,34.815e7,151.71)}
def cp(n,Tc):
    k0,k1,k2,k3,mw=M[n]; T=np.asarray(Tc,float)+273.15
    return (k0+k1*T**-0.5+k2*T**-2+k3*T**-3)/mw*1000.0
if __name__=='__main__':
    Ts=[25,100,200,300,400,500,600,700,800,900,1000]
    print('J/kg/K'.ljust(13),''.join(f'{t:7d}' for t in Ts))
    for n in M: print(n.ljust(13),''.join(f'{v:7.0f}' for v in cp(n,Ts)))
    print('\nratio to 900 C')
    for n in M: print(n.ljust(13),''.join(f'{v:7.3f}' for v in cp(n,Ts)/cp(n,900)))
