"""Step 1: a smooth function fitted to the residual of the binaries. Used only to show what happens to other stars if it is subtracted. It is no correction."""
from common import *
import json
from scipy.optimize import least_squares
def hump(p,l,b): return p[1]*np.exp(-.5*(((l-p[2]+180)%360-180)/p[3])**2-.5*((b-p[5])/p[4])**2)
if __name__=='__main__':
    t=load_giants(); k=t.good&(t.f<.08); o=least_squares(lambda p:(t.d[k]-p[0]-hump(p,t.l[k],t.b[k]))/t.s[k],[3,13,185,40,15,0],loss='soft_l1',bounds=([-20,-60,120,8,4,-15],[30,60,250,120,60,15])).x
    p=[round(float(v),2) for v in o]; print('constant, height, longitude, width, width in latitude, latitude',p); json.dump(p,open('out/step1.json','w'))
