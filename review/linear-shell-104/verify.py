from fractions import Fraction as Q
from math import sin,cos,pi
import csv
bounds=[Q(3,4),(1-Q(50,108)**2)/Q(84,100),Q(150,108)**2-1]
assert max(bounds)<Q(936,1000)
print(bounds)
# pi < 22/7 gives a rational upper bound for E squared
assert 4*Q(22,7)**4*1000 < 625**2
def ratio(x):
 r=.5+x
 F=.001+(x-.5)**2
 return abs(pi*sin(2*pi*x))/(r*F),2*sin(pi*x)**2/(r*r*F)
with open('counterexample.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['x','absA_over_F','absB_over_F'])
 for i in range(10001):w.writerow([i/10000,*ratio(i/10000)])
E,P=map(max,zip(*(ratio(i/10000) for i in range(10001))))
print(E,P,P/E)
assert E<625 and P>=2000
