"""BIC upper by an upward rounding of the iid radial score. Exact integers."""
from fractions import Fraction as F
def upper(n,m,K=2048):
    counts=[0]*(K+1)
    for i in range(1,K+1):
        mass=i**m-(i-1)**m
        # g(i/K) = max(0,((m+1)*i**m-K**m)/(m*K*i**(m-1)))
        a=max(0,(m+1)*i**m-K**m); b=m*K*i**(m-1)
        counts[(a*K+b-1)//b]+=K*mass
        if m>1:
            for j in range(1,K+1):
                counts[(a*j+b-1)//b]+=(m-1)*mass
    tot=m*K**(m+1)
    assert sum(counts)==tot
    z=cdf=0
    for t in counts[:-1]:
        cdf+=t;z+=tot**n-cdf**n
    return F(m*z,K*tot**n)
if __name__=='__main__':
    for n,m in [(2,2),(2,3),(3,2),(3,3)]:
        sep=m*(n-1+F(1,2**n))/(n+1)
        lb=sep+(m//2)*F(1,4**(n-2))*(F('.87697798291547')-F(5,6))
        ub=upper(n,m)
        print(n,m,'separate',sep,'lower',lb,'BIC upper',ub,'floor and ceiling in millionths',int(10**6*lb),-(-10**6*ub//1))
