"""Verify both projected upper bounds and resulting loss and probability inequalities."""
from fractions import Fraction as Q
from itertools import product
from check_upper import N, D, S, raw, unpack, cost, verify

def main():
    base,denom = verify()
    if (N,D,S)!=(36,10**8,10**10) or base*10**6>=877964*denom:
        raise ValueError("wrong certificate")
    score=raw(unpack())
    sums=[0]*(2*N)
    for k,l in product(range(N),repeat=2):
        if k+l<48:
            continue
        for i,j in product(range(N),repeat=2):
            if i+j+2>k+l:
                continue
            a,b=score(i,j,k,l)
            c,d=score(k,l,i,j)
            sums[k+l]+=max(0,cost(a,b,c,d)-cost(0,0,c,d)-1)
    lower=Q(87697798291547,10**14)
    from lower.lower import calc
    if sum(calc())<=lower:
        raise ValueError("combined lower bound failed")
    print("PASS exact lower menu revenue >",lower)
    for threshold,target,loss,prob in [(54,1914045777432263938082,153,122),(48,7888761159390068651238,3710,3710)]:
        H=Q(threshold,N)
        saving=2*sum(sums[threshold:])
        if saving!=target:
            raise ValueError("unexpected saving")
        gap=lower-Q(877964,10**6)+Q(saving,denom)
        cap=max(1,Q(3,2)*H-1,Q(3,2)*(2-H))
        if gap<=Q(loss,10**6) or gap/cap<=Q(prob,10**6):
            raise ValueError("bound failed")
        print("PASS H =",H,"saving >=",saving,"/",denom,"loss >",loss,"ppm, probability >",prob,"ppm")

if __name__=="__main__":
    main()
