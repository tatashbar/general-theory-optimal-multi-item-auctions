import scipy.optimize as so
import numpy as np
A=2/3
def G(x):return 5/6+3*x*x/4
xx,ww=np.polynomial.legendre.leggauss(10)
def J(a,b,f):return (b-a)/2*sum(w*f((a+b+(b-a)*x)/2) for x,w in zip(xx,ww))
def R(P,B,C):
    return P*(1-P)*(C-P)+B*(1-B)*(C-B)+C*((1-C+P)*(1-C+B)-(P+B-C)**2/2)
def score(params,pr=False):
    kappa,q,b0=params
    d=G(kappa)-kappa
    c,T,u=d-q,kappa+q,1-q
    b=A+c
    L=b0-A
    D=3*q*q/4-d+.5
    def low(z):return min(z,2*d-z)*R(max(A,z-c),max(A,z-c),max(b0,z))/2
    def middle(t):
        m,r=max(c,G(t-q)-t),b-t
        return m*R(A,m+q,t+m)+J(m,r,lambda y:R(A,y+q,t+y))+J(r,d,lambda y:R(t+y-c,y+q,t+y))+J(d,t,lambda y:R(t+q,y+q,t+y))
    def high(t):
        r,l=min(d,1+c-t),min(t,u)
        return c*R(t,d,t+c)+J(c,r,lambda y:R(t+y-c,y+q,t+y))+J(r,d,lambda y:R(1,y+q,t+y))+J(d,l,lambda y:R(l+q,y+q,t+y))+J(l,t,lambda y:R(1,1,t+y))
    cuts=[0,d,b0,b,2*d]
    base=4*(sum(J(a,e,low) for a,e in zip(cuts,cuts[1:]))+J(d,T,middle)+J(T,A,middle)+J(A,u,high)+J(u,1,high))
    det=4*J(T,A,lambda t:(b0-t)*(t+c-G(t-q))**2)
    a=lambda x:-2*D*L-(3*x*q-9*x*x/8)*(c-L)
    X=so.brentq(a,0,.105)
    def gain(x):
        w=L-1.5*x*q+9*x*x/8
        y=a(x)/(w+(w*w+1.5*x*a(x))**.5)
        return a(x)*y-w*y*y-.5*x*y**3
    both=4*J(0,X,gain)
    if pr: print(params,'d c T D X',d,c,T,D,X,base,det,both,base+det+both)
    return -(base+det+both)
z=[.442812,.189791,.861929]
score(z,True)
r=so.minimize(score,z,method='Nelder-Mead',options={'xatol':1e-8,'initial_simplex':[z,[.442,.189791,.861929],[.442812,.19,.861929],[.442812,.189791,.861]]})
score(r.x,True)
