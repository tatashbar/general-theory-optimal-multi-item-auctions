"""Exact auxiliary algebra for Auction_Local_Certificate.tex (Python 3, SymPy).
These checks do not test the measure-theoretic or feasibility arguments.
"""
import sympy as sp

A = sp.Rational(2, 3)
P, B, C, k, t, u, e, c, x = sp.symbols("P B C k t u e c x", real=True)
L = (2 - sp.sqrt(2))/3

def check(name, difference):
    assert sp.simplify(difference) == 0, (name, difference)
    print("PASS", name)

# Revenue from the three cells of a discounted menu.
def revenue(P, B, C):
    return (P*(1-P)*(C-P) + B*(1-B)*(C-B)
            + C*((1-C+P)*(1-C+B)-(P+B-C)**2/2))

F = revenue(P,B,C)
check("first price derivative", sp.diff(F,P)-(2-3*P)*(C-P))
check("second price derivative", sp.diff(F,B)-(2-3*B)*(C-B))
check("joint cut at constant upgrade",
      -sp.diff(revenue(P,B,k+B),B)
      -(2*B-1+(3*k-2)*(P-k)+3*(P-k)**2/2))
check("separate menu", revenue(P,B,P+B)-P*(1-P)-B*(1-B))
check("separate gain excess at width one", 2*t-1-(3*t-2)-(1-t))
check("smoothing density error for 0 < e < 1",
      e*(1-1/(1+e))+(1-e)*(1/(1-e**2)-1)-2*e**2/(1+e))
check("first singleton tilt", sp.integrate((1-3*(1-P))*(x-c),(x,c,u))
      -(3*P-2)*(u-c)**2/2)
check("illustrative schedule derivative", sp.diff(t+(t-c)*(1-t)/2,t)
      -((1+c)/2+(1-t)))
G = sp.Rational(5,6)+3*k**2/4
check("pure C derivative", sp.diff(revenue(A,C-k,C),C)-2*(G-C))
check("completing the square", revenue(A,C-k,C)-revenue(A,G-k,G)+(C-G)**2)
check("pure optimized derivative", sp.diff(revenue(A,G-k,G),k)+k*(2-3*(G-k)))
check("minimum second price", G-k-sp.Rational(1,2)-3*(A-k)**2/4)
check("lower endpoint of pure upgrade", G.subs(k,L)-L-A)
check("pure comparison with separate sale at half",
      revenue(A,A,A-u+A)-A*(1-A)-sp.Rational(1,4)
      -(-u**3/2+u/3-sp.Rational(1,36)))
check("strict endpoint gap", (-u**3/2+u/3-sp.Rational(1,36)).subs(u,sp.Rational(1,12))
       +sp.Rational(1,3456))

# Boundary, propagation, common conditional prices and one-sided comparison.
v,w,z,h,d = sp.symbols("v w z h d", real=True)
half,third = sp.Rational(1,2),sp.Rational(3,2)
check("cut derivative at k=A",
      (1-2*B+(1-sp.Rational(3,2)*P)*(P-k)+(P-k)**2).subs(k,A)
      -(1-2*B-(P-A)**2/2))
check("equal singleton bundle derivative",
      sp.diff(revenue(A,A,C),C)-(1-2*(C-A)+third*((C-A)**2-A**2)))
check("residual plateau comparison",
      (w-A)*u-(v-A)*(u+w-v)-(w-v)*(u-(v-A)))
check("triangle centroid ratio", (z**3-w**3)/(3*(z**2-w**2))
      -(z**2+z*w+w**2)/(3*(z+w)))
alpha=(sp.sqrt(3)-1)/2
check("width bound root", 2*alpha**2+2*alpha-1)
check("upper endpoint for width comparison",
      alpha-sp.sqrt(2)/4-(2*sp.sqrt(3)-2-sp.sqrt(2))/4)
W=z*sp.sqrt(1+third*v-z)
check("integrated allocation reduction",
      (sp.integrate(third*(x-v)**2,(x,0,z))
       +sp.integrate(third*(z-v)**2+2*(x-z),(x,z,W)))/W
      -third*(z-v)**2-2*(W-z))
check("reduced price bound", (2*(G-k-B)).subs(k,A+v-z)
      -third*(z-v)**2-2*(W-z)-2*(half+z-W-B))
check("monotone in z", W.diff(z)-(1+third*v-third*z)/sp.sqrt(1+third*v-z))
check("common separation derivative",
      2*(sp.integrate(x-half,(x,half,c))+(1-c)*(c-half))-(c-half)+(c-half)**2)
check("second separation derivative",
      3*(sp.integrate(x-c,(x,c,A))+(1-A)*(A-c))-(A-c)-third*(A-c)**2)
check("separation endpoint", (third*A*(A-c)**2-(c-half)**2).subs(c,sp.Rational(7,12)))
critical=(2+sp.sqrt(22))/6
check("maximal discounted reduction root", (third+2*x-3*x**2).subs(x,critical))
check("joint cut lower bound",
      -(third*(k-A)+d/2)*d+(3*k-2)*d+third*d**2-(third*(k-A)*d+d**2))
for name,expr in [
    ("boundary 0.47329",half-(sp.sqrt(sp.Rational(7,6))-1)/3-sp.Rational(47329,100000)),
    ("discounted 0.47047",half-(third-critical**2)*(critical-1)-sp.Rational(47047,100000)),
    ("strict discrepancy height",alpha-sp.sqrt(2)/4),
    ("one half vs L",half-L)]:
    assert sp.simplify(expr).is_positive is True, name
    print("PASS",name)

# The integral for the premium branch uses the actual singleton
# sections and the rectangle [P+d,1] x [B+d,1].
premium=(P*(B*(1-P)+d*(1-P)-d**2/2)
         +B*(P*(1-B)+d*(1-B)-d**2/2)
         +(P+B+d)*(1-P-d)*(1-B-d))
check("premium continuation",premium-revenue(P,B,P+B+d)-d**3/2)
import itertools
p1,p2,b1,b2,c1,c2=sp.symbols("p1 p2 b1 b2 c1 c2")
for ix,(ps,bs,cs) in enumerate(itertools.product([0,1],repeat=3)):
    low=[(p1,p2)[ps],(b1,b2)[bs],(c1,c2)[cs]]
    high=[(p1,p2)[1-ps],(b1,b2)[1-bs],(c1,c2)[1-cs]]
    diff=(revenue(*low)+revenue(*high)-revenue(p1,b1,c1)-revenue(p2,b2,c2))
    for s,m,n in [(ps,p1,p2),(bs,b1,b2)]:
        if s!=cs:
            diff-=(m-n)*(c2-c1)*(2-third*(m+n))
    check("price sorting pattern %d"%ix,diff)

assert (alpha-sp.Rational(73,200)).is_positive is True
print("PASS", "strict lower bound for alpha")
for endpoint in [sp.Rational(1,6),sp.Rational(7,18)]:
    assert half+3*endpoint**2/4-sp.Rational(73,200)*endpoint < sp.Rational(17,36)
    print("PASS", "common menu endpoint",endpoint)


def high_tests():
    import sympy as s
    x,k,z,h,d,B=s.symbols("x k z h d B")
    third=s.Rational(3,2)
    A=s.Rational(2,3)
    check=lambda f: s.factor(f)==0
    assert check(3*(d**2/2+d*(1-A))-d-third*d**2)
    print("PASS high upgrade branch gain")
    assert check(s.integrate(3*(z-x)*x/(z+h),(x,0,z))-z**3/(2*(z+h)))
    print("PASS high upgrade integral")
    assert check(1-k+(3*k-2)*(s.Rational(17,32)+(1-k)/2)+(1-k)**2/2-s.Rational(19,32)*k+(k-s.Rational(3,4))**2)
    print("PASS high upgrade majorant")
    assert check(A-1/(4*s.Rational(48,19))-s.Rational(109,192))
    print("PASS common level 109/192")
    D=s.Rational(19,192)
    r=3*(s.integrate((1-A-x)*x,(x,0,D))+s.integrate((1-A-x)*D,(x,D,1-A)))/D**2
    assert r==s.Rational(9001,7296)<s.Rational(5,4)
    print("PASS strict premium bound")
high_tests()


def inverse_tests():
    """Exact algebra used in the generalized inverse comparison."""
    import sympy as sp
    P,B,C,l,M,t,a,D,z,e=sp.symbols("P B C l M t a D z e")
    A=sp.Rational(2,3)
    F=P*(1-P)*(C-P)+B*(1-B)*(C-B)+C*((1-C+P)*(1-C+B)-(P+B-C)**2/2)
    def check_newrange(name,expr):
        assert sp.factor(expr)==0
        print("PASS",name)
    for I in (0,1):
        left=(F.diff(C)+I*F.diff(B)).subs(C,M+l)+(3*t-2)*(B-l)
        right=1-2*B+3*(B-l)**2/2+(M+l-B)*(3*B-2)*(1-I)-(3*M-2)*(P-M)-3*(P-M)**2/2+3*(t-M)*(B-l)
        check_newrange("generalized inverse gain branch %d"%I,left-right)
    check_newrange("inactive cut lower bound",2*a-sp.Rational(1,2)-2*D+3*D**2/2-(3*a-2)*D-(2*a-sp.Rational(1,2)-3*a**2/2+3*(D-a)**2/2))
    base=1-2*B+3*(B-l)**2/2
    check_newrange("second price excess",(base+(M+l-B)*(3*B-2)).subs({M:A+z,B:A+a})-base.subs(B,A)-3*z*a+3*a**2/2)
    check_newrange("small z completion",3*z*e+3*e**2/2+3*(l**2-z**2)/2-(3*e**2+3*l**2/2-3*(z-e)**2/2))
    d0=(3-sp.sqrt(5))/6
    check_newrange("lower root",sp.Rational(1,3)-3*d0+3*d0**2)

inverse_tests()


# Exchange comparisons and the fixed-point bound
def exchange_tests():
    from sympy import Rational as Q
    P,B,C,k,d,a,b,z,l,w,t,U,R,g,f,v,theta = sp.symbols(
        'P B C k d a b z l w t U R g f v theta')
    F=revenue(P,B,C)
    check("paired exchange difference", (3*b-2)*U*R-(3*a-2)*U*R-3*(b-a)*U*R)
    check("joint marginal cost",(-F.diff(P)-F.diff(C)).subs(C,k+B)
          -(2*k-1+3*(P-k)*(k+B-P)+Q(3,2)*(P-k)**2))
    check("joint rate convex endpoint", (1-l)*(3*l-2)+Q(3,2)*(1-l)**2
          -Q(1,6)+Q(3,2)*(l-A)**2)
    check("price pressure factor at A", 3*R*U/(2*A-Q(5,6)-(3*A-2)*U)-6*R*U)
    check("G(k) minus k", Q(5,6)+3*k**2/4-k-Q(1,2)-3*(A-k)**2/4)
    check("central contact sum at upper endpoint",
          A+Q(7,12)-sp.sqrt(2*A*Q(7,12)-A)-Q(11,12))
    check("upgrade bootstrap root",Q(1,3)-2*L+Q(3,2)*L**2)
    check("upgrade bootstrap square",3*z*a-Q(3,2)*a**2-Q(3,2)*(z**2-(z-a)**2))
    assert Q(1,48)+3*Q(1,48)**2<16*Q(1,48)
    print("PASS endpoint margin")
    def chord(fun, amp):
        return (fun((1-theta)*g+theta*f)-(1-theta)*fun(g)-theta*fun(f)
                -amp*theta*(1-theta)*(g-f)**2)
    check("threshold chord interior",chord(lambda q:1-q-Q(3,2)*(1-q)**2,Q(3,2)))
    check("threshold chord top",chord(lambda q:(1-q)**2/2,-Q(1,2)))
    check("threshold cancellation",3*(1-A)-1)
    check("taper first integral",3*sp.integrate(t*(z-t),(t,0,z))-z**3/2)
    check("taper clipped integral",3*sp.integrate((t-d)*(z-t),(t,d,z))-(z-d)**3/2)
    check("taper second integral",3*(w*sp.integrate(t,(t,0,w))+w**2*(1-U-w))
          -3*w**2*(1-U)+Q(3,2)*w**3)
    check("upper pure revenue",revenue(A,B,A+B-d)-A*(1-A)-Q(1,4)
          -(d/3-d**3/2-Q(3,2)*(A-B)*d**2-(B-Q(1,2))**2))
    check("upper pure squared gap",Q(3,2)*(sp.integrate(t**2,(t,0,d))+(A-B)*d**2)
          -d**3/2-Q(3,2)*(A-B)*d**2)
    check("limiting height comparison",(a+d)**3+a**2*(1-a-3*d)-a**2-3*a*d**2-d**3)
    v=Q(17,200)
    assert v/3-Q(1,36)-v**3 < 0 and Q(1,3)-3*v**2>0 and 1-3*v>0
    print("PASS sign and monotonicity at 17/200")
    check("limiting height endpoint", A-v-Q(349,600))
    check("equal second price estimate",2*(d/3-(2-3*(B-d))*d**2+2*d**3)
          -(2*d/3-2*(2-3*B)*d**2-2*d**3))
exchange_tests()

# Boundary exchange. Check exact expressions and deterministic integration
# on rational monotone examples with jumps and plateaus. The analytical
# proof of (F.43) applies to arbitrary monotone schedules.
def boundary_tests():
    from sympy import Rational as Q
    l,h,d,w,eta,c,v,z,r,t,x,m=sp.symbols("l h d w eta c v z r t x m")
    areas=(1-l-d)*(w-eta)+(1-h-d)*(eta-d)
    check("two interior rectangles",areas-((1-l)*w-(h-l)*eta-d*(w+1-h-d)))
    check("summed first cost",w-3*areas-((3*l-2)*w+3*(h-l)*eta+3*d*(w+1-h-d)))
    check("upper price rise bound",c-h-3*(1-v)*(c-v)-((3*v-2)*(c-v)+(v-h)))
    check("lower price crossing weight",3*sp.integrate(v-A,(v,l,t))-((3*l-2)*(t-l)+Q(3,2)*(t-l)**2))
    check("paired net gain density",(3*t-2)*r**2-(3*l-2)*r**2-3*(t-l)*r**2)
    check("flat inverse mean",sp.integrate(t-l,(t,l,l+m))-m**2/2)
    check("tilted height inequality", (c+x-l+z*(r-w)-(2*x-l+r)).subs(c,h+w)
          -(h-x-(1-z)*(r-w)))
    for label,schedule in [
        ("distinct", [Q(i,24) for i in range(12)]),
        ("flat", [Q(i//4,6) for i in range(12)]),
        ("jump", [Q(i//3,6)+Q(i%3,80) for i in range(12)])]:
        mid=Q(1,4)
        rad=Q(1,6)
        tent=[max(0,rad-abs(s-mid)) for s in schedule]
        shifts=[[s+sgn*u for s,u in zip(schedule,tent)] for sgn in (-1,0,1)]
        assert all(q==sorted(q) for q in shifts)
        edges=sorted(set([mid-rad,mid+rad]+sum(shifts,[])))
        mass=sum(tent)/12
        moment=sum((2*i+1)*u for i,u in enumerate(tent))/288
        lo=hi=first=0
        for a,b in zip(edges,edges[1:]):
            probe=(a+b)/2
            if not mid-rad<probe<mid+rad: continue
            minus,base,plus=[Q(sum(1 for e in line if e<probe),12) for line in shifts]
            lo+=(base-plus)*(b-a)
            hi+=(minus-base)*(b-a)
            first+=(base**2-plus**2)*(b-a)/2
        assert lo==hi==mass and first==moment
        print("PASS exact crossing identity for",label,"test levels")
boundary_tests()

def propagation_tests():
    Q = sp.Rational
    p, beta, y, eta, w, a = sp.symbols("p beta y eta w a", real=True)
    check("tilt and surcharge cancellation",
          (x-p+beta*(y-(w+P-p)))-(x-p-beta*(P-p)+beta*(y-w)))
    net = (w-z)-3*((1-p-z)*(w-eta)+(1-P-z)*(eta-z))
    check("two raised planes and edge derivative",
          net - (3*(p+z)-2)*(w-z)-3*(P-p)*(eta-z))
    check("difference of matched crossing rates",
          (3*t-2)*w*y-(3*p-2)*w*y-3*(t-p)*w*y)
    check("crossed price primitive",
          sp.integrate((3*x-2)*(C-x),(x,p,P))
          -revenue(p,B,C)+revenue(P,B,C))
    check("premium joint cut rate",
          -sp.diff(premium,B)-(2*B-1-(3*P-2)*d-Q(3,2)*d**2))
    check("premium correction cap",
          (1-P)*(3*P-2)+Q(3,2)*(1-P)**2-Q(1,6)+Q(3,2)*(P-A)**2)
    check("crossing tilt derivative",3*(1-B)*(a-x)-(a-x)-3*(a-x)*(A-B))
    check("height at contact",A+Q(109,192)-1-Q(15,64))
    assert Q(15,64)>L
    print("PASS positive height margin above L")
    check("discount separation rate margin",2*(Q(109,192)-Q(1,32))-1-Q(1,16)-Q(1,96))
    check("contact schedule minimum",
          B+Q(48,19)*(A-B)**2-Q(109,192)-Q(48,19)*(B-Q(15,32))**2)
    check("simultaneous comparison transition",
          (1/(1-(1-1/(6*w**2))))-6*w**2)
    # The high-side bundle rise with a reverse singleton cut.
    m = A+z
    s = t+u
    v = t-A
    lam = Q(1,12)-Q(3,4)*v**2+Q(3,2)*v*z
    combined = sp.diff(F,C)+(3*t-2)*(B-C+m)
    base = Q(1,3)-2*u+Q(3,2)*(u**2-(t-m)**2-(P-A)**2+z**2)
    check("global combined rate at B=A",combined.subs({B:A,C:s})-base)
    check("global rate below A",(combined+sp.diff(F,B)).subs({B:A+a,C:s})
          -base+3*u*a-Q(3,2)*a**2)
    check("global rate above A",combined.subs({B:A+a,C:s})-base-3*v*a+Q(3,2)*a**2)
    check("global bound using P=1",base.subs(P,1)-Q(3,2)*u**2-2*(lam-u))
    check("global bound using P=s",base.subs(P,s)-Q(1,3)+3*t*u+3*v*(t-m))
    check("first target derivative",sp.diff(t+lam,t)-1+Q(3,2)*(t-m))
    check("unclipped second target",
          t+(Q(1,9)-v*(t-m))/t-(A+m+(Q(1,9)-A*m)/t))
    check("global quadratic cutoff",Q(1,3)-2*Q(3,25)-6*Q(3,25)**2-Q(13,1875))
    check("margin on initial range",lam.subs({t:Q(5,6),z:0})-Q(1,16))
    # Bundle comparison close to the monopoly minimum.
    j, k = sp.symbols("j k", real=True)
    costs = [
        -Q(3,2)*c**2+4*c-Q(7,3),
        2*c-Q(3,2)*j**2-Q(5,3),
        2*c-Q(3,2)*k**2-Q(5,3),
        Q(3,2)*(c**2-j**2-k**2)-1]
    for n,(pp,bb) in enumerate([(A,A),(A,c-j),(c-k,A),(c-k,c-j)]):
        check("sum comparison marginal cost branch "+str(n+1),
              -sp.diff(revenue(pp,bb,c),c)-costs[n])
    check("one cap meets two caps",costs[1].subs(j,c-A)-costs[0])
    check("zero caps meet one cap",costs[3].subs(k,c-A)-costs[1])
    check("stationary monopoly bundle",costs[0].subs(c,A+L))
    check("monopoly no-sale area",((A+L)**2-2*L**2)/2-Q(1,3))
    check("fixed-bundle premium derivative",
          sp.diff(premium,P)-sp.diff(premium,d)-(B+d)*(2-3*P)+Q(3,2)*d**2)
    check("premium corner cut rate",
          -sp.diff(premium,d)-(2*(P+B+2*d)-1-3*(P+d)*(B+d)))
    check("pure interpolation coefficient",Q(1,2)*Q(1,2)*Q(3,2)-Q(3,8))
propagation_tests()


def near_floor_tests():
    m, e, s, u, x, g, n, eta = sp.symbols("m e s u x g n eta", positive=True)
    q = A+L
    def rate(x):
        return sp.sqrt(2)*x-sp.Rational(3,2)*x**2
    check("central sum marginal cost",
          -sp.diff(F,C).subs({P:A,B:A,C:q+s})-rate(s))
    check("noncentral sum marginal cost",
          -sp.diff(F,C).subs(C,q+s)-rate(s)
          -sp.Rational(3,2)*((A-P)**2+(A-B)**2))
    check("level comparison decomposition",
          (2*m-q-s)*rate(u)-(2*m-q-u)*rate(s)
          -((2*m-q-s)*(rate(u)-rate(s))+(u-s)*rate(s)))
    check("price separation factor", (2*m-q)/2*(8/(2*m-q))*s*e-4*s*e)
    check("relative price deficit", (s-s/(1+x))/s-x/(1+x))
    check("short interval choice of eta squared",
          ((g+s*g**2/n)*g/s)*(s/g)**2-s-s**2*g/n)
    check("normalized extra cost of the fixed-bundle correction",
          s*(g/eta)*g**2/(g*n)-s*g**2/(eta*n))
    check("jump count exponent",g/(4*s**2*g)*(g/s)-g/(4*s**3))
near_floor_tests()


def exact_sum_tests():
    R=sp.Rational
    delta,a,z,D,v,f,m=sp.symbols('delta a z D v f m', real=True)
    check("one-sided response at fixed first upgrade",
          revenue(A,B-delta,k+B-delta)-revenue(A,B,k+B)
          -2*(k+B-G)*delta+delta**2)
    check("loss when the bundle floor binds",
          revenue(A,G-k+delta,G+delta)-revenue(A,G-k,G)+delta**2)
    kap=A-sp.sqrt(4*(m-R(1,2))/3)
    check("upgrade at a putative threshold contact", G.subs(k,kap)-kap-m)
    check("fee loss at a premium",
          sp.diff(premium,P)+sp.diff(premium,B)-sp.diff(premium,d)-1+3*P*B)
    check("discounted joint rise rate",-(sp.diff(F,P)+sp.diff(F,C)).subs(C,P+u)
          -(2*P-1+R(3,2)*((B-A)**2-(u-A)**2)))
    check("savings on a fractional strip",
          sp.integrate(a*z-3*(a*z*(1-D)+(a*z)**2/2),(z,0,1))
          -R(3,2)*(D-A)**2+R(3,2)*sp.integrate((D-A-a*z)**2,(z,0,1)))
    check("cost when width fills the excess",sp.integrate(((D-A)*(1-z))**2,(z,0,1))-(D-A)**2/3)
    check("premium atom upper rate",3*A*A-1-R(1,3))
    check("corrected atom upper rate",2*A-1+(1-A)**2/2-R(7,18))
    check("available strip surplus",2*L-R(7,18)-(17-12*sp.sqrt(2))/18)
    assert 17**2-2*12**2==1 and R(39,200)<L<R(11,50)<R(15,64)
    print("PASS explicit widths for the two comparisons")
    check("strict margin at width 39/200",2*R(39,200)-R(7,18)-R(1,900))
    check("interpolation cancellation on upper interval",3*(1-A)/8-R(1,8))
    check("crossing gain at an upward jump",3*(1-z)-1-3*(A-z))
    check("discount bound at a narrow sum",A**2-(A-L)**2/2-R(1,3))
    check("premium cut with fixed upgrade",
          -sp.diff(premium,P)+sp.diff(premium,d)-(3*P-2)*(B+d)-R(3,2)*d**2)
    check("axis price drop factor", (1+1/(3*P*v))*(3*P*v/(1+3*P*v))-1)
    check("pressure density rate",R(3,2)*k*(A-B)**2-R(19,32)*k*(v-B)
          -R(19,32)*k*(B+R(48,19)*(A-B)**2-v))
    b0=R(109,192)
    check("minimum contact height",B+R(48,19)*(A-B)**2-b0-R(48,19)*(B-R(15,32))**2)
    check("height length coefficient",R(19,48)*(b0-R(1,2))/(R(7,6)*(A-R(1,2)))-R(247,1792))
    gain=R(247,18432)
    check("lifted pressure gain",R(19,48)*(b0-R(1,2))/2-gain)
    J=lambda w:sp.integrate(z-R(1,2),(z,R(1,2),w))
    check("height integral at 13/20",J(R(13,20))-R(9,800))
    check("height integral at the reserve",J(A)-R(1,72))
    assert R(7,6)*J(R(13,20))<gain and R(11,12)*J(A)<gain
    print("PASS strict height gaps, including the reserve")
exact_sum_tests()


def inverse_tests():
    R=sp.Rational
    w=sp.symbols("width",positive=True)
    q=A+L
    check("exact inverse weight", -sp.diff(revenue(A,G-k,G),k)*w
          - w*k*(2-3*(G-k)))
    check("inverse weight factorization",2-3*(G-k)-R(9,4)*(k-L)*(2*A-L-k))
    check("jump suffix integral",
          sp.integrate(w*k*(2-3*(G-k)),(k,L,x))
          -w*(revenue(A,A,q)-revenue(A,G-k,G).subs(k,x)))
    # A step schedule including an initial jump. Integrate each time window exactly.
    levels=[L,R(1,4),R(1,3),R(2,5)]
    times=[R(1,2),R(51,100),R(53,100),R(11,20)]
    delta=R(1,250)
    W=lambda z:revenue(A,G-k,G).subs(k,z)
    def schedule(s):
        return levels[sum(1 for ti in times[:-1] if s>ti)]
    pts=sorted(set(times+[ti+delta for ti in times[:-1]]))
    actual=sum(((q-a)**2-(q-b)**2)/2*
            (W(schedule((a+b)/2-delta))-W(schedule((a+b)/2)))
            for a,b in zip(pts,pts[1:]))/delta
    goal=sum((q-ti-delta/2)*(W(lo)-W(hi)) for ti,lo,hi in zip(times,levels,levels[1:]))
    check("integrated translation including initial jump",actual-goal)
inverse_tests()


def order_checks():
    from itertools import product
    R=sp.Rational
    g,s,eta,delta,t0,m,theta,z,w,p,x,y,h,D=sp.symbols("g s eta delta t0 m theta z w p x y h D",positive=True)
    check("68 price separation",(t-g/4)-(t-g/2)-g/4)
    check("68 scale of the width loss",s*(g/sp.sqrt(s))/g-sp.sqrt(s))
    check("68 correction relative to g cubed",5*s*(2*g)*(3*g)*(4*g)/g**3-120*s)
    check("68 two-plane edge minus area",w-z-3*((1-p-z)*(w-eta)+(1-P-z)*(eta-z))
          -(3*(p+z)-2)*(w-z)-3*(P-p)*(eta-z))
    check("68 integral of crossed reverse cut",
          sp.integrate((3*x-2)*(C-x),(x,t0,P))-revenue(t0,B,C)+revenue(P,B,C))
    check("69 aligned principal rectangles", (C-t)*w-(w-eta)*(C-t)-eta*(C-t))
    check("70 exceptional length",(C-t)-(C-h-delta)-h+t-delta)
    check("70 drift threshold",1/(1-(1-1/(6*u**2)))-6*u**2)
    check("71 discounted bundle cut at P=k+z",
          -sp.diff(F,C).subs({P:k+z,C:B+k})-(2*B-1+(3*k-2)*z+3*z**2/2+(2-3*B)*k))
    check("71 paired cell edge derivative",3*sp.integrate(A-(B+k-x),(x,k,k+delta))
          -3*delta*(A-B+delta/2))
    check("71 lower gain after the width choice",3*delta*(delta/2-delta/4)-3*delta**2/4)
    check("71 spacing in the transformed coordinate",
          (1-(t-theta*(1-t)))*(1-theta)-(1-(t+theta*(1-t)))*(1+theta))
    check("73 sign of the bundle cut",-sp.diff(F,C)-R(1,3)+3*(C-2*A)**2/2
          -3*((P-A)**2+(B-A)**2)/2)
    check("73 fixed contact surplus",3*k*(A-B)**2/2-2*k*(A-B)**2/2-k*(A-B)**2/2)
    count=0
    for sl,sr,gl,gr,jl,jr,dl,dr in product([0,1],repeat=8):
        if sl*gr or sr*gl or dl>sl or dr>sr: continue
        if jl>max(sl,gl) or jr>max(sr,gr): continue
        if sl and sr and (jl or jr) and (jl+jr>1 or dl or dr): continue
        assert 2*(jl+jr)+sl+sr+dl+dr<=4
        count+=1
    assert count>0
    print("PASS 74 all",count,"admissible binary capacity configurations")
    check("75 singleton clipping integral",sp.integrate(3*x-2,(x,p,P))
          -R(3,2)*((P-A)**2-(p-A)**2))
    check("77 last common second price",G-k-R(1,2)-R(3,4)*(A-k)**2)
    check("78 joint rise derivative",(sp.diff(F,C)+sp.diff(F,B)).subs(B,C-k)
          -2*(G-C)+R(3,2)*(P-A)**2)
    check("78 price contribution beyond the squared bound",
          (2-3*P)*(C-P)-3*(A-P)**2-3*(A-P)*(C-A))
    assert 3*(A+R(15,32))**2 < 4
    print("PASS 78 exclusion of premiums at the first cutoff")
    check("79 capped marginal cost",-sp.diff(F,C)-(-3*C**2/2+4*C-R(7,3))
          -3*((P-A)**2+(B-A)**2)/2)
    check("79 both caps vary",-sp.diff(revenue(C-x,C-y,C),C)-3*(C**2-x**2-y**2)/2+1)
    check("79 positive upper slope at 2a",sp.diff(-3*C**2/2+4*C-R(7,3),C).subs(C,2*x)-6*(A-x))
    check("80 premium common fee correction",
          (sp.diff(F,C)+sp.diff(F,B)+sp.diff(F,P)).subs(C,P+B+d)-3*d**2/2-(1-3*P*B))
    dh=R(7,6)-(sp.sqrt(R(7,6))-1)/3
    assert dh>A+R(15,32) and G.subs(k,R(19,30))<dh
    assert R(1,2)+R(3,4)*(A-R(19,30))**2 < R(501,1000)
    print("PASS 80 price and threshold inequalities")
    check("80 lower price at the boundary",A+R(1,2)-(1-A)*(sp.sqrt(A+R(1,2))-1)-dh)
    check("81 exclusion area",2*P*B-(P+B-C)**2-C**2+(C-P)**2+(C-B)**2)
    a0=R(14,25)
    b0=G.subs(k,a0)-a0
    check("83 second price at 14/25",b0-R(1907,3750))
    assert A+L-b0>R(1,3) and 3*b0*(A-a0+b0)<1 and a0>b0
    print("PASS 83 section width and lower affine endpoint")
    assert 3*b0*(1-a0+b0)-1<3*b0-1 and a0*(2-3*b0)/3>(3*b0-1)/6
    print("PASS 83 upper affine endpoint and strict contradiction")
    assert G.subs(k,a0)<A+R(15,32)<dh
    print("PASS 83 elimination of the exceptional range")
order_checks()
# Last interval comparison. These tests concern the algebra in (63)-(65).
def follow_gap_checks():
    U, T0, m, upper, T, h, d, f0, f1, z, g, Hb, eps, b = sp.symbols(
        "U T0 m upper T h d f0 f1 z g Hb eps b", real=True)
    kappa = 3*U**2/5
    check("84 exceptional width before the positive part",
          (f0-T)-(f1-h-d)-(h-T+d-(f1-f0)))
    check("84 coefficient forced by the first interval",
          5*(U+T0+kappa*(T0-m)-U-T0)-3*U**2*(T0-m))
    check("84 nested interval estimate",
          ((b+g*(Hb-eps))+kappa*((b+g*(Hb-eps))-(b+g*(z-eps))))
          -(b+g*Hb)-g*(kappa*(Hb-z)-eps))
    assert sp.Rational(2,3)-sp.Rational(1,6)==sp.Rational(1,2)
    print("PASS 84 normalized separation in the last interval")
follow_gap_checks()
# Checks for the new comparisons. All constants in this section are exact.
def new_comparisons():
    R = sp.Rational
    l,z,v,y,d,h,w,r,n,s = sp.symbols('l z v y d h w r n s',real=True)
    def prove(title, *claims):
        assert all(bool(sp.simplify(term)) for term in claims), title
        print('PASS',title)
    G=R(5,6)+3*k**2/4
    b=G-k
    root=sp.sqrt(A+k**2+l**2)
    check('85 branch comparison', root**2-G**2-l**2+(G-A)**2)
    check('85 both caps move', -sp.diff(revenue(c-l,c-k,c),c)-3*(c**2-k**2-l**2)/2+1)
    check('85 single active cap', -sp.diff(revenue(A,c-k,c),c)-2*(c-G))
    check('85 first derivative of value with two moving caps',
          -sp.diff(revenue(root-l,root-k,root),k)-k*(2-3*(root-k)))
    check('85 first derivative with one moving cap',
          -sp.diff(revenue(A,G-k,G),k)-k*(2-3*b))
    end=R(14,25)
    prove('85 endpoint, maximum premium revenue and strict gap',
          2*end**2<A, end**2<R(1,3),
          R(1,2)-2*(1/sp.sqrt(3)-R(1,2))**2<R(49,100),
          revenue(root-l,root-k,root).subs({k:end,l:end})>R(49,100))
    check('86 diagonal equation', (b-k).subs(k,(4-sp.sqrt(6))/3))
    prove('86 diagonal root', (4-sp.sqrt(6))/3<R(517,1000))
    check('86 affine bound for small v',3*(3*v-1)*(y-A)-(3*v*y-1)-(1-2*v)*3*(1-y))
    check('86 two fee volumes for large v', (2*v-1)*2/3+3*v/9-(3*v-1+(2*v-1))/3)
    intervals=[(R(1,3),R(43,100),R(61,100),0),
               (R(43,100),R(1,2),R(59,100),0),
               (R(1,2),R(517,1000),R(581,1000),2*v-1)]
    for idx,(left,right,upper,corr) in enumerate(intervals,1):
        gap=sp.expand(v*((2-3*b.subs(k,v))/3+(v-R(1,3))*(2-3*upper))
                      -(3*v-1+corr)/6)
        prove('86 radical bound on interval '+str(idx),
              2*right**2<A, A+2*left**2<(upper+left)**2)
        prove('86 decreasing cubic and strict margin on interval '+str(idx),
              sp.diff(gap,v,3)<0,sp.diff(gap,v,2).subs(v,right)>0,
              sp.diff(gap,v).subs(v,right)<0,gap.subs(v,right)>R(1,250))
    J=sp.integrate((2-3*w)*(v-w),(w,v-l,A))
    check('87 clipping cost',sp.diff(J,v)-3*(A-v+l)**2/2+3*(A-v+l)*l)
    check('87 profitable pure bundle price cut',-sp.diff(revenue(A,B,c),c)
          -R(1,3)+3*(c-2*A)**2/2-3*(A-B)**2/2)
    check('88 sum endpoint identity',A+2*k**2-G**2-k**2+(G-A)**2)
    check('88 endpoint comparison',(A+k)**2-A-2*k**2+k**2-2*A*k+R(2,9))
    prove('89 shielding lottery margin',2-R(27,20)>0,3*3*R(5,2)<27)
    prove('91 and 93 discarded premium cost',
          2*A-2/sp.sqrt(3)<R(3,2)*(2/sp.sqrt(3)-A))
    check('94 slope bound at the first admissible ratio',
          ((1+6*u**2*n)/(1-n)).subs(n,1-1/(6*u**2))-36*u**4)
    check('96 and 97 strict rate margin',
          3*u**2-(R(1,2)-3*(A-u)**2/2)-(3*u-1)*(9*u-1)/6)
    check('97 limiting rate at an exceptional rise',
          (-sp.diff(F,P)-sp.diff(F,C)).subs({P:A,C:A+u})
          -(R(1,3)-3*(A-u)**2/2+3*(A-B)**2/2))
    check('98 quadratic in the bundle price',sp.diff(revenue(P,c-k,c),c)
          -2*(G-c)+3*(P-A)**2/2)
    a=1-P
    soldfirst=a*(B-d)
    soldboth=(1-B+d)*(a+d)-d**2/2
    Ddiscount=-a**2-3*a*d**2/2-d**3/2+(3*B-2)*(a*d+d**2/2)
    check('99 discounted edge loss',revenue(P,B,P+B-d)-soldfirst-soldboth-B*(1-B)-Ddiscount)
    SX=a*(B+s)-s**2/2
    SY=(1-B)*(P+s)-s**2/2
    both=(a-s)*(1-B-s)
    Dpremium=s*((2-3*s/2)*B-1+s-s**2/2)-(a-s)*(a-s+3*B*s+3*s**2/2)
    check('99 premium edge loss',P*SX+B*SY+(P+B+s)*both-SX-both-(B+s)*(1-B-s)-Dpremium)
    check('99 availability integral',sp.integrate(x+e-1,(x,1-h,1))/3-h**2/6-h*(e-h)/3)
    check('100 equality menu',(P+B-d-B).subs({P:1,d:3*(1-k/3)-2})-k)
    prove('101 high-report cutoff',A+R(15,32)<2/sp.sqrt(3))
new_comparisons()
# Exact checks for the strict comparisons and the upper corner.
def strict_price_checks():
    R=sp.Rational
    d,w,v,r,s,b,l,D,m,n=sp.symbols('d w v r s b l D m n',real=True)
    def prove(title,*claims):
        assert all(bool(sp.simplify(a)) for a in claims),title
        print('PASS',title)
    G=lambda q:R(5,6)+3*q**2/4
    q=A+L
    r0=R(15,32)
    check('discount joint rise rate',-sp.diff(revenue(P,D,P+u),P)
          -(2*P-1+3*((D-A)**2-(u-A)**2)/2))
    check('tilted branch area and edge correction',
          3*(w*(1-D)+w**2/2)-w-3*((D-A-w)**2-(D-A)**2)/2)
    check('discount tilt for high upgrade',sp.integrate((d-(d-e)*s)**2,(s,0,1))-e**2
          -(d**2+d*e-2*e**2)/3)
    check('discount tilt upper bound',3*d**2/8-(d**2+d*e-2*e**2)/3
          -2*(e-d/4)**2/3)
    prove('uniform tilt loss bound',3*(1-A)**2*R(3,16)==R(1,16))
    check('premium joint rise',-sp.diff(revenue(P,D,P+D+s)+s**3/2,P)
          -(2*P-1-(3*D-2)*s-3*s**2/2))
    for j,(lo,hi,gamma) in enumerate([(R(1,3),r0,0),(r0,R(517,1000),2*v-1+R(1,16))],1):
        for a0,b0 in [(0,0),(R(1,3),0),(0,R(1,3)),(R(1,3),R(1,3))]:
            gap=sp.expand((3*v-1+gamma)/3-2*gamma/3-(3*v-1-gamma)*(a0+b0)+3*v*a0*b0)
            prove('exceptional rectangle corner '+str((j,a0,b0)),sp.degree(gap,v)<=1,
                  gap.subs(v,lo)>=0,gap.subs(v,hi)>=0)
    top=R(517,1000)
    prove('root comparisons for the gain',
          G(top)-A<R(37,100), A+2*top**2<R(6,5)**2,
          (4-sp.sqrt(6))/3<top,G(r0)>R(969,1000))
    spans=[(R(1,3),R(43,100),610),(R(43,100),r0,590),
           (r0,R(1,2),583),(R(1,2),top,581)]
    def gain(end,U,J,gamma):
        return sp.expand(2*v*((2-3*(G(v)-v))/3+(end-R(1,3))*(2-3*U)+J)
                         -(3*v-1+gamma)/3)
    def margin(title,F,lo,hi):
        dd=sp.Poly(sp.diff(F,v,2).subs(v,lo+r),r)
        prove(title,dd.nth(0)>0,dd.eval(hi-lo)>0,dd.degree()<=1 or all(a>=0 for a in dd.all_coeffs()),
              sp.diff(F,v).subs(v,hi)<0,F.subs(v,hi)>R(1,1000))
    for j,(lo,hi,num) in enumerate(spans):
        U=R(num,1000)
        prove('strict radical bound '+str(j+1),A+2*lo**2<(U+lo)**2,2*hi**2<A)
        J=0 if j<2 else sp.integrate(5*(v**2-r**2)/4,(r,R(37,100),v))
        gamma=0 if j<2 else 2*v-1+R(1,16)
        margin('strict comparison polynomial '+str(j+1),gain(v,U,J,gamma),lo,hi)
    J=sp.integrate(5*(v**2-r**2)/4,(r,R(37,100),r0))
    margin('first loss on a fixed strip',gain(r0,R(583,1000),J,2*v-1+R(1,16)),r0,R(1,2))
    prove('central pressure area margin',(A+r0-G(R(14,25)))**2/3>(A-r0)**2/32,
          G(R(14,25))<A+r0,(A-G(r0)+r0)/2>R(1,16))
    prove('bound on separated upgrades',
          *(R(1,2)+3*a0**2/4-a0/3<r0 for a0 in (R(1,6),R(3,10))),
          A-(sp.sqrt(3)-1)*R(3,20)<R(14,25))
    prove('jump strip widths',G(r0+R(1,16))-A>R(9,25),q>R(1,2)+R(9,25),
          R(1,2)+r0<R(969,1000),G(R(1,2))>1)
    K=v+R(1,16)
    gap=sp.expand(2*R(9,25)*K*(2-3*(G(K)-K))-(5*v-2+R(1,16))/3)
    prove('large jump gain',*(sp.diff(gap,v,i).subs(v,r0)<0 for i in (1,2,3)),
          gap.subs(v,R(1,2))==R(1047,204800))
    check('bundle density and marginal gain',
          -sp.diff(s*(2-s)**2/2,s)-(2-s)*(3*s/2-1))
    rate=(-sp.diff(F,C)).subs({P:(2-l+d+b)/2,B:(2-l+d-b)/2,C:2-l})
    check('discounted corner cut',rate-(3*(2-l)/2-1)*d-3*b**2/4-(l-d)*(4-3*(l+d))/4)
    rate2=rate-3*d**2/2-3*b**2/4
    check('premium zero endpoint',rate2.subs(d,-l))
    prove('premium concavity',sp.diff(rate2,d,2)<0)
    check('premium right endpoint',rate2.subs(d,0)-l*(4-3*l)/4)
    g=lambda t:(3*t-1)/2
    prove('diagonal chord cutoff',3*(2-R(4,3))/2==1)
    check('axis penalty',sp.integrate((x-P)/2,(x,P,1))-(1-P)**2/4)
    check('axis divergence',sp.diff(g(x),x)*2-3)
    prove('axis boundary values',g(sp.S.One)==1,g(sp.S.Zero)==-R(1,2))
    check('lower bundle gain',g(v)+g(w)-g(m)-g(n)-3*(v+w-m-n)/2)
strict_price_checks()
assert sp.sqrt(2)/4 < (sp.sqrt(3)-1)/2
print('PASS factor in the endpoint comparison')
from fractions import Fraction as frac
reserve, height, mesh=frac(2,3),frac(349,600),frac(1,4000)
pricecap=reserve+mesh+height-frac(4,9)
assert reserve-height==frac(17,200)
assert reserve+mesh<pricecap<frac(29,36)
assert 1-mesh-pricecap>frac(19,100)
print('PASS terminal price and band margins (77)')

def revision_checks():
    R=sp.Rational
    A=R(2,3)
    P,B,C,s,t,q,v,u,d,w,h,z,x=sp.symbols('P B C s t q v u d w h z x')
    F=revenue(P,B,C)
    premium=revenue(P,B,P+B+s)+s**3/2
    def prove(title,*preds):
        assert all(preds),title
        print('PASS',title)
    prove('116-117 four terminal exclusions',
          R(2267,100000)/200+R(213,10000)/300+R(3138,100000)/250+R(211,1000)/250**2==R(313246,10**9),
          R(2267,100000)*R(79,10000)+R(213,10000)*R(187,30000)==R(311863,10**9),
          R(2267,100000)*R(69,5000)==R(312846,10**9),
          R(3138,100000)*R(9,1000)+R(211,1000)*R(9,1000)**2==R(299511,10**9))
    check('118 central premium rate at half',
          (sp.diff(premium,B)-sp.diff(premium,s)).subs({P:A,B:R(1,2)})-
          ((A+s)/2-3*s**2/2))
    prove('118 limiting positive rate by concavity',A/2>0,R(1,2)-R(1,6)>0)
    check('120 fixed bundle price at a premium',
          sp.diff(premium,P)-sp.diff(premium,s)-(2-3*P)*(B+s)+3*s**2/2)
    J=sp.integrate((2-3*z)*(w-z),(z,w-h,A))
    check('121 strict clipping comparison',sp.diff(J,w)-3*(A-w+h)**2/2+3*(A-w+h)*h)
    gain=(2*(u+d)-1)*(u-R(1,2))-(u+d-R(1,2))**2+sp.integrate((2-3*P+3*z)*z,(z,0,d))
    check('122 lottery derivative',gain-(u-R(1,2))**2+d**2-d**3-(2-3*P)*d**2/2)
    check('123 inverse square root tangent',1-(1+d/2)**2*(1-d)-d**2*(3+d)/4)
    V=R(349,600)
    a=A-V
    raw=3*(1-q)*(a+h)**2/2-h*(q+(1-3*q)*(1-V+h/2+q/2))-q**3/2
    check('124 contact polynomial',raw-h**2-(1-2*V-q/2+3*q**2/2)*h-3*(1-q)*a**2/2+q**3/2)
    check('124 positive remainder',raw.subs(q,R(1,12))-(h-R(467,4800))**2-R(12397,69120000))
    check('126 common branch change',2*((v-u)**2/2+(1-v)*(v-u))-(v-u)-(u-R(1,2))**2+(v-R(1,2))**2)
    check('126 no-first branch integral',3*sp.integrate((q-z)*z,(z,0,s))-3*q*s**2/2+s**3)
    check('126 second perturbation',3*q*((A-v)**2-(v-u)**2)/2-3*sp.integrate((q-z)*(v-u+z),(z,0,s))-3*q*((A-v)**2-(v-u+s)**2)/2-3*(v-u)*s**2/2-s**3)
    umin=lambda y:y+1/(3*(1-y))
    it=[R(2,15),R(139,1000),R(141,1000),R(142,1000)]
    prove('126 height iteration',umin(it[0])>R(1,2),umin(it[-1])>R(53,100),
        *[R(4,225)+A*(r**3+(umin(r)-R(1,2))**2)>b**2 for r,b in zip(it,it[1:])])
    g=lambda q,s:3*q*(a**2-s**2)/2+s**3-(V-R(1,2))**2
    prove('126 exact cubic bounds',g(A,R(1,42))==R(1,463050),g(R(11,12),R(49,1000))==R(730841,9000000000),g(R(73,100),R(1,30))==R(13457,216000000))
    D=R(1,42)+R(100,147)*(q-R(7,10))
    m=R(247,147)
    d0=R(219,200)-R(1,42)
    r0=g(q,0)-d0*D**2/(m**2-d0)
    prove('126 tangent endpoints',D.subs(q,A)>0,d0<m**2,sp.diff(r0,q,2)<0,
       *[r0.subs(q,y)>R(1,25000) for y in (A,R(73,100))])
    check('126 tangent completion',d0*s**2-(m*s-D)**2-d0*D**2/(m**2-d0)+(m**2-d0)*(s-m*D/(m**2-d0))**2)
    check('127 pure cut derivative',(-sp.diff(F,C)).subs({C:A+q,B:A})-R(1,3)-3*((P-A)**2-(q-A)**2)/2)
    prove('127-128 contact and strip',A-R(1,12)>V,1-R(49,1000)==R(951,1000))
    check('129 price and bundle cut',-sp.diff(premium,P)-(2*P-1-(3*B-2)*s-3*s**2/2))
    check('129 bundle cost',-sp.diff(F,C)-R(1,3)+3*(C-2*A)**2/2-3*((P-A)**2+(B-A)**2)/2)
    check('131 tail integral',3*sp.integrate((t-x)*(C-x),(x,P,t))-3*(C-t)*(t-P)**2/2-(t-P)**3)
    check('132 premium bundle cut',-sp.diff(premium,s).subs(s,t-P)-2*t+1+(3*t-2)*(B+t-P))
    check('132 price increment coverage',2*t-1-(3*t-2)*(B+t-P)-(3*t-2)*(1-B-t+P)-(1-t))
revision_checks()
def local_certificate():
    def prove(name,*flags):
        if not all(flags):raise AssertionError(name)
        print("PASS",name)
    A,P,B,C,F=sp.Rational(2,3),*sp.symbols("P B C",real=True),None
    F=revenue(P,B,C)
    from fractions import Fraction as Q
    from pathlib import Path
    data=(Path(__file__).parent/'menu'/'results.txt').read_text().splitlines()
    rows=[int(s.split()[2]) for s in data if s.startswith('row ')]
    top=sum(rows)
    bot=16*192**4*8*10**8*4
    benchmark=Q(87697798291547,10**14)
    prove('133 row totals, units and strict gap',len(rows)==48,
          top==61017344880033675584,bot==69578470195200000000,
          Q(top,bot)<Q(87695727,10**8),benchmark-Q(top,bot)>Q(2,10**5))
    prove('133 upper bounds on integer ranges',
          4*48**3*10**8<2**63,16*192**2*16*4*2*10**10<10**18,
          bot*10**8<10**34<2**127)
    prove('134 floors',(4-sp.sqrt(2))/3>sp.Rational(86192,100000),
          A+sp.Rational(15,32)==sp.Rational(109,96),A+sp.Rational(1,2)==sp.Rational(7,6))
    check('135 premium rate margin', A*(2-3*sp.Rational(7,12))-3*(1-A)**2/2)
    Z,W,rho=sp.symbols('Z W rho',positive=True)
    g=lambda u:sp.Rational(5,6)+3*u*u/4
    check('136 second price',g(A-Z)-(A-Z)-sp.Rational(1,2)-3*Z**2/4)
    f=lambda r:(1+r+r*r)/(3*(1+r))
    low=(sp.sqrt(3)-1)/2
    check('137 ratio at lower end', f(low)-low)
    check('137 increasing ratio',sp.diff(f(rho),rho)-rho*(rho+2)/(3*(1+rho)**2))
    R=sp.Rational
    poly=lambda c,v:R(1,32)+3*v*v/4-v*c
    prove('137 strict quadratics',low>R(9,25),R(59,125)>sp.sqrt(2)/3,
        *[poly(R(9,25),x)<0 for x in (R(1,6),R(3,10))],
        *[poly(f(R(7,10)),x)<0 for x in (R(1,6),R(59,125))])
    check('137 quadratic gain',(g(A-Z)-(A-Z)+(A-W)-g(A-W))**2/3-3*(Z**2-W**2)**2/16)
    prove('137 strict cost margin',R(1,32)/(R(3,10)**2)==R(25,72),
       (R(3,4)+R(25,72))**2/32<R(3,16)*(1-R(49,100))**2)
    check('138 fee derivative',-3*(A-P)*(C-P)+sp.diff(F,P))
local_certificate()
