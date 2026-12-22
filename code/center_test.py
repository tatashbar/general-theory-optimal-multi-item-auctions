from scores import Engine,F
assert __debug__
for n,m in [(1,1),(1,2),(2,2),(2,3),(3,2),(3,3)]:
    # A dyadic asymmetric target with an intentional inversion in own value.
    e=Engine(n,m,2,F(1,2),lambda v,i: [int(i==0 and x<=F(1,2)) for x in v[i]])
    prev=F(m+1); S=e.V
    for j in range(4):
        result=e.step(S)
        assert result['D']<=prev
        prev=result['D'];S=result['S1']
    print('centered score step',n,m,'PASS')
