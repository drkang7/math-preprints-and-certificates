"""Exact exponent geometry and independent finite positive-part attacks. No dependencies."""
from fractions import Fraction as F
from itertools import product
import json


def vertices(lines):
    """Vertices of A*x+B*y<=C in two dimensions, in rational arithmetic."""
    result=set()
    for i,(a,b,c) in enumerate(lines):
        for a2,b2,c2 in lines[:i]:
            det=a*b2-a2*b
            if det:
                x,y=(c*b2-c2*b)/det,(a*c2-a2*c)/det
                if all(A*x+B*y<=C for A,B,C in lines):result.add((x,y))
    return result


def domain(b, cap=F(1), support=F(1)):
    z,o=F(0),F(1)
    return vertices([(-o,z,z),(z,-o,z),(o,z,cap),(z,o,support),(2*o,o,2+b)])


def exponent_checks():
    tested=0; endpoint_cases=[];grid_misses=0
    for a in (F(1,64),F(1,4),F(1,3),F(3,8),F(2,5),F(1,2),F(3,4)):
        for b in (F(0),F(1,3),F(3,8),F(2,5),F(1,2),1-a):
            if a+b>1:continue
            gamma=1-a/2;u=(1+b)/2;g=gamma-u;end=2*(1-b)/a
            points=domain(b)
            for p in {F(k,8)for k in range(1,73)}|{end,end+F(1,1000)}:
                N=1+p*gamma
                # The independent extremal model uses a support of size X^y
                # with amplitude X^x. The second moment constrains 2x+y.
                worst=max(p*x+y for x,y in points)
                assert worst==(1+p*u if p<=2 else p+b)
                if p<=end:assert worst<=N
                else:
                    assert worst>N
                    assert (F(1),b) in points
                    grid_misses+=1
                mixed=(p-1)*gamma+1+u
                if p<=1:saving=N-worst;expected=p*g
                elif p<=2:saving=N-max(mixed,worst);expected=g
                else:saving=N-max(mixed,worst);expected=min(g,1-b-p*a/2)
                assert saving==expected;tested+=1
    theta=F(3,8);c=F(1,2)-theta;gc=F(1,4)-3*c/2;delta=gc/20/10000/8
    assert delta==F(1,25600000)
    a=F(3,8);gamma=1-a/2
    for b,expected_extended,endpoint_saving in [(F(1,2),F(12799998,4799999),F(1,38400000)),
                                                (F(2,5),F(15359998,4799999),F(3,64000000))]:
        P=2*(1-b)/a;ext=(1-b-2*delta)/(a/2-delta)
        assert ext==expected_extended and P<ext<2*(1-theta)/a
        separated=domain(b,cap=1-delta)|domain(b,support=theta)
        for p in (F(2),F(3),P,P+F(1,10**7),ext,ext+F(1,10**9)):
            max_e=max(p*x+y for x,y in separated)
            assert max_e==max(p+theta,p+b-(p-2)*delta)
            N=1+p*gamma
            if p<=ext:assert max_e<=N
            else:assert max_e>N
            if p==P:assert N-max_e==endpoint_saving
        endpoint_cases.append({'b':str(b),'original':str(P),'extended':str(ext),'extra':str(ext-P),'old_endpoint_saving':str(endpoint_saving)})
    N=1+3*gamma;b=F(2,5);mixed=2*gamma+(3+b)/2
    assert (N,mixed,3+b,N-(3+b),F(137,40)-(3+b))==(F(55,16),F(133,40),F(17,5),F(3,80),F(1,40))
    return {'LP_comparisons':tested,'baseline_overflow_examples':grid_misses,'Droll_delta':str(delta),'endpoints':endpoint_cases,
            'cubic_main':str(N),'mixed_cubic':str(mixed),'centered_and_difference_cubic':str(3+b),'saving':str(N-3-b)}


def inequality_checks():
    count=0;half_count=0;sum_count=0
    for p in range(1,10):
        for i,j,sgn in product(range(-13,14),range(-13,14),[-1,1]):
            v=F(sgn*i,3);t=F(sgn*j,3);y=max(v,0);w=max(v+t,0)
            assert abs(w**p-y**p)<=p*abs(t)*(abs(v)+abs(t))**(p-1)
            assert abs(w**p-y**p)<=p*max(1,2**(p-2))*(abs(v)**(p-1)*abs(t)+abs(t)**p)
            count+=1
    for a,b in product(range(20),repeat=2):
        # Square-root Holder inequality on independently varied signed inputs.
        for sign_a,sign_b in product([-1,1],repeat=2):
            va=sign_a*a*a;vb=sign_b*b*b
            ra=a if va>=0 else 0;rb=b if vb>=0 else 0
            assert (ra-rb)**2<=abs(va-vb);half_count+=1
    for xs in product(range(-2,3),repeat=4):
        for p in (1,2,3,4):
            for s in (-1,1):
                total=sum(max(s*x,0)**p for x in xs)
                assert len(xs)**(p-1)*total>=max(s*sum(xs),0)**p
                sum_count+=1
    return {'integer_positive_part_tests':count,'half_power_tests':half_count,'one_sided_Jensen_tests':sum_count}


def geometry_checks():
    tested=0
    for den in range(1,17):
        for num in range(4*den,75*den):
            X=F(num,den);Y=X.__floor__()
            orig=[n for n in range(2*Y+4)if n%2==0 and X<n<=2*X]
            floor=[n for n in range(Y+1,2*Y+1)if n%2==0]
            assert orig==floor;tested+=1
    # For a nonunit logarithm power the geometric series weight is preserved.
    # With 2^k=3 rational, a complete pseudo-dyadic schedule can be summed exactly.
    for j in (0,1,2,3,5):
        for m in (10,20,40,80):
            dot=sum(F(1,3**i)*F(m-i,m)**j for i in range(1,m))
            assert 0<dot<F(1,2)
    return {'real_to_integer_dyadic_cases':tested,'dyadic_weights_checked':20}


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    print(json.dumps({'status':'passed',**exponent_checks(),**inequality_checks(),**geometry_checks()},indent=2))
