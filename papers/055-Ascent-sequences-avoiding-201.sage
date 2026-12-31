#[series] Apply the two divided differences to compute S[n] through n = N.
N = 50
B.<u,v> = QQ[]
def d1(f): return (f(1,v)-f)//(1-u)
def d2(f): return (u*f(u,u)-v*f)//(u-v)
S = [B(0), B(1)]
for n in range(1,N):
    S.append(S[n] + u*d1(S[n]) + u*(v-1)*d1(S[n-1]) + u*d2(S[n]))

#[guess] Find a linear relation among the rows of coefficients.
K0.<x,v,w,f,a,b> = QQ[]
A = sum(x^n*s(1,v) for n,s in enumerate(S))
F = 1+A(v=1)

def guess(terms, deg_x, deg_v):
    rows, monomials = [], []
    for m in terms:
        coeffs = K0(m)(f=F,a=A).dict()
        for i in range(deg_x+1):
            for j in range(deg_v+1):
                monomials.append(x^i*v^j*m)
                rows.append({(e[0]+i,e[1]+j): c for e,c in coeffs.items()
                             if e[0]+i <= N})
    cols = sorted(set().union(*rows))
    M = matrix(QQ, [[r.get(e,0) for e in cols] for r in rows])
    print(M.nrows(), "unknowns,", M.ncols(), "equations")
    basis = M.left_kernel().basis()
    assert len(basis) == 1
    return sum(c*m for c,m in zip(basis[0],monomials))

guessed_C = guess([1,f,f^2,f^3], 8, 0)
guessed_P = guess([1,f,f^2,a,a*f,a^2], 6, 7)

#[formulas] Compare the guesses with the displayed polynomials C and P.
common = 1+18*x-45*x^2+26*x^3+x^4
C = (64*x^6*(1-x)^2*f^3 + 16*x^3*(1-x)*common*f^2
     + (1-28*x+298*x^2-1512*x^3+2819*x^4-1952*x^5+226*x^6+148*x^7+x^8)*f
     - (1-27*x+272*x^2-1249*x^3+2082*x^4-1419*x^5+335*x^6+4*x^7))
c, h = 1-x, 1+x*(v-1)
d = (v-1)*h^2
P = (-8*x^3*c*d*(v^2*a)^2
    + 8*(c*d*((v-1)*(1+x*v)*h+x^3*v^2*(f-v))
         - x*v^4*(c*(1+x^2*(v-1))-x^4*(v-1)^2*h))*a
    + 8*x*v^2*(c*(1+x^2*(v-1))-x^4*(v-1)^2*h)*(f-v)
    + 8*(v-1)*h*((v-1)*(1+x*v)*(c-x^2*(v-1)*h)-v)
    + d*(7-11*x+33*x^2-12*x^3+common*f+6*x^3*c*f^2))
assert C == -guessed_C and P == guessed_P and len(P.dict()) == 135
assert P(v=1) == 8*x*c*(f-1-a) and P(x=0) == (v-1)*(8*(v-1)*a+f-1)

#[kernel] Check the kernel identities with a = S(1,v) and b = S(u,u).
u = 1+x*w/c
K = c + x*u*h/(1-u) + x*u*v/(u-v)
Q = (v+w-1)*h*h(v=w) - c*v*w
kernel_rhs = x/c*(v^2+v*w+w^2-v-w)
rhs = x + x*u*h*a/(1-u) + x*u^2*b/(u-v)
assert w*(u-v)*K == Q
assert Q == (1-x)*(w-1)*(u-v)*h + x*w*v^2
assert (w-1)*(v/u+u-2) == kernel_rhs-Q/(u*c^2)
assert (x*u*w*(v^2*a+(w-1)*(u*(1+b)-1)-kernel_rhs)
        == (w-1)*w*(u-v)*rhs + Q*(u*a-x*w/c^2))

#[invariant] Replace S(1,w) by r and compare the two quotients modulo Q.
r = (kernel_rhs+f-1-v^2*a)/w^2
assert Q.divides((d(v=w)*P-d*P(v=w,a=r)).numerator())

#[specialization] Set w = v and check the linear factor modulo Q(v,v).
R = P(a=(kernel_rhs(w=v)+f-1)/(2*v^2))
factor = c*(8*x^3*v^2*f + 4*x^2*(3-4*x)*v^2
            + 2*(11*x^3-22*x^2+17*x-3)*v + 7*c*(x^2-x+1))
assert Q(w=v).divides((d*v^2*C-factor*R).numerator())

# Reduce the cubic at x = -1 modulo 3.
assert C.change_ring(GF(3))(x=-1) == (f^3-f+1).change_ring(GF(3))
print("All checks passed.")
