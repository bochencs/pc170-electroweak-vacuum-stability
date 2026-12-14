# A uniform enclosure for PC-170

## Statement

Use the equations, normalization and mass table in PC-170, `tests/verifier/statement.md`, sections “Fixed prescription” and “Submission and scoring”. Write $x=(a,b,c,y,\ell,\Gamma)$, $x'=f(x)$, $K=16\pi^2$. The initial box is the componentwise image of

$$
[0.35865,0.35875]\times[0.64825,0.64835]\times[1.16655,1.16665]
\times[0.936965,0.936975]\times[0.127095,0.127105]
$$

under $(g',g,g_3,y_t,\lambda)\mapsto ((5/3)g'^2,g^2,g_3^2,y_t^2,\lambda,0)/K$. In particular the sixth coordinate starts at zero. For each such initial value the first downward zero of the prescribed real effective quartic occurs strictly between

$$
T_-=19.584577288281466,\qquad T_+=19.633495028677093.
$$

Its field coordinate lies strictly between 10.771163744774821 and 10.792436988565184. All decimals defining the problem and bracket are rationals.

## Arithmetic certificate

`verify.py` evaluates the proof independently of the official numerical library. A `Box` stores two signed integers divided by $D=10^{48}$. Products use the smallest and largest of the four endpoint products, rounded down and up respectively after scaling. Positive reciprocals reverse endpoints and use integer floor and ceiling of $D^2$ divided by the raw endpoints. These operations enclose the exact real operations, including for negative products.

For $q=5,239$, the first 40 terms of the alternating series for $\arctan(1/q)$ give a lower bound and adding $1/(81q^{81})$ gives an upper bound. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by doubling the first angle twice (tangent $120/119$) and subtracting the second angle, giving tangent one in the first quadrant.

For logarithms, scale each positive endpoint by powers of two to $u\in[1,2]$. With $z=(u-1)/(u+1)$, integrate the geometric series for $2/(1-z^2)$ to obtain

$$
\ln u=2\sum_{j=0}^{59}\frac{z^{2j+1}}{2j+1}+R,
\quad 0\le R\le \frac{2(1/3)^{121}}{121(1-1/9)}<1/D.
$$

One extra upper unit covers this tail, separately from outward rounding at every operation. The same formula at 2 supplies the logarithm for undoing the scaling. Monotonicity permits evaluation at just the two endpoints.

## Propagation of the whole box

The six rows of `TERMS` encode the prescribed polynomial vector field: each word denotes the product of its letters, with `l` denoting $\ell$. Differentiating each word by deleting one occurrence and multiplying by the occurrence count gives the Jacobian. The first segment uses 157 equal steps and the second uses one, each of length $d\le1/8$.

Given an initial enclosure $X$, `advance` constructs a bounded box $B$ and requires

$$
X+[0,d]f(B)\subset\operatorname{int}B.
$$

The polynomial vector field is locally Lipschitz. Until a first exit from $B$, integrating the velocity places the trajectory in the displayed interior, excluding that exit. Boundedness in this compact box permits continuation through the endpoint. This argument applies to every initial point of $X$. The velocity bound also verifies $\sup f_\Gamma(B)<1$, so $s'=(1-\Gamma')/\ln 10>0$.

For each coordinate let $A_j(X)$ enclose its normalized derivative of order $j$ at states in $X$. Starting with $A_0=X$, `jets` computes

$$
A_{j+1}=\frac{1}{j+1}[z^j]f\left(\sum_{i=0}^j A_i z^i\right)
$$

by interval convolution. This follows by differentiating the solution series; only finite derivatives are needed. Choose a grid midpoint $m\in X$. Applying the mean-value formula to the map $x\mapsto x+d f(x)$ and Taylor's theorem componentwise gives the endpoint enclosure

$$
m+d f(m)+(I+d\,Df(X))(X-m)
+d^2\left[A_2(X)+d\left(A_3(X)+d A_4(B)\right)\right].
$$

The last coefficient is evaluated over the entire tube, so the unknown intermediate time of each remainder is covered. Centering the first two terms together preserves cancellation in the diagonal entries. Induction over the 158 inclusions proves existence and enclosure throughout.

## Sign tests and the first zero

Write $Q_C(k)=k^2(\ln(K|k|)-C)$. Both $Q_C$ and its derivative $k(2\ln(K|k|)-2C+1)$ extend continuously by zero at zero. For a mass interval containing zero, the calculation checks $C=3/2$ and $KM\le1$, where $M=\max|k|$, or handles the identically zero case directly. On $(0,M]$, $Q_C'\le0$ and $Q_C''=2\ln(Kk)-2C+3\le0$. Thus the value lies in $[Q_C(M),0]$ and the derivative has magnitude at most $-Q_C'(M)$.

The mass map $k(x)=(y/2,b/4,(b+3a/5)/4,3\ell,\ell)$ is linear. Hence the enclosure for $F'$ uses the same map on the velocity, multiplying each component by its multiplicity and the corresponding $Q_C'$. On each step through $T_-$, either the tube proves $F>0$ directly or the tube proves $F'<0$ and the right endpoint proves $F>0$. Throughout the final step the tube proves $F'<0$.

The integer replay gives these outward-weakened endpoint inequalities:

| Time | Effective function | Field coordinate |
|---|---:|---:|
| $T_-$ | $F>3.5149\times10^{-21}$ | $s>10.771163744774821530$ |
| $T_+$ | $F<-1.2167\times10^{-20}$ | $s<10.792436988565183357$ |

Continuity gives a zero in the last step, strict decrease makes it unique there, and earlier positivity makes it the first. The factor $K e^{4\Gamma}$ is strictly positive. Strict increase of $s=(\ln(173.35)+t-\Gamma)/\ln 10$ transfers the time bracket to the stated common field bracket. Its exact width is $21273243790363/10^{15}$ dex.
