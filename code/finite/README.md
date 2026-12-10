# Finite bounds for the two-type chain model

The table gives rigorous enclosures of the stationary means of the hard and easy queue lengths and the variance of the hard queue length. The model assumes independent compatibility by patient type, instantaneous chains, priority for hard patients within a chain, no exits other than matches and a fixed number of bridges. No patient records enter this calculation. The intervals bound numerical error conditional on the specified parameters and model.

## Reproduction

Use Python 3.10 or later with the standard library. The following commands reproduce the table, compare the bytes and test the calculations.

~~~sh
python3 certify.py > replay.csv
cmp replay.csv bounds.csv
python3 -B test_certify.py
python3 certify.py --case 2/3 1/50 1/10 1 --digits 10
~~~

The case arguments are the hard arrival fraction λ, hard compatibility p, easy compatibility u and bridge count d. Enter decimal or rational values. The first 16 rows explore a grid with λ = 2/3 and p = 0.02. Four further rows check the one-bridge simulation at λ = 1/2 and u = 0.1. At total arrival rate n, divide the mean hard count by nλ for the mean hard wait. Divide the sum of both count means by n for the mean wait over all patients. The count variance does not directly give a waiting-time variance.

The program uses arbitrary-length integers throughout, with a fixed denominator of 2^192 after parsing exact fractions. Every certified interval uses outward rounding. The target width in the internal calculation is 10 raised to minus the requested number of digits, by default nine. The printed endpoints can widen intervals by up to two units in the last printed place. The columns following the hard mean give upper bounds on its internal width before the hard series tail and on that tail contribution. These bounds exclude the final decimal formatting. The program can stop with an error outside the tested grid if its precision, positivity checks or iteration limits are insufficient. No certificate is claimed for such a case.

## Identities

Write $q=1-p$, $r=1-u$, $a=\lambda q^d$, $b=(1-\lambda)r^d$, and $g=1-a-b$. Each arrival increments the hard queue H with probability a, increments the easy queue E with probability b, or starts a chain with probability g. During a chain each uninterrupted run of hard matches ends on a hard failure, at which point the current donor attempts an easy match. An easy success starts another hard run. Given E = i and a trigger, the chance of finishing at j is

$$
P_{ij}=r^j\prod_{s=j+1}^{i}(1-r^s),\qquad 0\le j\le i.
$$

A chain leaving j easy patients applies exactly $1+i-j$ hard runs. Independence of previously unexamined donor edges makes the easy tests independent of the hard-run randomness conditional on their input counts. For one hard run the formula is the same with q in place of r. Write F(h) for its residual hard count.

Set $f_0(h)=1$, $f_k(h)=\prod_{s=h-k+1}^{h}(1-q^s)$ for $h\ge k$, and zero for $0\le h<k$. For $k\ge1$ write $z=q^k$. Factoring out $f_{k-1}(h)$ gives

$$
f_k(h+1)=z f_k(h)+(1-z)f_{k-1}(h).
$$

In the sum for $\mathbb E f_k(F(h))$, each nonzero term for a final count j has the factor $f_k(h)$ times $q^k$ times the run probability from $h-k$ to $j-k$. Summing gives $z f_k(h)$. Consequently the row vector $m_k(j)=\mathbb E[f_k(H)1_{\{E=j\}}]$ satisfies

$$
m_k=a(1-z)m_{k-1}+m_k T_k,\qquad
T_k(i,j)=az\,1_{j=i}+b\,1_{j=i+1}+g\,z^{1+i-j}P_{ij}1_{j\le i}.
$$

A trigger contributes a factor at most z. Row sums are therefore bounded by $b+(1-b)z<1$. The inverse of $I-T_k$ acting on summable row vectors has norm at most $1/[(1-b)(1-z)]$ by its geometric series. In particular $\|m_k\|_1\le \eta^k$ with $\eta=a/(1-b)$.

## Starting law

Let $\theta=b/(1-a)$. Ignoring arrivals of type a, the autonomous easy queue either gains one with probability θ or runs the indicated easy transition. Its invariant law has weights $w_0=1$, $w_j/w_{j-1}=\theta/(1-r^j)$. To verify, for $i\ge j$ the product $w_i P_{ij}=w_j r^j\theta^{i-j}$, so the run influx after multiplying by $1-\theta$ is $w_jr^j$. The birth influx supplies the complement. Normalisation is finite because θ is below one. The zero-θ case puts all mass at zero.

The code truncates at J where $\rho=\theta/(1-r^{J+1})<1$ and the bound $w_J\rho/(1-\rho)$ makes the omitted mass sufficiently small. Each starting component uses a lower weight and an upper normaliser. With zero extension, the exact initial error is one minus their sum. The same law gives the easy mean $\sum_{k\ge1}\theta^k/(1-r^k)$ by applying the run and birth identities with r replacing q, which makes the corresponding kth moment $\theta^k$. After K terms the tail is bounded by $\theta^{K+1}/[(1-\theta)(1-r^{K+1})]$.

## Linear work in J per moment

For a candidate vector L supported on 0 through J, define

$$
W_j=L_j+z(1-r^{j+1})W_{j+1},\qquad W_{J+1}=0 .
$$

Its weighted trigger influx at j is $gzr^jW_j$. With source $s_j=a(1-z)L_{\mathrm{old},j}$, solve the approximate finite equations backwards. If $W_{j+1}=C L_j+B$, let $t=z(1-r^{j+1})$, $U=1+tC$, $V=tB$. Then

$$
L_j=\frac{s_j+gzr^jV+bL_{j-1}}{1-az-gzr^jU},\qquad W_j=U L_j+V .
$$

Store the intercept and slope of the first expression, substitute in the second and proceed down one index. A forward pass starts from $L_{-1}=0$. The solver only proposes a vector. The next step certifies its accuracy independently of how it was computed.

## Infinite-system certificate

For each k extend the candidate and its predecessor by zeros. Compute an upper bound R on the sum of absolute component residuals in

$$
a(1-z)L_{\mathrm{old}}+L T_k-L .
$$

The second backward pass encloses each $W_j$ using directed multiplication, adds the source, weighted birth and trigger terms, then takes the larger absolute endpoint after subtracting $L_j$. The sole possible residual above J is $bL_J$ at level $J+1$ and the code adds its upper bound. This checks both rounding and truncation, even if residual components have different signs. The previous error bound $\epsilon_{k-1}$ propagates as

$$
\epsilon_k=\frac{R+a(1-z)\epsilon_{k-1}}{(1-b)(1-z)}\ \ge\ \|L-m_k\|_1.
$$

This follows by subtracting the infinite moment equation and using the inverse bound above. Thus $\sum L_j\pm\epsilon_k$ encloses the kth mass.

## From moments to counts

Set $A_k=\sum_{j=1}^k(1-q^j)^{-1}$ and $A_0=0$. The identities

$$
h=\sum_{k\ge1}\frac{f_k(h)}{1-q^k},\qquad
h^2=\sum_{k\ge1}\frac{(1+2A_{k-1})f_k(h)}{1-q^k}
$$

hold by taking forward differences in h. The birth identity makes the first difference telescope to one and the second to $1+2h$. Both sums vanish at zero. Nonnegative terms allow expectations to pass through the sums. After K terms the respective remainders are bounded by

$$
B=\frac{\eta^{K+1}}{(1-\eta)(1-q^{K+1})},\qquad
B\left[1+2A_K+\frac{2\eta}{(1-\eta)(1-q^{K+1})}\right].
$$

Use $A_{k-1}\le A_K+(k-1-K)/(1-q^{K+1})$ for $k>K$ and sum a geometric series and its first moment. The variance interval follows by subtracting the squared mean interval with endpoints reversed. The total arithmetic cost is $O(JK+K)$ plus the separate scalar easy-mean series, with $O(J+1)$ storage, counting integer operations.

## Checks

The tests verify the hard-run, birth and count identities in rational arithmetic. They recompute the full dense residual for small cases, including deliberately perturbed vectors and the first omitted level. When u = 1 the hard queue alone has weights with successive ratio $a/(1-q^j)$. When p = u the total queue has that form with parameter $a+b$. For either parameter t the generating function of the unnormalised weights satisfies $G(t)-G(qt)=tG(t)$, so iteration gives $G(t)=\prod_{j\ge0}(1-tq^j)^{-1}$. Differentiating gives the mean and variance sums used for independent rational checks. The tests also cover p = u = 1 and verify output width and ordering for all 20 rows.

