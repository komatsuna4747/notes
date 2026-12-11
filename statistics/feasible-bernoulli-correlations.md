# Feasible correlations for Bernoulli outcomes

> [!NOTE]
> This proof is cited in a blog post. The link will be added here once the post is published.

## Proposition

Let $m\ge 2$ be an integer, let $p\in(0,1)$, and let $\rho\in\mathbb R$.  Then there exists a probability space supporting a random vector

```math
X=(X_1,\ldots,X_m)\in\{0,1\}^m
```

such that

```math
P(X_j=1)=p
\quad\text{for every }j,
```

and

```math
\operatorname{Corr}(X_j,X_k)=\rho
\quad\text{for every }j\ne k,
```

if and only if

```math
-\frac{1}{m-1}
+
\frac{\delta(1-\delta)}
{m(m-1)p(1-p)}
\le \rho\le 1,
```

where $a=\lfloor mp\rfloor$ and  $\delta=mp-a\in[0,1).$

## Proof

The proof has two parts:

1. **Necessity:** bound the variance of the total $S=\sum_j X_j$ to obtain the allowed range of $\rho$.
2. **Sufficiency:** construct a total with the required variance, then distribute its ones uniformly across the coordinates.

### Part 1. Necessity

#### Step 1. Express the variance of the total

Suppose such a random vector exists, and define

```math
S=\sum_{j=1}^{m}X_j,
\qquad
\mu=mp.
```

Because $X_j$ is Bernoulli with parameter $p$,

```math
E[X_j]=p,
\qquad
\operatorname{Var}(X_j)=p(1-p).
```

For $j\ne k$, the prescribed correlation implies

```math
\operatorname{Cov}(X_j,X_k)
=
\rho\sqrt{\operatorname{Var}(X_j)\operatorname{Var}(X_k)}
=
\rho p(1-p).
```

Consequently,

```math
E[S]=mp=\mu
```

and

```math
\begin{aligned}
\operatorname{Var}(S)
&=
\sum_{j=1}^{m}\operatorname{Var}(X_j)
+
2\sum_{1\le j<k\le m}\operatorname{Cov}(X_j,X_k)\\
&=
mp(1-p)+m(m-1)\rho p(1-p)\\
&=
mp(1-p)\{1+(m-1)\rho\}.
\end{aligned}
\tag{1}
```

#### Step 2. Bound the variance from below and above

Since $S$ is integer-valued, either $S\le a$ or $S\ge a+1$. Thus

```math
(S-a)(S-a-1)\ge 0
```

~~almost surely~~. Taking expectations gives

```math
E[S^2]-(2a+1)\mu+a(a+1)\ge 0.
```

Therefore,

```math
\begin{aligned}
\operatorname{Var}(S)
&=E[S^2]-\mu^2\\
&\ge (2a+1)\mu-a(a+1)-\mu^2\\
&=(2a+1)(a+\delta)-a(a+1)-(a+\delta)^2\\
&=\delta(1-\delta).
\end{aligned}
\tag{2}
```

Moreover, $0\le S\le m$, so $S^2\le mS$ ~~almost surely~~. Hence

```math
\begin{aligned}
\operatorname{Var}(S)
&=E[S^2]-\mu^2\\
&\le m\mu-\mu^2\\
&=m^2p(1-p).
\end{aligned}
\tag{3}
```

#### Step 3. Convert the variance bounds into correlation bounds

Combining (1), (2), and (3),

```math
\delta(1-\delta)
\le
mp(1-p)\{1+(m-1)\rho\}
\le
m^2p(1-p).
```

Dividing by $mp(1-p)>0$ yields

```math
\frac{\delta(1-\delta)}{mp(1-p)}
\le
1+(m-1)\rho
\le m.
```

Subtracting $1$ and dividing by $m-1>0$ proves

```math
-\frac1{m-1}
+
\frac{\delta(1-\delta)}
{m(m-1)p(1-p)}
\le \rho\le1.
```

### Part 2. Sufficiency

#### Step 1. Specify the target mean and variance

Suppose the stated inequalities hold. Define

```math
\mu=mp,
\qquad
v=mp(1-p)\{1+(m-1)\rho\}.
```

The assumed inequalities are equivalent to

```math
v_{\min}\le v\le v_{\max},
```

where

```math
v_{\min}=\delta(1-\delta),
\qquad
v_{\max}=m^2p(1-p).
```

#### Step 2. Construct a distribution for the total

We first construct a probability mass function $q$ on $\lbrace 0,\ldots,m\rbrace$ with mean $\mu$ and variance $v$.

**Minimum-variance distribution.** Let $s\in\lbrace 0,\ldots,m\rbrace$ denote a possible value of the total number of accepted candidates. Then $q(s)$ is the probability assigned to the total $s$. Define

```math
q_{\min}(s)
=
(1-\delta)\mathbf1_{\{s=a\}}
+
\delta\mathbf1_{\{s=a+1\}}.
```

Its mean is

```math
a(1-\delta)+(a+1)\delta=a+\delta=\mu,
```

and its variance is

```math
\begin{aligned}
&(a-\mu)^2(1-\delta)+(a+1-\mu)^2\delta\\
&\qquad=
\delta^2(1-\delta)+(1-\delta)^2\delta\\
&\qquad=\delta(1-\delta)=v_{\min}.
\end{aligned}
```

**Maximum-variance distribution.** Define

```math
q_{\max}(s)
=
(1-p)\mathbf1_{\{s=0\}}
+
p\mathbf1_{\{s=m\}}.
```

Its mean is $mp=\mu$, and its variance is

```math
m^2p-(mp)^2=m^2p(1-p)=v_{\max}.
```

**Mixture with the target variance.** If $v_{\min}=v_{\max}$, set $q=q_{\min}$. Otherwise, define

```math
t=\frac{v-v_{\min}}{v_{\max}-v_{\min}}\in[0,1]
```

and set

```math
q(s)=(1-t)q_{\min}(s)+tq_{\max}(s).
```

Because the two component distributions have the same mean,

```math
\sum_{s=0}^{m}s\,q(s)=\mu
```

and

```math
\sum_{s=0}^{m}(s-\mu)^2q(s)
=(1-t)v_{\min}+tv_{\max}
=v.
\tag{4}
```

#### Step 3. Construct the Bernoulli vector

Now let

```math
E=\{0,1\}^m,
\qquad
\mathcal E=2^E.
```

For $x=(x_1,\ldots,x_m)\in E$, write

```math
s(x)=\sum_{j=1}^{m}x_j
```

and define

```math
f(x)=\frac{q(s(x))}{\binom{m}{s(x)}}.
\tag{5}
```

The function $f$ is nonnegative. For each $s$, exactly $\binom ms$ vectors have $s(x)=s$. Therefore,

```math
\begin{aligned}
\sum_{x\in E}f(x)
&=
\sum_{s=0}^{m}
\sum_{\substack{x\in E\\s(x)=s}}
\frac{q(s)}{\binom ms}\\
&=
\sum_{s=0}^{m}
\binom ms\frac{q(s)}{\binom ms}\\
&=\sum_{s=0}^{m}q(s)=1.
\end{aligned}
```

Thus

```math
F(A)=\sum_{x\in A}f(x),
\qquad A\in\mathcal E,
```

defines a probability measure on $(E,\mathcal E)$.

On the probability space $(E,\mathcal E,F)$, define the coordinate random variables

```math
X_j(x)=x_j.
```

They are measurable because $\mathcal E$ contains every subset of $E$.

Define the total number of accepted candidates by

```math
S=\sum_{j=1}^{m}X_j.
```

Since $S(x)=s(x)$, the $\binom ms$ vectors with $s(x)=s$ each contribute probability $q(s)/\binom ms$. Thus $P(S=s)=q(s)$ for every $s\in\lbrace 0,\ldots,m\rbrace$.

#### Step 4. Verify the marginal probabilities

Given $S=s$ with $q(s)>0$, the vector $X$ is uniform over all vectors containing exactly $s$ ones. Consequently,

```math
P(X_j=1\mid S=s)=\frac{s}{m}.
```

It follows that

```math
P(X_j=1)
=
\sum_{s=0}^{m}q(s)\frac{s}{m}
=
\frac{E_q[S]}m
=p.
\tag{6}
```

#### Step 5. Verify the pairwise correlations

For distinct $j,k$, conditional on $S=s$, the probability that both coordinates equal $1$ is

```math
P(X_j=1,X_k=1\mid S=s)
=
\frac{s(s-1)}{m(m-1)}.
```

For $s<2$, both sides equal zero. Hence

```math
E[X_jX_k]
=
\frac{E_q[S(S-1)]}{m(m-1)}.
\tag{7}
```

Using (4),

```math
\begin{aligned}
E_q[S(S-1)]
&=E_q[S^2]-E_q[S]\\
&=\operatorname{Var}_q(S)+(E_q[S])^2-E_q[S]\\
&=v+m^2p^2-mp\\
&=mp(1-p)\{1+(m-1)\rho\}+m^2p^2-mp\\
&=m(m-1)p^2+m(m-1)\rho p(1-p).
\end{aligned}
```

Substituting into (7),

```math
E[X_jX_k]=p^2+\rho p(1-p).
```

Together with (6), this gives

```math
\operatorname{Cov}(X_j,X_k)
=
E[X_jX_k]-E[X_j]E[X_k]
=
\rho p(1-p).
```

Since $\operatorname{Var}(X_j)=\operatorname{Var}(X_k)=p(1-p)>0$,

```math
\operatorname{Corr}(X_j,X_k)=\rho.
```

Thus the required random vector exists. This proves sufficiency and completes the proof. $\square$

## Intuition of the result

### Why negative correlation is limited

Negative pairwise correlation makes the outcomes offset one another: when one candidate is accepted, the others tend to be rejected. However, all pairs cannot be arbitrarily negatively correlated simultaneously.

For example, let $m=3$ and $p=1/2$. If $X_1$ and $X_2$ have correlation $-1$, then $X_2=1-X_1$ almost surely. If $X_1$ and $X_3$ also have correlation $-1$, then $X_3=1-X_1$ almost surely. Consequently, $X_2=X_3$ almost surely, so their correlation is $+1$, not $-1$.

### A first bound: variance cannot be negative

More generally, negative correlation reduces the variability of the total number of accepted candidates,

```math
S=\sum_{j=1}^{m}X_j.
```

Since

```math
\operatorname{Var}(S)
=mp(1-p)\{1+(m-1)\rho\},
```

and variance cannot be negative, we necessarily have

```math
\rho\ge-\frac{1}{m-1}.
```

### A sharper bound: the total must be an integer

The integer-valued nature of $S$ can impose a stronger restriction. When $m=3$ and $p=1/2$, its mean is $3/2$. The total cannot always equal $3/2$, so zero variance is impossible. Its minimum variance is $1/4$, attained when $S=1$ and $S=2$ each occur with probability $1/2$. Therefore,

```math
\frac34(1+2\rho)\ge\frac14,
```

which implies

```math
\rho\ge-\frac13.
```

This bound is attainable: choose uniformly among the six binary vectors containing either one or two ones.

### The general bounds

In general, writing $\delta=mp-\lfloor mp\rfloor$, the minimum possible variance of an integer-valued total with mean $mp$ is $\delta(1-\delta)$. This gives the sharp lower bound

```math
\rho\ge
-\frac{1}{m-1}
+\frac{\delta(1-\delta)}{m(m-1)p(1-p)}.
```

The upper bound $\rho=1$ is attained when all candidates share the same Bernoulli outcome.

## Reference

Fontana, R., & Semeraro, P. (2023). **Exchangeable Bernoulli distributions: High dimensional simulation, estimation, and testing.** *Journal of Statistical Planning and Inference, 225*, 52–70. [https://doi.org/10.1016/j.jspi.2022.11.005](https://doi.org/10.1016/j.jspi.2022.11.005). ([preprint)](https://arxiv.org/pdf/2101.07693)
