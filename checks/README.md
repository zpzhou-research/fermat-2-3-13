# Guide to the computations

Run the [driver](../run.py) from the repository root as in the [instructions](../README.md).
The four labels occur in the order **96a2, 864a1, 864b1, 864c1** of Table 1.

## The fields and units

For each label write $K=\mathbf Q(\alpha)$, where $F(\alpha)=j_0\alpha$ as in (1).
Computation 2.4 needs two facts about $K$. The ideal class group has no 7-torsion, and the seven displayed unit classes span the units modulo seventh powers.

| Program | What its output establishes |
|---|---|
| [fields.gp](fields.gp) | The program checks irreducibility modulo 83 and [prints](../results/fields.out) the signatures and prime decompositions at 2, 3, 7 and 13. Proposition 4.3 uses the residue degrees at the bad primes and the 14-cycle at 83 to show that $C(\mathbf Q)/\varphi J(\mathbf Q)$ has order 7. |
| [bridge.gp](bridge.gp) | [Exact substitutions](../results/bridge.log) identify the original and reduced presentations of each field. `nfcertify` checks the integral basis. |
| [certify7.gp](certify7.gp) | The [four return values](../results/class_certificates.log) of `bnfcertify(b,1)` show that the true class groups are quotients of groups of orders 1, 2, 1 and 1. Thus their orders are prime to 7. Use `--certify` to repeat this step. |
| [independent/minors.gp](independent/minors.gp) | The [unit minors](../results/minors.log) are 6, 2, 6 and 5 modulo 7. The ranks after adjoining the common scalar column are 8, 7, 8 and 8. |

In the class group output, the first number is the label index. The list gives the cyclic factors computed by `bnfinit`.
The entry `[2]` for 864a1 gives a class number dividing 2 after quotient certification.

In [uniform.py](uniform.py) each row `[d,c0,...,c13]` of `UNITS` or `EXTRA` denotes $(c_0+c_1\alpha+\cdots+c_{13}\alpha^{13})/d$.
The driver supplies just these rational coordinates to the alternative programs in [independent](independent/).
They do their own arithmetic.

For each of the 28 units, `minors.gp` checks that the characteristic polynomial has integer coefficients and constant term $1$ or $-1$.
To compute $\ell(u)$ it evaluates $u^{q-1}-1$ modulo 49 before dividing the coefficients by 7.
Here $q=7^f$ with $f=12,14,14,4$ in label order, a multiple of all residue degrees over 7 in the corresponding field.
The nonzero unit minors and Dirichlet's unit theorem give a basis modulo seventh powers.
For 864a1 the rank with the scalar column is computed by row reduction. The script also checks $\ell(\alpha^{14}/13)=5\mathbf 1$.

## From the traces to the six disks

Lemma 2.1 gives a model $y^2=x^3+3vx-2u$ of good reduction at 7 for the elliptic curve attached to any rational point on a twist.
The marking identifies the traces modulo 13.
The weaker condition that their squares agree suffices for the sieve.
[trace_check.py](trace_check.py) enumerates all 42 pairs $(u,v)$ in $\mathbf F_7^2$ with $u^2+v^3\ne0$ and gives the [allowed residues](../results/traces.log).
For 96a2, [centres96.py](centres96.py) computes the [successive quotients](../results/centres96.log) in Lemma 2.7.
The proof of Computation 2.9 uses the decomposition of 13 in $K$ to identify the comparison coordinates uniquely.
As an independent check, [uniform.py](uniform.py) verifies that each comparison polynomial has just one root modulo 43 and that this root is simple.

In Computation 2.9, [exterior_data.gp](exterior_data.gp) constructs the lists of Lemma 2.8.
The digit $h$ is the second base-seven digit of $j$ in case (i) and the residue of $j/343$ in case (ii).
For each $h$, [exterior_check.py](exterior_check.py) tests every tuple in the product of the local lists for that **same** digit.
Different factors may use the same root. The test is $\ell(\mathbf t)-\ell(\alpha)\in\mathcal U$.

| Label | Tested in (i) | Surviving (target, h) | Tested in (ii) | Surviving (target, h) |
|---|---:|---|---:|---|
| 96a2 | 392 | (1, 1), (2, 4), (3, 2) | 360 | (4, 4) |
| 864a1 | 98 | (1, 4) | — | — |
| 864b1 | 98 | (1, 6) | — | — |
| 864c1 | 76,832 | (1, 2) | 22,944 | none |

The [sieve output](../results/sieve_and_ranks.log) uses the order of Table 3 within each label.
A dash means that Lemma 2.1 excludes the case. The [sieve notebook](../2.9_sieve.ipynb) derives the counts 360 and 22,944.
Within each local list the residue and logarithm determine the lift modulo 49 since $\ell(1+7a)=-\bar a$.
The script checks for duplicate lifts before projection and checks each total in the table.
Of the 100,724 pairs tested, seven survive.
Target 4 on 96a2 is the intermediate quotient with $j=21952/9$.
Its multiplier 2 is a nonsquare modulo 13, so Proposition 2.10 excludes it.
The remaining six tuples give six disks defined by reduction of the marked points modulo 7.

For the inert primes, [crosscheck.gp](independent/crosscheck.gp) checks all Frobenius conjugates for each digit ([output](../results/crosscheck.log)).
In the other two fields, [local_blocks.gp](independent/local_blocks.gp) lifts the factors modulo $7^4$.
[check_mixed.py](independent/check_mixed.py) splits a tuple into two parts and pairs them when their vectors cancel modulo the unit and scalar columns ([output](../results/mixed.log)).

## Isogeny and tangent directions

For Lemma 3.3, [dessin_check.py](dessin_check.py) gives a separate [determinant calculation](../results/dessin.log) for the three conjugacy classes of elements of order seven.

In Computation 5.3 put $r=\dim\mathcal U$. In the power basis, [minors.gp](independent/minors.gp) forms the columns

$$
\Delta\ell(\varepsilon_1),\ldots,\Delta\ell(\varepsilon_{r-1}),
\quad\Delta\ell(\alpha),\quad\Delta\tau_*,
\qquad \tau_*=-(F'(t_*)-j_*)^{-1}\pmod 7 .
$$

Here $\Delta x$ is the class of $x^7-x$ modulo constants, so the program drops the constant coefficient.
It uses rows 1 through $r+2$ except row 5.
In the order of Table 3 the [six determinants](../results/minors.log) are **5, 6, 2, 3, 4, 3** modulo 7.
The determinants show that each projected tangent lies outside $\Delta\mathcal U+\mathbf F_7\Delta\ell(\alpha)$.
When 7 is inert (864a1 and 864b1), it would suffice to exclude $\Delta\mathcal U$.
The calculation uses the larger space for all four twists.

Let $G_0$ be the image of the completed global points in the local completion, and let $\Gamma$ be its saturation under division by powers of 7.
Lemma 4.5 identifies the local Kummer image with the image of $\kappa$ in $\overline R_7/\mathbf F_7\mathbf 1$.
Proposition 5.4 uses the rank tests and the cycle lengths of Frobenius at 7 in Table 2 to give
$\dim_{\mathbf F_7} \bigl(\kappa(\Gamma)/\kappa(G_0)\bigr)=2,1,1,4$ in the order of Table 1.
After applying $\Delta$, division contributes one extra dimension for 96a2 and 864c1 and none for the two inert cases.
These are consequences of the descent argument. The programs need only test the larger subspace above.

The [alternative check](independent/crosscheck.gp) also tests both increments $j_*\pm7$ modulo 49.
Proposition 6.1 explains why the tangent test applies at every depth.
