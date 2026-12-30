# Levi Projection, Rank-One Products, and Non-Existence of Compact Clifford–Klein Forms

Peiwei Wu and Qian Peng · December 30, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff)

A compact Clifford–Klein form arises from a discrete group acting properly discontinuously and cocompactly on a homogeneous space. A standard witness is a closed connected reductive subgroup acting properly and cocompactly. A uniform lattice in such a witness gives a compact form. The existence question allows the discrete group to change.

## Main results

- Theorem A proves [Kassel–Tholozan Conjecture 8.3](https://arxiv.org/abs/2410.08179v3) for real identity components of reductive linear algebraic groups and closed connected self-adjoint matrix groups, with relative reductive stabilizers. Projection to a Levi factor of the Zariski closure is faithful and discrete and preserves both action properties. After passage to finite index, the kernel of the projection modulo the Levi center is central and maps isomorphically to a lattice of translations in its span. Section 9.3 explains the finite-index conclusion for disconnected ambient groups.
- Theorem B excludes compact forms of $\mathbf H^{r+1,r-1}$ for every $r\ge3$ without assuming Zariski density. [Kassel, Morita and Tholozan](https://arxiv.org/abs/2601.05857v2) excluded all but $\mathbf H^{4,2}$ and $\mathbf H^{8,6}$ on this line. [Li and Riestenberg](https://arxiv.org/abs/2612.23241v1) settled $\mathbf H^{4,2}$. The incidence argument treats the whole line and settles $\mathbf H^{8,6}$.
- Theorem C requires Zariski density for every compact-form group of $\mathbf H^{p,r-1}$ in $\mathrm{SO}_0(p,r)$ when $p>r\ge3$ and $r\ne4$. The proof is independent of the recent divisibility obstruction.
- Theorem D gives a common standard witness for a finite family with one discrete compact-form group if every noncompact simple factor of its Levi has real rank one. This includes arbitrary finite products of linear real-rank-one simple groups, compact factors and split center. The stabilizers may be different relative reductive subgroups. Section 14 gives two reductions in higher rank. The unrestricted existence problem remains open here.

The superscripts on $\mathbf H^{p,q}$ refer to the space of negative lines, so $q=r-1$.

| Ambient signature | Negative lines | Conclusion |
| --- | --- | --- |
| $(8,3)$ | $\mathbf H^{8,2}$ | Density is necessary. Existence remains undecided here. |
| $(8,4)$ | $\mathbf H^{8,3}$ | A standard form exists via $\mathrm{Sp}(2,1)$. |
| $(8,7)$ | $\mathbf H^{8,6}$ | No compact form exists. |

[Mehdi and Olbrich, Proposition 2.4](https://arxiv.org/html/2607.25528v1#S2.Thmthm4) (28 July 2026) already answered [Bocheński–Tralle Question 1](https://arxiv.org/html/2212.09119#Thmquestion1) in the standard-form setting. Their proof introduces the symplectic quotient and transverse Lagrangians. Section 11 extends the transitivity conclusion to $G=LCH$ with $C$ compact, without properness, and obtains $G=(LJ)H$ with a reductive center allowed and $J$ the identity component of the compact kernel. This is needed because the Levi of a compact-form group can act nonproperly. Section 15 gives an explicit example.

The arguments are self-contained relative to the published and classical results identified in the paper. No unrefereed preprint from 2025 or 2026 serves as a proof premise.

## Reproduction

Run the following from the repository root with Python 3 and Tectonic. The verifier uses the standard library and requires assertions to be enabled. Check the distributed files before rebuilding, since a new PDF may carry a different creation time.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B -W error ./verify.py
tectonic -X compile ./main.tex --outdir .
~~~

The verifier checks exact polynomial identities, rational examples and bounded enumerations. The 13 groups of checks are followed by a statement of their scope.

| Part of the paper | What the program checks |
| --- | --- |
| Introduction and Sections 2–4 | Divisibility through $q=159$, graph and boost equations, 18 nonaxial determinants, positive-line pairings, the product Jacobian and skew parity in selected sizes. |
| Sections 5–10 | Central ranks through five, a rational retraction, affine and Heisenberg commutators, triangular scaling, Cartan descent and comparison arithmetic. |
| Sections 11–12 | Brackets in four pairs of dimensions, symplectic signs and weighted square identities, dimensions 7, 8 and 16, and individual complex and quaternionic scalar blocks. |
| Sections 13–15 | Dimension bounds, 840 samples for five rays, all set partitions on one to five coordinates with bounded weights, counting identities, type A examples, opposition signs and the graph matrices. |

For each ray the program looks for a supporting basis at some sampled direction. It checks positivity at every sampled direction. The general degree argument, uniform volume bounds, cohomology, rigidity and asymptotic counting are proved in the paper. No theorem is certified by these computations.

## Citation

Peiwei Wu and Qian Peng. *Levi Projection, Rank-One Products, and Non-Existence of Compact Clifford–Klein Forms*. 2026. [Repository](https://github.com/zxcipo753/levi-projection-rank-one-products-nonexistence-compact-clifford-klein-forms). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
