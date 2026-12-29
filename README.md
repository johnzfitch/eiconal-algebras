# Eiconal Algebras in Dimension Twenty-Six

*A dichotomy, a defect–curvature partition of unity, and seven constructions of the Albert algebra*

John Zachary Fitch (zack@internetuniverse.org) · ORCID [0009-0007-7953-1531](https://orcid.org/0009-0007-7953-1531)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25740848.svg)](https://doi.org/10.5281/zenodo.25740848)

**DOI:** [10.5281/zenodo.25740848](https://doi.org/10.5281/zenodo.25740848) (all versions; resolves to the latest). Release `v1.0.0` is archived as [10.5281/zenodo.25740849](https://doi.org/10.5281/zenodo.25740849).

The paper is [`eiconal26.pdf`](eiconal26.pdf), 44 pages. This repository also has the LaTeX source and the code.

## Abstract

The hermitian 3 × 3 matrices over the octonions form the Albert algebra, of dimension 27. Its elements of trace zero form a space V of dimension 26. Multiply two of them in this algebra, remove the trace from the result, and call what is left x ⋆ y. With the trace form B this product satisfies B(x ⋆ y, z) = B(x, y ⋆ z) and x ⋆ (x ⋆ x) = ⅙B(x, x)x.

We start from these two identities. Let k be a field of characteristic zero. A <em>nondegenerate eiconal algebra</em> (V, B, ⋆ ) over k is a finite-dimensional space with a nondegenerate symmetric form B and a commutative product ⋆ that satisfies both. If we add a unit e, we get a cubic Jordan algebra J = ke ⊕ V, the <em>unitization</em>, and we get V back from J. This is an equivalence. We prove that for dim V = 26 the unitization has generic degree exactly three, and that it is therefore either an Albert algebra or k ⊕ J<sub>spin</sub>(25), where J<sub>spin</sub>(25) is the Jordan algebra of a quadratic form in 25 variables. This is contained in the known classification of pseudocomposition algebras. Both cases occur. So the cubic-norm axioms together with dimension, degree, and the real trace form do not characterize the Albert algebra. But any invariant that separates the two cases recognizes it among these algebras J.

Two such invariants come directly from the product. The defect map D<sub>c</sub> on 𝔰𝔬(V, B) measures how an infinitesimal rotation of V changes the cubic tensor B(x ⋆ y, z), and its kernel is exactly the algebra Der(J) of derivations. The curvature operator ℛ<sub>⋆</sub> on Λ<sup>2</sup>V ≅ 𝔰𝔬(V, B) is built from commutators of the multiplications L<sub>x</sub>y = x ⋆ y, and its image is exactly Der(J). The dimension of Der(J) is 52 for the Albert algebra and 300 in the other case. In every dimension n the two operators satisfy <br>D<sub>c</sub><sup>*</sup>D<sub>c</sub> = (n+10)/2 I−12ℛ<sub>⋆</sub>−3/2 {L<sub>ρ</sub>, ·}.<br> Here ρ is the vector with B(ρ, x) = Tr L<sub>x</sub> for all x. The traces of both operators are given in closed form in n and B(ρ, ρ). For n ≥ 3 the identity leads to a second dichotomy that uses no classification of Jordan algebras: either ρ = 0 and J is simple, or J ≅ k ⊕ J<sub>spin</sub>(n−1) and B(ρ, ρ) = (n−2)<sup>2</sup>/6. In both cases D<sub>c</sub><sup>*</sup>D<sub>c</sub> = (n+10)/2 (I−Π<sub>Der J</sub>), where Π<sub>Der J</sub> is the orthogonal projection onto Der(J). For n = 26 the coefficient is 18, and ℛ<sub>⋆</sub> is 3/2 Π<sub>Der J</sub> for the Albert algebra and ½Π<sub>Der J</sub> in the other case. So for the Albert algebra I = 1/18 D<sub>c</sub><sup>*</sup>D<sub>c</sub>+⅔ℛ<sub>⋆</sub>, a partition of unity into two orthogonal projections. If ρ = 0 and n ≥ 3, then n is 5, 8, 14 or 26, and for n = 26 the product ⋆ itself gives the octonions over the algebraic closure k̄. This uses no classification either.

Finally, let k be algebraically closed. We show that a 52-dimensional Lie algebra that acts irreducibly on a 26-dimensional space and contains no nonzero scalars is 𝔣<sub>4</sub> on its minimal module. This gives seven constructions of the Albert algebra. They start from a bare cubic on a 26-space, a rank-52 projector on Λ<sup>2</sup>V, an embedded 273-plane, a two-level self-adjoint operator, an algebraic curvature operator, a defect tensor, and an abstract 𝔣<sub>4</sub>, each under conditions that produce this Lie algebra. In dimension 27 a cubic with an irreducible stabilizer of dimension 78 gives an Albert isotopy class, and a basepoint where the cubic is not zero gives a unital Albert algebra.

## Files

| Path | What it is |
|---|---|
| `eiconal26.pdf` | the paper |
| `eiconal26.tex` | its LaTeX source |
| `code/` | the programs, with their stored outputs |

## Running the programs

`python code/verify_eiconal26.py` (numpy). It uses exact arithmetic. The stored output is `code/verify_eiconal26_output.txt`.

## Lean proofs

Results of this paper are proved in Lean 4 with Mathlib, in [`lean/EiconalAlgebra`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/EiconalAlgebra), [`lean/F4Rigidity`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/F4Rigidity), [`lean/BareCubic`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/BareCubic) of the repository [`lean-proofs`](https://github.com/johnzfitch/lean-proofs). The `README.md` there says which statements are proved, where the formal statement differs from the paper, and what is not formalized.

## The source

The LaTeX source uses Etch & Sketch, my own LaTeX style, which is not public. So the PDF in this repository is the reference copy, and the source is here to be read.

## Use of AI

The paper says in its text what language models did in this work.

## License

The paper, its figures, the stored outputs and the data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the code is under the MIT License. See [`LICENSE`](LICENSE).
