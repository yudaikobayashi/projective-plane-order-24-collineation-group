# The collineation group of a projective plane of order 24 with a homology of order 23 is Z₂₃

**Main result.** Let Π be a projective plane of order 24 (none is known) that has a homology ψ of order 23.

- **Theorem 1.1** (computer-assisted). **Aut Π = ⟨ψ⟩ ≅ Z₂₃.**

In words: if a plane of order 24 has a rotation-like symmetry of order 23 that fixes every point of a line, then it has no other symmetries than the powers of that one. The theorem does not say whether such a plane exists; that remains open.

- **Theorem 1.2** (by hand, for every even order n > 2). Suppose an abelian group H of n − 1 homologies with a common centre and axis commutes with an involutory elation σ. Then in the usual normal form c of the plane, c(u, ρu) is constant, where ρ is the permutation of the axis induced by σ, and after a translation every row of c is a starter of H.

Theorem 1.2 is the step that makes the last case of Theorem 1.1 small enough: it leaves the 68,882 starters of Z₂₃ up to multiplication, and each of them is excluded by a small search.

> **Status.** **Not peer reviewed.** The proof is computer-assisted: four exhaustive searches, each done by two programs, with positive and negative controls (in [`code/`](code/)). The hand arguments were re-derived independently. Results of the SAT solver (the second program for Proposition 4.3) were not certified by proof files.
> We found no published result on collineations of planes of order 24 in the literature we searched, but some sources, among them the tables in the *Handbook of Combinatorial Designs*, were not accessible to us (Section 9 of the paper).
> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction.

## Terms

- A **projective plane of order n** has n² + n + 1 points and as many lines; every line has n + 1 points, every point is on n + 1 lines, two points span one line and two lines meet in one point. For n = 24 there are 601 points.
- A **collineation** is a permutation of the points that maps lines to lines; Aut Π is the group of all of them.
- A **homology** with **centre** C and **axis** a (C not on a) fixes every point of a and every line through C; an **elation** is the same with C on a. For n = 24 every collineation of order 2 is an elation (Baer).
- A **starter** of Z_g (g odd) is a partition of the nonzero elements into pairs whose differences ±(a − b) are again all the nonzero elements, each once.

## Outline of the proof

Numbers as in the paper ([`paper/main.pdf`](paper/main.pdf)).

1. The plane is described by a symmetric function c on 24 points with values in Z₂₃ (Lemma 2.1).
2. An element of prime order other than 2, 5, 23 does not commute with ψ, and no element of 2-power order inverts ψ (Section 3, by hand).
3. No element of order 11 normalises ⟨ψ⟩, ⟨ψ⟩ is a Sylow subgroup, and no element of order 5 commutes with ψ (Propositions 4.1–4.3, three computations).
4. No elation commutes with ψ (Theorem 1.2 and Proposition 6.1, computation). So ⟨ψ⟩ is its own normaliser.
5. By Burnside's transfer theorem ⟨ψ⟩ has a normal complement K, and counting fixed points gives K = 1 (Section 7, by hand).

## Contents

- Paper: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`).
- Code: [`code/`](code/), described in [`code/README.md`](code/README.md). Expected outputs of the controls in `code/expected/`, the outcome for the 68,882 starters in `code/results/`.

## Reproduction

```
cd code
sh run-controls.sh    # builds, runs the controls and the small runs, compares with expected/
sh run-full.sh        # the long runs for n = 24, about 9 hours of CPU time, resumable
```

g++ (C++17) and Python 3, no other dependencies. Paper: `pdflatex main.tex` (three times) in `paper/`.

## How to cite

```bibtex
@misc{Kobayashi2026order24,
  author       = {Yudai Kobayashi},
  title        = {The collineation group of a projective plane of order 24 with a homology of order 23},
  year         = {2026},
  howpublished = {\url{https://github.com/yudaikobayashi/projective-plane-order-24-collineation-group}},
  note         = {Not peer reviewed}
}
```

Machine-readable: [`CITATION.cff`](CITATION.cff).

## Licence

Paper and text: CC BY 4.0 (attribution required). Code: MIT. See [`LICENSE`](LICENSE) and [`code/LICENSE`](code/LICENSE).

## References

- R. Baer, Projectivities with fixed points on every line of the plane, *Bull. Amer. Math. Soc.* 52 (1946), 273–286; Polarities in finite projective planes, ibid., 77–93.
- D. R. Hughes, Collineations and generalized incidence matrices, *Trans. Amer. Math. Soc.* 86 (1957), 284–296.
- Y. J. Ionin, Generalized conference matrices and projective planes, *European J. Combin.* 28 (2007), 1943–1954.
- D. Jungnickel, On automorphism groups of divisible designs, *Canad. J. Math.* 34 (1982), 257–297.
- D. Jungnickel and H. Kharaghani, Balanced generalized weighing matrices and their applications, *Le Matematiche* 59 (2004), 225–261.
- W. M. Kantor, Projective planes of type I-4, *Geom. Dedicata* 3 (1974), 335–346.
- E. Kramer, On projective planes of order 20, *Rad. Mat.* 1 (1985), 173–177 (known to us from the zbMATH review).
- E. Kramer, A new result about projective planes of order 20, *Rad Jugoslav. Akad. Znan. Umjet.* 413, Mat. Znan. 4 (1985), 31–37 (no group of order 19²·2 for n = 20; the line invariant under the involutory elation has the starter structure of Theorem 1.2 in a special case, worked out by hand).
