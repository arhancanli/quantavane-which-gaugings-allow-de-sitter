# Which gaugings SO(p,q) of maximal supergravity allow de Sitter critical points

**Arhan Canli** (Quantavane). Preprint, 30 December 2026, version 1.0: `paper/main.tex`, `paper/main.pdf`. The proof of the theorem is by hand, with a published theorem on lifts to ten and eleven dimensions as input. Not peer reviewed.

## The question
Supergravity with the largest amount of supersymmetry has a fixed set of scalar fields: 70 in four dimensions, 42 in five, 14 in seven. If a symmetry group SO(p,q) is gauged (p + q = 8, 6, 5), a potential V for these fields appears. A critical point of V with V > 0 is a de Sitter solution, stable or not. For which p and q does one exist?

## The answer
Take p ≥ q, and in four dimensions the theories without dyonic parameter (c = 0). V is the classical potential of all scalars, in canonical fields and with Planck mass 1. No symmetry of the critical point is assumed. Let c_d = 2/√((d−1)(d−2)), that is 0.816, 0.577, 0.365 for d = 4, 5, 7 (cut off, not rounded).

- **q = 1:** |∇V| > c_d V wherever V ≥ 0. So V < 0 at every critical point.
- **q = 2:** |∇V| ≥ c_d V at every point. So V ≤ 0 at every critical point. The constant is the best possible.
- **So critical points with V > 0 exist exactly if p ≥ 3 and q ≥ 3:** SO(5,3) and SO(4,4) in d = 4, SO(3,3) in d = 5, none in d = 7. The contractions CSO(p,q,r) with r ≥ 1 have only critical points with V = 0; this was known.

| d | group | critical points have | known critical points |
|---|---|---|---|
| 4 | SO(8) | V < 0 (known) | many |
| 4 | SO(7,1) | V < 0 | none known to us |
| 4 | SO(6,2) | V ≤ 0 | none known to us |
| 4 | SO(5,3) | V > 0 occurs | symmetry SO(5) × SO(3) |
| 4 | SO(4,4) | V > 0 occurs | symmetry SO(4) × SO(4); one with SO(3) × SO(3) |
| 5 | SO(6) | V < 0 (known) | many |
| 5 | SO(5,1) | V < 0 | none known to us |
| 5 | SO(4,2) | V ≤ 0 | none known to us |
| 5 | SO(3,3) | V > 0 occurs | symmetry SO(3) × SO(3) |
| 7 | SO(5) | V < 0 (known) | exactly two |
| 7 | SO(4,1), SO(3,2) | there is none (known) | |

**The restriction to c = 0 is needed.** For SO(6,2) with c = 0.65 there is a critical point with V > 0, found numerically ([an earlier paper](https://github.com/arhancanli/quantavane-maximal-supergravity-so3-sector); recomputed here).

**The answer is about this family only.** In five dimensions the theory with gauge group SO*(6), whose algebra is su(3,1), has a critical point with V > 0, too ([arXiv:2101.04149](https://arxiv.org/abs/2101.04149)). For all gaugings in five dimensions that have an action, the paper gives a corollary: V > 0 occurs only for so(3,3) and su(3,1). This corollary is computer-assisted, because it uses the computer-assisted theorem of [another paper](https://github.com/arhancanli/quantavane-five-dimensional-supergravity-vacua).

## The idea
1. **A curved internal space.** The theories come from ten or eleven dimensions. For SO(8) the internal space is a sphere. For SO(p,q) it is a hyperboloid, with a metric that depends on the scalars.
2. **Energy and curvature.** If V ≥ 0 at a critical point, the equations of supergravity say that a weighted Ricci curvature of this space is not negative. Such a space cannot contain a *line*, an infinite curve all of whose segments are shortest, unless it splits off this line as a factor.
3. **q = 1.** The hyperboloid has two ends, so it contains a line, and it does not split. So V < 0.
4. **q = 2.** The hyperboloid has one end. The curvature inequality also holds on the null cone, and there is a circle there. A shortest curve that winds n times around the circle does the work of a line for large n.
5. **p, q ≥ 3.** There is no such circle, and there the critical points with V > 0 exist.
6. **Away from critical points** the inequality has one more term, a derivative of V. This gives the bound for the slope.

## What was known before
The list of the groups is not ours, and for d = 7 the statement on critical points is not ours either.
- **G. W. Gibbons, C. M. Hull** ([arXiv:hep-th/0111072](https://arxiv.org/abs/hep-th/0111072)) state the list in 2001, without proof and within their ansatz for the lift.
- **G. Dall'Agata, G. Inverso** ([arXiv:1112.3345](https://arxiv.org/abs/1112.3345)) expected it for d = 4 from the value of V at the origin, and wrote that a conclusive a priori argument is missing.
- **M. Cvetič, G. W. Gibbons, C. N. Pope** ([arXiv:hep-th/0401151](https://arxiv.org/abs/hep-th/0401151)) and **H. Kodama, M. Nozawa** ([arXiv:1210.4238](https://arxiv.org/abs/1210.4238)): the critical points on SL(N)/SO(N).
- **C. M. Hull, N. P. Warner** (1985), **M. Günaydin, L. J. Romans, N. P. Warner** (1986), **M. Pernici, K. Pilch, P. van Nieuwenhuizen, N. P. Warner** (1985): the theories and their de Sitter points. The first of these papers excludes critical points of SO(7,1) with symmetry G2 and of SO(6,2) with symmetry SU(3). The last one says that the potentials for SO(4,1) and SO(3,2) have no critical points.
- **C. M. Hull, N. P. Warner** (1988): the hyperboloids. **O. Hohm, H. Samtleben** ([arXiv:1410.8145](https://arxiv.org/abs/1410.8145)): the proof that the reductions are consistent, for all scalars; see also A. Baguet, O. Hohm, H. Samtleben ([arXiv:1506.01385](https://arxiv.org/abs/1506.01385)). This is the input of the proof.
- **W. Wylie** ([arXiv:1506.03800](https://arxiv.org/abs/1506.03800)): the splitting theorem with weights. **G. B. De Luca, N. De Ponti, A. Mondino, A. Tomasiello** ([arXiv:2212.02511](https://arxiv.org/abs/2212.02511)): the curvature inequality at critical points.
- **G. Dall'Agata, G. Inverso, D. Partipilo** ([arXiv:2101.04149](https://arxiv.org/abs/2101.04149)): a search over all gaugings in d = 5 for critical points with symmetry U(2), complete except for two cases.

**What is added:** the remark on the two ends, the exclusion of V > 0 for q = 2 with all scalars, the bound for the slope, the use of the null cone and the argument with winding curves. We have not found these in the literature. The search was limited (Section 8 of the paper), and there is no statement of priority. The theorem also removes a bound on 20 of the 42 scalars in [an earlier paper](https://github.com/arhancanli/quantavane-five-dimensional-supergravity-de-sitter) on SO(5,1) and SO(4,2), which was computer-assisted.

## What is not shown
- Four dimensions with c ≠ 0. For SO(6,2) the statement does not extend to all c (numerical critical points with V > 0); for SO(7,1) the question is open.
- Critical points with V = 0 for SO(6,2) with c = 0 and for SO(4,2).
- Stability, and the number of critical points for SO(5,3), SO(4,4), SO(3,3).
- Other gaugings in four dimensions.
- Quantum corrections, and anything about the dark energy of our universe. The internal spaces have infinite volume. Solutions that change with time are not excluded.

## The programs
Python 3 with NumPy, less than a minute together:

    python3 -m pip install numpy
    python3 programs/identity.py [SEED]
    python3 programs/slopes.py [SEED]

- `identity.py`: the curvature identity in exact rational arithmetic at 45 random points, on hyperboloids, on the null cone and for degenerate matrices; the curvature inequality for all 70 and all 42 scalars at random points in floating point, for all signatures at once.
- `slopes.py`: the constants and the sharp case, exactly; |∇V|/V at random points with V > 0; the known de Sitter points as controls; the critical points of SO(6,2) with c = 0.65 and 0.9.
- `lib.py`: E7(7), E6(6), the potential and the geometry.

Every check prints a line that begins with RESULT and ends with ok or FAIL and a remark; the exit code is 1 if one of them fails. The proof does not depend on the programs. A test at some points is no proof.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
