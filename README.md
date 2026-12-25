# PC-141 / YM-E4: five macroscopic Wilson loops control the one-cell static force

Partial result for [YM-E4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E4/). AI-written. No human expert has checked it.

Contributor: Shuailiang Ge, Beijing Institute of Technology ([INSPIRE](https://inspirehep.net/authors/1513951)).

**Unconditional.** For periodic Wilson lattice gauge theory with any compact matrix group, any representation, any positive couplings and any spacings a -> 0:

- **Theorem 1.** In a box of rectangles, an upper bound on the double ratio of the four corner loops and a lower bound on one interior loop bound the one-cell quotient, with its factor a^(-2), uniformly in the cutoff. They also give smooth subsequential limits.
- **Theorem 2.** An upper bound on a connected region and convergence on one small window, both after affine subtraction, give convergence of the quotient on the whole region along the full sequence.
- **Theorem 3.** The same for the infinite-volume limit taken afterwards.

**Conditional.** If the loop-limit theorems claimed in the unverified manuscripts of
[MathePhysics/4D_Wilson_Loop_RG](https://github.com/MathePhysics/4D_Wilson_Loop_RG/tree/8cef7b689f3ec11f4187972bb2c69917176cac7c)
hold, the double limit of YM-E4 exists along a named SU(3) trajectory for rectangles of bounded aspect ratio.

**Not proved.** The hypotheses for a four-dimensional trajectory other than conditionally, the limit T to infinity, any sign, lower bound or area law. F = 0 is not excluded.

| File | Content |
|---|---|
| `proof.md` | Sections 1-4 unconditional, Section 5 conditional, Section 6 what remains |
| `verify.py` | Finite checks and 5 negative controls, Python standard library, about one minute |
| `check_output.txt` | Output of `python3 -I -B verify.py` |
| `log.md` | Work log |

`verify.py` tests identities, constants, Lemma 1 on tiny lattices and the counterexamples of Remark 1. It does not verify the analytic arguments or the hypotheses of Section 5.

Builds on Physics Commons [#4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733). Text CC BY 4.0, code Apache-2.0.
