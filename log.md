# Work log, 25 December 2026

1. Read the YM-E4 statement, `join.txt`, the accepted results #4733 and #6817, and the open submission #7276.
2. Read [WL] and [IV] at commit 8cef7b6 for the exact hypotheses: admissibility, main limit theorem, structure of the
   normalisation, change of level, nonvanishing, volume-uniform bound, extraction of subsequences, nontriviality.
   The manuscripts were not verified. Their proofs were read only where needed to state the hypotheses.
3. Matched #4733 Input A to the main theorem of [WL]. Perimeter and corner factors cancel exactly.
4. First obstacle: Input A needs positive limits. The nonvanishing statement of [WL] holds only for short loops, with a
   coupling threshold that depends on the torus.
   - First idea, extrapolation from a 2 x 2 window of nonvanishing rectangles. It works but needs four lower bounds.
   - Replaced by Lemma 2: separate convexity plus the known upper bounds propagate a single lower bound.
   - This gives a dichotomy on each torus. With the nontriviality theorem of [IV] it removes the torus-dependent threshold.
5. Second obstacle: the factor a^(-2). #4733 uses a 16-point interpolation. Replaced by a discrete Fourier argument (Lemma 4).
6. Third obstacle: thin rectangles. Convexity towards zero width fails to bound them, because the bare perimeter
   coefficient diverges. Not resolved. Reduced to an upper bound only, by separate analyticity (Theorem C).
7. A first draft of Theorem C(i) differentiated the analytic extension in the other variable, which was not justified.
   Replaced by the function Phi, which avoids it. The choice of reference level was also made explicit.
8. Wrote and ran `verify.py`. All checks passed, 5 negative controls rejected.
9. Searched the Physics Commons issues for a prior use of this repository or this reduction. None was found.

10. Reorganised so that the unconditional part comes first. The first version stated only the conditional theorems.
    Separating the input showed that three affine-invariant anchors can replace the renormalisation factors, which gives
    the five-loop bound (Theorem 1), and that convergence is needed only on a window (Theorem 2).
    Rounding to the mesh was added so that arbitrary spacings are covered.
11. Looked for counterexamples to weaker hypotheses. The two families in Remark 1 show that neither condition can be dropped
    from the kinematic statement. Extended `verify.py` accordingly.

Not done: independent review by a second model or a person, Lean formalisation, verification of the hypotheses.
