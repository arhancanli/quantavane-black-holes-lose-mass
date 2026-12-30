# Almost static black holes in semiclassical gravity lose mass at least at Hawking's rate if little falls in

**Arhan Canli** (Quantavane). Preprint, version 1.1.2, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and quantum fields act on it through the mean value of their stress tensor. Hawking's calculation says that a black hole of mass M radiates with a power L_H = 7.44·10⁻⁵/M² (one massless scalar field, Planck units). Must the hole then lose mass at this rate, whatever state the quantum field is in, also if incoming waves are tuned to the outgoing ones, and with the back-reaction included?

## Result
**Hypotheses.** Spherical symmetry; one free massless scalar field with minimal coupling, in any state of Hadamard type; the semiclassical Einstein equation, curvature-squared terms allowed; for a time L, from a little inside the horizon out to r = 2ρM, the metric is ε-close (finitely many derivatives, in units of M) to the Schwarzschild metric of mass M; ε and (1 + ln M)ε² are small. Here ρ is large, depending on the number d > 0 below.

**Theorem.** After a delay of order M(1 + ln(1 + εM²)), and until such a time before the end, the mass inside the sphere r = ρM falls in every time span Δ that is at least as long as the delay by at least

    (1 − d) · L_H · Δ  −  (8/d) · (energy that falls in through r = ρM).

The masses at the beginning and at the end are averages over a time of order M.

**Consequences.** If little falls in, the exterior cannot stay ε-close to one Schwarzschild metric for longer than C(M + εM³). As long as the hole is close to some Schwarzschild metric in each short window of time, and little falls in, the time in which the mass falls from μ₀ to μ₁ is at most (1 + 12d)·4480·(μ₀³ − μ₁³) plus a delay.

The equation need not hold exactly. An error, or the stress tensor of other matter, is allowed if its averaged net flux through the sphere r = ρM is at least −δ times Hawking's rate; then 1 − d becomes 1 − d − δ. So the theorem applies to approximate solutions.

A second theorem gives the same lower bound for the outgoing energy on a fixed or slowly changing metric, without the Einstein equation. There the state enters only through the logarithm of its largest energy density.

## What is not shown
- **Existence is proved only for windows of fixed length.** Version 1.1 shows (Section 12 of the paper): for each fixed length L, in units of M, and for all sufficiently large M there are exact solutions with a Hadamard state that satisfy all hypotheses, and if L is larger than a constant that does not depend on M, the theorem applies to them. The metric is chosen first and the state is fitted to it. They lose mass at Hawking's rate up to a relative error of order (ln M)/M². This says nothing about the state that a collapse produces; by the same method there are solutions in which the mass grows, because energy falls in. For windows whose length in units of M grows with M in a definite way, for a state that is given in advance and for uniqueness nothing is proved. There the theorem is about such solutions if they exist.
- Spherical symmetry and one free massless scalar field only. Light is treated in a [later paper](https://github.com/arhancanli/quantavane-black-holes-lose-mass-by-light). Spin one half, other couplings, interacting fields, gravitons and rotating holes are not treated.
- It is about the mean value of the mass. The loss within one delay is far below one Planck mass.
- Nothing is said about infinity: the mass is the mass inside r = ρM, and waves scattered back from outside count as falling in.
- There is no upper bound for the loss.
- With masses at sharp times instead of averages the method cannot give the statement: a flash of negative energy can come first.
- The constants are not computed, and the proof gives poor values.

## How it works
(1) Near the horizon every regular state looks like a vacuum at short distance. A finite energy density can disturb this only down to a certain distance. So after a time proportional to the logarithm of the energy density all late outgoing modes of low angular momentum are thermally occupied (the mechanism of Hawking, and of Fredenhagen and Haag, here with an error bound for all states). (2) The absolute quantum energy inequality of Christopher Fewster and Calvin Smith, with a positive term kept that is usually dropped, turns occupation into energy, and shows that incoming modes that cancel the radiation bring in energy. (3) The unknown energy that is stored between the horizon and the sphere at the start is gone after a logarithmic time; the proof compares all blocks of time at once. (4) In spherical symmetry the change of the mass is exactly the difference of the two fluxes.

## Relation to earlier work
That a hole loses mass by Hawking's radiation is the common view since 1974. For the physical state after a collapse S. Massar (arXiv:gr-qc/9411039) derived Hawking's law with back-reaction by an argument of self-consistency. S. Abdolrahimi, D. N. Page and C. Tzounis (arXiv:1607.05280) constructed an approximate metric of an evaporating hole to first order from an approximate stress tensor in Unruh's state, without a proved error bound; R. Balbinot studied the back-reaction in 1984. (These references were missing before version 1.1.2.) A. del Río and F. J. Marañón-González (arXiv:2607.11737) found a solution to first order in ħ for the conformally coupled field. F. D. Alves (arXiv:2608.03066) gave a quantitative version of the argument of Fredenhagen and Haag on prescribed metrics. The paper says what these and other works contain and what is different here. The search for earlier work was limited; Section 14 says what was looked at. We make no claim of priority.

That one can choose the metric first and then look for a state is known for static and for isotropic metrics (K. Sanders, arXiv:2007.14311; J. Zschoche, arXiv:1303.4992; T.-P. Hack, arXiv:1306.3074). B. A. Juárez-Aubry and S. K. Modak (arXiv:2110.01719) and B. A. Juárez-Aubry (arXiv:2412.08402) construct solutions for other couplings. For our field we did this on slabs inside a Schwarzschild black hole ([quantavane-semiclassical-black-hole-interior](https://github.com/arhancanli/quantavane-semiclassical-black-hole-interior)) and on compact pieces near solutions with or without a regular centre ([quantavane-semiclassical-collapse](https://github.com/arhancanli/quantavane-semiclassical-collapse)). Section 12 extends Theorem 5 of the second paper.

## Program
The proofs are by hand and do not use a computer. The construction of Section 12 is not tested by a program. `programs/checks.py` (Python 3.12, numpy, scipy, sympy; less than one minute) computes the numbers of Section 13 in floating-point arithmetic without error bounds: the static scattering problem and Hawking's luminosity, the infalling part in Unruh's state at finite radius, the thermal kernel, a two-dimensional model in which the delay is 2 ln E, and symbolically the exact identity for the mass. Controls with a wrong temperature and a wrong sign must fail.

    cd programs
    pip install numpy==2.5.4 scipy==1.18.1 sympy==1.14.0
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
