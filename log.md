# Work log for PC-90564

## Scope and prior results

We checked [the card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090564/), [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4133) and the public issue index on 26 December 2026. The card lists two results and retains the open question. Qian and Yu [4852](https://github.com/OpenRSI-Foundation/physics-commons/issues/4852) prove a stability radius about the cubic orbit. Titov [5109](https://github.com/OpenRSI-Foundation/physics-commons/issues/5109) treats independent cubic phase rows of constant magnitude within each row.

We consulted the numerical conjecture in [Knipfer et al., Section IV A](https://arxiv.org/abs/2607.07197) and the structural results in [Correia](https://aixiv.online/abs/2612.06947), including conditional stabilizer states and fifth-root phases. We reviewed the [two-copy and parity note by Magicalliuning](https://gist.github.com/Magicalliuning/d2317af26d5a0d219b40534a647fd66f/a04f4c41098ffefd3d548e2b6f6008bf8a8018e9), particularly Sections 1 and 4 of 02-structure.md. That work already gives the sharp rank obstruction from odd global parity and a neighborhood, as well as $29/320$ on the single odd factor and a sufficient odd probability of $0.99$. We dropped the overlapping global parity result from our statement and credited the earlier single-factor bound. We use a different argument with mixed powers of displacement moments for the radius $0.19$. The literature search was not exhaustive.

## Development and checks

We explored the two-copy array and sampled low Schmidt ranks and parity sectors numerically. Local Pauli moments alone leave a gap even at marginal purity $1/2$. Keeping the four diagonal terms in the marginal test covers large row imbalances. At moderate imbalances, fixing a second displacement leaves three products on each nonzero first shift. Circular autocorrelation preserves a fourth-moment penalty even with arbitrary row phases. There are two inequivalent pairings once the empty row has been placed at zero.

An initial numerical minimization missed parameter boxes close to the largest imbalances. The final comparison uses a marginal bound there, and an intermediate range with a separate certified constant for adjacent pairs. The proof covers endpoints and vanishing row weights. The rational program certifies 46,849 boxes in three runs. The additional controls use centered differences on quadratic polynomials to verify the supporting planes, their minima and the neighborhood constants. Raising each quadratic target to 4 forces rejection. For instance at balanced weights the opposite formula at $y=1,s=1/2$ gives $L=5,N=2,H=6$, insufficient for 4. For adjacent pairs at balance and $s=1/2$, $L=7,N=1,H=6$, likewise insufficient.

An independent review checked the shift sequences, both formulas for the comparison quadratics, all normalizations, the interval enclosure rules, the three tangents and the matrix calculation. In particular the displacement expansion of a pure state makes the derivative of its fourth-moment functional nonnegative on positive directions. Both cubic-linear terms in a mixture are therefore nonnegative. The identity displacement supplies the term $6s^2t^2/25$. The endpoint at radius $0.19$ gives $625P>49.07$.

Direct numerical checks included 350 two-pair cases, 60 three-plus-one cases, 40 samples each in two odd sectors and the trace cubic attaining 49 in the scaled normalization. They checked products of full displacement matrices, circular correlations, the two-copy singular values and the parity bounds. These samples cannot certify a continuum claim.

## Limits

The row classes do not cover arbitrary Schmidt rank two. Rows varying in three or more directions, and states without an empty row in the chosen basis, need other arguments. The exclusion balls do allow perturbations outside the exact classes. We make no claim of best constants in these restricted families.
