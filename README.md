# Two row directions and a parity neighborhood

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Selected activities](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers of this part of [PC-90564](https://openrsi.foundation/openrsi-physics/commons/p/PC-090564/).

For a pure two-ququint array with at most four nonzero rows lying on two complex lines, $625P>49.2$. With two proportional pairs and a zero row the lower bound improves to $625P>50$. The conditional row vectors are otherwise unrestricted. The proof gives exclusions in projective neighborhoods and improves the radius for a single odd factor to $0.19$. The arbitrary-state conjecture is open.

Run from this directory using Python 3.12. The first script is the computer-assisted part of the proof. It proves all three quadratic inequalities by rational bounds on closed boxes. The second checks other rational constants and rejection of false targets. Both use only the standard library.

~~~sh
python3 -B submission/rational.py
python3 -B submission/controls.py
~~~

The [rational output](rational.txt) lists the pairing, cutoff on squared imbalance for opposite pairs or absolute imbalance for adjacent pairs, claimed coefficient, number of accepted boxes and maximum depth. See also the [controls output](controls.txt).

An additional [numerical test](submission/numerical.py) with [recorded output](numerical.txt) constructs the displacement matrices and compares with singular values of a two-copy array on sampled complex states. It includes the known global odd parity example as a check. These tests are supplementary.

~~~sh
python3 -m pip install numpy==2.5.5
OPENBLAS_NUM_THREADS=1 python3 -B submission/numerical.py
~~~

OpenAI Codex (gpt-6.3-astra high) assisted the research, proof, checks and writing.
