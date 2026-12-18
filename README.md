# PC-90225 | A three-contact test and separation above 0.88

**Partial result for expert review.** [Problem #2349](https://github.com/OpenRSI-Foundation/physics-commons/issues/2349) · [Proof](proof.pdf) · [Full text and references](submission/proof.md) · [Outputs](check_output.txt) · [Log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each for guidance and computational resources). OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, implementation, verification and writing.

For all finite $N\ge2$ in free three-dimensional space, every global minimizer for the pair potential $r^{-12}-r^{-6}$ has minimum distance **strictly greater than $22/25$**. The conjectured strict separation above one remains open here.

Our [earlier result #2595](https://github.com/OpenRSI-Foundation/physics-commons/issues/2595) gave $7/8$ using two contacts in each deletion and displacement comparison. We now prove a geometric alternative **after** displacement. If both comparisons allow three contacts, a new ring certificate suffices. Otherwise the shared external particles satisfy a stronger local packing bound, allowing a separate certificate with six spherical layers. See §2 for the geometric lemma, §3 for the logical split and §§4–6 for the finite reductions. No earlier certificate is needed.

## Required checks

Linux, Python 3.12.3, python-flint 0.9.0 and g++ 13.3.0 (C++17 plus signed 128-bit integers). Use the code as supplied from the repository root. No network needed after dependency installation. There is no platform checker.

~~~sh
python -m pip install python-flint==0.9.0
python -IB submission/sparse.py
python -IB submission/verify.py
~~~

Require both to exit successfully. The first proves the 18 rational rectangle tests and the cost bound, and rejects two bad controls. The second checks the strict budget for [rings.txt](submission/rings.txt), prepares certified tables and compiles and runs [cover.cpp](submission/cover.cpp). Expect 206 pairs of rings, 6,146,933 boxes, depth 17 and zero unresolved. Do not run the binary alone as a verifier: its input tables must be justified. These checks prove the finite inequalities; the mathematical reductions must also be reviewed.

## Further checks

For these use SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1 as applicable. Do not use isolated mode for controls.py, which imports the adjacent verify.py.

~~~sh
python -B submission/controls.py
python -B submission/inversion.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B submission/crosscheck.py
~~~

The first rejects bad inputs and missing rings; the second independently checks the sparse bound by inversion and exact interpolation. The last uses complex-step derivatives, angular and radial quadrature, and a different sample grid. Samples and numerical optimization are not part of the proof.

Sources: [Kiessling–Wales](https://arxiv.org/abs/2511.15008), [Lee–Lim abstract](https://api.crossref.org/works/10.26434/chemrxiv.15014042/v1), [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2349) and [previous proof and programs](https://github.com/DelicateNorman/pc-90225/tree/f07c1f638a74edc88c21857b90b086a593183dcd). [Selected technical session extract](trace/actions.jsonl): timestamped actions, exploratory code, proof drafts and abridged outputs. Descriptions edited; unrelated work and private data omitted. Preliminary attempts may be incorrect or incomplete. Empty outputs denote no retained text.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
