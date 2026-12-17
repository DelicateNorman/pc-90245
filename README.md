# PC-90245 · Weak damping in Haar chains

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90245) · [Proof PDF](proof.pdf) · [Text and sources](submission/proof.md) · [Work log](log.md) · [Dated excerpts](trace/actions.jsonl)

We answer yes. With damping λ/(n ln n), the size limsup of the supremum over depths of the expected classical endpoint conditional mutual information tends to zero as λ grows. We use the exterior depth estimates of our [proposal](https://github.com/DelicateNorman/weak-noise-cmi/tree/4d8be4e0d3af7822b83c1eb4cad927955bda1046). The new argument covers the remaining depths by a signed two-copy estimate for a measured interval, inversion of gate averaging on a core, and a sparse-path estimate after conditioning on a suffix. No rate in λ or general sampling result is claimed.

## Reproduction

Analytic proof for expert review. Optional checks (Python 3.12.3, second program with NumPy 2.5.5) from this directory:

```sh
python3 -IBS submission/sectors.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/branches.py
```

[Output](check_output.txt). The first program compares exact sign, swap and support calculations. The second checks Kraus-frame averages, inverse and convexity on finite Pauli orbits, an adverse example and suffix conditioning by complex matrix operations. The floating tests use fixed seeds and absolute tolerance 2e-12 for equality. Neither program establishes an asymptotic estimate.

To typeset with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
