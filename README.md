# Bell pairings and tensor powers of the determinant

Zirun Nie · Qiuzhen College, Tsinghua University · 12 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/determinant-bell-pairings/) · [TeX source](paper.tex)

## Regularized geometric entanglement of the antisymmetric state

What is the regularized geometric measure of the antisymmetric state?

For the d-party pure Slater determinant with d orbitals, the answer for d = 4 and d = 5 is (d/2) log₂ d bits. It also gives the regularized relative entropy of entanglement against fully separable states and the regularized logarithmic generalized robustness. This answers the corresponding rank-one cases of question (iv) of Zhu, Chen and Hayashi.

For d = 3, 4, 5, write n = 2m + r with r = 0 or 1. The maximum squared product overlap on n grouped copies is d^(−dm) (d!)^(−r). All maximizers use the same perfect matching of 2m copies into maximally entangled pairs in each laboratory. The remaining site, when present, carries an orthonormal basis across the parties. The three-party value was obtained by Ximing Wang. The classification of optimizers also gives all pure and mixed inputs attaining the qutrit Werner–Holevo maximal output operator norm.

For any auxiliary d-linear form B the norm of B tensored with 2m + r determinants, divided by (d! / d^(d/2))^m, becomes constant in m for each parity. The starting bound depends only on d. A separate rigidity argument works in any dimension d ≥ 3 under the pairing formula for all even powers. The unconditional results cover d = 3, 4, 5.

## 反对称态的正则化几何纠缠度

反对称态的正则化几何纠缠度是多少？多份一起测量时，什么样的乘积向量最优？

对四方四轨道、五方五轨道的纯 Slater 行列式态，正则化几何纠缠度分别为 4 比特和 (5/2) log₂ 5 比特。任意份数的最优值都由两两配对给出。我们还刻画了三、四、五方的全部最优解。每个实验室必须采用相同的配对，各对使用相同的最大纠缠向量（可差相位），奇数份时余下一份在各方组成一组标准正交基。这里的四方态与两个四维系统上的混合反对称态分属不同的问题。

## Relation to earlier work

Zhu, Chen and Hayashi established the relation between the three regularized measures and asked for the values for antisymmetric projector states. Ximing Wang gave the all-copy formula in dimension three using a unitary moment argument. This paper develops a unitary differentiation identity, a signed fourth moment estimate and a polynomial bound for dimension five. Purity increments give a uniform finite stabilization theorem. Repeated Bell contractions rule out both weak pair correlations and hidden higher-order correlations in maximizers.

[Zhu, Chen and Hayashi, question (iv)](https://arxiv.org/pdf/1002.2511#page=42) · [Proposition 19](https://arxiv.org/pdf/1002.2511#page=31) · [Wang, three-party formula](https://github.com/vexpaer/justsomepaper/releases/tag/qutrit-werner-holevo-all-tensor-powers-v1.0.0) · [Carando and Rodríguez](https://arxiv.org/abs/1810.09373) · [Collins and Śniady](https://arxiv.org/abs/math-ph/0402073) · [Werner and Holevo](https://arxiv.org/abs/quant-ph/0203003)

## Verification and scope

The program checks 1,272 entries of the inverse Gram identities, all 354 contraction tests across six explicit fixtures, the signed moment constants, the polynomial majorant and the finite incidence estimates. It also runs 20 numerical instances of the pairing, integration by parts and gluing identities. These checks do not replace the proofs for all dimensions and inputs covered by the theorems.

Run `python verify.py` with Python 3.10 or later and NumPy. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

Astra, an AI assistant from OpenAI, developed the proofs, checked the literature, and wrote the paper and test program. The model belonged to the GPT-6 family. The preprint has not undergone independent peer review or full formal verification.

PDF SHA-256 `a6d270848307306624a20ed6a63211f0a3503850b50dd31d9cbcce973c1c5bc8`.

## Citation

Zirun Nie. Bell pairings and tensor powers of the determinant. Preprint, version 1.0, 12 December 2026. https://ghoulrabbit.github.io/determinant-bell-pairings/
