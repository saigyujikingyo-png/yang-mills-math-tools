# 原始归一与独立复算记录

本轮使用 [十月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的归一酉表示。[矩阵价与弦长](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 及[概率 Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L184-L200) 对应固定文件 SHA-256 为 6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8。[原 Wilson 作用及配分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 对应文件 SHA-256 为 8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c。不同轴周期用同一种面价和正边先验。本文的二阶展开未经形式化。

## 直接依赖

* [FRAME (S1)–(S9)](../small-frame71/FRAME.md) 给真实根切片、固定根正交体积和酉映射，SHA-256 为 971f5805f5f20d1fe7aa7d79168ee6ca36693acec477e10218426b0d71e43228。
* [ELECTRIC (S11)–(S14)](../small-frame71/ELECTRIC.md) 给固定根电核和单边归一。SHA-256 为 1a681fba1a8f2c2ecdfbf3b9b984421bb801aee6fb45174d56ed742210d2d06e。本文 [ZERO](ZERO.md) 另取零均值规变，端点的根密度保持原样。
* [第 71 轮四边闭环说明](../small-frame71/SOURCES.md) 推导单步径向 \(SU(2)\) 卷积和根 Jacobian。SHA-256 为 f33e28ddd4b0e89a508effbb0d8bc60fd32fe2222bb0a79ea033e2e3e31fd329。

## 重放

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb72/check.py

只用 Python 3 标准库，不联网、不写文件，全部输入随脚本给出。SHA-256 为 9d27fc4a1fc577853f85bc37cfb66f96642fae6559e9b022d8a93c8c741e6ebe。用 -IOB 运行同样通过。脚本的判断使用显式异常。

1. 在四边闭环用基本 \(SU(2)\) 的真实四元数乘法核对 (C1) 的两个根列体积，以及 (C3) 中根规变映射的有限差分。误差分别为 \(6.67\cdot10^{-16}\) 和 \(2.45\cdot10^{-10}\) 以下。对六个动量试例，用独立中心差分核横向度量二次项，误差约 \(3.00\cdot10^{-9}\)。再用单轴背景的实际协变旋度核每个动量的广义特征值前六个幂和，与两份颜色协变谱的最大相对差低于 \(10^{-14}\)。
2. 对 \(a=(\mathrm i,2\mathrm j,\mathrm i+\mathrm k)\) 取三个不对易四元数。每个空间面以 \(\mathbb Q[t,u]/(t^3,u^3)\) 展开原链接 \(e^{t a_i+u v_i}\)，对反向边先将两个向量同时取负。单边指数只需到总次数四，完整面价中 \(t^k u^2\) 系数乘二为 \(H_k(v,v)\)。对单面 12 个实变量极化得到三个有理数 Hessian 矩阵，乘 48 后均为整数。
3. 在 \(4^3\) 上对所有 63 个非零动量，平移因子为四次单位根。用实化 \(18\times18\) 整数矩阵，取 \(P=\ell I-d(p)d(p)^*\)，按颜色复制，精确检验 \(P^2=\ell P\) 和秩，再计算 (C23) 的完整一阶算子、其平方迹及 (C24) 的磁电抵消。逐频 (C24) 全部成立。只取电贡献，按 \(\ell=2,4,6,8,10,12\) 分别把 \(\ell\operatorname{Tr} M_h/2\) 求和，得到
\[
       392/3,\quad 952/3,\quad 1232/3,\quad 896/3,\quad 1736/15,\quad 56/3 .
\]
这些数还要各乘相应 \(\omega'(\ell)\)。因此若省略商度量，此反向核算会失败。
4. 再取 \(4\times5\times4\) 的 79 个非零动量，用每个 \(E_p\) 的正交基和原磁 Hessian 在 (C19) 分别求和。电贡献约 \(236.0271794013483\)，磁贡献约 \(-265.9773416946865\)，与协变公式总数 \(-29.950162293338202\) 的残差约 \(2.14\cdot10^{-14}\)。脚本另查每个横向基的散度，避免误用复共轭。
5. 在四边闭环上进一步对两端独立作共轭平均。用前一轮径向卷积记号，\(a=n|q|,\ b=n|q'|\)，\(n=4\) 时确切径向酉核为
\[
   \frac{n^{3/2}}{2\pi^2 a b}\sum_{j\ge1}
       (c_j/(j c_1))^n\sin(ja)\sin(jb).
\]
角度平均用 \(E\chi_j(v)=\chi_j(a)\chi_j(b)/j\)。取 \(q=(n\beta)^{-1/3},\ q'=q+\tau/\sqrt n\)，\(\beta=1024,4096,16384\)，用 320 和 640 两版网格、\(x\le12\tau,\ j\le9/\tau\) 的截断求和。与相应径向自由核之比减一再乘 \(\beta\)，得到 \(1.9819832,1.9798701,1.9793425\)。这是辅助的一维体积与归一检查。
6. 用有理数重算 (C10) 的 \(-3/100\) 误差指数和 (C19) 的窗口余项。脚本中的浮点与截断检查只核系数、符号和归一，统一误差及极限使用各页证明。
