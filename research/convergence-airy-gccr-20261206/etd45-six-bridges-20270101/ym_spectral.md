# AS｜从谱重数到真实 Wilson 短矩的双阈值证书

**P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING · PROVED-DRAFT / CONDITIONAL。物理间隙 OPEN。** 本节仅替代 [ETD44-NVLB 的 LC1](../etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md) 在**只问谱阈值**时的最后计算步骤，不输出近似长时算子。基线 [539aeb5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478)。固定实际各向同性四维纯 SU(2) Wilson 律，有限空间格，原来的物理 Gauss 空间及所有要求的电扇区。采用 LC1 §2 的无钉扎、固定背景合同，保留真实磁乘子、重数与相位。不将有符号扭转迹当正算子，不在各扇区单独归一化。时间步数取 $N$，$Na\to\tau>0$。

**可执行的目标。** 给定 $0<g\le1,\ N\ge16$，设 $m=\lceil\log_2(192N/g)\rceil$。取得**原始**全块矩 $PG^jP$（$1\le j\le m$）的相对算子误差至多 $g/(14400Nm)$ 后，下述检验能认证

$$
\left\|(G/\lambda_1)^N|_{\Omega^\perp}\right\|
   \le (1+g/(4N))^{-N}\le (1+g/4)^{-1},
\qquad \lambda_1=\|G\|.
$$

“能认证”有两个精确定义。任何一次通过均充分。若真实 $\lambda_2/\lambda_1\le1-g/N$，在所给误差下必存在可通过的试探点（另须确切判定保留空间上的矩阵不等式）。第二句是检验的分辨率定理，不能当作第一句的先验输入，也不说明真实 Wilson 律达到该裕量。与 LC1 对照，这里不要求返回 Krylov Gram 的最小特征值，也不预先输入精确 Perron 根。原始矩积分、保留空间本身的坐标与算子范数证书仍需支付。

## 两篇原文到底提供了什么

固定 OpenAI/math [a2bbc6f](https://github.com/openai/math/commit/a2bbc6fd79ca59f967fa6599169d1e688ca75185)，2026-12-30 版。阅读的是下列证明段落与接口。未独立验证两卷全部算术构造或重放 [389 的 Lean 范围](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/389.md)。AS 的算子证明不以这些算术主张为前提。

* **II，[§25，引理 A reflected logarithmic derivative、Reading a single multiplicity 及 Exact comparison on the curve](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L22591-L22692)**。单侧分布在反射和缓增条件下可截尾，Laplace 延拓排除一侧极点，反射排除另一侧。边界的 Poisson 主部以零点阶数为原子质量。随后用 $T^{-1}e^{-ibx}\eta(x/T)$，其中 $\eta$ 光滑支于 $(1,2)$ 且积分为一，避开紧支误差，有限测度残项只留 $O(T^{-1})$。频域由缓增性获得可积支配，逐个读出原子重数，**穷尽性依赖纯点谱**。检验其边界：在频域加一段非负光滑紧支密度，各单点权不变，逆变换仍属有限测度，却可以把连续质量放到零能附近。故无限体积逐原子匹配不排除无隙连续谱。
* **VII，[§3，Multiplicity of a type 及 Recognition 的结尾](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L1206-L1265)**。各列递推只给可能的根。分离各型矩阵、在给定直线上消掉交换子、用对角矩阵单位计整重数，再由完整幂和恢复特征多项式。**[§10，推论 10.3](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L3182-L3249)** 另需上拉同时保持 Dirichlet 商和常数正交性，剔除残谱，控制连续与尖点两部分，才由 $1/4+r^2$ 得全形域界。Wilson 没有这里的 Hecke 分离、无穷处 tempered 参数或该 Casimir 恒等式。可迁移的要求是计全阈上维数，并在原内积中把例外方向限制为至多一个。这里不能搬用数值 $1/4$。下文的 $\delta=1/4$ 只是独立选取的高荷尾预算。

## AS1｜从单点探测失败改为阈上正惯性

**失败。** 单个正探针给慢模的权重可以是 $2^{-N}$，即便慢模的 $N$ 步特征值趋近一，单源读数变化仍不过 $2^{-N}$。只比较单点又有 II 上述连续谱反例。回攻使用 VII 的完整重数要求和 [Haynsworth 分块惯性公式](https://en.wikipedia.org/wiki/Haynsworth_inertia_additivity_formula) 的配方思路。以下直接证明包括阈值等号的变体。

取 LC1 (2.1)–(2.3) 的联合荷投影 $P$ 使 $Q=I-P$，$\|QGQ\|\le\delta\lambda_1$，$\delta=1/4$。要做有限矩阵检验需截所有空间边，单截边界则下式仍是算子判据。有限格上取 Perron 单位向量 $\Omega$，按重数排序。令 $x>0$ 是外部试探值而非待证特征值，分块

$$
 W=G/x=\begin{pmatrix}A&B^*\\ B&D\end{pmatrix},\qquad
 d=\|D\|<1,\qquad H(s)=A+B^*(s-D)^{-1}B,\quad s\ge1.
$$

定义 $n_+(J)$ 为严格正谱子空间维数。用 $u\in P\mathcal H,v\in Q\mathcal H$ 配方，得

$$
\langle(u,v),(W-sI)(u,v)\rangle
=\langle u,(H(s)-sI)u\rangle-
\|(s-D)^{1/2}(v-(s-D)^{-1}Bu)\|^2 .
$$

右边任一正子空间向 $u$ 的投影为单射且仍正，反向取括号为零的图子空间即可。因此 $n_+(G-xsI)=n_+(H(s)-sI)$，阈值相等不计正。即使角动量或电荷简并，也按维数计。漏掉奇扇区若导致 $\|QGQ\|/\lambda_1>1/4$，应在准入时拒绝。

**卡点。** $H(s)$ 仍含无限的高荷返回。直接构造返回基底会重新遇到 LC1 §5 的病态 Gram。

## AS2｜短矩到首返，给逆卷积付误差而不除以 Gram

**失败。** 逐项对三角递推取绝对值，即使 $\|M_j\|\le1$ 也可能只得到 $e_j\le b+\sum_{i<j}e_i$，给出 $2^{j-1}b$。重读 [Bourgain–Grünbaum–Velázquez–Wilkening，arXiv:1302.7286v1，第 6 页](https://arxiv.org/pdf/1302.7286v1#page=6) 的左右首返恒等式。原文处理酉演化的子空间返回振幅，此处只复用代数分解，稳定常数由实际正块导出。

在 $z^{m+1}=0$ 的截断多项式代数中作非交换系数卷积，$M_0=I_P$，$M_j=PG^jP/x^j$。每条传播按首次回到 $P$ 分组，等价于在形式级数 $I-zW$ 上消元，得

$$
 M(z)^{-1}=I_P-\sum_{j=1}^m F_j z^j,\qquad
 F_1=A,\quad F_j=B^* D^{j-2}B\quad(j\ge2).
$$

实现可用 $F_j=M_j-\sum_{i=1}^{j-1}F_iM_{j-i}$。这并没有假定 $M_j$ 彼此可交换，也不要求在 $z=1$ 求 $M$ 的无穷级数。$H(s)$ 的前 $m$ 项为 $\sum_{j=1}^m s^{1-j} F_j$。

假设 $\|W\|\le2,d\le1/2$，由 $W\succeq0$ 得 $\|B\|^2\le\|A\|d\le1$。系数算子范数之和 $\|\cdot\|_*$ 次乘，故 $\|M^{-1}\|_*\le1+2+1/(1-d)\le5$。Hermitian 输入矩的扰动总和 $e=\sum_{j=1}^m\|\widehat M_j-M_j\|<1/5$，零阶精确。逆差恒等式及 Neumann 级数给出

$$
 \|\widehat M^{-1}-M^{-1}\|_*\le\frac{25e}{1-5e}.
$$

逆的系数仍自伴（对整个逆取伴随）。对任意 $s\ge1$，$\widehat H_m(s)=\sum_{j=1}^m s^{1-j}\widehat F_j$ 同时满足

$$
 \|\widehat H_m(s)-H(s)\|\le E,\qquad E=\frac{25e}{1-5e}+4\,2^{-m}.
$$

尾项来自 $\sum_{j=m+1}^\infty d^{j-2}\le4\,2^{-m}$。仅是数学误差界，浮点反演与谱判定另付舍入区间。数值例中 $D$ 为一维而 $P$ 二维，$B^*B$ 奇异，$M_1M_2\ne M_2M_1$，仍可恢复全部截断系数。

## AS3｜双阈值代替外部 Perron 归一化

**失败。** 若用 $\|PGP\|$ 直接代 $\lambda_1$，固定相对误差在 $N$ 步后呈指数累积。一个极端例子是 $G=|w\rangle\langle w|,\ \|Qw\|^2=1/4,\ \|w\|=1$，此时原始 $\lambda_1=1$，压缩根为 $3/4$。对照 [Anthropic，spinless modular bootstrap v1，第 2–3 页](https://hexagonmath.org/pdf/2611.00174v1#page=2) 的真空项与其余谱分开验号，以及 VII §10 对残谱单独收费的步骤。这里不用模不变性，也不继承其上界方向。

令 $y=1+g/(4N)$。在同一 $x$、同一组实际矩、全部要求扇区直和上，仅须

$$
 n_+(\widehat H_m(1)-(1-E)I)\le1,
 \qquad n_+(\widehat H_m(y)-(y+E)I)\ge1 .
$$

前式给 $\lambda_2\le x$，后式给 $\lambda_1>xy$。AS1 及算子范数误差正好对应这里一加一减的符号。故 $\lambda_2/\lambda_1<1/y$，取 $N$ 次幂和 Bernoulli 不等式得到文首结论。一次未通过只表示本证书不能判断，不能反推无隙。外部根的精细先验被两个有符号不等式取代，仍然比较的是**同一个原始 Perron 根**。

## AS4｜试探尺度与可检出性

**失败。** 不知道 $\lambda_1$ 而盲选 $x$，则 $\|M_j\|$ 可能按 $(\lambda_1/x)^j$ 放大，AS2 的误差预算无法兑现。查阅 [Asadi 等与 Aletheia 的附录，Lemma 27，PDF 第 26 页](https://arxiv.org/pdf/2601.23229#page=26)，其分离尺度计数需要小整数系数表示，连续积分不具备此结构。改用 LC1 (2.3) 对末个原始矩建立**同向下界**，然后才做相对网格。

设 $R_j=PG^jP$，$\|\widehat R_j-R_j\|\le\eta\|R_j\|$，$\eta=g/(14400Nm)$，$r=\|\widehat R_m\|$。由 $G\succeq\lambda_1|\Omega\rangle\langle\Omega|$ 与高荷压缩上界得 $\|Q\Omega\|^2\le1/4$，从而

$$
 \tfrac34\lambda_1^j\le\|R_j\|\le\lambda_1^j,\qquad
 \tfrac34(1-\eta)\lambda_1^m\le r\le (1+\eta)\lambda_1^m .
$$

只试 $r/4\le x^m\le4r$。因此 $(\lambda_1/x)^m\le16/[3(1-\eta)]<6$，给出 $\|W\|\le2$ 和 $d\le1/2$。各个 $j\le m$ 均有 $\|M_j\|\le6$，故 $e\le6m\eta$，$E\le g/(24N)$。实作可将 $r$ 换成满足上述两侧界（预算已计入）的范数近似。只有单侧的 $4x^m\ge r$ 也足以保证某次测试的可靠性，上界用来控制搜索范围。

**检验非空。** 设真实 $\lambda_2\le(1-g/N)\lambda_1$。选

$$
 1-\frac{g}{2N}\le x/\lambda_1\le1-\frac{3g}{8N}.
$$

由于 $gm\le g\log_2(192N/g)+g\le\log_2(192N)+1\le N$，该区间满足 $x^m\ge\lambda_1^m/2$ 且在搜索范围内。相邻比 $1+g/(16N)$ 的几何网格遍历上述搜索范围，必落入该区间。对 $u\perp P\Omega$，$\langle u,Au\rangle$ 本身的界不足以控制 $H(1)$，要在 AS1 的**图向量**上排掉真空。取 $J u=(u,(I-D)^{-1}Bu)$，在 $\langle\Omega,Ju\rangle=0$ 的至多余维一子空间，

$$
 \langle u,(H(1)-I)u\rangle
 \le -(1-\lambda_2/x)\|Ju\|^2\le-\frac g{2N}\|u\|^2 .
$$

另一侧直接把 $\Omega$ 放入 $s=y$ 的配方，得

$$
 \langle P\Omega,(H(y)-yI)P\Omega\rangle
 \ge\lambda_1/x-y\ge g/(8N).
$$

两个裕量均严格大于 $2E$，故 AS3 通过。这里只在证明存在裕量时使用真空方向，检验无需预知 $\Omega$。

## 复验和交接

运行 `python3 -B ym_spectral.py`。仅用有理数，对非交换矩、奇异返回 Gram、扰动和、阈值等号，以及 15 个合成对角样本回归。另测带稀有权重的慢模和非法丢扇区。慢模 $1-N^{-2}$、中心隧穿 $1-2^{-N}$ 与有隙 $1-N^{-1}$ 分别模拟不同标度，不能冒充 U(1)、Gaussian 或 Wilson 的实际采样。脚本只认证这些固定算例，未运行 Lean、全格积分或外部独审。

AS1–AS4 为同一个证书的四个障碍与修复，建议按两个来源返回合并记账（AS1–2 的完整阈值读取及稳定恢复，AS3–4 的原始尺度自校准）。未把教材恒等式、额外回归或文献浏览另计。社区 [AI Proved What?](https://aiprovedwhat.com/) 仅用于范围检查，未作为证明。

现场先取完整小格的原始 $R_j$，给出各矩**算子**误差与归一化记录；逐元误差必须另证维数累积。若真实全空间过大，先提供 AS3 两个有符号检验的直接二次型证书，而非只在少量源上判定。把 $a,L,N$、全部保留电扇区、$x,y,m,e$、两个符号裕量和失败的见证向量一起回填。统一 $g>0$ 随细化与空间延拓保持，以及同一相、稠密局部真空场和连续极限的匹配，全部 **OPEN**。若仅获得随体积衰减的 $g$，本式不能给出物理质量间隙。
