# 中心平坦井的根切片与原 Wilson 电核

三维空间周期 \(L_i\ge4\)，\(V=\prod L_i,\ L=\max L_i\)。群为固定紧连通简单 Lie 群，表示忠实酉。用归一实 Hilbert–Schmidt 度量，正边概率 Haar，每个电边先除真实单边积分 \(z_\beta\)。写 \(\tau=\beta^{-1/2}\)，\(\mathcal R\ge1\) 为根到各点最大有效电阻与 1 的较大者。所有坐标范数均用未归一的计数二范数。固定一组中心缝，把它平移到单位元。记 \(k_\beta\) 为保留根约束、在酉切片坐标中的对称电核，\(h_\tau\) 为切片上协方差 \(\tau^2 I\) 的 Gaussian，\(\mathcal K_\beta,H_\tau\) 是相应算子。

## 结果与使用范围

1. [FRAME (S1)–(S9)](FRAME.md) 证明 \(\|y\|\le c/\sqrt{\mathcal R}\) 上的单射图。根固定为单位，横向表 \(D^*y=0\) 包含全部常值方向，余下的同时共轭作用留在函数空间。切片密度是 \(a_o(y)=j_G^{2V+1}J_o(y)\)，其中 \(j_G=1/\operatorname{vol}(G)\)，\(J_o(0)=V^{-d/2}(\det{}'\Delta_{\rm scalar})^{d/2}\)，\(d=\dim G\)。积分规变的 Gram 体积与相应轨道体积正好抵消。
2. [ELECTRIC (S10)–(S17)](ELECTRIC.md) 在上述球上给出绝对差行积分上端 \(C_G w(y)\)，其中 \(w(y)=\mathcal R(\|y\|^2+V/\beta)\)。取中点后，电价在场差与规变同时反号时不变，余项始于四阶。利用真实核的行积分上端和稍大球的缺额，可免去大规变积分的逐点估计。
3. [COLLAR (S18)–(S21)](COLLAR.md) 控制不同中心井之间的弦距、穿越图边界的费用及原转移的一步切分误差。该页给的是绝对误差，不能直接除以随 \(V\) 指数变小的首值。
4. [NARROW (S22)–(S28)](NARROW.md) 在 \(4\le L_i\le\beta^{1/100}\)、\(\|y\|,\|y'\|\le R_*=\beta^{-1/4}\) 上同时夹住 \(k_\beta\) 和 \(h_\tau\)。两侧 Gaussian 的宽度为 \(\tau(1\pm b)\)，振幅为 \(1\pm a\)，其中 \(b=C_G\mathcal R R_*^2,\ a=C'_G V\mathcal R R_*^2\)。差核有逐点非负的上端，其 Fourier 乘子至多为 \(2a\widehat h_\tau\)。任一支撑在球内的实乘子 \(B\) 都有 \(\|B(\mathcal K_\beta-H_\tau)B\|\le2a\|BH_\tau B\|\)。该式适用于真磁半权。此处 \(a/(\beta V)^{-1/3}\le C_G\beta^{-7/60}\)。
5. [OBSTRUCTION (S29)–(S32)](OBSTRUCTION.md) 给出单个 Gaussian 过窄时的严格反例。中尾的度量亏损使真实相对差达到 \(c_L R_*^2\log\beta\)。两端作独立共轭平均后，仍无法由 \(C_L R_*^2 h_{\tau(1+C_L R_*^2)}\) 加超多项式小的行尾控制。
6. [RELATIVE (S33)–(S41)](RELATIVE.md) 进一步保留了实际输入的二次坐标矩。在 \(V\mathcal R\lambda^2\le c_G,\ \beta\ge C_G V^2\mathcal R\) 时，对任一支撑在 \(\|y\|\le\lambda\) 内的有界实乘子有
\[
 \big\|w^{-1/2}B(\mathcal K_\beta-H_\tau)B w^{-1/2}\big\|
                                \le C_G\|B H_\tau B\|.
\]
这里反对称双线性括号把度量误差写成两端共用的向量卷积，避免给 \(\|y\|^2\) 另乘 \(V\)。上面的小球 \(R_*\) 满足这一条件，未加权的相对误差改进为 \(C_G L\beta^{-1/2}\)。

令 \(y_{x,i}=q_i+z_{x,i}\)，各方向的 \(z\) 平均为零。用 \(\kappa=(\beta V)^{-1/3}\) 和 \(q_i=\kappa x_i,\ z=\tau Z\) 时，低坐标 \(x\) 一步自由协方差是 \(\kappa I\)，高坐标 \(Z\) 为 \(I\)。这一接口只涉及电卷积。磁势的快慢分离、井外排除及整个转移的低谱需要另外的估计。以上有限格结果没有推出指定物理尺度上的质量隙。

## 独立复算

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-frame71/check.py

也可在本目录运行

    python3 -IB check.py

脚本只需要 Python 3 标准库，不读外部数据，不联网，不写文件。见 [SOURCES](SOURCES.md) 的固定版本、脚本哈希、根行列式、四元数电核对照和精确有理数检验。
