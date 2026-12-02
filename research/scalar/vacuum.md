# 阶段十二　真空归一化后，局部标量的一阶与二阶响应

在三维周期空间切片上保留全部空间链接，边长 \(L\ge4\)。物理时间无限，使用有限空间体积的唯一正基态。记时间耦合 \(\beta=\beta_t>0\)，空间耦合 \(s=\beta_s\)，\(V=\sum_pP_p,\ P_p=\operatorname{Tr}(U_p)/2\)。令 \(\Omega_s,\Lambda_s\) 为 \(T_s=e^{sV/2}Ke^{sV/2}\) 的正基态和最大本征值，\(K\) 为独立空间链接的 Wilson 卷积。在规范不变函数上这给出与全层时间链接积分相同的作用。定义真空归一化的一步传播
\[
 D_s F=\frac{T_s(\Omega_s F)}{\Lambda_s\Omega_s}
      =\frac{K(h_s F)}{Kh_s},\qquad
 h_s=e^{sV/2}\Omega_s,\qquad \Lambda_s h_s=e^{sV}Kh_s .
\]
它保持常数，平稳测度为 \(\Omega_s^2\,dX\)（基态取单位范数）。这使得标量的真空连通关联可以直接写成中心化函数与 \(D_s^j\) 的内积。由于有限空间上正核紧且首本征值简单，在 \(s=0\) 附近基态可解析选取。以下均先在固定 \(L,\beta\) 求导。[Creutz 的 Wilson 转移矩阵](https://doi.org/10.1103/PhysRevD.15.1128)

## 一阶响应对任意时间耦合有局部界

令 \(A=I_2(\beta)/I_1(\beta)\)，\(B=I_3(\beta)/I_1(\beta)\)，\(a=A^4\)，则 \(K P_p=aP_p\)。写 \(u_s=\log h_s\)，在不影响 \(D_s\) 的加法常数外有 \(u'_0=V/(1-a)\)。由此在任意边界 \(X\)
\[
 \left.\partial_sD_sF(X)\right|_{0}=
 \frac1{1-a}\sum_p\operatorname{Cov}_{K(X,\cdot)}(F,P_p).
\]
给定 \(X\) 后 \(K\) 是乘积概率，因此只有与 \(F\) 的支撑共边的小方格需要计算。对任意逐边 Lipschitz 的实函数 \(F,G\)，记 \(\mathrm{Lip}_e\) 用单位四元数在 \(\mathbb R^4\) 的弦长定义。依次揭示链接，对条件期望鞅差作乘积求和。每步的条件协方差可用两个独立复制的函数差之积的一半表示，给出
\[
 |\operatorname{Cov}_{K(X,\cdot)}(F,G)|
 \le(1-A^2)\sum_e\mathrm{Lip}_eF\,\mathrm{Lip}_eG .
\]
这里半个平均替换距离平方为 \(1-|\mathbb E(Y_e\mid X)|^2=1-A^2\)。每条边邻接四个空间面，归一化迹逐边的 Lipschitz 常数至多一。故
\[
 \left\|\left.\partial_s D_s F\right|_0\right\|_\infty
 \le\frac4{1+A^2}\sum_e\mathrm{Lip}_eF .
\]
上界与体积无关，在 \(\beta\to\infty\) 时仍有意义。

## 二阶只涉及两圈邻居，却能增长

对 \(\Lambda_s h_s=e^{sV}Kh_s\) 的对数再求一次导数，有
\[
 (1-K)u''_0=\operatorname{Var}_{K(X,\cdot)}(V)/(1-a)^2-(\log\Lambda)''_0 .
\]
常数由对整张切片取乘积 Haar 平均确定。展开方差，余下只有同一小方格和共边小方格。给共边的 \(p,q\) 选择共同边方向相消的绕行，记并合外轮廓的归一化迹为 \(P_{pq}\)，折弯的非共面轮廓也包括在内。下表给出 \(u''_0\) 去常数后的分量，整个表达式中每项乘以
\[
 d(\nu)=\frac{\nu-a^2}{(1-a)^2(1-\nu)} .
\]

| 链接支撑 | 本征函数分量 | \(K\) 本征值 \(\nu\) | \(\lim_{\beta\to\infty} d(\nu)/\beta^2\) |
|---|---|---|---:|
| 同一面，每面一次 | \(P_p^2-1/4\) | \(B^4\) | \(-1/144\) |
| 共边有序面偶，共边自旋零 | \(P_{pq}/4\) | \(A^6\) | \(1/108\) |
| 同一有序面偶，共边自旋一 | \(P_pP_q-P_{pq}/4\) | \(A^6B\) | \(-1/468\) |

共边 Haar 积分给 \(P_{pq}/4\)，余下是伴随表示。同一面的结果来自 \(\chi_1^2=1+\chi_2\)。方差中 \(K(P_pP_q)-a^2P_pP_q\) 对每个本征分量贡献 \(\nu-a^2\)，解 \(1-K\) 给表中的系数。[共享边的电理论核](colour.md) · [Kogut–Susskind 的电磁 Hamiltonian](https://doi.org/10.1103/PhysRevD.11.395) · [GitHub 的群转子与磁面约定](https://github.com/tobiasosborne/Lattice-gauge-theory-and-tensor-networks/blob/3c2d329a677d1779ef89e62e9827ce2ad329ce0d/Long-paper/TNS_for_LGT.tex#L662)

对一步的归一化核求导，得到
\[
 D''_0F=\operatorname{Cov}_K(F,u''_0)+
        \operatorname{cum}_K(F,u'_0,u'_0).
\]
乘积概率下，不连通的三变量累积量为零。故即使整张空间格都参与积分，二阶响应仍由距 \(F\) 最多两次面邻接决定。为判断大小，考察同一个局部标量在 \(\beta\to\infty\) 时的值。对任何有限自旋多项式有 \(\beta(K-I)\to\tfrac12\sum_e\Delta_e\)，归一化为单位 \(S^3\) 上 \(-\Delta\) 的本征值 \(n(n+2)\)。二阶微分算子的乘积法则给
\[
 \beta\operatorname{Cov}_K(F,G)\longrightarrow\sum_e\nabla_eF\cdot\nabla_eG,\qquad
 \beta\operatorname{cum}_K(F,G,H)\longrightarrow0.
\]
因 \(1-a\sim6/\beta\)，若 \(U_2\) 是表中各分量乘最右列再求和，则
\[
 \lim_{\beta\to\infty}D'_0F=\tfrac16\sum_e\nabla_eF\cdot\nabla_eV,\qquad
 \lim_{\beta\to\infty}D''_0F/\beta=\sum_e\nabla_eF\cdot\nabla_eU_2 .
\]
所有导数均在 \(s=0\) 取值，右端为指定边界 \(X\) 处的函数值。

取原点出发的 \(xy\) 小方格为 \(F\)，仅原点的一条正向 \(x\) 边取 \(U=\cos\theta+i\sigma_z\sin\theta\)，其余链接为单位元。沿两个横向色方向的迹导数均为零，剩下的导数为有向边关联数乘一个正弦。对含探针的两圈邻居精确求和如下。即使取相反符号的二阶响应，两者都使对所有背景一致的二阶有界性失效。[有理数复算](vacuum.py) · [对完整格点势做有限差分的独立核验](../test_interface.py)

| \((\cos\theta,\sin\theta)\) | \(\lim D'_0F\) | \(\lim D''_0F/\beta_t\) |
|---|---:|---:|
| \((3/5,4/5)\) | \(56/75\) | \(-22/675\) |
| \((0,1)\) | \(7/6\) | \(43/702\) |

**阶段判断。** 真空归一化保留了局部性，并消去了第一阶裸耦合发散。二阶的真实响应已经允许线性增长，逐阶要求同一种绝对常数会失败。连续时间的自然组合是 \(\lambda=s\beta_t\)。单步变动在物理块中累积，必须估计按真空测度平均后的整段传播，并在空间格距改变时继续追踪这个估计。已知的固定空间格距 Hamiltonian 强耦合界以及传给连续纯相所需的上下极限条件列在[阶段五](../columns/hamiltonian.md)。

~~~bash
python3 -B -m scalar.vacuum
~~~
