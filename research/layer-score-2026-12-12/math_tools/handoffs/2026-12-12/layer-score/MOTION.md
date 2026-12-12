# 同一三圆费用同时支付多个空距

本页加强 [FISHER (F16)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/innovations62/FISHER.md) 与 [DOUBLE (D4)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/innovations62/DOUBLE.md)。本页 \(s\) 是空距起点，与 [BOUNDED](BOUNDED.md) 的耦合插值参数不同。

固定同一原格 \(K_l=T^{l/a}\)，用同一完整 Gauss 热迹 \(F(l)\)，选 \(C_l=\exp[-lF'(R)]K_l\) 及 \(Z_*=\operatorname{Tr}C_R\)。记 \(z(u)=\operatorname{Tr}C_{R+u}/Z_*\)，
\[
 W_l=(C_l+C_{l+\sigma})/2,\quad f_l=(C_{l+\sigma}-C_l)/(\sigma W_l),
 \quad N=(z(-\sigma)+2+z(\sigma))/4 .
\]
取 \(c=R-\sigma-l\)，\(p_l=W_l W_c/(N Z_*)\) 逐点相乘，\(A_l=E_{p_l} f_l^2\)，\(B=(z(\sigma)-2+z(-\sigma))/(\sigma^2 N)\)。三片正律 \(\omega_l\) 的密度为
\(W_l(x,y) C_a(y,y') W_{c-a}(y',x)/(NZ_*)\)。\(H_l\) 表示与对调 \(y,y'\) 的律的 Hellinger 距离，平方取值 \(0\) 到 \(2\)。所有空距均取真实正格步。

## 1　有限格上直接相加

取 \(l_j=s+ja\)，\(0\le j\le m\)，\(v=l_m\le(R-\sigma)/2\)。写
\[
 w_j=A_{l_j}-B,\quad r_j=ja,\quad
 \delta_j=\int f_{l_j}(p_{l_j+a}-p_{l_j}),\qquad
 m_j=\|f_{l_j+a}-f_{l_j}\|_{L^2(p_{l_j+a})}.
\]
\(m_j\) 在相同两片坐标上比较，沿桥条件投影的增量另计。\(A_l\) 单调不增，且 \(B=E_{p_l} f_l f_c\ge0\)。\(c\ge l\) 时由 Cauchy 及 \(p_l=p_c\) 得 \(A_l\ge B\)，故 \(w_j\ge0\)。记
\[
 \mathcal D=\sum_{j<m}H_{l_j}^2,\quad
 \mathcal E=\sum_{j<m}r_j[(a w_j-\delta_j)_+ + H_{l_j}m_j].
                                                                    \tag{13}
\]
对每个 \(j<m\)，随意放置两带，近空距 \(l_j\)，远空距
\(d_j=R-\sigma-L_{-,j}-L_{+,j}-l_j\ge v\)。两条带内部用真路径，空隙使用两个 \(W\)。两带可以依 \(j\) 改变。按原归一，得分差的二次矩为 \(G_j=A_{l_j}+A_{d_j}-2B\)。有
\[
              \boxed{\sum_{j<m} a r_j G_j\le 2\mathcal D+2\mathcal E .} \tag{14}
\]
每一行可用任意同一布局试词的完整响应 Gram 最佳商代替 \(G_j\)。真实位移的均值差必须先除以 \(\sigma N\)，成本在该行同一两带混合律下计算。奇异方向取商空间。

证明如下。由 (F7)、(F13)，有
\[
     \delta_j\le H_{l_j}\big(\sqrt{w_j-w_{j+1}}+m_j\big).
\]
置 \(X=\sum_{j<m}a r_j w_j,\ Y=\sum_{j<m}a r_j w_m\)。则 \(G_j\le w_j+w_m\) 且
\[
 \begin{split}
   X&\le\sqrt{\mathcal D}\left[\sum_{j<m}r_j^2(w_j-w_{j+1})\right]^{1/2}
                      +\mathcal E,\\
   \sum_{j<m}r_j^2(w_j-w_{j+1})
     &=2X-a^2\sum_{j=1}^{m-1}w_j-r_{m-1}^2 w_m
       \le 2(X-Y).
 \end{split}
\]
末项用 \(2Y=a^2m(m-1)w_m\)。所以 \(X\le\mathcal D+(X-Y)/2+\mathcal E\)，即得 (14)。把远臂一开始就按 \(A_{l_j}\) 计会损失这里的边界项。

## 2　只付短侧的余量

固定 \(0<t<2s<R\) 及物理盒 \(R\)。假设沿所考察的细化分支有 \(J_R(t)=F(t)+F(2R-t)-2F(R)\le B_R<\infty\)。格点 \(s\) 向固定物理值取整，保留严格余量。先令 \(a\to0\)，正 \(\sigma\) 向固定小宽度对齐，再令该宽度趋零。凡写 \(o(1)\) 均指这个次序。也可取 \(\sigma\asymp a^{1/4}\)，因为同一盒的解析包络与 (F4) 中的换位余项在此范围内一致。由 (F6)、(F10)–(F12)，
\[
 \mathcal E\le C_R\left(\sigma+a/\sigma+
                         \sqrt{a\mathcal D}/\sigma\right).
\]
特别 \(\mathcal E=o(1)\)。在 [ARC (5)–(6)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/ARC.md) 保留望远镜端点，定义
\[
 \begin{split}
 p_l^0&=C_l C_{R-l}/Z_*,\quad \rho_{2l}=C_l^2/\operatorname{Tr}C_{2l},\\
 g_l&=E_{p_l^0}\log(C_l/C_{R-l}),\quad
 L_R(u)=F(u)-F(R)-F'(R)(u-R).
 \end{split}
\]
这里乘积仍为逐点。四个真圆分支的总长为 \(r=R+(i+j-1)\sigma\)，其起末空距为 \(s+i\sigma,v+i\sigma\)。每支得到
\(2\sum H_l^2\le g_{s+i\sigma}^{(r)}-g_{v+i\sigma}^{(r)}+o_R(1)\)，该处的 \(g^{(r)}\) 用各自周期的切线。若 \(v\le R/2-2\sigma\)，各末点均不越相应的半圈。

换回同一 \(R\) 的 \(g\) 只需 \(O_R(\sigma(1+|\log\sigma|))\)。确实，两种切线只差 \(O_R(\sigma)\)，转化到 \(C_l/\sqrt{Z_*}\) 的共同框架时，两个臂长各变化至多 \(O(\sigma)\)，共同归一比为 \(1+O_R(\sigma^2)\)。取包含归一核及其一阶导的共同非负 \(L^2\) 包络 \(M\)，在 \(M>0\) 处先除以 \(M\)。两个坐标均在 \([0,1]\)，其变动至多 \(C_R\sigma\)。函数 \(xy\log(x/y)=y(x\log x)-x(y\log y)\) 的模连续性给出所需阶数，最后乘回 \(M^2\) 积分。四个分支按同一权重作 Hellinger 凸组合，故
\[
  2\mathcal D+2\mathcal E\le g_s-g_v+o(1).
\]
特别 \(v\) 取 \(R/2-2\sigma\) 或向下最近格点时，\(g_v=o(1)\)。记 \(\nu_b\) 为原谱按 \(K_b\) 归一的热概率。得到
\[
 \sum a r_jG_j\le g_s+o(1),\qquad
 g_s=D_{\rm KL}(\nu_R\Vert\nu_{2s})
          -D_{\rm KL}(p_s^0\Vert\rho_{2s})
     \le L_R(2s)\le J_R(t).                                         \tag{15}
\]
若某些位置没有可选带，仅需把这些行置零。等号右边相减的两项分别是能量热律与真实两片律的相对熵，顺序不可交换。这个更小的费用仍需同一盒的 \(J_R(t)\) 有界，以保证细化余项。没有从短侧的有限性推出长侧有限性。

## 3　单行的常数

若 \(b=s+h,\ d\ge s+2h,\ s+2h\le R/2-2\sigma\)，\(h>0\) 固定，则
\[
            A_b+A_d-2B\le\frac{J_R(t)}{2h^2}+o(1).                 \tag{16}
\]
在 \([s,s+h]\) 和 \([s+h,s+2h]\) 分别用 (F14)–(F15)。长度 \(h\) 时主项为该段 \(\sum H_l^2/h^2\)。对第二段使用单调性 \(A_d\le A_{s+2h}\)。两段不共用任何微步，合计只付一次 (F4)。对数时距下主稿的 \(h=1,\ b=s+1\) 和真实两带满足该几何。若保留端点，右边的 \(J_R(t)\) 可在同样的外部假设下换为 \(g_s-g_{s+2h}\)。这改变常数，不改变维数幂次。
