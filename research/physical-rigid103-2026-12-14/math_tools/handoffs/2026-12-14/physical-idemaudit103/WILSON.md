# 从有限群到原热谱，以及大本征值的单独计费

沿用 [TRIANGLE](../physical-flataudit103/TRIANGLE.md) 对原格实对称、逐点非负、自伴正半定的普通转移、保测平移、固定盒原两层极限及真整动量的全部假设。热迹 \(K(t)=\sum_j e^{-tw_j}\) 按普通首根归一，含全部零能重数。\(M(t)\) 取至少一根整动量不为零的子迹。以下证明不要求不同空间的比较。

记 \(c=1/4000000,\ W=9\)，任意 \(t,\eta>0\) 置 \(\lambda_j=\eta e^{-tw_j/2}\)。新常数版为
\[
 \boxed{\quad M(t)\le C_0\sum_j e^{-tw_j}(1-\lambda_j)^2,\qquad
 C_0=2(c^{-1}+c^{-1/2})^2=32032008000000 .\quad}                    \tag{8}
\]
取 \(\eta=K(3t/2)/K(2t)\) 得 [原 (T10)](../physical-flataudit103/TRIANGLE.md) 的同一括号，**整组三轴只付一次常数**。因而 [原两节点的六项读数门槛](../physical-flataudit103/README.md) 可用 \(9259/(20000 C_0)\)。这个门槛仍很小，未测真实 Wilson 盒。

另有选择性加强。任意 \(B\ge2\)，令
\(b_B=1+W+W\log(64WB^2/c)\)。则
\[
 \boxed{\quad
 M(t)\le
 \frac{128}{c^2}\sum_{\lambda_j\le B} e^{-tw_j}(1-\lambda_j)^2
 +\frac{16 b_B}{c}\sum_{\lambda_j>B}
      \frac{(\lambda_j-1)(\eta+\lambda_j)}{\eta} .
 \quad}                                                          \tag{9}
\]
右侧第二项的和至多 \(2\eta\sum_{\lambda_j>B} e^{-tw_j/2}\)。特别是孤立真空的费用由 \(O(\eta^2)\) 降至 \(O_B(\eta)\)。若另有很多介于 \(B\) 与 \(\eta\) 之间的根，两种上端应分别计算再择小。可直接取 \(B=2\)，这时 \(b_B<220\)。

## 1　辅助圆上的真正正核

在有限格上取首值归一并乘 \(\eta\) 的整步普通半时热核 \(P\)。先选任一整数方向 \(d\in\mathbb Z^3\)，仅用沿它的模 \(q\) 群作用 \(U_lh(x)=h(g_lx)\)。不要求作用忠实。固定 \(q>2N\)，记 \(\theta_l=2\pi l/q,\ E_m=q^{-1}\sum_l e^{-im\theta_l}U_l\)。取 \(c_m=(1-|m|/(N+1))_+\) 及 Fejér 核 \(F_N=\sum c_m e^{im\theta}\)。在底空间与一只独立概率圆的积上定义
\[
 \begin{split}
 R((x,\theta),(y,\phi))&=f_{xy}(\theta-\phi),\\
 f_{xy}(\alpha)&=q^{-1}\sum_l F_N(\alpha-\theta_l)P(g_lx,y)
   =\sum_{|m|\le N} e^{im\alpha} c_m(E_mP)(x,y).
 \end{split}
\]
这里 \(R\) 逐点非负，实对称来自平移交换和 \(g_l^{-1}=g_{-l}\)。在辅助圆的频率 \(m\) 上，它恰为 \(c_m E_mP\)，故为正半定且 \(\|R\|_{\rm op}\le\eta\)。不同圆频率互相正交，且所用的 \(E_m\) 在原空间也两两正交。这个做法给原格增添一个积分变量，原格始终只用既有的有限平移。

写 \(S=\sum_{m\ne0}\|c_m E_mP\|_2^2,\ \delta=\|R^2-R\|_2\)。把 [RESOLVENT](RESOLVENT.md) 的 \(L\) 施于每个 \(f_{xy}\)，仍在角差处读出，得到反对称核 \(A_0\)。实对称 \(f_{xy}(\alpha)=f_{yx}(-\alpha)\) 和奇乘子足够，无需单个 \(f_{xy}\) 偶。由 (5)
\[
 \|A_0\|_2^2=S/2,\qquad \|(I-R)A_0\|_2\le\delta/\sqrt2,\qquad
 H_0=\iint\min(R_{\rm pt}^2,|A_0|^2)\ge c S.
\]
这里以及下文的 \(\iint\) 对两份积空间，\(R_{\rm pt}^2\) 是逐点平方。用 [CUBE (2)](CUBE.md) 得
\[
 H_0\le \sqrt{2H_0}\delta +\sqrt{2S}\delta .
\]
若 \(S>0\)，除以 \(H_0\) 后用 \(H_0\ge cS\)，即 \(S\le C_0\delta^2\)，\(S=0\) 直接成立。

## 2　截断后分离大根

以 \(\lambda\) 暂记 \(R\) 的本征值，\(\delta_L^2=\sum_{\lambda\le B}\lambda^2(1-\lambda)^2\)。在每对 \(x,y\) 上写 \(\mu=\overline{f_{xy}},\ v=\overline{(f_{xy}-\mu)^2}\)，上横线只取角均值，\(\int v=S\)。作
\[
 \tau_{xy}=\frac{c v}{64WB^2\mu},\qquad
 A=A_0\,1_{\{|A_0|>\tau_{xy}\}},
\]
若 \(\mu v=0\) 令 \(A=0\)。\(\mu,v\) 交换 \(x,y\) 不变，故 \(A\) 仍反对称。由弱型和层析
\[
 \|A-A_0\|_2^2\le c S/(32B^2),\qquad H\ge cS/2,\qquad
 \overline{|A|}\le b_B\,\mu .                                       \tag{10}
\]
最后一式把分布积分分在 \(\tau_{xy}\) 与 \(v/\mu\)，中段用 \(W\mu/u\)，下段付 \(W\mu\)，上段用 \(\overline{|A_0|^2}=v/2\) 付至多 \(\mu/2\)。绝对值核 \(|A|\) 在任意角频率上的核模都至多 \(b_B\mu\)，而 \(\mu\) 是 \(R\) 的零频块。因此 \(\||A|\|_{\rm op}\le b_B\eta\)。

在 (2) 保留带符号第一项。置 \(X=RZ\) 为逐点乘积，\(\|X\|_2=\sqrt H,\ |X|\le R\)，且 \(Y=2A\cdot Z-R|Z|^2\in[0,2|A|]\)。故
\[
 H\le 2\langle X,(I-R)A\rangle+\langle R^2-R,Y\rangle .
\]
左乘低谱投影 \(P_L=1_{\{R\le B\}}\) 时
\(\|P_L(I-R)A\|_2\le\delta_L/\sqrt2+\sqrt{cS/32}\)。
确实 \(A_0\) 由角乘子给出，而投影后 \(I-R\) 的算子范数至多 \(B\)。两项的低谱贡献合计至多
\[
 H/2+2\sqrt{2S}\,\delta_L ,
\]
用到了 \(H\le\|A\|_2^2\le S/2\)。

高谱逐根用实单位本征函数 \(h\)，投影 \(P_h=h\otimes h\)。由 \(|X|\le R\) 和 (10)，
\[
 \|P_h X\|_2\le\|R|h|\|_2\le\eta,\qquad
 \|P_h A\|_2\le b_B\eta,\qquad
 |\langle P_h,Y\rangle|\le2b_B\eta .
\]
第二式中 \(P_h A\) 将向量核投到第一变量，所用的是绝对值核的算子范数。两项高谱贡献合计至多
\(2b_B\eta\sum_{\lambda>B}(\lambda-1)(\eta+\lambda)\)。
所以
\[
 c S/4\le2\sqrt{2S}\delta_L+
       2 b_B\eta\sum_{\lambda>B}(\lambda-1)(\eta+\lambda).
\]
用 \(2\sqrt{2S}\delta_L\le cS/8+16\delta_L^2/c\)，即得 (9) 在辅助圆上的形式。

## 3　回到原次序

先固定 \(d,N,q\)，按原两层取极限。每一角频率块的非零谱是相应 \(d\cdot\mathbf m_j\equiv m\bmod q\) 的 \(\lambda_j c_m\)。其中 \(S\) 和全平方差只用二、三、四次迹。高谱可先取 \(B\) 避开极限中所有 \(\lambda_j c_m,\lambda_j\)，由固定有限能窗的谱与角色收敛读出，再从上方逼近任意 \(B\ge2\)。可避集合只可数。先令 \(q\to\infty\) 再令 \(N\to\infty\)，对每根谱，余类最终精确，Fejér 权最终趋一。各个和由常数乘 \(\sum\lambda_j^2\) 支配，因高谱 cutoff 至少为二。除以 \(\eta^2\)，左侧得到 \(d\cdot\mathbf m_j\ne0\) 的热重。

最后沿 \(d=(1,k,k^2)\) 令正整数 \(k\to\infty\)。每个非零整三元组只有有限个根，普通热迹可和，故左侧趋于 \(M(t)\)。两种上端均与 \(d\) 无关。这样一次付费可读全部三轴。没有要求沿一张裸格同时实现无限多方向。

## 4　反向与正向测试

沿用 [原脚本](../physical-flataudit103/check.py) 的直和型构造，取一份单点真空外加 \(N_L=\lfloor e^{3L/2}\rfloor\) 份扩散圆，每份能量 \(w_m=L+Lm^2,\ m\in\mathbb Z\)。取 \(t=1,\eta=e^{L/2},B=2\)。则 \(K(1)\sim e^{L/2}\)，非零动量 \(M(1)\sim2e^{-L/2}\)，(8) 的最优归一平方差占 \(K(1)\) 的比值趋一，因为 \(K(3/2)\to2,\ K(2)\to1\)。此处 (9) 的高谱费用为 \(O(e^{L/2})\)，也未使比例趋零。把份数改成 \(\lfloor e^{7L/4}\rfloor\)，则 \(K(1)\sim e^{3L/4},\ K(3/2)\sim e^{L/4},\ K(2)\to1\)。此时 (8) 最优比例仍趋一，(9) 的比例为 \(O(e^{-L/4})\)。两例低谱费用都至多 \(M(1)\)。这个对照只有单截面实正转移和整标记，不能代替 Wilson 构造或原表的跨形状初值。
