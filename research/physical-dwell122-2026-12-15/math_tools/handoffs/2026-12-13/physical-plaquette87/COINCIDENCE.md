# 一张完全普通的长圆，只读同码概率

本页的读数不需要任何外场、改动的面权或配分函数。选 [SCALAR (52)](SCALAR.md) 或 [BRANCH §1](BRANCH.md) 的规变不变实标量清单，任选 \(k\ge2\)。在一只普通 \(kn\) 格 Wilson 圆上，读相隔 \(n\) 格的 \(k\) 张空间片。各片用同一规则把标量量化为有限码字 \(h\)。定义
\[
 q_h=\Pr_{kn,L}\{H(X_0)=H(X_n)=\cdots=H(X_{(k-1)n})=h\},
 \qquad W_k=\sum_h q_h^{1/k}.
\]
只要对每项 \([-1,1]\) 的实迹作直径至多 \(\epsilon=n^{-E}\) 的等长分箱，每个标量只需 \(O_G(\log n)\) 位。\(E\) 取 [FRAME (50)](FRAME.md)。根号要在各码字上分别取。把“全部读到同一个码字”的总概率取根会得到相反尺度。

在 \(L=n^6,\ V=L^3,\ \beta\le C_0\log n\) 下，有
\[
 \boxed{\quad
      0\le\log W_k\le D_k(n,L)\le \log W_k+r_n,\quad
 r_n=
  \begin{cases}
       C_G(1+\beta V n^{-6}) & G\text{ 连通，用 (52)},\\
       C_G V(s^{-3}+\beta n^{-6}) & \text{一般群，用 (54)} .
  \end{cases}
 \quad}                                                            \tag{57}
\]
误差与 \(k\) 无关。一般群可直接取 \(s=n^2\) 得 \((n^3/V)r_n=O_G((1+\beta)n^{-3})\)。若只求三次幂，可取 \(s=n\)，各环长至多 \(C_G t\) 个物理单位。连通情形所有环不超过 \(C_G\) 个裸格步。

## 1　从真实长圆得到 Schatten 范数

允许编码是一个有限字典上的概率核 \(p(h\mid x)\)，各片在给定原场后独立编码。用 [MAGNETIC (10)](MAGNETIC.md) 的 \(v_x\)，令
\[
       A_h=\int |v_x\rangle\langle v_x|\,p(h\mid x)\,dx,\qquad
     p_h=\Pr_{n,L}\{H(X_0)=h\}=\operatorname{Tr}A_h/Z_n .
\]
所有正算子相加给 \(A\)，\(\operatorname{Tr}A^k=Z_{kn}\)。逐片收缩有
\[
  q_h=\frac{\operatorname{Tr}A_h^k}{Z_{kn}},\qquad
  W_k=\frac{\sum_h\|A_h\|_k}{\|A\|_k}
      = e^{D_k}\sum_{h:p_h>0}p_h\alpha_h,\qquad
  \alpha_h=\frac{\|A_h\|_k}{\operatorname{Tr}A_h}.
                                                                    \tag{58}
\]
Schatten 范数的三角不等式或对 \(A^{k-1}\) 的对偶检验给 \(W_k\ge1\)，细化代码时 \(W_k\) 非减。正谱给
\(1\ge\alpha_h\ge\operatorname{Tr}(A_h/\operatorname{Tr}A_h)^2\)。
于是
\[
      0\le D_k-\log W_k\le \sum_h p_h(-\log\alpha_h).             \tag{59}
\]

对固定 \(h\)，\(A_h/\operatorname{Tr}A_h\) 是短圆在给定字码后纯向量投影的平均。按 [SCALAR (53)](SCALAR.md) 的同一分箱证明，只把 \(\xi\) 换成 \(h\)。若是确定性编码，同字的参考片与另一片处处相差至多 \(\epsilon\)，只剩参考片的标架退化概率。若是概率核，则只须有个由 \(h\) 计算的实迹估计，使全部估计同时在 \(\epsilon/2\) 内失败的概率在普通短圆上至多 \(C_G n^{-30}\)。两份后验片的失败并集至多加倍。由 (49)、(53)、(54) 即得 (57)。所有公式始终对原两只普通盒取值，\(W_k\) 本身只用较长的那一只。

## 2　任意正预测分布给上端

对任一码字概率 \(\nu=(\nu_h)\)，只要求 \(q_h>0\) 处 \(\nu_h>0\)。有
\[
  W_k^k=\inf_\nu \sum_h\frac{q_h}{\nu_h^{k-1}},\qquad
 \boxed{\quad
  D_k\le r_n+\frac1k\log E_{kn,L}
          \frac{\mathbf1_{\rm 同码}}{\nu_{H(X_0)}^{k-1}} .
       \quad}                                                      \tag{60}
\]
由 Hölder，等号取 \(\nu_h=q_h^{1/k}/W_k\)。取短圆字码律 \(p_h\) 时，期望是 \(e^{kD_k}\sum_h p_h\alpha_h^k\)，故 \((1/k)\log\) 的值也不超过 \(D_k\)。在 \(k=2\) 时，取长圆自身一片的字码边缘 \(\nu\)，右端的期望就是
\[
             \sum_h\Pr_{2n,L}\{H(X_n)=h\mid H(X_0)=h\}.
\]
这是真实两片条件转移矩阵的迹。这个选择只保证上端，未给恢复误差的另一侧。若用任意训练模型提供 \(\nu\)，仍须对 (60) 的真实加权同码概率作上端。经验平均偏小可能只是遗漏了稀有码字。

## 3　回到六面有符号积分

对每个固定 \(t>0\)，取原裸强度、\(n=\lfloor t d_N\rfloor\)，先 \(N\) 后 \(R\)，沿 [PLAQUETTE (P3)](../physical-dimension86/PLAQUETTE.md) 的同一张形状表。一般群用 \(s=n^2\)。记
\[
        G_P(t)=t^3e_P(t),\qquad
        F_P(t)=\lim_R\lim_N\frac{n^3}{V}\log W_2 .
\]
由 (57) 和两端表面比较 \(O(\beta/L)\)，得到
\[
 \begin{split}
  \lim_R\lim_N\frac{n^3}{V}\log W_{n^5}&=G_P(t),\\
  F_P(t)&=G_P(t)-G_P(2t)/16,\\
   \tfrac34G_P(t)\le F_P(t)&\le G_P(t).
 \end{split}                                                       \tag{61}
\]
第二行使用同一格下 \(2n/d_N\to2t\)。第三行用[冷却 (8)](../../2026-12-12/physical-cooling85/COOL.md) 的 \(e_P(2t)\le e_P(t)/2\)。因此只用两张片的读数就有
\[
 \boxed{\quad
  \lim_R\lim_N {\cal I}_{n,n^{506}}(\beta)
       =-\dim G\,\pi^2/45+\sum_{i=0}^{\infty}16^{-i} F_P(2^i t).
 \quad}                                                            \tag{62}
\]
取前 \(m\) 项后，漏量恰为 \(16^{-m}G_P(2^m t)\)，介于 0 与 \(4^{-m}G_P(t)\) 之间。各项在自己的固定物理时间先取原两极限，再对 \(m\) 作和，不需均匀细化。这里同时出现 \(n^6\) 和 \(n^{506}\) 两个空间格数，前者只用于测同码概率，后者只用于第 86 轮的高强度自由端点归一。两者在各自端点的表面误差均已支付。

特别，(60) 在 \(k=2\) 下的归一上端于 \(t\ge1\) 一致有界就足够得到三次幂。任意一列固定时长 \(t_i\to\infty\) 上，若该归一上端的原两重下极限至多 \(e^{-(\delta-o(1))t_i}\)，且 \((n^3/V)r_n\to0\)，则由 (61) 的同列紧性及 [COOL (13)](../../2026-12-12/physical-cooling85/COOL.md)、[CONE (7)](../../2026-12-12/physical-cone83/CONE.md) 给出全部指定支撑相正谱下端至少 \(\delta\)。真正要付的尺度在 \(\log W_2\) 上是 \(O_G(V/n^3)\)，有限字典的基数上端远不足以做到这一点。
