# 同一锚点两边各用一次原两片生成

本页给**无需新增缝项假设**的定量改进。用 [OVERLAP](OVERLAP.md) 的原相、低窗、真实厚带和先后极限。时间步均指真实格步或其物理长度，\(b=C\log R+O(1)\)。以 \(P_b\) 表示真两片律，给任意试生成 \(Q^0(J,A,B)\)，
\[
 \epsilon={\rm TV}(P_b,Q^0_{AB}),\qquad H=I_{Q^0}(J:A,B),\qquad
 d=I_{Q^0}(A:B\mid J).
\]
设在同一提取的任意大盒及每盒任意深细化可做到
\[
 \epsilon\to0,\quad \epsilon\le R^{-\beta+o(1)},\quad
 H\le R^{\alpha+o(1)},\qquad d\le R^{\delta+o(1)},\qquad
           0\le\alpha<3,\quad \beta\ge0,\quad -\infty<\delta<3 .
\]
精确的零费用可用任意有利的固定指数。则对每个指定支撑相
\[
 \boxed{\qquad \Delta_\xi\ \ge\ \frac1C
        \min\left\{3-\alpha,\frac{4-\alpha}{2},
                      \frac{3-\delta}{2},\frac32+\beta\right\}.
       \qquad}                                                     \tag{P1}
\]
当 \(\alpha<1,\delta<0,\beta>0\) 时严格超过 \(3/(2C)\)。例如给标签后独立，\(H\le R^{o(1)}\)，\(\epsilon\le R^{-1/2+o(1)}\)，则下端为 \(2/C\)。若 \(\alpha\ge1\) 或 \(\delta\ge0\) 或 \(\beta=0\)，(P1) 可直接由 [TIPS (12)](../physical-positive97/TIPS.md) 得到。下面给新范围的证明。

## 1　无需逐段截信息密度

令 \(P\) 为同一只热圆，\(X_s\) 为完整空间片。按 [BRIDGE (1)](../physical-block97/BRIDGE.md) 的整圆归一，\(U_s\) 是正步核，\(\operatorname{Tr}U_R=1\)，\(g_*=\sqrt{\rho}\)，
\(T_s(x,y)=\log[U_s(x,y)/(g_*(x)g_*(y))]\)。
取时间列
\[
 s_0=b<s_1<\dots<s_N=R-b,\qquad n=\lfloor (R-2b)/h\rfloor .
\]
前 \(n\) 段长度都是固定的带宽 \(h>0\)，末尾若有正余量再加一段。保留 \(X_0\) 和列中所有片。对这份真边缘，取一个次概率参考 \(W_*\)，密度为
\[
 \rho(x_0)\ g_*(x_{s_0})
       \prod_{i<N} U_{s_{i+1}-s_i}(x_{s_i},x_{s_{i+1}})
                                                 \ g_*(x_{s_N}).
\]
其质量为 \(\langle g_*,U_{R-2b}g_*\rangle\in(0,1]\)。它的归一概率记为 \(W\)。在 \(W\) 下，锚点与整条开链独立，开链正反两个方向都满足 Markov 性。比较同一底的密度，有
\[
                \log(dP/dW_*)= T_b(X_0,X_b)+T_b(X_0,X_{R-b}).     \tag{P2}
\]
没有留下 \(n\) 份带宽 \(h\) 的热对数项。

从 \(P\) 分别在 \((X_0,X_b)\)、\((X_0,X_{R-b})\) 的边缘依次稀释到受 \(Q^0_{AB}\) 支配。真两片律对称，每次至多损失 \(\epsilon\)。设所余次概率为 \(mQ\)，\(\eta=1-m\le2\epsilon\)。先取 \(\epsilon\le1/8\)。由 (P2)
\[
 {\rm KL}(Q\Vert W)
     \le \log(1/m)+ E_Q[T_b(X_0,X_b)+T_b(X_0,X_{R-b})]
     \le D_*=2(H+d+h_2(\eta))/m+7\log(1/m).                       \tag{P3}
\]
具体地，任一被保留的端对在 \(Q\) 下的互信息至多 \((H+d+h_2(\eta))/m\)，来自在试两片律上的一次接受。把 \(T_b\) 写成 \(\log[P_b/(\rho\otimes\rho)]-T_{R-b}\)。第一项的期望至多互信息加两份单端散度，各单端散度至多 \(\log(1/m)\)。另一项由 \(E_{P_b} e^{-T_{R-b}}\le1\) 至多再加一次 \(\log(1/m)\)。这是两次同一时距的上端，无需反向长圆的试生成器。

按锚点、末端、逐段向前的顺序对 (P3) 用相对熵链式。参考律在每一步只读后一个点，因此
\[
              \sum_{i=0}^{n-1} I_Q(X_{s_i}:X_0\mid X_{s_i+h})
                                \le D_* .                          \tag{P4}
\]
每步相对熵至少为该点与此前全部记录给后一个点的条件互信息，去掉其它记录只会减小。故存在 \(s=s_i\) 使该项不超过 \(D_*/n\)。\(Q\) 本身既不需要 Markov 性，也不要求平移不变。

## 2　把小额的一步拉到最后，误差只付一次幂

对任意三元律 \(L(a,x,y)\)，记
\[
 {\cal T}(L)={\rm TV}(L,\ L_{ay} L_{x\mid y}).
\]
若两律的总变差至多 \(\eta\)，则它们的 \({\cal T}\) 相差至多 \(4\eta\)。确实乘积参考中换 \(ay\) 边缘至多 \(\eta\)。换 \(x\mid y\) 的条件核时，以一方 \(y\) 的边缘加权积分的总变差至多两份 \(xy\) 边缘总变差，插入另一方 \(y\) 边缘即可。最后再加原三元律的一次误差。

令 \(T^{\rm tv}(v)={\cal T}(\mathcal L_P(X_0,X_v,X_{v+h}))\)。对 (P4) 选定的 \(s\)，由 Pinsker 先在 \(Q\) 下估，再回真律，有
\[
          T^{\rm tv}(s)\le 4\eta+\sqrt{D_*/(2n)} .                 \tag{P5}
\]
在真律中 \(T^{\rm tv}(v)\) 随 \(v\) 非增。将三个时间点作一次反射平移，其值等于给定 \(X_{-h}\) 时 \(X_0,X_v\) 联合律到条件两边缘积的总变差再按 \(X_{-h}\) 平均。给 \(X_{-h}\) 后是开桥，对 \(s\le v<R-h\)，\(X_0,X_s,X_v\) 成条件 Markov 链，数据处理即得。最后一个全长段起点满足 \(s\le R-b-h\)，若它超过 \(R-b-2h\)，先在 (P4) 略去末个全长段，只用前 \(n-1\) 个。下文统一用 \(n-1\)，充分大盒有 \(n\ge2\)。

记 \(K_A,K_B\) 为真场单给内片后各自向外生长 \(h\) 的核，\(P_{\rm ext}\) 为真两带律。由 [BRIDGE (8)](../physical-block97/BRIDGE.md) 的同一桥分解，
\[
 \begin{split}
 {\rm TV}(P_{\rm ext},P_b K_AK_B)
  &\le T^{\rm tv}(R-b-2h)+T^{\rm tv}(R-b-h)\\
  &\le 8\eta+2\sqrt{D_*/(2(n-1))}.                                \tag{P6}
 \end{split}
\]
第一步可直接先把右外端给左外端和右内端的真条件核换为只给右内端的核，再把左外端给两内端的核换为只给左内端的核。两带内部的桥都保持原样，第一步中另一内端已被真桥隔开。每一步的费用正是第一行对应的三元总变差。此处同一 \(s\) 足以覆盖两端，不需把 \(Q\) 循环移动后宣称仍为原来的 \(Q\)。

## 3　接到正生成和原谱窗

令 \(\pi=Q^0_J Q^0_{A|J}Q^0_{B|J}\)。以 \(\pi K_AK_B\) 作条件乘积参考。按 \(Q^0(J\mid A,B)\) 给 \(P_{\rm ext}\) 补标签，与 \(Q^0 K_AK_B,\pi K_AK_B\) 取三份密度的最小值。由 (P6)，总损失至多
\[
 a_R=\epsilon+8\eta+2\sqrt{D_*/(2(n-1))}+\sqrt{d/2}
       \le C_h\left[\epsilon+\sqrt d+
                     \sqrt{(H+d+h_2(2\epsilon))/R}\right].         \tag{P7}
\]
这里用 \(\log(1/m)=O(h_2(2\epsilon))\)。归一共同部分的标签信息至多
\((H+h_2(a_R))/(1-a_R)\)，因为它仍受未拆成乘积的 \(Q^0K_AK_B\) 支配，取 \(a_R<1/2\)。若实际损失较小可按实际值计。将两栏压到真实读数并用 [OVERLAP (O2)](OVERLAP.md)，得
\[
       M e^{-\gamma b}\le C_{\gamma,h}
       \left[1+H+\sqrt{K_R M}\,a_R\sqrt{\log(e/a_R)}\right].         \tag{P8}
\]
当 \(\alpha<1,\delta<0,\beta>0\)，\(a_R\to0\) 且
\[
       a_R\le R^{-\min\{\beta,-\delta/2,(1-\alpha)/2\}+o(1)} .
\]
先固定低于 (P1) 候选值的 \(g\) 和有谱相，再取 \(\gamma<g\) 作严格幂比较，矛盾。由此得出 (P1) 的新范围。旧范围用 [TIPS (12)](../physical-positive97/TIPS.md) 即可。

(P6) 对任意具有上述正时间核的热圆成立。把它接到 (P8) 仍依赖原四维的正能见证、真时间反射和 (O1) 等输入。这个证明消除了小费用情形每一步的常数误差，并未消除 \(\sqrt{H/R}\) 本身。若还需突破这一项，可检验 [GUARDS](GUARDS.md) 的四片费用。
