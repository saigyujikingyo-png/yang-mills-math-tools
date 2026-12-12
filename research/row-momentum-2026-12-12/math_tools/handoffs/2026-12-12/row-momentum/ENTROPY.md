# 计数上限从线长提高到面积

## 1. 物理结论

沿用 [第 54 轮 §1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md) 的相支撑、局域有界代理和原提取次序。下述每一项分别针对一个群，常数可依赖它。若存在一个支撑相的谱在 \(0<E<g\) 非空，则有 \(c_g>0\)，每个充分大 \(R\) 的全部充分细格上
\[
  \boxed{S_2(t)\ge L(t)\ge c_g\min(R^2,\ R^3 e^{-gt})},
                                \qquad 0<t\le R/2 .               \tag{11}
\]
与前一[斜带估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12)相比，**无需**附加等体积矩形差 \(o(R)\)。\(L(t)\) 是同一空间、同一裸参数、真空归一的完整短圆热迹对数，\(S_2(t)=2L(t)-L(2t)\)。正实数长度可用原谱幂，正整数步已经足够。

取 \(t_R\sim C\log R\)，\(C>0\)。若按原先后次序
\[
   \liminf_{R\to\infty}\liminf_{a\to0}
       \frac{\log(1+S_2(t_R))}{\log R}\le\delta<2,
       \qquad\text{则每个支撑相}\quad
       \boxed{\Delta_\xi\ge(3-\delta)/C}.                         \tag{12}
\]
沿这种二重提取只知道 \(S_2(t_R)=o(R^2)\) 也给 \(1/C\)。特别地，若 \(t_R\to\infty\) 且 \(t_R=o(\log R)\)，非平凡支撑相要求至少面积级的热迹对数。凡用中性短圆给上端，可按第 54 轮 §4 先加有限中心的 \(\log|\Gamma|\)。判据也可用 \(L(t_R)\)，因为 \(L(t_R)\le S_2(t_R)\le2L(t_R)\)。

## 2. 三层位置与一步预测

选 \(g_0<g\) 仍有低窗。用上述输入取固定 \(h,w,q_*>0\) 和实有界局域源 \(U\)。词可以随细化变化，实部或虚部用同一个严格的反射差选出。要求所有格上 \(|U|\le1\)，时间支架在 \((0,w)\)，空间支架在各轴半宽至多 \(w\)，可抽出 [CROSSING](CROSSING.md) 所需的一次 \(z\) 差，且
\[
 Q_0=E[(\Theta_t U)U]\ge q_*,\quad
 Q_4=E[(\Theta_t U)\tau_{4e_t}U]>e^{-4g_0}Q_0 .
\]
第 54 轮的三个方向各六次差已经足够。获得这些实代理需要在原分离布局上传递和相覆盖，不能从有限盒单个观测替代。

沿用 [CROSSING (10)](CROSSING.md) 的任意 \(\kappa,d_0,d\)。选一个 \(0<s\le R/4\)。\(x\) 方向每隔 \(b=a\lceil(s+4w+1)/a\rceil\) 放一面，共 \(I=\max(1,\lfloor R/(3b)\rfloor)\) 面。在每面取 \(J=K=\lfloor R/(256d)\rfloor\)，位置为
\[
       y_j=8dj,\quad z_k=8dk,\quad 0\le j<J,\quad0\le k<K.
\]
总位置 \(M=IJK\asymp R^3/(1+s)\)，下端常数依赖已选定的 \(d_0,w\)。各位置同一实词的平移为 \(U_i\)。给定原格场，独立取辅助符号 \(B_i\)，条件均值 \(\sqrt r\,U_i\)，\(r=1/4\)。按 \(x,y,z\) 顺序令
\(Q_<=M^{-1}\sum_i E|E[U_i|B_{<i}]|^2\)。

把 [LABELS (9)–(11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/diagonal-entropy/LABELS.md) 应用于这些位置，给出以下三步。

* 符号律相对公平律的相对熵至少 \(rM Q_</2\)。按整面拆成各面边际的相对熵与各面相对先前各面的互信息之和。两条跨面的空弧都至少长 \(s\)，用两空弧核的对角平方根乘积作乘积参照，每个互信息至多 \(2L(s)\)。
* 在每张面自己的边际上逐行揭示。镜面取 \(y=y_j-d\) 及其对跖面，固定全部真实切向链接，旧行与当前行条件独立。以条件碰撞概率上控条件相对熵，得每行上端
\[
      \log E\prod_{k=0}^{K-1}(1+rU^+_k U^-_k) .
\]
这里是同一圆的真反射两臂。若还有先前各 \(x\) 面被钉住，则不能这样用。
* 每个非空子集的真实交乘应用 (10)，空集用同一上端。得到行上端
\(\log 10+4dH/R+K\log(1+r\kappa^2)\)。

在 \(L(s)\le R^2\) 下合并，
\[
 Q_<\le\frac2r\left\{\frac{2L(s)}{JK}
     +\frac{\log 10+4dH/R}{K}+\log(1+r\kappa^2)\right\}.           \tag{13}
\]
由 [MOMENTUM (1)](MOMENTUM.md)，\(H\le2L(s)\)。对任意 \(\xi>0\)，先取 \(\kappa\) 使最后一项足够小，再固定 \(d_0\)，最后取足够小的常数 \(0<c_0\le1\)。则
\[
          L(s)\le c_0 R^2\quad\Longrightarrow\quad Q_<\le\xi.     \tag{14}
\]
常数可以非常小，\(R\) 及所需精度的阈值可以非常大。式 (14) 不含额外未知的矩形条件。

## 3. 归一两片态

这里引用前一包 [THERMAL (18)–(20)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/diagonal-entropy/THERMAL.md) 及 [PROOF (1)–(11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)。列出所需的完整接口，尤其不将空间滤子本身当时间损失。

原四维周期 \(N=R/a,\ l=N/4\)。取大而固定的物理整数 \(A\)，\(p=A/a,\ n=l-p\)。两片从 \(0,l\) 分别向外移 \(0\le u\le p,\ 0\le v\le n\) 步。每个位置以 \(D\) 归一，
\[
 f_i=E[U_i\mid X_{-u},X_{l+v}]/\sqrt D,\qquad
 D=E|E[U_i\mid X_{-u},X_{l+v}]|^2 .
\]
由端点向外移动的条件期望、末端恰对跖及反射对数凸性，\(1\ge D\ge q=q_*e^{-2g_0 A}>0\)。取 \(Y_i=f_i+\tau G_i\)，\(G_i\) 是独立标准高斯，令 \(\nu=M^{-1}\sum_i E\,{\rm Var}(f_i|Y_{<i})\)。符号的信息链式法则给
\[
                  D(1-\nu)\le Q_<+1/(r\tau^2).
\]
先令 \(\eta<1\) 充分接近一，\(\zeta>0\) 足够小，再固定 \(A\) 使
\[
       g\eta>(g_0+\log(1/q_*)/(2A))/(1-\zeta).
\]
取固定 \(\tau\) 足够大，选 (14) 的 \(\xi\) 足够小，得到所有两端位置的 \(\nu\ge\eta\)。

在两片真实联合密度的平方根上，给每个 \(i\) 乘二维单位向量
\((\cos(\varepsilon f_i),\sin(\varepsilon f_i))\)。取 \(\varepsilon^2=e^{-gt}\)。上述接口给
\[
 M\varepsilon^2\left[
  \mathcal I\eta-
  \frac{\Lambda\sec^2(2\varepsilon/\sqrt q)}2
       \left(\frac1p+\frac1n\right)\log(1/q)\right]
 \le (2+2\Lambda/n)L(t)+\log(1+2^M e^{-\Lambda\zeta}),
\]
其中 \(\Lambda=t/[a(1-\zeta)]\)，
\(z_*=\varepsilon^2(q^{-1}+\tau^2)\)，
\(\mathcal I=e^{-2\varepsilon^2\tau^2}{\rm sinc}^2(2\varepsilon/\sqrt q)
 \log((1-z_*)/z_*)\)。只用 \(t\) 足够大，使 \(z_*<1/2\) 且角度足够小。这个比较保留了两端移动时的背景相对熵，并以试态的有限秩 \(2^M\) 支付高能尾。

存在大而固定的 \(t_0\)，在 \(t_0\le t\le R/4\) 方括号下端为固定正数乘 \(t\)，因为 \(\mathcal I/t\to g\)。固定 \(R\) 时，所有位置数至多 \(O(R^3)\)，而最后的秩尾随细化统一消失。于是
\[
 \boxed{L(s)\le c_0 R^2
  \quad\Longrightarrow\quad
       L(t)\ge c_1\,\frac{R^3}{1+s}\,t\,e^{-g t}},
         \quad 0<s\le R/4,\quad t_0\le t\le R/4.                  \tag{15}
\]
格距阈值可以依赖 \(R\)，不依赖区间中的 \(s,t\)。式 (9) 的误差依赖 \(aR\)，(7) 的频率估计已覆盖全部格点频率。

## 4. 两个长短关系

取 \(s=t\)。若 \(L(t)>c_0 R^2\)，(11) 已付。另一支用 (15)。对更小的 \(t\) 用单调性，对 \(R/4<t\le R/2\) 沿用[第 54 轮式 (8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md) 的单簇尾，此时 \(R e^{-gt/3}\) 充分小。若要反驳 (12)，在假定的低相谱底和 \((3-\delta)/C\) 之间选 \(g\)，则 \(\min(2,3-Cg)>\delta\)。式 (11) 与原二重下极限矛盾。\(o(R^2)\) 一项直接取 \(g<1/C\) 得到。

也可在 (15) 单独选 \(s\)。若同一提取有 \(s=R^{\lambda+o(1)}\le R/4\)，\(0\le\lambda\le1\)，且 \(L(s)=o(R^2)\)，则对 \(t\sim C\log R\)，(12) 可改用 \(\delta<3-\lambda\) 并给
\[
                       \Delta_\xi\ge(3-\lambda-\delta)/C.
\]
例如另有 \(s=\log^2 R\) 的面积以下上端，短时上端允许所有 \(\delta<3\)。该延长时长的上端不能从单个 \(\delta\ge2\) 的短时上端直接取得。

本稿没有在原弱裸耦合上证明上述热熵上端，未给无条件的共同物理谱隙。 
