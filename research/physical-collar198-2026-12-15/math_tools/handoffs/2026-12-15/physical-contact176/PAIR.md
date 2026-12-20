# 报告可随原格改变的端点定理

2026-12-17。沿 [CT1–11](INPUT.md)、[CT12–18](TEST.md)、[CT19–25](READ.md)。几何与工作盒同前。取平稳的原场辅助扩散 \(U_v\)，生成元 \(-H_0\)。记
\[
 w_{jk}(v)=\Pr\{A(U_0)=j,\ A(U_v)=k\},\qquad
 \mu_j={\cal L}_\rho(C\mid A=j).
\]
所有结论都比较原号在两个给定时刻的联合概率。没有把硬号本身当离散马尔可夫链。

## 1　报告自行换值的费用

对任意固定 \(r\) 和 CT4 的摆放，设有确定的格点权 \(0\le a\le1\)，在全部 \(16r\) 份报告所读原边起点为 1，在所有切口梯度支撑上为零。记
\[
 \bar a^2=L^{-4}\sum_x a(x)^2,\qquad
 D(a)=L^{-2}\sum_{x,\mu}|a(x+\hat\mu)-a(x)|^2 .
\]
在 CT23 的有限维实空间取 \(V=v_A\)，令
\[
 B=1-e^{-vH_0},\qquad
 Y=\langle V,BV\rangle
      =\sum_{j,k}w_{jk}(v)(1-{\rm Aff}(\mu_j,\mu_k)).
 \tag{CT26}
\]
用 \(\Pi\) 表示全格平移平均。定义一形式
\(u={\cal D}H_0^{-1}B\Pi V\)，在常数上置零。由平移不变、谱定理和 [EW23](../physical-correlation175/MASK.md)
\[
 \begin{split}
 &\|u\|^2\le vY,\qquad \|{\cal D}^*u\|^2\le Y,\qquad
 \|{\cal D}^*(au)\|^2\le Y[\bar a^2+18(v/L^2)D(a)] .
 \end{split}                                               \tag{CT27}
\]
最后一式在任意一组正交坐标中相加，保留坐标原能量。第一式用
\((1-e^{-v\lambda})^2/\lambda\le v(1-e^{-v\lambda})\)，没有用整张表的列数。

将 \(Y\) 先换为 \(\langle {\cal D}^*u,V\rangle\)。所失为
\(\langle(1-\Pi)V,B(1-\Pi)V\rangle\le C/X\)，由 EC4 的平均错率。以下恒等式保留所有报告的不连续性，
\[
 \boxed{\quad
 \langle {\cal D}^*u,F\rangle
   =\langle u,{\cal D}_0F\rangle+
                        \langle{\cal D}^*(au), F-F^0\rangle .
 \quad}                                                     \tag{CT28}
\]
先对报告上的全部有限个二元决定函数，从其读取原边的边缘 \(L^2\) 用有界光滑函数逼近。这些函数仅乘在选集插值的二号项上。分部后，由报告求导产生的每一项都可用 \(au\) 代替 \(u\)，而 \(a{\cal D}_0F=0\)，\(a{\cal D}F^0=0\)。先在每个有限格上取逼近极限，确定因子的平方可积足够，无须报告的 Sobolev 范数。由 CT24、CT25、CT27，
\[
 \begin{split}
 Y\le C/X+\sqrt{Y}\bigg[
       \sqrt{C\zeta+o(1)}
   &+\sqrt{(v/v_0)[C((r+1)^{-1}+\zeta^{1/4})+o(1)]}\\
   &+\sqrt{(C/X)[\bar a^2+18(v/L^2)D(a)]}\bigg] .
 \end{split}                                               \tag{CT29}
\]
若在最后一项直接用 \(F\) 代 \(F-F^0\)，费用会大 \(X\) 倍。若先按每号求总变差再把 \(\|u\|\) 相加，所得厚度条件也会弱很多。
 
## 2　允许的交区和结论

原报告 \(C\) 仅用
\[
       \{\operatorname{dist}(t,t_*)\le w\}
       \cap\bigcup_{l=1}^{k_0}
          \{\operatorname{dist}(x_{\mu_l},z_l)\le w\}
\]
内的原边，\(k_0\ge1\)，可取 [EW27](../physical-correlation175/WINDOWS.md) 的整斜横壁。取
\(R=\lfloor L/64\rfloor,\ W=\max(1,w)\)。假定
\[
              \frac{k_0\log X}{\log(R/W)}\longrightarrow0,
                  \qquad W<R .                              \tag{CT30}
\]
横壁数量可以随层改变。亦可逐号对指定不同检测区，按所有用到的横壁并集付费。同一份联合报告须在同一时带。各对时间中心不同的逐对距离可按 [CT54](MAJORITY.md) 先搬到同一时带，不能据此替换不同时带的原联合律。对 \(16r\) 份时间平移报告，用 EW28 的对数权取最大，外半径改为 \(R'=\lfloor c_{m,r} L\rfloor\)，其中 \(c_{m,r}>0\) 固定足小，避开所有切口。由于先固定 \(r\)，充分晚时
\[
             D(a)\le C r k_0/\log(R/W),\qquad\bar a^2\le1 .
\]
于是对每个固定 \(C_0\)，在 CT3 下
\[
 \boxed{\quad
 \sup_{0\le v\le C_0 v_0}
    \sum_{j,k} w_{jk}(v)\|\mu_j-\mu_k\|_{\rm TV}^2=o(1).
 \quad}                                                      \tag{CT31}
\]
对由同一趋零上界控制 CT30 的所有报告一致。确实，
\({\rm TV}^2\le 2(1-{\rm Aff})\)。CT29 用一次 Young 后，依次送层限、\(\zeta\downarrow0\)、\(r\to\infty\)。若 \(k_0\ell/\log(R/W)\) 的上极限小于某个固定 \(d_0\) 而非零，且 \(w=o(L)\)，对任意固定 \(r\) 右边的上极限相应可用 \(C(1+C_0)[(r+1)^{-1}+r d_0]\) 代替。无需在物理传递上假设趋零时长的热迹包络。

特别，若 \(m_A\le C_0 v_0\)，则每个固定 \(\delta>0\) 及 CT30 的一份共同报告有
\[
 \sum_{j:\min_{k\ne j}{\rm TV}(\mu_j,\mu_k)<\delta}p_j
       \ge 1/4-o(1),\qquad
 \#\{\text{可选的互不重叠近对}\}\ge M/8-o(M).              \tag{CT32}
\]
近对指两个不同号、距离小于 \(\delta\)。第一式直接用首达定义和 CT31。第二式沿 [PC81](../physical-count175/WALLS.md) 在半阈图的各分量按原 Gram 的正半定性扣对角和，使用 B11 的边缘误差。每个分量沿生成树配对，树距至多二，最多剩一根。CT31 也允许把 \({\rm TV}^2\) 直接换成 \(1-{\rm Aff}\)。
 
## 3　这一步改掉了什么

[PC77](../physical-count175/WALLS.md) 对所有去向同时控制时使用 \(1+Xc^2=O(1)\)，并用 \(\log(R/W)\ge k_0X^2\ell^4\)。PC78 有额外短时上端。本篇在任何固定 \(\alpha>0\) 的 CT3 下只付 CT30。特别地，若存在固定 \(\delta,\kappa>0\)，全部充分晚的候选层均有一份这样的共同报告满足
\[
 \sum_{j:\,\min_{k\ne j}\mathrm{TV}(\mu_j,\mu_k)\ge\delta}p_j>3/4+\kappa ,
\]
即每个所计入的号与任一其他号都能分离，且 \(m_A/v_0\) 有界，则
\[
                 c=X^{-o(1)}                               \tag{CT33}
\]
（允许不趋零）。反过来，在 CT3 下证出这样的分离，就有 \(m_A/v_0\to\infty\)。未证明原历史有足够的分离，也未给 \(m_A\) 的动力学上端。CT31 使用双向外壁和物理时间正传递。实际受控量是两端的总权，没有对每一对极少发生的换号作无权断言。
