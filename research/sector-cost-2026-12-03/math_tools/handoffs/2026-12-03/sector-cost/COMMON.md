# 原三列使用同一个有理尺度，缩短新词的半墙校正

## 原作用输入

条件沿用 [seed27-proof 第 1 至 5 节](../corner-team/seed27-proof.md)。四维普通各向同性 SU(2)，\(2\le\beta\le3\)，固定格距，先在有限空间取时间真空，再取三方向周期均增大的局域聚点。F 为 yz 磁面半迹 B 加 \(T_{12}(B)/44\)，可减共同常数。\(U=U_x\)，
\[
 v=(U-U^{-1})F,\qquad W_i=P^iv,\qquad L_i=(U^{i+1}-U^{-i-1})F/2,\qquad i=1,2,3.
\]
设 \(A=W^*W,\ H_0=\mathrm{sym}(W^*L)\)，\(k=T=3,\ a=2,\ e=3/44,\ b=5/24\)。只使用上游的下列输入，本卡未独立证明私边和角平均。
\[
 \begin{split}
 C_*&=ka^2/(2\beta^2),\qquad \mathrm{tr}\,L^*L\le C_*,\\
 \rho&=(b^2-5e^2/3)/(319/4-b^2)=2485/5555231,\\
 h&=(b-e)^4(1+\rho)^2\rho^{2T}/(2ka^2),\qquad g=2h/(ka^2),\\
 H_0&\succeq c A,\quad H_0\succeq g C_* I,\qquad c\le1/(2\sqrt2).
 \end{split}                                                        \tag{4}
\]
c 取正有理数。e 在本节只指给定 Chebyshev 词的误差常数。

## 校正与公共 t

记 Q 是 x 奇投影，\(\mathcal P\) 是时零闭负半侧条件投影，\(S=Q\mathcal P Q\) 在奇空间上介于零与 \(I/2\) 之间。旧两把保持 \(Z_{421}v,Z_{421}Pv\)，\(Z_m=(I-\mathcal P)\sum_{i=0}^m S^i\)。新表另取
\[
 Z=(I-\mathcal P)b_n(S)L,\quad
 b_n(s)=\frac{1-T_n(4s-1)/T_n(3)}{1-s},\qquad \epsilon=1/T_n(3).
\]
分子在 1 消失，故为 n−1 次多项式。在 \([0,1/2]\) 上 \(QZ-L\) 的误差算子范数至多 \(\epsilon\) 乘 L 的范数，且 \(Z^*Z\preceq D L^*L\)，\(D=2(1+\epsilon)^2\)。用到 \(b_n(s)^2(1-s)\le D\)。计算需要 n−1 次 S 和末次扣旧半墙，共 n 次真实条件投影。可按[前轮递推及误差规则](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/COST.md)计算。热浴次数不等于条件投影次数。

对任意 p 写 \(u=A[p], y=C_*|p|^2,\ m=\max(cu,gy)\)。有
\[
 \operatorname{Re}\langle Wp,Zp\rangle\ge m-\epsilon\sqrt{uy}\ge r m,
 \qquad r=(1-\epsilon/x)_+,\quad 0<x\le\sqrt{cg},                 \tag{5}
\]
第二个不等式在 \(\epsilon\le x\) 时使用，因为 \(m\ge\sqrt{cguy}\)。当 \(\epsilon>x\) 直接令 t 为零，跳过 (5) 的第二步。令 \(t=rg/D\)。因 \(2m\ge cu+gy\)，有
\[
 2t\operatorname{Re}\langle Wp,Zp\rangle-t^2\|Zp\|^2
   \ \ge\ t r (2m-gy)\ \ge\ \underbrace{c g r^2/D}_{\lambda}\,u.     \tag{6}
\]
这个 t 在所有时间方向、所有合格聚点和全部给定耦合上通用。扣旧表后的总收益还能加上 [式 (1)](SCALE.md) 的旧投影平方。若 Wp 恰好漏过旧表，剩余分子不变且新词成本不增。仅要一把新位置时，\(\sum_i|p_i|\|Z_i\|\le\sqrt{D y}\)，由 (5) 也得至少一个位置取回 \(\lambda u\)。这把位置可以随 p 和态变，不能预选一个位置覆盖所有方向。

[有理复算](common.py) 取 \(c=353553390593273762/10^{18}\)，x 为 \(\sqrt{cg}\) 向下截 34 位。结果含每个 t 的确切分数，见[报告](common.json)。

|新表精确条件投影次数|同一 t 的份额严格大于|
|---:|---:|
|17|本界给零|
|18|\(1.45588\,10^{-27}\)|
|19|\(3.31807\,10^{-27}\)|
|20|\(3.71358\,10^{-27}\)|
|24|\(3.79821\,10^{-27}\)|

原新词 \(Z_{44}\) 按未居中的几何尾估计给 \(1.7249\,10^{-27}\)，原 \(Z_{421}\) 给 \(3.798\,10^{-27}\)。此次仅缩短新词，保留了旧盲方向。未给出有限盒起效大小，没有使用这些常数控制无界时距、连续物理或向前的时间损失。
