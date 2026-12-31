# 两个公开位足以检查隐藏分量

取 [BLOCKS (15)–(16)](BLOCKS.md) 的同一单片设置，对四个标签按环编号 \(0,1,2,3\)。
\(x=(1,1,1,1)/2,\ y=(1,-1,1,-1)/2\)，
\(W=xx^*-\gamma yy^*,\ \gamma>0\)，\(l=\|S\|_{\rm op}\)。
定义
\[
 D=\sum_i(p_{ii}-B_{ii}^2),\quad
 O=\sum_i(p_{i,i+2}-B_{i,i+2}^2),\quad
 \varepsilon=l-\langle W,B\rangle\ge0 .
\]
每对对面取两个次序。对任意 \(l\le M\le1\)
\[
 \sqrt O\le\sqrt D+\sqrt{2M(1+1/\gamma)\varepsilon}.                     \tag{19}
\]
这是同时约束报告首方向、交替方向、所有隐藏方向的上端。

**证明。** 用 \(Q_i=E_i-u_i u_i^*\)，\(Q=\sum_i Q_i\)，
\(R_{ij}=\operatorname{Tr}(N_iN_j)\)。由块正性，
\(O=2\sum_i\|Q_i A u_{i+2}\|^2+\sum_i R_{i,i+2}\)，
\(D=2\sum_i\|Q_i A u_i\|^2+\sum_i R_{ii}\)。后两个和由 Gram 的
Cauchy 给 \(\sum_iR_{i,i+2}\le\sum_iR_{ii}\)。
令 \(r_z=\|Q A Jz\|^2\)，则
\[
 r_x\le x^*(l B-B^2)x\le l(l-x^*Bx),\qquad
 r_y\le l y^* B y .
\]
因为 \(u_i+u_{i+2}=J(x+(-1)^i y)\)，所以
\[
 \sum_i\|Q_i A (u_i+u_{i+2})\|^2
     \le(\sqrt{r_x}+\sqrt{r_y})^2
     \le(1+1/\gamma)M\varepsilon.
\]
在直和内用三角不等式，保留最后的 Gram 余量，即得 (19)。
在 (19) 取 \(M=1\) 无须先验。任取 \(M<1\) 则可在结论上与 \(M\) 取小，
分 \(l\le M\) 和 \(l>M\) 两种情况。

## 1　无需求解隐藏矩阵的对偶

取 \(\kappa,\tau>0\)，
\(\omega=(1/\kappa+2M(1+1/\gamma))^{-1}\)。
由 (19) 得 \(\varepsilon\ge\omega O-\kappa D\)。
设 \(\omega_{ij}\) 在对角、对面、邻位分别为 \(-\kappa,\omega,0\)。
逐项验下式即可
\[
 l\ge \sum_{ij}p_{ij}
 \min_{0<e\le1}\left[
 {W_{ij}\over\sqrt{p_{ij}}} e-\tau\log e+\omega_{ij}(1-e^2)\right]
       -{\tau c\over2}.                                                 \tag{20}
\]
这里 \(c\) 只取同一报告、同一真实端点信息亏量的上端。
因为 \(e=B_{ij}/\sqrt{p_{ij}}\)，由 (10) 有 \(-2\sum p_{ij}\log e\le c\)。
在 \(\tau\ge2\omega\) 时三个最小化均凸，任意正有理点在
\((0,1]\) 上的切线最小值就是安全下端，免浮点极值确认。
若 \(\kappa=\omega=0\) 则恢复 (11)。\(\gamma=0\) 只用无附加项版。
有许多四分法时可在同一空间选择权，或把各个 (19) 的右侧总价按正权混合，
但首方向或交替方向的同一笔亏量不能重复使用。

## 2　厚带沿用同一判据

最直接的用法见 (18)。也有只用原报告表 \(p\) 的简式。
对独立生长参考写 \(B^0,D^0,O^0\)，仍有 (19)，首根上界仍是 \(l\)。
由 (18) 给 \(O^0\ge O-2e_h,\ D^0\le D+2e_h\)，
\(\langle W,B^0\rangle\ge\langle W,B\rangle-\sqrt{1+\gamma^2}\,e_h\)。
故 (20) 减去
\[
          [\sqrt{1+\gamma^2}+2(\omega+\kappa)] e_h                     \tag{21}
\]
仍成立。事实上三处误差组成直和，令 \(r_{ij}=\sqrt{p_{ij}-B_{ij}^2}\)，
参考上取 \(r^0\)，对角和对面不交，
\(\|r+r^0\|_2\le2\)。用一次 Cauchy 可把方括号减到
\(\sqrt{1+\gamma^2+4\max(\omega,\kappa)^2}\)。
实际的粗报告只有四格时，完整提升缺失量 \(c\) 可能很大。
不可直接把条件于更细报告的信息亏量用作 \(c\)。
