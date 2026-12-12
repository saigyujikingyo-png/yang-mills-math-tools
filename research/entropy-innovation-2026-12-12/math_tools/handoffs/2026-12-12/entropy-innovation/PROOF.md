# 两片上的条件预测怎样下控短圆热迹

这是一条有限格不等式。使用原时间圆的三个相邻截面的联合律。额外的二维向量只是构造试态的手段，热迹完全在原转移上取。对紧矩阵群，只需转移有实正核、自伴、算子非负，最大特征值已除去。积分用同一片上的 Haar 概率测度，所有对数均为自然对数。

## 1. 同一物理盒中的两端

时间圆有 \(N=R/a\) 步，设 \(4\mid N\)。取 \(T\) 为上述转移，\(K_d\) 为 \(T^d\) 的积分核，\(Z(s)=\mathrm{Tr}\,T^{s/a}\)，\(Z_R=Z(R)\)。可取正整数步，实数时长只要迹有限即可。设
\[
 l=N/4,\qquad 1\le m<l,\qquad n=l-m,\qquad A=am .
\]
取 \(M\) 份实有界源 \(U_i\) 支撑在时间开带 \((0,la)\)，满足 \(|U_i|\le1,\ E U_i=0\)。用同一词的空间平移或真实空间反射，保证下文每个 \(D_{uv}\) 不依赖 \(i\)。无需各空间读数独立，不要求是单面。取 \(0\le u\le m,\ l\le v\le l+n\)，两端为 \((-u,v)\)，\(d=u+v\)。写
\[
 \mu_d(x,y)={K_d(x,y)K_{N-d}(y,x)\over Z_R},\quad
 f_{i,uv}=E[U_i\mid x,y],\quad D_{uv}=E f_{i,uv}^2,\quad
 F_{i,uv}=f_{i,uv}/\sqrt{D_{uv}} .
 \tag{1}
\]
每次只移一个端点。给定原两端，带内和补弧条件独立，故新预测是旧预测在新端点上的条件期望。取 \(q>0\) 使
\(1\ge D_{uv}\ge D_{m,l+n}\ge q\)，令 \(B=q^{-1/2}\)。最后两片对跖，时间反射为 \(t\mapsto-2A-t\)。因此 \(D_{m,l+n}=E[(\Theta U_i)\tau_{2A}U_i]\)。初始两片没有对跖，只使用 \(D_{0,l}\le1\)。

例如右端移动的一步，用原三个截面
\[
  \Pi_d(x,y,z)={K_d(x,y)\,T(y,z)\,K_{N-d-1}(z,x)\over Z_R}.
 \tag{2}
\]
两边缘恰为 \(\mu_d,\mu_{d+1}\)。左端移动时交换角色。省略下标，用撇号表示新端点，得
\[
 E_{\Pi_d}(F_i-F_i')^2=2(1-\sqrt{D'/D})\le\log(D/D').
 \tag{3}
\]
这里 \(D'/D\) 是同一实源的预测比。两张独立新抽的片不能给出式 (3)。

## 2. 归一化的费用可以望远镜求和

设 \(\Psi_d=\sqrt{\mu_d}\)。构造比较密度
\(b_d(x,y,z)=\Psi_d(x,y)T(y,z)\Psi_{d+1}(x,z)\)。
其积分至多一，因为 \(T\) 是压缩。令
\[
 k_d=E_{\Pi_d}\log(\Pi_d/b_d)\ge0,\qquad
 L_d=E_{\mu_d}\log(K_d/K_{N-d}).
\]
直接消去 \(T\) 和 \(Z_R\)，得到 \(2k_d=L_d-L_{d+1}\)，\(L_{N/2}=0\)。以下说明对每个 \(0<t\le R/4\) 有
\[
 \sum_{d=l}^{N/2-1} k_d
 \le \log Z(la)-\tfrac12\log Z_R
 \le \log Z(t).
 \tag{4}
\]
事实上共同单片边缘为 \(\pi(x)=K_N(x,x)/Z_R\)。设
\(h_d=E_{\mu_d}\log[K_d(x,y)/\sqrt{\pi(x)\pi(y)}]\)。
正算子核的柯西不等式和 Jensen 给
\(h_d\le E_\pi\log[K_d(x,x)/\pi(x)]\le\log Z(ad)\)。
又 \(h_d+h_{N-d}=I_{\mu_d}(x;y)+\log Z_R\)，\(L_d=h_d-h_{N-d}\)。代入即得 (4)。只需连续正核的通常对角版本，原有限 Wilson 格具备。此处没有默认真空占优。

## 3. 把三维位置放进同一试态

取参数 \(0<2B\epsilon<\pi/2\)。令
\[
 \Xi_{uv}(x,y)=\Psi_d(x,y)
 \bigotimes_{i=1}^M(\cos(\epsilon F_{i,uv}),\,\sin(\epsilon F_{i,uv})) .
 \tag{5}
\]
它是两片 Hilbert 空间与 \(M\) 个二能级寄存器上的单位向量。约掉寄存器得端片态 \(\sigma_{uv}\)，秩至多 \(2^M\)。约掉端片得到的寄存器态有相同非零谱。设
\[
 E_x(u,v)=\mathrm{Tr}\,\sigma_{uv}(I-T_x),\qquad
 E_y(u,v)=\mathrm{Tr}\,\sigma_{uv}(I-T_y)
\]
其中 \(T_x,T_y\) 各只作用于一张原片。沿右端的一条边，
\[
 \begin{split}
 \tfrac12(E_y+E_y')&\le 1-\langle\Xi_{uv},T_y\Xi_{u,v+1}\rangle\\
 &\le k_d+\tfrac{\epsilon^2}{2}\sec^2(2B\epsilon)
               \sum_i E_{\Pi_d}(F_i-F_i')^2 .
 \end{split}
 \tag{6}
\]
第一步用 \(T_y\ge0\)；第二步把内积写成 \(b_d\prod_i\cos(\epsilon(F_i-F_i'))\) 的积分，在真实 \(\Pi_d\) 下对对数用 Jensen，再用 \(1-x\le-\log x\) 和 \(-\log\cos z\le z^2\sec^2(2B\epsilon)/2\)。左端相同。

用横纵两向的梯形权重平均，记为横线。长 \(k\) 的整数段内点权 \(1/k\)，两端各 \(1/(2k)\)。右端 \(k_d\) 先沿 \(v\) 求和，再沿 \(u\) 平均。左端也先沿 \(v\) 求和，每个权至多 \(1/n\)。由 (3) 和 (4)，
\[
 \overline{E_x+E_y}\le {2\log Z(t)\over n}+
 {\epsilon^2 M\sec^2(2B\epsilon)\over2}
       (1/m+1/n)\log(1/q).
 \tag{7}
\]
左端的背景费用亦为 \(1/n\)。把它按 \(1/m\) 收费会改变最终指数。

## 4. 两片的熵上端

取 \(0<\zeta<1\)，\(\Lambda=t/[a(1-\zeta)]\)，
\(J=I-T_x+I-T_y\)。不要求 \(\sigma\) 和 \(J\) 对易。对 \(\sigma\) 的非零谱 \(p_j\) 及本征向量 \(e_j\) 用标量 Gibbs 不等式，再用指数函数的 Jensen 不等式，有
\[
 S(\sigma)-\Lambda\mathrm{Tr}\,\sigma J
 \le\log\sum_{j:p_j>0}\exp[-\Lambda\langle e_j,J e_j\rangle]
 \le\log\sum_{j:p_j>0}\langle e_j,e^{-\Lambda J} e_j\rangle .
\]
在 \(J\le\zeta\) 上，两个本征值 \(\lambda_x,\lambda_y\ge1-\zeta\)，
\(1-\lambda\ge(1-\zeta)(-\log\lambda)\)。该段贡献至多 \(Z(t)^2\)。
其余部分只按试态秩收费，故
\[
 S(\sigma_{uv})\le\Lambda (E_x+E_y)
       +\log[Z(t)^2+2^M e^{-\Lambda\zeta}].
 \tag{8}
\]
即使 \(T\) 有规范零空间，这个分割仍有效。不能将无穷维的 \(\mathrm{Tr}\,\exp[-\Lambda(I-T)]\) 当作有限数。

## 5. 每个位置保留了多少信息

每个端点位置分别使用 (1) 的联合律。取独立标准实高斯 \(G_i\)，与原场独立，令 \(Y_i=F_i+\tau G_i\)，\(\tau\ge0\)。按事前给定的次序设
\[
 \nu_{uv}={1\over M}\sum_i E\,\mathrm{Var}(F_i\mid Y_1,\ldots,Y_{i-1}) .
 \tag{9}
\]
定义 \(p=\epsilon^2(B^2+\tau^2)<1/2\)，\(d_0=e^{-2\epsilon^2\tau^2}\)，
\[
 \mathcal I=d_0\,\mathrm{sinc}^2(2B\epsilon)\log((1-p)/p),
 \qquad \mathrm{sinc}(z)=\sin(z)/z .
\]
则
\[
                 S(\sigma_{uv})\ge M\epsilon^2\mathcal I\,\nu_{uv}.
 \tag{10}
\]

证明如下。寄存器在给定端片后是纯积态。每个寄存器独立转动角度 \(\epsilon\tau G_i\) 并忘掉角度。由量子互信息的数据处理，原寄存器的熵至少为此噪声信道后端片与寄存器的互信息。给定端片，噪声后每个寄存器的小本征值是 \(p_0=(1-d_0)/2\)，条件熵总计 \(M h_2(p_0)\)，这里 \(h_2\) 为二元熵。无条件的寄存器熵用链式法则。第 \(i\) 项给定此前寄存器的条件熵至少是给定此前真实 \(Y\) 的条件熵，因为此前寄存器可以由此前 \(Y\) 制备。这使用[强次可加性](https://doi.org/10.1063/1.1666274)及其[数据处理推论](https://arxiv.org/abs/1209.5545)，没有断言从寄存器可以解码出 \(Y\)。连续标记可先分箱再取极限，寄存器始终有限维，条件矩阵按条件期望收敛。

给定此前 \(Y\)，记 \(\phi=E[e^{2i\epsilon F_i}\mid Y_{<i}]\)。当前寄存器小本征值
\(p_i=(1-d_0|\phi|)/2\) 在 \([p_0,p]\) 内。上端用 \(E\sin^2(\epsilon Y_i)\le p\)。取同一条件律下的独立副本 \(F'_i\)，有
\[
 p_i-p_0\ge {d_0\over4}(1-|\phi|^2)
 ={d_0\over2} E[\sin^2(\epsilon(F_i-F_i'))\mid Y_{<i}]
 \ge d_0\epsilon^2\mathrm{sinc}^2(2B\epsilon)\,
       \mathrm{Var}(F_i\mid Y_{<i}).
\]
用 \(h_2(p_i)-h_2(p_0)\ge(p_i-p_0)\log((1-p)/p)\) 并求和，得到 (10)。

## 6. 合并和极限

由 (7)、(8)、(10) 与 \(Z(t)\ge1\)，有原有限热圆的不等式
\[
\boxed{
 M\epsilon^2\left[\mathcal I\bar\nu-
 {\Lambda\over2}\sec^2(2B\epsilon)(1/m+1/n)\log(1/q)\right]
 \le (2+2\Lambda/n)\log Z(t)+
             \log(1+2^M e^{-\Lambda\zeta}) .}
 \tag{11}
\]
保留 (6) 的平方差可以取代 (11) 左边的对数费用，见 [双端核查](AUDIT.md)。每一项的权重均相对于原完整端点联合律。

取 \(M\asymp R^3,\ t_R\sim C\log R,\ \epsilon^2=R^{-\gamma},\ \tau=\log R\)。假定对于可任意大的固定物理 \(A\)，可取 \(q=q_* e^{-2gA}\)，且
\(\liminf_R\liminf_a\bar\nu\ge\eta>0\)，\(q_*>0\) 与 \(A\) 无关。所取 \(A\) 的取整误差可以吸收到 \(q_*\) 中。先固定 \(A,\zeta,R\) 取原细化，秩尾趋零。再令 \(R\) 无界，有 \(\mathcal I/\log R\to\gamma\)，
\[
 {\Lambda (1/m+1/n)\log(1/q)\over 2\log R}
   \longrightarrow {C\over1-\zeta}
      \left(g+{\log(1/q_*)\over2A}\right).
\]
若 \(\gamma\eta>Cg\)，先选小 \(\zeta\) 和大且固定的 \(A\)，使不等式留严格余量。于是所有充分大 \(R\) 和对应充分小 \(a\) 有
\[
             \log Z(t_R)\ \ge\ c R^{3-\gamma}\log R .
 \tag{12}
\]
这里 \(c>0\) 依赖所选余量。若热熵满足
\(\liminf_R\liminf_a\log(1+S_2(t_R))/\log R\le\delta<3\)，
则对每个能用上述低窗探针和同一 \(\eta\) 覆盖的支撑相有
\[
                         \Delta_\xi\ge \eta(3-\delta)/C .
 \tag{13}
\]
否则取 \(\Delta_\xi<g<\eta(3-\delta)/C\) 和 \(Cg/\eta<\gamma<3-\delta\)，由 \(S_2(t)\ge\log Z(t)\) 矛盾。若创新条件只沿子列成立，则热熵上界也必须沿同一子列。所有量均可依赖群。

[第 54 轮第 1 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)提供有界源与 \(q\) 的接口。若原词复值，先在两个分离读数 \(0,4\) 上留严格余量，再取实部、虚部中严格差足够大的一项。两项自配对的和为原自配对。反射对数凸性给该实项同一正下端及其延长，不需固定相的非线性后验收敛。可随格选择分量，压力条件必须覆盖所有允许的选择。只用混合配对时，仍需原构造的相支撑、连续性、稠密性和正确的极限次序。

式 (11) 在原有限 Wilson 格成立。式 (13) 的创新前提和短圆热熵上端都必须另证。固定格距直接扩大空间时，不能扔掉式 (11) 的秩尾。
