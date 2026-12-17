# 第 164 轮　公共标签梯度在非平坦根上的质量

2026-12-17，式号 SV。接 [CF2–3](math_tools/handoffs/2026-12-15/physical-clock160/README.md)、[WF4、21](math_tools/handoffs/2026-12-15/physical-forms162/README.md)、[PF3、36、38](math_tools/handoffs/2026-12-15/physical-force163/README.md)。下列估计不需要对离散 Wilson 驻点分类。主要区别是把判别事件放在**有同一辅助热时间的梯度平方**中。只取原场有限格内积。

## 1　对象和结果

基本 \(SU(2)\) 四维各向同性单面 Wilson，正边用概率 Haar，反边取逆，单位三球，点规用起点左乘。对有向面 \(p\) 记 \(c_p=\operatorname{Re}U_p\) 为半迹，\(S=\sum_p(1-c_p)\) 每面只计一次，\(\rho=Z^{-1}e^{-\beta S}dU\)。正边 \(e=(x,i)\) 的起点记 \(x_e\)。最大周期距离用于起点、面基点和盒。全格周长为 \(L\)。

物理应用保留[原历史](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)、[普通 S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 无界子列、CF1 的几何与前提。\(u=2^nu_0\)，真空归一的完整 Gauss 热迹在空间 \(u(4,8,32)\) 给 \(X=K_n(1)^2/K_n(2)\to\infty\)，工作圆四边为 \(16u,\ L=16u/a\)。先固定有限物理前缀、共同形状及精度，再取充分晚外盒及各自充分细的相容裸格，最后增长物理层。指定相、共同四体积减法、整数时步、中心与平移标记沿用原约定。下文只用 \(\log(XL)=O(\beta),\ \beta=O(\log L)\) 的细格，常数可依赖这两界。辅助热时间与物理时间分开。

\(P_D\) 为给盒外原边的条件期望，\(Q_D=I-P_D\)，\(D_R(x)\) 包含两端都在半径 \(R\) 内的正边。采用 PF3 的标量及一形式加权 Hodge 算子
\[
 H_0=\beta^{-1}d_\rho^*d,\qquad
 H_1=\beta^{-1}(\nabla_\rho^*\nabla+2)+B,\quad B=\nabla^2 S,
 \quad H_1d=dH_0,\quad
 \mathfrak h(v)=\beta^{-1}(\|d_\rho^*v\|^2+\|dv\|^2).
 \tag{SV1}
\]
异边块只接共面边，每行至多十八个，范数各至多一。内积和范数均对 \(\rho\) 积分并总计所有表项。

在 CF2 取 \(g=(\sqrt{w_j})_{j\ge1}\)。允许事先对表作任一固定线性压缩，算子范数至多一。写
\[
 f=\sqrt X Lg,\quad f_t=e^{-tH_0}f,\quad
 b_t=\beta^{-1/2}df_t=e^{-tH_1}b_0 .
\]
则
\[
 \|f\|_{\infty}\le\sqrt X L,\qquad
 \|b_0\|^2\le C,\qquad
 \|Q_{D_R(x)}f\|^2\le C R^6/L^4\quad(1\le R\le L/16).
 \tag{SV2}
\]
第三项由条件方差不超过距 \(\sqrt{P_Dw_j}\) 的平方，再用根差平方不超过相对熵。这里上确界指表的欧氏长度。SV2 连同点规不变是以下推导对源的全部要求。

令 \(M=\lfloor\log_{16}\beta^{1/2}\rfloor\)，只看 \(M\) 足够大。取 \(T_i=16^i,\ 0\le i\le M\)，
\(J=\{\lceil M/2\rceil,\ldots,M\}\)，\(d_0=1+\log M\)。设
\[
 D_e(R)=\max_{p:\,|x_p-x_e|\le R}(1-c_p).
\]
将证明
\[
 \boxed{\quad
 \frac1{|J|}\sum_{i\in J}E_\rho\sum_e |b_{T_i,e}|^2
    \mathbf1_{\{D_e(2^{\lfloor M/2\rfloor-2})\ge\delta\}}
 \ \le C\frac{d_0}{\sqrt{\delta M}},
 \qquad M^{-1}\le\delta\le1 .\quad}                              \tag{SV3}
\]
从同一张表可选一个 \(t=T_i\)，在相同绝对归一化下有
\[
\boxed{\begin{aligned}
 \|g-e^{-tH_0}g\|^2&\le Ct/(XL^2),\\
 E_\rho\sum_e |b_{t,e}|^2 \sqrt{D_e(2^{\lfloor M/2\rfloor-2})}
   +\beta^{-1}\|\nabla b_t\|^2
   + E_\rho (b_t,A_U b_t)_x
      &\le C d_0^2/\sqrt M .
\end{aligned}}                                                    \tag{SV4}
\]
\(A_U\) 是 [MC2](math_tools/handoffs/2026-12-15/physical-curvature163/README.md) 四维空间矩阵，逐出边方向作用。可同时保留中心及点群不变。对整个表选时间，不逐项选。这里**没有**除以 \(\|b_t\|^2\)。§6 给出归一化选择与慢维数的推论。

## 2　分隔壳和局部散度

固定 \(32\le R\le L/400,\ 0<\delta\le1\)。把每轴分成整数长度介于 \(R,2R\) 的区间，取乘积盒 \(y\)。按面基点归盒。用 \([0,1]\) 值的光滑函数 \(m(c)\)，在 \(1-c\le\delta/2\) 时为零，在 \(1-c\ge\delta\) 时为一，过渡取固定光滑截断的平方。则
\[
 |d m(c_p)|^2\le C m(c_p)/\delta .
\]
这是因为面价在过渡区内的导数长度至多 \(C\sqrt\delta\)。设
\[
 a_y=1-\prod_{p\in y}(1-m(c_p)),\quad
 l_y(e)=a_y\psi_y(e),\quad
 w_y(e)=l_y(e)\prod_{z<y}(1-l_z(e)),\quad W(e)=\sum_y w_y(e).
 \tag{SV5}
\]
此处 \(w_y\) 为边乘子，与 CF 的概率表分开。盒次序任取，\(\psi_y(e)\) 在起点到盒的距离不超过 \(R\) 时为一，超过 \(2R\) 为零，中间线性。任一边只有有界多个盒参与。于是
\[
 \begin{aligned}
 &0\le W\le1,\quad D_e(R)\ge\delta\ \Longrightarrow\ W(e)=1,\\
 &\sum_y |dw_y(e)|^2+|dW(e)|^2\le C/\delta,\\
 &\sum_y|w_y(e)-w_y(g)|^2+|W(e)-W(g)|^2
           \le C R^{-2}\mathbf1_{\mathcal A_e(R)}
                          \quad(e,g\text{ 共面}),                  \tag{SV6}\\[-2mm]
 &\mathcal A_e(R)=\{\exists p:\ R/2\le|x_p-x_e|\le5R,\
                                            1-c_p\ge\delta/2\}.
 \end{aligned}
\]
第二行没有盒体积。每边只在六面中出现，故 \(|da_y|^2\) 至多为 \(C/\delta\) 乘
\(\sum_p m(c_p)\prod_{p'\ne p}(1-m(c_{p'}))^2\le1\)，用独立硬币恰一面命中的概率即可。第三行若有变化，必有一只有缺陷的盒，其 \(\psi\) 在这对边上改变，最大环距下该盒直径至多 \(2R\)。

记 \(b=b_t,\ t\ge1\)，\(B_t(R)=E\sum_e|b_e|^2\mathbf1_{\mathcal A_e(R)}\)。由 SV1，乘子 \(w\) 分别取 \(W\) 或各 \(w_y\)，有
\[
 \mathfrak h(w b)=
 \langle H_1 b,w^2 b\rangle+
 \beta^{-1}E\sum_e|dw(e)|^2|b_e|^2
 -\tfrac12 E\sum_{e,g}(w(e)-w(g))^2\langle b_e,B_{eg}b_g\rangle .
 \tag{SV7}
\]
梯度项由积法则相减，末项由对称化得。用 SV6、\(2ab\le a^2+b^2\) 和 \(\|H_1 b\|\le C/t\)，得
\[
 \mathfrak h(W b)+\sum_y\mathfrak h(w_y b)
       \le C[t^{-1}+(\delta\beta)^{-1}+B_t(R)/R^2].             \tag{SV8}
\]
每个 \(w_y b\) 只在对应的 \(D_{8R}(x_y)\) 有非零分量，\(x_y\) 可取盒角。即使向量的数值读全场，其加权散度仍在给这些边外部后均值为零。由 SV2 及盒数上端 \(C L^4/R^4\)，
\[
 |\langle b_0,W b\rangle|
   \le \Big(\sum_y\|Q_{D_{8R}(x_y)} f\|^2\Big)^{1/2}
                 \Big(\sum_y\mathfrak h(w_y b)\Big)^{1/2}
   \le C R[t^{-1}+(\delta\beta)^{-1}+B_t(R)/R^2]^{1/2}.          \tag{SV9}
\]
对 \(0<s\le R^2\)，谱定理给 \(\|f_s-f\|^2\le s\|b_0\|^2\)。在整表只用一次 SV8，
\[
 |\langle b_s-b_0,W b\rangle|
   \le \|f_s-f\|\sqrt{\mathfrak h(W b)}
   \le C R[t^{-1}+(\delta\beta)^{-1}+B_t(R)/R^2]^{1/2}.          \tag{SV10}
\]
没有把 SV2 的局部方差转送给热化后的 \(f_s\)。取 \(s=R^2\le t\)，用
\(2\langle b_s,W b\rangle=\|W^{1/2}b_s\|^2+\|W^{1/2}b\|^2-\|W^{1/2}(b_s-b)\|^2\)，得到
\[
 E\sum_e|b_{t,e}|^2\mathbf1_{\{D_e(R)\ge\delta\}}
 \le C\left[\frac R{\sqrt t}+\frac R{\sqrt{\beta\delta}}
                +\sqrt{B_t(R)}\right]+\|b_{R^2}-b_t\|^2 .        \tag{SV11}
\]

## 3　让环带只收一次

取 \(h=\lceil\log_4 M\rceil,\ R_i=4^{i-h}\)（\(i\in J\)）。则 \(R_i^2=T_{i-h}\)，在 \(M\) 足够大时 \(R_i\ge 2^{\lfloor M/2\rfloor-2}\)。\(R_i/\sqrt{T_i}\le1/M\)，且 \(R_i\le\beta^{1/4}\)。对任一不减的时间列，谱定理给
\[
 \|b_s-b_t\|^2\le\|b_s\|^2-\|b_t\|^2\quad(s\le t),
 \qquad \sum_{i\in J}\|b_{T_{i-h}}-b_{T_i}\|^2\le C h .         \tag{SV12}
\]
在 \((U,e)\) 空间还可用最大值
\[
 E\sum_e\max_{0\le i\le M}|b_{T_i,e}|^2\le C d_0^2 .            \tag{SV13}
\]
将 \(b_{T_i}-b_{T_0}\) 的前缀差分成二进制对齐区间，每档至多一个，补尾保持常值。逐点 Cauchy 用一次档数。每档把全部不交区间的增量平方积分求和，由 SV12 至多 \(\|b_0\|^2\)。再加 \(b_{T_0}\) 即证。不要求一形式热核逐项非负。

把 \(\delta/2\) 以上的面叫标记面。在任意半径 \(5R_{\max J}+1\) 的盒内，若有 \(k\) 个标记面，则其中至少 \(k/4\) 个含同一根轴。按 PF38 及并集，发生某个这样的盒的概率至多
\[
 4 L^4 [C(1+R_{\max J})^4(1+\beta)^{3/2}]^k\exp(-\beta\delta k/8).
 \tag{SV14}
\]
在 \(\delta\ge1/M\) 内取 \(k=\lceil C_*/\delta\rceil\)，\(C_*\) 只按 \(\log(XL)/\beta\) 上界充分大。由 SV2 和 PF36 的一步热梯度估计
\(\sup_U\sum_e |b_{t,e}(U)|^2\le C XL^2\)，\(t\ge1\)，对表直接把逐点方差求和。故异常场对下式左端的贡献为 \(O(e^{-c\beta})\)。其余场上对每个根 \(e\)，一面至多落在固定数目的环中。结合 SV13，
\[
 \sum_{i\in J}B_{T_i}(R_i)
     \le C k E\sum_e\max_{0\le i\le M}|b_{T_i,e}|^2
                  +O(e^{-c\beta})\le C d_0^2/\delta .              \tag{SV15}
\]
代入 SV11，按 \(J\) 平均及 Cauchy 得 SV3。这里按先定的不同环收同一原场，不能把抽根律误作普通律。

## 4　从面价到协变导数

设 \(D_e=D_e(2^{\lfloor M/2\rfloor-2})\)。由 SV3 对 \(\sqrt{D_e}\) 按层积分，\(D_e<1/M\) 付 \(C/\sqrt M\)，\(D_e>1\) 用 \(\delta=1\)，其余给 \(C d_0\log M/\sqrt M\)。这控制 SV4 的面价项的时间平均。

对每张 \(i,j\) 面，令
\[
 (T_i v)(x)=\operatorname{Ad}_{U_{x,i}}v(x+\hat i),\quad
 D_i=T_i-1,\quad
 F_{ij}=D_i b_j-D_j b_i,\qquad b=b_t .
\]
此处 \(D_i\) 加方向下标，区别于面价 \(D_e\)。WF21 的曲率导数 \(C_p\) 与 \(F_{ij}\) 相差至多
\(C\sqrt{1-c_p}\sum_{e\in p}|b_e|\)，因为逆向两项绕另一侧搬运只差原面的伴随。括号项绝对值至多 \(C\sqrt{1-c_p}\sum_{e\in p}|b_e|^2\)。于是
\[
 |\langle b,B b\rangle-\sum_{i<j}\|F_{ij}\|^2|
              \le C E\sum_e |b_e|^2\sqrt{D_e}.                    \tag{SV16}
\]
点规不变给 \(\sum_i D_i^* b_i=0\)。把 \(\sum\|F_{ij}\|^2+\|\sum D_i^* b_i\|^2\) 展开，对角用 \(D_iD_i^*=D_i^*D_i\)，余项是
\(\sum_{i\ne j}\langle b_i,[D_i,D_j^*]b_j\rangle\)。交换两步只差一个相邻面，逐场 Cauchy 后同样以上式右侧支付，平移变量至多移动两格。故
\[
 \beta^{-1}\|\nabla b_t\|^2+E(b_t,A_U b_t)_x
 \le \mathfrak h(b_t)+C E\sum_e |b_{t,e}|^2\sqrt{D_e},
 \qquad \mathfrak h(b_t)\le C/t.                                \tag{SV17}
\]
这也给 SV4 的时间平均，第一行对每个 \(t\) 成立。取不超过平均的一个时间即可。若另指定有限个或一个随格变动的正交表分解，先直和再取同一时间，保留的是总费用。

## 5　另一个不取共同时间的结论

对满足 SV2 的表，令 \(w\) 为任一同型一形式表，\(\|w\|\le1,\ \|H_1w\|\le\beta^{-1/2}\)，且
\(\sup_U|w(U)|^2\le\exp(C_1\beta)\)。最后的界也可只要求 SV14 异常事件下的平方质量是 \(O(e^{-c\beta})\)。给定 \(\delta\in[M^{-1},1]\)，取 \(R=2^i,\ \lceil M/2\rceil\le i\le M\)。至少有一档（可依赖 \(w\)），其 SV5 乘子满足
\[
 |\langle b_0,W w\rangle|\le C\big[(\delta M)^{-1/2}
                        +\beta^{-1/8}+\sqrt{M}\beta^{-3/8}\big].
 \tag{SV18}
\]
确实，\(2^M\le\beta^{1/8}\)。固定 \(w\) 后不需最大值，所有档的环带平方质量之和至多 \(C/\delta\)，其余同 SV8–9。结论还允许将 \(W\) 换为这些档的等权平均，此时乘子与 \(w\) 无关。SV18 是配对，不声称 \(w\) 自己在这些事件的质量趋零。对任一 \(t\ge\sqrt\beta\) 的 \(w=b_t/C\) 可用此式。要用 PF35 的像，另需其规定的热时间、残差与上确界。

## 6　按维数计两种出路

取 WF2 的至少 \(X-O(1)\) 个号，写 \(q_j=g_j/\|g_j\|\)，令 \(E\) 为这些正交标量的系数空间，\(r=\dim E\)，
\[
 U z=\sum_j z_j e^{-tH_0}q_j,\qquad
 D z= \beta^{-1/2}dUz,\qquad
 \mathcal R(v)=E_\rho\sum_e |v_e|^2\sqrt{D_e}
       +\beta^{-1}\|\nabla v\|^2+E_\rho(v,A_U v)_x.
\]
这里 \(A_U\) 的下标仍为原场。相对于源的系数内积，写 \(G=D^*D\)，\(R\) 为 \(z\mapsto\mathcal R(Dz)\) 的矩阵，\(a_M=d_0^2/\sqrt M\)。用 SV4 选的同一时间，由 \(\|g_j\|^{-2}\le CX\) 及标量热收缩，
\[
 0\preceq I-U^*U,\qquad
 \operatorname{tr}(I-U^*U)\le Ct/L^2,\qquad
 \operatorname{tr}G\le C/L^2,\qquad
 \operatorname{tr}R\le C a_M/L^2 .                                \tag{SV19}
\]
第一迹可用 \(1-e^{-2tx}\le2tx\) 与 WF2。故 \(U\) 是近等距，平滑后没有丢掉号数。对 \(0<\eta,\kappa\le1\)，令
\(n_0(\eta)=\#\{\lambda_j(H_0|_{\mathscr G}):\lambda_j\le 2\eta/(XL^2)\}\)
含常数。给任意 \(A>0\)，有精确梯度的线性空间 \(\mathcal L\)，使
\[
 \boxed{\begin{aligned}
 \dim\mathcal L+n_0(\eta)
     &\ge r-CX\big[A^{-1}+a_M/(\eta\kappa)\big],\\
 v=Dz\in\mathcal L:\qquad
 \eta\|z\|^2/(XL^2)&\le\|v\|^2\le A\|z\|^2/(XL^2),
 &\mathcal R(v)&\le\kappa\|v\|^2 .
 \end{aligned}}                                                    \tag{SV20}
\]
从 \(G\) 删至多 \(CX/A\) 个高根。小于 \(\eta/(XL^2)\) 的低根由 \(U^*U\succeq I/2\) 与极小极大至多 \(n_0(\eta)\) 个。再与 \(R\le\eta\kappa/(XL^2)\) 的谱空间相交即证，不假设二矩阵对易。首个高根截断也可改用平滑前的 \(G_0\succeq G\)，迹上端不变。于是用 \(e^{-tH_1}\) 的乘子还能在同一空间同时取得
\[
 \|H_1v\|\le (et)^{-1}\sqrt{A/\eta}\,\|v\|,\qquad
 \|\mathbf1_{(s,\infty)}(H_1)v\|\le e^{-st}\sqrt{A/\eta}\,\|v\|
                       \quad(s>0).                               \tag{SV21}
\]
取下文示例参数时 \(t\ge c\beta^{1/4}\)，故强残差相对量趋零，PF29 的余项版本适用，且 SV20 已把根极限限制在平坦一支。时间 \(t\) 为 SV3 窗内的共同时间，\(\mathcal L\) 随 \(\eta,\kappa,A\) 可变。中心及点群不变版本由 CF3 取 \(r\ge cX\)，同时缩小 \(\mathscr G\)。例如 \(\eta=\kappa=A^{-1}=a_M^{1/3}\)，损失 \(o(X)\)。因而若更窄的辅助窗只有 \(o(X)\) 根，其余至少 \(X-o(X)\) 维的单位梯度**全空间一致**满足 SV20。这里的 \(\mathcal L\) 按源的 Rayleigh 商与梯度的根读数定义，未断言它包含在 \(H_1\) 的相同硬谱窗内。

对单位 \(v\in\mathcal L\)，在 \(|v_e(U)|^2d\rho\) 选根后，半径 \(2^{\lfloor M/2\rfloor-2}\) 内有一面价至少 \(\delta\) 的概率至多 \(\kappa/\sqrt\delta\)。另对任一预定长度 \(s\) 的格路，逐起点平移同一路，沿真实链搬同方向分量，平方差的总积分至多 \(s^2\kappa\)，按步望远镜和等距即得。这两项可同时让 \(\delta\downarrow0,\ s\to\infty\)。若想在无规约的坐标中比较颜色，不能省去这项搬运。

## 7　适用边界与复算

SV20 排除一种解释，即在 CF2 的原费用量级上，所有大维梯度都必须由有限作用的非平坦驻点承载，同时又没有更慢的大批标量。仍允许大量能量集中在更窄的辅助窗，也允许在局部平坦极限上由微小场响应完成 WF22 的抵消。SV4 的误差乘 \(\beta\) 后没有趋零，不能在 WF22 里删项。对点规不变向量的总费用估计也未给配置空间热时间的物理换算。

* 基本的分部、张量谱和壳层选择在紧致 \(U(1)\) 同样可做。三色自由 Maxwell 的梯度也能局部平行。真正需要和它们分开的仍是伴随搬运与括号的定量抵消。方盒 \(x=Y\) 的自由第一纵波 \(Y E=2\pi\) 与固定 \(Y\) 后 \(x\to\infty\) 的 \(Y E\to0\) 不互换。
* 没有从局部平坦推出刚度下降，未排除四维共形低温响应。含物质的 Banks–Zaks 或热边界超对称模型也未给这里的原 Haar 单面律。有限 \(Z_c\) 的三维 Ising 解禁闭临界点不能按一个有限盒的辅助读数排除。本稿未得到普通 S1 的证明或物理单尺度 32 门槛。
* 在本目录执行 python3 -I -B check.py，需 NumPy。检查独立的非对易矩阵定位、区间最大值与谱差、非平坦原链的 Gauss 与交换子、混合不同朝向的协变测地 Hessian、以及两个不对易 Gram 的计数。数值检验只作索引、符号和量纲核对，不测生产链。其他分支见[有限作用指标](math_tools/handoffs/2026-12-15/physical-index164/README.md)、[正峰](math_tools/handoffs/2026-12-15/physical-front164/README.md)和[短带算法](math_tools/handoffs/2026-12-15/physical-accelerate164/README.md)。
