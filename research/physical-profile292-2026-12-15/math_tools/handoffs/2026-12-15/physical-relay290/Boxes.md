# 短圆两盒的得分与真峰单片重叠

本节让每只盒读满内部原时间键。所用短圆为 \(8a\)，峰圆为 \(T\)，空间完全相同。每份记录只用各自本圆的同一份原场。所有预定几何、相容整步、参考空间和取限同 [首页](Visits.md)。用 [SR4–11](Time.md)、[SR12–16](Grid.md) 的第一根法向和 [SR17–21](Readout.md)。不假设交叉墙项有上端。

取 \(U\) 为 \([0,a]\) 里任一盒的记录，另取 \(V\) 在 \([3a,4a]\) 里。可以读取盒内全部原键或其任意函数。只要求第一盒在一根空间轴缺一个**固定正宽**开带，足以在缺口里放下预定网的一个闭格和余量。其他轴可绕满，第二盒的空间甚至可绕满。若长短时间网变化，仍用本层 \(a\) 和这些预定相对位置。两次看到的 \(U,V\) 使用同一预定规则。以下 \(\mathbb Q=\mu_{8a},\ \mu=\mu_T,\ P=\mu(\cdot\mid E),\ P_+=\mu(\cdot\mid E^c)\)。

以 \(q\) 为两盒在 \(\mathbb Q\) 下的**真实联合**密度，底取两份独立记录的积参考。可直接用 \(q_U,q_V\) 两边缘的积作底，按下式理解密度，或用有限箱质量。置
\[
 i_q=\log\frac q{q_Uq_V},\qquad
 r=\|\sqrt q\|_{\rm op}^{-2},\qquad
 \Psi=\max\{\min(L,\log r),[i_q]_0^L\}.
\]
逐点开方后的算子范数和密度比均与各自参考换底无关。令 \(R^\circ\) 同 [CT15–17](Center.md)，只读 \(0,4a\) 的局部环。则
\[
 \boxed{\qquad E_P(\Psi-R^\circ)_+=o(L).\qquad}                   \tag{CT20}
\]
在所有 \(\Psi\) 里也可以只取一个分量。这里 \(i_q\) 在峰样本上用**短圆**密度打分。该下端对任一预定网格起点成立，也能对所有这些起点均匀平均。

记 \(\omega=1-2\,\mathrm{TV}(\mu_{x_0},\mathbb Q_{x_0})\)。对任意固定 \(\epsilon>0\)，
\[
 \boxed{\qquad
 \omega+\mathbb Q\{i_q\ge\epsilon L\}\le1+o(1),\qquad
 \omega+E_{\mathbb Q}[i_q]_0^L/L\le1+o(1).
 \qquad}                                                         \tag{CT21}
\]
若 \(\log r\ge\alpha L\) 且 \(0<\alpha\le1\) 固定，还有
\[
 \begin{split}
 &P\{R^\circ<(\alpha-\epsilon)L\}=o(1),\qquad \omega=o(1),\\
 &\sum_{i:p_i\le X^{-1+\alpha-\epsilon}}p_i=o(1),\qquad
 \mathcal H\le(1-\alpha)\theta L+o(L).
 \end{split}                                                      \tag{CT22}
\]
特别，固定 \(0<\epsilon<\alpha\) 时，仅两张完整端片的局部环已经能以 \(o(1)\) 错率判峰圆的空号位，在短圆误报率至多 \(X^{-\alpha+\epsilon}\)。一般只有 CT21 的高概率前件时，不能直接把它当作 CT22 的谱范数前件。

**一个不用空号的约束。** 由 \(P_+\) 在所见四弧上到 \(\mathbb Q\) 的 TV 为 \(o(1)\) 且 \(E_{\mathbb Q}R^\circ\le1\)，CT20 等价于
\[
 2E_\mu(\Psi-R^\circ)_+=E_{\mathbb Q}\Psi+o(L).                 \tag{CT23}
\]
右边第一份样本取短圆，左边第一份取峰圆，两份打分均用各自指定的未筛选密度。若仅验一个排除门槛，CT21 只需单张时间片跨圆 TV 以及同层短圆上一对小盒。比如 \(\liminf\omega>0\) 时，某固定正份额的短圆样本的盒间信息必为 \(o(L)\) 的量级，精确定义由 CT21 给出。

## 1　驻留时两只分开的盒

设 \(H_i=H_{0,4}(i)\)，其余为 \(H_*\)。先沿 \(\liminf\theta>0\)，置 \(P_H=P(\cdot\mid\bigcup H_i)\)。取 \(C_i,C'_i\) 为 [SR9](Time.md) 一弧律 \(\nu_{i,1}\) 在两处的读数信道。给号后所见首末两弧的真近似可取积，具体为
\[
 {\rm TV}\left((P_H)_{UV},\,\pi\right)=o(1),\qquad
 \pi=\sum_i(p_i/\theta)\, C_i\otimes C'_i .
\]
确实在 SR17 的 \(\nu_{i,4}\) 中只把中间两弧的 \(Q_i^2\) 换成 \(\rho_i^2G_i\)。误差每号至多 \(C d_i^2\)，用两端 \(g_i\)、两侧算子范数和中间误差核的 HS 范数。两只盒内的所有真原键均可保留。这里没有用一张片的 TV 直接替换许多原格切片。

由 [SR15 末段](Grid.md) 的 \(r_0=1\) 版本，
\[
 I_\pi(U:V)\le I_\pi(U:i)=o(L).                                 \tag{CT24}
\]
核对此处所需的特例。在 SR12–14 仅用 \(d=1\)，第一根法向的真实转移、共同四体积减法及换轴使总相关费用为 \(O_M(T+L)=o(L^2)\)。在 SR16 给正起点后取 \(k\) 份一弧记录，各间及两头留四条同色弧，令 \(l=k+4(k+1)\)。每次仅换这四弧隔块，费用按所有号合计至多 \(C_k\sum d_i^4=O_\infty\)，SR5 另付 \(O(\eta)=o(1-u)\)。正起点的先验因子 \(u^l\to1\)，\(k\) 固定。于是若 \(v_k=I(i:U^k)\) 对应独立模拟信道，
\[
 \theta(2v_k-v_{2k})\le(1-\delta)\theta v_k+o_k(L),
 \qquad \delta=3/(4M)>0 .
\]
余下按 SR16 从 \(k=1\) 倍增，先固定次数，利用 \(v_{2^j}\le L+o(1)\)，最后送次数到无穷。这个换轴只对缺口第一盒使用，给 \(i\) 后 \(U,V\) 条件独立使 CT24 成立。双盒的时间宽不必缩成裸格步。

## 2　带权平方根与真分母

记 \(c_0=\log(\pi/q)\)，\(i_\pi=\log(\pi/\pi_U\pi_V)\)。有
\[
 E_\pi\exp\{(\Psi-i_\pi-c_0)/2\}
 =\int_{\{\pi>0\}} e^{\Psi/2}\sqrt q\,\sqrt{\pi_U\pi_V}
 \le\|e^{\Psi/2}\sqrt q\|_{\rm op}\le2 .                         \tag{CT25}
\]
末步用逐点上端 \(\sqrt{r}\sqrt q+q/\sqrt{q_Uq_V}\)，两项的算子范均为一。第一项用定义，第二项用两边条件期望的收缩。零质量行列删去即可。因此 \(E_\pi(\Psi-[c_0]_0^L)_+\le I_\pi(U:V)+5=o(L)\)。这是对数正部的积分，不需要把 TV 换成无界 KL 连续性。

写 \(D_{\rm box}=\log(\mu_{UV}/q)\)，\(D=\log(\mu_{[0,4a]}/\mathbb Q_{[0,4a]})\)。由真实桥分解 \(D\) 恰是 CT15 的全端片对数比。上述亏损已截断，可按 TV 换到 \(P_H\)。再以 \(P_H\le C\mu\) 及
\[
 E_\mu e^{c_0-D_{\rm box}}\le1,\qquad
 E_\mu e^{D_{\rm box}-D}=1
\]
得正向替换的均值代价 \(O(1)\)。CT17 另付常数。这证明 CT20 在 \(\bigcup H_i\) 部分的断言。若 \(\theta\to0\)，该部分质量自动消失。余下 \(H_*\) 用 [SR19](Readout.md) 所给 \(E_P[\mathbf1_{H_*}(L-R)_+]=o(L)\)，再用 CT17。两部分合起来即为 CT20。

## 3　共同部分及先验集中

在第一段四弧的完整原场上取次测度
\[
 M_*=\sum_{K}\min(p_i,1/X)\nu_{i,4}.
\]
由 SR17–18、SR21，质量为 \(\omega+o(1)\)，且对任何可测事件 \(D'\)，
\[
 M_*(D')\le P(D')+o(1),\qquad M_*(D')\le\mathbb Q(D')+o(1)
\]
误差一致。由前者和 CT20，\(E_{M_*}(\Psi-R^\circ)_+=o(L)\)。由后者和 \(E_{\mathbb Q}R^\circ\le1\)，\(E_{M_*}R^\circ=o(L)\)。故 \(E_{M_*}\Psi=o(L)\)，于是 \(\mathbb Q\{\Psi<\epsilon L\}\ge\omega-o(1)\)。按 \(\Psi\le L\) 先取层限再送 \(\epsilon\downarrow0\) 得到 CT21 的均值版。若 \(\log r\ge\alpha L\)，同式直接强制 \(\omega=o(1)\)。

记 \(\ell_i=\min(L,\log(1/p_i)),\ \ell_*=0\)。由 SR17、SR19–20 和 CT17，\(E_P|R^\circ-(L-\ell_{Y_0})|=o(L)\)，用下端正部及两侧均值即可。CT20 于是给
\[
 \sum_{K}p_i\big(\ell_i-L+\min(L,\log r)\big)_+=o(L).
\]
这就证明 CT22 余下各式。若 \(P\) 下以高概率超过正阈值 \(bL\)，\(P_+\) 下误报至多 \(\mathbb Q\{R^\circ\ge bL\}+o(1)\le X^{-b}+o(1)\)。短圆本身无需末项 \(o(1)\)。

**限度。** 以上未证明实际 Wilson 小盒必须有高读数或低读数。即使 CT21 的单片共同质量很低，也不能仅此推出 CT22 的大 \(r\)。另有一只未筛选短圆上的多刀费用 [SG1](../physical-slab282/README.md)。要和这里的事件同样本拼接，必须先在相同周期和同一盒位置上重做该布局，不宜把两份不同圆的逐样本下端相加。
