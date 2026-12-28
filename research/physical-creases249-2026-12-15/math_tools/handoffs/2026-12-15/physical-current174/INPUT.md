# 固定双份、首达时长和所用原律估计

2026-12-17，狄拉克路第 174 轮。本文作有限格解析推导。新式号为 JC，旧式按相对链接核查。后续的滤波、换元、流线、试验与分段都用于证明，实际核自始至终只有预定的一只。

## 1　物理输入与辅助钟

沿[原提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1 的无界支](../physical-spectra116/RECORDS.md)、[第 168 轮共用输入](../physical-stride168/INPUT.md)。基本 \(SU(2)\)，四个格圆同长 \(L\)，\(8\mid L,\ V=L^4,\ M=V/256\)。\(M\) 只指粗胞数。所有正边取概率 Haar，单位三球，速度 \(v_e U_e\)。每个正向面一次，实部为基本表示半迹。用
\[
 S=\sum_p(1-\operatorname{Re}P_p),\quad Y=\beta S,\quad
 \rho=e^{-Y}/Z,\quad D=\beta^{-1/2}\nabla,\quad f=DY,\quad
 \mathcal M=Df,\quad \delta=D_\rho^*,\quad H=\delta D,\quad P_t=e^{-tH}.
 \tag{JC1}
\]
张量槽用缩放协变导数。\(H_1=D^*D+\mathcal M+2/\beta\) 的第一项为粗联络 Laplace，\(P_t^{(1)}=e^{-tH_1},\ H_1D=DH\)。向量场的分量按 \(D\) 标架给出。\(D_b h=b\cdot Dh\)，雅可比始终相对 \(\rho\)。\(i,j\) 指正边及其三个方向，涉及距离和投影时合并整根。模方及二范均合计全部自由槽，不除格点数。

在空间 \(u(4,8,32)\) 读 \(X=K_j(1)^2/K_j(2)\to\infty\)，\(X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，\(u=2^j u_0,\ La_{\rm lat}=16u,\ \beta\to\infty,\ \beta=O(\log L)\)。先定有限物理前缀、精度、几何，在同史足够晚参考外盒内取足够细相容格，随后扩外盒，最后增长物理层。指定支撑相、点规、全平移、共同四体积减法、完整 Gauss 热迹、电通量、重数与首根一份不变。令 \(A\) 为原空间片对 \((-L/8,L/8)\) 的真硬号，\(h=e_A,\ p_j=\Pr(A=j)\)，号数 \(M_{\rm lab}=X+O(1)\)，\(3/(4M_{\rm lab})\le p_j\le5/(4M_{\rm lab})\)。
\[
 p_v(t)=\langle v,(1-P_t)v\rangle,\qquad
 m=m_A=\min\{k\in\mathbb N:p_h(k)\ge1/4\},\quad
 p_h(1)\le C/X,\quad m\gtrsim XL^2\log X,\quad\log m=o(V).
 \tag{JC2}
\]
最后三项取 [EX96–97](../physical-press169/TRIPLE.md) 和 [DK15](../physical-dirac170/SHELL.md)。无需更强的面积上端。\(m\) 的选取用单份辅助扩散，代入后也是下列双份核的真实整数次数。物理传递热长另计。

两份独立同参真场 \(U,Z\)。取 [SC2](../physical-scales159/README.md) 的四色，\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 为角向扫描。预定整色 \(C\) 中每一根 \(e\) 单独给定外部及同名两根的六钉内积之和，按真实条件律重抽这一对，投影记为 \(P_{\diamond,e}\)。同色不共面。
\[
 T=(K\otimes K)\Big(\prod_{e\in C}P_{\diamond,e}\Big)(K\otimes K),
 \quad Jv=v(U)-v(Z),\quad {\cal D}_k(v)=\langle v,(I-T^k)v\rangle .
 \tag{JC3}
\]
令 \(a_j=\mathbf1_{A=j}/\sqrt{p_j},\ b_{jk}=(a_j\otimes a_k-a_k\otimes a_j)/\sqrt2\)，\(\Gamma_k\) 取全部无序异号对的 \(\langle b_{ij},T^k b_{ij}\rangle\) 等权平均。原序留存扣掉末端换序。\(G\) 是两份每根的角向亏投影与上述固定色每对亏投影之和。[SH5–6](../physical-shell169/DUAL.md) 给
\[
 {\cal D}_m(v)\asymp\inf_w\{\|v-w\|^2+m\langle w,Gw\rangle\},
 \qquad 1-\Gamma_m\ge c\,{\cal D}_m(Jh).
 \tag{JC4}
\]
前式用每轮投影串的有限不对易度数，后式因有符号楔积的首末差控制 \(Jh\) 的首末差。所有守恒空间由预解式自动扣除。

## 2　单份流线及信号

每个原号独立取一次公平实符号，令 \(b=\sigma_A\)。全程共用 JC2 的 \(m\)。
\[
 g=P_1(1+mH)^{-1}b,\quad W=\sqrt m\,Dg,\quad
 q=\sqrt m\,\delta W=P_1b-g,\quad
 \dot X_t=\sqrt m\,W(X_t),\quad X_0=U,\quad
 j_t=\exp\Big[-\int_0^t q(X_v)\,dv\Big].
 \tag{JC5}
\]
\(t\in[0,1]\) 是无量纲确定性流线参数。由 Markov 收缩及方向导数有
\[
 |q|\le2,\quad e^{-2}\le j_t\le e^2,\quad
 E_\rho j_t F(X_t)=E_\rho F,\quad
 \int_0^1 |W(X_t)|^2dt=g(X_1)-g(U)\le2 .
 \tag{JC6}
\]
取 [ZR62–69](../physical-zero173/LIFT.md) 容许的同一个固定小 \(s_*>0\)，\(b_*=P_{s_*}b\)。这个短时只与后面真正双份抬升的固定常数有关。取固定非负光滑 \(\xi\) 紧支撑于 \((0,1)\)，积分为一。对 \(\varphi\in H^1_0(0,1)\) 令
\[
 I_\gamma(\varphi)=\int_0^1 j_t(\varphi q(X_t)-\dot\varphi)b_*(X_t)\,dt,
 \quad I_\gamma=I_\gamma(\xi),\qquad
 d\mathbb P_*=\frac{I_\gamma^2}{E I_\gamma^2}\,d\mathbb P_{\sigma,U}.
 \tag{JC7}
\]
由 JC6 及 \(\int \xi'=0\)，\(E I_\gamma=E_\sigma\langle b,P_{1+s_*}mH(1+mH)^{-1}b\rangle\ge[p_h(m)-2p_h(1)]/2\)。这里 \(\frac{x}{1+x}\ge(1-e^{-x})/2\)，且 \(E_\sigma p_b(t)=p_h(t)\)，\(E_\sigma{\cal D}_m(Jb)={\cal D}_m(Jh)\)。故 \(d\mathbb P_*/d\mathbb P_{\sigma,U}\le C\)。这些正是 [ZR2–5](../physical-zero173/CURRENT.md)、[ZR74](../physical-zero173/FREQUENCY.md) 的信号律。下文一直可用这只原律。

## 3　几项不随格增长的上端

令 \(x(i)\) 以正边起点分到 \(4x+\{0,1,2,3\}^4\)，\(\ell_{ij}=1+\operatorname{dist}(x(i),x(j))\) 用粗格最短环距。对固定有限阶 \(r\)，[ZR35–40](../physical-zero173/WEIGHT.md) 给
\[
 \|D^r W\|^2+\sum_{ij}\ell_{ij}^2\|D^r(D_j W_i)\|^2\le C_r,\quad
 \|W\|_\infty\le C\sqrt m,\quad
 \|D^r H_1W\|_\infty\le C_r/\sqrt m .
 \tag{JC8}
\]
距离项用精确梯度的混合槽对称性，对每个格方向作正负最小非零相位，一形式能量的增量至多 \(CL^{-2}\|W\|^2\)，再以 \(H_1W\) 的方程升阶。所用的乘法和散度估计为 [SH12](../physical-shell169/DUAL.md)、[OD7–8](../physical-order166/README.md)
\[
 \|f_i v\|^2\le C(\|v\|^2+\|D_i v\|^2),\qquad
 \|\delta V'\|^2\le C(\|V'\|^2+\|D V'\|^2).
 \tag{JC9}
\]
第一式只用六面合力。第二式是对任一指定槽取散度。后面也用 [SH34](../physical-shell169/SHELL.md)，即每批指定不同面 \(D_0\) 满足
\(E_\rho\exp(\sum_{p\in D_0}\beta(1-\operatorname{Re}P_p)/2)\le C_0^{|D_0|}\)。

在粗环面取 \((\nabla_{\rm lat}v)_{x,\mu}=v_x-v_{x+\hat\mu}\)，\(\omega_\theta=4\sum_\mu\sin^2(\theta_\mu/2)\)。令 \(K_*=\nabla_{\rm lat}(\nabla_{\rm lat}^*\nabla_{\rm lat})^\dagger,\ \bar e=M^{-1/2}\mathbf1\)，用空间酉 Fourier。对任何固定锚点 \(x_0\)，逐场有
\[
 \mathscr G_+(c)=|K_*c|^2+L^2|\widehat c(0)|^2
 \le C\sum_x (1+\operatorname{dist}(x,x_0))^2|c_x|^2,\qquad
 a_x(A')=\sum_{x(i)=x} f_i A'_i.
 \tag{JC10}
\]
非零频部分 \(\mathscr G(c)=|K_*c|^2\) 用 [RT141](../physical-return171/PHASE.md) 的四维锚点估计，零频由 \(\sum_x(1+d(x,x_0))^{-2}\le CL^2\) 和 Cauchy 得。只用 \(\mathscr G\) 时它也是 \(\sum_{\theta\ne0}|\widehat c(\theta)|^2/\omega_\theta\)。
