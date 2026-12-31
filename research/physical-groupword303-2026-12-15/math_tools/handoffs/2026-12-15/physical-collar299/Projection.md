# 只给实际观测和实际方向计费

沿 [#299 矩形](RectangleMain.md)、[CF14–19](Force.md) 和 [D1–6](Diagonal.md)。固定一个相容有限格，给真实两张短侧壁 \(Z\)。写 \(\pi=p_A,\ \nu=p_B,\ f_B=\sqrt{dp/d(\pi\nu)},\ i=\log f_B^2,\ d=[i]_0^b\)。两端合为一个 \(B=(B_-,B_+)\)。除另作说明外可先逐份 \(B\) 作估计。以下都是有限格不等式。还没有证明在原 Wilson 史上右端小。

## 1　任意试算子的谱费用可以逐根截断

令 \(R\) 为 \(L^2(\pi)\) 中任一迹类正半定收缩，可依 \(Z,B\) 选。无需保正或保持常数。用正根 \(\lambda_j=e^{-\theta_j}\) 和单位本征函数 \(\phi_j\) 定义
\[
 k(a)=\sum_j e^{-\theta_j}|\phi_j(a)|^2,\quad h(a)=[\log k(a)]_0^b,\quad
 P_x=\sum_{\theta_j\le x}|\phi_j\rangle\langle\phi_j| .
\]
取 \(\log 0=-\infty\)，零空间费用为 \(b\)。记 \(\Psi(t)=t-3+4e^{-t/2}-e^{-t}\) 和 \(u_+=\max(0,u)\)。有
\[
 \begin{aligned}
 \Psi(d)&\le h(A)+\int_0^b(1-|P_x f_B(A)|/f_B(A))_+^2\,dx,\\
 E_p d&\le 3+E_p h(A)+
 E_\nu\langle f_B,((-\log R)\wedge b)f_B\rangle .                 \tag{1}
 \end{aligned}
\]
如需第一行可随时将右边与 \(b\) 取小。若 \(h=b\)，第一行直接成立。否则逐点 Cauchy 给 \(|P_x f_B|^2\le e^x k\)。将 \((1-e^{(x+h-i)/2})^2\) 从零积到 \((d-h)_+\) 所得积分至少为 \(\Psi((d-h)_+)\)，因为 \(i\ge d\) 在非空积分上成立。用 \(0\le\Psi'\le1\)，再将正部平方以全差平方上控，按 \(\pi\nu\) 积分得到第二行。零密度点在 \(p\) 下不计。只求第二行时无须在零空间选基。D2 在未截断能量时给更小常数，(1) 允许不具保正性的压缩、有限秩观测和逐根截断。

一个自选试算子是
\[
 \rho=\int |f_B\rangle\langle f_B|\,d\nu,\qquad
 E_p d\le 3+\sum_{\lambda_j(\rho)>0}\lambda_j(\rho)
                  \min\{b,-\log\lambda_j(\rho)\}.                  \tag{2}
\]
确实 \(\rho\) 的迹为一，对每个可测集 \(D\)，将两侧用 \(1_D\) 左右相乘再取迹得到 \(\int_D k\,d\pi=\pi(D)\)。这些根是联合振幅 \(\sqrt p\) 的奇异值平方。外部耦合和两臂均参与。即使普通谱熵发散，所有 \(\lambda<e^{-b}\) 的总费用也只按总质量乘 \(b\)。这只是必要检验，平方根振幅的谱大不推出 \(E_p d\) 大。

## 2　粗观测不必可微，只保留相应的力投影

给任意有限维观测空间 \(V\subset L^2(\pi)\)，含常数，正交投影 \(Q\)。可用有限端点分箱或有限个已定的点规不变实函数。取 \(H=D^*D\) 为 CF15 的型算子，\(D=\nabla_A\)，限点规不变空间时 \(V\) 也取在其中。以下只要 \(H\) 在常数外有依有限格的正下界。对 \(V_0=V\ominus\mathbb R 1\) 取正交单位基 \(\phi_j\)，写
\[
 G_{ij}=\langle\phi_i,H^{-1}\phi_j\rangle,\qquad
 L_V|_{V_0}=G^{-1},\quad L_V1=0,\quad
 W=\operatorname{span}\{DH^{-1}\phi_j\}.
\]
\(G\) 为 \(DH^{-1}\phi_j\) 的 Gram 矩阵，严格正定。即使 \(\phi_j\) 是阶跃函数，弱方程给
\(\langle DH^{-1}\phi_j,Df\rangle=\langle\phi_j,f\rangle\)。因此
\[
 \langle Qf,L_V Qf\rangle
 =\|\Pi_W Df\|^2
 =\inf_{g\in\operatorname{Dom}D,\ Qg=Qf}\|Dg\|^2.                 \tag{3}
\]
最后一式的极小元为常数均值加 \(\sum_j (G^{-1}a)_j H^{-1}\phi_j\)，\(a_j=\langle\phi_j,f\rangle\)。正交投影 \(Q\) 本身不必保持型域。

令 \(R=Qe^{-sL_V}Q\) 在 \(V^\perp\) 上延零，\(k^V_s\) 是其核对角，\(\delta(V)=E_\nu\|(1-Q)f_B\|^2\)。\(V,s\) 暂只看 \(Z\)。由 (1)、(3) 和 CF14，
\[
 \begin{split}
 E_p d\le {}&3+E_\pi\min(b,\log k^V_s)+ b\delta(V)
       +E_\nu\langle Qf_B,(sL_V\wedge b)Qf_B\rangle ,\\
 E_\nu\langle Qf_B,(sL_V\wedge b)Qf_B\rangle
 \le{}&\frac{s\beta^2}{4}
       E_\nu\|\Pi_W(f_B(m-\bar m))\|_{L^2(\pi)}^2 .               \tag{4}
 \end{split}
\]
\(k^V_s\ge1\)，最后的投影在整个向量场 Hilbert 空间中作，不能按每点另选方向。可在每份 \(B\) 选 \(V,s\)，须改回 (1) 的联合均值。若 \(V\) 由有限分箱 \(C=C(A)\) 给出，\(k^V_s(A)\le1/\pi(C(A))\)，而 \(G\) 只需要有限个 Poisson 源。比较 (4) 与全空间热核时，应同时计算 \(\delta(V)\)。忽略它会使只取常数的方案给所有大信息表收费为零。

**分层选择。** 对每个 \(x\) 自选 \(V_x,s_x\)，设 \(P_x\) 是 \(V_x\) 上 \(s_x L_{V_x}\) 的不高于 \(x\) 投影，在正交补延零。若 \(\sup_{0\le x\le b} k^{V_x}_{s_x}(A)\le e^{h_*(A)}\)，\(h_*\ge0\)，则 (1) 首行用 \(h_*\wedge b\) 照用。积分后能量换成
\[
 \int_0^b E_\nu\big[\|(1-Q_x) f_B\|^2+
                      \|(Q_x-P_x)f_B\|^2\big]\,dx .               \tag{5}
\]
无需嵌套、同基或相互交换。可直接要求 \(P_x\) 自身对角 \(\le e^{x+h_*}\)。每层用实际余量。有限菜单可在同一样本上比较 (1) 首行后取小，第二行仍须按所选对象逐个验证均值。所有逐样本选择用预列有限或可数可测族，以免把不同零测集并起。

**热浴版本。** 取整个辅助场 \(X\sim\mu(\cdot\mid Z)\)，将 \(f_B\) 提升为只读 \(A(X)\) 的函数。给一组覆盖未钉边的块，\(P_j\) 为给其余场后在块内按真条件律重抽的正交投影。用
\(Df=(\sqrt{w_j}(I-P_j)f)_j,\ w_j>0\)。
其型算子 \(\sum w_j(I-P_j)\) 在常数外有依格正下界。积 Haar 下用张量正交分解，每个非常数张量至少被一个 \(I-P_j\) 检出。换真律时用密度的正上下界和条件方差的最小二乘表示。于是 (3)、(4) 第一行逐项成立，第二行用 \(sE_\nu\|\Pi_W D f_B\|^2\)。只在不碰 \(A\) 的块上重抽时 \(Df_B\) 的该分量恒零。\(H\) 自身无需紧预解，不在全空间取热迹。

## 3　随机观测只付样本上真正透露的量

对每个 \(x\in[0,b]\) 及 \(B\)，取任意可测观测通道 \(K=K_{x,B}(dY\mid A)\)，记 \(q=\pi K\)。允许 \(K\) 有确定性分量。将
\(u=\log(dK(\cdot\mid A)/dq)(Y)\)
在奇异部分记作 \(+\infty\)，用 \(K+q\) 作共同底即可。给 \(Y\) 取任意 \(g=g_{x,B}\ge0\)，\(\int g^2dq\le1\)。下式每个内层期望只按所示 \(K(\cdot\mid A)\) 取。
\[
 \begin{aligned}
 \Psi(d)&\le\Phi(A,B),\\
 \Phi(A,B)&=\int_0^b E_K
 \left[{\bf1}_{u>x}+{\bf1}_{u\le x}(1-g(Y)/f_B(A))_+^2\right]dx
 \ \le b .                                                       \tag{6}
 \end{aligned}
\]
这允许看过 \(A,B\) 后在预列菜单中逐层挑最小的整项，毋须付菜单大小。逐项验证 \(q\) 与 \(g\) 的归一时固定整套通道，不能根据输入 \(A\) 更换归一所用的函数。

**证明。** 当 \(0\le x<i\)，写 \(z=K\{u\le x\mid A\},\ r=e^{(x-i)/2}\le1\)。直接有
\(E_K{\bf1}_{u\le x}(g/f_B)^2\le r^2\)。
三角不等式给第二项期望至少 \((\sqrt z-r)_+^2\)。加 \(1-z\) 后至少 \((1-r)^2\)。从零积到 \(d\) 得 (6)。对固定通道和固定 \(g\)，积分号内精确合成
\[
 \Phi=E_K\left[[u]_0^b+(b-[u]_0^b)(1-g(Y)/f_B(A))_+^2\right].
\]
既可逐样本保留余下预算，也可放松成平方误差。取 \(g=E_{\pi K}(f_B\mid Y)\)，或取更大的 \(g=\sqrt{E_{\pi K}(f_B^2\mid Y)}\)，两者都合法。因此
\[
 E_p d\le3+\int_0^b\left\{
 \Pr_{pK_{x,B}}(u>x)+ E_\nu\delta_{x,B}\right\}\,dx,\qquad
 \delta_{x,B}=E_{\pi K_{x,B}}\operatorname{Var}(f_B(A)\mid Y).
                                                                   \tag{7}
\]
若通道固定且不看 \(B\)，首项积分恰为 \(E_{\pi K}[i(A:Y)]_0^b\)，至多为 \(E_\pi\min\{b,\log\int e^u dK(\cdot\mid A)\}+1\)。这由逐输入 Jensen 和 \(K\{u<-v\mid A\}\le e^{-v}\) 得到。此时
\[
 E_\nu\delta_B
  =E_{Y,A,A'}\left[1-\int \sqrt{p(dB\mid A)\,p(dB\mid A')}\right],   \tag{8}
\]
其中 \(A,A'\) 按 \(\pi K\) 给 \(Y\) 后独立。若 \(K\) 随 \(B\) 变化，(8) 不能直接用。用有限分箱 \(C(A)\) 作 \(Y\) 时，(8) 就是 (4) 的 \(\delta(V)\)。一般的随机通道可由带权分箱、随机消去一组读数或热浴末端实现。对 \(M\) 值且不看 \(B\) 的通道，有 \(\Pr_{\pi K}(u>x)\le M e^{-x}\)，来自 \(K(Y\mid A)\le1\) 和小质量输出的和。固定 \(M\) 的首项积分至多 \(\log M+1\)。若只在概率 \(\varepsilon\) 的事件上透露高维完整状态，可直接付 \(b\varepsilon\)，无需控制无限对角。

## 4　隐去随机更新顺序，前后只读墙

仍用 \(\mu(\cdot\mid Z)\) 中的辅助场 \(X\)，先给 \(A\) 按原条件律补齐其余场。随机选择一个块热浴序列 \(\omega\)，权重允许看 \(Z,x,B\)，给这些后独立于 \(X\)。依序更新，输出最后的 \(A'\)。序列无须透露。令 \(P_0\) 为向只读中墙函数的条件期望。对每条序列，恰有
\[
 E_{\pi K_\omega}(f_B(A)\mid A')=(P_0 P_{j_n}\cdots P_{j_1} f_B)(A').
\]
这是测试末态函数后逐个用自伴性，所有中间态均为同一辅助原律。令 \(P_0\) 也算最后一步，沿每个序列写 \(v_0=f_B,\ v_l=P_{j_l}v_{l-1},\ j_{n+1}=0\)，\(v_{\rm end}=v_{n+1}\)。有
\[
 \begin{aligned}
 \delta_{x,B}&=1-\|E_\omega v_{\rm end}\|^2
 \le 4 E_\omega\sum_{j\in\omega}\|(I-P_j)f_B\|^2 .                \tag{9}
 \end{aligned}
\]
重复块按次数计。确实
\(D_\omega=\sum\|v_{j-1}-v_j\|^2=1-\|v_{\rm end}\|^2\)，
\(a_\omega=1-\langle f_B,v_{\rm end}\rangle
=\sum_l\langle(I-P_{j_l})f_B,v_{l-1}-v_l\rangle\)。
故 \(0\le a_\omega\le\sqrt{D_\omega\sum\|(I-P_j)f_B\|^2}\)，而 \(D_\omega\le2a_\omega\)。用 \(\delta\le 2E_\omega a_\omega\) 得 (9)。末步 \(P_0\) 没有原函数损失。若最后还只读 \(C(A')\)，相应增加一次原函数的分箱损失。若用相同的随机块混合 \(P=\sum w_jP_j\) 独立重复 \(n\) 次，且 \(P\) 已直接作用于墙（可将每一步换成 \(P_0P_jP_0\)），更有
\[
 \delta_B=\langle f_B,(I-P^{2n})f_B\rangle
 \le 2n\sum w_j\|(I-P_j)f_B\|^2 .                                \tag{10}
\]
每次都补齐非墙场时取压缩，因压缩后的混合仍是正半定自伴收缩。若有完全未更新的连续坐标，原始输出在该分支上的 \(u=+\infty\)。这笔费用在 (6) 按分支质量乘 \(b\) 保留。若读取的是有限分箱则用分箱自己的密度比。没有从实际差小推出辅助末态透露得少。

**单边及互不共面的并行块。** 对 \(X\) 中每条未固定正边 \(e\)，把相邻六面都沿该边正向起读，记 \(V_{p,e}\in S^3\) 为其余三边组成的同端旁路。其真正单边条件律正比于 \(\exp(\beta U_e\cdot\sum_{p\ni e}V_{p,e})\)，令
\[
 \kappa_e=\beta|\sum_{p\ni e}V_{p,e}|,\quad
 c(\kappa)=\max\{3,5/4+\sqrt{35}\,\kappa/8\},\quad
 l_e(A)=E_X[c(\kappa_e)^{-1}\mid A,Z].
\]
给定其余场后，块 \(J\) 中无任两边共面即为积律。用下一节的一维估计和逐坐标方差分解，
\[
 \|(I-P_J)f_B\|^2
 \le\frac{\beta^2}{4}\sum_{e\in J\cap A}
       E_\pi\big[f_B^2\,l_e(A)|m_e(A,B)-\bar m_e(A)|^2\big] .              \tag{11}
\]
右边的期望作用于整个乘积。结合 (9)，令 \(n_e(x,B)\) 为平均更新次数，得到
\[
 E_\nu\delta_{x,B}\le
 \min\left\{1,\ \beta^2 E_p\sum_{e\in A} n_e(x,B) l_e(A)
                                  |m_e-\bar m_e|^2\right\}.        \tag{12}
\]
这里 \(m_e\) 仍只含朝两臂的两张电面，六面合力只出现在辅助条件律的 \(l_e\)。在 (11) 的 \(X\) 中，给 \(A,Z\) 后补入的辅助端点与实测 \(B\) 条件独立。用实测端点所在同一份场的 \(\kappa_e\) 代替 \(l_e\) 一般会改变乘积期望。可直接用 \(l_e\le1/3\)。不碰中墙的更新在 (12) 不收费，能否使 (7) 的第一项小仍须另证。

## 5　单键倾斜球的下界

单位四元数球 \(S^3\) 用 CF14 的单位左框。沿倾斜轴取 \(U=(\cos t,\sin t\,\omega)\)，\(\omega\in S^2,\ t\in(0,\pi)\)。径向权 \(w=\sin^2t\, e^{\kappa\cos t}\)，\(\mathcal L=\partial_t^2+(2\cot t-\kappa\sin t)\partial_t\)。对 \(\epsilon=0,1\) 写 \(V_\epsilon=2/\sin^2t+\epsilon\kappa\cos t\)。任取光滑 \(v=O(\sin t)\) 且一阶导数有界，正函数 \(h=\sin^\alpha t\,e^{-a\kappa\cos t}\)，分部得
\[
 \int (|v'|^2+V_\epsilon v^2)w
 =\int h^2|(v/h)'|^2w
       +\int (V_\epsilon-\mathcal L h/h)v^2 w .
\]
边界项 \(w v^2 h'/h\) 在两极消失。直接微分得到
\[
 V_\epsilon-\mathcal L h/h=
 \frac{2-\alpha-\alpha^2}{\sin^2t}+\alpha(\alpha+2)
 +[\epsilon+\alpha-(3+2\alpha)a]\kappa\cos t
 +a(1-a)\kappa^2\sin^2t .
\]
取 \(a=(\epsilon+\alpha)/(3+2\alpha)\)。用 \(\alpha=1\) 得下界三，再用 \(\alpha=1/2\) 和算术几何均值得 \(5/4+\sqrt{35}\,\kappa/8\)（\(\epsilon=1\) 时为 \(\sqrt{75}/8\)）。两者合得 \(c(\kappa)\)。

将零均值函数分成球角平均 \(g(t)\) 与逐半径球角均值为零的部分 \(v(t,\omega)\)。后者在两极为 \(O(\sin t)\)。单位 \(S^2\) 球谐的第一正根为二，故后者的角向能量至少给出 \(V_0 v^2\) 的积分，再用上段。对 \(g\) 令 \(v=w^{-1}\int_0^t wg\)，两极仍为 \(O(\sin t)\)。由 \(g=v'+(w'/w)v\) 分部，
\[
 \int g^2 w=\int (|v'|^2+V_1v^2)w\ge c(\kappa)\int v^2w,\qquad
 \int g^2w=-\int g'vw .
\]
Cauchy 即给径向方差上界。两部分在范数和能量上都正交，故单键 Poincaré 常数至多 \(1/c(\kappa)\)。证明含 \(\kappa=0\)，此时等于均匀球的 \(1/3\)。没有对随机六面合力除零。

## 6　接回原场与独立核对

* [D1–6](Diagonal.md) 的 D3 在固定有限格用 \(n\ge2\) 的半时核复合。环上逐点凸性需要保正，逐根单调用 \(K^{1/2} e^{V/n} K^{1/2}\succeq K\) 和两积同非零谱。D4 取极限只需型域和有界乘子。D5 中 \(\log(1+t)-v_B\log t\) 在 \(t=v_B/(1-v_B)\) 达二元熵。\(h\) 可任意，规不变限制只作用在 \(f_B,k_s\) 与 D4 所用的乘子上。D6 用 \(S\le[i]_0^b\)，先在 \(Z\) 内与 \(b\) 取小，再将两项分开。若 \(s\) 按 \(B\) 选择，\(Z\) 内能量须改为按 \(B\) 平均的乘积。未见 D1–6 的符号、常数或条件分母错误。
* [CF14–19](Force.md) 在 \(x=0,a\) 的两短壁上固定整根切向边，\(y=0,\pm r\) 的私截面沿 \(x,z,t\)，\(z,t\) 取满，\(r\) 至少两个原格步。侧墙上的 \(z,t\) 边不再给私截面，跨到第一层的 \(x\) 边归私截面。两臂的中央半磁权相加一次，减去真边缘的导数后消去。单臂只留一张朝内 \(y\) 电面，左右力的导数同号，混合导数是 \(+\beta^2\) 倍协方差。两端不共面且外部权无 \(A\) 导数。若只有一步，另有直接混合二阶导数。CF16 在 \(B\mid A,Z\) 的弱本征式作一次分部，Parseval 后分母为 \(\gamma_j^2\)。CF17 的低秩尾用 \(E_\nu f_B(A)^2=1\)。CF19 的谱投影层积分给 \(\sum_j(s\lambda_j\wedge b)|\langle \phi_j,f_B\rangle|^2\) 后再放宽。CF18 中 \(D=e^{\zeta b}\) 要取整，固定 \(\zeta<\alpha<\epsilon/6\)。联合边缘一直含外部 \(W\)，未发现归一或坐标问题。
* 令 \(\mathcal B(Z)\) 是 (1)、(2)、(4) 或 (7) 的右边，在给 \(Z\) 后取值，或用 \(3+E_p\min_j\Phi_j\)。若 [CF2、5](Rectangle.md) 余量为 \(o(b)\)，\(s_2\ge\varepsilon b-o(b)\) 则每个预列矩形都必须有
\[
 E_Z\min\{b,\mathcal B(Z)\}\ge(\varepsilon/6-o(1))b .
\]
可给 \(Z\) 后在可数个合法试验中取右边下确界。若仅凭一只试验消除此费用，仍需在相同原史上同时证实观测费用与剩余误差小。四维各向同性基本表示纯 \(SU(2)\) Wilson，正边概率 Haar，反边取逆，基本面权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。沿 [#299 §3](RectangleMain.md) 的同裸史、指定相、普通全尾 S1、完整 Gauss 迹、真实动量通量及全重数、共同四体积减法、真换轴平移、上升引理与原格正核。\(L=\log X\ge e^{5m}, T\sim mL,\ b=L^2\)。先固定有限物理前缀、位置、分母和精度，各原外盒走相容整步细限，同提取扩原外盒后增物理层。上述 \(s\)、更新次数和辅助根均无物理质量解释。
* [#277 §2](../physical-peakrelay277/REDTEAM.md) 三类对照沿用。紧 \(U(1)\) 的平坦绕角和通量须另外保留，三色 Maxwell 模 \(E=2\pi/x\) 在 \(x=Y\) 时 \(YE=2\pi\)，固定横边再放长会改变极限。Banks–Zaks 和热边界 \(\mathcal N=4\) 只在同比放大固定形状且热表有界的条件下缺少发散 \(X\)，未假设物质积分保持 Wilson 局域正性。固定短周期 \(1/T_c\) 后放大其余方向的三维 Ising 型临界约化采用另一种限序。未证生产 S1、单尺度 32 或指定相质量隙。

## 7　直接用物理留缝支付两块观测的交叉项

本节只用原场。取 \(k\ge2\) 个预列记录 \(F_j=F_j(A,Z)\)。记
\[
 J_{jl}=i(F_j:F_l\mid Z),\quad J=\max(0,\max_{j<l}J_{jl}),\quad
 g_j=E_\pi(f_B\mid F_j),\quad
 \delta_j=E_\nu\|f_B-g_j\|^2.
\]
下式只要求各对记录有联合密度。给 \(Z\) 后有
\[
 \boxed{\quad E_p d\le E_\pi[J]_0^b+
       \frac{b}{k-1}\sum_{j=1}^k\delta_j+2k .\quad}               \tag{13}
\]
特别两段时，各自的条件 Hellinger 损失系数均为一。这里没有走帽路径，也没有取整墙返回密度。

**证明。** 下式对任意每份 \(B\) 已定、非负且 \(\|g_j\|_{L^2(\pi)}\le1\) 的 \(F_j\) 函数都成立。写 \(a_j=g_j/f_B\)。对 \(j<l,\ t\ge0\)，
\[
 E_p[{\bf1}_{i>J+t}a_ja_l]
 =E_{\pi\nu}[{\bf1}_{i>J+t}g_jg_l]
 \le\sqrt{E_{\pi\nu}(e^{-J}g_j^2g_l^2)\,
           E_{\pi\nu}({\bf1}_{i>J+t}e^J)}\le e^{-t/2}.            \tag{14}
\]
最后一步用 \(J\ge J_{jl}\)，按两记录边缘积积分第一项，第二项用 \(e^J<e^{i-t}\)。点态上
\[
 \sum_j(1-a_j)^2 +2\sum_{j<l}a_ja_l
   =k-1+(\sum_j a_j-1)^2\ge k-1 .
\]
乘 \({\bf1}_{i>J+t}\)，从零积至 \(b\)，左边交叉项至多 \(4\binom k2\)。利用 \(d\le[J]_0^b+[i-J]_0^b\) 即得 (13)。还能把 \(b\delta_j\) 收紧为 \(E_p[(b-[J]_0^b)(1-a_j)_+^2]\)。具体先把 \(a_j\) 换成 \(a_j\wedge 1\)，交叉项只减，再把积分区间收至 \(0\le t<(b-J)_+\)。每条记录也可改为带独立私币的随机通道，这时把私币纳入 \(\pi\)，原 \(f_B\) 不变。

**原格可选的记录及尾。** 在 \(0\le x\le a\) 内由左至右取 \(k\) 个闭条，任意两条在 \(x\) 坐标相隔至少 \(g>0\)，\(F_j\) 读 \(A\) 中整边支架包含于该条的全部边。靠左或靠右的记录各可接触原短壁。用 \(Z_0,Z_a\) 区分短壁。任取 \(j<l\)，将 \(F_j,Z_0\) 放入从零起的整带，将 \(F_l,Z_a\) 放入以 \(a\) 为终端的整带。两缝至少 \(g\)，可在两侧补足整带使两缝同为 \(g\)。沿 [CF1–5](Rectangle.md) 的真 \(x\) 转移上端，有
\[
 \begin{aligned}
 J_{jl}={}&i(F_j,Z_0:F_l,Z_a)-i(Z_0:Z_a)\\
           &-i(F_j:Z_a\mid Z_0)-i(F_l:Z_0\mid Z_a).
 \end{aligned}
\]
首项有 \(C(g)\) 及两份反比对数正尾，后三项共三份负尾。故在未筛选原律上
\[
 \Pr_\mu\{J>C(g)+5(\log(5\binom k2)+v)\}\le e^{-v},\quad v\ge0.  \tag{15}
\]
常数 \(C(g)\ge0\) 也由概率支配可见。取 \(g\) 二幂、\(|\log g|=O(\log L)\)、\(Tg^{-3}+k=o(b)\)，在 CF2 余量 \(o(b)\) 时，
\[
 s_2\ge\varepsilon b-o(b)\quad\Longrightarrow\quad
 \frac1{k-1}\sum_j E_Z\delta_j\ge\varepsilon/6-o(1).              \tag{16}
\]
例如固定 \(a\)，令 \(k\asymp L^{1/4},\ g\asymp a/(2k)\)，取相容二进位置并确保总宽小于 \(a\)。所有记录在各层细限前列定。

**逐样本版本。** 在 (14) 改取 \(g_j=\sqrt{E_\pi(f_B^2\mid F_j)}\)，于是 \(a_j=e^{-i(A:B\mid F_j,Z)/2}\)。给 \(0<\eta<\varepsilon/6\)，\(0<\theta<\eta/2\)。在 \(i>\eta b,\ J\le\alpha b\) 的事件上，若有两段的剩余真信息密度都不超过 \(\theta b\)，则有一对 \(a_ja_l\ge e^{-\theta b}\)。由 (14) 及并界，这个例外的概率至多
\(\binom k2 e^{-(\eta-\alpha-2\theta)b/2}\)，其中 \(0<\alpha<\eta-2\theta\)。所以同一预列矩形上，以至少
\[
 (\varepsilon/6-\eta)/(1-\eta)-o(1)
\]
的概率有 \(i>\eta b\)，并且除至多一段外，给定每段后均仍有 \(i(A:B\mid F_j,Z)>\theta b\)。用 CF2 得高事件概率，(15) 消去大 \(J\) 的例外。并未把这件事解释成每一段各自携带高信息。若要用 (13) 得到小费用，需要至少两个隔开的观测都能以小后验误差恢复目标，这个假设在 Wilson 史上仍未核实。

## 8　反查与复算

1. 令 \(A=B\) 为 \(N\) 态均匀字，取常数投影。\(d=\log N\wedge b\)，(4) 的热核对角为一，方向能量为零。此时 \(\delta=1-1/N\)，舍去它就给错误上端。另取独立私币以概率 \(q\) 输出完整 \(A\)，其余输出星号。每行相对于输出边缘的平方密度积分等于 \(1-q+qN\)，而 (7) 首项积分恰为 \(q(\log N\wedge b)\)。例如 \(q=b^{-1}\)，\(N\ge e^{2b}\)，前者的对数截在 \(b\)，后者仅为一。后验余量并不因此变小。两模型只检验取舍费用的步骤。
2. 取 \(N\) 阶 Walsh 符号阵 \(H\)，\(HH^t=NI\)。令 \(M=\left(\begin{smallmatrix}H&-H\\-H&H\end{smallmatrix}\right)\)，\(p_{ab}=(1+\tau M_{ab})/(2N)^2\)，\(0<\tau<1\) 固定。两边缘均匀，\(i\le\log(1+\tau)\)。写 \(s=(\sqrt{1+\tau}+\sqrt{1-\tau})/2,\ t=(\sqrt{1+\tau}-\sqrt{1-\tau})/2\)。联合振幅是 \((s\,\mathbf1\mathbf1^t+tM)/(2N)\)，两项的左右空间均正交。故 (2) 的正根是 \(s^2\) 一次和 \(t^2/N\) 重复 \(N\) 次。当 \(b=\log N\) 时其截断谱费用至少 \(t^2 b\)。这份严格正表只反查把 (2) 反向使用的错误，没有声称来自 Wilson 单面作用。

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB rate.py
OPENBLAS_NUM_THREADS=1 python3 -IB first.py
~~~

[本地脚本](rate.py) 用标准库和 NumPy，固定种子 324，不写文件。60 张有限表的 660 列后验分别复算 D1–5、(1)–(4)、随机观测、两种热浴顺序及三份记录的交叉估计。180 组单键倾斜球基态变换用 8192 个中点，另核三张稀有披露表和三张 Walsh 表。原脚本核 30 只矩形、13068 张朝内电面、288 个混合导数分量及其余 #299 检查，最大浮点恒等式误差 \(1.92\cdot10^{-9}\)。这些数值检查没有区间认证，未模拟原 Wilson 生产史。
