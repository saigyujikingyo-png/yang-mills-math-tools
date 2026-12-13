# 真空剪切质量阈与全谱质量隙相差至多因子二

在十月构造的每个物理真空相中，记 \(\Delta=\inf\operatorname{spec}(H|_{\Omega^\perp})\)，\(m_2=\inf\{\sqrt{s}:s\in\operatorname{supp}d\sigma\}\)。这里 \(d\sigma\) 是原守恒应力在类时静止系中的剪切 \(T_{12}\) 正谱。则
\[
                         \boxed{\quad m_2/2\le\Delta\le m_2 .\quad}    \tag{1}
\]
每一相使用其自身的 \(d\sigma\)。若能在指定相证明该单一剪切二点的正质量阈，即得到整个真空表示的正质量下界。原构造与本文尚未给出 \(m_2>0\)。由谱锥和 Lorentz 协变，\(\Delta\) 也是全体非真空联合平移谱的不变质量下缘。任何非零无质量动量的轨道均到达任意小的正能量。上界 \(\Delta\le m_2\) 是单插入谱包含于联合谱的直接结果，类时轨道上可将动量趋向静止。[原相 Wightman 条款](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L50-L81) · [真实剪切谱的定义、非零性与无界支撑](stress_rest_channels.md)

## 有限时间的局域空间平移荷

设 \(m_2>0\)，固定 \(0<M\le m_2\)。取空间第一轴的平移荷。写
\[
 B_{\mu\nu}=T_{\mu\nu}-\eta_{\mu\nu}\Theta/3,\qquad
 C_{21|0}=\partial_2B_{10}-\partial_1B_{20},\qquad
 Q(f,c)=-C_{21|0}\big(f(t)x_2c(\mathbf x)\big).
\]
固定任意有界区域中的光滑紧支撑场词 \(A\)。若 \(f\) 实且积分一，\(c\) 在包含该时间带与 \(A\) 的因果交集的球上恒等于一，则 \([Q(f,c),A]\Omega\) 等于 \(P_1A\Omega\)，至多差一个随空间平移约定而定的整体符号。这由 \(T_{01}=B_{10}\)、分部积分、类空局域性和原平移 Ward 等式得到。取 \(C\) 的真空两点时，所有类时标量和一切允许的非零光锥权都被这个旋度消去，常数真空也被导数消去。因此 \(Q(f,c)\Omega\) 的谱只在 \(E\ge m_2\) 上。此处允许 \(A\Omega\) 属于任意质量和自旋通道。[局域旋度荷的推导](stress_rest_channels.md#纯自旋二的局域导数实施原平移荷) · [原构造允许的时间测试与空间截断](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L11-L49)

固定实 \(f_0\in C_c^\infty((-a,a))\)，积分一。任给 \(L>0\)，取
\[
  F_L(z)=\frac{\cos(L\sqrt{z^2-M^2})}{\cosh(LM)},\qquad
  \widehat f_L(z)=F_L(z)\widehat f_0(z).
\]
余弦的偶次级数使 \(F_L\) 为整函数，\(F_L(0)=1\)，在实轴 \(|E|\ge M\) 时 \(|F_L(E)|\le{\rm sech}(LM)\)。又 \(|\operatorname{Im}\sqrt{z^2-M^2}|\le\sqrt{(\operatorname{Im}z)^2+M^2}\le|\operatorname{Im}z|+M\)，故 \(|F_L(z)|\le2e^{L|\operatorname{Im}z|}\)。Paley–Wiener 定理给出实 \(f_L\in C_c^\infty([-a-L,a+L])\)，积分仍为一。时间测试恰满足原 Ward 的要求。

取空间方向固定的另一个紧支撑词 \(D\)，将其平移到 \(-x\,\mathbf e_1\)，记为 \(D_{-x}\)。可取常数 \(a_1,a_2\) 只依两词支撑和 \(f_0\)，使 \(c_L\) 在半径 \(L+a_1\) 的球上为一，在 \(L+a_1+O(1)\) 外为零，且当 \(x>2L+a_2\) 时整个 \(Q(f_L,c_L)\) 与 \(D_{-x}\) 类空分离。第一个 \(L\) 来自 Ward 需要覆盖半宽 \(L+a\) 的时间带，第二个 \(L\) 确保远词与这个荷的整个时间带空间分离。

可从非负紧支撑的平滑单位分解 \(\sum_{\mathbf n\in\mathbb Z^3}\chi(\mathbf x-\mathbf n)=1\) 构造 \(c_L\)，只保留球内及固定边缘宽度的格点。这样所需项有 \(O((1+L)^3)\) 个。每个 \(x_2\chi(\mathbf x-\mathbf n)\) 是两个固定测试的平移线性组合，系数至多 \(1+|\mathbf n|\)。真空平移不变性和三角不等式给出 \(\|Q(f_0,c_L)\Omega\|\le C(1+L)^4\)。将 \(f_0\) 换成 \(f_L\) 在真空向量上正好作用 \(F_L(H)\)，所以
\[
              \|Q(f_L,c_L)\Omega\|
                 \le C(1+L)^4\,{\rm sech}(LM).                        \tag{2}
\]
谱阈只在这个真空范数中使用。在每个固定相中 \(C\) 有限。对共同的有限个基本测试，原构造还给逐相一致的词范数。

记 \(U_x\) 为沿 \(\mathbf e_1\) 的空间平移，令 \(L=(x-a_2-1)/2\)。与远词交换 \(Q\)，并利用实测试的对称性，
\[
 \left|\frac d{dx}\langle D\Omega,U_x A\Omega\rangle\right|
 \le \|Q(f_L,c_L)\Omega\|\,
       \big(\|D_{-x}^* A\Omega\|+\|A^*D_{-x}\Omega\|\big)
 \le C_{A,D,M}(1+x)^4e^{-Mx/2}.                                     \tag{3}
\]
导数作用在空间平移上。等式 \([Q(f_L,c_L),A]\Omega=\pm P_1A\Omega\) 在每个 \(x\) 独立使用，因此无需对 \(x\) 微分荷或时间测试。两个混合词范数对充分大的 \(x\) 一致有界。例如类空交换给 \(\|D_{-x}^*A\Omega\|^2=\omega(A^*A\,D_{-x}D_{-x}^*)\)，其绝对值至多为 \(\|A^*A\Omega\|\,\|DD^*\Omega\|\)。全部乘积先在共同场词域上作光滑涂抹。

## 将空间导数变为非负能量 Laplace 配对

取右楔 \(W_R=\{x_1>|t|\}\)，选任意紧支撑于其内的局域复场词 \(A\)。用实 rapidity 的 boost \(V(u)=e^{iuK}\)，取使 \(\Lambda(i\pi/2)\mathbf e_1=i\mathbf e_0\) 的方向，并写 \(V(i\theta)=e^{-\theta K}\)。Bisognano–Wichmann 对 Wightman 场多项式的定理给
\[
 v=A\Omega\in\operatorname{Dom}V(i\pi),\qquad
 V(i\pi)v=J A^\dagger\Omega=D\Omega,\quad D=JA^\dagger J .
\]
其 \(J\) 是几何 TCP 加一次空间旋转，故 \(D\) 是反射后左楔中具有紧支撑的有限场词（或有限线性组合），可用于 (3)。原构造给每相的真空循环、正能锥、温和场、共同域上的伴随、局域性和强连续 Poincaré 协变。每个固定等级的标签空间有限维，闭于 Lorentz 作用和伴随。每个词只涉及有限个等级。可将这些有限场及其伴随限制到自身生成的真空循环子空间，应用原论文对场多项式的定理。该子空间约化平移和 boost，所得 \(V(i\theta)\) 与原相的谱演算一致。每个有限词各自取得一个几何反射的 \(D\)，可直接使用 Wightman 场词定理。[Bisognano–Wichmann，定理 1(d) 式 45d 与引理 7 式 42c](https://denebola.if.usp.br/~jbarata/leituras-recomendadas/BisognanoWichmann-02-DualityConditionQuantumFields_303_1_online.pdf#page=10) · [原相的场与共同域](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L52-L79) · [各等级的 Lorentz 作用和伴随](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Star.lean#L22-L36) · [场协变与不变域](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/System.lean#L110-L117)

令 \(u=V(i\pi/2)v\)。当 \(x>0\)，\(U_xv\) 仍是右楔词向量，因此也属于 \(V(i\pi)\) 的定义域。由实 boost 协变性解析延拓，
\[
 V(i\pi/2)U_xv=e^{-xH}V(i\pi/2)v,\qquad
 \langle D\Omega,U_x A\Omega\rangle=\langle u,e^{-xH}u\rangle .      \tag{4}
\]
具体地，令 \(z=t+i\theta\)，\(0<\theta<\pi/2\)。向量函数 \(V(z)U_xv\) 与 \(U(\Lambda(z)x\mathbf e_1)V(z)v\) 在该带全纯，在实边界有相同连续值。后一平移的虚部为 \(x\sin\theta\,(\cosh t,\sinh t,0,0)\)，严格朝未来，正能锥使复平移为收缩。带内唯一性及连续取 \(\theta=\pi/2\) 即得第一式。用 \(V(i\pi)=V(i\pi/2)^2\) 即得第二式。对 \(x>0\) 微分，(4) 的负导数是 \(\langle u,H e^{-xH}u\rangle\ge0\)。与 (3) 合并，对 \(0<a<b<M/2\) 得
\[
  a e^{-bx}\|\mathbf1_{[a,b]}(H)u\|^2
            \le C_{A,M}(1+x)^4e^{-Mx/2}.
\]
于是 \(\mathbf1_{(0,M/2)}(H)u=0\)。零能真空项在导数中自动消失。

这些 \(u\) 的线性张成稠密。若 \(w\) 正交于所有这些向量，所有实 boost 后的 \(A\) 仍是右楔内紧支撑场词，故 \(\langle w,e^{itK} e^{-\pi K/2}A\Omega\rangle=0\) 对每个实 \(t\) 成立。Fourier 唯一性给对应有限复谱测度为零。在 \(K\) 的任意紧谱区间可除以严格正的 \(e^{-\pi K/2}\)。扩张区间得 \(\langle w,A\Omega\rangle=0\)。右楔内任一小双锥的局域场词循环，故 \(w=0\)。至此证明 \(\Delta\ge M/2\)。当 \(m_2=0\)，(1) 的上界已给 \(\Delta=0\)。当 \(m_2>0\)，取 \(M=m_2\) 即得结论。[局域场词循环性及其原始出处](stress_spectral_transfer.md#一个截断适用于整个局域词域)

## 系数的可达性与待证谱量

在四维自由实标量的全部场真空表示中，基本场有一粒子质量 \(m>0\)，故 \(\Delta=m\)。正规序应力在真空只产生二粒子态，静止系的 \(T_{12}\) 在相反三动量 \(\pm\mathbf q\) 上振幅正比于 \(q_1 q_2\)。每个 \(2m\) 以上的开邻域都含正测的非零振幅，故 \(m_2=2m\)。这给下界系数 \(1/2\) 的饱和例。在独立的有质量快度轨道上，三种平移距离的四分之一 boost 配对和导数符号也各自通过数值积分检验。原杨–米尔斯相中要应用 (1)，剩余量是其真实 \(d\sigma\) 在某个 \((0,M^2)\) 上为零。有限阶矩在每相严格正定以及剪切支撑在高质量端无界都与 \(m_2=0\) 相容。[固定阶的剪切矩与高质量约束](stress_rest_channels.md) · [独立快度积分复算](stress_rest_channels.py)
