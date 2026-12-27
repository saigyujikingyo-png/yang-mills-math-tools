# 第 146 轮　局部条件下的长盒曲率与全零动量子空间

2026-12-16。沿用 [W1–24](../physical-visible145/README.md) 的同史条件。本文先在 [第 115 轮 P8](../physical-pressure115/README.md) 的两项压强上端下读出局部曲率与真实子空间，再于 §5.8 撤掉这两项上端，给出压强与信息亏量的定量不等式。这里允许固定三边的首指数远大于 \(X^{-1/2}\)。正峰另在 §7 处理。

* **近零堆积。** 设原历史在 [H1](../physical-hodge136/README.md) 的小首根段，取第 \(m\) 层，\(h=h_m=X+O(1)\to\infty\)。若同层
  \[
     \sqrt h\,\mathcal P_m(\infty,\infty,\infty,1)=O(1),\qquad
     \sqrt h\,\mathcal P_m(\infty,\infty,1,1)^3=O(\log h),
  \]
  那么对 \(k\asymp X^\alpha,\ 0<\alpha<1/2\)，有固定 \(\eta>0\) 使 \(F_k=I(U:Y_k)\le(1-\eta)\log X\)。[W20](../physical-visible145/README.md) 中的固定截面上端、W20b 的幂次条件和 [AG1](../physical-angle138/README.md) 的全曲线上端都可省去。更准确地，在任一共同提取上，局部分组的大原子总质量至少为 P22 的极限概率律在零点外的全部质量，见 PO16。该律取自两条边在 \(h^{1/6}\) 量级的**真实全零动量**副本。
* **更大压强。** 不预设上述两项上端。记 \(L=\log X\)，\(p,q\) 分别为上述三向、两向无限压强。对 \(0<\delta<1\)，§5.8 得到
  \[
       (L-F_k+X^{-\delta})\max\{1,Xp^2,Xq^6/L^2\}\gtrsim L.
  \]
  因而 \(F_k\ge L-O(1)\) 时，逐层有 \(\max\{\sqrt{X/L}\,p,X^{1/6}q/\sqrt L\}\gtrsim1\)。更一般地，置 \(N_m=\min\{h,p^{-2},q^{-6}\log^2(\mathrm e+1/q)\}\to\infty\)。对边长至多 \(N_m^{-\gamma}\) 的小盒，\(\gamma>0\) 固定，**单猜错率至少 \(cN_m/h\)，条件熵至少 \(c N_m\log N_m/h\)**，见 PO19l′、m。即使在边长固定为 \(1/128\) 的盒上，单猜错率乘 \(h\) 也趋于无穷，见 PO19n。PO19o、p 对 B11 号另给固定多份独立样本的错率下端。PO19k、PO26b–c 在 \(N_m\) 与指定多对数之比趋于无穷的条件下给近号组和低能维数，保留同一物理盒时能同时覆盖多层的四个法向。
* **局部读数。** 对固定小盒内的任一事件，可以把 P22 分解为两个非负子测度。二者的一阶矩各自为零。二阶矩可以在先取层限、再放大立方的顺序下由原场事件的未归一积分读出，见 PO13–15。同一读数在换轴时始终保留。对 W 的删字事件，其中一份子测度只支持在零点。每个大原子承担的曲率随短边完全单调，见 PO17a、PO18a。
* **多大一只小盒仍须漏号。** 回到两项压强满足 PO2 的情形。任给 \(\gamma>0\)，在边长 \(h^{-\gamma}\) 的四维盒内读全部原边，有正比例的原号其逐号条件律两两 TV 距离 \(\le C h^{-\zeta}\)，任取固定 \(0<\zeta<\min(1,2\gamma)\)。当 \(\gamma>1/2\) 还可取多对数除以 \(h\)。证明在两棵树上逐层交换对应子盒，用奇数次张量保留反射的不等号，见 PO19a–c。PO19d–e 还给同一列边长趋零、但大于每个固定负幂的母盒，组内直径比任一对数负幂更小。
* **真低能子空间。** PO2 迫使至少一组含有正比例的真窄带号。用 [CU12、34、37](../physical-cuts130/README.md) 和一次正核估计，可以在真 Gauss 空间取出**一个维数至少 \(cX\) 的子空间**。它中心中性、全零动量，原指数在 \([-C/\sqrt h,C/\sqrt h]\) 内。在上述同一只 \(h^{-\gamma}\) 小盒上任意选模至多一的实读数，插入后投到含所有动量的低能输出窗，与同一概率律给出的标量作用相差 \(o(1)\)，按算子范数同时成立，见 PO26。PO19f、PO26a 的四个法向还能共用同一份母盒概率律。窗的下端可缓慢趋于负无穷。这里没有按列数再开平方。
* **另一条正峰列。** [W23](../physical-visible145/README.md) 的局部事件可以装入 [两墙稿 P6](../physical-wall120/README.md) 的共同矩形。因此在两处假设同时适用、\(\max_b p_b\to0\) 时，峰圆上两种判别**按原编号**满足 \(\Pr(C\ne D)\to0\)。有大原子时见 PO28。

以下先证热迹的结论。§6 的子空间估计单独给出，§8 记录对 W 的复核。均为有条件的必要性结果。

## 1　层序、形状和普通压强输入

固定四维基本表示 \(SU(2)\) 各向同性单面 Wilson 历史、完整 Gauss 谱、实正转移、真实平移、整数重数、共同四体积减法及[指定相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。保持 [普通 S1 全尾](../physical-spectra116/RECORDS.md)，反设无严格有限初值。每个有限物理前缀先定需要的全部周期、缝、位置、整步分母与精度，沿同一历史加细、扩外盒，再在相容实表上取物理层列。报告、核和正交列均可在有限原格选取。后面的移动形状每层只需有限份。原格需要的误差可按本层所有有限估计事先压小。谱上的有序比较和标记按 [#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md) 的原限序使用。

记 \(u_m=2^m u_0\)，以它作长度单位。取 [S133.4](../physical-spectral133/README.md) 所列高热秩、小首根偏差段中的任意层 \(m\)。也可直接取满足 [Z1](../physical-zero116/README.md)、\(h_m\to\infty\) 并具有下述普通输入的列。定义
\[
\begin{aligned}
 p&=\mathcal P_m(\infty,\infty,\infty,1),\quad
 q=\mathcal P_m(\infty,\infty,1,1),\quad b=\mathcal P_m(\infty,1,1,1),\\
 a(S)&=\operatorname{vol}(S)\mathcal P_m(\infty,S),\quad
 \lambda_i(S)=a(S)-w_i(S),\quad \min w_i=0,\quad
 Z(u;S)=\sum_i e^{u\lambda_i(S)},\\
 H&=h^{1/6},\qquad B=2^{\lfloor\log_2 H\rfloor},\qquad
 \alpha_m=\sqrt h/B^3\longrightarrow\alpha_*\in[1,8].
\end{aligned}                                                        \tag{PO1}
\]
\(h\) 用第 115 轮的公共基准，\(X=X_m\) 是标准热秩，\(h=X+O(1)\)。\(G_{\rm tr}\) 记 \(Z-h\) 的同史带标记聚点，和后面的分组字母 \(G\) 分开。取
\[
 \boxed{\qquad  \sqrt h\,p=O(1),\qquad \sqrt h\,q^3=O(\log h).\qquad} \tag{PO2}
\]
因此 \(qH=O((\log H)^{1/3})\)，允许它趋于无穷。\(b=o(1)\) 由所选层段给出。

以下固定短边 \(t>1\)。三条长边按原坐标顺序写为 \(u,v,w\)。以第一条为时间，记 \(Z(u,v,w;t)=Z(u;t,v,w)\)。只需下列普通结果。

1. 由 [#108 (53)](../../2026-12-14/physical-cusp108/BOOTSTRAP.md) 和逐轴单调，对 \(v,w\ge1\) 有
   \[
       a(t,v,w)\le t[pvw+q(w/v+v/w)+b/(vw)].                      \tag{PO3}
   \]
   记 \(M(u;t,v,w)\) 为同一普通谱的非零总动量热权，指至少一位非零。由 [P12 第一份缝的证明](../physical-pressure115/README.md) 及[复核 §4.1](../physical-paudit115/README.md)，若 \(v,w\asymp S\)，\(u\) 充分大且 \(u\le C_0 S\)，则
   \[
      M(u;t,v,w)\le C(S^2/u)^{9/4}
              \exp\{C[p S^3+qS^2/u+b/u]\}.                        \tag{PO4}
   \]
   这里用 P12 证明中**尚未加第二份缝**的估计。按 [#108 (57)–(58)](../../2026-12-14/physical-cusp108/BOOTSTRAP.md) 把 \(v,w\) 同轮减半，时间随有序根倍率缩到常数，末两边为 \(S/\sqrt u\) 量级。短端累计对数费用 \(O(qu+bu^{3/2}/S^2)\)，恢复首因子付 \(O(u(pS^2+q+b/S^2))\)，末端用 (57) 在参数 \(S^2/u\) 上的二阶上端。取多项式指数 \(2+1/4\) 即得。只估普通谱。
2. 写 \(R_j=2^j B,\ s_{j,m}=R_j^3/\sqrt h\)，\(s_j=8^j/\alpha_*\)。对二进 \(R\) 记
   \[
    U(R)=Z(R,R,R;t),\qquad
    D(R)=\frac{U(2R)-9U(R)+8U(R/2)}{N R^6},\qquad N=441/8.
   \]
   由 [P9–11、P19](../physical-pressure115/README.md)，对任一固定 \(C_0\) 及 \(1\le R\le C_0H\)，有 \(|U(R)-h|\le C R^6\)，并且
   \[
   \begin{aligned}
    \lim_{R_0\to\infty}\limsup_m |D(R_0)-C(t)|&=0,\\
    \lim_{J\to-\infty}\limsup_m |D(R_J)-C(t)|&=0,\qquad
     C(t)=C_{G_{\rm tr}}(t)>0 .
   \end{aligned}                                                     \tag{PO5}
   \]
   第一行先把 \(R_0\) 固定。也可用 P11 的慢列反证，或用 [#108 W17–20](../../2026-12-14/physical-winding108/SIX.md) 的同时放大极限。第二行先固定整数 \(J\)。两行中 \(R\) 乘任意固定二幂仍可用。正下端和 \(C(t)=O(t^{-6})\) 取所引 W17 的同一非退化聚点族。
3. 沿 [P20–25](../physical-pressure115/README.md) 的提取，在 \(S=(t,B,B)\) 按 \(\xi_i=(\sqrt h/B^2)\lambda_i(S)\) 计数，有
   \[
    \frac1h\sum_i\delta_{\xi_i}\ \longrightarrow\ \mu_t
      \ \text{在连续紧支撑测试上},\qquad
    h^{-1}Z(s\sqrt h/B^2,B,B;t)\longrightarrow
       F(s,t)=\int e^{s\xi}\,d\mu_t(\xi)\quad(s>0),
   \]
   \[
       \mu_t(\mathbb R)=1,\qquad
       \int\xi\,d\mu_t=0,\qquad\int \xi^2\,d\mu_t=2C(t).            \tag{PO6}
   \]
   原始未加热计数可为无穷。只在极限中得到概率。PO4 给任意固定 \(s>0\) 处非零动量的热权 \(H^{9/4+o(1)}=o(h)\)，所以 PO6 也可只计三维全零标记。

**关于局部小首根列。** P8 本来写在全尾 \(b_n\to0\) 的叙述下。这里和 [PE §10.18](../physical-pressure137/README.md) 一样只取同层输入。核对如下。固定层移和固定几何由 S133.4 给 Z1，[#108 子列审计 §§3–4](../../2026-12-14/physical-windcheck108/PRESSURE.md) 说明 W17 的聚点论证及 P10 所用的辅助变层都适用。特别在 \(pR^3+qR=P_R\le1,\ r\le P_R^{-1/16}\) 的变层中，\(b_{m+\log_2 r}\le b+3q+3p^{7/8}=o(1)\)，足够给 (57) 选固定倍率。PO4 及 P12–25 的其余伸缩、P18 的跨档求和均在当层完成，见 [PA §4](../physical-paudit115/README.md)。不必在相邻层假定 PO2，也没有将 H1 给定的小幂次增长窗延到 \(H\)。本文使用的 \(H\) 量级结论来自 P8 的独立证明。

## 2　热时间换轴时原样保留一份局部积分

设 \(\mathcal Y\) 是一只中心固定、四向宽至多 \(1/2\) 的小盒内任意原边。对任意实读数 \(|f(\mathcal Y)|\le1\)，写
\[
 H_f(u,v,w;t)=Z(u,v,w;t)E_{u,v,w;t}f,\qquad
 U_f(R)=H_f(R,R,R;t),\qquad
 D_f(R)=\frac{U_f(2R)-9U_f(R)+8U_f(R/2)}{N R^6}.
\]
在整段改变周期时同一只盒内的原边、方向与 \(f\) 全部保留。它们可依层和原格。以下常数与读数无关。宽度 \(1/2\) 可换成相对每个周期留有固定余量的任一固定界，包带相应加宽即可。

### 2.1　一份局部插入的半周缝

任选一根长轴为热时间 \(u\)，在宽 \(d=1\) 的带内作插入。其核 \(K_f\) 满足
\[
 H_f=\operatorname{Tr}K_f W_{u-d},\qquad
 |K_f|\le W_d\ \text{逐点},\qquad
 \|K_f\|\le e^{d a(t,v,w)}.
\]
若未投影的原边读数涉及带端，可以先向内挪动布局，保留两端空弧。对无需逐位选规范的普通热迹也可在带两端补上 Gauss 投影。\(K_f\) 不必自伴。考虑 [#86 (1)](../../2026-12-13/physical-shear86/SEAM.md) 的同一周期格
\[
    \langle(u,v/2),(0,v)\rangle=\langle(2u,0),(u,v/2)\rangle .
\]
把盒子放在两切法都有正余量的同一局部坐标图中。两种切法的插入积分严格相等。第一种去掉半平移 \(T\) 的改变量至多
\[
 |\operatorname{Tr}K_f(I-T)W_{u-d}|
       \le e^{da(t,v,w)}\operatorname{Tr}(I-T)W_{u-d}
       \le 2e^{da(t,v,w)} M(u-d;t,v,w).
\]
第一步用 \(T=T^*=T^{-1}\) 与普通热核交换，因此 \((I-T)W_{u-d}\succeq0\)。第二步可以先在原格保留奇位迹，再按 #107 取相容极限。另一切法用 \(v/2;t,2u,w\)。无需 \(f\) 与平移交换，也未在扭缝下要求 \(f\) 有任何符号。

若 \(u,v,w\asymp R,\ R\le C_0H\)，由 PO3、PO4，对充分大二进 \(R\) 有
\[
 \boxed{\quad
 |H_f(u,v,w;t)-H_f(2u,v/2,w;t)|
 \le C R^{9/4}\exp C[pR^3+qR+b/R]\le C R^{5/2}.
 \quad}                                                          \tag{PO7}
\]
后一式在 \(R\le H^{3/4}\) 用指数有界，在余段用 \(H^{o(1)}\le R^{1/4}\)。可比常数固定即可。因此对固定八进幂 \(z\)，从 \((zR,R,R)\) 到 \((z^{1/3}R)^3\) 所需的固定次半移也只有 \(O_z(R^{5/2})\) 的**未归一**费用。这里只改变切法和几何，读数从未作轴置换。

### 2.2　一根长边远超过另外两根的普通估计

以下只在 \(f=1\) 使用这一步。取 \(J\le-18,\ H^{3/4}\le R\le R_J\)，选整幂 \(T=8^kR\in[B,8B)\)。对 \(T'\in\{T,T/8,T/64\}\)，有
\[
       |Z(T',R,R;t)-U((T'R^2)^{1/3})|\le H^{9/4+o(1)} .          \tag{PO8}
\]
证明时交替把最长边 \(L_1\) 减半、两短边中较短的 \(S\) 加倍，另一根 \(W\in[S,2S]\)，直到恰成二进立方。一路上 \(R\le S\le W\le L_1\le8H\)。由 #107 (6)，一步费用至多
\[
       2M(S;t,L_1,W)+2M(L_1/2;t,2S,W).
\]
第二项以普通首因子 \(e^{(L_1/2)a(t,2S,W)}\) 乘 \(M(S/2;t,2S,W)\) 作上端，再用 PO3、PO4。指数费用 \(O(1+qH+bH/R^2)\)。

对第一项，沿空间 \(S\to L_1\) 以 \(S/2\) 为左端，令 \(r=(L_1-S/2)/(S/2)\le 2L_1/S\)。#107 (5) 保留所有标记，给 \(w_i(L_1)\ge w_i(S)/r-a(t,S/2,W)\)。故
\[
 M(S;t,L_1,W)\le
    e^{S[a(t,L_1,W)+a(t,S/2,W)]} M(S/r;t,S,W).
\]
指数前因子的对数至多 \(C(p L_1S^2+qL_1+b/S)\)，且
\(S/r\gtrsim R^2/H\gtrsim H^{1/2}\)。PO4 在此处的多项式因子至多 \(C H^{9/4}\)，三项对数费用至多 \(C(pS^3+qSr+br/S)\)。合计仍为 \(O(1+qH+bH/R^2)=o(\log H)\)。至多 \(O(\log H)\) 步给 PO8。该估计只在宽段 \(R\ge H^{3/4}\) 使用。

## 3　跨档三阶差的绝对和

### 3.1　同一截面上的两个核

置
\[
 \begin{aligned}
 d_2(u)&=e^{64u}-9e^{8u}+8e^u,\\
 d_3(u)&=d_2(8u)-64d_2(u)=e^{512u}-73e^{64u}+584e^{8u}-512e^u.
 \end{aligned}
\]
这是节点 \(1,8,64\) 和 \(1,8,64,512\) 上指数函数的二阶和三阶差商，各乘正数。特别有
\[
 d_j(u)=u^j\int_1^{8^j}e^{su}\,d\omega_j(s),\qquad \omega_j\ge0,\qquad
 d_2(u)=1764u^2+O(u^3).
\]
可直接用差商的单纯形积分。对节点 \(x_0,\ldots,x_j\)，把 \(j\) 阶导数在 \(\sum t_ix_i\) 处按 \(t_i\ge0,\ \sum t_i=1\) 积分，固定 \(t_1,\ldots,t_{j-1}\) 先积 \(t_j\) 即得差商递推。因此 \(d_2\ge0\)，\(d_3\) 与 \(u\) 同号。

PO8 的三个立方都有 PO5 的普通增长上端。在 \((t,R,R)\) 的同一截面，常数 \(h\) 被消掉，得
\[
     0\le\sum_i d_2(T\lambda_i/64)\le C T^2 R^4 .
                                                                    \tag{PO9}
\]
其中 \(T^2 R^4\gtrsim H^5\) 足以吸收 PO8 的误差。此处不能用三个 \(O(h)\) 分别估计。

对 \(c=1,1/8,\ a_c=c^{1/3}\)，在同一截面令
\(\kappa_i=\langle\psi_i,K_f\psi_i\rangle\)，取实正交热根基。PO7 给
\[
 \begin{aligned}
 \sum_i \kappa_i e^{-d\lambda_i}d_2(cR\lambda_i)
    &=N(2a_cR)^6 D_f(2a_cR)+O(R^{5/2}),\\
 \sum_i \kappa_i e^{-d\lambda_i}d_3(cR\lambda_i)
    &=N(4a_cR)^6[D_f(4a_cR)-D_f(2a_cR)]+O(R^{5/2}).
 \end{aligned}                                                      \tag{PO10}
\]
只对正热权写谱因子。所有剩余时长都严格为正。\(f=1\) 时 \(\kappa_i e^{-d\lambda_i}=1\)。对一般插入，\(|\kappa_i|\le C\)，由积分表示，对 \(\lambda\le0,\ 7R/8\ge d\)，有
\[
     e^{-d\lambda}|d_j(R\lambda)|\le 8^j|d_j(R\lambda/8)| .
\]
对 \(\lambda\ge0\) 直接丢掉 \(e^{-d\lambda}\)。由普通 PO10 第一式和 PO5，得 \(|D_f(2R)|\le C\)。从固定大起点用
\[
 U_f(2R)-U_f(R)=8[U_f(R)-U_f(R/2)]+N R^6 D_f(R)
\]
作几何求和。起点及前一档由 [CP5](../physical-compression129/README.md) 比较 \(16^4\) 上的原律 \(P_0\)。因 \(8<64\)，遂对 \(1\le R\le C_0H\) 有
\[
        \sup_{|f|\le1}|U_f(R)-hE_0 f|\le C R^6.                   \tag{PO11}
\]
小于起点的有限档也直接用 CP5。

### 3.2　先控正部，再由两个普通端点扣掉负部

令
\[
 A_c(R)=R^{-6}\sum_i|d_3(cR\lambda_i)|,\qquad
 A_c^+(R)=R^{-6}\sum_{\lambda_i>0} d_3(cR\lambda_i).
\]
在固定大起点 \(R_*\le R\le H^{3/4}\)，有 \(R\lambda_1\le C[pR^3+qR+b/R]\le C\)。对有界的 \(u\ge0\)，\(d_3(u)\le C u d_2(u)\)，故 PO10 给这一段的
\[
       \sum_R A_c^+(R)\le C(pH^{9/4}+q H^{3/4}+b/R_*)=o(1)
\]
（和均按二进档）。在 \(H^{3/4}\le R\le R_J\) 令 \(A=T/(64cR)\ge1024\)。对 \(u\ge0\)
\[
       d_3(u)\le C u^3 e^{512u}\le C A^{-3} d_2(Au).
\]
事实上 \(d_2(z)\gtrsim z^2e^z\) 于 \(z\ge0\)，且 \(Au e^{-Au/2}\) 有界。由 PO9，
\[
          A_c^+(R)\le C R^{-6}(R/T)^3T^2R^4\le C R/T.
\]
此段和至多 \(C2^J\)。即使 \(qH\to\infty\)，在这里也无需把 \(qH\) 直接作为每档的上端。

最后，PO10 第二式对普通迹作带符号求和，恰得
\[
 \sum_{R_*\le R\le R_J} R^{-6}\sum_i d_3(cR\lambda_i)
  =N(4a_c)^6[D(4a_cR_J)-D(2a_cR_*)]+O(R_*^{-7/2}) .
\]
绝对和等于二倍正部减去带符号和。两个端点按 PO5 先后归到同一 \(C(t)\)。结合 PO10 的插入版和负轴平移界，得到
\[
 \boxed{\quad
 \lim_{R_*\to\infty}\limsup_{J\to-\infty}\limsup_m
 \sum_{R_*\le R\le R_J}
 \left[A_1(R)+A_{1/8}(R)
      +\sup_{|f|\le1}|D_f(4R)-D_f(2R)|\right]=0 .
 \quad}                                                           \tag{PO12}
\]
起点和终点各自固定后才取层极限。式中没有对插入的三阶差预设符号。

## 4　每只局部事件的中心测度

先取任意 \(0\le f\le1\)，沿子列使 \(E_0 f\to p_f\)。在 \((t,B,B)\) 读 \(\kappa_i\)，置
\[
                  \nu_{m,f}=h^{-1}\sum_i\kappa_i\,\delta_{\xi_i}.
\]
有限原格可有符号。PO3 给 \(a(t,B,B)=o(1)\)。在任一固定 \(\xi\) 紧窗，
\[
     e^{d\lambda_i}-e^{da(t,B,B)}
              \le\kappa_i\le e^{da(t,B,B)}.
\]
下端是用 \(K_{1-f}\) 的范数得到的，故在窗内为 \(-o(1)\)。由 PO6 可在紧支撑测试上再提取 \(\nu_{m,f}\to\nu_f\)，得到
\[
 \boxed{\quad
   0\le\nu_f\le\mu_t,\qquad
   h^{-1}H_f(s\sqrt h/B^2,B,B;t)\longrightarrow
         F_f(s):=\int e^{s\xi}\,d\nu_f(\xi)\qquad(s>0).
 \quad}                                                          \tag{PO13}
\]
在正、负尾分别用 PO6 在 \(2s,s/2\) 的上端，紧窗内 \(e^{-d\lambda_i}\to1\)，故同一提取对所有固定 \(s>0\) 及趋向它的移动参数成立。非零标记在紧窗的计数是 \(o(h)\)。若原格重根中用实基，先按全零投影与其正交补分开即可。特别是 \(f\) 本身无需平移不变。

对每个固定整数 \(j\)，把 \((8^j B,B,B)\) 经 PO7 搬到三边 \(R_j\) 的立方，仅付 \(o(h)\)。故 PO11 给
\[
            |F_f(s_j)-p_f|\le C s_j^2\qquad(j\le0).
\]
因 \(\mu_t\) 有二阶矩和正轴指数矩，可在 \(s=0+\) 作二阶展开。由此
\[
 \begin{aligned}
 \nu_f(\mathbb R)&=p_f,\qquad \int \xi\,d\nu_f(\xi)=0,\\
 \lim_{J\to-\infty}\lim_m D_f(R_J)
   &=\lim_{J\to-\infty}
      \frac{F_f(8s_J)-9F_f(s_J)+8F_f(s_J/8)}{N s_J^2}
     =\tfrac12\int \xi^2\,d\nu_f(\xi),\\
 \lim_{R_*\to\infty}\limsup_m
     \left|D_f(2R_*)-\tfrac12\int\xi^2\,d\nu_f(\xi)\right|&=0.
 \end{aligned}                                                      \tag{PO14}
\]
末行用 PO12 逐档比较到 \(R_J\) 为止。它允许在固定立方上先取任意局部事件的层极限，再放大立方。子测度只须沿一条共同提取存在。任意固定有限分割或可数列读数可同步提取，线性关系保持。

记上述长圆上的原律为 \(P_{m,s}\)，\(F=F(s,t)\)。Jensen 及 Cauchy 给
\[
           p_f\le F_f(s)\le [p_f F(2s,t)]^{1/2}.
\]
在每层先选最坏事件，再按 PO13 提取即可有
\[
 \begin{aligned}
 \limsup_m \operatorname{TV}(P_{m,s}|_{\mathcal Y},P_0|_{\mathcal Y})
                    &\le 1-1/F,\\
 E_0 |f_m|\to0,\quad |f_m|\le1
       &\ \Longrightarrow\ E_{m,s}|f_m|\to0 .
 \end{aligned}                                                      \tag{PO15}
\]
例如第一行取使 \(P_0-P_{m,s}\) 最大的事件。第二行在移动事件上也有效。由 PO6 的正方差，\(s>0\) 时 \(F>1\)。

## 5　所有离零质量由局部分组的大原子承担

### 5.1　原号及分组的量词

在 \(P_0\) 下取 [CU1](../physical-cuts130/README.md) 的一根时间窄带号 \(U\)，先验 \(\pi_i=(1+o(1))/X\) 一致。\(Y_k\) 是 [V1](../physical-visible144/README.md) 的同心小立方，边长 \(32\cdot 2^{-k}\)，包含全部原边。置
\(L=\log X,\ F_k=I(U:Y_k),\ H_0=C(1+L)^C\)，后者覆盖 CU 的多对数误差。先用 \(k\asymp X^\alpha,\ 0<\alpha<1/2\)。
照 V1，取
\[
 k-\lfloor k/(1+L)\rfloor\le l\le k-\lceil k/(2+2L)\rceil ,
 \quad G=g(U),\quad \widehat G=\chi(Y_l),\quad
 \sigma_{m,b}=\mathcal L_0(Y_l\mid G=b).
\]
由 CU16–18 的移动起点版，可同时有
\[
 \Pr_0(\widehat G\ne G)+
 \sum_i\pi_i\operatorname{TV}(\mathcal L_0(Y_l\mid U=i),\sigma_{m,g(i)})
 \le e_m=C[(H_0+k)/X+(1+L)^3/k]=X^{-\alpha+o(1)},\qquad
 H(G)\ge F_k-o(1).
\]
这里只用原 V1 区间的前一半，保留 \(k-l\gg\log X\) 给 §6。将字母按 \(p_{m,b}=\Pr_0(G=b)\) 降序重排，补零，提取
\[
                    p_{m,b}\to p_b,\qquad p_\circ=\sum_{b\ge1}p_b .
\]
\(p_\circ\) 可以小于一。下面把 \(p_b>0\) 的字母称为大原子。它指**按此提取**有正极限质量的单个字母。

### 5.2　固定网格的 W10 足以决定移动热律的一部分

对每个固定 \(t>1\)，用 [W1–11](../physical-visible145/README.md) 的 \(j=0\)，三根长轴的步长取 \(1/8\)，短轴步长 \(t/16\)。W 的布局常数 \(c>0\) 取小，使所有报告合在一只边长小于 \(1/2\) 的盒内。任取一列充分慢的 \(r_m\to\infty\)，使最大的 \(2r_m\) 项和与前 \(r_m\) 项和都趋于 \(p_\circ\)。先排除前 \(r_m\) 项，再按 W10 的共同网格删去至多 \(r_m\) 个字母。记余下字母的 W4 事件之并为 \(E\)。其布局、留存字母和原边在各个固定网格点相同。由 W3 及 CU1，
\[
        P_0(E)\longrightarrow 1-p_\circ,\qquad
        P_0(E_b\ \triangle\ \{\widehat G=b\})\to0
             \quad\text{对每个固定 }b .
\]
后一式也可直接按各报告与 \(e_G\) 的平均平方误差取并。W3 的绝对频数估计即足以给前一式。

对固定大二进 \(R_*\)，保持另两长边为 \(R_*\)，以第一长轴的三个时长 \(R_*,8R_*,64R_*\) 取 \(d_2\) 的线性组合。它消去一切仿射函数，所以由 W10 的有限个一步二阶差得该组合趋零。由 PO7，
\[
              \limsup_m |D_{\mathbf1_E}(2R_*)|\le C R_*^{-7/2}.
\]
这里 \(C\) 独立于 \(R_*\)，因为只用固定形状比的 PO7。W10 不需要在随层增长的网格上一致。由 PO14，\(\nu_{\mathbf1_E}=(1-p_\circ)\delta_0\)。再对每个固定 \(b\) 的 \(\{\widehat G=b\}\) 同时提取，记所得子测度为 \(\nu_b\)。由 PO15，它可用 \(E_b\) 替换。对有限个 \(b\)，它们的 W 事件与 \(E\) 最终互斥。把对应子测度相加得到 \(\le\mu_t\)，再用总质量恰为一，即得
\[
 \boxed{\quad
 \mu_t=(1-p_\circ)\delta_0+\sum_{b\ge1}\nu_b,\qquad
 \nu_b(\mathbb R)=p_b,\qquad \int\xi\,d\nu_b=0,\qquad
 \mu_t(\mathbb R\setminus\{0\})\le p_\circ .
 \quad}                                                          \tag{PO16}
\]
各 \(t\) 可另提取子测度，右端 \(p_\circ\) 相同。由 \(\mu_t\) 的正方差，\(p_\circ>0\)。更具体地，若 \(P_{m,s}\) 只看容纳 \(E\) 的小盒，则其与 \(P_0\) 的 TV 下极限至少为 \((1-p_\circ)(1-1/F)\)，因为 \(P_{m,s}(E)\to (1-p_\circ)/F\)。

### 5.3　全份原边律及二阶差的分解

令
\[
     a_b(s)=\int(e^{s\xi}-1)\,d\nu_b\ge0,\qquad
     c_b=\tfrac12\int \xi^2\,d\nu_b\ge0 .
\]
由 PO16，\(\sum a_b(s)=F-1,\ \sum c_b=C(t)\)。在 \(Y_l\) 上有
\[
 \boxed{\begin{aligned}
 \sup_{|f|\le1}\left|
        F E_{m,s}f-E_0 f-\sum_b a_b(s)\sigma_{m,b}(f)\right|
              &\longrightarrow0,\\
 \lim_{R_*\to\infty}\limsup_m\sup_{|f|\le1}\left|
       D_f(2R_*)-\sum_b c_b\sigma_{m,b}(f)\right|&=0 .
 \end{aligned}}                                                     \tag{PO17}
\]
没有对应行时任选概率律补齐。在 \(Y_k\) 或其子盒上直接取边缘。

证明如下。给定 \(0\le f_m(Y_l)\le1\)，取 [CU9](../physical-cuts130/README.md) 在一只固定小根盒上的叶均值 \(\overline f_m\)，叶中可放 \(Y_l\)。它在 \(P_0\) 下到 \(\mathcal L_0(Y_l\mid U)(f_m)\) 的平均误差为 \(O(H_0/X)\)。由分组误差，
\[
              E_0|\overline f_m-\sigma_{m,\widehat G}(f_m)|=o(1).
\]
两部分的并仍在允许的固定小盒内。PO15 将这一式送到 \(P_{m,s}\)。真实平移不变性给 \(E_{m,s}\overline f_m=E_{m,s}f_m\)。因此只需研究预测字母的重量
\[
      w_{m,b}(s)=h^{-1}Z(s\sqrt h/B^2,B,B;t)\,P_{m,s}(\widehat G=b).
\]
每个固定 \(b\) 有 \(w_{m,b}-p_{m,b}\to a_b(s)\)。在全部负差的字母集上用 PO13 的局部 Jensen 下端，并用 \(P_0(\widehat G\ne G)=o(1)\)，得 \(\sum_b(p_{m,b}-w_{m,b})_+\to0\)。总差趋于 \(F-1=\sum_b a_b(s)\)，故 \(w_{m,b}-p_{m,b}\to a_b(s)\) 在 \(\ell^1\) 中成立。第一行得证。

再提取 \(E_0 f_m\to p_f,\ \sigma_{m,b}(f_m)\to y_b\) 于每一固定 \(b\)。第一行在所有 \(s>0\) 的极限为 \(p_f+\sum_b a_b(s)y_b\)。其零点二阶系数为 \(\sum_b c_b y_b\)，因为逐项先减去 \(1+s\xi\)，由 PO16 和正轴指数矩支配。代入 PO14 即为第二行。若想避免上确界和 \(R_*\) 取限的交换，可在任意固定 \(R_*\) 逐层先选最坏读数，再用 PO12 从 \(R_*\) 向上比较到固定 \(J\)。此处 PO14 前两行在该提取的误差有共同上端
\[
 \int \left|\frac{e^{8s_J\xi}-9e^{s_J\xi}+8e^{s_J\xi/8}}{N s_J^2}
                  -\frac{\xi^2}{2}\right|\,d\mu_t(\xi)
       \longrightarrow0 .
\]
它与起点和读数无关，PO12 的费用也与读数无关。线性平移缩放处理一般实 \(|f|\le1\)。

由第一行和 \(\widehat G\) 识别各组，在 \(Y_l\) 上实际上有
\[
 \lim_m\operatorname{TV}(P_{m,s}|_{Y_l},P_0|_{Y_l})
 =\frac{(F-1)(1-p_\circ)+\sum_b|a_b(s)-(F-1)p_b|}{2F}.
\]
下端按字母读出，上端用混合律的 TV 收缩。按前 \(r\) 项与尾拆开、再令 \(r\to\infty\)，因 \(\sum_b a_b=F-1\) 而得式中的尾项。由此区分出长圆上发生改变的组及仍然看不到改变的组。

### 5.3a　每个大原子的曲率随短边完全单调

上面虽允许各 \(t\) 分开提取，还可取一张同时适用于全部 \(t>1\) 的表。固定分组和预定叶读数 \(\widehat G\)，写 \(\nu_{t,b},a_b(s,t),c_b(t)\) 恢复 \(t\) 变量。则存在 \((0,\infty)\) 上的非负测度 \(\omega_{b,s},\omega_b\)，使
\[
 \boxed{\quad
       a_b(s,t)=\int e^{-tu}\,d\omega_{b,s}(u),\qquad
       c_b(t)=\int e^{-tu}\,d\omega_b(u),\qquad
       \sum_b c_b(t)=C(t).
 \quad}                                                          \tag{PO17a}
\]
可先取 \(s>0\) 有理。故一个固定字母要么在所有短边上都承担正的二阶质量，要么处处不承担。

证明在四向都固定使用步长 \(1/16\) 的 W4 镜像布局。其单字母事件 \(E_b\) 与 \(\{\widehat G=b\}\) 在 \(P_0\) 下相差 \(o(1)\)，由 PO15 可替换到各长圆。这里不删字。按短轴切，正平方核 \(K_b\) 不依赖 \(t\)，真实热迹除以 \(h\) 是变量 \(t\) 的双边指数积分，系数
\(h^{-1}e^{-8\lambda_i/16}\langle\psi_i,K_b\psi_i\rangle\ge0\)。
这些 \(\lambda_i\) 是短轴作时间时三条长边的原指数。对固定 \(s\) 在任意内紧段的两侧取相邻有理时长，普通 \(F\) 的上端给两侧热尾和局部紧性。抽取全部有理 \(s,t\) 及字母后，得到 \(t>1\) 上的正指数积分。对任一固定实 \(t>1\)，按 PO13 在长轴上再提取，全部有理 \(s>0\) 上的值已唯一决定子测度 \(\nu_{t,b}\)，故无须为不同 \(t\) 另行选择极限。沿该 \(t\) 按 §5.2 作 W10 删除也不改变这些值。由 PO16 得
\[
  0\le F_b(s,t)-p_b=a_b(s,t)\le F(s,t)-1
        \le s^2 e^{s d(1)/t} C(t)\longrightarrow0\qquad(t\to\infty).
\]
末式用 [P24](../physical-pressure115/README.md) 及 \(t d(t)\le d(1)\)，在 \(\xi<0\) 上只付 Taylor 的二次项。因而正指数积分没有正指数，零指数质量恰为 \(p_b\)。扣去该项即给第一式。对任一实 \(s>0\) 取有理近似，或把 \(a_b(s,t)\) 除以 \(s^2\) 令 \(s\downarrow0\)，仍由两侧邻点上端提取正指数积分。极限被上式及 \(C(t)=O(t^{-6})\) 控制，故不出现零指数质量。这证明 PO17a。未假定不同 \(t\) 处有携带同一字母的逐根排序耦合。

### 5.4　压强与信息亏量

设 \(d(u)=\lim_m\sqrt h\,u\mathcal P_m(\infty,\infty,\infty,u)\)，取 [P24–25](../physical-pressure115/README.md) 的共同提取，\(v(u)=\sqrt{2C(u)}\)。对 \(1\le\tau<t<t'\)，置 \(r=(t'-\tau)/(t-\tau)\)。则
\[
 \boxed{\quad
 v(t)[v(t)-r v(t')]_+
    \le (r-r^{-1})d(\tau)
       \min\{\tfrac12\sqrt{p_\circ}\,v(t),\ p_\circ d(t)\}.
 \quad}                                                          \tag{PO18}
\]
在 P25 耦合上写 \(X_0=\xi_t,\ Y_0=\xi_{t'}\)，\(D=d(\tau)\)。两向比较给
\(rY_0-(r-1)D\le X_0\le Y_0/r+(1-1/r)D\)。
对正部、负部分别乘 \(X_0^+\) 和 \(X_0^-\)，得到
\[
 E X_0^2\le r E|X_0 Y_0|+(r-r^{-1})D\,E X_0^+ .
\]
这里 \(E X_0^+=E X_0^-=\tfrac12E|X_0|\)，由 PO16 和 P24 给所列两个上端。令 \(t'\) 充分大，由 \(v(t')=O((t')^{-3})\) 获得正下端。若另有 \(d(u)\le K u^{-3}\) 于 \(u>1\)，则 [P27](../physical-pressure115/README.md) 还给
\(2C(t)\le p_\circ d(t)\mathcal L_a(t)\) 对每个 \(1<a<t\) 成立。只在 \(\xi\ne0\) 上对 \((d(t)-\xi)(\xi+\mathcal L_a(t))\) 取积分即可。PO18 未用这条全曲线条件。

更细地，PO17a 使 \(\mathcal A=\{b:c_b(t)>0\}\) 与 \(t>1\) 无关。PO16 最后一个不等式及 PO18 的右端均可把 \(p_\circ\) 改为 \(p_{\rm act}=\sum_{b\in\mathcal A}p_b\)。在上述 P27 的附加条件下，对每份 \(\nu_{t,b}\) 单独用中心性及支撑上端，得到
\[
         \sum_{b\in\mathcal A}
           \sup_{1<a<t}\frac{2c_b(t)}{d(t)\mathcal L_a(t)}
                              \le p_{\rm act}\le p_\circ .         \tag{PO18a}
\]
上确界对 \((a,t)\) 同取。因总曲率正，分母不能为零。各组选择检验短边时可以不同。

每条子列再次提取后 \(p_\circ>0\)，故 \(\liminf_m\max_b p_{m,b}>0\)。否则沿最大项趋零的子列所有固定 \(p_b\) 都为零。对于 \(Y_k\) 读出的任意名单 \(\mathcal D\)，长度上端 \(d_m=o(X)\)，有
\[
    \liminf_m\Pr_0\{U\notin\mathcal D(Y_k)\}\ge p_\circ .
\]
事实上对固定前 \(r\) 组，将组内各行换成 \(\sigma_{m,b}\) 的总费用 \(o(1)\)，然后命中概率至多 \(r d_m\max_i\pi_i\)。故有一份正质量须在数量与热秩同阶的号之间保留歧义。

用 [W14](../physical-visible145/README.md) 的 \(\Theta\) 及 [V25](../physical-visible144/README.md) 的 \(\Theta_*\)，得
\[
 \begin{aligned}
  F_k&\le (1-p_\circ)\log\Theta+o(L),\\
  N_{\rm tree}^{-1}\sum_{i=1}^4 I(\mathbf M_i:\mathbf E_i\mid\mathbf W_i^+)
     &\ge\log(X/\Theta_*)+\eta\log\Theta_*-o(L).
 \end{aligned}                                                      \tag{PO19}
\]
第一行沿提取先扣固定 \(r\) 项，再送 \(r\to\infty\)。第二行在 [RS1](../physical-residue143/README.md) 的 \(K\le k<2K\) 上除比例 \(o(1)\) 的尺度外成立，\(\eta>0\) 可统一取比最大原子下极限小的常数。若统一性失败就逐层选最坏 \(k\)，再用 PO16。故在 PO2 下，四室真联合费用每叶至少为 \((\eta-o(1))L\)。反过来，在本稿所用的普通小首根列上，若 \(\max_b p_{m,b}\to0\)，特别若 \(F_k=L-o(L)\)，则
\[
                 \sqrt h\left(p+\frac{q^3}{\log h}\right)\to\infty .
\]
因此 [AG1](../physical-angle138/README.md) 与 [PE86 第一项](../physical-pressure137/README.md) 合用时，最大原子趋零的分支被排除。PO2 本身还允许 \(qH\) 无界。

### 5.5　把小盒边长提高到热秩的负幂

上面 \(Y_k\) 的边长随 \(X^\alpha\) 指数下降。PO16 的方法可作用到大得多的盒。任取
\[
       \gamma>0,\qquad
       0<\zeta<\min\{1,\,2\gamma\}.
\]
让 \(\mathcal Y_m\) 为边长至多 \(h^{-\gamma}\) 的指定四维盒。对任意一根 CU1 轴号，存在一个确定分组 \(G\) 满足
\[
 \boxed{\quad
 \begin{gathered}
    \liminf_m\max_b\Pr_0(G=b)>0,\\
    \max_{g(i)=g(j)}
      \operatorname{TV}\!\left(\mathcal L_0(\mathcal Y_m\mid U=i),
                                \mathcal L_0(\mathcal Y_m\mid U=j)\right)
                               \le C h^{-\zeta}.
 \end{gathered}
 \quad}                                                          \tag{PO19a}
\]
在这个分组的任一共同提取上，PO16、PO18 及短名单下端保持，且
\(I(U:\mathcal Y_m)\le (1-p_\circ)\log X+o(\log X)\)。
当 \(\gamma>1/2\)，直径还可取 \(H_0/h\)，放大 \(H_0\) 的固定幂次即可。以下核对 W 的小盒门槛。

**第一步　用稍大的盒选行。** 记 \(\rho_i=\mathcal L_0(\mathcal Y_m\mid U=i)\)。选
\[
       0<\beta<\gamma-\zeta/2,\qquad
       \zeta<\zeta'<\min(1,\,2(\gamma-\beta)).
\]
取 \(c_0 2^{-j}\asymp h^{-\beta}\) 的 CU 根盒作读数盒。用 CU6–9、12 的证明，只缩短树深，使叶子恰能装下 \(\mathcal Y_m\)。有一个从读数盒选行的估计 \(\widehat\rho\in\{\rho_i\}\)，满足
\[
                    E_0\,\operatorname{TV}(\widehat\rho,\rho_U)
                                 \le C h^{-\zeta'} .
\]
具体地，字典用每对行的一只 TV 事件，大小 \(\le h^3\)。用 CU6 的固定偶数 \(p_0\)、固定二幂 \(b_0\)、\(M=b_0^4,\ B_0=2b_0\)，深度
\(D=\lfloor(\gamma-\beta)\log h/\log B_0\rfloor-O(1)\)。
其二阶部分至多 \(C h^{3/p_0}(\sqrt{p_0/M})^D\)。先取 \(p_0\) 足够大，再取 \(b_0\) 足够大，指数严格小于 \(-\zeta'\)。剩余部分与换层费用为 \(O(H_0/h)\)，因为 \(D,j=O(\log h)\)。CU9 的条件 Jensen 及选行时的两次三角不等式即得所称。若 \(\gamma>1/2\)，可使 \(0<\beta<\gamma-1/2\)，直接用 CU8–12 的全深度误差 \(O(H_0/h)\)。

**第二步　把估计变成可读的确定分组。** 在至多 \(X+O(1)\) 行的 TV 距离上，按均匀随机排列依次取中心，每行归入首个距它不超过 \(R\) 的中心。所有中心都参加，已分配的中心不跳过。半径 \(R\) 共用，均匀取自 \([d,2d]\)，与排列独立。组内直径至多 \(4d\)。对任意两行 \(x,y\)，令 \(r=\operatorname{TV}(x,y)\)。按到两点的较小距离给中心排序。第 \(j\) 个中心若把两点分开，其半径必须落在该中心到两点的距离之间，区间长至多 \(r\)，且排列中它须先于前 \(j-1\) 个中心。故分组不同的概率至多 \(C(1+\log h)r/d\)。重复的行当不同号列出，距离零的行不会分开。

取 \(d=h^{-\zeta}\)，应用于 \(\rho_U,\widehat\rho\) 后固定一个排列与半径，令 \(G=g(U)\)、\(\widehat G=g(\widehat\rho)\)（同律行同组）。则 \(P_0(\widehat G\ne G)=o(1)\)。全深度情形可取 \(d=(1+\log h)^3 H_0/h\)。真实条件律在同组内的直径给 \(I(U:\mathcal Y_m\mid G)=o(1)\)，由有限号条件熵连续性即得。

**第三步　树上成对交换，消去 CU1 的多对数费用。** 这里只用 W1–11 的 \(j=0\)。以充分小的固定立方作根，按 CU3 的几何递分。另取足够大的固定二幂 \(b_1\)，置 \(B_1=2b_1,\ M_1=b_1^4\)。取深度 \(J=\lfloor\beta\log h/\log B_1\rfloor-O(1)\)，使每一叶子都能放进刚才的读数盒。叶上读 \(e_{\widehat G}\)，每一父节点取 \(M_1\) 份子均值的均值。对还有 \(j\) 次分裂的两个同型节点，按一根轴相隔 4 放置，写 \(Z_j,Z_j'\) 为两均值。令
\[
          T_j=E_0\|Z_j-Z_j'\|^{2q},\qquad q\ge1\ \text{固定奇数}.
\]

两节点的 \(M_1\) 对对应子盒，可任意选择其中若干对交换两份**整盒记录**，联合律 TV 费用至多 \(C_{b_1}(1+J-j)/h\)。这是 [CU3](../physical-cuts130/README.md) 在最后作 L16 混合**之前**的几何结论，细核如下。

* 取 \(s_*=1/8\)，根边长 \(c_1=s_*2^{-d_0}\)，\(d_0\) 充分大使 \(2^{-d_0}<1/(64 b_1^4)\)，并给镜反布局留足余量。设两节点边长为 \(s_* 2^{-d'}\)，\(d'=d_0+(J-j)\log_2 B_1\)。按 CU2 整对退至 \(m-d'\) 层，保持两节点的实际大小和内部位置，中心仍隔当层周期的四分之一。按 CU3 的 \(d'\) 次改周期，把每个节点中的中心间隔逐次加倍，子盒本身不加倍。每次沿各轴在各分层之间逐个加空隙，保存其余全部子盒的 CP5 费用为 \(O_{b_1}(1/h)\)，因为当前单位下相邻分层的间距至少 \(s_*/b_1\)。
* 回到 \(m\) 层后，子盒宽至多 \(s_*2^{-d_0}/(2b_1)\)。另三轴的分层按 CU3 的位移 \(s_*q'/(4b_1^4)\)，\(0\le q'<b_1^3\)，错开第一坐标，使 \(2M_1\) 个子盒沿第一轴彼此有固定正间隔。所有移动按完整分层作，每次有一根轴让该层与其余层都有固定空弧。特别在根部也用满 \(d_0\) 次伸缩。沿第一轴分开以后，把各子盒沿第二轴移到 \(2M_1\) 个不同且固定分开的临时位置。再以第二轴分隔，逐盒排到任意指定的第一轴位置，最后还原其它坐标。这仅用 CP2–3 后的切向平移，步数只依赖 \(b_1\)。把如此重排的坐标与原来的坐标各自按共同的几何映射比较，得到所述费用。无需对真实记录作条件独立的替换。

取各对独立的公平换位，在原联合律上的期望因此至多改变 \(C_{b_1,q}(1+J-j)/h\)。固定全部读数后，差均值成为 \(M_1^{-1}\sum_i\varepsilon_i x_i\)，\(x_i\) 是一对子盒的差，\(\varepsilon_i\) 是独立公平符号。在实 Hilbert 空间中展开 \(q\) 个内积，只有指标成偶次才贡献，取各内积的范数上端后按配对数计，得
\[
 E_\varepsilon\left\|M_1^{-1}\sum_i\varepsilon_i x_i\right\|^{2q}
   \le \frac{(2q-1)!!}{M_1^{2q}}\bigg(\sum_i\|x_i\|^2\bigg)^q
   \le \frac{(2q-1)!!}{M_1^q}\,\frac1{M_1}\sum_i\|x_i\|^{2q}.
\]
每对子盒本来的真实联合律就是上一级递推所用的两份，因相对位移仍是 4。故
\[
   T_j\le a T_{j-1}+C_{b_1,q}(1+J-j)/h,\qquad
   a=(2q-1)!!/M_1^q,\qquad T_0\le 2^{2q}.                        \tag{PO19b}
\]
先取 \(4q\beta>1\) 的奇数，再取 \(b_1\) 充分大使 \(-\beta\log a/\log B_1>1\)，则 \(a^J=O(1/h)\)，且 \(\sum_{d\ge0}a^d(1+d)<\infty\)。所以 \(T_J\le C/h\)。这里用的是**真双盒**的高阶矩。若先用 L16 或 CU5 套上公共号，最靠近根的费用仍会含 \(H_0\)。

**第四步　奇数次张量保留反射符号。** 对任何两处根平均 \(A,A'\)，都可由原圆上 \(E_0\|A-A'\|^{2q}\le C/h\) 比较。两盒宏观分离时，沿分隔轴及另一根空轴作 CP2–3 的若干次切向移动，化成刚才的参考位置。一般取一只沿第一轴与两盒均有固定间隔的第三盒中转。若根读法整体镜反，平移比较也成立。令 \(V_p=A_p-A_p^\rho\)，上标 \(\rho\) 表某一轴的坐标反射。按 W2 在半圆内部放置，取 \(V_p^{\otimes q}\) 作反射正性测试，得
\[
                  E_0\langle V_p,V_{-p}\rangle^q\le0 .
\]
这里负号来自 \(q\) 是奇数。对向量 \(v,w\) 在 \(\|v-w\|\le\|v\|/2\) 时有 \(\langle v,w\rangle\ge\|v\|^2/2\)。在补集上 \(\|v\|\le2\|v-w\|,\ \|w\|\le3\|v-w\|\)。故
\[
              E_0\|V_p\|^{2q}\le C_q E_0\|V_p-V_{-p}\|^{2q}
                      \le C_q'/h.                                \tag{PO19c}
\]
任意有限次镜反和固定紧形状的传递由三角不等式与 CP5 得到，后者只对有界的 \(2q\) 阶差取一次积分。按 \(3/4\) 投票门槛，异号时向量距离大于 \(1/2\)，所以 W2 仍为 \(O(1)\) 的**未归一**上端。由 \(\widehat G\) 的平均错率及 CU1 有 \(E_0\|A-e_G\|^2=o(1)\)，W3 的频率余项为 \(o(h)\)。根盒可选在 W 的所有余量内，W4–11 的核、网格和删字证明逐式适用。由 §5.2 即得 PO16 和 PO19a。这里没有对这批较大支撑声称 V23 的单片逼近或整段层移。

PO19a 的量词是**同一球内有正比例的全部真号**，比仅有许多互不重叠的小组更强。对 \(\gamma>1/2\) 的结论，任意更小盒按边缘都保持 \(H_0/h\) 直径。因此在 §6 可只选一只边长为 \(h^{-\gamma}\) 的母盒，同时覆盖原先 \(Y_k\) 的读数。

### 5.6　同一个近号组可覆盖所有固定负幂的小盒

还有一个强于任取固定 \(\gamma>0\) 的量词。沿 PO2 的原列，可以选一列边长 \(w_m\)，以及**同一列**分组和正数 \(\eta\)，满足
\[
 \boxed{\begin{gathered}
      \sqrt{\log h}\le\log(1/w_m)=o(\log h),\qquad
      \max_b\Pr_0(G=b)\ge\eta>0,\\
      \max_{g(i)=g(j)}
        \operatorname{TV}(\rho_i,\rho_j)
                  =O_N((1+\log h)^{-N})\quad\text{对每个固定 }N>0.
 \end{gathered}}                                                   \tag{PO19d}
\]
此处 \(\rho_i\) 保留边长 \(w_m\) 的全部原边。故给定任一 \(\gamma>0\)，最终 \(h^{-\gamma}\) 盒都能放入这只母盒，按边缘仍是同一组。速率 \(h^{-\zeta}\) 在 §5.5 另行取得。PO19d 不能只从 §5.5 让 \(\gamma\) 对角趋零，因为最大原子的下端可能随 \(\gamma\) 缩小。

**先决定读数盒可占多大。** 仍用 §5.5 第三步的成对交换。把根往下的深度记 \(d=0,1,\ldots\)，每一深度用二幂 \(b_d\)，分 \(M_d=b_d^4\) 个子，以 \(B_d=2b_d\) 缩小。取 CU3 的 \(s_*=1/8\)。父盒边长写为 \(s_*2^{-j_d}\)，
\(j_d=j_{\rm root}+\sum_{i<d}\log_2 B_i\)，\(j_{\rm root}\) 可依每个固定布局取任意充分大的固定整数。对给定 \(b\) 令 \(d_0(b)\) 使 \(2^{-d_0(b)}<1/(64 b^4)\)。当 \(j_d\ge d_0(b)\) 时，先退 \(j_d\) 层至父盒宽 \(s_*\)，再按 CU3 变形。因此忽略 L16 的真实成对交换费用至多
\(C_b(1+j_d)/h\)，\(C_b\) 只依固定 \(b\) 和原历史。按固定前缀限序，可对每一固定 \(b\) 保证所有 \(j_d\le\log h\) 一致，所用层数 \(O(\log h)\)，各层热秩比趋一，CP2、5 的余量在所在层只依赖 \(b\)。

先选极慢增长、不减且趋于无穷的二幂列 \(\bar b_d\ge2\)，使
\[
  d_0(\bar b_d)\le j_{\rm root}+d,\qquad
  \max_{2\le b\le\bar b_d} C_b\le C\,2^d .
\]
这里最大值仅在二幂中取，\(j_{\rm root}\) 可先设共同的最小值，增大它不改变列。再令 \(b_d=\min(\bar b_d,b^{\max}_m)\)。上限 \(b^{\max}_m\to\infty\) 是慢二幂，至多 \(\log h\)，保证原列上使用的固定分支常数都已生效。所有分支都是事先依层选定。取最小 \(D\) 使
\[
                       \sum_{d<D}\sqrt{M_d}\ge2\log h.
\]
于是 \(D\to\infty,\ j_D=o(\log h)\)。确实除最后一步外总和小于 \(2\log h\)，而在去掉任意长的固定前段后 \(\log_2 B_d/\sqrt{M_d}\) 可统一压到任意小，最后一步至多 \(O(\log\log h)\)。此外 \(j_d\le C_{j_{\rm root}}(1+d)^2\)。

**只估固定门槛的尾概率。** 令 \(P_d(a)\) 是深度 \(d\) 两份真实节点平均相距大于固定 \(0<a<2\) 的概率。叶上仍为任意单位球实向量。对确定子差 \(x_i\)，若所有 \(\|x_i\|\le a\)，签名平均的模不可能大于 \(a\)。一般由上段配对数估计且 \(\|x_i\|\le2\)，其尾至多 \((8q/(a^2M_d))^q\)。取 \(q=\lfloor a^2 M_d/16\rfloor\) 于它足够大时，得 \(C e^{-c a^2M_d}\)。由真实交换费及一次并集，
\[
 \begin{aligned}
      P_d(a)&\le C M_d e^{-c a^2 M_d}P_{d+1}(a)
                 +C'2^d(1+d)^2/h .
 \end{aligned}                                                      \tag{PO19e}
\]
对固定 \(a\)，除依 \(a\) 的有限个初始深度外，前一系数可上取为 \(e^{-\sqrt{M_d}}\le1/4\)。那些初始系数有共同有限上端。故终端费用 \(O_a(h^{-2})\)，其余费用按 \(\sum4^{-d}2^d(1+d)^2\) 求和，得到 \(P_0(a)\le C_a/h\)。这里 \(P_0(a)\) 仅表示根的尾概率。

任意两处平移照前用第三处中转。要保留 W2 的镜反比较，改用奇函数
\(F_a(v)=v\mathbf1_{\{\|v\|>a/2\}}\) 作反射测试。则
\(E\langle F_a(V_p),F_a(V_{-p})\rangle\le0\)。
在 \(\|V_p\|>a,\ \|V_p-V_{-p}\|\le a/4\) 时内积至少为 \(3a^2/4\)，在差不超过 \(a/4\) 的其余处非负，负部始终至多 4。故镜反差超过 \(a\) 的概率仍为 \(O_a(1/h)\)。对每个固定形状所需的有限次平移，先把门槛除以步数再用并集，CP5 一次只比较有界事件。这证明 W2 所需的全部固定门槛上端。可取共同读数盒边长
\[
                 l_m=2^{-\sum_{d<D}\log_2 B_d}\,e^{-\sqrt{\log h}},
\]
它最终装入任意固定 \(j_{\rm root}\) 对应的叶子，且 \(\log(1/l_m)=o(\log h)\)。

**再从读数盒中估计母盒条件律。** 为免假定 CU 常数随分支增长的速率，先对每个固定偶数 \(p_0\ge32\) 取足够大的固定二幂 \(b\) 使
\[
            (2b)^{-1}\ge\sqrt{p_0/b^4}.
\]
在 \(l_m\) 中放一只边长介于 \(l_m/4\) 与 \(l_m/2\) 的 CU 根盒，使用该 \(b\)，深度
\[
          D'=\left\lceil \frac{16\log h}{p_0\log(2b)}\right\rceil,\qquad
          w_m=\tfrac18 l_m(2b)^{-D'} .
\]
容纳 CU10、12 的全部字典，至多 \(h^{12}\) 项，CU6 的二阶部分 \(\le 2h^{-4/p_0}\)，换层和坏部为 \(O_{p_0}(H_0/h)\)。根盒的移层数 \(o(\log h)\)，树深 \(O_{p_0}(\log h)\)，都在 CU 所需范围。CU9、12 的选行费用因此对各固定 \(p_0\) 最终 \(\le h^{-3/p_0}\)。现在按原限序让 \(p_0\to\infty\) 充分慢，保持上述费用、\(p_0\le\sqrt{\log h}\) 及 \(\log(2b)=o(\log h)\)。由 §5.5 第二步取 \(d=h^{-1/p_0}\)，预测的分组错率至多 \(C(1+\log h) h^{-2/p_0}=o(1)\)，直径至多 \(4h^{-1/p_0}\)。这给 PO19d 第一行的长度以及第二行。该读法正可放入刚选好的每个叶子，PO19e 给 W2，预测错率给 W3。再用 W4–11 和 PO16，对**这一条移动列**仍有 \(\liminf\max_b p_{m,b}>0\)，故 \(\eta\) 在此列上固定。这一步没有在 W11 的反例选列之后才改变读数的尺度。

### 5.7　同一份分组、全部固定幂次以及四个法向

PO19d 还能同时保留 §5.5 各幂次的分辨精度。令 \(U=U_0\) 为第一轴号，\(S=(U_0,U_1,U_2,U_3)\) 为 CU1 的四轴真号，\(\rho_{a,i}\) 是母盒给 \(U_a=i\) 的真实条件律。四轴共用同一只母盒，取每轴坐标从相应窄带末端起。记 \(\rho^{(v)}\) 表示只看母盒中一只预定同角边长 \(v\) 的子盒。可找同一批真四元组 \(\Omega_m\)，\(P_0(S\in\Omega_m)\ge\eta>0\)，以及母盒上的同一份概率律 \(\sigma_m\)，使对各轴投影集合 \(I_a=\{s_a:s\in\Omega_m\}\) 有
\[
 \boxed{\begin{aligned}
    &\# I_a\ge(\eta-o(1))h,\qquad
    \sup_a\sup_{i\in I_a}\operatorname{TV}(\rho_{a,i},\sigma_m)
                         =O_N((1+\log h)^{-N})\quad(N>0),\\
    &\sup_a\sup_{i\in I_a}\operatorname{TV}(\rho_{a,i}^{(h^{-\gamma})},
                   \sigma_m^{(h^{-\gamma})})
       \le
       \begin{cases}
          O_{\gamma,\zeta}(h^{-\zeta}), &0<\zeta<\min(1,2\gamma),\\
          C_\gamma(1+\log h)^{C_\gamma}/h, &\gamma>1/2 .
       \end{cases}
 \end{aligned}}                                                     \tag{PO19f}
\]
上确界同时取四个 \(a\) 及各自的 \(i\in I_a\)。没有要求四个投影集合可通过确定的轴间换号互相恢复。

给出同一性的细节。对可数个正有理数对 \(\gamma,\zeta\) 满足 \(\zeta<\min(1,2\gamma)\)，另对所有有理数 \(\gamma>1/2\) 要求全深度精度。每个目标都可从上节的**同一只 \(l_m\) 读数盒**估计。对固定目标，根盒的对数移层数只有 \(o(\log h)\)，故 §5.5 第一步可取深度 \(\gamma\log h/\log B_0-o(\log h)\)，先把字典上端改为 \(h^{12}\) 再选固定 \(p_0,b_0\)，严格指数余量仍在。按第二步得到 \(U_0\) 的一个分组及局部预测。对每个目标，CU10 与同一个 CU9 证明还给
\[
 E_0\,\operatorname{TV}(
      \mathcal L_0(\mathcal Y^{(v)}\mid S),\rho_{a,U_a}^{(v)})
          \le C h^{-\zeta'}
\]
于某 \(\zeta'>\zeta\)。全深度目标为多对数除以 \(h\)，母盒为 \(h^{-3/p_0}\)。这是对每一组真实四元组各选一个 TV 事件后，用 CU1 平移整组和 CU9 最大值上端得到。实际号与盒的相对位置照 CU9 固定。

现在把母盒和前若干目标的分组号取成一个元组 \(G=g(U_0)\)，预测也取元组，未出现的元组可统一改为某个已出现字母。真实元组数至多 \(X+O(1)\)。在每个目标上再由 Markov 删去上式 TV 超过 \(h^{-\zeta}\) 的四元组。全深度上端多乘 \(1+\log h\)，母盒门槛取 \(h^{-1/p_0}\)。各处删去的概率均为 \(o(1)\)。使所取目标数按层趋于无穷充分慢，令总删去概率和总预测错率仍为 \(o(1)\)。**先作上述固定选择，最后才用 PO19e 以及 W10。** 于是元组最大组质量有统一正下端。取最大组中未删的全部四元组为 \(\Omega_m\)，以其中任意一份第一轴号的真实母盒条件律为 \(\sigma_m\)。先经 \(\mathcal L_0(\mathcal Y^{(v)}\mid S)\) 换到同一四元组的第一轴号，再用第一轴分组直径，得 PO19f，计数用 CU1 的一致先验。任意实 \(\gamma,\zeta\) 先取严格略小的有理 \(\gamma'\) 和略大的有理 \(\zeta'\) 保持所列严格不等式，再按边缘取回。这里得到的尺寸可以依史缓慢变化，并无统一的对数盒宽。

### 5.8　允许压强超过 PO2 的定量不等式

本节**撤掉 PO2**，保留 §1 的普通小首根列。先写 §5.1 的 \(F_k\) 版本。对任意固定 \(0<\delta<1\)，有
\[
 \boxed{\quad
 \liminf_m\ \frac{L-F_k+X^{-\delta}}{L}\,
     \max\left\{1,\ Xp^2,\ \frac{Xq^6}{L^2}\right\}>0.
 \quad}                                                          \tag{PO19g}
\]
例如，若 \(F_k\ge L-O(1)\)，则
\[
 \boxed{\quad
   \liminf_m\max\left\{\sqrt{X/L}\,p,\quad
                        X^{1/6}q/\sqrt L\right\}>0 .
 \quad}                                                          \tag{PO19h}
\]
若 \(F_k=L-o(1)\)，PO19h 的左端为 \(+\infty\)。第一项只取三向无限压强，第二项只取两向无限压强，不涉及固定三边的首指数上端。以下给出证明。它不把缩小后的热秩错误地当成真实总数。

**第一步　缩小移动立方，仍扣除原来的 \(h\)。** 取任意实数列 \(n_*\) 满足
\[
  1\ll n_*\le h,\quad n_*\to\infty,\qquad
  \sqrt{n_*}\,p=O(1),\quad \sqrt{n_*}\,q^3=O(\log n_*).
\]
记 \(H_*=n_*^{1/6}\)，\(B_*\) 为不超过 \(H_*\) 的最大二进数，\(R_{*,j}=2^jB_*\)。以下式子中原迹基准始终是 \(h\)。取共同 \(G_{\rm tr}\) 后，PO5 的两个端点及 \(|U(R)-h|\le C R^6\) 仍成立，将移动端改为 \(R_{*,J}\)，增长上端只要求 \(R\le c_* H_*\) 于某个固定 \(c_*>0\)。逐段核对 [P9–19](../physical-pressure115/README.md) 如下。

* \(qB_*=O(1)\) 时，直接取 \(c_*\) 足够小使 \(pR^3+qR\le1\)。P10–11 和几何求和即足够，不能从 \(Z=O(h)\) 推出 \(Z-h=O(n_*)\)。
* \(Q=qB_*\to\infty\) 时，在 P13–18 中把基准长边换成 \(B_*\)，倍率 \(\sqrt{n_*}/B_*^3\in[1,8]\)。P14 的最小立方六次幂 \(\gtrsim n_*/Q^6\)，多项式费用 \(n_*^{3/8+o(1)}\)，令 P13 中的常数充分小后额外指数费用 \(\le n_*^{1/16+o(1)}\)。P15 是二阶差恒等式，归一系数变为 \(1/n_*\)，常数 \(h\) 完全抵消。P16、17 的首指数上端只用刚列出的两项，\(qB_*=Q\) 和 \(b=o(1)\)。P18 的有限步比较及 \(O(1+\log Q)\) 档求和不使用归一后的总质量。两端仍接 P11 与 \(C(t')=O((t')^{-6})\)。由此有移动端的 PO5，邻档曲率上端有界。P19 从固定形状 \(U-h=O(1)\) 起作同一递推即可。
* PO7–12 的移动长度照改。PO8 中的 \(T\) 取在 \([B_*,8B_*)\)，使最高档 \(J\) 充分负，则其三个比较立方全在 \(c_*H_*\) 以内。PO10 只需有限个固定倍数，也可减小 \(c_*\)。所以 PO11 仍为 \(|U_f(R)-hE_0f|\le C R^6\)，PO12 的终点可取 \(R_{*,J}\)。这里不使用 PO6 或 PO13 的概率归一。

**第二步　把二阶差迫出的质量送回固定盒。** 取 §5.2 的同一 W10 事件 \(E\)，令 \(B'=E^c\)。有
\[
                   \liminf_m \frac{h\,P_0(B')}{n_*}>0.             \tag{PO19i}
\]
反设比值沿子列趋零。固定大二进起点，仍有
\(\limsup_m|D_{\mathbf1_E}(2R_*)|\le C R_*^{-7/2}\)。由刚核过的 PO12 和普通 PO5，
\[
 \lim_{J\to-\infty}\limsup_m
     |D_{\mathbf1_{B'}}(R_{*,J})-C(t)|=0 .
\]
以下写 \(R=R_{*,J}/2\)，固定 \(J\) 充分负，使该二阶差在晚层至少为 \(C(t)/2\)，同时 \(64R\) 以下所用的立方有 PO11。令 \(K=K_{\mathbf1_{B'}},\ \kappa_i=\langle\psi_i,K\psi_i\rangle\)，取 \((t,R,R)\) 截面，插入带宽 \(d=1\)。对 \(2d<u\le R\)，有
\[
 \begin{aligned}
   \sum_i\kappa_i^2 e^{(u-2d)\lambda_i}
     &\le \|W_a K W_a\|_{\rm HS}^2
      \le \langle W_a K W_a,W_{2a+d}\rangle_{\rm HS}
      =H_{\mathbf1_{B'}}(u,R,R;t),\qquad a=(u-2d)/4 .
 \end{aligned}                                                      \tag{PO19j}
\]
这里用 \(0\le W_a K W_a\le W_{2a+d}\) 逐点，不要求 \(K\succeq0\)。\(u\) 可取任意固定八进分数倍的 \(R\)，原格预留相应分母。另有
\[
      \sum_i e^{-u\lambda_i}d_2(R\lambda_i)^2\le C R^6 .
\]
确实在 \(z\le0\) 上有 \(e^{-(u/R)z}d_2(z)^2\le C d_2(z/8)\)，在 \(z\ge0\) 上有 \(e^{-(u/R)z}d_2(z)^2\le C d_2(8z)\)。在零点用二阶展开，在无穷两端直接比较指数，常数对 \(0\le u/R\le1\) 一致。两份普通和用 PO7 与 PO5，\(8z\) 一份的最大时长虽为 \(512R\)，改轴后最大立方边长为 \(8R\)。

在 PO10 第一式取 \(c=1,\ f=\mathbf1_{B'}\)。由 Cauchy 和 PO19j，
\[
  c_t R^6\le\left|\sum_i\kappa_i e^{-d\lambda_i}d_2(R\lambda_i)\right|
     \le C R^3 H_{\mathbf1_{B'}}(u,R,R;t)^{1/2}.
\]
取 \(u=8^{-l} R\)，先固定任意整数 \(l\ge1\)。由 PO7 及 PO11，
\[
       H_{\mathbf1_{B'}}(u,R,R;t)
          \le h P_0(B')+C\,2^{-6l}R^6+O_l(R^{5/2}).
\]
固定 \(J\) 后 \(R^6\asymp_J n_*\)。先取层极限，第一项按反设消失，最后令 \(l\to\infty\) 矛盾。此处最关键的是 PO19j 在更短的时间对**补事件**取平方，避免在计数时多付 \(h/n_*\)。

**第三步　所需的原号数。** 对任意固定 \(\gamma>1/2\)，取 \(\mathcal Y\) 边长至多 \(h^{-\gamma}\)。有一个只依赖固定参数的多对数 \(J_0=C(1+\log h)^C\)，使第一步的每个 \(n_*\) 若另有 \(n_*/J_0\to\infty\)，则存在一只真号集 \(I\) 满足
\[
 \boxed{\quad
      \# I\gtrsim n_*,\qquad
      \max_{i,j\in I}\operatorname{TV}(\rho_i,\rho_j)
                        \le C J_0/n_*=o(1).
 \quad}                                                          \tag{PO19k}
\]
这里 \(\rho_i=\mathcal L_0(\mathcal Y\mid U=i)\)。取 §5.5 第一步的 \(0<\beta<\gamma-1/2\)，则读数盒的选行费用至多 \(H_0/h\)。令 \(J_0\ge(1+\log h)^3 H_0\)，按该节第二步用半径参数 \(d=J_0/n_*\)。得到分组直径至多 \(4d\)，误报概率
\[
                O((1+\log h)H_0/(h d))=o(n_*/h).
\]
用 §5.5 第三、四步的固定高阶矩树。每处未镜反的均值对 \(e_G\) 的平方误差仍为 \(o(n_*/h)\)，由每个叶子的预测误差和 CU1 直接平均。反射、比较两处均值时只需距离超过 \(1/8\) 的**尾概率**，其 \(O(1/h)\) 上端来自 PO19b–c。故在 \(P_0\) 上，任一固定 W 布局的共同字母错报或弃权为 \(o(n_*/h)\)，没有把高阶矩开方后当作这个误差。

若最大组的质量是 \(o(n_*/h)\)，取 \(r_m\to\infty\) 充分慢，使最大 \(2r_m\) 个字母总质量仍为 \(o(n_*/h)\)。由 W10 删至多 \(r_m\) 个，其余事件的补 \(B'\) 在 \(P_0\) 上满足 \(hP_0(B')=o(n_*)\)，违反 PO19i。沿反例子列同理，得到最大组质量 \(\gtrsim n_*/h\)。CU1 的一致先验即给 PO19k。

同层四轴也可保留实际的同场关系。取一份组内第一轴条件律为 \(\sigma\)。由 CU10，
\[
  P_0\{\max_a\operatorname{TV}(\mathcal L_0(\mathcal Y\mid S),\rho_{a,U_a})
                     >J_0/n_*\}\le C H_0 n_*/(hJ_0)=o(n_*/h).
\]
在第一轴号属于该组的真实四元组中删去此例外，余下四元组总质量仍 \(\gtrsim n_*/h\)。各轴的投影号数仍 \(\gtrsim n_*\)，全部条件律到 \(\sigma\) 的 TV 都在 \(C J_0/n_*\) 以内。这里用的是 \(S\) 的真实条件律。

**第四步　条件熵不必按全部号的总误差扣减。** 设有限输入的观测行两两 TV 距离至多 \(d\le1\)。把输入编码为二元字串，逐位在给定前缀下，当前位的两种条件观测律是原行的混合，两者 TV 仍至多 \(d\)。从中拆出质量 \(1-d\) 的共同部分，把是否使用共同部分的独立选择也告知观察者。在共同部分上当前位保留全部条件熵。因此逐位相加，观测后保留的输入条件熵至少为原熵的 \(1-d\) 倍。这里每一步只为估计该位的条件熵另加一位辅助信息。

在普通律中先告知 \(U\in I\) 与否，只保留 \(I\) 的贡献。由 PO19k，
\[
 \begin{aligned}
 H(U\mid\mathcal Y)
 &\ge\Pr(U\in I)(1-o(1))H(U\mid U\in I)\\
 &\gtrsim(n_*/h)\log n_* .
 \end{aligned}                                                      \tag{PO19l}
\]
末步用 CU1 的一致先验。在 \(Y_k\) 上也成立。

**第五步　去掉多对数和盒宽的额外条件。** 对第一步的任意 \(n=n_*\to\infty\)，现在只要求 \(\mathcal Y\) 的边长不超过 \(n^{-\gamma}\)，\(\gamma>0\) 任意固定。令
\[
        v_i(Y)=P_0(U=i\mid\mathcal Y=Y),\qquad
        e=1-E_0\max_i v_i(\mathcal Y).
\]
这里 \(v_i\) 是后验概率，§6 的正交列另用同一字母。存在 \(\xi=\xi(\gamma)>0\) 使
\[
 \boxed{\quad
 P_0\{v_U(\mathcal Y)\le 2n^{-\xi}\}+n^{-\xi}e
                           \gtrsim n/h .
 \quad}                                                          \tag{PO19l'}
\]
因此最优单猜错率 \(e\gtrsim n/h\)，且
\[
 E_0\min\{-\log v_U(\mathcal Y),\log n\}\gtrsim(n/h)\log n .
\]
确实 \(E_0(1-v_U)=E_0(1-\sum v_i^2)\) 在 \(e,2e\) 之间。它控制左式第一项的概率，且截断后的对数同时下控 \(1-v_U\) 和低后验事件上 \(\xi\log n-\log 2\) 的损失。这里取 \(0<\xi<1\)。

下面用两棵树证 PO19l′，不再调用 CU9 的多对数误差。取 \(\beta=\gamma/2\)，固定正整数 \(q_1\) 使 \(3q_1(\gamma-\beta)>1\)，再取 \(0<\xi<1/(6q_1)\)。反设 PO19l′ 失败，沿一列有
\[
     P_0\{v_U\le 2/r\}=o(n/h),\qquad
     e=o(n^{1+\xi}/h),\qquad r=n^\xi .
\]

**第一棵树只在同一时刻做空间平均。** [L15](../physical-long120/README.md) 的轴号对三根切向轴的平移严格不变。把 \(v(\mathcal Y)\) 平移到同一时刻的任意空间位置，仍与同一 \(e_U\) 有
\[
           E_0\|v-e_U\|^2=E_0(1-v_U)\le2e .
\]
把两只读数盒先沿一根切向轴隔 4，再沿时间轴单独移第二只 4，最后沿切向对齐。两次移动分别用切向轴和时间轴作分隔，CP2–3 的费用各为 \(O(1/h)\)。故对两只仅沿时间相隔 4 的单份读数，\(E_0\|v-v'\|^{2q_1}\le C_{q_1}(e+1/h)\)，其中只在未移动前用了相同的 \(U\)。

选固定充分大的二幂 \(b\)。根宽 \(c_0 2^{-k_0}\asymp n^{-\beta}\)，\(k_0=\lceil\beta\log_2 n\rceil\)，\(c_0\) 如 §5.5 第三步。取深度
\[
              D_1=\lfloor(\gamma-\beta)\log n/\log(2b)\rfloor-O(1)
\]
使末端装得下 \(\mathcal Y\)。每处只取三空间方向的 \(M=b^3\) 个子盒，时间中心不动，子盒四向宽仍按 \(2b\) 缩小。成对交换证明完全保留。也可先在四维方案中每层只保留一排共同的时间层，然后把整棵树平移以使叶时间符合原定位置。令 \(A,A'\) 是时间相隔 4 的两棵树的后验向量均值。对这两棵树用 PO19b，深度从根起算为 \(d\) 的交换费用为 \(O_{b,q_1}((1+k_0+d)/h)\)。令 \(a=(2q_1-1)!!/M^{q_1}\)，选 \(b\) 使 \(a^{D_1}\le C n^{-1}\)。于是
\[
       E_0\|A-A'\|^{2q_1}\le C[(1+\log n)/h+e/n]
                           \le C n^\xi/h .
\]
最后一步用了 \(e/n=o(n^\xi/h)\)。每个平均仍是概率向量，\(E_0 A_i=\pi_i\)。记 \(m(A)=\max_i A_i\)。在 \(m(A)<1/r\) 时，至少一半叶的真实 \(v_U\le2/r\)。而 \(E_0(1-A_U)\le2e\)。由严格的切向不变性，
\[
        P_0(m(A)<1/r)=o(n/h),\qquad
        P_0(m(A)<3/4)\le8e .
\]
\(A'\) 平移后两条边缘上端相同。

**由相对门槛取一枚字母。** 对共同的 \(\theta\) 均匀取在 \([1/2,3/4]\)，令 \(f_\theta(A)\) 是满足 \(A_i\ge\theta m(A)\) 的最小下标。对任何 \(\theta\)，
\[
       \max_i P_0(f_\theta(A)=i)\le 2r\max_i\pi_i+o(n/h)=o(n/h).
\]
若两份最大项均至少 \(3/4\)，各次选择只能取最大项，选得不同必有 \(\|A-A'\|\ge1/2\)。若最大项都至少 \(1/r\)，可能入选的下标合计至多 \(4r\)，而各下标的相对值 \(A_i/m(A)\) 两处相差至多 \(2r\|A-A'\|\)。故在至少一份最大项小于 \(3/4\) 的这段，用门槛平均再作 Hölder，选得不同的概率至多
\[
       C r^2(n^\xi/h)^{1/(2q_1)}e^{1-1/(2q_1)}
                    \le C n^{1+3\xi-1/(2q_1)}/h=o(n/h).
\]
加上低于 \(1/r\) 的例外及两份最大项均高时的 \(O(n^\xi/h)\)，可固定一枚 \(\theta\) 使相隔 4 时的错位率 \(o(n/h)\)。照 §5.5 第四步经第三盒和切向移动，任意两处同向报告也有此上端。没有对刚选的字母作条件独立的替换。

**第二棵树把错位降到 \(O(1/h)\)。** 叶上用 \(e_{f_\theta(A)}\)，根宽为 W 布局允许的固定常数，按四维方案分裂。深度 \(\lfloor\beta\log n/\log B_1\rfloor-O(1)\)，足以放下第一棵树。取 PO19b 中的奇数 \(q\) 和固定 \(b_1\) 使末端系数 \(O(1/n)\)。叶差的 \(2q\) 阶矩已是 \(o(n/h)\)，故两份根均值的 \(2q\) 阶差矩为 \(O(1/h)\)。PO19c 及 W2 随之成立。另一方面，相对任一固定同向叶字母，未镜反的根均值到其单位向量的平方均值是 \(o(n/h)\)，直接对叶错率取平均即可。镜反再付距离超过固定门槛的概率 \(O(1/h)\)。

所以在 \(P_0\) 上，固定 W 布局的各票以 \(1-o(n/h)\) 的概率都报该固定叶字母，且此字母的最大单项质量为 \(o(n/h)\)。慢删发散个字母后，W10 所留事件仍有补集概率 \(o(n/h)\)，与 PO19i 冲突。该步完成 PO19l′ 的证明。两棵树的起点、末端以及 \(W\) 的步长只需逐层固定在相容前缀上。原号的时间平移错率在此步没有参与计费。事实上 PO19l′、单猜及截断熵的下端适用于任一可随层选择的有限值变量 \(U\)，只需三根切向平移严格保号，且 \(\max_i\pi_i=o(n^{1-\xi}/h)\)。不要求它一定来自 CU1。

**第六步　压强下端。** 取
\[
              N_m=\min\{h,\ p^{-2},\ q^{-6}\log^2(\mathrm e+1/q)\},
\]
零压强对应项读无穷，则 \(N_m\to\infty\)，且第一步的条件成立。对 \(q\) 一项用 \(\sqrt x/\log x\) 在充分大 \(x\) 非减即可。故有
\[
 \boxed{\quad
   L-I(U:\mathcal Y)
        \ \gtrsim\ \frac{N_m\log(2+N_m)}h ,
    \qquad \operatorname{side}(\mathcal Y)\le N_m^{-\gamma},\quad\gamma>0 .
 \quad}                                                          \tag{PO19m}
\]
这里由 PO19l′ 下控 \(H(U\mid\mathcal Y)\)，再用 \(H(U)\le L+O(1/X)\)。特别 \(X(L-F_k)\to\infty\)，任何 \(F_k\ge L-O(1/X)\) 的小首根列均已排除，无需 PO2 或 \(N_m\) 的增长率下端。

为取出 PO19g，若它失败，沿反例列取
\[
 n_*=\frac{h}{\max\{1,hp^2,h q^6/(\log h)^2\}} .
\]
因为 \(H(U)\le L+O(1/X)\)，有 \(L-F_k+X^{-\delta}\gtrsim X^{-\delta}\)。所以 \(n_*\gg h^{1-\delta}/L\)，对任意固定 \(0<\delta<1\) 均有 \(n_*/J_0\to\infty,\ \log n_*\asymp\log h\)，第一步的条件也满足。由 PO19l′ 得 \((L-F_k+X^{-\delta})h\gtrsim n_* L\)，矛盾。若第一步 \(qB_*\) 介于两种情形之间，任何反例均可再提取为有界或趋于无穷。此处的 \(k\) 只需保证盒宽至多 \(h^{-\gamma}\) 于某固定 \(\gamma>0\)，完全不要求其幂次 \(\alpha\) 上端。若在 \(0<\gamma\le1/2\) 还要 PO19k 的近号组，用 §5.5 的短树，选行费用可取 \(h^{-\zeta'}\) 于任意 \(\zeta'<2\gamma\)，将 \(J_0\) 换成 \(h^{1-\zeta}\)，其中 \(0<\zeta<\zeta'<2\gamma\)，PO19k、l 仍可在 \(n_*/J_0\to\infty\) 下使用。

**第七步　固定小盒也不能以 \(O(1/h)\) 的错率逐号读出。** 任给 \(P_0\) 上一只四向边长至多 \(1/128\) 的盒及其中任意有限值读数 \(f\)。若存在一根轴，沿它平移 4 后字母改变的概率为 \(O(1/h)\)，则
\[
 \boxed{\quad
        \max_i P_0(f=i)\gtrsim N_m/h .
 \quad}                                                          \tag{PO19n}
\]
事实上，这次无需作树。按 §5.5 第四步的切向移动，任何两处沿某一轴至少相隔 2 的读数都可先保留这一分隔方向，把另一坐标的距离移成 4，再以它为分隔把其余坐标对齐。若原先分隔方向与所给方向相同，则先选辅助轴中转。对两处太近的读数，另取与二者沿同一轴都隔至少 2 的第三处。于是所有平移的异号率都是 \(O(1/h)\)。直接以 \(A=e_f\) 作 W2 的镜反测试，故所有镜反也有此上端。

取 \(t=2\)，W 的四步长都取 \(1/8\)，\(c=1/2\)，\(d_i=1/16\)。整个镜反布局单轴宽至多 \(5/16+1/128<1/2\)，最短辅助圆的边为 \(1/8\)，使两处报告和移动所需的短步有充分余量。由 CP5 传到各固定形状，W2 成立。在 \(P_0\) 上全部票与选定一票的错率为 \(O(1/h)\)。若最大字母质量沿子列为 \(o(N_m/h)\)，仍可慢删发散个字母使补集概率为 \(o(N_m/h)\)，违反 PO19i。这证明 PO19n。

特别取任一三根切向平移严格保号、\(\max_i\pi_i=o(N_m/h)\) 的 \(U\)，包括原 CU1 号。若固定盒能以 \(O(1/h)\) 的错率单猜，则把猜测沿一根切向轴移 4 后仍以同一错率猜同一 \(U\)。故异号率 \(O(1/h)\)，而最大报告质量至多 \(\max_i\pi_i+O(1/h)=o(N_m/h)\)，矛盾。于是固定盒的最优单猜错率乘 \(h\) 趋于无穷，原 CU1 号还满足 \(X[L-I(U:\mathcal Y)]\to\infty\)。这里固定的是层单位中的相对盒宽。PO19m 在任意趋零的盒宽 \(w\) 上还可用 \(n=\min(N_m,w^{-1/\gamma})\) 代替右侧的 \(N_m\)，由第五步直接得到该速率。

### 5.9　同号下给任意固定多份独立读数仍有代价

本节换用 [B11、B12、B17](../physical-bands140/README.md) 的号 \(A\)，先验 \(\pi_i^B\asymp1/h\)，无需与 CU1 号配对。在 \(16^4\) 圆上依 [V2](../physical-visible144/README.md) 的固定时间校准选一轴，令 \(\rho_i^B\) 为给定 \(A=i\) 的小盒全部原边律，盒从该轴号的起点开始，切向位置固定。令 \(1\ll n=n_*\le h\) 满足 §5.8 第一步条件，盒边不超过 \(n^{-\gamma}\)，\(\gamma>0\) 固定。

考虑抽 \(i\sim\pi^B\) 后独立给 \(s\) 份 \(\rho_i^B\) 的有限实验，\(s\ge1\) 任意固定。记下标 \(s\) 的概率为此实验上的概率。则
\[
 \boxed{\quad
       \inf_{\widehat i}
       \Pr_s\{\widehat i(Y_1,\ldots,Y_s)\ne i\}\gtrsim_{s,\gamma} n/h .
 \quad}                                                          \tag{PO19o}
\]
对任一单份猜法 \(\phi\)，置 \(e_i=\rho_i^B\{\phi(Y)\ne i\}\)。对每个固定正整数 \(r\)，有
\[
         \sum_i e_i^r\gtrsim_{r,\gamma} n .                        \tag{PO19p}
\]
取 \(s=2r-1\) 作多数表决，错误须至少有 \(r\) 份失手，故 PO19p 由 PO19o 及 \(\max_i\pi_i^B\le C/h\) 即得。即使两项压强未知，任何逐号错率有统一的 \(h\) 负幂上端的方案都不可能成立。对固定 \(r\)，这还排除只有 \(O(1)\) 个例外号、其余号 \(e_i=O(h^{-1/r})\) 的情形。

现证 PO19o。若它失败，在给定 \(s\) 的上述实验上固定一个错率 \(o(n/h)\) 的规则。取 \(0<\beta<\gamma\)，在时间相隔 4、宽为固定常数乘二进近值 \(n^{-\beta}\) 的两个根盒内，各沿时间放 \(s\) 份 \(Y\)。按 CU3 的固定二幂 \(b\ge\max(2,s)\)，从时间轴的 \(b\) 个子层中选 \(s\) 层各取一只，三个切向层号固定。以相同次序输入猜法。全部 \(2s\) 只盒的真实联合律满足
\[
  \operatorname{TV}\left(\mathcal L_0(Y_1,\ldots,Y_{2s}),
                 \sum_i\pi_i^B(\rho_i^B)^{\otimes 2s}\right)
                        \le C_{s,\beta}(1+\log n)/h=o(n/h).
\]
的确，把 CU3 中用 L16 以前的几何应用到 \(2s\) 只盒。整体退 \(O(1+\log n)\) 层后逐次加倍中心距离，抵达末层时全部时间间隔都有固定正下端，拉开费用 \(O_{s,\beta}((1+\log n)/h)\)。在每个小盒外加固定窄带，带起点用同一相对位置。最后用 V2 的 B17、B12 换号步骤，在真带分离之后才换成条件乘积。此步只付 \(O_s(1/h)\)，适用于整份小盒记录。未在几何变形时携带原标签。

两只根各报一字母，真实异号率至多理想实验错率的二倍加上刚才的 TV，即 \(o(n/h)\)，最大字母质量至多 \(\max_i\pi_i^B+o(n/h)=o(n/h)\)。这恰合 §5.8 第五步第二棵树的输入。取叶宽容纳这 \(s\) 只盒，以同一 \(\beta\) 选奇次矩，经 W2、W10 及 PO19i 矛盾。PO19o 只对上述辅助实验作断言，证明没有把真实近邻视作给定原号后严格独立。

## 6　把正比例的近号放到同一个真实谱子空间

这一节的算子估计独立于两项压强，只把 PO19a 当作同组直径和组大小的来源。在普通 \(16^4\) 上用 [CU33–39](../physical-cuts130/README.md)，\(0<s_0<1\) 固定，\(U\) 由 \(0,s_0\) 两片读出，\(\mathcal Y_m\) 放在 \(s_0\) 后紧接的宽 \(b_0\) 带内，\(0\le b_0\le h^{-\gamma}\)，\(\gamma>0\)。取 \(\rho_i=\mathcal L_0(\mathcal Y_m\mid U=i)\)。对 \(|f(\mathcal Y_m)|\le1\)，用 \(G_f\) 表示带内核，先输入后输出，\(|G_f|\le W_{b_0}\) 逐点。单片 \(b_0=0\) 时用乘法，\(W_0=I\)。记
\[
 P=E_{\rm tr}\mathbf1_{\{\lambda\ge-1\}},\qquad
 P_R=\mathbf1_{\{\lambda\ge-R\}},\qquad
 A=\max(0,\lambda_1(16,16,16)),\qquad \Lambda=\lambda|_P .
\]
\(E_{\rm tr}\) 为三维真实平移平均。\(P_R\) 包含全部 Gauss 动量。CU34 给 \(\#\mathcal I=h+O(H_0)\)，实正交单位列 \(v_i\in P,\ i\in\mathcal I\)，
\[
 \begin{aligned}
 H_i&=W_{s_0}\circ\mathbf1_{\{U=i\}},\qquad
 \sum_{i\in\mathcal I}
  \left(\|H_i-v_i\otimes v_i\|_{\rm HS}^2+\|(v_i)_-\|^2\right)
                         \le C H_0,\qquad
 \sum_{i\in\mathcal I}\|\Lambda v_i\|^2\le C .
 \end{aligned}                                                      \tag{PO20}
\]
\(\circ\) 指逐点乘积。以下选列均先于 \(f\)。原格取相容整步
\[
      r\asymp c_0(1+\log h)^{-1/3},\qquad
      \theta=r(A+h^{-1/2}).
\]
\(c_0\) 是充分**大**的固定数，使下文 CU36、37 等有限项合计的 \(C H_0 e^{C/r^3}\le h^{1/4}\)。这与 \(r\le r_0\) 及 \(b_0\le r\) 在晚层相容。\(\theta\to0\) 只需 \(A\) 有界。

### 6.1　短时核给近乎不交的正交列

在**相同的两张单片坐标空间**上置
\[
   J_i=W_r\circ\mathbf1_{\{U=i\}},\qquad
   z_i=|v_i|,\qquad g=(\sum_{i\in\mathcal I} z_i^2)^{1/2}.
\]
这里只把原来的二片判别函数乘到另一个正核上，没有把它当成短时长上的好号。CU36 给
\(\|W_r-W_{s_0}\|_{\rm HS}^2=Z(2r)-2Z(r+s_0)+Z(2s_0)\le C e^{C/r^3}\)。
对各号分块后平方误差只加一次。由 PO20，
\[
 \begin{aligned}
 \sum_{i\in\mathcal I}\|J_i-z_i\otimes z_i\|_{\rm HS}^2
                         &\le C H_0 e^{C/r^3},\\
 \left|\sum_{i\in\mathcal I}\|J_i\|_{\rm HS}^2-\#\mathcal I\right|
                         &\le C H_0 e^{C/r^3}.
 \end{aligned}                                                      \tag{PO21}
\]
第二行用全部号的平方和是 \(Z(2r)\)。在 \(s_0\) 处未取的 \(O(H_0)\) 个号，按逐点
\(W_{s_0}^2\le 2W_{s_0}W_{16-s_0}+(W_{s_0}-W_{16-s_0})^2\)，其平方和至多 \(2Z(16)\sum_{i\notin\mathcal I}\pi_i+O(1)=O(H_0)\)。移到 \(r\) 再付上述一次 HS 平方误差。由极化，
\[
             \sum_{i\in\mathcal I}\langle z_i,J_i z_i\rangle
                        \ge\#\mathcal I-C H_0 e^{C/r^3}.
\]

取不交集 \(D_i=\{z_i>g/\sqrt2\}\)，置
\(e_i=z_i\mathbf1_{D_i^c},\ E=\sum_i\|e_i\|^2\)。
逐点 \(g\ge z_i+(\sqrt2-1)e_i\)。因 \(J_i\) 是非负核，\(\sum_iJ_i\le W_r\) 逐点，
\[
 \begin{aligned}
 e^{rA}\#\mathcal I&\ge \sum_i\langle g,J_i g\rangle\\
 &\ge \sum_i\langle z_i,J_i z_i\rangle
       +(\sqrt2-1)\sum_i\langle e_i,J_i z_i\rangle\\
 &\ge \#\mathcal I-C H_0 e^{C/r^3}
       +(\sqrt2-1)\left[E-\sqrt{C E H_0 e^{C/r^3}}\right].
 \end{aligned}
\]
吸收交叉项得到 \(E\le C h\theta\)。归一化 \(z_i\mathbf1_{D_i}\) 得非负正交列 \(u_i\)，忽略零列至多 \(C h\theta\) 个，且
\[
                  \sum_i\|u_i-v_i\|^2\le C h\theta .              \tag{PO22}
\]
用 \(\sum\|(v_i)_-\|^2\) 和 \((1-\sqrt{1-x})^2\le x\) 即得。这里的 \(D_i\) 在单片函数空间上取，不主张 \(u_i\) 仍在低谱窗中。

### 6.2　非负核控整块的范数

设某批号有数目 \((p_*+o(1))h,\ p_*>0\)，且 \(\operatorname{TV}(\rho_i,\sigma)\le d_m=o(1)\) 对同一概率律 \(\sigma\) 成立。可取 PO19a 中的任一大原子，\(\sigma\) 用其中任一行，\(p_*=p_b\)。给定任意小常数 \(\delta>0\)，以下总共可丢掉 \(O(\delta h)+o(h)\) 个号或系数方向，记余号集为 \(I\)。由 PO20、PO22 可要求
\[
            \|u_i-v_i\|^2\le C_\delta\theta,\qquad
            \|\Lambda v_i\|^2\le C_\delta/h .
\]
对 \(0<l\le4r\)，按 \(e^{lA}I-W_l\succeq0\) 的二次型用三角不等式，在 \(v_i\) 上用 \(e^{lA}-e^{l\lambda}\le C l(A+|\lambda|)\) 得
\[
           0\le e^{lA}-\langle u_i,W_l u_i\rangle\le C_\delta\theta .
\]
令 \(U_0,V\) 为列 \(u_i,v_i,\ i\in I\) 的等距算子。于是
\[
              \|\operatorname{offdiag}(U_0^* W_l U_0)\|_{\rm op}
                              \le C_\delta\theta .                 \tag{PO23}
\]
事实上左边的矩阵实对称且元素非负，二次型取模可先把系数逐项换成绝对值。保留对角的整矩阵上端为 \(e^{lA}I\)，而对角各项已有下端。这里不能对任意有符号正交列直接删去对角。

由 CU37 和紧随其后的 \(H_iW_d\to v_i\otimes v_i\) 比较，在去掉输出 \(W_r\) **之前**有
\[
       \sum_{i\in\mathcal I}\sup_{|f|\le1}
            \|W_r(G_f-\rho_i(f)W_{b_0})v_i\|^2
                                  \le C H_0 e^{C/r^3}.
\]
取 \(d=8-s_0-b_0-r\)，两处空隙满足该式条件。允许各列独立选测试。再丢 \(\delta h\) 个号，使每列平方至多 \(C_\delta h^{-3/4}\)。写
\[
                T_f=W_r(G_f-\sigma(f)W_{b_0}).
\]
于是 \(\|T_f u_i\|\le C_\delta(\sqrt\theta+d_m)\)。另一方面 \(|T_f|\le2 W_{r+b_0}\) 逐点，故对 \(i\ne j\)
\[
         |\langle T_f u_i,T_f u_j\rangle|
                 \le4\langle u_i,W_{2r+2b_0}u_j\rangle .
\]
先按每个系数的绝对值比较，再用 PO23，得到
\[
           \boxed{\quad\sup_{|f|\le1}\|T_f U_0\|_{\rm op}
                            \le C_\delta(\sqrt\theta+d_m).\quad}   \tag{PO24}
\]
若只对逐列估计平方求和，这一步会多出 \(\sqrt{\# I}\)。逐点支配的作用正是在这里控制全部交叉项。

### 6.3　中心平均与原指数窄窗

由 PO22，在系数空间删去至多 \(\delta h\) 个奇异方向，余下系数投影 \(Q\) 有 \(\|(U_0-V)Q\|\le C_\delta\sqrt\theta\)。把 PO24 换回 \(VQ\) 后去掉 \(P_R\) 上的 \(W_r\)，再用 \(P\) 上 \(W_{b_0}-I\) 的范数 \(O(b_0)\)，得
\[
  \sup_{|f|\le1}\|(P_R G_f-\sigma(f)I)VQ\|_{\rm op}
                \le C_\delta[e^{rR}(\sqrt\theta+d_m)+b_0],
                   \qquad R\ge1 .                                \tag{PO25}
\]
这里 \(P_R\) 允许 \(R\) 随层增长，右侧保留实际费用。\(Q\) 不依赖 \(f,R\)。

记 \(\Pi\) 为三位平坦中心平均。在 \(P\) 内，\(|\lambda|>C_\delta/\sqrt h\) 的方向至多 \(\delta h\)，由 CP2 的普通平方和取足够大 \(C_\delta\)。故再与
\(\ker(\mathbf1_{\{|\lambda|>C_\delta/\sqrt h\}}\Pi V)\) 相交，至多损失 \(\delta h\) 维，仍记所得投影为 \(Q\)。这一步直接丢弃系数方向，不用小角度逼近谱投影。由 [CU45–46](../physical-cuts130/README.md)，小盒外可放三道中心截口，所以 \(P_R G_f P\) 与 \(\Pi\) 交换，PO25 的同一上端适用于 \(\Pi VQ\)。且
\[
   \|\Pi VQ\|_{\rm HS}^2\ge\sum_{i\in I}\|\Pi v_i\|^2-\operatorname{codim}Q
     \ge (\tfrac18 p_*-C\delta-o(1))h.
\]
最后用中心平均的恒等项，其余七项的负部和由 PO20 及 Cauchy 控制为 \(o(h)\)。所有奇异值至多一，舍去小于 \(\sqrt\delta\) 的奇异值后，所得左像空间 \(\mathcal V\) 维数至少 \((p_*/8-C'\delta-o(1))h\)。其每个单位向量有原像范数至多 \(1/\sqrt\delta\)。

综上，对任意给定 \(0<\epsilon<p_*/8\)，可先取 \(\delta\) 充分小，得到同一子空间满足
\[
 \boxed{\begin{gathered}
 \mathcal V\subset
       \Pi E_{\rm tr}\mathbf1_{\{|\lambda|\le C_\epsilon/\sqrt h\}}\mathcal H,
       \qquad \dim\mathcal V\ge(p_*/8-\epsilon)h,\\
 \sup_{|f(\mathcal Y_m)|\le1}
   \|(P_R G_f-\sigma(f)I)\mathbf1_{\mathcal V}\|_{\rm op}
        \le C_\epsilon[e^{rR}(\sqrt\theta+d_m)+b_0].
 \end{gathered}}                                                   \tag{PO26}
\]
单片或一条指定正宽带均可，两者同时要求时把 CU37 的两份平方费用相加。任一空间平移都用同一 \(\mathcal V\)，输入全零动量且输出投影与平移交换。若不要求中心中性，或在 \(P\) 中有 \(o(h)\) 个带电方向，维数系数可取 \(p_*-\epsilon\)。所给窗界针对共同减法的原指数。在小首根列上真实归零能量还满足 \(0\le w\le A+C_\epsilon/\sqrt h\to0\)。

置 \(z_m=\sqrt\theta+d_m\)，可取
\(R=(2r)^{-1}\log(1/z_m)\to\infty\)，右端为 \(O_\epsilon(\sqrt{z_m}+b_0)\)。若 \(\gamma>1/2\)，\(d_m\le H_0/h\)，且 \(A=O(h^{-1/2})\)，可取 \(R\asymp(\log h)^{4/3}\)。若 \(A\) 只知有界，仍可取 \(R\gtrsim(\log h)^{1/3}\log\log h\)。对任意固定 \(R\)，保留 PO26 原式可得较小误差。PO19d 的母盒也可用。此处只用到 \(b_0\le r\) 及 \(b_0\to0\)，相应的 \(\mathcal V\) 同时覆盖该盒中所有更小读数。PO26 整体的逆否命题可用作局部谱检验。尚未从 Wilson 作用证明原假设下必有测量能破坏这一子空间性质。

还有一个同时作用于四张真实截面的版本。用 PO19f 的 \(I_a\)，按轴各取上述 \(\mathcal V_a\)，维数至少 \((\eta/8-\epsilon)h\)。四张截面共用**同一份** \(\sigma_m\)。读取母盒或任意固定幂次的同角子盒，记 \(d_m(v)\) 为 PO19f 对应的 TV 上端，\(G^{a,v}_f\) 为按该轴在宽 \(v\) 的带中插入，得
\[
 \boxed{\quad
   \sup_{|f|\le1}
    \|(P_R^a G^{a,v}_f-\sigma_m^{(v)}(f)I)\mathbf1_{\mathcal V_a}\|_{\rm op}
      \le C_\epsilon e^{(r+w_m)R}(\sqrt\theta+d_m(v)).
 \quad}                                                          \tag{PO26a}
\]
同一组空间对所有列出的 \(v\) 适用。的确 CU37 的逐列上确界只在母带宽 \(w_m\) 用一次。对其中的子盒读数仍为同一误差，而 PO24 的对角估计可用相应 \(d_m(v)\)。先在 PO25 保留主项的 \(W_{w_m}\)，待限制到中性窄窗以后，替换为 \(I\) 只付 \(O_\epsilon(w_m/\sqrt h)\)。子盒从带首起，母带插入为 \(W_{w_m-v}G_f^{a,v}\)，在输出 \(P_R^a\) 上去掉这段只多付 \(e^{w_m R}\)，对主项用同一窄窗。\(w_m/\sqrt h\) 已小于 \(\sqrt\theta\)。没有在四个截面之间识别物理本征向量，也没有让不同法向的投影在同一空间内相乘。

### 6.4　压强超过 PO2 时按组的实际大小取谱窗

在 PO19k 下，设 \(n_*/J_0\to\infty\)，\(J_0\) 可增大固定的对数幂以盖住 PO20 及 CU37 的多对数。仍取 \(\gamma>1/2\)。此时 \(n_*/h\) 可以趋零。对该轴仍有
\[
 \boxed{\begin{gathered}
   \mathcal V\subset
      \Pi E_{\rm tr}\mathbf1_{\{|\lambda|\le C/\sqrt{n_*}\}}\mathcal H,
             \qquad \dim\mathcal V\gtrsim n_*,\\
   \sup_{|f(\mathcal Y)|\le1}
      \|(P_{R_m}G_f-\sigma(f)I)\mathbf1_{\mathcal V}\|_{\rm op}
              \longrightarrow0
              \qquad\text{于某个 }R_m\to\infty .
 \end{gathered}}                                                   \tag{PO26b}
\]
取 \(n_*=N_m\) 即给只依赖原热秩和两项压强的版本，仍需 \(N_m/J_0\to\infty\)。

证明先把 PO19k 的 \(I\) 缩至 \(\asymp n_*\) 个号，去掉 PO20 没有的 \(O(H_0)\) 列。置 \(z=n_*/J_0\)，取 \(r=c(1+\log z)^{-1/3}\) 于 \(c\) 充分大，使 \(C H_0e^{C/r^3}\le J_0 z^{1/4}\)。此时 \(r^{-3}=O(1+\log h)\)，CU36–37 可用。PO21 第一行在这批号上直接成立。第二行不再需要，直接由第一行和 Cauchy 得
\[
        \sum_{i\in I}\langle z_i,J_i z_i\rangle
             \ge\# I-C\sqrt{n_* J_0 z^{1/4}} .
\]
在 PO22 中只用 \(i\in I\) 定义 \(g\)，同理得
\(\sum_{i\in I}\|u_i-v_i\|^2\le C n_*\theta_*\)，
\(\theta_*=r(A+n_*^{-1/2})+z^{-3/8}\to0\)。
逐列 Markov 现在各去掉 \(\delta n_*\) 个，\(\|\Lambda v_i\|^2\le C_\delta/n_*\)，CU37 的逐列平方上端 \(C_\delta z^{-3/4}\)。PO23–25 以 \(\theta_*\) 和 \(d_m=O(1/z)\) 使用。PO20 的负部平方和仍为 \(o(n_*)\)，窄窗外的方向数由普通平方和控制为 \(\delta n_*\)。由 §6.3 取 \(\delta\) 充分小，再取
\(R_m=(2r)^{-1}\log(1/(\sqrt{\theta_*}+d_m))\)，即得 PO26b。这里没有把一个 \(o(h)\) 的全体例外界当成 \(o(n_*)\)。

### 6.5　保留同一物理小盒时的多层版本

设 PO26b 的条件在层 \(m\) 成立。取任意非负整数 \(D_-,D_+\)，\(D=D_-+D_+=o(n_*)\)，长度单位仍是 \(u_m\)。在层 \(m\) 保留边长 \(2^{-D_-}h^{-\gamma}\) 的同一物理盒 \(\mathcal Y\)，\(\gamma>1/2\) 固定。此盒上有同一份 \(\sigma\)，对每个 \(j\in[m-D_-,m+D_+]\) 和四个法向 \(a\) 有
\[
 \boxed{\begin{gathered}
 \mathcal V_{j,a}\subset
  \Pi_{j,a} E_{{\rm tr},j,a}\mathbf1_{\{|\lambda_{j,a}|\le C/\sqrt{n_*}\}}
               \mathcal H_{j,a},\qquad \dim\mathcal V_{j,a}\ge c n_*,
 \\
 \sup_{j,a}\ \sup_{|f(\mathcal Y)|\le1}
  \|(P_{R_m}^{j,a}G_f^{j,a}-\sigma(f)I)\mathbf1_{\mathcal V_{j,a}}\|_{\rm op}
       \longrightarrow0\qquad\text{于同一 }R_m\to\infty .
 \end{gathered}}                                                   \tag{PO26c}
\]
指数均用**各层自己**的 \(u_j\) 和共同减法。别层无需假定 PO2 或小首根。若别层首指数未趋零，不能把上述原指数窗改说成相对首态的零能窗。

取层 \(m\) 按第一轴得到的 PO19k 及同一 \(\sigma\)。按 [CU14](../physical-cuts130/README.md)，该轴与层 \(j\) 的第一轴可在真实先验下配对，条件律平均 TV 至多 \(C(H_0+D)/h\)。这里 \(h_j/h\to1\) 一致成立，盒在较早一层单位下至多 \(h^{-\gamma}\)，可在 CU8 用略小的固定 \(\gamma'>1/2\)。两端条件律用同一批格边，号相对读数的位置照 CU9 固定。对配对误差用门槛 \(C_1(J_0+D)/n_*\)，取 \(C_1\) 充分大，错失质量至多原组的一半。于是层 \(j\) 也有 \(\gtrsim n_*\) 个第一轴号距 \(\sigma\) 至多 \(C_2(J_0+D)/n_*\)。再按 PO19k 后的 CU10 论证，在该层取真实同场四元组及四份投影。

各层各轴分别作 §6.4，\(d_m\) 同取 \(C_3(J_0+D)/n_*=o(1)\)，\(A\) 用普通固定形状的一致上端。所有 \(R_m\) 及维数常数即可统一。各层独立从同一基准层比较，无须把各次删去的号取并，也无跨层联合全场的假设。原格上需保留的层数在每个前缀均有限。一致上端可按层选最坏的 \(j,a\) 再用同样的 CU14、CU37 反证。尤其 \(D_-=0\) 时，往后 \(o(n_*)\) 层不用缩小最初的物理盒。

## 7　另一条正峰列上的逐组错位界

本节独立于 PO2。改用 [CR1](../physical-curves143/README.md)、[PK1、PK14](../physical-peak142/README.md) 与 [两墙 P1–7](../physical-wall120/README.md) 的同一列。\(x\in[3,4]\)，旁观边 \(8,32\)，\(t=T_n(x)+O(1)\)，
\(A=A_n(x)\ge a_*>0,\ tA=\log X+O(1)\)，\(\ell=(q'-1)x\) 用 P2 的允许值，\(A_n(x+\ell)\le A-d_*\ell\)。以 \(C,D\in\{0,1\}\) 记两墙原编号，\(p=X(x)e^{-b(x)t}/Z(t,x)\) 取两墙 P1 记法。\(p\) 在 \((0,1)\) 的紧子段，\(\Pr(C=1)=\Pr(D=1)+o(1)=p+o(1)\)，且 \(p=X/Z(t,x)+o(1)\)。后文可提取 \(p\) 收敛，用同一字母记极限。这里的 \(p,b(x)\) 不表示 §1 的两项压强。

对 V1 分组，或 PO19a 证明中无需压强即可构造的树上分组，仍按 \(p_{m,b}\) 排序并提取 \(p_b,p_\circ\)。和 §5.2 一样排除前 \(r_m\) 个字母再作 W10 共同删除，网格改用 W21 的 \((16,x,8,32)\)。把整个布局平移到两墙共同矩形
\(\mathcal R=[0,t/2]\times[0,x/2]\times\mathbb T_8\times\mathbb T_{32}\)
内部。可使所有固定编号的 \(E_b\) 与 \(E\) 最终互斥。以下 \(E_b\) 指该字母本来的镜像事件，不含删字操作。

对 \(B=E\) 或任意固定的 \(E_b\)，写 \(u_B=1-p_\circ\) 或 \(p_b\)，
\(H_B(t,y)=Z(t,y)\Pr_{t,y}(B)\)。固定形状有 \(H_B(16,y)=Xu_B+o(X)\) 于 \(y=x,x+\ell\)。在 \(x\) 形状把 \(H_B\) 按时间分开。低段 \(\lambda_i<A/2\) 由 W22 的 Taylor 余项费用 \(O(t\sqrt X+t^2 e^{tA/2})=o(X)\)，高段在固定时刻仅有 \(O(1)\) 份。于是
\[
 \begin{aligned}
  H_B(t,x+\ell)&=Xu_B+o(X),\\
  H_B(t,x)&=Xu_B+\sum_{\lambda_i(x)\ge A/2}
                   e^{(t-8)\lambda_i(x)}
                      \langle\psi_i,K_B\psi_i\rangle+o(X),\\
  \Pr_{t,x}(B,C=1)&=\Pr_{t,x}(B,D=1)+o(1)=p u_B+o(1).
 \end{aligned}                                                      \tag{PO27}
\]
第一行把全部根用 \(A_n(x+\ell)\) 控制，余项 \(O(t\sqrt X+t^2 e^{t[A_n(x+\ell)]_+})=o(X)\)。第三行可由 PK14 以第一半弧插入的核 \(K'_B\) 作 HS 内积，因 \(0\le K'_B\le K\) 逐点、\(\|K\|_{\rm HS}=1\)，读得
\(\Pr(B,C=1)=H_B(t,x+\ell)/Z(t,x)+o(1)\)。也可直接用两墙 P3–4 的 \(\rho_x\) 对 \(B\) 积分。对 \(D\) 的替换只需两墙 P6 的
\(\|E[D-C\mid\mathcal R]\|_1\le Ce^{-\eta t}\)。整个步骤都没有在峰圆用固定形状的 CP5。

当 \(B=E\) 时，W10 给 W21，故 PO27 高段为 \(o(X)\)，与 \(p_\circ\) 是否为零无关。特别地
\(\Pr(E,C=0)=\Pr(E,D=0)+o(1)=o(1)\)。对每个固定 \(b\) 则进一步提取
\[
  q_b=\lim_m\Pr_{t,x}(E_b\mid C=0)
     =\lim_m\frac{\sum_{\lambda_i(x)\ge A/2} e^{(t-8)\lambda_i(x)}
                         \langle\psi_i,K_b\psi_i\rangle}
                    {(1-p)Z(t,x)} .
\]
\(\sum_b q_b\le1\)，不预设高段全部落到这些字母。若写 \(\delta_m=\Pr(D\ne C)\)，有
\[
 \boxed{\qquad
     \limsup_m\delta_m
       \le 2\sum_{b\ge1}\min\{p p_b,(1-p)q_b\}
       \le 2p\,p_\circ .
 \qquad}                                                          \tag{PO28}
\]
证明只需 \(\delta_m/2=\Pr(D=1,C=0)+o(1)\)。在 \(E_b\) 上这一事件同时受 \(D=1\) 与 \(C=0\) 的质量上控。在 \(E\) 上至多 \(o(1)\)。对其余位置，先去掉 \(E\) 及前 \(r\) 个 \(E_b\)，其 \(D=1\) 质量至多 \(p(p_\circ-\sum_{b\le r}p_b)+o(1)\)，再送 \(r\to\infty\)。

特别地，当最大原子趋零时，峰圆上的 \(E^c\) 同时判断 \(C=0\) 和 \(D=0\)，两者的**原编号**错位率趋零，无需交换编号。即使有大原子，若各 \(p_b>0\) 的 \(q_b\) 都为零，结论仍成立。结合 [PK20](../physical-peak142/README.md) 或 [CR27](../physical-curves143/README.md) 时各自的几何、峰偏移及其它输入仍需保留。本节没有证明任何判别具有指数小的局部错误。

## 8　对 W1–24 的独立复核

审读的是 [第 145 轮局部字母稿](../physical-visible145/README.md)。在该文列出的历史、真实正核、全尾、层序和各节额外输入下，未发现推翻 W1–24 的错误。逐项核对如下。

1. **W1–3。** \(\lambda\ge-B\) 的真计数可先按 \(2W^v-W^{2v}\) 求迹，再由紧窗平方和控制该函数与 1 之差。窗外负谱的余项用较短的正时长，不能把所有未加热副本数都当成 \(X\)。真实全零动量的删项由 CP2 给 \(O_B(1)\)。镜反时必须连点列的位置和每个小盒的读法一同反射，半圆反射使 \(A-A^\rho\) 变号，反射正性方向正确。W2 的 \(O(1/X)\) 只管两处都有报告却报不同字母。弃权费用在 W3 另按 V1 支付。
2. **W4–6。** 四个轴上关于零的反射同时换 \((\epsilon_i,\delta_i)\) 的两位符号，关于 \(2d_i\epsilon_i\) 的反射只换后一位，因此每个 \(K_b\) 和另切法的 \(L_{bb'}\) 都有自己的半带平方。两簇在新时间下相同，相邻的补弧长 \(2d_i,m_i h_i-6d_i\) 相加仍给正确整周。用的是同一原积分的两次切法，没有要求异轴投影彼此交换。逐点 \(0\le\sum K_b\le W^8\) 给范数上端，不能直接作自伴次序比较。短圆的有序字母对互斥，故 W6 的求和项为 HS 范数的一次幂。
3. **W7–11。** \(F\succeq0\) 由热谱得出，不依赖 \(F\) 的逐点正性。令 \(T\) 的各块列为 \(F^{1/2}K_b^{1/2}\)，对 \(T^*T\) 的对角块用迹、非对角块用 HS，行和界给 W7。\(m_a\ge16\) 保证 W8 中四次项与 \(F^2\) 比较时不出现负时长。关键量词是四向、全部已用网格点先取删字并集，故不同方向的有限差可交换。W9 固定 \(R\) 改层后，补弧 \(m_a-8/R\) 在正紧段，普通迹二差常数独立于 \(R\)。极限的二阶差多项式乘 \(R^2\) 在无穷多个二幂处有界，只能恒为零。W11 由反例选列而得，W11a 的七点次数与三角权总量 \(R^2\) 相符。
4. **W12–15。** W13 的平方不等式按核逐点取 \((u-v)^2\le u(u-v)\)，再投到任意一组热根对角。对目标计数窗保留 \(\sum 1\)，只损失 \(O(\sqrt X)+O_\varepsilon(X\Delta^2 H_S)\)，故 W12 系数为一。W14 在坐标删去后才对角化余下矩阵，平方基变换在余下坐标仍双随机。其余熵为未归一熵，要保留 \(-w\log w\)。W15 只代入 RS1 的真联合分母。
5. **W16–20d。** W17 的 \(v^{-2}\) 积分可为无穷。先取固定阈值 \(d>0\) 及固定紧支撑测试，W18 在 \(\kappa_i\ge d\) 上消去其积分，才送 \(d\downarrow0\) 并从下逼近 \(v^{-2}\)。W19 的 \(r\) 必须在固定形状估计生效后慢选。W20 的误差乘 \(Xb_*^2\) 前保留 \(\Delta_G\)，不能以未量化的熵误差替换。W20a 正负两支分别用正向和除以 \(r_0\) 的反向比较。幂律例中 \(v'(1)=-3v(1)\)，\((r_0-1)/(z'-1)=4/3\)，所以极限为 \((5/4)^2\,2J(1)=25J(1)/8\)。W20b–c 的换轴须挑另一条长边，才能在短圆中只付一次延长和 \(O(D_m)\) 次短移。\(O(V^2)\) 个删字量级与允许的熵测试匹配。W20d 另需文中列明的旁观边比较。PO2 通往 PO16 的不同处在于动用了 P22 热律及其两端曲率。
6. **W21–24 与 \(H_E\)。** 在 \(y=x\) 的低段，\(\sum e^{8\lambda}\lambda^2\le C\) 使一次项有 \(O(t\sqrt X)\) 上端，余项 \(O(t^2 e^{tA/2})\)。高段仅 \(O(1)\) 份，其 \(\kappa\) 总和由 W21 给 \(o(1)\)。在 \(x+\ell\) 可用 \(e^{t[A_n(x+\ell)]_+}\) 写余项以涵盖非正上端。冷圆上 \(t\sqrt X/e^{tA}\le t e^{-tA/2}\) 最终成立。\(H_E\) 是带共同减法的未归一积分，峰上除以同一 \(Z(t,x)\)，改长后 \(K_E\) 仍有 \(\|K_E\|_{\rm HS}\le1\)。有限原格的首态式精确地用该格首指数 \(A_{\rm lat}\)，再沿固定前缀以 \(A_{\rm lat}\to A\) 读 W24 的比较。它只选一份 Perron 向量，无需极限首簇单重或一致谱隙。二元粗化给 KL 下端，乘 \(1-o(1)\) 的因子不能擅自拿掉。W23 的局部结论与两墙 P6 同用，即有本页 PO28。

## 9　能排除什么及物理边界

* 在普通小首根段上，若一列满足 PO2，则任何一根轴号在上述 \(h^{-\gamma}\) 盒内都必须有正比例的近邻组，且出现 PO26 的同一个大维数子空间。若任一处检验给出相反结论，就可排除该列。即使撤掉 PO2，PO19n 仍排除固定小盒上的 \(O(1/h)\) 单猜平均错率，PO19o、p 排除 B11 号在收缩盒上逐号错率一致地按 \(h\) 的任意固定负幂下降。对原号接近全可读的一支，PO19 直接排除了 PO2，不需固定三边的 \(O(h^{-1/2})\) 首指数。**未排除**大原子承担全部离零质量、局部插入在该大子空间接近标量的情形。也未无条件控制两项压强、证明普通 S1、指定相的物理正隙或单尺度 \(32\) 的真实低温上端。PO26 没有对固定相对宽度的任意整带断言标量作用。
* 紧致 \(U(1)\) 要在固定物理盒先细化，保留真实平坦角和磁通量。三位中心平均的 \(1/8\) 不能代给连续中心。含电磁通量的三色自由 Maxwell 取热时长 \(\rho x\)，纵向动量横极化模式的 \(E=2\pi/x\)。在 \(x=Y\to\infty\) 且第三边 \(Z\) 固定时 \(YE=2\pi\)，先固定 \(Y,Z\) 再令 \(x\to\infty\) 时 \(YE\to0\)，两者都有 \(xE=2\pi\)。四轴同比放大又是第三种取限，不能混用。
* 四维候选共形窗和热边界的 \(\mathcal N=4\) 若有固定形状的有限正热表和有界热秩，不满足这里的 \(X\to\infty\)。单凭有界热秩不能断言正质量。
* 三维 Ising 类解禁闭临界须保持物理厚度 \(Z_c=1/T_c\) 固定，故 \(Z_c/u_m\to0\)。该轴不能代入 W9 的固定紧窗或本稿的 \(t>1\) 短边。没有对临界支断言混合或正隙。

## 10　复算

在本目录运行

~~~sh
python3 -I -B check.py
~~~

[独立复算程序](check.py) 只用标准库，不读写数据文件。按原边枚举与转移两条方式核查 48 份带局部插入的半周缝，另查 249 条长盒路径、980 组二三阶差与指数平移、75 组中心子测度、1,500 组逐组完全单调差分、377 组允许耦合、300 组随机半径与排列、6,584 组换位和奇次反射、330 组固定门槛与镜反截断、1,315 组补事件短时平方及指数差支配、3,888 组条件熵、2,029 组后验向量与相对门槛、395 组横带间距与多数票上端、199,552 组正核与中心平均、65,536 组正峰两墙表。指数差用高精度十进制，有限谱、置换与有理输入多用整数和分数，实正交列及熵的舍入比较各留 \(10^{-12}\)、\(10^{-13}\) 误差。另独立运行原 [W 复算程序](../physical-visible145/check.py) 通过。有限核查不替代四维压强、几何或先后极限的证明。
