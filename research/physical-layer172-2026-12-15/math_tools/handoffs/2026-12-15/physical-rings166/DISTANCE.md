# 第 166 轮　用配置距离和相邻尺度控制盒选择权

2026-12-17，式号 RD。接本目录 [RI1–23](README.md)、[PF3、12–13、36、38、47–54](../physical-force163/README.md)、[SU6](../physical-screen165/README.md) 和 [WT10a–d](../physical-weights166/README.md)。

## 1　结果和范围

沿用 RI1–2 的四维各向同性基本表示 \(SU(2)\) 单面 Wilson 律、单位三球度量、正边乘积概率 Haar 和 \(v_e U_e\) 速度。面只计一份，\(k_p=1-\operatorname{Re}P_p,\ S=\sum k_p,\ \rho=e^{-\beta S}dU/Z\)。
用 \(\mathcal D=\beta^{-1/2}d,\ H_0=\mathcal D_\rho^*\mathcal D,\ b_t=\mathcal D e^{-tH_0}f=e^{-tH_1}b_0\)。假设 \(\log L\asymp\beta\) 及 RI2，尤其盒方差只给在 \(t=0\)。范数对原律、全格和全部实列取总平方。应用于 \(f=\sqrt X L(\sqrt{w_j})_{j\ge1}\) 时保留 RI1–2 的[同一原提取](../../2026-12-12/physical-rg83/INPUT.md)、指定支撑相、共同四体积减法、原 Gauss 热迹、全部标记、重数与整数步。普通 S1 无界支的空间为 \(u(4,8,32)\)，\(u=2^n u_0,\ X=K_n(1)^2/K_n(2)\to\infty,\ La=16u\)。先固定有限个物理层、布局和精度，在充分晚的外盒各取充分细的相容格，最后增长物理层。本文只改变辅助扩散的估计。物理反查和上游条件见 RI。

令 \(Q_l(z)\) 为最大环距半径 \(l\) 的格点盒，\(E_l(z)=\sum_{x\in Q_l(z),\,i<j} k_{ij}(x)\) 按面基点求和。取固定 \(a_0>0\)，记
\[
 \mathcal B_R(r,a_0)=\{e:\exists z,\ d(x_e,z)\le R,\ E_{4r}(z)\ge a_0\},\qquad
 I(t)=E_\rho\sum_{e\in\mathcal B_R(r,a_0)}|b_{t,e}|^2 .
 \tag{RD1}
\]
允许把 \(4r\) 换成任一固定倍数加有界格步，因而包含 RI 的面中心版本。半径向上取整。固定多项式上端 \(P\ge2\)，存在充分小的固定 \(c_r,c_t>0\)，使
\[
 \begin{gathered}
  1\le r\le c_r\beta^{1/4},\qquad 1\le R\le\beta^P,\qquad
  1\le T\le c_t\,\beta^{3/2}/\log\beta,\qquad
  D_*^2=(R+r)^2+T/\beta,\\
  \boxed{\quad \int_0^{2T} I(t)\,dt\le C D_*^2,\qquad
   I(T)\le C\frac{D_*^2}{T}.\quad}
 \end{gathered}
 \tag{RD2}
\]
常数可依赖 RI2、\(P,a_0\) 和上述固定几何倍数。\(D_*\) 在本文只记一段长度。若 \(r\le R,\ T\le C_0\beta R^2\)，预定时刻和 \([T,2T]\) 的时间平均都给 **RI4 原右端 \(C R^2/T\)**。特别对 \(r=\lceil\beta^{1/4-\sigma}\rceil,\ 0<\sigma<1/4\)，可取任意固定倍的 \(T=\beta r^2\)。取 \(R=\lceil\beta^{9/16}\rceil\) 时界为 \(O(\beta^{-3/8+2\sigma})\)。若 \(r=\lfloor c\beta^{1/4}/\sqrt{\log\beta}\rfloor\)，\(c\) 足够小，仍可取 \(T=\beta r^2\)。检测盒本身还可放到 \(c_r\beta^{1/4}\)，这时 RD2 的最大时间与 \(\beta r^2\) 相差一份对数。

整盒 Green 读数用四次方求和，给出小作用盒的局部估计。截短校正后的曲率，作为配置距离的对偶测试。在普通概率和给定外壁的条件概率中分别去掉体积乘 \(\log\beta\) 的损失。小尺度选择权的导数由下一尺度的满分盒支付，最外一档改用随时间递减的权。§6.4 将估计延至复时间射线，去掉 RI21 的定点对数，连同固定阶热导数给出根上时间最大值。§7 给 RI23 的乘子版本。

## 2　整盒 Green 读数的根尾

### 2.1　把全部源点合在一个读数里

记 \(\Phi_{ij}=\operatorname{Im}P_{ij},\ Z_S=\nabla S\)。用 SU6 的 \(T_i v(x)=\operatorname{Ad}_{U_{x,i}}v(x+\hat i),\ D_i=T_i-1,\ d_U=\sum_i\varepsilon_iD_i,\ A_U=\sum_iD_i^*D_i\)，其中 \(\varepsilon_i\) 是左外乘。约定 \(d_U^*\Phi=Z_S\)，若整体取反则随之调整。空间 \(p\) 范数按格点计数，每点先对色和面指标取欧氏长度。直至 RD8 的分部，所有估计均在单个配置上。取 \(l\ge l_0=16\)，令
\[
 \begin{gathered}
  \Omega=Q_{8l}(z),\qquad G=(A_{U,\Omega})^{-1},\qquad
  u=G\,\mathbf1_\Omega d_U Z_S,\qquad
  N=(1+|Z_S|_\Lambda^2)^{1/2},\\
  Y=u/N,\qquad \tau=\|Y\|_4,\qquad
  X_\xi=d_U^*G\xi,\qquad
  \langle \xi,Y\rangle=\langle X_\xi/N,Z_S\rangle .
 \end{gathered}
 \tag{RD3}
\]
\(\Lambda\) 是基点在 \(Q_{8l+4}(z)\) 内的正边。\(A_{U,\Omega}\) 用零外延的 Dirichlet 型定义，逐面方向作用，\(G\xi\) 同样延零。有限盒内逆存在，由 PF54 作用于模长即得。\(X_\xi\) 支撑于 \(\Lambda\)，括号为实空间求和。\(\tau\) 对点规严格不变，关键在于四次方以前先取各点的欧氏长度。与 WT10a 逐点截断的读数不同，所有源用同一 Dirichlet 盒。

固定 \(\|\xi\|_{4/3}\le1\)，写 \(g=G\xi\)。有
\[
 \|Dg\|_2^2=\langle g,\xi\rangle\le\|g\|_4\le C\|Dg\|_2,\qquad
 \|g\|_\infty+\|Dg\|_2\le C,\quad \|g\|_2\le Cl .
 \tag{RD4}
\]
对配置速度 \(v\) 微分 Dirichlet 方程，以任一零延拓 \(h\) 测试，
\[
 |\langle D\dot g,Dh\rangle|
 \le \|\dot Dg\|_2\|Dh\|_2+\|Dg\|_2\|\dot Dh\|_2
 \le C|v|_2\|Dh\|_2 .
\]
这里 \(\|h\|_\infty\le C\|Dh\|_2\)。故 \(\|D\dot g\|_2\le C|v|_2\)。若速度只在一条边 \(e\) 上为单位色，右端常数可换为 \(C(|g(x_e+\hat i)|+|D_i g(x_e)|)\)。对 \(X_\xi\) 求导还有 \(d_U^*\) 的显式导数和右架联络项，每边只读有限个相邻的 \(g\) 或同边 \(X_\xi\)。逐边平方相加可得
\[
 \|X_\xi\|_2+\|\nabla X_\xi\|_{\rm op}\le C,\qquad
 \|\nabla X_\xi\|_{\rm HS}\le Cl,\qquad
 |\operatorname{div}_{\rm Haar}(X_\xi/N)|\le Cl^3 .
 \tag{RD5}
\]
末式只取 \(O(l^4)\) 个输出的迹。分母的导数由 \(\|\nabla Z_S\|_{\rm op}\le24\) 支付。又 \(Z_S|_\Lambda/N\) 的长度和作为 \(Z_S\) 函数的导数范数均至多一。对 RD3 取对偶给 \(\|\dot Y\|_4\le C|v|_2,\ |\nabla\tau|\le C\)。这一步对固定 \(\xi\) 求导。

在 \(\tau>0\) 上现在选
\[
  \xi(x)=|Y(x)|^2Y(x)/\tau^3,\qquad
  \mathcal X=X_\xi/N,\qquad
  \|\xi\|_{4/3}=1,\quad \langle\mathcal X,Z_S\rangle=\tau .
 \tag{RD6}
\]
还须计算 \(\xi\) 随场变化的迹。微分分子时每个点只有固定维数，配置标量 \(Y_j(x)\) 的导数和相应单位源 \(X_{x,j}/N\) 的长度都至多 \(C\)。故附加散度上端为
\(C\tau^{-3}\sum_x |Y(x)|^2\le C l^2/\tau\)。微分 \(\tau^{-3}\) 只添 \(3|\langle\mathcal X,\nabla\tau\rangle|/\tau\)。因此
\[
 |\mathcal X|_2\le C,\qquad
 |\operatorname{div}_{\rm Haar}\mathcal X|
       \le C(l^3+l^2/\tau).
 \tag{RD7}
\]

### 2.2　分部与谱带

固定充分小的 \(\epsilon>0\)，设 \(s_l=\epsilon/l\)。对支撑于 \(\{\tau\ge s_l/2\}\) 的配置一形式 \(v\)，可先在 \(\tau<s_l/2\) 把 \(\mathcal X\) 光滑截去，再按原律分部。以下无下标范数包括原律积分。由 RD6–7，
\[
 \begin{aligned}
 \beta\|\tau v\|^2
  &= E_\rho\big[(\mathcal X\tau+\tau\operatorname{div}_{\rm Haar}\mathcal X)|v|^2
                 +2\tau\langle v,\nabla_{\mathcal X}v\rangle\big]\\
  &\le \tfrac\beta2\|\tau v\|^2+
       C(1+l^2+l^6/\beta)\|v\|^2+C\beta^{-1}\|\nabla v\|^2 .
 \end{aligned}
 \tag{RD8}
\]
取 \(l\le c_G\beta^{1/4}\)，\(c_G=c_G(\epsilon)>0\) 充分小，则 \(\beta s_l^2=\beta\epsilon^2/l^2\) 支配 \(1+l^2+l^6/\beta\)，余量可任意预定。由 PF3 的 \(B\succeq-24 I\)，
\[
 \mathfrak h(v)\ge c\beta s_l^2\|v\|^2,\qquad
 E_\rho\sum_e |b_e|^2\mathbf1_{\{\tau_{x_e+y,l}\ge s_l\}}
    \le C e^{-c\beta s_l^2}\|b\|^2
       \quad (b\in\operatorname{ran}\Pi_1).
 \tag{RD9}
\]
第二式对任意预定相对偏移 \(y\) 一致，\(\Pi_1=\mathbf1_{[0,1]}(H_1)\)。具体如 WT10c–d，在 PF12 中以 \(w^x_e=e^{-\omega d(x_e,x)}\) 乘 \(\tau_{x+y,l}\) 从 \(t'\) 到 \(t'+\Delta\) 的线性坡。令 \(J(t')\) 为单位谱带向量的 \(\sum_x\|\mathbf1_{\{\tau_{x+y,l}\ge t'\}} w^x b\|^2\) 上确界。对 \(t'\ge s_l/2\)，共面权差、配置导数和 \(H_1 b\) 的配对分别至多 \(C\omega^2 J(t'),C J(t')/(\beta\Delta^2),J(t')\)，最后用 \(H_1 b\) 仍在原谱带。取小固定 \(\omega\) 和 \(\Delta=C'/(\beta s_l)\)，\(C'\) 充分大，第一式给 \(J(t'+\Delta)\le J(t')/2\)。由 \(J(0)\le C_\omega\)，迭代并只取 \(x=x_e\) 的项即得。阈值减半仍成立，预先减小 \(c_G\) 即可。最大允许半径上指数仍至少为 \(c\sqrt\beta\)。

## 3　由小作用估计得到配置距离

### 3.1　局部四范数

称 \((z,l)\) 的读数好，若 \(\tau_{z,l}<s_l\)。固定绝对小数 \(\alpha>0\)。若 \(E_{32l}(z)\le\alpha\) 且读数好，取 \(\chi\) 为一份格点权，在 \(Q_l\) 上为一，\(Q_{2l}\) 外为零，取值在 \([0,1]\)，格差至多 \(C/l\)。有
\[
 \begin{gathered}
 W=\Phi-u,\qquad
 \|u\|_{4,\Omega}\le C\epsilon/l,\quad \|u\|_{2,\Omega}\le C\epsilon,\\
 \|D(\chi W)\|_2+\|\chi W\|_4+\|\Phi\|_{4,Q_l}
           \le C(\sqrt\alpha+\epsilon)/l .
 \tag{RD10}
\]
确实，由 \(Z_S=d_U^*\Phi\) 和每边有限面数，\(N\le C\)，故第一行直接来自 RD3。小作用保证半迹为正，\(k\le|\Phi|^2\le 2k\)。在 \(Q_{2l+2}\) 内，SU6 的 \(d_U Z_S\) 已被 \(A_U u\) 抵消，Bianchi 余项 \(d_U^*d_U\Phi\) 和两步交换子给
\[
 |A_U W(x)|\le C\sum_{d(x,y)\le 3}|\Phi(y)|^2 .
 \tag{RD11}
\]
用逐边乘积式，
\[
 \|D(\chi W)\|_2^2
 =\langle A_U W,\chi^2W\rangle+
   \sum_{x,i}|\Delta_i\chi(x)|^2\langle W(x),T_iW(x)\rangle .
\]
第二项的绝对值至多 \(C(\alpha+\epsilon^2)/l^2\)。第一项在每个固定偏移上用 \(2,4,4\) Hölder，上端为
\[
 C\sqrt\alpha\bigl(\|\chi W\|_4+C(\sqrt\alpha+\epsilon)/l\bigr)\|\chi W\|_4 .
\]
把 \(\chi(x)\) 移到邻点最多付 \(C|\Phi(y)|/l\)，其四范数可用二范数上界。对 \(|\chi W|\) 用 PF54，先定 \(\alpha\) 足够小吸收，得 RD10。这里无需逐点控制整个 \(\Phi\)。

### 3.2　截短测试与分离

给 \(0<a\le a_0\)，稍后再缩小。定义
\[
 d_{z,l}(U)=\operatorname{dist}\big(U,\{V:E_{2l}(z;V)\le\eta\}\big).
 \tag{RD12}
\]
距离只计 \(E_{2l}\) 读到的正边，取积黎曼距离，\(\eta\in(0,a)\) 固定。到非空闭集的距离为一 Lipschitz，且点规变换是保持该闭集的等距。存在 \(c_d>0\) 使
\[
 \boxed{\quad E_l(z)\ge a,\quad E_{32l}(z)\le\alpha,\quad
            \tau_{z,l}<s_l\quad\Longrightarrow\quad d_{z,l}\ge c_d l .\quad}
 \tag{RD13}
\]
这里先按 \(a,\alpha\) 选小 \(\epsilon,\eta\)。证明取 \(\Gamma(x)\) 为 \(\chi W(x)\) 到欧氏闭球 \(|w|\le K_0/l^2\) 的最近点投影。它与等距搬运可交换且为压缩。由 RD10，
\[
 \|D\Gamma\|_2\le C/l,\quad \|\Gamma\|_\infty\le K_0/l^2,\quad
 \|\Gamma\|_2\le C,\quad
 \|\chi W-\Gamma\|_2^2\le l^4 K_0^{-2}\|\chi W\|_4^4\le C/K_0^2 .
 \tag{RD14}
\]
因 \(\chi\) 非负且在 \(Q_l\) 为一，
\[
 \langle\Gamma,\Phi(U)\rangle\ge a-C(\epsilon+1/K_0),\qquad
 |\langle\Gamma,\Phi(V)\rangle|\le C\sqrt\eta
      \quad(E_{2l}(z;V)\le\eta).
 \tag{RD15}
\]
取 \(K_0\) 大、\(\epsilon,\eta\) 小，使两式给差至少 \(a/2\)。将 \(V\) 在其余边取成 \(U\)，写 \(V_e=e^{v_e}U_e\)，每条边选一条最短弧。面 \(P=U_i(x)U_j(x+i)U_i(x+j)^{-1}U_j(x)^{-1}\) 的导数满足
\[
 \dot P P^{-1}=v_i(x)+T_i v_j(x)-\operatorname{Ad}_P\big(T_jv_i(x)+v_j(x)\big).
\]
取虚部时把末乘的 \(P\) 和 \(\operatorname{Ad}_P\) 换成恒等，所得恰为 \(D_i v_j-D_j v_i\)。沿同一乘积测地线的二阶导数长度至多 \((\sum_{e\in p}|v_e|)^2\)。于是
\[
 \begin{aligned}
 |\Phi_p(V)-\Phi_p(U)-(d_Uv)_p|
 &\le 3|1-P_p|\sum_{e\in p}|v_e|+2\sum_{e\in p}|v_e|^2,\\
 a/2\le|\langle\Gamma,\Phi(V)-\Phi(U)\rangle|
 &\le C\big(\|v\|_2/l+\|v\|_2^2/l^2\big).
 \end{aligned}
 \tag{RD16}
\]
线性项移差分用 RD14，第一种余项用 \(\|\Gamma\|_\infty\) 和 \(\sum |1-P_p|^2\le2\alpha\)，第二种用每边仅六面。对 \(V\) 取下确界即得 RD13。在最小尺度 \(l=l_0\)，只须 \(E_{l_0}\ge a\)。由 \(\sqrt{E_{2l_0}}=2^{-1/2}\|(1-P_p)_p\|_2\) 及四步积的 Lipschitz 界，距离至少为 \(c(\sqrt a-\sqrt\eta)\)。缩小固定的 \(c_d\) 可同时涵盖此例。

### 3.3　两个方向的找盒

以下 \(l\) 在 \(l_0,2l_0,\ldots\) 上取值，中心取全部格点。先定 \(\alpha\)，取 \(N_0\) 使 \(Q_{32l}\) 可由 \(N_0\) 个半径 \(l/2\)、中心在原盒内的盒覆盖，例如 \(N_0=130^4\)。选 \(a\le\min(a_0,\alpha/(2N_0))\)，再依 RD13 选常数。所有推论只要求所用读数好。

* 若 \(E_l(z)\ge a\)，则有 \(l'\le l,\ d(z,y)\le64l\) 且 \(d_{y,l'}\ge c_d l'\)。外层小用 RD13，外层大则由覆盖找 \(E_{l/2}\ge a\) 的子盒，直到成功或到 \(l_0\)。移动距离不超过 \(32(l+l/2+\cdots)\)。
* 取充分大固定二次幂 \(M\ge64\)。若 \(d_{z,l}>0\)，则 \(E_{2l}(z)>\eta\)。若 \(E_{Ml}(z)\le\alpha\)，用 \(l''=Ml/32\) 的 RD10 得
  \[
    E_{2l}(z)\le C l^2 \|\Phi\|_{4,Q_{l''}}^2
      \le C(\alpha+\epsilon^2)/M^2 <\eta .
  \]
  矛盾。故 \(E_{Ml}(z)>\alpha\)，再用上一条。

合记为
\[
 \begin{array}{ll}
 E_l(z)\ge a &\Longrightarrow
   \exists\,(y,l'):\ d_{y,l'}\ge c_d l',\quad l'\le l,\quad d(y,z)\le64l,\\
 d_{z,l}>0 &\Longrightarrow
   \exists\,(y,l'):\ d_{y,l'}\ge c_d l',\quad l'\le Ml,\quad d(y,z)\le C_1l,
 \end{array}\qquad C_1=64M .
 \tag{RD17}
\]
第二条只在有 \(Ml\) 可用时调用。两条均只需要以距 \(z\) 至多 \(C_1l\) 的点为中心、半径参数不超过各自 \(l\) 或 \(Ml\) 的 RD3 读数。

## 4　半径 \(q\le c\beta^{1/4}\) 的两种大偏差

### 4.1　普通概率只降低一部分电面系数

在 RI15 改用 PF38 的半系数版本。令
\(K_b(X,Y)=\exp[-b(1-X\cdot Y)]\) 在单位 \(S^3\) 概率面积元上作积分算子，\(c_b=K_b1\)。对固定 \(0<\lambda<1\)，有
\[
 0\preceq K_{\lambda b}\preceq (c_{\lambda b}/c_b)K_b
           \preceq C_\lambda K_b .
 \tag{RD18}
\]
给出证明以明确正序方向。对次数 \(j\) 的齐次调和多项式，球面卷积 \(K_b\) 的乘子为
\[
  e^{-b}\sum_{k\ge0}\frac{(b/2)^{j+2k}}{k!(j+k+1)!}
   =2e^{-b} I_{j+1}(b)/b,\qquad
  I_m(b)=\sum_{k\ge0}\frac{(b/2)^{m+2k}}{k!(m+k)!}.
\]
确实若 \(Z\) 是四维标准高斯，配方和平移调和平均给
\(E[e^{bX\cdot Z}P_j(Z)]=e^{b^2/2}b^j P_j(X)\)，\(|X|=1\)。比较各次幂，用 \(E|Z|^{2j+2k}=2^{j+k}(j+k+1)!\) 即得。球面调和多项式总张成稠密，由多项式的齐次调和分解及球面上多项式稠密可见。级数逐项求导与积分给
\[
 \frac{I_{m+1}(b)}{I_m(b)}
 =\frac d{db}\log\frac{I_m(b)}{b^m},\qquad
 \frac{I_m(b)}{b^m}=C_m\int_{-1}^1 e^{bt}(1-t^2)^{m-1/2}\,dt .
\]
后一式展开偶次幂取 Beta 积分即可。前一比值随 \(b\) 递增，因为其导数为右侧倾斜概率的方差。故 \(I_m(\lambda b)/I_m(b)\) 随 \(m\ge1\) 递减，最大乘子比在常数根。最后 \(c_b\asymp(1+b)^{-3/2}\) 由密度 \(C\sqrt{1-t^2}\) 在 \(t=1\) 附近直接积分得到。

对含同一轴的一组面 \(J\)，沿用 PF38 的逐步张量积、Gauss 压缩和磁权共轭。将指定电核换成 \(K_{\beta/2}\)，每步按 RD18 至多放大 \(C^{|J_{\rm step}|}\)。各步迹积用次数 \(L\) 的 Schatten Hölder 和正算子本征值单调性，再除以未改的整圈迹，得到
\[
 E_\rho\exp\!\big(\tfrac\beta2\sum_{p\in J} k_p\big)\le C^{|J|}.
 \tag{RD19}
\]
这里只用了原 Wilson 圆的完整迹。给定下节的最大二进尺度 \(q_n\)，记
\(\mathcal K=\{\exists z:E_{2Hq_n}(z)>K\}\)。分四组并取并集，
\[
 \rho(\mathcal K)\le C L^4\exp(-\beta K/8+C_H q_n^4)
                 \le e^{-(2C_*+10)\beta}.
 \tag{RD20}
\]
先按 \(\log L/\beta,C_*\) 选 \(K\) 充分大，再选固定 \(H\)，最后取 \(q_n\le c_*\beta^{1/4}\) 中的 \(c_*\) 足够小。这个普通概率只在积分时使用。

### 4.2　给定外壁，在体积项中抵消球帽幂次

对任意二进 \(q\le q_n\) 及中心 \(z\)，令
\[
 \mathcal E_{q,z}=\{E_{2q}(z)>\eta,\ E_{2Hq}(z)<2K\},\qquad
 D'=D_{Hq}(z).
\]
将 \(H\) 取成充分大的固定整数。由 RI16、PF47–50，在 \(10q\) 到 \(Hq-2\) 中有一壁，其半径乘壁面弦长平方和至多 \(CK/\log(H/12)\)。固定壁重填能使盒内面价小于 \(\eta/2\)。因此在 \(\mathcal E_{q,z}\) 上
\[
 S_{D'}\le 2K,\qquad S_{D'}-S_{\min}\ge h=\eta/2 ,
 \tag{RD21}
\]
其中 \(S_{D'}\) 是所有触及 \(D'\) 的面价之和，\(S_{\min}\) 为给定外部后的最小值。第一式用触及 \(D'\) 的面基点距 \(z\) 至多 \(Hq+1\)。若 \(S_{\min}>2K\)，该条件事件为空。

记盒每轴顶点数为 \(m=2Hq+1\)，内部读边数 \(d'=4(m-1)m^3\)。在所有严格内点沿第一轴向正端取出一根边，共 \(g=(m-2)^4\) 根，构成终止于壁的森林。给定这些边，可用壁上恒为一的点规使它们同时为一，且未固定的内边仍是乘积 Haar。外边均不动。条件作用极小值也可在这份规中达到。在其余 \(d'-g\) 根边上取半径 \(\beta^{-1/2}\) 的积球，极小处一阶导数消失，用 PF3 的 Hessian 上端 \(24\)，得
\[
  \int e^{-\beta S_{D'}}\,dU_{D'}
   \ge e^{-\beta S_{\min}-C(d'-g)}\beta^{-3(d'-g)/2}.
 \tag{RD22}
\]
分子另选固定 \(0<\lambda\le h/[2(2K+h)]\)。在 RD21 的事件上先提出 \(e^{-(1-\lambda)\beta(S_{\min}+h)}\)，剩余 \(e^{-\lambda\beta S_{D'}}\) 只留盒内含第一轴的全部面。给定第一轴所有边和最下层横边，从最上层向下积分各层横边。每根当时只出现于一张尚未积分的面中，积分得 \(c_{\lambda\beta}\)。所以
\[
 \begin{gathered}
 N_1=3(m-1)^2m^2,\qquad
 \int e^{-\lambda\beta S_{D'}}\,dU_{D'}
       \le c_{\lambda\beta}^{N_1}\le(C_\lambda\beta^{-3/2})^{N_1},\\
 d'-g-N_1=10m^3-27m^2+32m-16 .
 \end{gathered}
 \tag{RD23}
\]
分子和分母可分别选积分顺序。因为 \((1-\lambda)h-\lambda S_{\min}\ge h/2\)，相除给
\[
 \boxed{\quad
 \rho(\mathcal E_{q,z}\mid U_{(D')^c})
 \le \exp[-\beta h/2+C_\lambda m^4+C m^3\log\beta]\le e^{-c\beta}.
 \quad}
 \tag{RD24}
\]
缩小 \(c_*\) 使 \(C_\lambda m^4\) 在最大盒仍至多 \(\beta h/8\)。壁上的 \(m^3\log\beta=o(\beta)\) 一致成立。这里保留了给定外壁的 \(S_{\min}\)，并使用事件自己的 \(2K\) 上端。普通概率 RD20 无法代替这一步。

## 5　盒分数及其最大项导数

取二进 \(q\ge l_0\)，大盒半径参数 \(R'\ge A q\)，固定 \(A\) 大于 \(100(1+H+C_1+M)\)。对中心 \(x\) 用 \(D=D_{6R'}(x)\)。定义
\[
 \begin{gathered}
 \pi_x(z)=\min(1,(d(z,x)-3R')_+/R'),\qquad
 b_z^{\rm cap}=\psi(E_{2Hq}(z)),\qquad
 \theta_l=2C_1 l/R',\\
 A_D=\max_{\substack{d(x,z)\le4R'\\ l_0\le l\le q,\ l/l_0\ \text{为二次幂}}}
   \left[b_z^{\rm cap}\,u_l\!\left(\frac{d_{z,l}}{c_d l}\right)-\pi_x(z)\right]_+ .
 \end{gathered}
 \tag{RD25}
\]
\(\psi\) 在 \(K\) 以下为一、\(2K\) 以上为零，光滑、单减、取值于 \([0,1]\)。\(u_l\) 线性连接 \((0,0),(1/2,1-\theta_l),(1,1)\)，其后恒一。全部分数只读 \(D\) 内边。若 \(A_D>0\)，则有某个 \(\mathcal E_{q,z}\) 发生。因 \(D_{Hq}(z)\subset D\)，对 RD24 再取条件期望，对至多多项式个 \(z\) 取并，得到
\[
 E_D\mathbf1_{\{A_D>0\}}\le e^{-c\beta}.
 \tag{RD26}
\]
这里 \(E_D\) 表示 RI5 的外壁条件期望，\(E_l(z)\) 始终表示面价。

令 \(\mathcal F_D\) 为 \(\mathcal K\) 或距 \(x\) 在 \(5R'\) 内、尺度至多 \(q_n\) 的某一所需 RD3 读数超过或等于 \(s_l\)。检验时只需对应中心的读数，允许 \(\mathcal F_D\) 本身读到 \(D\) 之外。它不进入 RD25。对 \(\mathcal F_D^c\) 称此盒好。有
\[
 |\nabla A_D|\le C_D/q\ \text{在好盒上},\qquad
 |\nabla A_D|\le C\ \text{在所有场上}.
 \tag{RD27}
\]
第二式在 \(b_z^{\rm cap}\) 的过渡区用 \(|d E_{2Hq}|^2\le C E_{2Hq}\) 即可。第一式取任一正的最大项。若 \(Ml>q\)，其导数至多 \(2/(c_d l)\le 2M/(c_d q)\)。若 \(Ml\le q\)，因 \(d_{z,l}>0\)，由 RD17 第二条可找到 \(l'\le Ml\) 且 \(d(y,z)\le C_1 l\) 的满分锚。它用到的读数均在 \(5R'\) 以内，好盒上所有相关的 \(b_z^{\rm cap}\) 均为一。和这个锚比较得
\[
 1-u_l\bigl(d_{z,l}/(c_d l)\bigr)
       \le \pi_x(y)-\pi_x(z)\le C_1l/R'=\theta_l/2 .
 \tag{RD28}
\]
若 \(y\) 落在 \(4R'\) 之外，\(\pi_x(y)=1\)，用最大项为正也给同一比较。故只可能用到 \(u_l\) 的末段或常值段，导数至多 \(2\theta_l/(c_d l)=4C_1/(c_d R')\)。可取 \(C_D=(2M+4C_1)/c_d\)。有限个 Lipschitz 函数的最大值仍是 Lipschitz，几乎处处同时可微，在同值集上各活跃函数的弱导数几乎处处一致。零集上导数几乎处处为零。故并列最大、距离的切割轨迹及分段线性拐点都不会加上锚数因子。RI9 只需一阶弱乘积式。

下面每档各轴按长度 \(R'\) 至 \(2R'\) 分块，取整数中心使块内每个点距中心至多 \(R'\)。内部和一格外部在同一档均有界重叠。若第一档 \(q_0\ge8r,\ R_0\ge R\)，块内根 \(e\in\mathcal B_R(r,a_0)\) 且盒好，则由见证格点的 \(E_{q_0}\ge a\) 及 RD17 第一条，有满分锚在 \(3R_0\) 内，故 \(A_D=1\)。

还有一个跨档比较。若下一档参数为 \(Mq,MR'\)，在 \(\mathcal F_D^c\) 上，
\[
 A_D>0,\ e\in D
    \quad\Longrightarrow\quad
 A_{D^+(e)}=1 ,
 \tag{RD29}
\]
其中 \(D^+(e)\) 是下一档按 \(x_e\) 所在块选定的大盒。确实这次 RD17 第二条允许 \(Ml\le Mq\)，全部所需读数中心仍在距旧中心 \(5R'\) 内。所得满分锚距新中心至多
\(MR'+6R'+4R'+C_1q\le3MR'\)。新锚的上端截断由 \(\mathcal K^c\) 保证。没有要求整个新盒均好，也没有要求新旧网格嵌套。

## 6　相邻尺度求和和最外档的时间导数

### 6.1　常数和选择权

取 \(B_*=6P+10,\ p=B_*\log\beta,\ \delta=e^{-p}\)，令
\[
 \begin{gathered}
 q_0=\text{不小于 }\max(l_0,8r,\sqrt{T/\beta})\text{ 的最小二次幂},\qquad
 R_0=\lceil A(R+q_0)\rceil,\\
 q_i=M^i q_0,\quad R_i=M^i R_0,\quad w_i=M^{-4i},\qquad
 n=\min\{i\ge0:q_i^2\ge C_2 pT/\beta\},\qquad C_2\ge32 C_D^2 .
 \end{gathered}
 \tag{RD30}
\]
固定 \(A,C_2\) 后有 \(R_0^2\asymp D_*^2\)，\(M^n\le C\sqrt p\)，
\(q_n\le\max(q_0,M\sqrt{C_2pT/\beta})\)。这里 \(n=0\) 也允许。先按 §3 选 \(\alpha,a,\epsilon,\eta,c_d,M\)，再选 \(K,H\) 和 RD9、20、24 共用的 \(c_*\le c_G\)。最后取 RD2 的 \(c_r,c_t\) 足够小，使 \(q_n\le c_*\beta^{1/4}\)。所有读数、盒和位置枚举均为固定多项式规模或按根作固定多项式个相对偏移。大盒半径远小于 \(L/16\)。在 RD1 改用更大的固定支撑时，相应增大 \(8\) 和减小 \(c_r\) 即可。

各档用 RD25 的 \(A_D\)，在 \(0\le t\le2T\) 取
\[
 \begin{aligned}
 h_D&=\delta+(1-\delta)A_D^2 &&(i<n),\\
 h_D(t)&=\exp[-p_t(1-A_D)^2],\quad
 p_t=p(1+t/(2T)) &&(i=n).
 \end{aligned}
 \tag{RD31}
\]
令 \(\delta_i(t)\) 为 \(A_D=0\) 时的值，前各档为 \(\delta\)，末档为 \(e^{-p_t}\in[\delta^2,\delta]\)。由 RD26，**给定任意外壁**有
\[
 \begin{split}
 \delta_i(t)\le Z_D=E_D h_D&\le \delta_i(t)+e^{-c\beta}\le2\delta_i(t),\\
 E_D h_D^2&\le\delta_i(t)^2+e^{-c\beta}\le2\delta_i(t)^2,\qquad
 \frac{E_D h_D^2}{Z_D}\le2\delta_i(t)\le2\delta .
 \end{split}
 \tag{RD32}
\]
末档的分母下端用的是该时刻自己的基值。若只取 \(Z_D\ge\delta^2\) 再把分子放大到 \(C\delta^2\)，RI12 所需的节省就会消失。

### 6.2　时变条件方差

定义 \(V_i,Y_i,Z_i\) 如 RI5–8，例外取 \(\mathcal F_D\)，各量加权求和记为 \(V=\sum w_iV_i,\ Y=\sum w_iY_i,\ Z=\sum w_i Z_i\)。这里 \(Y\) 是 RI8 的实数，与 §2 的局部向量依上下文区分。由 RI2、6，
\[
 V(0)\le C\sum_i w_i R_i^2\le C R_0^2,\qquad
 \sum_i w_i R_i^3\le C R_0^3 .
 \tag{RD33}
\]
写 \(g_D=f_t-m_D(f_t)\)。对 \(V(t)\) 微分时，\(\partial_t m_D(f_t)\) 包含分母的导数，但因 \(E_D[h_Dg_D]=0\) 整项消失。用 RI6 的自伴性和热方程得
\[
 V'=\sum_{i,D}w_i E_\rho[(\partial_t h_D)|g_D|^2]
       -2\sum_{i,D}w_i\langle b_t,\mathcal D L_D f_t\rangle .
 \tag{RD34}
\]
固定 \(t>0\)，在配置外部求导仍须用 RI10 的协方差。\(h_D\) 只读内边，故外部导数不再碰 \(h_D\)。RI11–12、RD32–33 给外部贡献的上端
\(C\sqrt{\beta R_0^3\delta V}\|b_t\|\)，这里已去掉非正的带权外部梯度方差。内部贡献为 \(-2Y\) 和导数交叉项
\[
 -2\sum_{i,D}w_i E_\rho
       \langle(b_t)_D,(\mathcal D h_D)g_D\rangle .
 \tag{RD35}
\]

在好盒上，前各档有
\[
 \begin{aligned}
 \sum_{i<n,D} w_i E_\rho\mathbf1_{\mathcal F_D^c}
       \frac{|\mathcal D h_D|^2}{h_D}|(b_t)_D|^2
 &\le C\sum_{i<n}\frac{w_i}{\beta q_i^2}Y_{i+1}
 \le \frac{C}{\beta q_0^2}Y .
 \end{aligned}
 \tag{RD36}
\]
第一步用 \(|\nabla h_D|^2/h_D\le4|\nabla A_D|^2\mathbf1_{\{A_D>0\}}\)、RD27、29。每根在旧档仅被有界次计入，下一档都选同一个 \(D^+(e)\)。第二步用 \(w_i/w_{i+1}=M^4\) 固定。故这部分 RD35 的绝对值由 Cauchy 和 Young 至多为 \(Y/2+C V/(\beta q_0^2)\)，其中 \(Y\) 取全和。

在最外档好盒上逐场使用
\[
 \begin{split}
 2|\langle(b_t)_D,(\mathcal D h_D)g_D\rangle|
 &\le h_D|(b_t)_D|^2+\frac{|\mathcal D h_D|^2}{h_D}|g_D|^2,\\
 \frac{|\mathcal D h_D|^2}{h_D}
 &\le \frac{4C_D^2p_t^2}{\beta q_n^2}(1-A_D)^2h_D
 \le \frac p{2T}(1-A_D)^2h_D=-\partial_t h_D .
 \end{split}
 \tag{RD37}
\]
这里用了 \(p_t\le2p\) 和 RD30。最后一项由 RD34 第一项恰好支付。若把末档固定成 RI18 型的 \(e^{-p(1-A_D)}\)，同样推导需 \(q_n^2\gtrsim p^2 T/\beta\)，因而在 \(q_n\lesssim\beta^{1/4}\) 下只给 \(T\lesssim\beta^{3/2}/\log^2\beta\)。RD37 节省一份对数，且只微分一次时间。

例外上仍有 \(|\mathcal D h_D|^2/h_D\le Cp^2/\beta\)。用一次 Cauchy 及 \(\partial_t h_D\le0\)，合并各项得
\[
 V'+\tfrac12 Y\le C(\beta q_0^2)^{-1} V
    + C\sqrt V\left(p\beta^{-1/2}\sqrt Z+
                       \sqrt{\beta R_0^3\delta}\,\|b_t\|\right).
 \tag{RD38}
\]
这里没有把 \(w_i\) 的重叠改成档数，也没有对时变归一化假设单调性。

### 6.3　先合并例外，再对热尾取范数

所有 \(t\ge0\) 有
\[
 Z(t)\le C(e^{-c\sqrt\beta}+e^{-2t}) .
 \tag{RD39}
\]
对 \(\mathcal K\) 用 RD20 和 PF36 的一步热梯度上端，\(t\ge1\) 给 \(Ce^{-c\beta}\)，此前用 \(\|b_t\|\le C\) 即可。对其余读数，固定根在所有相关盒中所碰到的中心相对偏移都在 \(12 R_n\) 内，用到的二进尺度至多 \(q_n\)。先在 \(\Pi_1 b_t\) 上按多项式个偏移和尺度用 RD9，得 \(Ce^{-c\sqrt\beta}\)。把所有相对偏移的并集作为一份根事件，在 \((1-\Pi_1)b_t\) 上只付一次 \(C\|(1-\Pi_1)b_t\|^2\le Ce^{-2t}\)。两次求和都用每档有界重叠及 \(\sum w_i\le C\)。分开计 \(\mathcal K\) 是为了能在该项直接用未截热梯度的上确界。

由 \(T\le\beta^P,\ R_0\le C\beta^P\) 和 \(B_*=6P+10\)，
\[
 \int_0^{2T}\left(p\beta^{-1/2}\sqrt{Z(t)}
                +\sqrt{\beta R_0^3\delta}\,\|b_t\|\right)\,dt
 \le C p\beta^{-1/2}(1+Te^{-c\sqrt\beta})
       +CT\sqrt{\beta R_0^3\delta}=o(1).
 \tag{RD40}
\]
因 \(T/(\beta q_0^2)\le1\)，对 RD38 按 RI13 积分，得 \(\int_0^{2T}Y\le C R_0^2\)。未光滑初值可先从正时间起算，在有限格由强连续性取限。§5 的第一档覆盖给 \(I(t)\le Y(t)+Z(t)\)，且 \(\int_0^{2T} Z\le C\)，所以得到 RD2 第一式。

### 6.4　沿复时间射线积分，去掉定点对数

令 \(z=te^{i\theta},\ |\theta|\le\pi/6\)，在复化的 Hilbert 空间取 \(f_z=e^{-zH_0}f,\ b_z=\mathcal D f_z=e^{-zH_1}b_0\)。选择权 RD31 仍取实半径参数 \(t\)。用 \(\mathcal P\) 表示 RD1 的固定根事件正交投影。先证明
\[
 \sup_{|\theta|\le\pi/6}\int_0^{2T}\|\mathcal P b_{te^{i\theta}}\|^2\,dt
          \le C D_*^2 .
 \tag{RD40a}
\]
关键是 \(\mathcal K\) 的普通概率在这里须另行补证。在 \(\operatorname{Re}z>0\)，函数 \(F(z)=\mathbf1_{\mathcal K}e^{-zH_1}b_0\) 解析，范数至多 \(C\)。对实 \(z\ge1\)，RD20 和 PF36 给 \(\|F(z)\|\le Ce^{-c\beta}\)。在 \(0\le\operatorname{Im}w\le\pi/2\) 的条带上对 \(F(1+e^w)\) 配任一单位向量用三线引理，另一条带边只需 \(C\)。负角用下方条带。故
\[
 \|F(1+\rho'e^{i\varphi})\|
       \le C e^{-c\beta(1-2|\varphi|/\pi)}
       \qquad(\rho'>0,\ |\varphi|\le\pi/2).
 \tag{RD40b}
\]
当 \(t\ge4\)，\(\operatorname{Re}(z-1)\ge t/2,\ |\operatorname{Im}(z-1)|\le t/2\)，因此有指数小量。前四个时间单位直接用范数界。读数事件的 RD9 可分别用于实部和虚部，谱带外统一付 \(Ce^{-2t\cos\theta}\)。综上，射线版 RD39 右侧可换成 \(C(e^{-c\sqrt\beta}+e^{-\sqrt3 t})\)，RD40 不变。这里没有在复时间使用 Markov 核的上确界收缩。

用 \(f_z,b_z\) 定义射线上的 \(V,Y,Z\)，内积取第一变量线性。RD34 的第二项换成
\[
  -2\operatorname{Re}\!\left[e^{i\theta}
       \sum_{i,D} w_i\langle b_z,\mathcal D L_D f_z\rangle\right].
\]
内部主项和外部梯度方差都是实数，分别给 \(-2\cos\theta\,Y\) 和非正项。RI10 的外壁协方差、RD35 的交叉项均按模长上界，故 RD36 和 RD37 仍分别花费至多 \(Y/2\) 和 \(Y\) 加原来的余项。时间导数项原样保留。因 \(2\cos\theta-3/2\ge\sqrt3-3/2>1/5\)，RD38 左端可保留 \(V'+Y/5\)。同样积分即得 RD40a。

对 \(s\in[T/2,3T/2]\)，圆盘 \(|z-s|<T/8\) 完全落在 RD40a 的扇形内。按面积积分，极坐标的半径因子最多 \(2T\)。对解析函数 \(\mathcal P b_z\) 在该盘逐次幂正交积分，任何固定整数 \(k\ge0\) 均得
\[
 \begin{split}
 \|T^k\mathcal P H_1^k b_s\|^2
 &\le \frac{(k+1)(k!)^2\,8^{2k+2}}{\pi T^2}
       \int_{|z-s|<T/8}\|\mathcal P b_z\|^2\,d{\rm area}(z)
 \le C_k D_*^2/T,\\
 E_\rho\sum_{e\in\mathcal B_R}
       \sup_{T/2\le s\le3T/2}|(T^kH_1^k b_s)_e|^2
 &\le C_k D_*^2/T .
 \end{split}
 \tag{RD40c}
\]
第一行 \(k=0,\ s=T\) 即 RD2 第二式。第二行用一维区间上的 \(\sup |v|^2\le C T^{-1}\int (|v|^2+T^2|v'|^2)\)，逐场逐根再积分，调用第一行的 \(k,k+1\) 两次。正时间有限格热流可用光滑版本。该最大值仍在同一批原场上。只看实轴的 RI21–22 仍给原来的较弱结论。

同理，在 RI3 的范围内可直接把 RI9–20 延到这些射线。RI9 的 \(2\sqrt{\kappa VY}\le Y+\kappa V\) 只花一份 \(Y\)，余量至少 \(2\cos\theta-1>0\)。RI15 的全场异常用 RD40b，PF13 的根尾和谱带外误差按 RD39 同样分开。由此 RI21 的右侧可直接取 \(CR^2/T\)，RI23 两行的 \(\log\beta\) 也可去掉，因其中 \(C\beta^{-1/3}\log^2\beta\le C\beta/T\)。该推论不需要 RD3–37 的改进半径。

## 7　乘子与同一预定时间的原梯度

这里 \(T\ge\log^2\beta\)，并要求 \(f\) 点规不变以便控制格点散度。取 \(q=q_0,\ R'=R_0\)。在每个根顶点 \(x\) 同时读四根正出边，先把 RD25 的 \(b_z^{\rm cap}\) 恒取一，称所得分数为 \(A_x^0\)。另取光滑单增 \(\vartheta\) 在 \([0,1/2]\) 上为零、在 \([1,\infty)\) 上为一，令
\[
 W_x=\max\left\{A_x^0,\
 \max_{z,l\le q}\big[\vartheta(\tau_{z,l}/s_l)-\pi_x(z)\big]_+\right\},
 \qquad \zeta_x=1-W_x .
 \tag{RD41}
\]
第二个最大值按 RD25 的全部中心和二进尺度取。\(W\) 只作格乘子，故无需给定外壁下的稀有性。若 \(d(x,z)\le R\) 且 \(E_{4r}(z)\ge a_0\)，则 RD17 第一条给 \(3R_0\) 内一个满分距离锚，或者所用读数有一份超阈值并在 \(3R_0\) 内。两种情形都给 \(W_x=1\)。因此 \(\zeta_x>0\) 严格推出该邻域没有 RD1 的见证。距离和读数的点规不变性、遍历全部中心以及半径只看相对位置给出共同的点规及平移对称性。

令 \(\mathcal A_x\) 表示 \(6R_0\) 内某个中心有 \(E_{2q}>\eta\) 或某个所用读数达到 \(s_l/2\)，其中仅读数的事件记为 \(\mathcal F_x^0\)。对相隔至多两格的 \(x,x'\)，
\[
 \begin{gathered}
 0\le W_x\le \mathbf1_{\mathcal A_x},\qquad
 |W_x-W_{x'}|\le (2/R_0)\mathbf1_{\mathcal A_x\cap\mathcal A_{x'}},\\
 |\nabla W_x|^2\le C/q^2+C q^2\mathbf1_{\mathcal F_x^0}.
 \tag{RD42}
\]
空间比较把所有零贡献锚也列入，取最大只用 \(\pi\) 的格差。若两值不同，有一份正项，其中心距两端均不超过 \(6R_0\)。配置比较用 RD27–28 及 \(|\nabla\tau|\le C\)。因为去掉了上端截断，RD27 在这里无需 \(\mathcal K^c\)。若还要给定邻域中逐边力 \(|d_g S|\le 2s\)，可按同一方式并入 \(\vartheta(|d_gS|/(2s))-\pi_x(x_g)\) 的正部，取 \(s=\log\beta/\sqrt\beta\)。此时 RD42 最后一个 \(q^2\) 改为 \(q^2+s^{-2}\)，相应力例外由 PF13 支付。

记 \(J(t)=E_\rho\sum_e\mathbf1_{\mathcal A_{x_e}}|b_{t,e}|^2\)。RD2 对扩大后的固定几何和阈值 \(\eta\) 仍适用，必要时一开始即为这第二次应用缩小 \(c_r,c_t\)。具体地，\(2q_0\le C(r+\sqrt{T/\beta}+1)\)，而 \(\sqrt{T/\beta}=O(\beta^{1/4}/\sqrt{\log\beta})\)。第二次只调用 RD2 的证明，不再调用本节，故只有两套固定常数。由 RD9、39、40c，
\[
 \int_T^{2T}J(t)\,dt\le C R_0^2,\qquad
 J(T)\le C R_0^2/T .
 \tag{RD43}
\]
对 \(\zeta b_t\) 用 SV7。乘 \(\beta\) 后，配置导数项至多 \(C/q^2\) 加任意固定负幂，因 \(t\ge T\ge\log^2\beta\)。异边项由 RD42 及共面度上端至多 \(C\beta J(t)/R_0^2\)。格点散度从八边各项中先扣同一个 \(\zeta_x\)，原梯度的 \(\delta_U b_t=0\)，剩余也由同一项支付。用 \(\|H_1 b_t\|\le C/t,\ 1/q^2\le\beta/T\)，得到
\[
 \boxed{\begin{aligned}
 E_\rho\sum_e W_{x_e}|b_{T,e}|^2&\le C D_*^2/T,\\
 \beta\mathfrak h(\zeta b_T)+\beta\|\delta_U(\zeta b_T)\|^2
             &\le C\beta/T .
 \end{aligned}}
 \tag{RD44}
\]
其中 \(\delta_U\) 是 RI23 的格点散度。对预先指定的固定有限组半径和阈值可取任一共同允许的 \(T\)。若用同一幅乘子 \(\prod_j\zeta_j\)，其亏量至多各亏量之和，空间差或配置梯度平方至多份数乘各自平方和，故首行相加，第二行仍为 \(C\beta/T\)。这给出 RI23 的共同表版本。结论在整表平方和中成立，可事后作列收缩。它没有给出未截一形式的全 Hessian 一致上端。

### 7.1　同一端点窗口的未截梯度

特别地，取 \(r=\lfloor c_r\beta^{1/4}\rfloor,\ T=c_t\beta^{3/2}/\log\beta\)。在 \(R=\lfloor A'\sqrt{\beta/\log\beta}\rfloor\) 上，RD2 给 \(I_R(T)\le C_{A'}\beta^{-1/2}\)。在 \(R=r\) 上有 \(I_r(T)\le C\log\beta/\beta\)。这两项可直接送入 RI24–25，前者允许把 RI27 的空间半径取到此处的 \(R\)，后者在原半径只付一份对数。这里 \(A'>0\) 固定，\(I_R\) 用 RI24 的记号。

还有一份同窗结论。固定 \(k\ge0\)，写 \(b^{[k]}_s=T^k H_1^k b_s\)，\(s\in\mathcal I=[T/2,3T/2]\)。它仍是点规不变标量的精确梯度，谱定理给 \(\|b^{[k]}_s\|\le C_k,\ \mathfrak h(b^{[k]}_s)\le C_k/T\)。对 \(k,k+1\) 用 RD40c 和 RI24 的齐次版本，再用逐场一维区间估计。因 \(T\partial_s b^{[k]}_s=-b^{[k+1]}_s\)，对充分小的固定 \(a_0\) 可得
\[
 \boxed{\quad
 E_\rho\sum_e\sup_{s\in\mathcal I}
 \left(\beta^{-1}|\nabla b^{[k]}_{s,e}|^2
       + |(D b^{[k]}_s)_e|^2
       + \sum_{p\ni e}|1-P_p|\,|b^{[k]}_{s,e}|^2\right)
       \le C_k\beta^{-1/2} .
 \quad}
 \tag{RD45}
\]
这里 \(D\) 为所有格上协变差分，\(\nabla\) 为原配置联络，二者均不随 \(s\) 改变。求导在选 \(s\) 以前完成。RD45 也适用于各实列分别取时间上确界再相加，因为一维估计可先逐列作。

### 7.2　按距坏盒的距离分配速度

仍用 §7.1 的 \(r,T\)。给定场，记 \(d_e\) 为边起点到最近一个 \(E_{4r}(z)\ge a_0\) 的格点的距离，没有这样的格点时取无穷。取预定的非负不增序列 \(F(j)\)，\(F(\infty)=0\)，\(\lim_{j\to\infty}F(j)=0\)。写
\[
 \Delta_j=F(j)-F(j+1),\qquad
 \mathcal C(F)=r^2 F(0)+\sum_{j=1}^\infty j F(j).
\]
由 \(F(d_e)=\sum_{j\ge0}\Delta_j\mathbf1_{\{d_e\le j\}}\)，以及 RD40c 的常数对 \(R\) 一致，
\[
 E_\rho\sum_e F(d_e)\sup_{s\in\mathcal I}|b^{[k]}_{s,e}|^2
 \le \frac{C_k}{T}\sum_{j\ge0}\Delta_j(r^2+j^2)
 \le \frac{C_k'}{T}\mathcal C(F).
 \tag{RD46}
\]
对 \(j=0\) 可用 \(R=1\)。当 \(j\ge\sqrt T\) 时用 \(\|b^{[k]}_s\|\le C_k\) 和同一维区间估计，因而无需对超出多项式的半径应用 RD2。末步用 \(\sum_{j\ge1}j^2\Delta_j=\sum_{j\ge1}(2j-1)F(j)\)，由非负求和可证。

只要 \(\mathcal C(F)\le C\beta/\log\beta\)，RI30 的第一种附加速度型就可用 \(A_U+\operatorname{diag}_e(F(d_e))\) 作上端。确实 RD46 的 \(k=0\) 给 \(C/\sqrt\beta\)，格差项用 RD45，复合标量 \(\phi\) 时每列的有界乘子于全格相同。于是 RI30–32 在其原有平衡与重复核条件下仍成立。可取固定 \(\delta_0>0\) 及
\[
 F(j)=\mathbf1_{\{j\le A'\sqrt{\beta/\log\beta}\}}
      +\frac{\sqrt\beta}{\log\beta}(1+j/r)^{-2-\delta_0}.
 \tag{RD47}
\]
前项的 \(\mathcal C\) 为 \(O_{A'}(\beta/\log\beta)\)，后项用 \(\sum j(1+j/r)^{-2-\delta_0}\le C_{\delta_0}r^2\)。故在最内一圈可把协方差上端中的坏盒系数增至 \(\sqrt\beta/\log\beta\) 阶。给定非光滑的分数只是对已有速度的型上界，此处未从任意 \(F\) 构造保平衡的运动。若把后项指数改成二，在 \(r\) 到 \(\sqrt T\) 间用同一证明还需一份对数，不能以可求和的常数代替调和和。

## 8　边界与离线复算

* RD13 需整盒读数。一个固定小盒的弦长 Lipschitz 界只给常数距离，无法在所有尺度产生 \(cl\)。若 \(E_{32l}\) 过大，先按 RD17 下降。RD25 对最大项的比较使用了相邻中心，单独在任意一个小尺度上微分会把 \(1/q\) 放大为 \(1/l\)。
* RD18 比较改变一部分系数后的电核。直接改成均匀核时常数根比为 \(c_\beta^{-1}\asymp\beta^{3/2}\)。RD23 的条件积分若不给严格内点选规，差额就含 \(m^4\) 项。同样，若末档漏乘 \((1-A_D)^2\) 或取递增的时间权，RD37 不再有对应的负项。最大时间尚有一份 \(\log\beta\) 损失。
* 本目录执行 `python3 -I -B distance.py`，使用 Python 标准库和 NumPy，单线程，离线且不写盘。脚本核对四维非交换格上的 Green 读数、配置导数、截短对偶估计，电核比较和选规计数，分数、时间权、跨档求和、复射线方差、圆盘正交积分及距离权计费。它也给出复相位取反、把实轴小量照搬到复时间的失败对照。数值测试只核对有限格代数和指数预算。RD2、44–47 的极限和常数选择由上文证明给出。
