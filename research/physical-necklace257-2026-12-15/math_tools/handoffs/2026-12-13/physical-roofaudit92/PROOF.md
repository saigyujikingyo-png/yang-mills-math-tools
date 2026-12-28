# 全形状接触、复热时间和实谱反演

本文按 [ROOF](../physical-spectral92/ROOF.md) 与 [TRIANGLE](../physical-spectral92/TRIANGLE.md) 的行序复核。实表和原相的接口在 [INPUT](INPUT.md)。以被测立方边长为单位，长度除以 \(T\)，能量乘以 \(T\)。\(m\) 只在表已经选好以后作为参数，所有 \(o(1)\) 指其他常数固定后 \(m\) 充分大，并对所用紧参数及形状一致。即使重启后改变长度单位，下文用到的数值上端仍由当次输入给出。

## 1　ROOF 第 23–108 行

只需 \(1.79\le\rho<\rho_*\)。输入为 \(\mathscr Z(1/m;1,1,1)\le m^{1+\delta}\)，\(0\le\delta\le\rho-1\)，\(L=\log m\)。[INPUT §3](INPUT.md) 给非零动量下端 \(c_0mL\)，可取 \(c_0=(2-\rho)/256\)。对 \(j=2,3\) 置
\[
 p=\rho+\mu,\quad b_j=j-\rho-2\mu,\quad
 \alpha_1=1,\quad\alpha_2=.99,\quad .3333<\alpha_3=\gamma<1/3,
 \quad r_j=\alpha_j/(1+\alpha_j).
\]
取 \(\mu>0\) 足够小，\(s_j>p/b_j>1\)，\(1+s_j<d_{\max,j}<2s_j\)，\(b_jd_{\max,j}<4\)。要在
\(1.1\le d\le d_{\max,j}\) 和 \(r_j\le r\le1/2\) 满足
\[
 D(d,r):=d-(d-1)A(r)>0,\qquad A(r)=\mathrm B(1/2,r)/\pi .
\]
最坏点在右下角。让 \(\mu\downarrow0,\ \gamma\uparrow1/3,\ s_j-p/b_j\downarrow0,\ d_{\max,j}-1-s_j\downarrow0\)，该角的极限为 \((j-\rho A(r_j^{\rm lim}))/(j-\rho)\)。第二步 \(A\le50/49\)，第三步 \(A(1/4)=3/\rho_*\)，两式均严格。因而可以固定全部参数。随后的有限覆盖在各步各自的闭矩形上作。

取 \(0<\varepsilon<\min(10^{-9},\mu/2000)\)，\(\sigma=\varepsilon(1-3\gamma)>0\)，\(\theta=\sigma/10\)，\(B_j=m^{1+\delta+(j-1)\theta}\)。
第一步允许 \(1\le X\le m^{75\varepsilon}\)，用 \(t_1=2X/m\)。
另两步 \(X_i=e^{w_i}\) 为可变边，余边为 1。令 \(v=\sum w_i,\ v_{0,2}=15\varepsilon L,\ v_{0,3}=3\varepsilon L\)。形状域为
\[
 w_i\ge0,\qquad v\le5v_{0,j},\qquad \max w_i-\min w_i\le D .
\]
此处 \(D\) 单独出现时指形状域常数。\(f_j(0)=0\)，\(f'_j\) 先恒为 \(\alpha_j\)，在 \([v_{0,j},2v_{0,j}]\) 线性上升到 2，此后恒为 2。
\[
 \mathcal L_j=f_j(v)+\sum_{i<k}(w_i-w_k)^2/D,\quad
 t=A\,A_j e^{\mathcal L_j}/m,\qquad 1\le A\le m^{100\varepsilon}.
\]
对全部这些形状要求同时证明普通迹 \(\le B_j\) 和 \(tH_j\ge b_jL\)，其中 \(H_j\) 只看可变边的标记至少一个非零。第一步容许 \(2B_1\)，\(b_1=\min(c_0/4,1/2)\)。

固定两根旁观边 \(Y,Z\)。写 \(g(v)=vYZ[P(\infty,v,Y,Z)-P(\infty,\infty,Y,Z)]\)，这里 \(v\) 为单轴长度。取 \(\tau=m^{-1/2}\)。普通换轴给
\[
       (1-\tau)g(\tau)\le\log\mathscr Z(\tau;1,Y,Z).
\]
用 [INPUT §2](INPUT.md) 的角度界将一根未动的边 1 改为 \(x\)，时长从 \(u\) 乘以
\(R_x=\max((x-\tau)/(1-\tau),(1-\tau)/(x-\tau))\)，热迹至多多乘
\(\exp(R_x u g(\tau))\)。先处理没有改变旁观边的情形，再逐根改变。每次在改变下一边之前，时长仍小于 \(\tau\)，于是单调性给上式右端 \(\le2L\)，从而 \(g(\tau)\le3L\)。在 \([1,m^{75\varepsilon}]\) 内改三根，末时长至多 \((1+o(1))m^{-1+225\varepsilon}=o(\tau)\)。允许另乘任意已固定的正倍率也一样。乘子的积为 \(1+o(1)\)。这一步先建立全部旁观组合的上端，此后对任意 \(x\ge c_D>0\) 用单调与凸性即有
\[
       0\le g(x)\le 3L,\qquad 0\le -xg'_\pm(x)\le2g(x/2)\le6L .
\]
在第一步，一根边上同一标记的能量至少为 \(c_0mL/R_X-3L\)，时间 \(2X/m\) 和上述迹比较足够。

在 \(v\ge3v_{0,j}\) 时 \(f_j(v)=2v+(3\alpha_j/2-3)v_{0,j}\ge v\)。在 \(X_{\max}\le e^{2D}\) 时 \(v\le 2jD\)，可用 \(A_j\) 吸收 \(e^{v-f_j(v)}\)。在这两块或 \(A=m^{100\varepsilon}\) 时均有 \(t\ge2e^v/m\)，故普通迹 \(\le(1+o(1))B_1<B_j\)。全域上 \(\mathcal L_j\le2v+3D\)，故
\[
 m^{-1}\le t\ll_D m^{-1+250\varepsilon},\qquad
 q>m^{1-300\varepsilon}\quad(1/(32t)<q\le1/t).
\]
这里 \(A_j\) 和固定倍率包含在常数内。最小余量
\(j(1-300\varepsilon)-p-b_j=\mu-300j\varepsilon>0\)，且 \(B_j\le m^p\)。

## 2　ROOF 第 110–206 行

**先比较非零角。** 对 \(j=2,3\) 逐次用上一步在 \(A=1\) 的结果。删掉任意一根可变边，余下可变边仍合法。特别 \(j=3\) 留下两根的对数和至多 \(15\varepsilon L=v_{0,2}\)，上一步的 \(f_2\) 仍处于线性初段。设旧时间为 \(v'\)，\(X'\) 为所删边，则
\[
 v'\le C_D A_{j-1}X_{\max}^{(j-1)\alpha_{j-1}}/m,\qquad
 \frac{X'/q}{v'}\ge c_D\frac{A_j}{A_{j-1}}
 X_{\max}^{1+j\alpha_j-(j-1)\alpha_{j-1}} .
\]
用到 \(X'\ge e^{-D}X_{\max}\)，\(v\ge j(\log X_{\max}-D)\)，\(1/q\ge t\)。幂次为 \(1.98\) 和 \(3\gamma-.98>0\)。上一步的固定边从 1 改为 \(u=qt\in[1/32,1]\) 后，同标记比较给时长 \(C_Dv'\) 的普通迹 \(\le3B_{j-1}\)，旁观可变标记非零的能量 \(\ge c_D b_{j-1}L/v'\)。给定 \(a>0\) 后，可按先 \(A_2\) 后 \(A_3\) 的顺序取大，使
\[
 3B_{j-1}\exp[-c_D b_{j-1}L(aX'/q-C_Dv')/v']=O(m^{-100}).
\]
所需倍率与 \(m\) 无关。换轴首因子的对数为 \((X'/q)g(u)-t g(X')=o(1)\)，因为 \(X'/q\ll m^{-1+375\varepsilon}\)。

若有理缝分子 \(l_i\ne0\bmod q\)，沿第 \(i\) 边换轴，新的时间 \(X'/q\)，短边 \(qt\)，相位为
\[
 \exp\left[\frac{2\pi i}{q}l_i^{-1}
       \left(n_{u}+\sum_{k\ne i}l_k n_k\right)\right].
\]
这来自把旧热周期分别乘 \(q\) 和模逆再扣整轴。令 \(r l_i-hq=1\)，新基在旧热轴及该空间轴上的二阶行列式为 \(-r l_i+h q=-1\)。短边的标记始终保留，删去上述旁观非零标记以后只剩 \(l_i\) 依赖。对同时有两个非零分量的角，从两方向读同一迹，故不同方向上的任何两个非零分子给相同值至 \(O(m^{-100})\)。同方向借另一方向中转一次。于是全部非零角相差 \(O(m^{-100})\)，模至多 \(4B_{j-1}\)，没有用 \(j=1\) 的同类断言。

在普通迹 \(\le B_j\) 处反演。对任一非零余类，非零角上同一字符之和为 \(-1\)。故热权 \(\le2B_j/q^j+O(m^{-100})<m^{-b_j}\)。逆变换的 \(q^{-j}\) 已付清角数。若 \(tE_i\le3L\)，原立方上该真实标记沿支回传的能量至多 \(O(m^{1+225\varepsilon}L)\)。[INPUT §3](INPUT.md) 给 \(\log(2+|n|)=O(m^{225\varepsilon}L)\)。候选素数积的对数 \(\gg m^{1-300\varepsilon}\)，故对指定非零坐标可以逐编号选到一枚不整除它的素数。一个真实编号至少贡献 \(e^{-t E_i}\)。由此得到所有可变非零标记的 \(tH_j\ge b_jL\)。在等号盒固定一枚素数时，模零类占比 \(\le q^{-j}+4B_{j-1}/B_j=o(1)\)，因而
\[
                M_t=\langle t E_i\rangle_t\ge(b_j-o(1))L .
\]

**全域接触。** 固定 \(m\) 后，普通迹在形状域取到的最大值关于 \(A\) 连续、不增。若 \(A=1\) 达标或超标，由大 \(A\) 的严格上界得到同一个 \(A\)，所有形状都 \(\le B_j\)，一只等号。只需存在，不要求唯一。接触盒最长边 \(X>e^{2D}\)，\(v<3v_{0,j}\)。固定一根最长边，即使并列也可以将它微缩。令
\[
 \beta'= f'_j(v)+\frac2D\sum_{k\ne X}(\log X-w_k),
 \qquad P(x)=e^{t g(xX)}\mathscr Z(t;xX,Y,Z).
\]
沿真实阈时间的对数普通迹在 \(x=1\) 左导非负。时间项为 \(-\beta'M_t\)，真空项的模至多 \(6tL=o(1)\)。时间求导只在固定 \(m\) 的局部取，半时间热迹支配各阶导数。上侧用普通换轴，\(P(x)\) 为固定实指数的正和，每一份在 1 的值至多 \(P(1)<m^p\)。另一上端用 \(G_i(v)=E_i(v)+g(\tau)-g(v)\ge0\)，对 \(x<1\) 有
\[
 P(x)\ge e^{t g(\tau)}
   \sum_i e^{-t G_i(X)(X-\tau)/(xX-\tau)}.
\]
在 1 等号，对左差商方向为上界。于是
\[
 \beta'M_t-o(1)\le\frac{P'(1)}{P(1)}
 \le\min\left\{pL,\frac{X}{X-\tau}\big[M_t+t(g(\tau)-g(X))\big]\right\}.
\]
这给 \(\beta'\le1+o(1)\) 与 \(M_t\le(pL+o(1))/\alpha_j\)。若任一边差 \(\log X-w_k\ge3D/4\)，则 \(\beta'\ge\alpha_j+1.5\)，不可能。

**双向余地。** 记 \(\beta=\min(1,\beta')\)，\(H'=H_0+|\log a|+1\)。\(D>8H'\) 后，对 \(|h|\le H'\) 改 \(\log X\) 为 \(\log X+h\)，仍有全边非负、差径小于 \(D\)，总和不超过 \(5v_{0,j}\)，因为 \(2v_{0,j}\to\infty\)。该一维函数的导数 Lipschitz 常数至多 \(2/v_{0,j}+4/D\)。故真实时间的对数增量至多
\[
 \beta h+(\beta'-1)_+ H'+(1/v_{0,j}+2/D)(H')^2\le\beta h+\eta.
\]
先固定 \(H',\eta\)，再选 \(D\)，最后令 \(m\) 够大。特别计入了截去 \(\beta'-1\) 的损失。

**一次选素数用到底。** 现在固定接触盒的 \(q\)，写 \(b=b_j,\ B=B_j,\ \ell=bL,\ t_U=t e^\eta U^\beta\)。在 \(|\log U|\le H_0,\ a\le x\le1\) 的空间 \((UXx,Y,Z)\)，时长 \(t_U x^\beta\) 不小于真实时间，所以普通迹 \(\le B\) 且可变非零标记满足 \(t_U x^\beta E_i\ge\ell\)。在 \(t_U\) 重作非零角比较，\(qt_U\) 落在固定正紧段中，换轴边及旁观边只改变固定倍率。删去任何一根后余边仍在上一步域，因为改变后的形状仍在本步域。前述常数可在选择 \(A_j/A_{j-1}\) 时同时吸收。由此可用正反 \(X\) 缝平均作为非零角的共同值。同一 \(q\) 从此贯穿实积分和热时间平均。

## 3　TRIANGLE 第 8–74 行

本节到第 6 节用 \(s=s_j\) 表示无量纲拉普拉斯参数，\(s>p/b>1\)，并写 \(c=1/\beta,\ r=\beta/(1+\beta)\)。在边长 \(v\) 的实空间上定义
\[
 w_i=1-\cos(2\pi n_{i,X}/q),\qquad
 D(T;v)=\sum_i w_i e^{T(g(v)-E_i(v))},\qquad
 D_U(x)=D(t_U;UXx).
\]
各 \(w_i\) 与前文的对数边长没有关系。普通迹和余弦插入迹分别乘 \(e^{t_Ug(UXx)}\) 后，换轴得到
\[
 \begin{split}
 D_U(x)&=P_U(x)-Q_U(x),\\
 P_U(x)&=\sum_i e^{\ell x\lambda_i},&
 \ell\lambda_i&=UX\,[g(t_U)-E_i(t_U,Y,Z)],\\
 Q_U(x)&=\sum_i\chi_i e^{\ell x\nu_i},&
 \ell\nu_i&=(UX/q)[g(qt_U)-E_i(qt_U,Y,Z)] .
 \end{split}
\]
\(|\chi_i|\le1\)。两列实指数都可以依赖 \(U\)，与 \(x\) 无关。换轴恒等式在每个 \(x>0\) 有效，只有局部时间预算限于 \(a\le x\le1\)。未在小参数 \(t_U\) 上使用 \(g(t_U)\le3L\)。

从 \(t_Ux^\beta\) 增加时间，非零权的真空因子为 \(e^{o(1)}\)，得
\[
 D_U(x)\le3B e^{\ell(1-x^{-\beta})},\quad P_U(x)\le(1+o(1))B
 \qquad (a\le x\le1).
\]
第 2 节的共同非零角值与零角之差为 \(e^{-t_Ug(UXx)}D_U(x)\)。对每个 \(q\nmid n_{i,X}\) 的编号，
\[
            e^{-t_U E_i}\le q^{-j}D_U(x)+O(m^{-100}),\qquad
            q^j>B e^\ell .
\]
第一列 \(P_U(1)<m^p\) 给 \(\lambda_i\le p/b\)。第二列有
\[
 \sup\nu_i\le O_D(m^{-1+375\varepsilon})=o(L^{-2}),\qquad
       \sum_i e^{a\ell\nu_i}\le4B_{j-1}=4Bm^{-\theta}.
\]
后式用时间 \(aUX/q\) 的上一步普通迹。中心 \(P_1(1)\) 用热态 Jensen，至少为 \(B\exp(-(e^\eta-1)M_t)\ge Bm^{-100\eta}\)。这些式子均允许多份真零能。

定义 \(I_U(z)=\ell\int_a^\infty e^{-\ell z x}D_U(x)\,dx\)，\(\Re z>p/b\)。对 \(x\ge1\) 有
\[
              0\le D_U(x)\le3B e^{\ell(x-1)p/b}
\]
对充分大的 \(m\) 成立。基步 \(I_U(s)\le B e^{\ell(1-d)}\) 取 \(d=1.1\)。在 \(1/4\le x\le1\) 有 \(x^{-\beta}+sx\ge1.25\)，更小 \(x\) 时 \(x^{-\beta}>1.5\)，长段用 \(s-p/b>0\)。常数及一个 \(\ell\) 因子可由严格差吸收。

**实点到小段的独立证明。** 假设 \(I_U(s)\le B e^{\ell(1-d)}\) 于 \(|\log U|\le H\)。令 \(y=dr/s\)，由闭参数域及 \(d_{\max}<2s\)，\(0<y_- \le y\le y_+<1\)。取 \(a<y_-/2\)。在
\(y\le x\le y+\ell^{-2}\) 保持同一标记，令
\[
 R=\frac{UXx-\tau}{UXy-\tau}=1+O(\ell^{-2}),\quad
 S(v)=\sum_i w_i e^{-v t_U G_i(UXy)},\quad
 G_i(u)=E_i(u)+g(\tau)-g(u).
\]
由标记角度界 \(D_U(x)\ge e^{t_U g(\tau)} S(R)\)。
\(S(y^\beta)\le2B\)，且 \(S(1)=e^{-t_Ug(\tau)}D_U(y)\)。若 \(S(1)=0\) 结论即得。否则由 Hölder 的对数凸性，
\[
   S(R)\ge S(1)\left(\frac{S(1)}{2B}\right)^{(R-1)/(1-y^\beta)} .
\]
指数在 \([0,C/\ell^2]\)，底数至多 1。以此下界积分，设 \(V=S(1)/(2B)\)，则
\[
      (2/\ell)V^{1+C/\ell^2}
      e^{t_Ug(\tau)-\ell s(y+\ell^{-2})}\le e^{\ell(1-d)} .
\]
解得 \(D_U(y)\le B\exp\{\ell[1-d(1-r)]+O(\log\ell)\}\)。该推导在 \(D_U(y)\) 极小时也成立。原稿先删 \(t_U E_i>C_1\ell\) 尾部的办法同样成立，因其费用 \(\le3B e^{-C_1(1-y^\beta)\ell}\)，\(C_1\) 可在整个闭域统一选择。

用非零余类界，\(q\nmid n_{i,X}\) 时 \(t_U E_i\ge\ell[d(1-r)-o(1)]\)，因为 \(bd_{\max}<4<100\)。对 \(x\le y\) 取 \(U'=Ux/y\)，新旧两点的实空间和余弦系数完全相同。时长比 \(t_U/t_{U'}=(y/x)^\beta\)。对带权项逐个增加时间，得到
\[
 D_U(x)\le B\exp\{\ell[1-d(1-r)(y/x)^\beta+o(1)]\}\quad(a\le x\le y).
\]
前一步的误差只乘固定的 \(a^{-\beta}\)。若 \(|\log U|\le H-|\log a|\)，全部 \(U'\) 均可用。于是对固定紧段的 \(S\ge s\)，
\[
 I_U(S)\le B\exp\{\ell[1-d(S/s)^r+o(1)]\}. \tag{A}
\]
短段在 \(h=x/y\) 上最小化 \((1-r)h^{-\beta}+r(S/s)h\)，极小点为 \((s/S)^{1/(1+\beta)}\)。长段直接乘原积分上界以 \(e^{-\ell(S-s)y}\)，利用凹函数切线上界 \(d+(S-s)y\ge d(S/s)^r\)。

## 4　TRIANGLE 第 76–152 行

取 \(M>1,\ \zeta>0,\ a'=ae^{4M},\ a''=ae^{8M}<1\)。在初始半平面上定义
\[
 J_U(z)=\int_{-M}^M e^{-\ell\zeta v^2}\ell e^{-cv}
 \int_{a'}^\infty e^{-\ell z x e^{-cv}}D(t_Ue^v;UXx)\,dx\,dv .
\]
实 \(v\) 令 \(x=e^{cv}x'\)，内层等于 \(I_{Ue^{cv}}\) 把下限换成 \(a_v=a'e^{-cv}\in[a,a'']\)，因 \(c\beta=1,\ c<4\)。每个实 \(v\) 的内层 \(I^{(v)}\) 可以单独延拓成
\[
 I^{(v)}(z)=\sum_i\frac{e^{\ell a_v(\lambda_i-z)}}{z-\lambda_i}
       -\sum_i\chi_i\frac{e^{\ell a_v(\nu_i-z)}}{z-\nu_i}.        \tag{B}
\]
谱取 \(U e^{cv}\)。固定 \(v\) 时有限实区间内只有有限个指数，远端绝对和由 \(P_{Ue^{cv}}(a_v)\le2B\) 及第二列上界支配。在离实轴正距的紧集上
\[
              |J_U(z)|\le C M B e^{\ell a''\max(0,-\Re z)} .
\]
初始积分在实 \(v\) 可测，对每条有限重叠圆盘链用差商取 Taylor 系数，故延拓在各点可测，且在各开半平面分别全纯。可用可数稠密点与连续性取得联合可测性。没有假设平均后的函数在实极点带上亚纯。

**固定实空间再转动。** 对每个实 \(x>0\) 和 \(\Re T>0\)，实能正系数给
\(|D(T;UXx)|\le D(\Re T;UXx)\)。积分中 \(x\) 及物理空间在变形时均固定。先把 \(v\) 平移为 \(v+ih'\)，取模后才令 \(x=(e^v\cos h')^c x'\)。若 \(0\le h'<\pi/2\)，便得到实参数
\[
  U'=U(e^v\cos h')^c,\quad
  S_{h'}(z)=\Re(z e^{-ich'})(\cos h')^c,
\]
雅可比因子为 \((\cos h')^c\le1\)，新下限至少 \(a\)，高斯的模为 \(e^{\ell\zeta(h'^2-v^2)}\)。对上半平面 \(z_0\) 满足 \(\Re(z_0/s)^r>1\) 的点，取 \(h=r\arg z_0\)。有 \(ch=(1-r)\arg z_0<\pi\) 及
\[
   S_h(z_0)=|z_0|\cos^{1+c}h,\qquad (S_h(z_0)/s)^r=\Re(z_0/s)^r.
\]
因此在 \(S_h(z)>s\) 内，水平移位后的 \(J_{U,h}\) 全纯，在紧集上由 (A) 得
\[
 |J_{U,h}(z)|\le 2MB e^{\ell[1-d(S_h(z)/s)^r+\zeta h^2+o(1)]}.
\]
在紧集上可把 \(S_h\) 略减仍大于 \(s\)，从而对上限无穷保留统一指数尾。若 \(z_0\) 在正实轴则直接用 \(h=0\)。

**只在重叠区取端边绝对值。** 当 \(h>0\)，在 \(\arg z=ch/2\) 取足够大的模，有
\(\Re z>s,\ \min_{0\le h'\le h} S_{h'}(z)>s\)，因为
\(\cos(ch/2)(\cos h)^c>0\)。小圆盘内也成立。此处先截断 \(x\)，作矩形换路再通过一致尾界去截断。两条端边的 \(v\) 实部为 \(\pm M\)，故
\[
 |J_U-J_{U,h}|\le C B e^{\ell(\zeta h^2-\zeta M^2+o(1))}.
\]
例如 \(r=1/4,\ z/s=(2+i)^4=-7+24i\) 满足目标余量，\(S_h/s=16\)，但 \(S_0/s=-7\)。在目标点直接估两端边会使用可能发散的实积分。

小盘到目标点的线段在凸域 \(\Im z>0,\ S_h(z)>s\) 内。取细管使其闭包仍在域内。由 (B) 及水平移位估计，\((J_U-J_{U,h})/B\) 的管内模至多 \(e^{C_2\ell}\)，只需 \(a''<1\) 及 \(m\) 足以吸收前置常数 \(CM\)，\(C_2\) 可以与 \(M,a\) 无关。在每个半径列 \(u,2u,4u\) 上用三圆定理，中心距至多 \(u\)。若共需 \(n\) 步，末端对数率至多
\[
 (1-2^{-n})C_2+2^{-n}\zeta(h^2-M^2)+o(1).
\]
\(n\) 在选 \(M,a\) 前已定。因此可将差压到任意预定的负率以下。取 \(\zeta(\pi/2)^2<e/4\)，缩小目标邻域使 \((S_h/s)^r\) 与 \(\Re(z/s)^r\) 的差乘 \(d\) 小于 \(e/4\)。上、下半平面分别覆盖，正实交点附近用 \(h=0\)。固定紧弧的有限覆盖给
\[
             |J_U(z)|\le B e^{\ell[1-d\Re(z/s)^r+e]}.           \tag{C}
\]
若 \(r,d\) 略变，保留原移位角及圆盘链，严格余量和连续性允许相同估计。需要从 \(\log U\) 区间两端各扣掉至多 \(4(M+\max|\log\cos h|)\)，最大值只在选出的有限角上取。

## 5　TRIANGLE 第 154–268 行

令 \(J= \tfrac12\mathrm B(1/2,r)\)，\(K>1\) 为本节的三角形尺度，\(w=(z/s)^r/K\)。取主支，在 \(0<\Re w<1,\ |\arg w|<\pi r\) 用
\[
    w=1+\frac{i}{J}\int_0^\xi(1-v^2)^{-1/2-r}\,dv,\qquad\Im\xi>0 .
\]
分支取 \((-1,1)\) 上正值。虚轴正向极限为 0，因 \(\int_0^\infty(1+t^2)^{-1/2-r}dt=J\)。实边 \((-1,1)\) 映到竖边。正实外射线的切向辐角为 \(\pi+\pi r\)，左射线与之对称。\(r<1/2\) 时端点可积，无穷处尾为 \(O(|\xi|^{-2r})\)，边界单绕，辐角原理给单叶性及满射。\(r=1/2\) 时显式为 \(1+(2i/\pi)\operatorname{arctanh}\xi\)，像为竖带。

取平滑偶函数 \(0\le f\le1\)，紧支于 \((-1,1)\)，在 \([-1+\delta,1-\delta]\) 为 1。定义
\[
 W(\xi)=\frac1{\pi i}\int_{-1}^1\frac{f(t)}{t-\xi}\,dt,\qquad
 F(z)=(1-\delta_1)(dK-1)W(\xi(w)).
\]
\(\Re W\) 为 Poisson 积分，界在 0 与 1 之间，\(W(-\bar\xi)=\overline{W(\xi)}\)。在正实 \(z\) 上 \(F\) 为实，负实割线两沿纯虚且相反。令 \(\omega=\sqrt z\)，在右半圆内取 \(F(\omega^2)\)。虚轴两侧按纯虚边值反射，原点因 \(W=O(1/|\xi|)\) 有界可去，共轭对称给奇性。这保证
\[
                   {\cal T}(z)=e^{\ell\alpha z}\big(1+\cosh(\ell F(z))\big)
\]
跨整个内部负实段及原点解析。对实负点有 \(0\le{\cal T}(z)\le2e^{\ell\alpha z}\)，内部正实点同样非负。跨割线不要求 \(r\) 为有理数。

[README §2](README.md) 的不带余项下界对一般参数同样成立。由 \(D(d,r)>0\)，先取 \(\delta\) 小，再令 \(K-1=\kappa>0\) 小，最后选 \(\delta_1>0\) 小到有 \(F(s)>d-1+4\Delta\)。在大域上 \(|\Re F|\le (1-\delta_1)(dK-1)\)。取
\[
  \alpha sK^{1/r}<\delta_1(dK-1)/4,\qquad
  1<K_1<K,\qquad d(K-K_1)<\delta_1(dK-1)/4 .
\]
两弧为 \(z=s K_1^{1/r}(1+iv)^{1/r},\ |v|<\tan(\pi r)\)，\(r=1/2\) 允许全部实 \(v\)。从正实点向上走时 \(\Re z\) 的导数符号是 \(-\sin((1/r-1)\arctan v)\)，严格负。弧与 \(z=s\) 有正距。对固定 \(\Re z<0\)，\(\Re z^r\) 随 \(|\Im z|\) 增大而上升，所以截断竖段内部也在大域内。

当 \(r<1/2\)，两弧端点为 \(-s(K_1/\cos(\pi r))^{1/r}\)，在大三角形的两侧边内部。竖段缩向此点时 \(\Re F\) 一致趋零。可在一段 \(0<R_1\le R\le R_2,\ R_1<R_2\) 用 \(\Re z=-R\) 闭合，且竖段上 \(|\Re F|<\alpha R/4\)。当 \(r=1/2\)，用全域有界性取大而固定的 \(R_1\)。闭合后的两弧为紧弧，严格满足 (C) 的条件。两弧上
\[
 \alpha\Re z+|\Re F|+1-dK_1+e
 \le\alpha s K^{1/r}-\delta_1(dK-1)+d(K-K_1)+e<0 .
\]
因此乘 \({\cal T}\) 以及 \({\cal T}/(z-s)\) 的两份 \(J_U\) 积分在弧上都是 \(o(B)\)。

**竖段与实极点。** 固定 \(v\) 再用 (B)，取 \(a''<\alpha/4\)。竖段上分子连同检验至多
\[
 C e^{\ell a_v\lambda_i} e^{-\ell \alpha R/2}
 \quad\text{或}\quad
 C e^{\ell a_v\nu_i} e^{-\ell \alpha R/2},
\]
因为 \(-\alpha R+\alpha R/4+a_v R\le-\alpha R/2\)。分母 \(|z-s|\) 有统一下端。另一个分母 \(|z-\lambda_i|\) 或 \(|z-\nu_i|\) 的倒数须对 \(R\) 和竖段坐标一起积分。对任一实极点，距离小于 1 的总费用 \(\le2\pi\)，其余费用由有界区域面积控制。故两份竖段的绝对积分对 \(R\) 平均均为
\(O(B e^{-\ell\alpha R_1/2})\)。只在一个固定 \(R\) 靠近极点作一维绝对估计会遇到 \(\int|y|^{-1}dy\) 发散。截断碰到极点的 \(R\) 对每个 \(v\) 是零测集。可按可测轮廓积分定义下文实部，实轴单点可删去。统一平均上界允许 Fubini，不需对随 \(v\) 变化的所有极点同时编号。

**两次反演。** 记 \(C_1,C_2\) 为固定 \(v,R\) 时分别对 \({\cal T} I^{(v)}\) 和 \({\cal T} I^{(v)}/(z-s)\) 的正向围道积分，均除以 \(2\pi i\)。正实交点在 \(s>p/b\) 右边。写 \(A_\lambda=\sum_{\lambda_i>-R}{\cal T}(\lambda_i)\)，\(A_\nu=\sum_{\nu_i>-R}\chi_i{\cal T}(\nu_i)\)，则
\[
 \begin{split}
 C_1&=A_\lambda-A_\nu,\\
 C_2&={\cal T}(s)I^{(v)}(s)-
       \sum_{\lambda_i>-R}\frac{{\cal T}(\lambda_i)}{s-\lambda_i}
       +\sum_{\nu_i>-R}\frac{\chi_i{\cal T}(\nu_i)}{s-\nu_i}.
 \end{split}
\]
每个指数的分子在其极点恰为 1。两列有共同极点时先线性相加也得到相同等式。负 \(\nu_i\) 用 \(\alpha>a\)，正 \(\nu_i\) 用
\(F(\nu_i)=O(\sqrt{\nu_i}),\ \ell\sqrt{(\nu_i)_+}=o(1)\)。故两份 \(\nu\) 留数绝对和均为 \(O(Bm^{-\theta})=o(B)\)。另一方面 \(A_\lambda\ge0\) 含负、零、正各类实指数，且每个 \(s-\lambda_i\ge s-p/b>0\)。因此
\[
 0\le {\cal T}(s)I^{(v)}(s)
    \le \Re C_2+\frac{\Re C_1}{s-p/b}+o(B).
\]
此处对每个实 \(v,R\) 先取实部后相加。用非负权 \(e^{-\ell\zeta v^2}dv\) 积分并对 \(R\) 平均。弧上先合成 \(J_U\) 再用 (C)，竖段用绝对平均，得到
\({\cal T}(s)J_U(s)=o(B)\)。若在合成以前先取整个围道积分的绝对值，弧上的抵消就丢失了。

只靠第二式也可能完全抵消。例如只留 \(\lambda=-1\)，\(s=2,\ e^\ell=2\)，取下限 1 和 \({\cal T}(z)=2^z\)。此时 \({\cal T}(s) I^{(v)}(s)=1/6\)，伴随留数为 \(-1/6\)。这是留数代数的反向检验，不要求实现真实形状表。

**一次合并的复核。** 也可从一开始就只作一次反演。令 \(A=p/b\)，取检验
\[
 {\cal T}(z)\frac{z-A}{(z-s)(s-A)}
      ={\cal T}(z)\left(\frac1{z-s}+\frac1{s-A}\right).
\]
它在 \(s\) 的留数是 \({\cal T}(s)\)，在每个实 \(\lambda\le A\) 处的值非负，在 \(\nu\) 上多出的乘子一致有界。原弧和竖段的估计全部保留。这样实部的同一不等式直接来自一个围道，能逐项检查符号。

## 6　TRIANGLE 第 270–292 行及 ROOF 第 208–246 行

\(F(s)>d-1+3\Delta\) 给 \(J_U(s)\le B e^{\ell(1-d-3\Delta)}\)。在初始实积分中只留 \(-L^{-2}\le v\le0\) 和 \(a'\le x\le H_1\)，\(H_1>1\) 固定。对固定实空间，
\[
 D(t_U e^v;UXx)\ge e^{-t_U(1-e^v)g(UXx)}D(t_U;UXx).
\]
这只用 \(E_i\ge0\) 与 \(w_i\ge0\)，没有要求 \(g-E_i\) 逐项为负。真空、核及高斯一起损失 \(e^{-o(1)}\)。因此 \(I_U(s)\) 在这段上的贡献至多 \(O(L^2)J_U(s)\)。\(x\ge H_1\) 的尾由
\((s-p/b)H_1+p/b>d_{\max}+2\) 支付，\(a\le x\le a'\) 用 \((a')^{-\beta}>d_{\max}+2\)。选择 \(H_1\) 大和 \(a'\) 小均可在紧参数上一致。于是
\[
                   I_U(s)\le B e^{\ell(1-d-\Delta)}.
\]

参数依赖可以按以下顺序实现。

1. 固定 \(\rho,\mu,\gamma,s_j,d_{\max,j}\) 及 \(\varepsilon,\theta\)。对每个 \((d,r)\) 选检验、轮廓、\(R\) 区间与正余量。小邻域内保留同一个函数和轮廓，因 (C) 的目标率、弧上余量以及 \(F(s)-(d-1)\) 都保留严格差。整个参数闭域取有限覆盖。特别在 \(r=1/2\) 选有限弧，再覆盖附近参数，避免角度向 \(\pi/2\) 失控。
2. 缩小共同 \(\Delta\) 使 \(2\Delta<d_{\max,j}-1-s_j\)。令 \(N\) 为两步中从 \(d=1.1\) 每次增加 \(\Delta\) 至首次 \(d>1+s_j+\Delta/2\) 所需次数的最大值。这时 \(d\le1+s_j+3\Delta/2<d_{\max,j}\)。
3. 用有限覆盖内的误差上端依次选 \(\zeta,M,a\)。\(M\) 可任意大但固定，随后可任意减小 \(a\)，使各 \(a''<\alpha/4\)，\(a'<1\) 足够小。取 \(H_*>|\log a|+4(M+\max|\log\cos h|)+1\) 以及 \(H_0>(N+1)H_*\)。每次从两端各扣同一 \(H_*\)。
4. 令 \(100\eta<\min(\theta/2,b_j\Delta/4)\)。选 \(D\) 足以支付第 2 节的双向几何，再选 \(A_2,A_3\)，最后只需 \(m\) 充分大。各步的阈值与当次 \(\delta\) 和物理长度单位无关。

末轮仍覆盖 \(U=1\)。在 \(1-1/\ell\le x\le1\) 上，\(\lambda_i\le p/b\) 使
\(P_1(x)\ge e^{-p/b}B m^{-100\eta}\)，包括所有实负指数。第 3 节给
\(|Q_1(x)|\le (4+o(1))Bm^{-\theta}\)。故
\[
        I_1(s)\ge c B e^{-s\ell-100\eta L}.
\]
上界指数严格小于 \(-s\ell-\Delta\ell/2\)，两者矛盾。若只知道 \(|Q_1(x)|=o(B)\)，这一步不能成立，见 [README §4](README.md)。由此彻底排除 \(A=1\) 时任一形状的达标或超标，按第二步、第三步的顺序完成归纳。

**重启的量纲。** 第三步取三边 \(m^\varepsilon\)，\(v=v_{0,3}\)，补偿为零。恢复原物理时长记号 \(s_{\rm phys}\)，则
\[
 T'=m^\varepsilon T,\quad s'=A_3 m^{3\gamma\varepsilon}s_{\rm phys},
 \quad m'=m^{1+\sigma}/A_3,\quad K(s',T')\le m^{1+\delta+2\theta}.
\]
\(m\) 足够大时 \(m'\ge m^{1+\sigma/2}\)，并有
\((1+\sigma/2)(1+\delta-\theta)>1+\delta+2\theta\)，其最小余量在 \(\delta=0\)。故可改用 \(\max(0,\delta-\theta)\)。至多 \(\lceil(\rho-1)/\theta\rceil\) 次归零，再放大一次得 \(K(s_e,T_e)\le m_e^{1-\theta}\le m_e/2^{23}\)。这些都是同一第二层表上的有限参数。原相回传见 [INPUT §4–5](INPUT.md)。

**低窗读法。** 给 \(E>0\)，同表有 \(K(s,T)\le K_0\)，则
\(s'=s+(\log K_0+1)/E\) 给 \(K(s',T)\le N(E)+e^{-1}\)。令 \(M=T/s'\) 足够大，若 \(N(E)\le M^\rho-1\) 即可用主结论。取 \(E=1/s,\ \log K_0\le m^\delta\) 得 \(M\ge m/(2+m^\delta)\)。若另给同轮 [固定幂动量窗 (29)](../physical-prime92/POWER.md)，\(K_0=m^{\rho_0},\ 0\le\rho_0<3,\ sE=c\log m,\ 0<c<3-\rho_0\)，则 \(M/m\to c/(c+\rho_0)\)，窗中编号全为精确零动量。无共同正隙迫使这些编号多于 \(M^\rho-1\)。这一附加读法的独立证明见 [ZERO](ZERO.md)，主结论没有用到它。
