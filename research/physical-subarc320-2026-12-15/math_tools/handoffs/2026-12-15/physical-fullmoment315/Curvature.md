# 校准曲线上的极限测度和普通三点检验

沿 [H1](Peak.md)、[H2–H9](Horizon.md) 及相同的物理前件、相位与限序。记 \(t=T_x\)，\(Z(t,x)=2h\)。以下 \((\log B_Y)_{xx}\) **先固定长时 \(Y\) 取导**，之后才在 \(Y=t(x)\) 代值。置
\[
 D_t(x)=t^{-1}(\log B_t)_{xx}=\operatorname{Tr}(\sigma_t H'')+t W_t,
 \qquad \rho_T=(\log T)^2/\sqrt T.
\]

## 极限曲率

沿任意子列取进一步子列，使 \(A_n(x)\to A_\infty(x)\) 在略宽实段一致收敛。该极限凸。在 \(I\) 内部有以下测度上界
\[
 \boxed{\quad
  \limsup_T\int \varphi(x)\frac{\pi^2 x^2}{T_x^5} R(T_x,x)\,dx
      \le\frac12\int \varphi\,dA_\infty'' ,
  \qquad 0\le\varphi\in C_c(I^\circ).
 \quad}                                                            \tag{H10}
\]
长边换成 [H1](Peak.md) 的实际热容最大时刻同样成立。若换成 \(T_x+b(x)\) 且 \(b\) 为固定有界连续实函数，右端的 \(1/2\) 应移进积分并换成 \((1+e^{-b(x)A_\infty(x)})^{-1}\)。同一上端也适用于一致趋向 \(b\) 的移动偏移。

\(A_\infty''\) 在任一内部紧段只含分段实解析密度和有限个非负点质量。确实可使 \(d\) 固定并取 \(H_n\) 的全纯子列极限，\(A_\infty\) 为实参数厄米有限矩阵的首值。[#302 L3 后的实根分解](../physical-peakturn302/Negative.md) 给局部有限个实解析根，非恒同根对只能在孤立点相交。故点质量只能在首值斜率跳跃处，最大容许质量为斜率跳量的一半，已把 \(\pi^2 x^2\) 计在左边。

### 保留右端的系数

取 \(Y=x\lceil(t+B_m\log T)/x\rceil\)，按 H9 选 \(B_m\) 足够大。记 \(\nu_y=e^{-yA} B_y\in[1,d]\)。[G2](Profile.md) 的精确主项给
\[
 \pi^2x^2 R(Y,x)/Y^5\le Y^{-1}L_{xx}(Y,x)+C_m/T
                         \le D_Y(x)+C_m/T.
\]
这里 \(j=Y/x\)，其余形状项及 B7 只付所列余项。首值减法后 \(e^{-YA}Z(Y,x)=\nu_Y+O_m(T^{-4})\)。在同一 \(H(x)\) 本征基，因 \(e^{-Y(A-\lambda_i)}\le e^{-t(A-\lambda_i)}\)，Kubo 几何平均权逐项非增，故 \(\nu_Y W_Y\le\nu_t W_t\)。另有
\[
 |\nu_Y\operatorname{Tr}(\sigma_Y H'')-
   \nu_t\operatorname{Tr}(\sigma_t H'')|\le C_m(\log T)/T
\]
由 \(g e^{-tg}\le 1/(et)\) 得出。用 H6 吸收 \(Y/t\) 的误差，得到
\[
 U(Y):=\pi^2 x^2 e^{-YA}M(Y,x)/t^5
       \le\nu_t D_t(x)+C_m (\log T)G_T(x)/T.
\]

让 \(s=t+b\)，\(|b|\le B_0\) 固定，按 H9 的中段用 \(t-\sqrt T,Y\) 插值。左端 \(U\le C_m T^5\)，右端可先加 \(1/T\)，于是左权 \(\gamma\) 只多付 \((C_m T^6)^\gamma=1+O_{m,B_0}(\rho_T)\)。若 \(M(s,x)<1\)，其归一值指数小，右端添加的 \(1/T\) 已足够。用
\[
      e^{-sA}Z(s,x)=\nu_t(1+e^{-bA})+O_{m,B_0}(1/T)
\]
及 \(|D_t|\le C_mG_T\)，得到
\[
 \pi^2x^2 R(t+b,x)/t^5
   \le \frac{D_t(x)}{1+e^{-bA}}+C_{m,B_0}\rho_T G_T(x).              \tag{H11}
\]
这一步保留了平台在目标点的权，不能将右端的 \(\nu_t\) 直接换为粗常数。

### 移动时刻的求导误差

设 \(l(Y,x)=Y^{-1}\partial_x\log B_Y=\operatorname{Tr}(\sigma_Y H')\)，\(a_0(x)=t^{-1}\log B_t\)。由 H4 和长时热谱在校准点的一阶估计，\(|t'|=|Z_x/Z_Y|\le C_m t\)。微分给
\[
 \begin{split}
 |a_0-A|&\le (\log d)/t,\\
 a_0'&=l(t,x)- t'\operatorname{Ent}(\sigma_t)/t^2,\\
 \frac d{dx}l(t,x)&=D_t(x)+t'\partial_Y l(t,x),\qquad
 |\partial_Y l(t,x)|\le C_m t^{-1}\sqrt{W_t}.
 \end{split}
\]
末式在 \(H\) 本征基按 \(\lambda_i\) 与 \((H')_{ii}\) 的协方差估计。第一项标准差 \(O_m(t^{-1})\)，后一项方差由完整 Kubo 方差上控。H6 给 \(\int_I W_t\le C_m/T\)，故移动时刻给的附加项一范数 \(O_m(T^{-1/2})\)。因此任意 \(\varphi\in C_c^2(I^\circ)\) 满足
\[
 \left|\int \varphi D_t-\int A_n\varphi''\right|
  \le C_m\left[T^{-1/2}\|\varphi\|_\infty
         +T^{-1}(\|\varphi'\|_1+\|\varphi''\|_1)\right].
\]
又 \(\int_I |D_t|\le C_m\)。由逼近可知 \(D_t\,dx\) 弱收敛到 \(A_\infty''\)。H11 给 H10。

### 对原点的一项后果

若某列 \(R(T,1)/T^6\) 有正下端，则该列的每个极限 \(A_\infty\) 在 \(x=1\) 都必须有严格斜率跳量。为核实，在 [#315 R3](Rigid.md) 用 \(1+M\) 代替阈上部分，保留全部 \(|\xi|_Q^2\) 权。于是 \(\log(1+M)\) 在 \(x\) 及 \(Y/T\) 上各自加 \(C T\) 倍二次项即凸。由 C5、普通热迹及常数一，在稍宽固定盒上其值介于零与 \(C_m T\) 间。割线给内部各坐标 Lipschitz 上端 \(C_m T\)。在 \(|x-1|\le1/T\) 有 \(|T_x-T|\le C_m\)，故 \(1+M(T_x,x)\ge c_m(1+M(T,1))\)。由 \(Z(T_x,x)=2h\) 及 H10，先对固定小邻域积分再缩到单点，可得
\[
             \limsup_T R(T,1)/T^6\le C_m A_\infty''(\{1\}).
\]
这里只在已取 \(A_n\to A_\infty\) 的列上断言。无原子给小于六次幂，尚未给五次幂速度。

## 只读普通首指数的三点条件

令 \(0<s<d_m\)，\(\Delta_s=A(1+s)+A(1-s)-2A(1)\ge0\)。与上节不同，这里直接在原峰，不取子列。有
\[
 \boxed{\quad
 R(T,1)\le C_m T^5
   \left[1+\frac{(1+T\Delta_s+Ts^2)^2}{Ts^2}\right].
 \quad}                                                             \tag{H12}
\]
特别地，若 \(\Delta_{T^{-1/2}}=O_m(T^{-1})\) 则完整矩为 \(O_m(T^5)\)。允许任意方向斜率和非交换碰撞。若只知均匀 \(\Delta_s\le C_m s^{1+\alpha}\)，\(0<\alpha\le1\)，取 \(s=T^{-1/(1+\alpha)}\)，得 \(O_m(T^{4+2/(1+\alpha)})\)。

确实置 \(a=A(1),\ E=aI-H(1)\succeq0,\ J=H'(1)\) 及 \(q=[A(1+s)-A(1-s)]/(2s)\)。在两端以最大根压住矩阵，Taylor 给
\[
    \pm s(J-qI)\preceq D:=E+(\Delta_s/2+C_m s^2)I .
\]
可令 \(C_m>0\)，则 \(D\) 正定，\(\|D^{-1/2}(J-qI)D^{-1/2}\|\le1/s\)。在 \(E\) 对角基，\(|(J-qI)_{ij}|^2\le D_{ii}D_{jj}/s^2\)。用 H6 证明中的逐对权界
\(C/[(1+T E_{ii})(1+T E_{jj})]\)，在 Kubo 最小式中取 \(q\)，得
\[
 W_T\le C_m s^{-2}(T^{-1}+\Delta_s+s^2)^2 .
\]
[Tilt P1、P8](Tilt.md) 直接导出 H12。用本页 H11 的右端比较并省去 \(G_T\) 的粗替换也一样。

H12 只给充分条件。极限 \(A_\infty\) 在一点可微未规定 \(T^{-1/2}\) 尺度的二差，上游的普通凸性只给 \(O_m(T^{-1/2})\)。

## 斜率跳量对原峰高度的二次上界

在已取 \(A_n\to A_\infty\) 的列上，令 \(l=A'_{\infty,-}(1),\ r=A'_{\infty,+}(1)\)，可把前面的原峰后果改进为
\[
 \boxed{\qquad D:=\limsup_T R(T,1)/T^6\ \le\ (r-l)^2/(16\pi^2).\qquad}       \tag{H13}
\]
若 \(D>0\)，取实现该上极限的进一步子列，在 [#315 R1](Rigid.md) 记号下置 \(\ell=\partial_1\log H(0)\)，则更有
\[
 \begin{split}
  4\pi^2D&\le\min\{(p_1-l)^2,(r-p_1)^2\},\quad l<p_1<r,\quad p_1\le-\sigma,\\
  4\pi^2D+(\ell-p_1)^2&\le
   \begin{cases}(r-p_1)^2&\ell\ge p_1,\\(p_1-l)^2&\ell\le p_1.\end{cases}
 \end{split}                                                         \tag{H14}
\]
若 \(l\ge-\sigma\) 则不能支持正的六次幂极限。甚至在 \(l<-\sigma\) 时，若 \(-\sigma\) 小于区间中点，H13 的右端可降为 \((-\sigma-l)^2/(4\pi^2)\)。

证明中 \(H\) 取 R1 的无缝归一剖面，与 H4 的压缩矩阵区分。根据 [#314 B1](../physical-farangle314/Angle.md) 低于 R1 阈值的真整数对 \(R\) 只付 \(O(T^3)\)，故 R1 的阈上归一极限为 \(2D\)。令 \(c=2\pi^2D\)，固定两个旁观位移 \(v\in\mathbb R^2\)，置
\[
       \phi(u)=\log H(u,v)-p_1u-p_2(v_1+v_2).
\]
R1 给 \(\phi''\ge c e^{-\phi}\) 在全实轴成立。对 \(u\ge0\) 和固定小 \(\delta>0\)，用 Rigid 第四节的有限首根上端及 \(A_n\) 的凸性和一致 Lipschitz 性，得
\[
 H(u,v)\le C_m \exp\{C_m|v|+
       u(A_\infty(1+\delta)-A_\infty(1))/\delta\}.
\]
这里先固定 \(u,v,\delta\) 取晚峰极限，故 \(u/T\le\delta\)。负半轴同理用左割线。再让 \(\delta\downarrow0\)，由凸割线得
\(l-p_1\le \phi'\le r-p_1\)。

严格递增的 \(\phi'\) 必变号，否则某一半轴上 \(\phi\) 有上端，二阶导有严格正下端，与斜率有界矛盾。设在 \(u_*\) 处 \(\phi'=0\)。函数
\[
              E=(\phi')^2+2c e^{-\phi}
\]
在 \(u_*\) 右侧非减，左侧非增，因 \(E'=2\phi'(\phi''-c e^{-\phi})\)。两端 \(\phi\to+\infty\)。比较两端与最小点，得到对每个 \(u,v\)
\[
 2c e^{-\phi(u)}\le 2c e^{-\phi(u_*)}\le\min\{(p_1-l)^2,(r-p_1)^2\}.
\]
在 \(u=0,v=0\) 有 \(\phi(0)=0\)。上式给 H14 首行，进而有 H13。比较 \(E(0)\) 和同侧无穷端的极限，则得 H14 第二行。必须用同侧，另一端只上控 \(E(u_*)\)。

若记 \(\Delta=r-l,\ \delta=\min(\ell-l,r-\ell)\)，H14 还给
\[
           4\pi^2 D\le (\sqrt{2\Delta\delta}-\delta)^2 .
\]
例如 \(\ell\) 在右半段。若 \(p_1\ge\ell\)，可直接用 \(\delta^2\)。若 \(p_1<\ell\)，置 \(z=p_1-l\)，同时可用 \(z^2\) 和 \(\delta(2\Delta-\delta-2z)\)。二者交点给所列上端。另一半对称。

**等号。** 若 H13 等号成立且 \(D>0\)，则 \(p_1=(l+r)/2\)，在 \(v=0\) 有 \(u_*=0\)。两端与中心的 \(E\) 相同，故 \(\phi''=c e^{-\phi}\) 在全实轴成立。解初值问题得
\[
    H(u,0)=e^{p_1u}\cosh^2(\Delta u/4).
\]
在联合剖面上有 \(\log H(w)\ge p\cdot w\)，原点取等。因短立方置换对称，\(p=(p_1,p_1,p_1)\)。在 R1 的标量条件内该常数可达。取 \(w=u_1+u_2+u_3,\ d\le-\sigma\) 和 \(H=e^{dw}\cosh^2(\Delta w/4)\)。三个斜率的权为 \(1:2:1\)，且 \(\mathcal V_1 H=(\Delta^2/8)e^{dw}\)。令 \(U=\Delta^2 e^{dw}/(8\pi^2)\) 即可。它仍缺少真实换基条件，不能当作 Wilson 构造。
