# 按普通短圆取平均的正平方展开

[ELECTRIC (8)](ELECTRIC.md) 的普通短圆抽法对固定 \(k\) 留下一项负平方。这里保留普通抽法，把待算量暂时换成热谱熵。整套展开的每一阶和每一实分量都非负，最后用整数时长的正权和回到压强。只用有限格正热谱和真实高斯积分。

## 1　有限阶的凹函数

令 \(j\ge3\) 是暂用的普通短圆格数，取 [ELECTRIC (2)](ELECTRIC.md) 中 \(n=j\) 的 \(A\)，其余作用仍为 \(\beta\)。写
\[
 R=A/Z,\qquad B_i=\partial_{\xi_i}R
       =(\partial_{\xi_i}A-z_i A)/Z,\quad Z=\operatorname{Tr}A.
\]
\(R\) 迹一、半正定，\(z_i=\partial_{\xi_i}\log Z\)。\(i\) 遍历全部边的全部实分量。源律 \(\mu_u\) 直接由真实 \(j\) 圆和独立高斯按 (7) 给出，以下均用此律。置
\[
 R_j=T^j/Z_j,\qquad H_j=-\operatorname{Tr}R_j\log R_j .
\]
\(H_j\) 是包含所有扇区、按重数计的热谱熵。

对 \(0\le x\le1\) 定义
\[
 h_M(x)=\sum_{q=1}^M\frac{(1-x)-(1-x)^{q+1}}{q(q+1)} .
\]
每项在两端为零且非负，二阶导数为 \(-(1-x)^{q-1}\)。由对数级数或求和有 \(h_M(x)\uparrow -x\log x\)。定义
\[
 J_q=\frac1q\sum_i\sum_{a=0}^{q-1}
   \left\|(I-R)^{a/2} B_i(I-R)^{(q-1-a)/2}\right\|_{\rm HS}^2 .
\]
有
\[
 \boxed{\qquad
     \operatorname{Tr} h_M(R_j)
          =\frac12\int_0^\beta E_{\mu_u}
                           \sum_{q=1}^M J_q\,du
                \ \uparrow\ H_j .
        \qquad}                                                    \tag{32}
\]
因 \(\mathcal L A=\mathcal L Z=0\)，有
\((\mathcal L+z\cdot\nabla_\xi)R=0\)。
对 \(Z\operatorname{Tr}h_M(R)\) 作 \(\mathcal L\)，一阶变化全消。把每项的一阶标量导数写为
\((1-x)^q/q-1/(q(q+1))\)，在迹内再对矩阵取导数时须在每个位置各取一次，恰得
\[
        \mathcal L[Z\operatorname{Tr} h_M(R)]
                    =-\tfrac12 Z\sum_{q=1}^M J_q .
\]
多项式在零处为零，因此在无限维也可逐项以迹类乘积求导，无须取无穷维恒等算子的迹。高斯积分后，首端为 \(R_j\)，末端 \(R\) 秩一，所有 \(h_M\) 的迹为零，即得 (32)。单调收敛只在每个有限格上使用。

## 2　只用整数圆的读法及截断

固定 \(u,\xi\)。对 \(2\le p\le q+1\)，在 \(pj\) 的长圆上每隔 \(j\) 步复制同一源，按该长圆积分记
\[
 G_p=\frac{\operatorname{Tr}A^p}{Z^p}
      \sum_i\sum_{\ell=1}^{p-1}
       \langle(W^{(0)}_i-z_i)(W^{(\ell)}_i-z_i)\rangle_{p}.
\]
\(i\) 取全部实分量。展开每一平方中的两次整数幂得
\[
                     J_q=\frac1q\sum_{p=2}^{q+1}
                          (-1)^{p-2}{q\choose p-1}G_p.             \tag{33}
\]
确实 \(\sum_{a=0}^{q-1}{a\choose b}{q-1-a\choose c}={q\choose b+c+1}\)。每个 \(G_p\) 也非负，由 (3) 或再加上均值差的平方。**(33) 是交错和**，数值时若能用 (32) 宜保留其中的范数。所有配分比都需真实值，不能把 \(\operatorname{Tr}A^p/Z^p\) 直接换成一。二阶纯度只给 \(q=1\) 的第一项。

第 \(q\) 项的标量熵贡献至多 \(\min(x/q,1/q^2)\le\sqrt{x}\,q^{-3/2}\)。于是有显式尾
\[
       0\le H_j-\operatorname{Tr}h_M(R_j)
            \le\frac{2}{\sqrt M}\frac{Z_{j/2}}{\sqrt{Z_j}}
            \le\frac{2e^{12\beta V}}{\sqrt M}.                   \tag{34}
\]
最后一步可由 [SQUARE §1](SQUARE.md) 的去首值热迹和 \(j/2\ge1\) 得到。若避免半格热谱也可用
\(Z_{j/2}\le\sqrt{Z_{\lfloor j/2\rfloor}Z_{\lceil j/2\rceil}}\)。
固定有限物理盒的同一提取可改用物理上端，允许 \(M\) 在细化之后再送无穷。大盒情形不默认这个顺序一致。

## 3　用全正整数时长和恢复四维压强

对原目标 \(n,kn\) 取
\[
      Y_{n,k}=\sum_{j=n}^{kn-1}\frac{n}{j(j+1)}H_j .
\]
在每个有限格，
\[
 \boxed{\quad
   D_k\le Y_{n,k}\le D_k+\frac{H_n}{n+1},\qquad
   D_k\le H_n\le\frac{S_{\lfloor n/2\rfloor}}{1-\lfloor n/2\rfloor/n}.
       \quad}                                                      \tag{35}
\]
其中 \(S_v=\log Z_v-v\log\lambda\)。事实上实热时长 \(s\) 上 \(H(s)=S_s-s S_s'\) 非增，且
\(D_k=n\int_n^{kn}H(s)\,ds/s^2\)。在每个整数区间用左右端点夹住，区间权重最大为 \(1/(n+1)\)，误差望远相消得第一式。\(D_k\le S_n\le H_n\)，\(S\) 的凸性给最后一式。一般也可取 \(0<j<n\)，用 \(S_j/(1-j/n)\) 上控 \(H_n\)。

取 \(L=n^6,\ k=n^5,\ n=\lfloor t d_N\rfloor\)，给定固定 \(t>0\) 先加细后按原盒扩张。在此序中
\((n^3/V)S_{\lfloor n/2\rfloor}\)
有界。可直接将去首值热迹密度写成有限盒压强减同横截面的无限时间压强，再将两者按逐面表面误差 \(C\beta/L\) 换成无限空间量。用 [同列端点 (A44)](../../2026-12-12/physical-audit84/SCALES.md) 即得。于是
\[
 t^3 e_P(t)=
 \lim_R\lim_N \frac{n^3}{2V}
    \sum_{j=n}^{kn-1}\frac{n}{j(j+1)}
         \int_0^\beta E_{\mu_{u,j}}\sum_{q=1}^{M_N} J_{q,j}\,du,     \tag{36}
\]
其中 \(M_N=\lceil n^{12} e^{24\beta V}\rceil\) 已足够，由 (34) 得到归一误差至多 \(2/(n^3V)\)。这是正表达式的一种确定性截断，尺寸极大，未声称适合大格直接计算。原 (4) 无须这样的高阶和。

若只为**三次幂**，其实只查 \(j=n\) 即可。由 (35)，
\[
  t^3e_P(t)
  \le\liminf_R\liminf_N (n^3/V)H_n
  \le\limsup_R\limsup_N (n^3/V)H_n
  \le 2t^3 e_P(t/2).
\]
故这一单时长的 (32) 归一后在 \(t\ge1\) 一致有界，与 \(t^3e_P(t)\) 一致有界等价。指数条件作上端时直接用左式，无需损失一个二倍数。若比较全时长的衰减率，可将最后一式中的二倍估计改为 \(t^3e_P((1-\varepsilon)t)/\varepsilon\)。

## 4　何处真的需要高阶和

带符号的 (8) 被积量 \(C-|z-m|^2\) 不能仅凭正算子判成逐点非负。取 \(65\) 维上
\(K=\operatorname{diag}(4,1,\ldots,1)+10^{-4}{\bf1}{\bf1}^\top\)。
令 \(A=K^2,\ B=K|1\rangle\langle1|K\)，这是 (10) 在零端对只测第一个位置的导数。尽管 \(K\) 是逐点正的正定矩阵，
\[
   C=\operatorname{Tr}(B^2)/\operatorname{Tr}(A^2)-m^2>0,\quad
   C-(z-m)^2<-0.19,
\]
其中 \(z=\operatorname{Tr}B/\operatorname{Tr}A,\ m=\operatorname{Tr}(BA)/\operatorname{Tr}(A^2)\)。[脚本](check.py) 按两个对称块以有理数核算。该矩阵是抽象核反例，未声明是四维原裸作用。

任取等重 \(r\) 维概率谱，\(H=\log r\)，而 \(\operatorname{Tr}h_M\le\sum_{q\le M}1/q\)。因此在没有秩上端时，有限个固定阶的原短圆平均不能代替 (32) 的全部费用。
