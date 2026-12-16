# 第 114 轮　严格余量的平方谱排除 \(D>0\)

固定 [R3–R6](../physical-rigid113/README.md) 的同一张双长轴剩余表和两根旁观边。使用 [M1–M6](../physical-modular113/POSITIVE.md) 和 [P1、P4–P10](../physical-pack113/README.md)。原历史、共同减法、费用条件、提取和伸长的量词保持不动。在这张表上有

\[
 \boxed{D=8\omega_0\{0\}=0.}                                            \tag{E1}
\]

下文仅对上述输入作推论。没有从 Wilson 原格证明输入条件，也没有排除 \(D=0\) 时的严格锥内根、精确光状根与混合谱，更未由此证得原历史正质量间隙。

**证明路线。** 若 \(D>0\)，沿纵整数平移，严格余量计数的条件密度为一个整除函数。减掉这份密度后，对计数误差取平方谱。小实部的第二次对数平均产生一个在两实端点上有模变换律的正测度。基本域中的原始整数方向计数给出低频三次界。高频一次界再逼迫纵整数的边缘谱奇异。于是长余量窗的计数误差可以取到一个平方谱奇异的平稳极限。计数取模一却只看到算术密度。不同纵整数的这些密度几乎处处有理线性无关，故极限误差取模一为独立均匀变量。最后用有限维覆盖排除这种平稳序列。

以下用 \(e(u)=\exp(2\pi i u)\)。只列 \(m>0\)、\(W_{mi}<\infty\) 的编号，写
\[
 P_m=2\pi m,\quad V=(W_{mi}-P_m)/2,\quad U=P_m+V,\quad
 N_m^0=\sum_{i:V>0}\delta_V,\qquad S_m(b)=\int v e^{-bv}\,dN_m^0(v).
\]
保留正整数重数。\(m\le0\) 时暂补空表。\(v=0\) 的光状根从头到尾不计。

## 1　较大行的平方尾与平稳极限

对每个固定 \(b>0\)，有
\[
 \limsup_{X\to\infty}\frac1X\sum_{1\le m\le X}
                  S_m(b)^2{\bf1}_{S_m(b)>K}\ \lesssim_b K^{-2}
                          \qquad(K\ge1).                             \tag{E2}
\]
证明先取 \(X<m\le2X\)。在 P10 取零角、温度 \(b\) 和固定非负光滑紧支撑 \(\psi\)，在 \([-1,1]\) 上至少为一。于是对 \(2\pi X\le h\le(4\pi+1)X,\ 1\le L\le X\)，
\[
  R_X(h,L)\le C_b+|E_X(h,L)|,\qquad
               \int |E_X(h,L)|^2\,dh\lesssim_b X/L^3 .
\]
这里 P10 的一致 \(o(1)\) 已并入常数。取 \(L=\kappa K\)，其中 \(\kappa>0\) 充分小且固定，先考虑 \(K\) 大、\(X\) 充分大。把 \(S_m(b)\) 截至 \(v\le L/2\)，记为 \(S_m^\circ\)。凡 \(S_m^\circ>K/2\)，在整个 \(P_m\le h\le P_m+L/2\) 上，该行对 \(R_X\) 的贡献至少为 \(e^{-4\pi-1}S_m^\circ/L>2C_b\)。在这些段的并上有 \(|E_X|\ge R_X/2\)。即使段相交，非负数之和的平方仍控制平方之和，故
\[
     L^{-1}\sum_{S_m^\circ>K/2}(S_m^\circ)^2\lesssim_b X/L^3.
\]
截去的部分至多为 \(e^{-bL/4} S_m(b/2)\)，总平方用 P1。若 \(S_m(b)>K\) 且 \(S_m^\circ\le K/2\)，则原值至多为截去部分的两倍。由此得到该二进段上的估计。固定 \(K\) 先对充分大的二进段相加，有限初段在极限中消失，小 \(K\) 用 P1。这就证明 E2。

在 \(\widehat{\mathbb Z}\times\mathcal N((0,\infty))^{\mathbb Z}\) 上取以下概率极限。第一坐标保留所有有限余类，第二坐标为逐行的局部有限整数点测度，赋局部弱拓扑。对 \(a>0\) 用权 \(4\pi a e^{-4\pi a k}\) 取
\[
        \left(k,(N^0_{k+m})_{m\in\mathbb Z}\right),\qquad k\ge1,
\]
再用 \(L^{-1}da/a,\ e^{-L}<a<1\) 混合。总质量趋于一，可先归一化。由 P1、紧余量段上 \(v e^{-bv}\) 的正下端和 Abel 分部求和，各固定行在任一紧段的期望点数一致有界。逐行穷竭、用 Markov 不等式和对角提取得共同弱极限，记作
\[
                        (M,(N_m)_{m\in\mathbb Z}).
\]
点碰撞把整数重数相加，紧段上点数有界的极限仍为整数点测度。移一行只改变首项和因子 \(e^{4\pi a}\)，在 \(a\downarrow0\) 时总变差代价趋零，故此概率律对 \(M\mapsto M+1,\ N_m\mapsto N_{m+1}\) 平稳。\(M\) 服从 Haar 概率。以下第一次平均均沿这同一列 \(L\to\infty\)。

为说明逐行平方尾在这种混合下仍可用，若 \(u_k\ge0\) 且
\(\limsup_n n^{-1}\sum_{k\le n}u_k\le A\)，则
\[
   \limsup_{\tau\downarrow0}\tau\sum_{k\ge1}e^{-\tau k}u_k\le A .
\]
这是把左侧未取极限的量写成
\(\tau(1-e^{-\tau})\sum_{n\ge1}e^{-\tau n}\sum_{k\le n}u_k\)。
固定整数平移不改变该上端。取 \(\tau=4\pi a\) 后再按 \(da/a\) 对数平均，有限首段可略去。

由 R3 和 Abel 分部求和，在 \(M\equiv j\bmod q\) 上计入该事件概率后的期望点测度为
\[
       \frac{\pi D}q\sum_{d\mid q}\frac{c_d(j+m)}{d^4}\,dv .
\]
这里 \(2V\) 是 R3 的余量，\(2\pi k\) 是纵坐标。E2 也转移到这些 Abel 平均，故紧段上的一、二阶矩对连续测试均可取极限。于是
\[
 \begin{split}
 \mathbb E[N_m(dv)\mid M]&=\rho_m\,dv,\qquad X_m=N_m-\rho_m\,dv,\\
 \rho_m&=\pi D\sum_{d\ge1}\frac{c_d(M+m)}{d^4}
      =\frac{\pi D}{\zeta(4)}\prod_p
          \left(\sum_{\ell=0}^{v_p(M+m)}p^{-3\ell}\right).
 \end{split}                                                         \tag{E3}
\]
首级数由 \(|c_d|\le d\) 绝对一致收敛。按有限角色投影只留下 \(d\mid q\)。末式将 \(c_d(n)=\sum_{j\mid d,\ j\mid n}j\,\mu(d/j)\) 代入，\(\mu\) 为 Möbius 函数。这里 \(\mathbb E\rho_m=\pi D\)，且当 \(D>0\) 时 \(\rho_m\) 有统一正下端和有限上端。

对 \(\Re B>0\) 置
\[
  F_m(B)=\int v e^{-Bv}dX_m(v),\qquad
  F_m^+(B)=\int v e^{-Bv}dN_m(v)=F_m(B)+\rho_m/B^2,\quad
  \mathcal V(B)=\mathbb E|F_0(B)|^2.
\]
延伸到这些非紧测试时须排除质量逃向 \(v=0\)。由 P4–P5 在实轴零角，
\(\sum_m e^{-sP_m} S_m(b)\sim D/(2b^2s)\) 当 \(D>0\)，一般地乘 \(s\) 后极限为 \(D/(2b^2)\)。确实 \(A_{b,0}(s)\) 的倒数项指数小，去掉 \(e^{-sV}\) 可用 \(b\) 和 \(b-\epsilon\) 夹逼后送 \(\epsilon\downarrow0\)。因此原 Abel 期望恰趋于 \(\pi D/b^2\)，全由 E3 在开半轴上的积分用完。先对紧段取连续截断，余项的一阶矩趋零，再由 E2 将余项的二阶矩夹为 \(K\) 乘一阶矩加 \(O_b(K^{-2})\)。这就给出上述热测试的全部固定行间二次矩收敛。取导数时用较小的实部支付多项式。同样有
\[
 \mathcal V(b+it)\le \mathbb E|F_0^+(b+it)|^2
    \le \mathbb E|F_0^+(b)|^2\lesssim b^{-4/3}\quad (b\ge1).          \tag{E4}
\]
第一步用条件正交。末步用 \(F_0^+(b)\le F_0^+(1)\)，E2 给出上界
\(K\pi D/b^2+C/K^2\)，取 \(K=b^{2/3}\)。在此及后文常数可依赖固定剩余表。

## 2　先在固定复温度取平方谱

令 \(\nu_B\) 为 \(F_m(B)\) 关于 \(m\) 的平方谱，即圆周上的正测度，约定
\[
      \int e(n\theta)\,d\nu_B(\theta)
       =\mathbb E F_n(B)\overline{F_0(B)},\qquad \nu_B(\mathbb T)=\mathcal V(B).
\]
在 \(\theta\) 实线上用周期提升。取 \(z=x+iy\) 在上半平面，\(B=-iz=y-ix\)。我们需要一个温度随角变动的正测度
\[
                 \eta_z(d\theta)=\nu_{y+i(\theta-x)}(d\theta).        \tag{E5}
\]
右式按以下含义使用，避免对一族测度直接在变动的零测集上取值。

具体地，在平移的酉算子谱表示中，把 \(F_0(B)\) 记为向量场 \(f_B(\theta)\)，平移乘 \(e(\theta)\)，共同基准测度为有限正测度 \(\kappa\)。只需 \(F_0(B)\) 在可数稠密温度和全部整数平移生成的可分子空间。由 \(L^2\) 全纯性，在任一内圆盘中取幂级数，半径略缩小时系数范数乘半径幂之和有限。因此可在共同的 \(\kappa\) 几乎处处取逐纤维全纯版本，且每个内紧集上逐纤维上确界的平方可积。用可数圆盘和稠密点拼合即可。E5 定义为
\(\|f_{y+i(\theta-x)}(\theta\bmod1)\|^2d\kappa(\theta)\)，其中 \(\kappa\) 也作周期提升。尤其对非负测试函数可以换序，并有
\[
   \int_0^1 dx\int_{\mathbb R}h(\theta-x)\,d\eta_{x+iy}(\theta)
                       =\int_{\mathbb R} h(t)\mathcal V(y+it)\,dt . \tag{E6}
\]
这是按 \(\theta\bmod1\) 分组再用所有整数平移铺满 \(t\) 轴。更一般地，对两实轴上的非负 Borel 函数 \(G\) 有
\[
 \int_{\mathbb R}dx\int G(\theta,x)\,d\eta_{x+iy}(\theta)
       =\int_{\mathbb R}dt\int G(\theta,\theta-t)\,d\nu_{y+it}(\theta) .
\]
此式直接由共同基准测度下的 Fubini 换序得到。

对 P4 的零角函数，第一次平均给出局部弱极限
\[
 \begin{split}
 \mu_z(d\theta)
  &:=\lim_{L\to\infty}\frac{4\pi}{L}
            \int_{e^{-L}}^1 |A_{-iz,0}(a+i\theta)|^2\,da\,d\theta\\
  &=\eta_z(d\theta)+
       \sum_{\substack{r=p/q\in\mathbb Q\\ q>0,\ (p,q)=1}}
                 \frac{(\pi D)^2}{q^8|z-r|^4}\,\delta_r(d\theta).
 \end{split}                                                        \tag{E7}
\]
为核对，先固定热参数 \(C\)，对
\(\sum_{m\ge1}e^{-2\pi am}e(-m\theta)\int v e^{-Cv}dN_m^0\)
取平方。记 \(b_k(C)=\int v e^{-Cv}dN_k^0(v)\)，则乘 \(4\pi a\) 后的第 \(n\) 个矩为
\[
      e^{-2\pi an}\sum_{k\ge1}4\pi a e^{-4\pi ak}
                      b_{k+n}(C)\overline{b_k(C)} .
\]
这里用补空行约定。由 §1 取极限即得 \(F_m^+(C)\) 的平方谱。两个不同参数间的交叉项同理。由 P1 和 Parseval，平方总质量在参数内紧集上一致有界。现在在小角段上将 \(C=B+i\theta\) 按段中心作幂级数展开，缩圆后的尾项在这些加权 \(L^2\) 范数中一致几何小。这可直接用略大圆上的 Cauchy 公式和上一总质量界。把 \(C\) 再换成 \(C+a\) 的费用趋零。以分割单位覆盖紧角段，得到所需变温极限。最后 E3 的条件均值与误差在所有行上正交，\(\rho_m\) 的各个既约角色的系数为 \(\pi D/q^4\)，故条件均值的平方谱正是 E7 的原子和。系数 \(4\pi\) 来自 \(P_m=2\pi m\) 后取平方。

**模变换。** 对 \(\gamma=\left(\begin{smallmatrix}a_1&b_1\\c&d\end{smallmatrix}\right)\in SL_2(\mathbb Z)\)，有
\[
  d\eta_{\gamma z}(\gamma\theta)
       =\frac{|cz+d|^4}{|c\theta+d|^4}\,d\eta_z(\theta),\qquad
  \eta_z(\mathbb Q)=0.                                               \tag{E8}
\]
此处左边表示把像集的质量拉回原变量。先证 \(\mu_z\) 在实极点外的变换。平移来自整数纵标记。反演用
\[
        A_{B,0}(T)=L_{B,0}(T)-B^{-2}A_{1/B,0}(1/T),
                    \qquad T=a+i\theta .
\]
P4 对复 \(B\) 由全纯延拓成立。由 M2 得 \(|c''(s)|\le c''(\Re s)\)，故 P5 的增长界和小温度主项仍对每个固定 \(\Re B>0\) 成立。在避开零点的紧角段上 \(L_{B,0}\) 有界，平方及交叉项在 E7 中均消失。令 \(T'=1/T\)，则
\[
     da\,d\theta=|T|^4\,d(\Re T')\,d(\Im T'),\qquad
     \Re T'\asymp a,\quad \Im T'\to-1/\theta .
\]
在此段 \(a\int |A_{B,0}(a+i\theta)|^2d\theta\) 一致有界，由 P7、P9 对 \(\Re B\) 即得。故对数截断两端改变固定倍率的费用为 \(O(1/L)\)，测试函数和 Jacobian 的一致趋近也足够。这就给出反演律。E7 的显式原子直接满足同一律，因为 \(\gamma(p/q)\) 的新分母为 \(|cp+dq|\)。

还要排除反演在零角漏失的质量。由 P5，
\[
       a L_{B,0}(a+iau)\longrightarrow
                     \frac{D}{2B^2(1+iu)} .
\]
在 \(|\theta|<\delta\le1\) 上用 \(u=\theta/a\)，\(|a L_{B,0}(a+iau)|\lesssim_B(1+|u|)^{-1}\)，其平方在 E7 的归一化下给出零点质量 \((\pi D)^2/|B|^4\)。倒数项由 P8、P9 在二进角段相加，满足
\[
 \limsup_{a\downarrow0} a\int_{|\theta|\le\delta}
              |A_{1/B,0}(1/(a+i\theta))|^2d\theta \lesssim_B\delta^3 .
\]
P8 的上端只用绝对权，故复参数可取实部，\(|\theta|\le2a\) 的指数小界同样有效。由 Cauchy 不等式再送 \(\delta\downarrow0\)，零点原子已由 E7 全部扣尽。其余有理点通过平移与非零处反演的 Euclid 算法送到零。因此 E8 可对全部群元素使用，复合中删去的极点均无质量。

## 3　基本域与两种频率上界

令
\[
     d\lambda_z(\theta)=\frac{y^4}{|z-\theta|^4}d\eta_z(\theta),
       \qquad M_2(z)=\lambda_z(\mathbb R).
\]
由 E8，\(\lambda_{\gamma z}=\gamma_*\lambda_z\)。在基本域
\(\mathcal F=\{|\Re z|\le1/2,\ |z|\ge1\}\) 上有
\[
                 \int_{\mathcal F} M_2(z)\,\frac{dx\,dy}{y^2}<\infty .
                                                                        \tag{E9}
\]
确实 E6 给出
\[
       \int_0^1 M_2(x+iy)dx
         =\int_{\mathbb R}\frac{y^4\,\mathcal V(y+it)}{(y^2+t^2)^2}dt
         \lesssim y^{-1/3}\qquad(y\ge1)
\]
由 E4，余下 \(y\ge\sqrt3/2\) 的有界段用 P1。只需这个积分界。

对 \(0<s\le1/2\) 置
\[
   J_s(T)=\int_s^{2s}y^3\frac{dy}{y}
                    \int_{|t|\le T}\mathcal V(y+it)\,dt .
\]
则
\[
 \boxed{\quad J_s(T)\lesssim
    \begin{cases}
       (s+T)^3,&0<T\le1,\\
       T,&T\ge1 .
    \end{cases}\quad}                                               \tag{E10}
\]
第一行证明如下。用 E6 换序并把 \(0\le\Re z'<1,\ s\le\Im z'\le2s\) 展开到基本域。模去像点的整数平移后，代表矩阵由互素底行 \((c,d)\) 模同时变号唯一编号。这一铺砌也可直接核对。取最小非零 \(|cz+d|\) 后作整数平移即进基本域，在基本域内部非平凡的非平移变换严格降低高度，故内部不重。边界在 \(dx\,dy\) 下为零。令 \(z'=\gamma z,\ \theta'=\gamma\theta,\ y'=\Im z'\)。每项的测度变为
\[
          |z'-\theta'|^4\,d\lambda_z(\theta)\,
                            \frac{dx\,dy}{y^2}.
\]
这里 \(y'^3\,dy'/y'\,dx'=y'^4\,dx'\,dy'/y'^2\)。

固定 \(z,\theta\)，考虑 \(s\le y'\le2s,\ h\le|z'-\theta'|<2h\) 的各项，其中 \(h\ge s\)。向量 \(C=cz+d\) 满足 \(|C|^2=y/y'\)。不同原始底行的方向模 \(\pi\) 至少相隔 \(s\)，因平行四边形面积至少为 \(y\)，而 \(|C_1 C_2|\le y/s\)。又 \(C\) 和 \(z-\theta\) 的夹角满足
\[
 \left|\sin\angle(C,z-\theta)\right|
       =\frac{y|c\theta+d|}{|C|\,|z-\theta|}
       =\frac{y'}{|z'-\theta'|}\le 2s/h .
\]
故该壳至多 \(O(1+1/h)\) 项，包括 \(h\asymp s\) 的情形。每项费用至多 \((2h)^4\)。对 \(h=s,2s,\ldots\) 加到 \(2s+T\)，由 E9 得第一行。这一步保留了角宽，并未把所有 \(O(1/s)\) 个方向都计入每个壳。

第二行用点测度的非负性。先换回 \(F^+\)，由 E3 有
\[
         \mathbb E|F_0^+(y+it)|^2
             =\mathcal V(y+it)+\frac{\mathbb E\rho_0^2}{(y^2+t^2)^2}.
\]
第二项在整轴上的积分为 \(O(y^{-3})\)。故 \(J_s(1)\) 的界对未减均值的读数仍成立。任给 \(t_0\)，在 \([t_0-1/2,t_0+1/2]\) 的平方积分至多为零点附近 \([-1,1]\) 上平方积分的两倍。证明是用 \(2(1-|t-t_0|)_+\) 控制区间，把平方写成两份正测度的积分。三角核的 Fourier 变换非负，平移产生的相位绝对值为一。覆盖 \([-T,T]\) 后再去均值即得 E10 第二行。

## 4　第二次对数平均，及纵频率的奇异性

现在 §1 的平稳律已经固定。另取 \(J\to\infty\)，令
\[
  d\sigma_J(\theta,t)=\frac1J\int_{e^{-J}}^1
                   y^3\,d\nu_{y+it}(\theta)\,dt\,\frac{dy}{y}.
\]
在 \(\theta\in\mathbb T,\ t\in\mathbb R\) 上先逐二进段应用 E10，再提取局部弱极限 \(\sigma\)，有
\[
 \sigma\{|t|\le T\}\lesssim
     \begin{cases}T^3,&0<T\le1,\\ T,&T\ge1 .\end{cases}
 \qquad
 \sigma\{t=0\}=0,\qquad \int t^{-2}d\sigma<\infty .                  \tag{E11}
\]
更具体地，\(0<T\le1\) 时 \(\sigma_J\{|t|\le T\}\lesssim T^3+1/J\)，\(T\ge1\) 时上端 \(O(T)\) 对 \(J\ge1\) 一致。E11 中的逆平方积分按二进段相加，只对极限使用。

将周期提升后的 \(\sigma\) 换成坐标 \((\theta,x)\)，其中 \(x=\theta-t\)，记作 \(\Sigma\)。它在同时平移 \((\theta,x)\mapsto(\theta+1,x+1)\) 下不变。对有限实端点以及有限像点有
\[
 \boxed{\qquad d\Sigma(\gamma\theta,\gamma x)
       =|c\theta+d|^{-4}|cx+d|^{-4}d\Sigma(\theta,x).\qquad}       \tag{E12}
\]
事实上 E6 的换序把取极限前的三变量测度写成
\[
                 d\Xi=y^2\,dx\,dy\,d\eta_{x+iy}(\theta).
\]
由 E8 和面积变换，
\[
        d\Xi(\gamma\theta,\gamma z)
             =|c\theta+d|^{-4}|cz+d|^{-4}d\Xi(\theta,z).
\]
在避开两处实极点的紧集上，\(\Im\gamma z\asymp y\) 当 \(y\to0\)，逆变换在对应的紧集上也成立。以支撑于这种紧集的连续测试取极限，两个下截断只差固定倍率的一段，由 E10 的有界 \(t\) 估计，除以 \(J\) 后消失。上截断及离开实轴的固定部分也为 \(O(1/J)\)。其中测试像点靠近实轴时，因避开逆变换极点，原点也必靠近实轴。余下的权和实坐标一致收敛。由此得 E12，后文只在离开极点的集合上使用。

**关键结论。** 有限正测度
\[
        \Lambda(d\theta)=\frac8\pi\int_{t\ne0}t^{-2}
                                         d\sigma(\theta,t)          \tag{E13}
\]
在圆周上奇异。只需证明每个
\[
     K=\{0\le\theta<1,\ \delta\le|\theta-x|\le A\},
                 \qquad 0<\delta<A<\infty
\]
上 \(\Sigma|_K\) 向 \(\theta\) 的投影奇异，因为可取可数穷竭且 E11 不留对角质量。

固定 \(L\ge16\)。对 \(Q\le q<2Q,\ 0<p<q,\ (p,q)=1\) 取
\[
  r=p/q,\qquad I_{p,q}=\left(r+\frac1{Lq^2},r+\frac2{Lq^2}\right).
\]
取 \(0\le a_1<q\) 满足 \(a_1p\equiv-1\bmod q\)，用底行 \((q,-p)\) 和首项 \(a_1\) 的矩阵。则
\[
                  \gamma u=\frac{a_1}q-\frac1{q^2(u-r)} .
\]
在 \(K\cap\{\theta\in I_{p,q}\}\) 上，充分大 \(Q\) 时
\(\delta/2\le|x-r|\le A+1\)，故 E12 的质量放大至少 \(c_A L^4\)。同时
\[
   \left|\gamma x-\frac{a_1}q\right|\le \frac2{\delta Q^2},\qquad
     L/2<\frac{a_1}q-\gamma\theta<L .
\]
这些 \(a_1/q\) 互异，间距至少 \(1/(4Q^2)\)，所以各像集重叠至多 \(C_\delta\) 次。全部像都在
\(-1\le x'\le2,\ |\theta'-x'|\le L+1\)。E11 的上端也适用于把 \(x'\) 限在一个周期内，因为两坐标的周期行动相同，而 \(\theta'-x'\) 保持不变。于是
\[
   \Sigma\left(K\cap\left\{\theta\in\bigcup I_{p,q}\right\}\right)
                          \lesssim_{\delta,A} L^{-3}.               \tag{E14}
\]

反向，若此投影有质量 \(m_*>0\) 的绝对连续部分，则对每个固定 \(L\)，E14 左边在 \(Q\to\infty\) 的下极限至少为 \(c m_*/L\)。给出初等细节。各段互不相交，因不同 \(p/q\) 相隔至少 \(1/(4Q^2)\)。每个固定子区间 \(I\subset(0,1)\) 的中半段内至少有 \(c|I|Q^2\) 个这样的既约分数，\(Q\) 充分大时成立。确实先计全部分数，再扣掉分子分母共同为 \(d\ge2\) 的倍数的分数。对长度为 \(\ell\) 的段，每个 \(d\) 的计数为
\((3/2)\ell Q^2/d^2+O(Q/d+1)\)，总误差 \(O(Q\log Q)\)，而 \(\sum_{d\ge2}d^{-2}<1\)。每段 \(I_{p,q}\) 长至少 \(1/(4LQ^2)\)，故对区间成立所需覆盖下端。对非负阶梯密度相加，再以任意小 \(L^1\) 误差逼近绝对连续部分即可。现在送 \(L\to\infty\) 与 E14 矛盾，E13 的奇异性得证。

这里没有假设平方谱只有有理原子，也没有删去无理原子或奇异连续部分。E14 专门排除了第二次平均中纵向投影的绝对连续部分。

## 5　从热权回到整数窗，保留同一个奇异上界

固定 \(H\ge1\)。独立于平稳律选取 \(h\) 在 \([H,2H]\) 上均匀，\(y\) 按 \(J^{-1}dy/y\) 在 \((e^{-J},1)\) 上分布。再给定 \(y\) 取中心 \(u>0\)，概率密度 \(4y^3u^2 e^{-2yu}\)。定义实平稳序列
\[
     Y_m=\frac1{u e^{-yu}}\int_{(u,u+h]}v e^{-yv}\,dX_m(v).
\]
中心的密度使平方分母恰好约掉。对任意有限复数列 \(c_m\)，写 \(P(\theta)=\sum_m c_m e(m\theta)\)，有
\[
  \mathbb E\left|\sum_m c_mY_m\right|^2
     \le\frac2\pi\int |P(\theta)|^2
           \mathbb E_h\left|\frac{e^{iht}-1}{t}\right|^2
                                             d\sigma_J(\theta,t).
                                                                        \tag{E15}
\]
先在平方积分中把 \(u>0\) 扩成整轴，\(X_m\) 补零到负轴。对 \(u\) 用 Fourier 核 \(e^{-itu}\) 的 Plancherel 公式，窗积分是卷积，热权测度的变换恰为 \(F_m(y+it)\)。固定 \(y>0\) 时总变差有二阶矩，故卷积属于 \(L^2\)，换序合法。系数为 \(4/(2\pi)\)。

沿 §4 的列先让 \(J\to\infty\)，保持 \(H\) 固定。E15 右边在零点连续有界，尾用 \(4/t^2\) 和 E11 之前的一致一次上端，故收敛到换成 \(\sigma\) 的积分。此时才在零点附近也改用 \(4/t^2\)。由 E11、E13，
\[
         \limsup_{J\to\infty}\mathbb E\left|\sum_m c_mY_m\right|^2
                              \le \int |P(\theta)|^2d\Lambda(\theta).
                                                                        \tag{E16}
\]
这个上界与 \(H\) 无关。无需在两次极限中假设二阶矩完全保留。

另一方面，在 \(u<v\le u+h\) 上有
\[
   \left|\frac{v e^{-yv}}{u e^{-yu}}-1\right|\le h/u+yh .
\]
由 E3，\(\mathbb E |X_m|(dv)\le2\pi D\,dv\)，且 \(\mathbb E(1/u\mid y)=y\)，于是
\[
    \mathbb E\big|Y_m-N_m((u,u+h])+\rho_m h\big|
                          \le C D H^2/J .                          \tag{E17}
\]
由于 \(N_m((u,u+h])\) 是整数，对每个有限整数列 \(k_m\)，
\[
      \lim_{J\to\infty}\mathbb E e\!\left(\sum_m k_mY_m\right)
          =\mathbb E\frac1H\int_H^{2H}
                       e\!\left(-h\sum_m k_m\rho_m\right)dh .      \tag{E18}
\]
在此处若把严格余量计数换成连续密度，E17 仍可成立，E18 会失效。

## 6　算术密度有理线性无关

若 \(D>0\)，对每个非零有限整数列 \(k_m\) 有
\[
                    \mathbb P\left(\sum_m k_m\rho_m=0\right)=0 .    \tag{E19}
\]
设支撑为 \(S\)，选 \(m_0\in S\)，记 \(r=|S|\)。只看充分大的素数 \(p\)，使 \(S\) 中各数模 \(p\) 互异且 \(p>2r+2\)。\(M\) 的各 \(p\) 分量独立。先揭示是否 \(p\mid M+m\) 对某个 \(m\in S\setminus\{m_0\}\) 成立，若是则揭示该整个分量并排除此素数。有限个小素数也全部揭示。被排除的大素数的倒数和几乎处处有限，因为期望至多 \((r-1)\sum_p p^{-2}\)。素数倒数和发散，故剩余素数的倒数和仍几乎处处发散。发散性也可由有限 Euler 乘积支配调和部分和直接得到。

给定已揭示信息，所有 \(m\in S\setminus\{m_0\}\) 的 \(\rho_m\) 均已固定。余下各素数独立，且在 \(m_0\) 的因子非平凡的概率为 \(q_p=1/(p-r+1)\)。取对数后，随机增量在命中时严格正。可把命中写成独立的两次选择，先以概率 \(2q_p\) 激活，再抛公平硬币，另独立抽好命中时的正增量。几乎处处有无限次激活，这由独立性和 \(\sum q_p=\infty\) 得到。揭示激活集合和增量，再只留前 \(n\) 个激活位置的公平硬币未揭示。任何一个指定总和对应的子集族都是反链，至多有 \(\binom n{\lfloor n/2\rfloor}\) 个。证明是随机排列的前缀链至多命中一次，大小为 \(j\) 的指定子集命中概率为 \(1/\binom n j\)。故单点概率至多 \(\binom n{\lfloor n/2\rfloor}/2^n\to0\)。E3 的乘积有统一收敛的对数尾，以上条件化合法。于是给定其余量后 \(\rho_{m_0}\) 无原子，E19 成立。

由 E19、支配收敛，E18 的右边在 \(H\to\infty\) 时对任何非零列均趋零。对每个固定 \(H\)，由 E16 对单坐标的上界和逐坐标紧性，沿子列取 \((Y_m)\) 在 \(\mathbb R^\mathbb Z\) 上的平稳概率极限。弱收敛下非负连续二次函数的积分下半连续，故 E16 右边仍是极限的上界，E18 的有界连续角色读数完整保留。再送 \(H\to\infty\) 并同样取子列，得到一个平稳实序列 \((Z_m)\) 满足
\[
 \begin{split}
   \mathbb E\left|\sum c_m Z_m\right|^2
                &\le\int\left|\sum c_m e(m\theta)\right|^2d\Lambda(\theta),\\
        (Z_m\bmod1)_{m\in\mathbb Z}
                &\ \text{为独立均匀圆周变量。}
 \end{split}                                                         \tag{E20}
\]
第二行来自每个有限维圆环上的角色唯一性。这里先完成第一次行平移平均，再做第二次余量平均，最后才增大窗宽。

## 7　有限维覆盖矛盾

给出 E20 不可能的直接证明。取 \(\epsilon=1/100\)。由 E13，存在紧零测集 \(K_0\subset\mathbb T\) 使 \(\Lambda(K_0^c)\) 任意小。令
\(v_n(\theta)=(e(j\theta))_{0\le j<n}\)。把圆周等分成 \(\lceil n/\alpha\rceil\) 格，\(\alpha>0\) 固定且足够小。取所有碰到 \(K_0\) 的格中心的 \(v_n\)，实部与虚部在 \(\mathbb R^n\) 张成子空间 \(L_n\)。所取格数为 \(o(n)\)，因为它们的并包含在 \(K_0\) 的缩小邻域内，长度趋零。故 \(\dim L_n=o(n)\)。在 \(K_0\) 上
\[
           \|(I-\Pi_{L_n})v_n(\theta)\|^2\le4\pi^2\alpha^2 n ,
\]
其中实投影按复线性延拓。对 \(L_n^\perp\) 的实正交基逐项用 E20，写 \(Z^{(n)}=(Z_0,\ldots,Z_{n-1})\)，得到
\[
  \mathbb E\,\mathrm{dist}(Z^{(n)},L_n)^2
        \le n\left(\Lambda(K_0^c)+4\pi^2\alpha^2\Lambda(\mathbb T)\right).
\]
可令括号小于 \(\epsilon^2/4\)。又 \(\mathbb E\|Z^{(n)}\|^2\le n\Lambda(\mathbb T)\)。因此取固定充分大 \(R\)，至少一半概率下 \(Z^{(n)}\) 距 \(L_n\) 不超过 \(\epsilon\sqrt n\)，且范数不超过 \(R\sqrt n\)。

用半径 \(\epsilon\sqrt n\) 的网覆盖 \(L_n\) 中半径 \(R\sqrt n\) 的球，所需点数至多 \((1+2R/\epsilon)^{o(n)}\)，由极大分离集的互不相交半径减半球体积比较即得。上述事件要求 \(Z^{(n)}\) 在某个网点的 \(2\epsilon\sqrt n\) 内。因此至少一半坐标与该网点的对应坐标相差至多 \(3\epsilon\)，取模一后圆周距离仍至多 \(3\epsilon\)。由独立均匀性，每个网点的概率至多
\[
             2^n(6\epsilon)^{n/2}=(24\epsilon)^{n/2}.
\]
乘网点数后趋零，矛盾。故 \(D>0\) 不可能。由 M1 的非负性得 E1。

## 8　一个可直接使用的平方和推论

对每个 \(b>0\) 和固定正紧余量段 \(I\subset(0,\infty)\)，有
\[
   \sum_{m\le X}S_m(b)^2=o_b(X),\qquad
   \sum_{m\le X}N_m^0(I)^2=o_I(X).                                  \tag{E21}
\]
确实 §1 的实轴极限和 E1 给 \(X^{-1}\sum_{m\le X}S_m(b)\to0\)，取 \(s=1/X\) 以非负性去热权即可。对 \(S_m(b)\le K\) 用 \(S_m(b)^2\le K S_m(b)\)，其余用 E2，最后送 \(K\to\infty\)。第二式用 \(v e^{-bv}\) 在 \(I\) 上的正下端。

在 P9 的记号下还可得 \(Q_b(X)=o_b(X)\)。将 \(V\) 分到 \([j,j+1)\)，固定 \(j\) 时，不同纵整数所用的 \(U\) 单位段互不相交，该组平方范数的平方至多
\[
       e^{-bj}\sum_{m\ge1}e^{-2(P_m-1)/X} S_m(b/2)^2 .
\]
取平方根对 \(j\) 相加，再用 E21 和 Abel 分部求和即得。故在任何固定紧角段上，P7 还给
\(a\int |A_{B,0}(a+i\theta)|^2d\theta\to0\) 对每个 \(\Re B>0\) 成立，此处无需对数平均。

## 9　作用范围、反查与复算

* **正向衔接。** 在 R3、P1–P10 和 M1–M6 的共同条件下，E1 使 R2、R3、M14 的 \(D\) 主项消失，且由 R4 得非零纵行总热和为 \(o(y^{-2})\)。这个小量没有给出非零纵行全空，不能在缺少下一步的情况下推为质量间隙。
* **需要逐项反查的地方。** E2 按重叠窗的平方计费。E7 先固定复温度，再恢复 \(U\) 角度。E10 的方向计数用原始底行。E12 在两个实极点外成立。E14 用像点的第二坐标限制重叠。E16 在 \(\sigma\) 上才除以 \(t^2\)。E19 需要保留所有有限余类。E20 不要求极限保住全部方差。
* **反向对照。** 若取 \(N_m=\rho_m\,dv\)，则 \(X_m=0\)，E3 的条件均值、平方谱全部上界和变换均可原样保留。但一般 \(e(-h\rho_m)\ne1\)，E18 的替换不能做。另若各行的强度是同一常数，则 \(k_0=1,\ k_1=-1\) 使 E19 失效。只掌握无余类的平均强度也不够。
* **复算入口。** 从项目根执行下式，仅用 Python 标准库，无写入。检查有限热权与平方归一化、算术角色、模反演、角方向、两端点权、重叠界、三角核、取模对照和覆盖常数。程序不代替上游输入、弱极限及无穷论证。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-energy114/check.py
~~~
