# 正紧倍长全段的实热偏置、标量筛选与正权高频支撑

2026-12-31，条件推导。沿 [#320 Subarc §§1–4](../physical-subarc320/Subarc.md)、[Arc](../physical-subarc320/Arc.md)、[Full](../physical-subarc320/Full.md) 的同史输入，使用 [#318 Window](../physical-peaklaw318/Window.md) 和 [Below B1](../physical-peaklaw318/Below.md)。补 [#319 Filter F2–5](../physical-coldgap319/Filter.md) 在短圆的一段。只用 Full (F1) 在原热时一的真非零整数尾。

保留同一各向同性四维纯基本表示 \(SU(2)\) Wilson 历史，正边概率 Haar、反边取逆、每面一次 \(\exp[-\beta(1-\mathrm{ReTr}(U_p)/2)]\)，真实时间键、完整 Gauss 迹、整数重数、通量、真平移和指定支撑相。逐行均按实际四体积乘同一密度减法。有限物理菜单先取相容有理数据、共同分母、偶步与斜切同奇偶层，保留整步、两步及半面正核，沿原提取加细扩盒。解析与标记论证在所得同一实表上进行。先固定充分大的 \(m\)，再取晚层。没有另证这些同史前件，包括普通 S1，也没有得到 Wilson 质量隙或扩散严格正。

## 结论

记
\[
 \tau_0\le Y/T\le M,\quad 0<\tau_0\le M<\infty,\quad
 A(x)=xP(\infty,x,1,1),\quad a=A(1)\longrightarrow a_*=1/m>0,
 \qquad \log h=aT+O_m(1).
\]
原短时谱为 \(\mu_i=\mu_i(Y)\)，\(k_i\) 是长轴真整数。置
\[
 e(z)=e^{2\pi iz},\quad W_i=\mu_i/Y-a\le0,\quad
 m_i=e^{YW_i},\qquad
 H_\theta(z)=e^{-azY}\left[\sum_i e^{z\mu_i}e(k_i\theta)-h\right].
\]
\(W_i\le0\) 用 \(A(Y)/Y\le a\)。固定 \(\epsilon>0\)，以下高频指 \(Y\,\mathrm{dist}(\theta,\mathbb Z)\ge1+\epsilon\)。所有估计对逐层移动的高频同时成立，不用 \(\Delta=a-P(\infty,\infty,1,1)\) 的正下界。

* 对每个充分小的固定 \(s>0\)，写 \(\ell=\log(1/s)\)。有
\[
 \boxed{\quad |H_\theta(z)|\le C_s e^{C(s/\ell)Y},
       \qquad |\Re z-1|\le s/2,\quad |\Im z|\le s/(10\ell).\quad} \tag{1}
\]
\(C\) 不依赖 \(s\)，\(C_s\) 和起始层可依赖 \(s\)。在实段 \(|z-1|\le s\) 也成立。故负实偏置损失为 \(o(s)Y\)。

* 对固定任意 \(d>0\) 及充分大的 \(D>d\)，§5 给出 \(0\le f_Y\le1\)，支撑于 \([-2D,-d/2]\)，在 \([-D,-d]\) 上 \(1-f_Y\le e^{-cY}\)。有 \(u_0>0\) 使
\[
 \boxed{\quad
 \left|\sum_i m_i f_Y(W_i)e^{iu\mu_i}e(k_i\theta)
             -e^{-aY}h f_Y(-a)\right|\le C e^{-cY},
                      \qquad |u|\le u_0 .\quad}                    \tag{2}
\]
这里的减项保留实际多项式在 \(-a\) 的值。另取足够小的固定 \(\delta>0\)，置 \(g(\mu)=1-(\sin(\delta\mu)/(\delta\mu))^2\)，\(g(0)=0\)。缩小 \(u_0\) 后得到正权版
\[
 \boxed{\quad
   \left|\sum_i m_i f_Y(W_i)g(\mu_i)e^{iu\mu_i}e(k_i\theta)\right|
                  \le C e^{-cY},\qquad |u|\le u_0 .\quad}           \tag{3}
\]

* 固定 \(I=\{|\mu_i|\le1,\ k_i=0\}\)，也可取三个整数全零。硬删 \(I\) 后去掉 (2) 的减项，误差为 \(O(Y^{-1/2})\)。若 \(Y/T\to\tau>0\) 且 \(Y\,\mathrm{dist}(\theta,\mathbb Z)\ge1+2\epsilon\)，则
\[
 \boxed{\quad
 \sum_{i\notin I} m_i e(k_i\theta)\delta_{(R_i,V_i)},\qquad
 R_i=\frac{2\pi k_i}{Y\sqrt T},\quad V_i=\frac{\mu_i}{T},
 \quad\text{每个复弱极限均支撑在 } V=\tau a_* .\quad}                 \tag{4}
\]
同一结论适用于将 \(\mathbf1_{i\notin I}\) 换为 \(g(\mu_i)\)。未将 \(V=\tau a_*\) 上的全部质量等同于有限能量根，未断言固定硬窗可得指数误差。

## 1　实热偏置的粗界和原热时尾

由 [#318 Window (1)–(3)](../physical-peaklaw318/Window.md)，
\[
 \sup_{|z|\le 2}\left|\sum_{i\in I}e^{z\mu_i}-h\right|
       \le C e^{aY}/\sqrt Y,\qquad
 \sum_{i\notin I}m_i\le C .                                       \tag{5}
\]
实 \(x\) 在一附近时 \(A(x)=a+O(|x-1|)\)，沿长轴的紧首簇截根和二次积分给 \(|Z(Y,x)-h|\le Ce^{YA(x)}\)，见 [#319 Angle §1](../physical-coldgap319/Angle.md)。扣去 (5) 的实点并用正性，故
\[
 e^{-axY}\sum_{i\notin I}e^{x\mu_i}
       +\sup_{|v|\le1,\theta}|H_\theta(x+iv)|
                 \le C e^{C |x-1|Y} .                            \tag{6}
\]
实 \(x\) 处，按 \(k_i\) 合并并在零频扣 \(h\) 后，Fourier 系数绝对和也满足右端。

固定小 \(\rho>0\)，对 \(|x-1|\le s\le\rho/2\)，把 \(x\) 写为 \(1\) 和 \(1\pm\rho\) 的凸组合。对 \(|k_i|\ge L>0\) 用 Hölder、[Full (F1)](../physical-subarc320/Full.md) 在热时一的尾和 (6)，得
\[
    e^{-axY}\sum_{|k_i|\ge L}e^{x\mu_i}
       \le C\exp\{CsY-c\min(L^2/Y^3,Y)\}.                       \tag{7}
\]
系数 \(C,c\) 与 \(s,L\) 无关。这里只有非零整数，因而没有全迹分母。

## 2　平移网节点上用两根本原周期控制同一半周平移

先固定 \(0<c_0<C_0\) 和 \(D_0,K\)，只需在本节和下一节考虑
\[
 \alpha=p/q\in(0,1/2],\quad(p,q)=1,\quad 2\le q\le K,\quad
 |\eta-\alpha|\le D_0/(qY),\qquad
 \eta+x/Y=l/j,\quad(l,j)=1,\quad c_0Y\le j\le C_0Y.              \tag{8}
\]
先取有理 \(x,Y\)，\(9/10\le x\le11/10\)。证明在固定的更小一邻域内
\[
             |H_\eta(x)|\le C_K(1+Y)^6 .                        \tag{9}
\]
前因子可依赖 (8) 的全部固定范围。一邻域的宽度可先于 \(D_0,K\) 选定。后文 \(K\) 随 \(s\) 变动，在物理取限前固定。

令 \(E=(x,Y\eta),F=(0,Y)\)，作 [Arc §2](../physical-subarc320/Arc.md) 的形变
\[
 M_t=\begin{pmatrix}1&t\\t&1\end{pmatrix},\qquad
 E_t=M_t E,\quad F_t=M_t F .
\]
旁观轴 \(y\) 作热时间，末轴一。令 \(D_y(t)\) 为无插入迹，\(D_y^B(t)\) 为只插一次 \(B_t/2\) 的迹，其中 \(B\) 是固定整周期组合。写
\[
   P^B(t)=\tfrac12(D_1(t)-D_1^B(t)).
\]
这是二阶平移的负号角色热权，面积始终为 \(xY(1-t^2)\)。选择
\[
 1\le f<q,\quad fp\equiv1\bmod q,\quad n=(1-fp)/q,\qquad
 B_1=fE+nF,\qquad B_2=(f-q)E+(n+p)F .
\]
两个系数行列式等于 \(fp+nq=1\)，且
\[
     F=-(f-q)B_1+f B_2,\qquad
               P^F(0)\le P^{B_1}(0)+P^{B_2}(0).                \tag{10}
\]
确实 \(B_1/2,B_2/2\) 是同一实空间上的交换平移，若两者皆为正号，\(F/2\) 必为正号。此不等式可先在原格共同角色上逐项求和，再取原极限，不要求为不同解析算子选择共同本征基。

令 \(B_i=f_iE+n_iF\)，\(r_i=f_i\eta+n_i=1/q+O_{D_0}(1/Y)\)，
\[
 t_i=-\frac{f_i x}{Yr_i},\qquad L_i=Yr_i(1-t_i^2),\qquad
 X_i=x/r_i,\qquad X_iL_i=xY(1-t_i^2).
\]
则 \(t_1<0<t_2,\ |t_i|\le C_K/Y,\ L_i\asymp_KY,\ 3/2\le X_i\le C_K\) 于晚层成立。在 \(t_i\)，\(B_{i,t_i}=(0,L_i)\)，互补列分别取 \(-B_2,B_1\)，形变后其形式为 \((X_i,s_i)\)。\(D_1(t_i)\) 是热时 \(X_i\) 的普通扭迹。\(D_1^{B_i}(t_i)\) 也有**完整热时 \(X_i\)**，空间前两列由
\[
 (L_i,0),\ (L_i/2,1)
       \quad\longmapsto\quad (L_i/2,1),\ (0,2)
\]
整换基得到，纯长轴周期为 \(L_i\)，保留位移 \(s_i\)。这解决了 \(q=2,\ x<1\) 时直接插 \(F/2\) 会出现 \(X_i/2<1\) 的问题。

置 \(R=8\lceil Y\rceil\)。在两端有
\[
 \max_{b=-1,0,1}|D_{1+b/R}(t_i)-h|
            +|D_1^{B_i}(t_i)-h|
        \le C_K(1+Y)^6 e^{axY}.                                \tag{11}
\]
核对所用的紧范围推广。分别取 \(d'=1,2\)，\(S=L_i/d'\)，空间列 \((S,(d'-1)y),(0,d'y)\)，其中 \(d'=1\) 允许 \(y=1+b/R\)，\(d'=2\) 只取 \(y=1\)。沿 \(S\) 作时间，紧截面是 \((X_i,d'y,1)\)，无缝的首指数为
\(A'=d'y X_i P(\infty,X_i,d'y,1)\)。[A277.2](../physical-peakrelay277/README.md) 的一时界、割线和正二阶和给无缝扣平台迹 \(C_K(1+S)^2e^{SA'}\) 上端。沿 \(S\) 读到的紧截面真缝只多付两倍非零标记权，按一时上端和首指数同界。再回热时 \(X_i\) 用 [#313 O1](../physical-plateau313/Odd.md) 及 [Subarc §2](../physical-subarc320/Subarc.md) 的空间商格纯长轴整数，取 \(p'=2\lceil S\rceil+1\)、乘子一。三项的 \(h\) 精确消去，步长 \(X_i/(2\lceil S\rceil)\) 只令 \(S A'\) 改变 \(O_K(1)\)，故长轴非零权上端至多再乘 \(C(1+S)^4\)。这样可插任意 \(s_i\)。逐轴单调性及紧段 Lipschitz 给
\[
       S A'\le a X_i L_i+O_K(1)\le axY+O_K(1),
\]
因为 \(X_i\ge3/2\)，\(d'y\ge 1-1/R\)。证得 (11)。正二差还给出对每个固定 \(b_1>0\)
\[
 \sum_{|\lambda(t_i)|\ge b_1Y}e^{\lambda(t_i)}
      \le C_{K,b_1}(1+Y)^6e^{axY}.                              \tag{12}
\]
这里 \(\lambda(t)\) 是 \(y\) 热指数。二差逐项乘子为 \(2\cosh(\lambda/R)-2\)，在所列区间有固定正下界。

## 3　从实端点传回，单独处理旁观谱的中心

由 (8) 取 \(a'l+b'j=1\)，换基为 \(a'E+b'F,-jE+lF\)。在斜坐标中两列为
\[
   (U(1+t),\phi V(1-t)),\ (0,V(1-t)),\qquad
     U=Y/j,\quad V=2jx ,
\]
其中 \(\phi\) 固定有理。\(U\) 落在预定正紧段，\(V\asymp Y\)。每个 \(B_i/2\) 在这组列中的系数为固定半整数。按 [#313 N5 §1.3](../physical-plateau313/Disk.md)、Arc §2 和 Subarc §4，在固定 \(t\) 盘内，无插入行及各 \(B_i/2\) 的两角色行分别有 [N1](../physical-plateau313/Operator.md) 的解析收缩算子。实点正紧，非零根为 \(r=\exp[(\lambda-C_1Y)/R]\)。这些行共用 \(C_1\)，且
\[
                        D_{1/2}(0)\le e^{C_2Y}.
\]
共同盘和 \(C_1,C_2\) 只用 \(c_0,C_0\)、倍数紧段、\(m\) 及预定的 \(x\) 范围。具体地，各插入行的每个热幂和只插一次相应半周期，单轴换时和联合 Chebyshev 展开给可依赖分母的几何界。实径阶乘系数和复盘几何界在内盘给行列式整延拓。两角色的行列式之积等于总行，故无零单位圆继承自总行。N1 的算子 Cauchy 界只取决于盘半径。两种 \(B_i\) 的算子可分别构造。

在任一所用的行，实点根按非增序含重排列、必要时附零。正紧算子的极小极大原理和 Cauchy 界给第 \(j'\) 根
\[
                  |r_{j'}(0)-r_{j'}(t_i)|\le C|t_i|\le C_K/Y .
\]
故任给固定 \(B>0\)，从 \(\lambda(0)\ge-BY\) 出发时 \(r_{j'}(0)\) 有固定正下界，相应的 \(\lambda(t_i)\) 存在且相差 \(O_{K,B}(1)\)。这是同一行内的计重单射。取 \(B\) 很大，\(\lambda(0)<-BY\) 的总热权至多 \(e^{(C_2-B/2)Y}\)。在两负号行分别用 (11)，在总行用 (12) 及 \(b_1=b/2\)，由 (10) 得对每个固定 \(b>0\)
\[
 P^F(0)+\sum_{|\lambda(0)|\ge bY}e^{\lambda(0)}
                       \le C_{K,b}(1+Y)^6e^{axY}.               \tag{13}
\]
只需端点距离 \(O_K(Y^{-1})\)，没有把整行的大平台通过近似等式传回。

剩下 \(D_1^F(0)-h\)。对 \(3/4\le y\le1\)，它的同一插入在 \(x\) 时间读法有空间列 \((Y/2,y),(0,2y)\)，总面积因子为 \(xyY\)。如 (11) 的证明，因 \(2y\ge3/2\) 及紧段 Lipschitz，有
\[
           |D_y^F(0)-h|\le C(1+Y)^6
                              e^{axyY+C|1-x|Y}.                 \tag{14}
\]
这里的 \(C\) 与 \(D_0,K\) 无关。真实纯长轴标记和 O1 适用性也见 [Full §1](../physical-subarc320/Full.md)。

为使 (14) 的线性损失消失，使用 Full §2 的多项式，只在实谱上评价。先取 \(B>4(C_2+3)\)，再取大整数 \(d_1\) 使晚层 \(r_*=\exp(-axd_1Y/R)\le1/100\)。取整数 \(M_1>4e^{d_1B/8}+4\) 和固定 \(0<\kappa<1/(100M_1d_1)\)，必要时再缩小 \(\kappa\)。令 \(N=\lfloor\kappa Y\rfloor\)，
\[
 B_*(v)=v\big[(M_1-v)/(M_1-1)\big]^{M_1-1},\quad
 Q_*(v)=\sum_{l'=N}^{2N-1}{2N-1\choose l'}
              B_*(v)^{l'}(1-B_*(v))^{2N-1-l'}=\sum_j q_j v^j .
\]
有 \(Q_*(1)=1\)，仅含 \(N\le j\le(2N-1)M_1\)，\(y_j=1-jd_1/R\ge3/4\)。逐项绝对系数范数满足
\[
 \|B_*\|_r\le re^{1+r},\quad
 \sum|q_j|r_*^j\le e^{-cN},\qquad 1+\sum |q_j|\le e^{C_3 N}.       \tag{15}
\]
第一点代入 \(u=r_*e^{1+r_*}<0.028\) 得 \([4u(1+u)]^N\)，在一处用 \((1+2e^2)^{2N}\) 即可，\(C_3\) 绝对。另有 \(0\le Q_*(v)\le1\) 于 \(0\le v\le M_1\)，因为 \(B_*\) 在一处取唯一最大值一。\(1-B_*\) 在一处有二阶零点，故互补二项和给
\[
        |1-Q_*(v)|\le (C_{M_1}|v-1|^2)^N
                        \quad\text{在一的固定邻域内}.
\]

在 \(t=0\) 的真实 \(y\) 谱中，以 \(\sigma_\lambda=\pm1\) 记 \(F/2\) 的角色，每份重数各自计入。恒等式为
\[
 \begin{split}
 D_1^F(0)-h
   ={}&\sum_jq_j\big[D^F_{y_j}(0)-h\big]\\
     &+\sum_{\lambda}\sigma_\lambda e^\lambda
                     \left[1-Q_*(e^{-d_1\lambda/R})\right].
 \end{split}                                                     \tag{16}
\]
第一行用 (14)–(15)，上端为 \(C(1+Y)^6e^{axY+C|1-x|Y-cN}\)。在第二行，\(\lambda<-BY\) 的部分至多 \(e^{(C_2-B/4)Y+C_3N}\)，用 \(y_j\ge3/4\) 和半时迹。按此预选 \(\kappa\) 使之低于 \(e^{-Y}\)。对 \(|\lambda|\le bY\)，取 \(b>0\) 充分小，上端为
\[
          e^{(C_2+b/2)Y}(C_{M_1,d_1} b^2)^N\le e^{-Y}.
\]
其余部分满足 \(0\le e^{-d_1\lambda/R}\le M_1\)，直接用 (13)。最后取 \(s_0\) 小到 \(C s_0<c\kappa/4\)，对 \(|x-1|\le s_0\) 由 \(D_1(0)-h=2P^F(0)+D_1^F(0)-h\) 得 (9)。\(s_0\) 依赖固定的 \(c_0,C_0\)，无需依赖 \(K,D_0\)。这个顺序使下节可以取 \(K\) 随 \(s\) 增大。

## 4　两张网与实偏置损失

先把 \(\epsilon\) 缩到至多 \(1/4\)，置 \(d_*=1+\epsilon/2\)。第一张网取阶 \(\lfloor Y/d_*\rfloor\) 的 Farey 网。对其中 \(2\le q\le Y/d_*\) 的最简节点，由 [#319 Nodes R3](../physical-coldgap319/Nodes.md) 在换基后的两边 \(qx,Y/q\) 上直接有
\[
                           |H_{p/q}(x)|\le C_\epsilon .
\]
两边均大于 \(1+\eta_0\)，\(\eta_0>0\) 固定，面积正好 \(xY\)。R3 同时控制逆元缝的实际非零标记权。

取
\[
 H=s^{3/4},\quad K=\lceil B_0/H\rceil,\quad
 n=\lfloor A_0 sY/\ell\rfloor,\quad
 \zeta=s^{1/8},\quad L_*=\zeta nY/H .                            \tag{17}
\]
固定 \(B_0\) 充分大。\(A_0\) 稍后取大，与 \(s\) 无关。每个固定 \(s\) 先等到 \(Y\) 充分大再使用。

在周长 \(Y\) 的 \(Y\theta\) 坐标里，需要 \(n\) 个距目标至多 \(5H\)、两两间距至少 \(cH/n\) 的节点。若到所有 \(q\le K\) 的最简中心 \(Yp/q\) 之距至少 \(d_*/q\)，按 [#319 Angle §5](../physical-coldgap319/Angle.md) 删这些中心和左右相邻空隙。单侧删长至多 \(d_*/q+O(1/Y)\)，不同中心相距至少 \(Y/K^2\)。由此可在距目标至多 \(4H\) 处向外放长 \(H\) 的区间。

其余点附近必有一个 \(2\le q\le K\) 的中心，整数中心已被高频条件排除。反射、平移后令 \(\alpha=p/q\in(0,1/2]\)。取第二张网为 \(\lfloor20Y\rfloor\) 阶 Farey 网，在
\[
                         [Y\theta+x,Y\theta+x+H]
\]
内取节点。它到 \(Y\alpha\) 的距离至少 \(x-d_*/q>1/4\)，其余小分母中心距 \(Y\alpha\) 至少 \(Y/K^2\)。此网的小分母相邻空隙均不超过 \(1/10\)。将选出的节点减去 \(x\)，得到 \(Y\eta\)，满足 (8)，其中 \(D_0=d_*+KH\)，\(C_0=20\)。

两种区间的计数都用 [Arc §4](../physical-subarc320/Arc.md)。把相交格按较小分母在 \([B,2B)\) 分组，格长至多 \(C/B\)，这些小端点间距至少 \(Y/(4B^2)\)，每个至多对应两格。一组合计长度至多 \(C(1/B+HB/Y+1/Y)\)。从 \(K\) 二进求和到 \(c_0Y\)，取大 \(B_0\)、小 \(c_0>0\)，总和小于 \(H/2\)。这两常数可先于 \(s\) 固定。其余格长 \(O_{c_0}(1/Y)\)，去掉两边跨界格，区间内至少有 \(cHY\) 个两两间距 \(\ge c'/Y\) 的合格节点。因 \(n/(HY)\le A_0s^{1/4}/\ell\)，按序等间隔抽取即够。第二张网的所有节点都可以用 (9)。这里每个实热时 \(x\) 可各用一张平移网，先插回目标角，再对不同热时作线性组合。

将 \(H_\theta(x)\) 的 Fourier 级数截在 \(|k|<L_*\)，保留已扣平台的零频。由 (7) 尾至多
\[
                   C\exp\{CsY-c'A_0^2s^{3/4}Y/\ell^2\}.         \tag{18}
\]
这里 \(L_*^2/Y^3=\zeta^2 n^2/(H^2Y)\)，在晚层至少为 \(A_0^2s^{3/4}Y/(4\ell^2)\)，且该截顶系数趋零。对截后级数作实插值。由间距、直径和阶乘积，Lagrange 权绝对和至多 \(C_4^n\)。由 (6) 和 \(n\) 阶导乘子上端 \((2\pi L_*/Y)^n\)，余项至多
\[
                        C e^{CsY}(C_5\zeta)^n .                  \tag{19}
\]
复值函数可分开插实、虚部。\(C_4,C_5\) 与 \(s\) 无关。先取 \(A_0\) 充分大，再取 \(s\) 充分小，因 \(\log(C_5\zeta)\le-\ell/16\)，(19) 指数为负。又 \(s^{3/4}/\ell^2\gg s\)，(18) 即使乘上 \(C_4^n\) 仍指数小。只剩节点上端 \(C_K(1+Y)^6 C_4^n\)，这给 (1) 的实段版本。这里让 \(\zeta\) 随 \(s\) 缩小正是为了用 \(n=o(sY)\) 支付 (19)。

有理数据的结论先对任意目标角插值，再按 [#319 Review §2](../physical-coldgap319/Review.md) 的 A2 实径连续性逼近实 \(Y\)，实热时按稍宽热迹的绝对可和性逼近。对固定小偏置，A2 的非平凡行实径粗界以 (6) 代入即可，此处只需固定层连续性。边界可先略放宽倍数紧段、减小 \(\epsilon\)，取 \(s\) 的闭区间内逼近。无需连续选择斜轴算子。

最后在 \(|z-1|\le s\) 用 (6) 的 \(Ce^{CsY}\) 粗界。上下半盘中，距中心水平不超过 \(s/2\)、竖向不超过 \(s/(10\ell)\) 时，外弧调和测度至多 \(C/\ell\)。上半盘可用 \((2/\pi)\arg((s+z-1)/(s-z+1))\) 直接计算。两常数估计给 (1)。

## 5　先在未截断多项式上精确扣 \(h\)

按 (5) 在零点取值和求一次导数，并由二次导数的正性，有
\[
 \left|\# I-h\right|+\left|\sum_{i\in I}\mu_i\right|
                     +\sum_{i\in I}\mu_i^2\le C e^{aY}/\sqrt Y .
\]
因此任何在 \(|z|\le2\) 全纯且模至多 \(B'\) 的函数 \(F\) 均满足
\[
  \left|e^{-aY}\left[\sum_{i\in I}F(\mu_i)-h F(0)\right]\right|
                         \le C B'/\sqrt Y .                      \tag{20}
\]
只需零点的一次 Taylor 多项式和 \(O(B'|\mu|^2)\) 余项。以下若用指数小的 \(B'\)，它乘的是 (20) 的误差界。

取 \(D>\max(d,2a_*)\) 大到支付 \(Z(Y,1/2)\le e^{C Y}\) 的深尾。选择 \(\xi\in(d/2,3d/4)\) 使 \(\xi\ne a_*\)，再取 \(\beta\) 使 \(e^{\beta(d-\xi)}\ge32\)。令
\[
 r=e^{-2\beta D},\quad b_0=r e^{\beta d},\quad
 n_1=\lfloor sY/(4\beta)\rfloor,\quad
 Q(v)=\sum_{j\ge b_0n_1/2}^{n_1}{n_1\choose j}v^j(1-v)^{n_1-j}
             =\sum_j c_jv^j,\qquad
 f_Y(W)=\mathbf1_{[-2D,-\xi]} Q(r e^{-\beta W}) .
\]
选 \(\xi\) 是为避开固定窗恰跨上截点的情况。对 \(b_0\le v\le1\)，二项尾给 \(1-Q(v)\le e^{-b_0n_1/8}\)。当 \(0\le t\le b_0/16\)，按求和下限在每项放入 \(e^{j-b_0n_1/2}\)，得
\[
 \sum_j|c_j|t^j\le e^{-b_0 n_1/2}(1+(1+e)t)^{n_1}
                       \le e^{-b_0 n_1/4}.                      \tag{21}
\]
尤其 \(t=r\) 适用，\(|v|\le b_0/16\) 上 \(Q\) 也有此界。

暂不截支撑，取 \(|\Re z|\le s/4,\ |\Im z|\le s/(10\ell)\)。恒有
\[
 \begin{split}
 &\sum_i m_i Q(r e^{-\beta W_i})e^{zYW_i}e(k_i\theta)
                  -e^{-(1+z)aY} h Q(r e^{\beta a})\\
 &\hspace{22mm}
       =\sum_{j=0}^{n_1} c_jr^j
                     H_\theta(1+z-\beta j/Y) .                 \tag{22}
 \end{split}
\]
右边热偏置均属 (1)。\(D,\xi,\beta\) 固定后，取 \(s>0\) 充分小，使 \(C sY/\ell\le b_0 n_1/8\) 在晚层成立。由 (21) 右边指数小。这里无需在 \(x<1\) 处用实际删根代替 \(h\)。

再选固定 \(0<s_1\le s/4\)，使 \((1+2D+2a_*)s_1Y\le b_0 n_1/8\) 在晚层成立。对 \(|\Re z|\le s_1\) 恢复支撑时，\(W_i<-2D\) 则 \(v=r e^{-\beta W_i}>1\)，\(|Q(v)|\le(2v)^{n_1}\)。总损失至多
\[
        (2r)^{n_1}e^{-2D(Y/2-s_1Y-\beta n_1)}e^{-aY/2} Z(Y,1/2),
\]
按 \(D\) 的预选指数小。\(W_i>-\xi\) 且 \(i\notin I\) 时用 (21)、(5)，只额外付 \(e^{\xi s_1Y}\)。对 \(I\)，若 \(a_*>\xi\)，所有窗内根及 \(-a\) 均在支撑内。若 \(a_*<\xi\)，这些点全部要移去，连同 (22) 左边的减项一起处理。此时
\[
       F(w)=e^{(1+z)w}Q(r e^{\beta a-\beta w/Y})
\]
在 \(|w|\le2\) 上有 \(B'\le C e^{-b_0 n_1/4}\)，因为晚层 \(r e^{\beta a+2\beta/Y}\le b_0/16\)。用 (20)，再付 \(e^{as_1Y}\) 仍指数小。因此在较窄复矩形上，(22) 左边两处的 \(Q\) 换为 \(f_Y\) 仅有指数小误差。这给 F4 的标量版。令 \(z=iu\)，乘回常相 \(e^{iuaY}\) 即得 (2)。

在 \(a_*>\xi\) 时同一 \(F\) 也有 \(B'\le C\)，由
\[
  |v|+|1-v|\le 1+C/Y,\qquad v=r e^{\beta a-\beta w/Y}
\]
和二项和直接得到。故在 \(\Re z=0\) 时 (20) 给硬删版 \(O(Y^{-1/2})\)，在 \(a_*<\xi\) 时硬删对已截断函数没有影响。未把这个硬删误差外推到固定负实偏置。

令 \(\delta=s/(50\ell)\)，\(u_0=s/(50\ell)\)。把 (2) 在 \(u\) 的值减去在 \(u+v\) 的三角概率平均，其中 \(v\) 是两个独立均匀 \([-\delta,\delta]\) 变量的和。所有热频率都在 (22) 使用的区间内，常数相消，余下逐根乘子就是 \(g(\mu_i)\)，证得 (3)。

## 6　软删、硬删和移动高频的弱极限

在原归一的根权上，软删与硬删的总变差趋零。事实上 \(\sum_{i\in I}m_i g(\mu_i)=O(Y^{-1/2})\)，因 \(g(\mu)\le C\mu^2\)。对每个固定 \(B'>1\)，由 (5) 在宽 \(B'\) 窗和宽一窗之差，
\[
  \sum_{i\notin I,\ |\mu_i|\le B'}m_i
         \le C_{B'}Y^{-1/2}.
\]
余下部分乘 \(1-g(\mu_i)\) 后至多 \(C/(\delta B')^2\)。先送层再送 \(B'\) 即可。这个证明也覆盖三标记硬窗，固定 \(V=0\) 上可能仍有 \(|\mu_i|\to\infty\) 的根。

若用 [#318 CenterAudit (6)、(9)](../physical-peaklaw318/CenterAudit.md)，上述变差还能取 \(O_\delta(Y^{-1/2})\)。在任一候选坏列上取有该页固定频段的子列，选择整数 \(J\) 使 \(\delta'=\delta/J\) 的三角概率密度支撑在该频段。由 \(|\sin(Jv)|\le J|\sin v|\)，\(\mathrm{sinc}^2(\delta\mu)\le\mathrm{sinc}^2(\delta'\mu)\)，其中 \(\mathrm{sinc}(z)=\sin z/z\)。把 \(e^{-aY}(Z(Y,1+iv)-h)\) 对后一三角密度积分。密度在两段上分别线性，按 CenterAudit §3 沿 \(v\mapsto v+i\gamma v^2\) 变形，弧积分 \(O(Y^{-1/2})\)，非零端点的竖线积分为 \(O(Y^{-1})\)，零点两段无需竖线。再扣 (5) 中同一频率积分，即给 \(\sum_{i\notin I}m_i\mathrm{sinc}^2(\delta'\mu_i)\le C_{\delta'}Y^{-1/2}\)。\(J\) 可依赖子列，在每个声称比值发散的坏列上这样取子列已足够。

最后由 B1，硬删正测度在 \((R,V)\) 上紧且质量有界，故乘 \(e(k_i\theta)\) 的测度亦有此界。对固定 \(u',v'\in\mathbb R\)，把角移为 \(\theta+u'/(Y\sqrt T)\)，热频率取 \(v'/T\)。晚层仍满足 (2)–(3) 的高频和频段条件。所得逐根相位正好多乘 \(e^{iu'R_i+iv'V_i}\)，故筛选后的每个固定 Fourier 读数趋零。紧性与 Fourier 唯一性给筛后测度弱趋零。对任一紧支撑在 \(V<\tau a_*\) 的连续测试函数，先选 \(D\) 足够大、\(d\) 足够小，使支撑所及的 \(W_i=V_i/(Y/T)-a\) 在晚层均属 \([-D,-d]\)。这时 \(1-f_Y(W_i)\) 指数小，未筛的复极限在该开集消失。\(W_i\le0\) 排除 \(V>\tau a_*\)。这就证明 (4)。

## 7　复算范围

在本目录运行

~~~sh
python3 -IB filtercheck.py
~~~

脚本只用标准库。共 449,825 项通过，其中有 1,403 组整基、5,612 组半周角色覆盖、8,418 组端点几何、864 组旁观多项式与带符号迹、1,134 组热筛选和标量扣平台、48 组中心窗 Taylor 余量、431,833 个平移网节点、435 组插值恒等式、57 组二进尺度和 21 处本地引用。两种热迹恒等式均放入 \(10^{500}\) 量级的形式平台。有限核查不验证同史输入、解析算子构造、无限谱或任何物理结论。
