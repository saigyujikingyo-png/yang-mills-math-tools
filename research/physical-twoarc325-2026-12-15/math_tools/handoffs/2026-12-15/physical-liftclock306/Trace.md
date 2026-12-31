# 固定投影的高斯中心与短横周期

2026-12-30。沿用 `Torus.md`、`Direct.md`、`Chart.md`、`Support.md`、`Second.md` 的四维纯基本表示 \(SU(2)\) Wilson 原律和全部几何、预定性假设。G 号指 `physical-gauge143`，H 号指 `physical-heat144`。\(N\) 为纵长，\(n_0\) 为三横周的实际最小值。沿用 Support §3–4 的衔接，式 L1 的充分条件可换成
\[
 \boxed{\quad \liminf_{\beta\to\infty}
    \frac{\log n_0}{\log\beta}>\frac1{16},\qquad N\to\infty.\quad} \tag{T1}
\]
以下给出改动部分的解析证明。核心是把 Jensen 换元中的高斯平移到固定正交投影读数的均值，保留均值场的全部面作用到一个固定比例，从而支付 H16 的交叉项。§6 另核只改奇异值求和得到的 \(1/15\) 版本。两版接回 Second 都需要改 E22。

## 1　谱界和点规

先取 \(N\ge\beta\)。令 \(L=\lceil\beta^2\rceil\)，照 HT5 切盒，每盒顶点数 \(m\le(2L)^4\)，每根开轴长至少 \(L\)。设 \(1\ll r\ll L\)，\(\tau=r^{-1}\)，\(v(u)=\prod_i\min(N_i,u)\)，\(v=v(r)\)，\(q=m/v+m/L\)。记
\[
 B=(1+\log\beta)(1+r^2/v),\qquad J=(1+\log\beta)r^4/v .
 \tag{T2}
\]
标量 \(B\) 区别于面导数 \(B_U\)。直接有
\[
 vB^2\le C r^4(1+\log\beta)^2,\quad B\le C r^2(1+\log\beta),
     \quad B\le 2J .
\]
对点阵 \(\Delta_U\)、方向块 \(\mathcal A_U\) 和补成周期后的点阵，G13 的懒步支配和逐轴 Fourier、余弦或 Dirichlet 基给 \(j\le r^2\) 时对角上端 \(C/v(\sqrt j)\)，再长按 \(r^2\) 步估。故对 \(1\le u\le r\)，这些阵 \(A\) 满足
\[
 \#\{\lambda(A)\le C_0/u^2\}\le C(C_0)m/v(u),\qquad
 [(A+\tau^2)^{-1}]_{ii}\le C B,\qquad
 [(A+\tau^2)^{-2}]_{ii}\le C J. \tag{T3}
\]
计数用 \(j\asymp u^2\) 的热迹，\(u\) 有界时直接按总维数。逆的几何级数按 \(j\asymp t^2\) 二幂分段，每段上端为 \(Ct^2/v(t)\) 或 \(Ct^4/v(t)\)。\(\log(t^k/v(t))\) 关于 \(\log t\) 凸，故最大值在 \(1,r\) 之一，超过 \(r^2\) 步的尾按质量因子求和。若 \(n\le n_0\) 且 \(n\le r\)，一阶逆对角也可按 \(t\le n\) 与 \(v(t)\ge n^3t\) 的后段分开，得到 \(C(1+r/n^3)\)。

实际好场面阈值为 \(e\)，HT5 的截面阈值为 \(d,e_1\)，下文令 \(e_1r^2=o(1)\)。于是 G11 给 \(G_U+\tau^2\asymp\mathcal A_U+\tau^2\)。对 \(G_U\) 只传递计数、一阶逆对角和平方逆的迹。G14 抬低根后异向一次迹仍为零，同向一次及其余项至多 \(Cm e_1^2(B+J)\le Cm e_1^2J\)。开边补周期的秩费为 \(O((m/L)\log\beta)\)，补边不需小面。故
\[
 \ell(G_U)\ge4\ell(\Delta_U)-C(q\log\beta+m e_1^2J).
 \tag{T4}
\]

G15 的两个最大范数界无需乘 \(B\)。在点谱 \(\lambda\le C_0/u^2\) 上，懒步的**对角**支配先给谱投影行二范 \(C/\sqrt{v(u)}\)，作用 \(\Delta_U\) 后再乘 \(C/u^2\)。开轴偶延拓和周期轴重复提升保留点方程及各分量的最大模。半径 \(3u+10\) 的坐标规使各边误差为 \(O(ue_1)\)。G16 的标量截断差分估计仅需吸收 \(C u^2e_1\|D_U f\|_\infty\)，给梯度行二范 \(C\log(2+u)/(u\sqrt{v(u)})\)。这里 \(f\) 的二范始终在原盒取。对 G15 各光滑带乘子 \(u^2 g(u^2\Delta_U)D_U^*\) 和其梯度，行二范分别再用右端带限范数 \(C/u\)。次数 \(\lceil bu\rceil\) 的余弦截断使一行的支撑不超过 \(Cb^4 v(u)\) 个原标签。截断余项按任意固定阶 \(k\) 付 \(C_k b^{1-k}\)，因 \(m\) 为多项式且 \(b\) 有固定正幂下界可吸收。故求和仍给 \(C b^3 r,C b^3\)，体积因子恰消。用 Chart 的 \(d_0=Cer\)，收缩与 HT5 的轨道换元只需
\[
 b^3d_0=o(d),\quad b^6rd_0+b^3rd=o(1),\quad d^2+e=o(e_1).
 \tag{T5}
\]
平坦小图的 G19 下端另需 \(r\alpha=o(1)\) 及 \(\log(1/\alpha)=O(\log\beta)\)。

## 2　截面均值和换元

照 G17–23，固定低坐标，\(a=a_{\rm lo}+Tz\)，\(A=B_0T\)，\(l=\dim z\)，在非空凸截面取无源密度
\[
 p(z)=Z_h^{-1} w(a)\exp(-\beta\|F(U(a))\|^2/2).
\]
记 \(z_*=E_pz,\ a_*=E_pa,\ F_*=F(U(a_*)),\ f_*=\|F_*\|_2\)。
G20 的低维数 \(O(q)\) 和
\(T(A^*A)^{-1}T^*\preceq C(\mathcal A_0+\tau^2)^{-1}\)
由同一变分比较，因 \(D_0^*\) 在截面上的范数至多 \(2\tau\)。
G22 中 \(N_a=(I+O(dr))(P^*\Delta_0P)^{1/2}\)，所以 \(PN_a^{-1}\) 每行二范至多 \(C\sqrt B\)。局部一阶导乘逆的 Hilbert–Schmidt 范数平方至多 \(CB\|u\|^2\)，局部二阶导乘逆再同 \(H\) 的行配对取迹至多 \(C\sqrt B\|u\|^2\)。于是
\[
 |\partial_u^2\log w|\le C B\|u\|^2 .
\]
若 \(Br^2/\beta=o(1)\)，此代价可被 \(c\beta A^*A\) 吸收。非 Gram 项付 \(C\beta e_1\)，Gram 变化用 \(dr=o(1)\)。G23 的凸域对数凹比较给
\[
 \operatorname{Cov}_p z\preceq C\beta^{-1}(A^*A)^{-1},\qquad
 E_p\|a-a_*\|^2\le Cm B/\beta,\quad
 E_p |a_j-a_{*,j}|^2\le CB/\beta . \tag{T6}
\]

照 Direct 令 \(O\) 为 \(B_* W_* T\) 的像的正交列基，\(Y=O^*F(U(a)),\ K_z=O^*B_{U(a)}W(a)T\)。有 \(K_*^*K_*\asymp A^*A\)，\(\|(K_z-K_*)K_*^{-1}\|\le Cdr=o(1)\)。故 \(Y\) 在截面单射。\(TK_z^{-1}\) 每行二范至多 \(C\sqrt B\)，与 G22 的逐行计算相同，
\[
 |\partial_u^2\log|\det K_z||\le CB\|Tu\|^2.
\]
式中一次导乘逆先去掉左正交投影取 Hilbert–Schmidt 范数，二次导乘逆按行与 \(O\) 配对取迹。均值处 Taylor 和 T6 给
\[
 E_p\log\frac{|\det K_z|}{w(a)}
  \ge\log\frac{|\det K_*|}{w(a_*)}-Cm B^2/\beta. \tag{T7}
\]

以 \(\bar Y=E_pY\) 为固定高斯中心，写 \(F=F(U(a))\)。单射换元给
\[
 Z_h E_p\left[\frac{|\det K_z|}{w(a)}
       \exp\!\left(\frac\beta2(\|F\|^2-\|Y-\bar Y\|^2)\right)\right]
 \le (2\pi/\beta)^{l/2}.
\]
正交投影固定，故 \(E_p\|Y-\bar Y\|^2\le E_p\|F-E_pF\|^2\)。逐面 Taylor 的一次项均值为零，二阶项用 T6 每根边的方差，得到
\[
 \|E_pF-F_*\|_\infty\le CB/\beta,\qquad
 \|E_pF\|^2\ge f_*^2/2-Cm B^2/\beta^2 .
\]
Jensen 和 T7 于是给
\[
 \log Z_h\le \tfrac l2\log(2\pi/\beta)-
      \log\frac{|\det K_*|}{w(a_*)}
     -\tfrac\beta4 f_*^2+Cm B^2/\beta .                    \tag{T8}
\]
只在期望后使用平方范数的差。高斯平移不改变全空间积分。包括与投影像垂直的分量在内，整份 \(f_*^2\) 都得到保留。

## 3　固定投影的交叉项

令 \(D=D_*\)，\(C_P=P^*D^*DP\)，\(J_P=P C_P^{-1}P^*\)，\(\Pi=D J_P D^*\)。HD3 仍给
\[
 \log\frac{\operatorname{vol}(B_*(I-\Pi)W_*T)}{w(a_*)}
 \ge\ell(\Delta_*)-C(q\log\beta+m e_1^2J).               \tag{T9}
\]
为核 G29，\(DP\) 最小奇异值 \(\ge\tau\)，\(\|B_*D\|\le Ce_1\)。将
\(\mathcal J'=[(I-\Pi)W_*T,DP]\) 剪回 \([W_*T,DP]\)，添范数至多一的 \(W_*T'\) 成方阵，故原体积至少 \(w(a_*)\)。堆叠阵 \(\mathcal K=[B_*\,;\,P^*D^*]\) 在第一组列上，下块为零，上块相对 \(B_0T\) 的算子差至多 \(C(d+e_1r)=o(\tau)\)。第二组列的下块 \(C_P y\) 满足 \(\|C_P y\|\ge\tau\|DPy\|\)，上块至多 \(Ce_1r\|DPy\|\)。两组在输入端正交，于是 \(\mathcal K\) 限到其像的最小奇异值至少 \(c\tau\)。按秩差和删维交错，\(\log\operatorname{vol}(\mathcal K\mathcal J')\) 下端为 \(\log w(a_*)+\ell(G_*)/2-Cq\log\beta\)。分组取上端，第二组只付 \(\log\det C_P+C e_1^2\operatorname{Tr} C_P^{-2}\le\ell(\Delta_*)+Cq\log\beta+Cm e_1^2J\)，由 T3 和交错。再用 T4 得 T9。

现在写
\[
 B_*(I-\Pi)W_*TK_*^{-1}=O-XY_1,\qquad
 X=B_*DP C_P^{-1},\qquad Y_1=P^*D^*W_*T K_*^{-1}.
\]
由 \(P^*D_0^*T=0\)，
\[
 \|Y_1\|_{\rm HS}\le Cd\sqrt{m B},\qquad
 \|X\|\|Y_1\|\le C e_1d r^3=o(1).
\]
用 H16 的恒等式，\(J_{P,0}\) 取中心版本，
\[
 J_P=J_{P,0}-J_{P,0}\{D_0^*(D-D_0)+(D-D_0)^*D\}J_P .
\]
\(J_{P,0},J_{P,0}D_0^*\) 的各行二范按 T3 至多 \(C\sqrt J,C\sqrt B\)。又 \(\|J_P\|\le r^2,\|D J_P\|\le r\)，故 \(J_P\) 各行二范至多 \(C(\sqrt J+\sqrt B d r^2)\)。点规导数对面 \(p\) 恰为 \(h_x F_{*,p}-F_{*,p}h_y\)，只含首尾两个点。乘回 \(P^*\) 不改 Hilbert–Schmidt 范数，故
\[
 \|X\|_{\rm HS}\le C(\sqrt J+\sqrt B d r^2) f_* .          \tag{T10}
\]
沿 \(O-tXY_1\) 积分对数体积导数，伪逆范数至多二。故该项的上端为
\[
 \log\operatorname{vol}(O-XY_1)
 \le C\|X\|_{\rm HS}\|Y_1\|_{\rm HS}
 \le \tfrac\beta8 f_*^2+\frac{Cm}{\beta}(d^2 B J+B^2d^4r^4).
\]
合并 T8–10，
\[
 \boxed{\log Z_h\le\tfrac l2\log(2\pi/\beta)-\ell(\Delta_*)-
       \tfrac\beta8 f_*^2+
 C\left[q\log\beta+m e_1^2J+
      \frac m\beta(B^2+d^2 B J+B^2d^4r^4)\right].}          \tag{T11}
\]
这一步无需移动点规的 G24–28。

平坦分母取 \(\alpha=\sqrt{B/\beta}\log\beta\)。由 T3、G20 高斯保留质量至少一半。G22 的正负配对及逐面四阶给 \(Cm(B\alpha^2+\beta\alpha^4)\) 的对数费用。只有 \(O(q)\) 个低维，故用 G32 得同一盒的 HT7，只要 \(v B^2\log^4\beta/\beta=o(1)\)。

## 4　取幂与绕圈

设 \(\nu=\min(2/25,\log n_0/\log\beta)\)，\(n=\lfloor\beta^\nu\rfloor\)，
\(w=(\nu-1/16)/8,\ \zeta=w/20\)。T1 给 \(w\) 一个固定正下界。下式方括号为 \(\beta\) 的指数，整数取整只影响常数。
\[
 \begin{aligned}
 [R]&=a=1/4-3\nu/2+w,\qquad [s]=z=1/2-4\nu+3w,\\
 [r]&=h=z+w=1/4-28w,\qquad [D]=h+w,\\
 [b]&=\zeta,\quad [e]=-1/2+\zeta,\quad
 [d]=-1/2+h+6\zeta,\quad [e_1]=-1/2+2\zeta .
 \end{aligned}                                                    \tag{T12}
\]
\(D\) 在此恢复 HT11 的带长。于是 T5、\(e_1r^2=o(1)\)、\(Br^2/\beta=o(1)\) 和 \(r\alpha=o(1)\) 成立。按 T2 略去固定次对数，T11 的各项乘 \(v/m\) 后有
\[
 \begin{array}{c|c}
 \text{量} & \text{上端幂次}\\ \hline
 ve_1^2J & -1+4h+4\zeta\\
 vB^2/\beta & -1+4h\\
 vd^2BJ/\beta & -2+8h+12\zeta\\
 vB^2d^4r^4/\beta & -3+12h+24\zeta
 \end{array}
\]
四者严格为负。这里允许 \(r/n^3\to\infty\)。盒间面、开壁及名单的费用由 \(\beta v/L=o(1)\)、\(s^2v/(Lv(s))\le r^4/(Ls^2)=o(1)\)、\(m\ge v\) 支付。平坦下端保留同盒 \(\ell(\Delta_{1,Q})\)。T11 的负项现在可略去。HT8 的排序、HT9 的均值场与源比较、HT11 的起点到闭带分别需要
\[
 e_1s^2\log(2+s)=o(1),\qquad sd=o(1),\qquad Dse=o(1).
\]
均由 T12 给出。因 \(N\ge\beta\)，\(v(r)/v(s)\ge r/s\)、\(v(D)/v(s)\ge D/s\)。沿用原圆 HT8–11 得对每条预定横周 \(M\) 及固定 \(p\ge1\)，
\[
 \Pr\{\sin\phi_x>16M/s\}\le C\exp(-c\beta^{2\zeta}),\qquad
 \|\operatorname{Ad}H_M-I\|_{L^p}\le C_p M/s.                   \tag{T13}
\]
\(M\ge s/16\) 时平凡。三个横周可任意失衡。该结果本身仅用 \(h<1/4\) 和上列余量，无需 \(n\) 的下界。T1 中的下界来自下一步。

## 5　E22 的求和及其余投影

当 \(\nu<1/14\) 时 \(Q/n\) 未必趋零。在 T12 上 \([Q/n]=1/4-7\nu/2+w\)，足够靠近 \(1/16\) 时严格为正，故不能直接使用 Second 在 E22 后的重数估计。令 \(\langle y\rangle=1+|y|_\infty\)。对任意四维整数位移 \(u\) 有
\[
 \sum_{p\in\mathbb Z^4}\langle p\rangle^{-3}\langle p+u\rangle^{-4}
 \le C\langle u\rangle^{-3}\log(2+|u|_\infty).                \tag{T14}
\]
\(u=0\) 直接可和。记 \(t=|u|_\infty\ge1\)，在 \(|p|_\infty\le t/2\) 付 \(Ct^{-4}t\)，在 \(|p+u|_\infty\le t/2\) 付 \(Ct^{-3}\log(2+t)\)。余下 \(|p|_\infty\le2t\) 区域付 \(Ct^4t^{-7}\)，再外两因子半径可比。E22 中按 E6，外权 \(r_p\sum_{g\subset\partial p}|u_1(g)|\le C\langle p\rangle^{-3}\)，内权 \(|du_0(p+u)|\le C\langle p+u\rangle^{-4}\)，方向重数有界。只出现 \(|u|\le CR\) 的三维移格，间距至少 \(n\)。在 \(|u|\asymp t\ge n\) 的二幂壳至多 \(C(t/n)^3\) 个，故 E22 总和至多
\[
 C(1+n^{-3}\log^2(2+R))=O(1).
\]
原 E22 成立。E14 中唯一含时间直线的额外量 \(n^{-2}(1+R/n)\) 仍有界。

按 Second 令 \(Q=1+R/n,\ T=R^{-2}Q^{3/2},\ \varepsilon=\beta^{-1/2}\)。T12 给
\[
 T^2/(R\varepsilon)\lesssim\beta^{-2w},\quad
 1/(s n^4\varepsilon)\lesssim\beta^{-3w},\quad
 Q R/s\lesssim\beta^{-w}.                                        \tag{T15}
\]
另有 \(\varepsilon R^2/T,RT,\varepsilon R^3,\varepsilon^2R^5,Q\mu,
\varepsilon QR^2,R/n^3\) 的上端幂次均 \(\le-w\)。E24 末项除以 \(\varepsilon\) 等于第一项再乘 \(R/s\) 的量级。各项可由 `trace.py` 在两端作有理仿射核验。\(R\) 可能大于 \(\beta^{1/7}\)。E5–18 在提升上重证大半径估计，借用 P5 的纯格林核差分界、P2–4 的同侧核构造和 P11 的局部求导，均不直接套用 P1 的半径结论。E7 的替代条件是 \(\varepsilon R^2/T=o(1)\)。只在 E19、E25 取无重复小半径 \(\le\lfloor n/128\rfloor\)，满足 P1 的两个半径约束。因此 E3 的上端仍为
\(C_p\varepsilon\beta^{-w}\log(2\beta)\)。
E25 尾还需 \(R(n^{-5}+\varepsilon)=o(1)\)。Support §3 的按实际支撑和 L7、§4 的全长拼合照用。\(N/\beta\) 有界的子列仍用固定段三角，无需 T13。结论传给预定双表 SP1 及其原有密度和容量推论，未扩及读场后选表。

## 6　单独核验奇异值乘积的 \(1/15\) 版本

可沿用 Direct 未平移的 Jensen。令 \(s_j\) 为降序奇异值，短列补零。设 \(\lambda_j\) 为 \(C_P\) 的升序谱，\(\mu_j\) 为 \(A^*A\) 的升序谱。由 G20、T3 和 \(C_P\) 的交错，
\[
 \#\{j:\lambda_j\le C_0/u^2\}
 +\#\{j:\mu_j\le C_0/u^2\}\le C m/v(u),\qquad 1\le u\le r .
\]
两谱下端为 \(c/r^2\)。因 \(P^*D_0^*T=0\) 及 \(K_*^*K_*\asymp A^*A\)，
\[
 s_j(X)\le Ce_1/\lambda_j,\qquad
 s_j(Y_1)\le Cd/\sqrt{\mu_j}.
\]
由核范数的对偶和 von Neumann 迹不等式，
\[
 \|XY_1\|_1\le\sum_j s_j(X)s_j(Y_1)
 \le C m e_1 d(1+r^3/v)\log(2+r).                             \tag{T16}
\]
具体地，对 \(t_j=\max(1,\lambda_j^{-1/2},\mu_j^{-1/2})\) 按 \(1\le t_j\le Cr\) 分二幂档，档 \(u\) 的和至多 \(C m u^3/v(u)\)，最末常倍的档用 \(u=r\)。再用 \(\log(u^3/v(u))\) 的凸性。亦可直接在两个奇异值分解间应用 Cauchy 和降序重排得到首步，因为任意正交基变换的分量模平方矩阵为双随机矩阵。对数体积沿 \(O-tXY_1\) 的导数至多 \(2\|XY_1\|_1\)，无需分别付两个 Hilbert–Schmidt 范数。

在本节把 T12 的 \(w\) 改为 \((\nu-1/15)/8\)，其余定义不变。若 \(\nu<2/25\)，有 \(v\le n_0r^3\)，故 T16 乘 \(v/m\) 略对数的幂至多
\[
 -1+4h+\nu+8\zeta=-(104-2/5)w .
\]
若 \(\nu=2/25\)，用 \(v\le r^4\)，净幂 \(-1+5h+8\zeta<0\)。T6–7 及平坦下端的 \(vB^2/\beta\) 均可付。T14–15 同样成立，因而题设的 \(1/15\) 改进成立。

**界限与复算。** 对 \(n_0=\beta^{1/16}\)，E17 原绝对值预算需要 \(s\gg\beta^{1/4}\)，T5 与 \(e_1\ge\beta^{-1/2}\) 要求 \(r\ll\beta^{1/4}\)，HT10 需要 \(r\gg s\)。本证明未达到此端点。令整根横轴同一层的缝边乘 \(-1\)，原律和伴随绕圈均不变，故 T13 不能替换成基本表示到单位元的一致集中。在本目录运行 `python3 -IB trace.py`。脚本仅用标准库复算幂次、投影均值、行逆恒等式及移格有限对照。它不检验连续积分，也不提供 Wilson 极限的数值证据。
