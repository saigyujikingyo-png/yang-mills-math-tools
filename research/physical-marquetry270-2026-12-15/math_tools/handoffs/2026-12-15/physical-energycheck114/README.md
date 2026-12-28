# 第 114 轮独核　严格余量平方谱与整数窗

审查 [E1–E21](../physical-energy114/README.md)，输入为同一张双长轴剩余表上的 [R3–R6](../physical-rigid113/README.md)、[M1–M6](../physical-modular113/POSITIVE.md) 与 [P1、P4–P10](../physical-pack113/README.md)。记 \(P_m=2\pi m,\ U=P_m+V,\ 2V=W_{mi}-P_m,\ D=8\omega_0\{0\}\)，只计 \(m>0,\ V>0\) 的有限根，保留整数重数。下文 \(e(s)=\exp(2\pi i s)\)，\(\asymp,\lesssim\) 的常数允许依赖固定表及明示的固定参数。

**审查结论。** 在上述输入下，\(D=0\) 和 E21 成立。未发现需要改变结论的漏洞。最容易遗漏的条件分别是 R3 只给开域局部极限、变温谱的共同版本、模反演的拉回方向、两端点的极点和 E16 的极限次序。以下逐一补足。§1 的 C1a 可从有理角直接恢复条件密度。§§2–4 给出一条只用联合正测度的证明，可跳过逐纤维取值。§§5–6 可保留有限维圆环，省去两次实序列极限。

这里以 R3–R6 和 M1–M6 为前提。原格提取、共同减法、费用与伸长的条件均保留。结论不排除 \(D=0\) 时有稀疏的严格根或光状根，也没有给出原历史的正质量间隙。

## 1　复核上游平方界和第一重极限

**P4–P5。** 把 R6 的右边交换两参数，角变为 \(\beta=-b_0/d\)。左边对 \(B\) 的导数是 \(c'-A-C\)，右边为 \(-(d^2B^2)^{-1}(c'_*-A_*-C_*)\)，故解出 \(A\) 时 \(A_*\) 前为负号。固定 \(B\) 后，\(A\) 中角频率为 \(U\)。M2 给
\[
 c''(s)=D/2+\tfrac14\int_{(0,\infty)}e^{-sE/2}d\lambda(E).
\]
沿实轴积分，再沿竖线积分，用
\(\sup_{\Re s\ge r}|c''(s)-D/2|\to0\) 得 \(c'(s)=(D/2)s+o(|s|)\) 当 \(\Re s\to\infty\)。由 \(U\ge W_{mi}/2\) 及 R4，\(C,C'\) 受控。两参数在右半平面内全纯，故 P4、P5 对紧集内的复 \(B\) 可一致使用。倒数参数的实部也有正下界。

**P6–P9。** 三角核的变换为 \(H^{-1}\operatorname{sinc}^2(\Delta/(2H))\)。当 \(|\Delta|\le1,\ H\ge1\) 时不低于 \(1/(2H)\)，同段热权代价至多 \(e^{2/X}\)，故 P6 的 \(16\) 足够。P7 的同段及相邻段每行费用至多 \(6\)，较远段至多 \(16\sum_{n\ge1}n^{-2}\le32\)。P8 在 \(|\theta|\ge2/X\) 令 \(z_0=(X\theta)^{-2}\in[0,1/4]\)，则
\[
 |d\theta/d(\Im T_*)|=d^2\theta^2(1+z_0)^2/(1-z_0)
           \le (25/12)d^2\delta^2 .
\]
实部在 \([s_0,8s_0]\)，积分一阶导数用 \(Ue^{-s_0U}\le 2e^{-s_0U/2}/s_0\)。两支合计在 \(d=1,\delta\le1\) 的系数为
\(2(25/12)(2+14\cdot7\cdot4)38\cdot3=187150<200000\)。
P7、P8 的上界可把复温度换为其实部。P6 的下界只在零角和正实温度使用。以
\(G_b=b^2Q_b+b^{-2}Q_{1/b}\) 合并倒数两向，除以 \(X\) 后递推系数和
\[
             128\cdot200000\cdot (8/7)/8192^2
             =3125/7168<1/2 .
\]
每个缩小参数均小于 \(X\)，且 \(Q_b(X)/X\) 在 \(0<X\le1\) 上有界。对有界范围取上确界再扩大即得 P9。固定 \(j\le V<j+1\)，一行占至多两个 \(U\) 单位段，不同 \(m\) 所用的段互不相交。提取 \(e^{-bj/2}\) 后用 P9 于温度 \(b/2\)，各组 \(\ell^2\) 范数至多 \(C_b e^{-bj/2}\sqrt{X+j+1}\)。由三角不等式对 \(j\) 求和即得 P1。

**P10。** 取 \(T=X^{-1}-i\theta\)，反演乘子是 \(e^{-ih\theta}\widehat\psi(L\theta)/(2\pi)\)。主项 \(D/(2d^4B^2 T)\) 对应正半轴热权。减去主项后，\(|\theta|\le A/X\) 由 P5 支配收敛，在 \(A/X\le|\theta|\le1\) 用差及导数的 \(O(|\theta|^{-1}),O(|\theta|^{-2})\) 界分部积分。因 \(h\asymp X\)，且 \(\widehat\psi(L\theta)\) 总变差一致有界，费用为 \(O(A^{-1})\)。更远段为 \(O(X^{-1})\)。倒数项的 Plancherel 费用由 P8、P9 控制为
\(\sum_{\delta=2^k/L}O(X(\delta^3+\delta^4)(1+L\delta)^{-6})=O(X/L^3)\)，\(|\theta|\le2/X\) 的部分指数小。这里 \(1\le L\le C X\)，先固定 \(A\)，最后令 \(A\to\infty\)。

**E2。** 在 P10 取零角、正实温度 \(b\) 和非负光滑紧支撑 \(\psi\)，使 \(\psi\ge1\) 于 \([-1,1]\)。对 \(X<m\le2X\) 用 \(L=\kappa K\le X\)。记 \(S_m^\circ\) 截到 \(V\le L/2\)，\(S_m(b)=\sum V e^{-bV}\)。若 \(S_m^\circ>K/2\)，则在 \([P_m,P_m+L/2]\) 上该行贡献至少 \(e^{-4\pi-1}S_m^\circ/L\)，取 \(\kappa\) 小使其大于 P10 中有界部分的两倍。各段有重叠也可把贡献平方相加作总平方的下界。由 P10，
\[
 \sum_{S_m^\circ>K/2}(S_m^\circ)^2\lesssim_b X/L^2 .
\]
截尾至多 \(e^{-bL/4}S_m(b/2)\)，用 P1 后平方和为 \(O_b(X e^{-bL/2})\)。原值 \(>K\) 且截后 \(\le K/2\) 时，原值至多为截尾的两倍。固定 \(K\) 先加足够大的二进段，小 \(K\) 直接用 P1。这给出 E2 的 \(O_b(K^{-2})\) 平均平方尾。

**E3–E4。** 用 \(\tau=4\pi a\) 及权 \(\tau e^{-\tau k}\) 平移所有行，保留 \(k\) 的全部有限余类，再按 \(L^{-1}da/a\) 在 \(e^{-L}<a<1\) 混合。固定 \(a\) 的质量为 \(\tau/(e^\tau-1)\)，移一行的总变差范数至多 \(2\tau e^{-\tau}\)。混合质量趋于一，平移代价趋于零。P1 在任一内紧段控制期望点数。逐行逐紧段用可求和的例外概率取共同紧集，点碰撞相加重数，得到平稳子列极限 \((M,(N_m)_{m\in\mathbb Z})\)。\(M\) 在每个余类群上均匀，故为 \(\widehat{\mathbb Z}\) 的 Haar 变量。以下第一重极限沿同一子列。

从 R3 到 Abel 权有两个端点。对紧支撑余量测试 \(\phi\)，令 \(S=2\pi/\tau\)，则 \(u=\tau k\)。由 P1，
\(\sum_{k\le n}N_k^0(|\phi|)=O_\phi(n)\)。故 \(u<\epsilon\) 的加权贡献为 \(O_\phi(\epsilon)\)，\(u>A\) 的贡献为 \(O_\phi((1+A)e^{-A})\)。固定行移只改变余类、有限首项与趋于一的指数因子。R3 中 \(d(2V)=2\,dv\) 和 \(\tau S=2\pi\) 把 \(D/(4q)\) 变成 \(\pi D/q\)。E2 由 Abel 分部求和传到混合，故紧测试的二次矩也可取极限。对全部有限余类投影得到
\[
 \mathbb E[N_m(dv)\mid M]=\rho_m\,dv,\qquad
 \rho_m=\pi D\sum_{d\ge1}\frac{c_d(M+m)}{d^4}
       =\frac{\pi D}{\zeta(4)}
          \prod_p\sum_{\ell=0}^{v_p(M+m)}p^{-3\ell}.
 \tag{C1}
\]
有限角色投影仅保留 \(d\mid q\)。代入 \(c_d(n)=\sum_{j\mid d,\ j\mid n}j\mu(d/j)\) 即得乘积，各式绝对收敛。

**直接从有理角恢复 C1。** 也可完全跳过 R3 到 Abel 平均的换元。固定既约 \(r=p/d\)，令
\(T_{b,-r}(s)=\sum_{k\ge1}e(-kr)e^{-sP_k}S_k(b)\)。
由 \(1-e^{-sV}\le sV\) 及 P1，
\[
 |T_{b,-r}(s)-A_{b,-r}(s)|
      \le C_b s\sum_{k\ge1}e^{-sP_k}S_k(b/2)=O_b(1).
\]
P4 的倒数项沿实轴指数小。P5 在 \(\tau=2\pi s\) 下给
\[
 \lim_{\tau\downarrow0}\tau\sum_{k\ge1}e^{-\tau k}
                 e(-kr)S_{k+m}(b)
       =\frac{\pi D}{d^4 b^2}\,e(mr).
 \tag{C1a}
\]
移行时 \(e(-kr)\) 变成 \(e(-(k+m)r)e(mr)\)，这固定了角色的方向。以 \(q^{-1}\sum_{a=0}^{q-1}e((j-k)a/q)\) 投到 \(k\equiv j\bmod q\)，右端成为
\(\gamma_{q,j,m}/b^2\)，其中
\(\gamma_{q,j,m}=(\pi D/q)\sum_{d\mid q}c_d(j+m)/d^4\)。
固定 \(b_0>0\)，把该余类的平均正测度
\[
 \tau\sum_{k\equiv j\ (q),\,k\ge1} e^{-\tau k}
                 v e^{-b_0v}N^0_{k+m}(dv)
\]
经 \(v\mapsto e^{-v}\) 送到 \([0,1]\)。C1a 取 \(b=b_0+n,\ n\ge0\)，给出全部多项式矩，包含总质量。故弱极限恰是
\(\gamma_{q,j,m}v e^{-b_0v}dv\) 的像，两端均无原子。这同时核对 C1 和非紧热测试的一阶矩。再用 E2 即可取二次矩。

对热测试还要排除 \(v\to0\) 逃逸。P4–P5 给 \(s A_{b,0}(s)\to D/(2b^2)\)，用 \(A_{b,0}(s)\) 与 \(A_{b-\epsilon,0}(s)\) 夹住 \(\sum e^{-sP_m}S_m(b)\) 后再令 \(\epsilon\downarrow0\)。取 \(s=2a\) 得混合热期望 \(\pi D/b^2\)，全部由 C1 的开半轴积分取得。非负截尾 \(R\le S_m(b)\) 满足 \(R^2\le K R+S_m(b)^2{\bf1}_{S_m(b)>K}\)。先用一阶矩去尾，再送 \(K\to\infty\)，即可取所有固定温度、固定行间的二次矩与交叉矩。定义
\[
 X_m=N_m-\rho_m\,dv,\quad
 F_m^+(B)=\int ve^{-Bv}dN_m,\quad F_m(B)=F_m^+(B)-\rho_m/B^2,\quad
 \mathcal V(B)=\mathbb E|F_0(B)|^2.
\]
用稍小实部可付任意固定次导数，故这些向量在 \(L^2\) 中全纯。下半连续性把 E2 的尾界传到 \(F_0^+(1)\)。当 \(b\ge1\)，按 \(F_0^+(1)\le K\) 分拆，以 \(F_0^+(b)\le F_0^+(1)\) 得
\(\mathcal V(b+it)\le\mathbb E F_0^+(b)^2\le K\pi D/b^2+O(K^{-2})\)。取 \(K=b^{2/3}\) 得 E4。

## 2　E5–E8 的联合测度证明

令 \(\nu_C,\nu_C^+\) 分别是 \(F_m(C), F_m^+(C)\) 的平方谱，约定
\(\int e(n\theta)d\nu_C=\mathbb E F_n(C)\overline{F_0(C)}\)，在实轴作周期提升。谱的存在也可用有限平方和直接取得。对 \(f_m=F_m(C)\) 取密度
\(n^{-1}\mathbb E|\sum_{0\le j<n}f_j e(-j\theta)|^2\)，第 \(k\) 个矩为
\((1-|k|/n)_+\mathbb E f_k\overline{f_0}\)。质量固定，圆周上矩确定极限。由 \(L^2\) 连续性和紧集内的一致质量界，谱核弱连续，故可对 \(C\) 积分。

**逐纤维版本的核对。** E5 的原写法可用。平移在双边序列上可逆，取全体整数平移及稠密温度生成的可分约化子空间。在共同谱表示中，内圆盘的向量幂级数系数 \(f_j\) 满足 \(\sum r^j\|f_j\|_2<\infty\) 于任一缩小半径 \(r\)。于是 \(\sum r^j\|f_j(\theta)\|\) 在谱基准测度下属于 \(L^2\)。用可数圆盘和交叠处的可数稠密点去掉同一个零集，即得逐纤维全纯版本。E7 恢复变温时，Parseval 与 P1 给略大圆上的统一加权 \(L^2\) 界，Cauchy 公式给相同的几何尾。只保留 \(a\) 小于圆盘余量的一半即可，其余固定区间的费用为 \(O(1/L)\)。因此对角取值与极限可交换。若每个温度独立选代表，零向量可选成 \(f_t(\theta)={\bf1}_{\theta=t}\) 于 \((0,1)\)，沿 \(t=\theta\) 却恒为一。共同版本这一步不可直接略过。

**简化。** E9 以后只用联合测度。在 \(\theta\in\mathbb R,\ z=x+iy,\ y>0\) 上令 \(B=-iz\)，定义
\[
 d\mathcal P_L^+=\frac{4\pi}{L}\int_{e^{-L}}^1
       |A_{-iz,0}(a+i\theta)|^2\,da\,d\theta\,dx\,dy .
\]
先作 \(t=\theta-x\)，则 \(dx\) 的绝对 Jacobian 为一。令
\(b_k(C)=\int ve^{-Cv}dN_k^0(v)\)，\(C=y+it\)，有精确等式
\[
 A_{-iz,0}(a+i\theta)
      =\sum_{k\ge1}e^{-2\pi ak}e(-k\theta)b_k(C+a).
 \tag{C2}
\]
此时固定 \(y,t\) 后，右侧对 \(\theta\) 周期为一。对 \(y\ge b>0\)，
\(|b_k(C+a)-b_k(C)|\le C_b a S_k(b/2)\)。乘 \((4\pi a)^{1/2}\) 后用 Parseval 与 P1，代换前后的 \(L^2\) 范数有界，差为 \(O_b(a)\)。平方差对 \(L^{-1}da/a\) 积分为 \(O_b(1/L)\)。代换后的第 \(n\) 个矩含
\[
 e^{-2\pi an}\sum_{k\ge1}4\pi a e^{-4\pi ak}
                b_{k+n}(C)\overline{b_k(C)} .
\]
补空行处理 \(n<0\)。这与 §1 的混合二次矩相同，前因子在小 \(a\) 趋于一。对任一紧支撑连续测试，把 \(\theta\) 按整数平移求和作圆周测试，再对 \(y,t\) 支配收敛，即得 \(\mathcal P_L^+\to\mathcal P^+\)。设 \(R(\theta,t,y)=(\theta,\theta-t,y)\)，则
\[
 \begin{split}
 \mathcal P^+&=R_*\big(d\nu_{y+it}^+(\theta)\,dt\,dy\big),\qquad
 \mathcal P=R_*\big(d\nu_{y+it}(\theta)\,dt\,dy\big),\\
 d\mathcal P^+-d\mathcal P
   &=\sum_{r=p/q\ {\rm reduced},\ q>0}
       \frac{(\pi D)^2}{q^8|z-r|^4}\,\delta_r(d\theta)\,dx\,dy .
 \end{split}                                                    \tag{C3}
\]
C1 使误差与全部行的均值正交，既约角色系数为 \(\pi D/q^4\)，故得到这份原子和。C3 直接给 E6、E7 对参数积分后的版本。P7、P9 还给紧 \(z\) 集及紧角段 \(I\) 上
\(a\int_I |A_{-iz,0}(a+i\theta)|^2d\theta\le C_I\)，故 \(\mathcal P^+\) 在 \(I\) 上投到 \(z\) 后局部受 \(C_I\,dx\,dy\) 控制，基本域边界可忽略。

**模变换的方向。** 本文 \(d\mu(\gamma u)=g(u)d\mu(u)\) 指 \(\mu(\gamma E)=\int_Eg\,d\mu\)。同时平移 \(z,\theta\) 各一来自 \(e(-m)=1\)。在紧角段避开零时，P4 中 \(L_{B,0}\) 有界，平方及交叉项除以 \(L\) 后分别为 \(O(L^{-1}),O(L^{-1/2})\)。令 \(T=a+i\theta,\ T'=1/T,\ z'=-1/z\)。则 \(1/B=-iz'\)，且
\[
 |B|^{-4}d^2T\,d^2z=|T'|^{-4}d^2T'\,d^2z',
 \qquad \Im T'\to-1/\theta .
\]
这里 \(d^2\) 为平面面积。由上面的角段界，\(\Re T'\asymp a\) 导致的两段固定倍率截断费用为 \(O(1/L)\)。从而对反演有
\(d\mathcal P^+(-1/\theta,-1/z)=|\theta|^{-4}d\mathcal P^+(\theta,z)\)。
C3 的原子项同样变换，因为既约分母变为 \(|cp+dq|\)。减去这些原子后，验证极点上没有剩余质量即可复合。

给出逐个有理点的直接核对。固定 \(r=p/q\)，记 \(\widetilde B=B+ir\)。由 \(U=P_m+V\) 有
\[
 A_{B,0}(a+i(r+v))=A_{\widetilde B,-r}(a+iv).
\]
P5 给
\(a L_{\widetilde B,-r}(a+iau)\to D/[2q^4\widetilde B^2(1+iu)]\)。
在 \(|au|\le\delta\le1\) 可用 \(C/(1+|u|)\) 控制。零角缩放下，乘 \(4\pi a\) 的平方积分主项为
\[
       4\pi\frac{D^2}{4q^8|\widetilde B|^4}
                  \int_{\mathbb R}\frac{du}{1+u^2}
     = \frac{(\pi D)^2}{q^8|z-r|^4} .
\]
P8、P9 给倒数项在 \(|v|\le\delta\) 的归一平方积分上极限 \(O_{q,B}(\delta^3)\)，交叉项 \(O_{q,B}(\delta^{3/2})\)，均可对紧 \(z\) 集一致使用。在 \(r\) 取值一、支撑缩到 \(r\) 的连续截断即可比较原子。C3 已扣尽主项，故 \(\mathcal P\{\theta\in\mathbb Q\}=0\)。

对 \(\gamma=\left(\begin{smallmatrix}a_1&b_1\\c&d\end{smallmatrix}\right)\in SL_2(\mathbb Z)\)，以上得到
\[
 \begin{split}
 d\mathcal P(\gamma\theta,\gamma z)
      &=|c\theta+d|^{-4}d\mathcal P(\theta,z),\\
 d\Xi&=y^2d\mathcal P,\qquad
 d\Xi(\gamma\theta,\gamma z)
      =|c\theta+d|^{-4}|cz+d|^{-4}d\Xi(\theta,z),\\
 d\mathcal I&=|z-\theta|^{-4}d\Xi,\qquad
 d\mathcal I(\gamma\theta,\gamma z)=d\mathcal I(\theta,z).
 \end{split}                                                        \tag{C4}
\]
第一行移去 \(dx\,dy\) 的面积变换后，E8 的因子正是
\(|cz+d|^4/|c\theta+d|^4\)。原文对固定 \(z\) 的证明用同一 \(T'=1/T\) 换元，保留 \(|B|^{-4}\) 即可。以下只用 C4。

## 3　E9–E12 的展开和边界

**低频。** 在基本域 \(\mathcal F\) 上，\(\mathcal I\) 的总质量有限。由 C3，取完整条带 \(\Im z\ge\sqrt3/2\) 的一个 \(x\) 周期，积分等于
\[
   \int_{\sqrt3/2}^{\infty}\frac{dy}{y^2}
     \int_{\mathbb R}\frac{y^4\,\mathcal V(y+it)}{(y^2+t^2)^2}\,dt
\]
限制到 \(\mathcal F\) 后只会减小。内积分在 \(y\ge1\) 由 E4 得 \(O(y^{-1/3})\)，余下紧段用 P1。

E10 左边就是 \(\Xi\) 在 \(0\le x'<1,\ s\le y'\le2s,\ |\theta'-x'|\le T\) 的质量。把 \(z'\) 展开到 \(\mathcal F\)，左乘整数平移后由原始底行 \((c,d)\) 模同时变号编号。每个底行只留一个将实部放入该周期的平移。C4 给费用 \(|z'-\theta'|^4d\mathcal I\)。在壳
\(h\le |z'-\theta'|<2h,\ h=2^j s,\ j\ge0\) 内置 \(C=cz+d\)。有 \(|C|^2=y/y'\)。两不同底行的行列式绝对值至少一，故方向模 \(\pi\) 的间隔至少 \(s\)，且
\[
 |\sin\angle(C,z-\theta)|=
 \frac{y|c\theta+d|}{|C|\,|z-\theta|}
 =\frac{y'}{|z'-\theta'|}\le2s/h .
\]
若 \(h\le2s\)，整圈长 \(\pi\le2\pi s/h\)。否则由 \(\arcsin u\le\pi u/2\) 得可用弧长至多 \(2\pi s/h\)。故每壳至多 \(1+2\pi/h\) 个方向。将 \((2h)^4(1+2\pi/h)\) 加到 \(h\le2s+T\)，在 \(T\le1,\ s\le1/2\) 时为 \(O((s+T)^3)\)。对有限的基本域质量积分得 E10 第一行。

**高频。** 用未中心化的 \(F^+\) 多出 \(\mathbb E\rho_0^2/(y^2+t^2)^2\)，对 \(t\) 全轴积分为 \(O(y^{-3})\)，按 \(y^2dy\) 对一段倍频区间积分为 \(O(1)\)。故 \(T=1\) 的界仍成立。对每个样本，\(ve^{-yv}N_0(dv)\) 非负，平移三角核 \(2(1-|t-t_0|)_+\) 的 Fourier 变换仅多一个模一相位。因此任意单位段的未中心化平方积分至多为 \([-1,1]\) 上的两倍。覆盖 \([-T,T]\) 后去掉均值即得 \(O(T)\)。

**第二重极限。** 取
\(d\sigma_J=J^{-1}\int_{e^{-J}}^1 y^2\,d\nu_{y+it}(\theta)\,dt\,dy\) 于 \(\mathbb T\times\mathbb R\)。按倍频段应用上界，得
\[
 \sigma_J\{|t|\le T\}\lesssim
 \begin{cases}
 T^3+J^{-1}, & 0<T\le1,\\
 T, & T\ge1
 \end{cases}
 \qquad(J\ge1).
 \tag{C5}
\]
取局部弱极限 \(\sigma\)。用稍大的开段再缩回，C5 给极限的 \(O(T^3)\) 与 \(O(T)\)。于是 \(\sigma\{t=0\}=0\)，两端按倍频段求和有 \(\int t^{-2}d\sigma<\infty\)。

周期提升后令 \(x=\theta-t\)，记所得测度为 \(\Sigma\)。紧测试按整数平移求和给圆周上的连续测试，遇到 \(\theta\bmod1=0\) 的原子也适用。C3 表明极限前是
\(J^{-1}{\bf1}_{e^{-J}<y<1}d\Xi\) 投到 \((\theta,x)\)。固定一个 \(\gamma\)，在避开像极点的紧集上取光滑测试，再按 C4 拉回。令 \(u=cx+d\)，有
\[
 y'=y/|cz+d|^2,\qquad
 \Re\gamma z-\gamma x=\frac{c y^2}{u |cz+d|^2}.
 \tag{C6}
\]
像上 \(y'\to0\) 时，由逆变换的同式，原点也在避开极点的紧集上且 \(y\asymp y'\)。故权与测试的误差为 \(O(y^2)\)，每个倍频段由 E10 成本 \(O(1)\)，总误差除以 \(J\) 后消失。上下端固定倍率差和离实轴固定正距离的部分也只费 \(O(1/J)\)。于是
\[
 d\Sigma(\gamma\theta,\gamma x)
    =|c\theta+d|^{-4}|cx+d|^{-4}d\Sigma(\theta,x).
 \tag{C7}
\]
此式对每个完整矩阵分别取极限。未假定第二重极限不在有理竖线或横线上带质量。

## 4　E13–E14 的奇异性与精确覆盖率

对 \(K=\{0\le\theta<1,\ \delta\le|\theta-x|\le A\}\) 令 \(\mu_K\) 是 \(\Sigma|_K\) 到 \(\theta\) 的投影。取 \(L\ge16,\ Q\le q<2Q\) 的既约 \(0<p/q<1\)，写
\[
 I_{p,q}=\left(\frac pq+\frac1{Lq^2},\frac pq+\frac2{Lq^2}\right),
 \qquad U_{Q,L}=\bigcup I_{p,q}.
\]
各段互不相交。取 \(a_1p\equiv-1\bmod q,\ 0\le a_1<q\)，底行 \((q,-p)\)，得
\(\gamma u=a_1/q-1/[q^2(u-p/q)]\)。
在相应 \(K\) 段，\(Q\) 充分大时有 \(\delta/2\le|x-p/q|\le A+1\)。C7 的质量放大至少 \([L/(2(A+1))]^4\)。像的 \(x'\) 距 \(a_1/q\) 至多 \(2/(\delta Q^2)\)，\(\theta'\) 距这个分数在 \(L/2\) 和 \(L\) 之间。既约 \(a_1/q\) 互异且间隔至少 \(1/(4Q^2)\)，故重叠数至多 \(1+16/\delta\)。全部像落在 \(-1\le x'\le2,\ |\theta'-x'|\le L+1\)。给定 \(\theta'\bmod1,t\)，把 \(x'\) 放入长为一的半开区间恰好选中一个提升，故该像域质量 \(O(L)\)。得到
\[
                   \mu_K(U_{Q,L})\lesssim_{\delta,A} L^{-3}.
 \tag{C8}
\]

原文覆盖率下界可加强为精确的弱星极限。对任一固定区间 \(I\subset(0,1)\)，有
\[
 \lim_{Q\to\infty}L|I\cap U_{Q,L}|
      =\frac{\log 2}{\zeta(2)}|I| .
 \tag{C9}
\]
确实，按 \(p/q\in I\) 计整段只在两端可能造成 \(O(1/(LQ^2))\) 的长度误差。给定 \(q\) 的计数为 \(|I|\varphi(q)+O(\tau(q))\)，由容斥得到，\(\tau(q)\) 为正除数个数。除以 \(q^2\) 求和后误差 \(O((\log Q)/Q)\)。又
\[
 \sum_{Q\le q<2Q}\frac{\varphi(q)}{q^2}
    =\sum_{d<2Q}\frac{\mu(d)}{d^2}
                \sum_{Q/d\le j<2Q/d}\frac1j
    \longrightarrow \frac{\log2}{\zeta(2)} .
\]
内和一致有界，对固定 \(d\) 趋于 \(\log 2\)。固定 \(L\) 后对阶梯函数取线性组合，再作 \(L^1\) 逼近。若 \(\mu_K\) 的绝对连续部分为 \(f\,d\theta\)，C8–C9 便给
\((\log2)\|f\|_1/\zeta(2)\lesssim_{\delta,A} L^{-2}\)。送 \(L\to\infty\)，得 \(f=0\)。可数穷竭离对角段，故
\[
              \Lambda(d\theta)=\frac8\pi\int_{t\ne0} t^{-2}
                           d\sigma(\theta,t)
\]
为有限奇异测度。这里的奇异允许原子和奇异连续部分。

**反查。** 测度 \(|\theta-x|^2 d\theta\,dx\) 也满足 C7，且低频质量为三次。它的高频质量仍为三次，在每个非空厚度段上有绝对连续投影。仅有模变换和低频界无法推出 C8。

## 5　E15–E19 的窗、取模与算术独立

先固定 \(H\ge1\)。令 \(h\) 在 \([H,2H]\) 均匀，\(y\) 按 \(J^{-1}dy/y\) 分布于 \((e^{-J},1)\)，给定 \(y\) 后取中心 \(u\) 的密度 \(4y^3u^2 e^{-2yu}\)。取 \(h\) 与 \((y,u)\) 独立，三者共同独立于行过程。令
\[
 Y_m=(u e^{-yu})^{-1}\int_{(u,u+h]}v e^{-yv}dX_m(v).
\]
这份密度积分为一，且 \(\mathbb E(u^{-1}\mid y)=y\)。取有限列 \(c_m\) 和 \(P(\theta)=\sum c_m e(m\theta)\)。密度与分母的平方抵消后，把中心的积分从正轴扩大到实轴，负余量补零。窗是以 \({\bf1}_{[-h,0)}\) 作卷积，Fourier 核 \(e^{-itu}\) 下乘子为 \((e^{iht}-1)/(it)\)。固定 \(y>0\) 时加热后的总变差有二次矩，故 Plancherel 给
\[
 \mathbb E\left|\sum c_mY_m\right|^2\le
   \frac{4}{2\pi}\int |P(\theta)|^2\,\mathbb E_h
      \left|\frac{e^{iht}-1}{t}\right|^2 d\sigma_J(\theta,t).
 \tag{C10}
\]
在 \(t=0\) 按 \(h^2\) 延拓，固定 \(H\) 下连续有界。远尾由 C5 控制为 \(O_P(1/R)\) 于 \(|t|>R\ge1\)。沿同一列 \(J\to\infty\) 后才用 \(4/t^2\) 覆盖全部非零频率，得
\[
 \limsup_J\mathbb E\left|\sum c_m Y_m\right|^2
                  \le\int|P|^2d\Lambda .
 \tag{C11}
\]
上界对 \(H\) 一致。反向例子为
\(d\sigma_J=J^{-1}d\theta\,\delta_{1/J}(dt)\)。它满足 C5 且局部弱趋于零，逆平方积分却等于 \(J\)。若令 \(H=J\)，C10 中的窗核积分也与 \(J\) 同阶。这个例子检验的是 C5 到 C11 的极限顺序。

对 \(v=u+w,\ 0<w\le h\)，权比误差至多 \(w(1/u+y)\)。由 C1 有 \(\mathbb E|X_m|(dv)\le2\pi D\,dv\)。故
\[
 \mathbb E|Y_m-N_m((u,u+h])+\rho_m h|
 \le \frac{14\pi D}{3}\frac{H^2(1-e^{-J})}{J}.
\]
此处 \(\mathbb E h^2=7H^2/3\)。整数重数遂给所有有限整数列 \(k\) 的角色极限
\[
 \lim_J \mathbb E e\left(\sum k_mY_m\right)
       =\mathbb E\frac1H\int_H^{2H}
             e\left(-h\sum k_m\rho_m\right)dh .
 \tag{C12}
\]
若把 \(N_m\) 换成 \(\rho_m\,dv\)，左边恒等于一，右边通常不等于一。前面的加热误差界仍成立。

**E19 的短证。** 反设 \(D>0\)，给定非零 \(k\) 的有限支撑 \(S\)，选 \(m_0\in S\)。对每个充分大的素数 \(p\)，各 \(-m,\ m\in S\) 在模 \(p\) 下互异，选一个剩余类 \(b_p\) 避开它们。令 \(M_p\) 为 \(M\) 的 \(p\) 分量。以以下两个不交事件的并作为激活事件。
\[
 \begin{array}{ll}
  A_p^1 & p\mid M_p+m_0,\quad p^2\nmid M_p+m_0,\\
  A_p^0 & M_p\equiv b_p+p j\pmod {p^2}\quad(1\le j<p).
 \end{array}
\]
两支各有 \(p-1\) 个模 \(p^2\) 类，各自概率为 \((p-1)/p^2\)。激活时所有 \(m\in S\setminus\{m_0\}\) 的本地乘积因子均为一，\(m_0\) 的因子等概率取 \(1\) 或 \(1+p^{-3}\)。各素数独立，激活概率和发散，故几乎处处有无穷多个激活素数。发散性由 \(\prod_{p\le n}(1-p^{-1})^{-1}\ge\sum_{j\le n}1/j\) 得到。

**先揭示激活集合，再取稀疏子列。** 按激活集合本身选 \(p_{j+1}\ge2p_j\)，揭示未选中的全部素数分量。条件于这些信息，选中的二选一仍是独立公平位。具体可先为每个素数独立生成激活指示和独立公平位，激活时按公平位选择分支，再按相应条件分布生成分量。所选下标只依赖全部激活指示。支撑内其余 \(\rho_m\) 固定，\(\log\rho_{m_0}\) 是一个常数加上随机子和，正增量满足
\[
 w_j=\log(1+p_j^{-3})\ge \tfrac12p_j^{-3},\qquad
 \sum_{i>j}w_i\le \frac17p_j^{-3}<w_j .
\]
两个不同位串在首个不同位置即决定大小。每个指定值至多对应一个位串，单点概率至多 \(2^{-n}\) 对所有 \(n\) 成立。故
\(\mathbb P\{\sum k_m\rho_m=0\}=0\)，即 E19。原文的激活与反链证明也成立。若在揭示激活集合前预选几何增长的素数，激活概率和会收敛。

## 6　E20 可只在有限维圆环完成

原文两步实序列弱极限可用。C11 对单坐标的上界和平稳性给逐坐标紧性，有限二次型在弱极限下由下半连续性保留上界，C12 的角色则完整收敛。这里给出省去这两步的版本。

取 \(\epsilon=1/100\)。用 \(\Lambda\) 的奇异性取紧零测集 \(K_0\)，再取小的固定 \(\alpha>0\)，使
\(\Lambda(K_0^c)+4\pi^2\alpha^2\Lambda(\mathbb T)<\epsilon^2/4\)。
把圆周等分为 \(\lceil n/\alpha\rceil\) 格。令 \(L_n\subset\mathbb R^n\) 由所有碰到 \(K_0\) 的格中心处
\(v_n(\theta)=(e(j\theta))_{0\le j<n}\) 的实部与虚部张成。格并的长度趋零，故 \(d_n=\dim L_n=o(n)\)。在 \(K_0\) 上到这个空间的复线性延拓的距离平方至多 \(4\pi^2\alpha^2 n\)。对 \(L_n^\perp\) 的有限实正交基逐个用 C11，再对坐标基应用 C11。写 \(Y^{(n)}=(Y_0,\ldots,Y_{n-1})\)，得
\[
 \limsup_J\mathbb E\operatorname{dist}(Y^{(n)},L_n)^2
       \le n\epsilon^2/4,\qquad
 \limsup_J\mathbb E\|Y^{(n)}\|^2\le n\Lambda(\mathbb T).
\]
固定 \(R\) 满足 \(R^2>4\Lambda(\mathbb T)\)。以半径 \(\epsilon\sqrt n\) 的网覆盖 \(L_n\) 中半径 \(R\sqrt n\) 的球，网点数至多 \((1+2R/\epsilon)^{d_n}\)。在圆环 \(\mathbb T^n\) 上取闭集 \(B_n\)，要求对某个网点至少一半坐标的圆周距离 \(\le3\epsilon\)。若 \(Y^{(n)}\) 的范数 \(\le R\sqrt n\) 且距该空间 \(\le\epsilon\sqrt n\)，它距一个网点至多 \(2\epsilon\sqrt n\)，因 \(4<9/2\) 即落入 \(B_n\) 的提升。Markov 不等式给
\[
     \liminf_J\mathbb P\{Y^{(n)}\bmod1\in B_n\}\ge 1/2
                  \qquad(n,H\ \text{固定}).
\]
C12 确定圆环上沿 \(J\) 的弱极限。再令 \(H\to\infty\)，由 E19 和支配收敛，所有非零角色趋零，故趋于 Haar 概率。两次都对同一闭集使用上极限不超过极限测度的方向，得 \(\operatorname{Haar}(B_n)\ge1/2\)。但由坐标独立，
\[
 \operatorname{Haar}(B_n)
       \le (1+2R/\epsilon)^{d_n}\,2^n(6\epsilon)^{n/2}
       =(1+2R/\epsilon)^{o(n)}(24\epsilon)^{n/2}\to0 .
\]
矛盾。故 \(D=0\)。本证明让 \(n\) 最后趋于无穷，对 \(H\) 或 \(n\) 都没有要求第一、第二重极限的收敛速度。

## 7　E21 的另一条回代与复算

**正向衔接。** E1 使 R3 的主项消失，R4 给非零纵行热和 \(o(y^{-2})\)。由 §1 热期望和 E2，先取有限阈值再去尾，可得 E21。还可直接回代 P9。此时 P5 给固定 \(H\) 下
\[
 \frac1X\int_{|\theta|\le1/H}
       |L_{b,0}(X^{-1}+i\theta)|^2\,d\theta\longrightarrow0 .
\]
换 \(u=X\theta\)，除以 \(X\) 后的振幅受 \(C_b/(1+|u|)\) 控制，逐点极限为零。代入 P9 递推，令 \(g=\limsup_{X\to\infty}G_b(X)/X\)。已有 \(G_b(X)/X\) 的全局界，可先去掉几何尾再取上极限。因此 \(0\le g\le(3125/7168)g\)，即 \(Q_b(X)=o_b(X)\)。按 §1 固定 \(j\le V<j+1\) 分组，逐个固定 \(j\) 得 \(o_{b,j}(\sqrt X)\) 的 \(\ell^2\) 范数，上界 \(C_b e^{-bj/2}\sqrt{X+j+1}\) 可除以 \(\sqrt X\) 求和。于是 \(\sum_{m\le X}S_m(b)^2=o_b(X)\)，任意正紧余量窗的点数平方和也是 \(o(X)\)。P7 亦给原文末尾的无对数平均角段估计。

**输入版本。** 此次只读审查的 SHA-256 如下，原稿后续修改时应按差异复核。

| 原稿 | SHA-256 |
| --- | --- |
| E1–E21 | 4b62c43dad91af32f8639a3d1bbc36da92f4613ed4332bf49a86130e531af8b3 |
| P1、P4–P10 | a5107265bca00b1ac3ce7cf975c249e656dd5f764b73234913b63f7d0a9bd49a |
| R3–R6 | 61fa624f6114679cf1dcedf9b6548af3ce349671a65c0919ac808967896fa673 |
| M1–M6 | 2278733d41a1607566087563d0d7d55c20e911d2958b91518ca2bf935602849b |

**复算入口。** 项目根执行以下命令。只用标准库，无数据文件和写入。判据用整数和有理数，浮点只展示覆盖比例。有限测试包括 C1 的余类热密度和自相关、C2 的全部有符号 Laurent 系数与反相对照、C4–C7 的联合测度与方向、C8–C9 的有限重叠及局部覆盖、C10–C12 的周期行窗平方、取模和极限换序对照、E19 的公平分支和 E20 的网点界。弱极限、无穷级数与上游物理输入依正文核对。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-energycheck114/check.py
~~~
