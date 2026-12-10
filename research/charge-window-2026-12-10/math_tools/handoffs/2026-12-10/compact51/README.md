# 第 51 轮 · 空间分块的两项原格障碍

沿用[动能截断](../least-response/KINETIC.md)与[高块及短矩](../least-response/PR.md)的记号。以下是独立推导。对普通有限周期空间格、时间真空、正耦合 SU(2) Wilson 原作用，得到两项不同的结论。

* 对所有链接一起作上轮的总荷截断，低块本身的相对条件数可以严格证明随体积指数增长。两档实际耦合下有 $\kappa(PGP)>22^{L^3/4}$。对 $s=2$、$\beta\ge32$ 且 $12\log\beta\le L^3$ 的格族，同样有 $\log\kappa(PGP)\ge L^3/12$。
* 若改为固定逐边截断，随空间扩盒，归一高块的范数趋于 1。即使允许次线性多个标记位置越界也如此。这条反向结论不适用于上轮的广延总荷门槛。

前者支持采用单位阵度量下的绝对误差及移位惯性。后者表明不能直接用固定逐边张量盒维持高块前提。两项均不决定真实第二本征值。

## 1　低块中的原格小方向

记 $K$ 为链上归一动能卷积之积，表示 $n=2j$ 的乘子为 $c_n=I_{n+1}(\beta)/I_1(\beta)$。$W$ 为正空间磁权。在 Gauss 不变空间上
\[
 G=K^{1/2}W K^{1/2},\qquad T=G/\|G\|.
\]
取 $M$ 张互不共边的空间小方环，$f=\prod_p\chi_n(U_p)$，$\chi_n$ 为维数 $n+1$ 的角色。Haar 下这些环独立均匀，故 $\|f\|=\|1\|=1$。两者都满足 Gauss 约束，$Kf=c_n^{4M}f$。若 $P$ 保留两者，则
\[
 \frac{\langle f,G f\rangle}{\langle 1,G1\rangle}
 =c_n^{4M}\frac{\int |f|^2 W}{\int W}
 \le \rho_n^M,\qquad \rho_n=(n+1)^2c_n^4. \tag{1}
\]
故 $\kappa(PGP)\ge\rho_n^{-M}$，条件数取保留空间上的谱比。这里完全没有假定磁权下各环独立。

偶数 $L\ge4$ 时，每一层取起点 $x,y$ 都为偶数的 $xy$ 面，$M=L^3/4$。取 $n=2$，总动能成本至多 $4Mn=2L^3$，因 $L_n(s\beta)\le n$。故整组落在上轮全 $3L^3$ 条边、门槛 $9L^3/2+7$（改成 $9L^3/2+1$ 也成立） 的保留空间。由 Bessel 正级数逐项比较，
\[
 c_n(r)\le (r/2)^n/(n+1)!,\qquad
 \beta\in[2,63/25]\implies
 \rho_2\le9[(63/50)^2/6]^4<1/22 .
\]
对任意固定 $\beta>0$ 也可先取 $n$ 使 $\rho_n<1$，再稀疏取正密度的面使 $4Mn\le 9L^3/2$。

**随耦合增长的下界。** 在上轮 $s=2$ 的总荷截断下，令 $b=\log\beta$，假设 $\beta\ge32$ 且 $12b\le L^3$。取
\[
 m=\lceil\sqrt{3\beta b}\rceil,\qquad n=2m,\qquad M=\lfloor L^3/(6b)\rfloor .
\]
有 $m\le\beta$ 且 $m+1\le\sqrt{6\beta b}$，因为 $b/\beta$ 在此区间递减且 $3<\log 32<4$。故 $L_n(2\beta)\le n(n+2)/(4\beta)=m(m+1)/\beta\le 6b$，选取的 $M\le L^3/4$ 张面总成本至多 $4L^3$。

由 Bessel 递推 $I_{2j-1}-I_{2j+1}=4j I_{2j}/\beta$ 及 $I_{2j+1}/I_{2j}<1$（后者是密度正比于 $e^{\beta t}(1-t^2)^{2j-1/2}$ 下的 $t$ 均值，分部积分即得），
\[
 c_{2m}\le\prod_{j=1}^{m}(1+4j/\beta)^{-1}
 \le (1+2m/\beta)^{-m/2}
 \le e^{-m^2/(\beta+2m)}\le\beta^{-1}.
\]
中间只取 $j\ge m/2$ 的因子并用 $\log(1+x)\ge x/(1+x)$。从而 $\rho_n\le9/\beta^2\le1/\beta$。式 (1) 给
\[
 \log\kappa(PGP)\ge Mb\ge L^3/12 . \tag{1a}
\]
这条结论允许耦合和空间边长共同增长，保留上述显式量词。

令 $A=PTP,B=QTP,D=QTQ\le\delta I$。对 $\lambda>\delta$，正块 Cauchy 给 $B^*B\le\delta A$，所以
\[
 A\le F(\lambda)=A+B^*(\lambda-D)^{-1}B
 \le \frac{\lambda}{\lambda-\delta}A.
\]
相应地 $\kappa(F)\ge(1-\delta/\lambda)\rho_n^{-M}$。这不要求求逆 $F$。对 $F-\lambda I$ 作绝对误差包围时，远低于阈值的方向有大负余量。式 (1) 没有给出移位后离零点的距离。下面补出短矩 Gram 真正的正小方向。

### 1.1　任意阶原格短矩 Gram 正定且病态

本节取各向同性 $\beta>0$、三维周期空间格 $L\ge4$。$P$ 是物理空间上只保留有限多个全链接表示标签的投影，例如所有链接一起作上述总荷截断。令 $d\ge1$ 为任意有限阶数。以下结论依赖原磁面权，抽象正收缩可以有精确的短矩核空间。

首先证明
\[
 \sum_{j=0}^{d} G^j p_j=0,\qquad p_j\in\operatorname{ran}P
 \quad\Longrightarrow\quad p_0=\cdots=p_d=0.                  \tag{1b}
\]
$K$ 与 Gauss 平均对易，$W$ 规范不变，每个 $p_j$ 和每次作用所得向量都在同一物理空间，故 $G$ 在整条等式中可写为 $K^{1/2}WK^{1/2}$。所有 $c_n>0$，$W$ 严格正，$G$ 单射。$p_0$ 是有限 Fourier 和，故在 $K^{-1/2}$ 的定义域，各 $G^jp_j$ 在 $j\ge1$ 时也在其中。施加该算子再除以 $W$，得到
\[
 W^{-1}K^{-1/2}p_0=-K^{1/2}p_1-Kh,\qquad
 h=WK^{1/2}\sum_{j=2}^d G^{j-2}p_j\in L^2.                 \tag{1c}
\]
空和取零。左右两边都有连续代表，因 $K$ 的核在紧空间上连续，其余因子是有限 Fourier 和及连续磁权。Haar 测度满支撑，等式逐点成立。此时可以固定所有其余链接。

固定一条边，记其四元数坐标为 $u\in S^3$，其余边为 $o$。该边在四张不同的空间面中各出现一次，因此 $W(u,o)=W_0(o)\exp[\beta a(o)\cdot u]$，在其余边全为单位元时 $|a|=4$。取开邻域使 $|a|>1$。对每个这样的 $o$，置 $q=-a/|a|$，任取与 $q$ 正交的实单位向量 $r$，沿圆
\[
 u(t)=q\cos t+r\sin t
\]
限制 (1c)。有限 Fourier 和是四元数实坐标的多项式，在圆上为三角多项式。$Kh$ 的单边因子是 $e^{\beta u(t)\cdot v}/F_0(\beta)$，$v$ 为积分变量。复化 $t$ 后在每个紧集一致有界，其他边核有界，$h\in L^1$，故积分给整函数。由恒等定理，(1c) 沿圆延至复数 $t$。

在 $t=is$、$s\to+\infty$ 时，$|Kh(u(is),o)|\le C_o\exp(\beta\cosh s)$，因实部只含 $q\cosh s$。左边却是正常数乘 $\exp(\beta|a|\cosh s)$ 再乘 $K^{-1/2}p_0$ 在圆上的 Laurent 多项式值。若该多项式非零，其模为 $c e^{\ell s}(1+o(1))$，$c>0,\ell\in\mathbb Z$。即使 $\ell<0$ 也与右侧增长上界矛盾。遍历 $r$ 即覆盖整张 $S^3$，故 $K^{-1/2}p_0$ 在非空实开集为零。它在连通的全链接群上实解析，因而恒为零。得到 $p_0=0$，用 $G$ 单射约去一阶后归纳即得 (1b)。这里只复化了一条边的圆参数。若时间与空间耦合不同，上述增长比较至少要重新核查 $\beta_{\rm space}|a|>\beta_{\rm time}$。

于是 $H^{(d)}=[PT^{i+j}P]_{0\le i,j\le d}$ 在保留空间的 $d+1$ 个副本上严格正定。只在末列放入式 (1) 的单位向量 $f$ 可得
\[
 \lambda_{\min}(H^{(d)})\le\|T^d f\|^2\le\langle f,T f\rangle\le\rho_n^M,
 \qquad \kappa(H^{(d)})\ge\rho_n^{-M}.                    \tag{1d}
\]
最后用了第零列对角块为单位阵。即使作任意可逆的时间多项式变基，仍有
\[
 \boxed{\ \kappa(H_{\rm basis}^{(d)})\ge(1-\delta)\rho_n^{-M}.\ }    \tag{1e}
\]
确实，取 $T$ 的单位顶态 $\Omega$，则 $\|Q\Omega\|^2\le\|QTQ\|\le\delta<1$。令 $p=P\Omega/\|P\Omega\|$，有 $\|T^d p\|^2\ge|\langle\Omega,p\rangle|^2\ge1-\delta$。在任意同一时间基中取表示单项式 $t^d$ 的系数向量，分别张量 $p$ 和 $f$，比较两个 Rayleigh 商。系数范数完全抵消，给 (1e)。这覆盖未归一的 $G$ 所作原始短矩，也允许逐阶缩放。它不排除同时依赖空间标签的预处理，也不给移位惯性问题的条件数。

## 2　固定逐边截断必失去高块余量

在有限空间格取 $M$ 条标记边，每条边能选一张不含其余标记边的普通四边磁面。上节各面各选一边即可。$P_e$ 保留第 $e$ 边的 $n\le J$，$J$ 为固定非负整数。令 $\Omega$ 为 $G$ 的归一顶向量。对固定 $\beta>0$，有与盒、标记数无关的 $c=c_{\beta,J}>0$，对任意标记子集 $S$，
\[
 \left\langle\Omega,\prod_{e\in S}P_e\Omega\right\rangle\le(1-c)^{|S|}. \tag{2}
\]
这些对易投影的联合测量中，令 $H$ 计越界边数。展开 $\prod_e[z+(1-z)P_e]$，任意 $0<z<1$ 给
\[
 \Pr(H\le r)\le z^{-r}[1-c(1-z)]^M.
\]
若保留投影 $P\le\mathbf1_{H\le r}$，则 $T\ge|\Omega\rangle\langle\Omega|$ 给
\[
 \|QTQ\|\ge 1-z^{-r}[1-c(1-z)]^M. \tag{3}
\]
故 $r=o(M)$ 时右侧趋于 1。式 (2) 已在所有子集上成立才可如此展开。没有假定各边独立。

### 2.1　把真空写成两个正半片

先放大 $J$ 直至单边核 $P_eK_e$ 逐点非负。此操作扩大各通过事件，最后按投影包含传回原 $J$。放大可行，因为归一核的角色展开绝对一致收敛至严格正函数。以下 $J$ 指放大后的值。

原始全链接空间上 $W^{1/2}KW^{1/2}$ 的核连续严格正，紧性和取绝对值的变分原理给唯一正顶态 $\psi$。规范不变性使它自动落入物理空间。令 $w=W^{1/2}\psi$，则
\[
 w=WK w/\|G\|,\qquad
 \Omega=K^{1/2}w/\|K^{1/2}w\| .
\]
这里只用 $K$ 核的逐点正性。对目标标记边所在面，固定四边外的当前片并在 $Kw$ 内条件于邻片。四边按环向取 $u_i\in SU(2)=S^3$，$t=\tfrac12\operatorname{Tr}(u_1u_2u_3u_4)$。局部的 $w$ 是以下函数的正混合，允许乘正常数，
\[
 e^{\beta t}\prod_{i=1}^4 \frac{e^{h_i\cdot u_i}}{F_0(|h_i|)},\quad
 |h_i|\le 4\beta,\qquad F_0(r)=2I_1(r)/r.
\]
每边另有三张空间面及一项相邻时间核。$L\ge4$ 时其余每个面至多触及该环的一边。把乘积概率推到环元得到四个单边密度的卷积 $d\nu$。每个单边的表示平均是酉阵乘 $c_n(|h_i|)$，所以
\[
 \left|\int\chi_n\,d\nu\right|
 \le(n+1)\left[\frac{(2\beta)^n}{(n+1)!}\right]^4. \tag{4}
\]

### 2.2　一致可见的高角色组合

构造实多项式 $f(t)=\sum_{n=J+1}^{h}f_n\chi_n(t)$，使对每种上述卷积
\[
 \int f(t)e^{\beta t}d\nu\ge 1/4. \tag{5}
\]
记 $k=J+1$，$x=\beta/2$，$E\ge e^\beta$。取 $N\ge k$，先令
\[
 g=e^{-\beta t}\left(1+\sum_{r=0}^{k-1}a_r\chi_{N+r}\right),\quad
 \langle\chi_i,g\rangle_{\rm Haar}=0\quad(0\le i<k).
\]
系数矩阵 $U_{ir}=\langle\chi_i,e^{-\beta t}\chi_{N+r}\rangle$ 满足
\[
 |\det U|\ge d=x^{kN}\prod_{i=0}^{k-1}\frac{i!}{(N+i)!}. \tag{6}
\]
事实上 $2t$ 在角色基是半线邻接阵 $S+S^*$，$S$ 为单向前移。交错变号后取正指数。第 $k$ 外幂上的生成元是每次移动一个粒子一步，重合为零，未重合时次序不变，故矩阵元非负。只留向前移动的路径给下界，亦即 $e^{xS}$ 从连续首 $k$ 点到平移 $N$ 后各点的子式。取出 $x^{kN}$，余行列式为 $\det[1/(N+r-i)!]$。各列乘 $(N+r)!$ 后是降阶乘 Vandermonde，即得 (6)。

令 $m=N-J$，取 $m+1\ge x$。距离 $l\ge m$ 的邻接指数元用整线行走上界
$\sum_{b\ge0}x^{l+2b}/[b!(l+b)!]\le E x^m/m!$。
Cramer 法则给
\[
 |a_r|\le a=k! E^k(x^m/m!)^{k-1}/d .
\]
按 (4)，取足够大 $N$ 可使
\[
 a\sum_{n=N}^{N+J}(n+1)[(2\beta)^n/(n+1)!]^4\le1/2.
\]
确实，固定 $k,\beta$ 时 $\log a\le N\log N+O(N)$，求和项的对数至多 $-4N\log N+O(N)$。所以 $\int g e^{\beta t}d\nu\ge1/2$。

将 $g$ 中指数换为 $L_0$ 阶 Taylor 多项式后正交删去前 $k$ 个角色，所得 $f$ 只含 $J<n\le h=N+J+L_0$。记 $C=1+k(N+k)a$。逐角色投影的无穷范数至多 $i+1$，故
\[
 \|f-g\|_\infty\le [1+k(k+1)/2]E C\,\beta^{L_0+1}/(L_0+1)! .
\]
让右边至多 $1/(4E)$ 得 (5)。另有 $\|f\|_2\le EC$。先截成有限和确保下一步的逆动能代价有限。

### 2.3　逐个收取越界概率

以 $K_p$ 记目标四边动能之积，$e$ 为其标记边。Haar 归一的 $\chi_n(U_p)$ 在四条边均有标签 $n$。由加权 Cauchy，
\[
 K_p(I-P_e)\ge\alpha |f\rangle\langle f|,\qquad
 \alpha=\left(\sum_{n>J}|f_n|^2 c_n(\beta)^{-4}\right)^{-1}.
\]
对任一其余已通过的标记集 $S$，四边以外的核 $R=K_{p^c}\prod_{b\in S}P_b$ 同时是正算子和逐点非负核。前者允许张量化上述序，后者允许在两个半片分别使用 (5)。具体地，写 $w_o$ 为固定外片 $o$ 的四边函数，则 $\int f w_o\ge(4E)^{-1}\int w_o$，且 $K_p$ 核至多 $E^4$。因此
\[
 \langle w,[K_p(I-P_e)\otimes R] w\rangle
 \ge\frac{\alpha}{16E^6}\langle w,(K_p\otimes R) w\rangle .
\]
这就是在已通过 $S$ 后越界的联合概率下端。逐边迭代得 (2)。整个证明在全链接空间中计算规范不变态的二次型，没有把切口两侧的物理空间认作独立张量积。

## 3　真正独立旁观区域的正向校准

设 $T=X\otimes Y$，两因子正紧、顶值均为 1，$P=P_X\otimes I$。在 $Y$ 的本征值 $y>0$ 上，$A,B,D$ 都是主动块对应量乘 $y$，因而
\[
 F(\lambda)|_y=yF_X(\lambda/y),\qquad
 S_m=S_{X,m}\otimes Y.
\]
第二式由每条返回列乘 $y^{j+1}$ 后闭像不变得到，$y=0$ 上压缩亦为零。若只读 $X$ 且旁观端是真空，所有矩等于主动矩。若作同一周期的归一热迹，旁观端全程空传播，则分子、分母同乘 $\operatorname{Tr}Y^q$，要求此迹有限。全谱第二比值仍是两因子第二比值的较大者。局域抵消无法排除旁观慢态。

即使局域量完全抵消，直接求短矩 Gram 的逆仍可能昂贵。取 $X$ 为到 $(2,1)/\sqrt5$ 的秩一投影，$P_X$ 取首坐标，$Y=\operatorname{diag}(1,1/2)^{\otimes M}$。高块范数始终为 $1/5$。一阶 Gram 在每个 $y$ 上为
\[
 H_y=\begin{pmatrix}1&4y/5\\4y/5&4y^2/5\end{pmatrix},
 \quad\det H_y=4y^2/25>0,\qquad
 \kappa(H)\ge (5/4)4^M .
\]
因而既没有核空间争议，也没有从高块前提得到体积一致的 Gram 稳定性。

## 4　有理复算及适用边界

从项目根运行 `python3 -B math_tools/handoffs/2026-12-10/compact51/check.py`。只用标准库，不联网、不写文件。[脚本](check.py)对 $2\le\beta\le63/25$ 一致取 $E=13$。未归一单边指数核在 $k$ 以后的角色尾由
$E\sum_{n\ge k}(n+1)(\beta/2)^n/n!$ 上控，令它小于 $1/E$，即可保证截断核非负。用 $x\ge1$ 给 (6) 下端和 $c_n\ge1/[E(h+1)!]$，其余取耦合上端。复算得
\[
 J=7,\quad N=111,\quad L_0=264,\quad h=382,\qquad
 c\ge[16E^{12} C^2 ((h+1)!)^4]^{-1}\ge10^{-4146}.
\]
故此统一常数适用于 $J\le7$，只说明渐近体积障碍，无法在实际小盒产生可见的越界数。任意更大固定截断可按同一证明另取常数。复算另查 (6) 的八阶行列式、式 (1) 的有理系数、旁观 Gram 和越界生成函数。数值没有替代对原作用的条件分解。

若要把分块用于正向证明，仍须对真实跨块磁作用及边界 Gauss 匹配后的所有慢方向给移位余量，或明确只检验指定局域源。固定耦合的扩盒障碍不能交换为沿细化序列的一致结论。
