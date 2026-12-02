# 稀疏平面保留哪些 Wilson 谱

每隔 \(R\) 层保留一个平面时，完整 Wilson 测度满足一个精确关系。对三族平行墙分别求切向基本面迹的和，再把三个方向相加，得到的墙标量，包含完整零空间动量基本面标量的**全部正谱测度**。墙还采到沿三条坐标轴的特定非零总动量。在 Wilson 作用的高斯二次模型里，可以算出其中的长波。空间热力学极限下，即使墙间距为 \(R\)，归一化墙标量的时间关联仍有 \(1/(R n^5)\) 长尾。以下给出两个结果各自的适用条件与归一化。

## 一　完整 Wilson 测度的谱分解

取空间周期长方体 \(\Lambda=\prod_{i=1}^3\mathbb Z/L_i\mathbb Z\)，\(V=L_1L_2L_3\)，三个 \(L_i\) 都被 \(R\) 整除。使用一步平移不变的作用和真空，时间片上以位置 \(r\) 为起点。用 \(P_i(r)=\operatorname{ReTr} U_{jk}(r)/2\) 表示法向为 \(i\) 的 \(SU(2)\) 空间基本面，\((i,j,k)\) 按循环排列。取 \(O_i=1-P_i\)，所有下式也适用于对三个 \(O_i\) 同乘一个常数。基本面迹在每个构型上对局部规范变换不变。定义

\[
 F_i(k)=V^{-1}\sum_{r\in\Lambda}e^{-ik\cdot r}O_i(r),\qquad
 F=\tfrac13\sum_i F_i(0),\qquad
 W_o=\frac{R}{3V}\sum_i\sum_{r:\ r_i=o_i\bmod R}O_i(r).
\]

每个方向恰有 \(V/R\) 个入选基本面，所以 \(\langle W_o\rangle=\langle F\rangle\)。对于立方空间三个法向等权，\(o=0\) 时 \(W_o\) 对以原点为中心的立方旋转不变。其余共同平移的墙也可使用。法向 \(i\) 的基本面跨越切向的周期边界时，仍完全在同一张保留墙上。

把指标函数写成圆周字符之和，取 \(k_{i\ell}=(2\pi\ell/R)e_i\)，就有逐构型恒等式

\[
 W_o=F+\frac{1}{3}\sum_{i=1}^3\sum_{\ell=1}^{R-1}
          e^{2\pi i\ell o_i/R}F_i(k_{i\ell}).
 \tag{1}
\]

每条轴上的 \(\ell\) 逐个按模 \(R\) 计数。共轭动量成对，偶数 \(R\) 的奈奎斯特动量仅算一次。三个法向的非零字符互异。设 \(\mathcal T=e^{-H}\) 是真空能已减去的正 Wilson 转移矩阵，\(\Omega\) 是归一化平移不变真空。对观测量 \(A\)，记 \(A_c=A-\langle A\rangle\)，定义 \(\nu_A(D)=\|{\bf 1}_D(H)A_c\Omega\|^2\)。空间平移与能量谱投影对易，故不同字符在每个能量集 \(D\) 上都正交。对式 (1) 得

\[
 \boxed{\quad \nu_{W_o}=\nu_F+
       \frac{1}{9}\sum_{i=1}^3\sum_{\ell=1}^{R-1}\nu_{F_i(k_{i\ell})}.\quad}
 \tag{2}
\]

零动量处三个方向的交叉项已全部包含在 \(\nu_F\)。用 \(C_A(n)=\langle A_c\Omega,\mathcal T^n A_c\Omega\rangle\) 取拉普拉斯变换，得到同样的关联分解，且 \(C_{W_o}(n)\ge C_F(n)\ge0\)。如果 \(\nu_{W_o}((0,M))=0\)，则 \(\nu_F((0,M))=0\)。这里传递的是该基本面观测量的真空谱下界。全空间、连续极限以及其余通道各自需要相应的统一估计。在有限体积或取极限时可给墙、完整标量和各个动量项共同乘同一归一化因子。例如协方差同乘 \(V\) 可研究空间积分的关联密度。否则 \(1/V\) 定义的平均量可能在热力学极限有零方差。尺度重整化、非零极限及其与目标连续场的识别也需另行证明。对 Wilson 转移正性可对照原始构造。[Lüscher，正转移矩阵](https://doi.org/10.1007/BF01614090)

两次插入使用同一组偏移 \(o\)。先按共同偏移平均两次插入的乘积，式 (2) 的关联版本在任意一对场数据上已有代数对应式，其中非零项是共轭 Fourier 系数的乘积。单一构型上的乘积可带任意符号。把每个插入先各自平均再相乘则只剩 \(F\)。固定任意外部墙边值时，条件测度可能失去一步平移对称性，式 (2) 使用完整平移不变测度或其精确边际。若时间也在长度 \(N_t\) 的圆周上，非零动量项为

\[
 Z^{-1}\operatorname{Tr}
  (\mathcal T^{N_t-n}F_i(k)^\dagger\mathcal T^{n}F_i(k))\ge0,\qquad 0\le n\le N_t ,
\]

这是 Hilbert–Schmidt 范数平方除以 \(Z\)，有限温度关联仍然分解。真空谱阈值需要投影到真空或取受控的 \(N_t\to\infty\) 极限。在完整 Wilson 理论中，别名的总动量标签 \(2\pi\ell/(aR)\) 本身没有给出统一的转移能下界。

## 二　Wilson 作用二次项在墙上的精确积分

采用格距为一的对数链接幅度，\(U_\mu(r)=\exp(ig_0 A_\mu^a(r)\sigma^a/2)\)，\(\beta=4/g_0^2\)。用前向差分 \(\Delta\) 记

\[
 B_{\mu\nu}^a=\Delta_\mu A_\nu^a-\Delta_\nu A_\mu^a,\qquad
 1-\operatorname{ReTr}U_{\mu\nu}/2
   =\frac{g_0^2}{8}\sum_a(B_{\mu\nu}^a)^2+O(g_0^3).
\]

所以 \(S_W=\beta\sum_p(1-P_p)\) 在平凡联络的二次项是
\(S_2=\tfrac12\sum_{r,\mu<\nu,a}(B_{\mu\nu}^a)^2\)。\(O(g_0^3)\) 仅描述给定链接幅度的局部展开。以下高斯积分以 \(S_2\) 为精确作用；由此没有全体积、大时间的非阿贝尔余项估计。[Wilson 的格点作用](https://doi.org/10.1103/PhysRevD.10.2445) · [Ramos 与 Sint 的格点规范核与基本面展开](https://doi.org/10.1140/epjc/s10052-015-3831-9)

先固定一种颜色，取 \(A_y(t,x)\)，令 \(q_y=q_z=0\)。在此动量扇区，线性规范变换 \(A_y\mapsto A_y+\Delta_y\alpha\) 不改变该极化，横向场在二次作用中与其余分量解耦。时间及切向坐标使用酉 Fourier 变换。若直接取在 \(y,z\) 不变的实空间链接值，作用整体另有 \(L_yL_z\) 因子。设 \(\hat v=2\sin(v/2)\)，按时间动量 \(\omega\) 化为一条链。也可取墙内切向动量 \(q=(q_y,q_z)\)，选切向平面内与离散梯度正交的单位极化，采用中点相位后 \((-\hat q_z,\hat q_y)/Q\) 即可，其中 \(Q^2=\hat q_y^2+\hat q_z^2\)。两个情形使用同一公式

\[
 S_{\omega,q}=\frac12\sum_{x=0}^{L_x-1}
  (|u_{x+1}-u_x|^2+\mu^2|u_x|^2),\qquad
 \mu^2=\hat\omega^2+Q^2,\qquad
 \lambda=2\operatorname{arsinh}(\mu/2).
\]

保留 \(w_j=u_{jR}\)，共 \(N_w=L_x/R\) 张墙，\(\kappa=2\pi m/N_w\)。每个宽 \(R\) 的区间计入全部内部链接的梯度项，两端质量项各取半重，相邻区间相加恢复原作用。给定端值 \(u,v\)，内点满足 \(-u_{s-1}+2\cosh\lambda\,u_s-u_{s+1}=0\)。极小解为

\[
 u_s=\frac{\sinh((R-s)\lambda)u+\sinh(s\lambda)v}{\sinh(R\lambda)}.
\]

把解代回该区间的作用得

\[
 \frac{\sinh\lambda}{2\sinh(R\lambda)}
       \{\cosh(R\lambda)(|u|^2+|v|^2)-2\operatorname{Re}\bar u v\}.
\]

内点的 Dirichlet 行列式为 \(\sinh(R\lambda)/\sinh\lambda\)，\(\lambda=0\) 时为 \(R\)，与端值无关。由此高斯积分与极小化具有相同的墙二次型。令 \(\widetilde w(\kappa)=N_w^{-1/2}\sum_j e^{-ij\kappa}w_j\)，墙作用在保留模式上为 \(\tfrac12\sum_\kappa K_R|\widetilde w|^2\)，其中

\[
 \boxed{\quad K_R(\omega,\kappa,q)=
 \frac{2\sinh\lambda\,[\cosh(R\lambda)-\cos\kappa]}{\sinh(R\lambda)} .\quad}
 \tag{3}
\]

检查 \(R=1\) 给出 \(\mu^2+\hat\kappa^2\)，\(\mu=0\) 给出 \(\hat\kappa^2/R\)。当 \(R\mu,|\kappa|\to0\) 时，\(K_R=(R\mu^2+\kappa^2/R)(1+o(1))\)。恢复格距 \(a\)，有 \(\omega=ap_0,\ q=ap_\parallel,\ \kappa=aRp_x\)，于是 \(K_R/R\sim a^2(p_0^2+|p_\parallel|^2+p_x^2)\)。例如 \(R=2,\ \omega=\pi/3,\ q=0,\ L_x=8\) 时，Schur 补是四阶圆周矩阵，对角元 \(7/3\)，两个近邻元 \(-1/3\)，相对元为零。特征值是 \((7-2\cos\kappa)/3\)。

酉 Fourier 变换还给出 \(\widetilde w=R^{-1/2}\sum_{\ell=0}^{R-1}\widetilde A(k_\ell)\)，其中 \(k_\ell=(\kappa+2\pi\ell)/R\)。在可逆扇区有

\[
 K_R^{-1}=\frac1R\sum_{\ell=0}^{R-1}
   \frac1{\hat\omega^2+Q^2+\hat k_\ell^2}.
 \tag{4}
\]

在 \((\omega,\kappa,q)=0\) 的非紧高斯模型里，细格常数 \(A\) 是平坦方向。若先令细格常数模式为零，粗格统一和仍含 \(\ell>0\) 的细格模式，其酉归一化方差为
\(\frac1R\sum_{\ell=1}^{R-1}(4\sin^2(\pi\ell/R))^{-1}=(R^2-1)/(12R)\)。若先把式 (3) 的粗格常数固定为零，该方差就是零。以下切向场强自动消去有关的常数，毋须从两种约束选择物理定义。紧群非线性平坦联络没有在此被积分掉。

## 三　切向曲率和真空两点函数

令 \(B_x^a=B_{yz}^a\)。它是线性理论的曲率，模平方消去中点 Fourier 相位，从规范传播子取出的分子为 \(Q^2\)。例如 \(q_y=0,\ q_z\ne0\) 时 \(B_x^a=-\Delta_z A_y^a\)。墙内常数 \(q=0\) 给出 \(B_x^a=0\)，因此选择非零切向动量。由式 (4)，无限时间圆柱上的单颜色单模协方差为

\[
 G_B(n;\kappa,q)=\frac{Q^2}{R}\sum_{\ell=0}^{R-1}
          \frac{e^{-|n|\epsilon_\ell}}{2\sinh\epsilon_\ell},\qquad
 \epsilon_\ell=2\operatorname{arsinh}
         \bigl(\sqrt{Q^2+\hat k_\ell^2}/2\bigr).
 \tag{5}
\]

式 (5) 取 \(q\ne0\)，在 \(q=0\) 直接令 \(G_B=0\)。这是空间基本面，所以没有时间差分接触项。在长度 \(N_t\) 的时间圆周上，把分子 \(e^{-|n|\epsilon}\) 换为
\((e^{-n\epsilon}+e^{-(N_t-n)\epsilon})/(1-e^{-N_t\epsilon})\)，\(0\le n\le N_t\)。

为取得完整 \(SU(2)\) 规范不变的插入，取确切定义的 \(O_x=8(1-P_x)/g_0^2\)。其最低次项是 \(\sum_{a=1}^{d_A}(B_x^a)^2\)，\(d_A=3\)。单颜色曲率只在前述线性规范变换下不变。将最低次项中心化后对一族墙求和，归一化为

\[
 S_x=\frac{1}{\sqrt{V/R}}\sum_{r:\ r_x=o_x\bmod R}
       \sum_a\bigl((B_x^a(r))^2-\langle(B_x^a(r))^2\rangle\bigr).
\]

Wick 定理与离散 Parseval 恒等式给出

\[
 C_{R,x}(n)=\langle S_x(n)S_x(0)\rangle
       =\frac{2d_A}{V/R}\sum_{\kappa,q}G_B(n;\kappa,q)^2 .
 \tag{6}
\]

每对 \((\ell,\ell')\) 以非负权贡献能量 \(\epsilon_\ell+\epsilon_{\ell'}\)。有限空间圆周上，令 \(Q_{\min}>0\) 是最小非零切向格动量的 \(\hat q\) 长度，假设至少一个切向边长大于一。在 \(\kappa=0,\ell=\ell'=0\) 处达到式 (6) 的精确最低能量 \(4\operatorname{arsinh}(Q_{\min}/2)\)。当切向边长趋于无穷，这个值趋于零。即使同时保留其余两个法向的墙，精确边际也保持这个单法向观测量的全部关联。

## 四　长时间渐近与归一化常数

先取无限空间，时间取无限直线。令 \(n\to\infty,\ n/R\to\infty\)，包括固定 \(R\)。对三向立方组合取 \(S_{\mathrm{cub}}=(S_x+S_y+S_z)/\sqrt3\)，其对应于第一节用 \(8(1-P_i)/g_0^2\) 定义的 \(W_o\) 的中心化二次项乘 \(\sqrt{3V/R}\)。有

\[
 \boxed{\quad C_{R,x}(n)\sim\frac{d_A}{10\pi^2R\,n^5},\qquad
 C_{R,\mathrm{cub}}(n)\sim\frac{d_A}{8\pi^2R\,n^5}.\quad}
 \tag{7}
\]

单法向中，式 (6) 的求和均值成为 \(\int d\kappa\,d^2q/(2\pi)^3\)。低能端令 \(p_x=\kappa/R\)，\(\mathbf p=(p_x,q)\)。式 (5) 的主别名趋于 \(|q|^2e^{-n|\mathbf p|}/(2R|\mathbf p|)\)，Jacobian 给出 \(R\)。于是首项来自

\[
 \frac{d_A}{2R(2\pi)^3}
 \int_{\mathbb R^3}\frac{|q|^4}{|\mathbf p|^2}e^{-2n|\mathbf p|}\,d^3\mathbf p .
\]

角积分 \(\int\sin^4\theta\,d\Omega=32\pi/15\)，径积分 \(\int_0^\infty s^4e^{-2ns}ds=3/(4n^5)\)。对于不同法向 \(i\ne j\)，墙掩膜只共享零**总**动量。Wick 收缩中的两个曲率仍携带一对相反的细格动量。不同分量传播子的分子含中点相位和 \(-\hat p_i\hat p_j\)，取模平方后相位消失。在同一归一化下，交叉项与上述积分仅区别于分子替换为 \(p_i^2p_j^2\)，角积分是 \(4\pi/15\)，故每个交叉项的首项是 \(d_A/(80\pi^2Rn^5)\)。在 \(S_{\mathrm{cub}}\) 的协方差中合并三项对角和六项交叉，得到式 (7) 的第二个常数。

为核查 \(R\) 可随 \(n\) 增长，令 \(u=n\kappa/R,\ v=nq,\ r=n/R\ge1\)，并把 \(\kappa\) 取在 \([-\pi,\pi]\)。取细格动量的圆周最短代表，离散色散在布里渊区内与 \(|k|+|q|\) 双边可比。若 \(d_\ell=\min(\ell,R-\ell)\)，则 \(n\epsilon_\ell\ge c(|u|+|v|+r d_\ell)\)，其中常数可取为与 \(n,R\) 无关的正数。这由 \(|\kappa+2\pi\ell|_{2\pi R}\ge c'(|\kappa|+d_\ell)\) 得到。且 \(Q^2/\sinh\epsilon_\ell\le C |q|\)。故缩放核 \(RnG_B\) 由 \(C|v|e^{-c(|u|+|v|)}\sum_\ell e^{-cr d_\ell}\) 控制，平方可积。逐点仅 \(\ell=0\) 存活，支配收敛给出上述常数。交叉项直接在整个细格布里渊区作同样缩放。等时有限空间若先取 \(n\to\infty\)，则应使用第三节的有限体积阈值。真实格距为 \(a\) 时，若在固定正时间 \(t=an\) 与 \(aR\to0\) 的条件下使用同一尺度比较，则 \(n/R\to\infty\)。

## 五　可观测的非微扰输入

完整 Wilson 构型上，取第一节的同偏移 \(W_o\)、完整 \(F\) 和 \(3(R-1)\) 个有指定总动量的切向基本面迹。可同时对照逐构型的式 (1)，再在真空关联中对照式 (2)。若用 \(D_A(n,h)=C_A(n)-C_A(n+h)\)，真空谱权多出 \(1-e^{-hE}\)，正性和分解均保留，\(E=0\) 的分量消失。对式 (7) 的高斯控制模型，可直接从正积分乘上这个权后取相同缩放，得到固定整数 \(h>0\) 时 \(D/C\sim 5h/n\)。目标连续理论需要在长物理时间、增长空间与具有非零极限的归一化下，为完整 Wilson 墙边际取得正能谱的统一下端。精确消去内点可改变墙的作用而保留其长波，式 (7) 给出这一困难的定量标尺。单个有限时距的正差分或有效质量不能替代这项输入。实际使用多层或子格时间边界的算法可参照原论文，格点基本面测量也可和公开实现对照。[Lüscher–Weisz 的子格局域分解](https://arxiv.org/abs/hep-lat/0108014) · [Bonati 的格点 Yang–Mills 实现](https://github.com/claudio-bonati/yang-mills)

配套脚本 [wall_maxwell.py](wall_maxwell.py) 用有限矩阵、离散时间变换及任意实场的掩膜恒等式逐项核对式 (1)、(3)–(5)，最后以确定性数值积分核对式 (7)。在研究目录执行下列命令。

    python3 scalar/wall_maxwell.py

在 \(R=4,\ n=128\) 时，数值的 \(Rn^5(C_{R,x},C_{R,\mathrm{cub}})\) 为 \((0.03039867,0.03799834)\)，理论极限为 \((0.03039636,0.03799544)\)。此处的数值来自高斯核的确定性积分。
