# 同一张换形表的有限波平均

这里把 [IR53、71](../physical-inner167/README.md) 的一整段实热时估计用于同一初值。可选用 [EX12–19](FLOW.md) 的局部流乘子。结论改变辅助谱乘子，保持原标量、原律、精确性、点规和平移对称。没有把乘子解释成保持正函数的 Markov 核。

## 1　指数界从实热时传给短波

记 \(B_*=\beta^{3/2}\)，\(t_0=100\beta\)，\(H=H_1\)，\(u_0=\mathcal D F\) 为 IR52 后的梯度，\(\mathsf P\) 为 IR53 的逐场坏根投影。取
\[
                  Jv=(\mathsf P v,\ \beta^{-1/2}\mathsf P\nabla v).
\]
按 IR71 将初始阈值减半。存在常数 \(c_0,c>0\)，对任意固定整数 \(k\ge0\)，
\[
 \boxed{\quad
 \sup_{|\sigma|\le c_0\sqrt{B_*}}
   \|J(\beta H)^k e^{-t_0H}\cos(\sigma\sqrt H)u_0\|
          \le C_k e^{-c\sqrt\beta}.
 \quad} \tag{EX20}
\]
这里的上确界在 Hilbert 范数外。证明只用 IR53、71 的 \(k=0\) 情形。先令 \(G(z)=Je^{-zH}u_0\)。\(\Re z\ge\beta\) 时由
\(\|\nabla v\|^2\le\beta(\mathfrak h(v)+24\|v\|^2)\)
和谱定理，\(G\) 解析且范数至多常数 \(C\)。实轴上
\[
 \|G(t)\|\le C e^{-c B_*/t},\qquad t\ge\beta .
\]
\(t>B_*\) 的部分只需增大 \(C\)。代 \(\xi=x+iy,\ z=\beta+\beta/\xi\)，先取上半的右四分之一单位圆盘。对每一单位对偶方向考察 \(G(z)/C\)，在实直径有 \(e^{-c'\sqrt\beta\,x}\) 上界。调和多项式
\[
 P(\xi)=\Re(\xi-\xi^3+2i\xi^2)
       =x(1-x^2+3y^2-4y)
\]
在正实轴 \(\le x\)，虚轴为零，圆弧上等于 \(4xy(y-1)\le0\)。把标量解析函数乘以 \(\exp(c'\sqrt\beta(\xi-\xi^3+2i\xi^2))\) 用最大模原理，原点可先割去小圆再取限。对下半盘作反射后，\(|\xi|\le1/10\) 时两边都给 \(P\ge x/2\)。于是 \(|z-t_0|\le 2\beta\) 上有
\[
                \|G(z)\|\le C e^{-c''\sqrt\beta}.
 \tag{EX21}
\]
同一圆内半径减半后，\(\beta^k(-\partial_z)^k G(z)=:G_k(z)\) 和 \(\beta\partial_z G_k(z)\) 由 Cauchy 满足同阶上端。

令 \(V_k(\sigma)=J(\beta H)^k e^{-t_0H}\cos(\sigma\sqrt H)u_0\)。对 \(\Re p>0\) 的高斯积分给
\[
 \int_0^\infty e^{-p y}y^{-1/2}
 [V_k(\sqrt y)-V_k(0)]\,dy
       =\sqrt{\pi}\,p^{-1/2}
            [G_k(t_0+1/(4p))-G_k(t_0)] .
 \tag{EX22}
\]
可先在单根上置 \(y=r^2\) 算普通余弦变换，再按谱定理积分。\(J\) 先配上 \(e^{-t_0H/2}\) 后有界。在 \(\Re p=1/\beta\) 上由 EX21，右端至多
\(C_k e^{-c''\sqrt\beta}/(\beta |p|^{3/2})\)，积分至多 \(C_k\beta^{-1/2} e^{-c''\sqrt\beta}\)。先减 \(V_k(0)\) 让反变换绝对可积。对 \(y>0\) 用这一条直线的 Fourier 反演，得
\[
 \|V_k(\sqrt y)-V_k(0)\|\le C_k\sqrt{y/\beta}\,
                           e^{y/\beta-c''\sqrt\beta}.
\]
取 \(c_0^2<c''/2\)，即证 EX20。无需假设格子方向有严格的有限传播速度，也无需把含符号的多个波包当独立样本。

## 2　取 \(T=c_T\beta^{3/2}\) 的精确梯度

固定 \(0<c_T\le c_0^2\)，令 \(T=c_TB_*\)。令 \(\psi\) 是 \([-1/4,1/4]\) 上偶的非负光滑概率密度，支撑紧含于内区。对整数 \(N\ge1\) 定义
\[
 R_N(v)=\widehat\psi(v)^2\,
          {\rm sinc}(v/(4N))^{2N},\qquad
 m_T(\lambda)= e^{-t_0\lambda} R_N(\sqrt{T\lambda}),\qquad
 b_T=m_T(H_1)u_0=\mathcal D m_T(H_0)F .
 \tag{EX23}
\]
\({\rm sinc}(v)=\sin(v)/v\)，零点取一。\(R_N\) 是两份 \(\psi\) 及 \(2N\) 份 \([-1/(4N),1/(4N)]\) 均匀密度卷积的 Fourier 变换，支撑区间指卷积前的实变量，总区间在 \([-1,1]\)。等价地 \(R_N(v)=E\cos(vY)\)，\(|Y|\le1\)。逐根有
\[
 \begin{aligned}
 0\le m_T\le1,\quad 1-m_T(\lambda)&\le (t_0+T/2)\lambda,\\
 \sup_{\lambda\ge0}(1+T\lambda)^k m_T(\lambda)&\le C_k,\\
 \|(T H_1)^k b_T\|&\le C_k,\qquad
 \|J (T H_1)^k b_T\|\le C_k e^{-c_1\sqrt\beta}.
 \end{aligned}\tag{EX24}
\]
第二行对固定的 \(\psi\) 分部任意次，常数与 \(N\) 无关。末行用 EX20，吸收有限幂 \((T/\beta)^k\)。这里全部 \(H_1^k\) 范数都按 \(T^{-k}\) 计，乘子的二阶矩在 \(T\) 量级。\(t_0\) 是额外小预热。上端坏根指数在这个尺度仍是 \(e^{-c_1\sqrt\beta}\)，无需逐幂缩小 \(c_T\)。

### 2.1　保留 IR79 的长窗

沿 IR77 令 \(H_{\rm lab}\) 为 \(X-O(1)\) 个归一列的等距映射，\(D_{\rm in}=\mathcal D H_{\rm lab}\)，\(D=m_T(H_1)D_{\rm in}\)。取 \(0<\theta\le1\)，\(v_*=\sqrt{T\theta/\beta}\ge8\)，\(N=\lfloor v_*/4\rfloor\)。当 \(\beta\lambda>\theta\) 时，\(\sqrt{T\lambda}/(4N)\ge1\)，因 \(\sup_{v\ge1}|{\rm sinc}(v)|<1\)，EX23 在这一带另有 \(e^{-c v_*}\) 上端。精确地，
\[
 L^2\|D_{\rm in}\|_{\rm HS}^2\le C,\quad
 L^2\|JD\|_{\rm HS}^2\le C e^{-c\sqrt\beta},\quad
 L^2\|\mathbf1_{\beta H_1>\theta}\beta H_1D\|_{\rm HS}^2
                 \le C e^{-c v_*}. \tag{EX25}
\]
第一、二项用 IR77 的初始归一和 EX24，第三项用 \(\sup_{\lambda\ge0}\beta\lambda e^{-t_0\lambda}\le1\)。

对任意 \(s\ge0\)，逐根有
\[
 1-e^{-s\lambda}\le 1-m_T(\lambda)^2+s\lambda m_T(\lambda)^2
             \le C T\lambda+s\lambda m_T(\lambda)^2 .
\]
这正是 [SU31–33](../physical-screen165/README.md) 的替换条件。删去 \(D^*D<\eta'/Z_*\) 的低根空间后，其余维数除 \(X\) 至少 \(\tfrac45P_s-C(X^{-1}+T/L^2+s\eta'/Z_*)\)。像 IR78 再删去
\(\beta D^*J^*JD+D^*(\beta H_1)^2\mathbf1_{\beta H_1>\theta}D\)
超过 \(\eta'\xi/Z_*\) 的方向，按 EX25 至多再损
\(C X(\beta e^{-c\sqrt\beta}+e^{-c v_*})/(\eta'\xi)\) 维。留下的 \(D\) 像内所有单位向量满足
\[
     \beta\|Jv\|^2\le\xi,\qquad \|\beta H_1v\|^2\le\theta^2+\xi.
 \tag{EX26}
\]
故对 \(A_\beta\to\infty,\ A_\beta=o(\beta^{1/4})\)，取 \(\eta'=e^{-2A_\beta},\ \xi=e^{-A_\beta}\)，\(v_*=C'A_\beta\) 即 \(\theta=(C'A_\beta)^2\beta/T=o(1)\)。固定 \(C'\) 足够大就保住 IR79 的同一失配时窗 \(0\le s\le Z_*e^{A_\beta}\) 和维数下端。原 IR79 对应单热时，此处沿用初值，采用 EX23 的谱乘子。未把条件失配率换成一个给定正数。

### 2.2　重新得到互斥的标签

\(g=\widehat g\) 为 [IR73](../physical-inner167/README.md) 的正号向量，逐场 \(|g|\le1\)。取 \(y=m_T(H_0)g\)，有 \(\|y-g\|^2\le C T/Z_*\)，但 \(y\) 未必正。用光滑径向映射 \(R(y)\) 对长度作一维截取，在 \([0,1]\) 为恒等，导数在 \([0,1]\)，长度在 \(1.03\) 以下。再逐列取固定光滑 \(\phi\)，\(3/4\) 以下为零，\(7/8\) 以上为一。由 \(2(3/4)^2>1.03^2\)，\(\tilde g_i=\phi(R(y)_i)\) 仍有互斥闭支撑。链式微分在列空间乘一个范数有界的矩阵，不改变空间根的选择。因此
\[
 \rho(\tilde g_A\ne1)\le C/X,\qquad
 \sum_i\|\mathcal D\tilde g_i\|^2\le C/Z_*,\qquad
 \sum_i\|\mathsf P\mathcal D\tilde g_i\|^2
                \le C e^{-c\sqrt\beta}/Z_* .
 \tag{EX27}
\]
第一式用原平顶错号率与 \(T=o(L^2)\)，其余用 EX24。此后处理没有给出 EX26 那样的 \(H_1\) 强残差或全部宽度 KL。二者分别在处理前的波平均、波平均前的 IR73 表上使用。

## 3　原热核端点的反查

在周长 \(8d\) 的圆上取 \(H=-\partial_x^2\)，其中 \(d=\beta^{3/4}\)。选固定非零 \(\varphi\in C_c^\infty((0,1))\)，\(u_0=d^{-1/2}\varphi'(x/d)\) 是精确梯度。用 \(P=\mathbf1_{[2d,3d]}\)。缩放 \(y=x/d\)，\(\sigma=t/d^2\)，对长八的圆热核作 Gaussian 像求和。两支撑相隔至少一，故 \(0<\sigma\le1\) 上
\[
 \|P e^{-tH}u_0\|+d\|P\partial_xe^{-tH}u_0\|
           \le C e^{-c/\sigma}.
\]
第二项也可把导数移到 \(\varphi'\)。但是固定 \(t=c'd^2\)，第一项为与 \(\beta\) 无关的正数，因为正时的 Fourier 级数实解析且非零。这说明只用 IR53 型实轴指数输入不能把**同一热核**推进到 \(c'\beta^{3/2}\) 并要求 \(o(1)\)。例子只反查抽象传播推理，未给 Wilson 反例。


## 4　把二阶空间差与校正矩阵接回 EX23

沿 [TA2–14](../physical-tail167/README.md) 和 [TC1–8、18–21](../physical-tail167/CORRECTOR.md) 的记号，在本节将 \(b\) 取成 \((TH_1)^k b_T\)，\(k\) 固定，\(H_b=\nabla b,\ C_U=B+d_0d_0^*=A_U+\mathcal R\)，\(m_e\) 是根的任意固定有限邻域最大面弦。按 EX23 的平滑尺度 \(T=c_T\beta^{3/2}\) 可得
\[
\begin{split}
 \beta\big(\|m b\|^2+\|A_U b\|^2+\|\mathscr L b\|^2+\|D^2 b\|^2\big)
     +\|D H_b\|^2+\|\sqrt m H_b\|^2+\beta^{-1}\|\nabla H_b\|^2
                      &\le C_k,\\
 \beta\|C_U M_U b\|^2+\||\bar C|^{3/2}Z\|^2
                      &\le C_k\beta^{-1/2}.
\end{split}\tag{EX28}
\]
这里 \(M_U v=C_U^2 v-V(v)F\) 是 TC1 的**同一个**原局部校正，\(F=dS\)，\(Z=C_U H_b+V(b)-N(b)\) 是 TC5 的误差。下文 \(\bar C\) 是本节证明用的谱下界修正，不进入速度。为便于复核，逐项说明从单热时改为短波平均后所用的估计。

**第一步。** 取 \(l\asymp\beta^{1/4}\) 的充分小固定倍数，将格分成 TA4 的第零档盒，\(E_{32l}>\alpha\) 标坏。令 \(P\) 为坏盒并集和预留有限格步邻域的逐根投影。预先选定 \(\alpha\) 足够小，再在 EX20 取相应阈值、半径与常数。因此
\[
 \|Pb\|+\|P H_b\|\le C_k e^{-c\sqrt\beta},\quad
 \|b\|\le C_k,\quad \|H_1 b\|\le C_k/T .
\]
这些式子对任一事先指定的固定步扩张仍成立。对任意边表 \(\xi\)，含矩阵的任意多列，逐盒用 TA6 的 \(2,4,4\) 配对和 \(\|\mathcal R\|\) 的局部估计，有
\[
 \|\sqrt m\,\xi\|^2\le C\sqrt\alpha(\|D\xi\|^2+l^{-2}\|\xi\|^2)+2\|P\xi\|^2,\qquad
 C_U\succeq \tfrac12 A_U-C l^{-2}I-C P. \tag{EX29}
\]
第二式逐场成立，\(P\) 覆盖固定邻域即可。由 \(\delta b=0\)，用 \(H_1\) 的 Bochner 等式得
\(\|Db\|^2+\beta^{-1}\|H_b\|^2\le C_k/\sqrt\beta\)。

对好作用盒中 \(\tau_{z,l}^{\rm RD}\ge s_l\) 的读数例外，用 [RD9](../physical-rings166/DISTANCE.md) 于 \(\mathbf1_{[0,1]}(H_1)b\)，每根至多 \(O(l^4)\) 个中心偏移。带外有预热 \(e^{-100\beta H_1}\)，故例外上的 \(b\) 仍为指数小。其余盒用 RD10 得 \(\|m\|_{\ell^4}\le C/l\)。这按 TA7 给 \(\|m b\|^2\le C_k/\beta\)，没有第二档的 \(1/\beta\) 大价损失。之后 TA8–10 的矩形丛分部只用上面三项，给
\(\beta(\|A_U b\|^2+\|\mathscr L b\|^2)+\|D H_b\|^2\le C_k\)。TA11 的交换项 \(\|\sqrt m Db\|^2\) 直接用 EX29 及 \(\|PDb\|\le C_k e^{-c\sqrt\beta}\) 吸收，给二阶格差。EX29 作用于 \(H_b\) 也给 \(\|\sqrt m H_b\|^2\le C_k\)。最后 TA13–14 原样成立，因为 \(\|\nabla H_1 b\|\le C_k\sqrt\beta/T\) 来自 EX24 的 \(k+1,k+2\)。至此得 EX28 第一行。

**第二步。** 令 \(Y=M_U b\)。由 TC4–7 的局部微分、原力分部和第一行，\(\nabla Y=C_U Z+E,\ \|E\|\le C_k\beta^{-1/4},\ \|Y\|\le C_k/\sqrt\beta,\ \|Z\|\le C_k\)。现在由 EX29 直接取 \(\bar C=C_U+C'P\succeq-C'l^{-2}I\)。在 \(P\) 的任意预定固定格步扩张上，\(Z\) 的平方根范数指数小，因为 \(C_U H_b\) 只扩固定步，\(V,N\) 都是局部有界线性式。逐个固定整数 \(j\) 用矩阵幂差的望远镜和有限带宽得
\[
 \|(C_U^j-\bar C^j)Z\|\le C_{k,j} e^{-c\sqrt\beta},\qquad
 \langle Z,C_U^3 Z\rangle\ge\||\bar C|^{3/2}Z\|^2-C_k\beta^{-3/2}.
 \tag{EX30}
\]
只在配对中的固定多项式里替换。这里负谱的三次损失从 TC20 的 \(O(\beta^{-3/5})\) 降至 \(O(\beta^{-3/2})\)。没有对坏盒边界求配置导数。

取 \(y_1=\sqrt\beta\|C_U Y\|\)。TC8 的试场换为 \(C_U^2 Y\)，仍点规等变，故与 \(N(b)\) 的配对同样按 Gauss 计。TC18 末段的分部给
\[
 y_1^2+\langle Z,C_U^3 Z\rangle
 =-\langle C_U^2 Z,E\rangle-\langle Z,(\nabla C_U^2)Y\rangle
                    +O_k(\beta^{-1/4}y_1).
\]
第二项大小至多 \(C_k\beta^{-1/2}\)。由 \(\bar C\) 上下有界及 EX30，\(\|C_U^2Z\|\le C\||\bar C|^{3/2}Z\|+C_k e^{-c\sqrt\beta}\)。用 Young 即得 EX28 第二行，最终阶数仍受 \(\|E\|\) 等项限制。

EX27 的列空间微分与逐场 \(C_U M_U\) 交换，因此
\[
       \sum_i \| C_U M_U\mathcal D\tilde g_i\|^2
                   \le C\beta^{-3/2}/Z_* .
\]
从原切映射的速度矩阵 \(M_U^* C_U\) 另加独立 \(\beta^{-3/4}I\) 动量，按 TC16–21 的同一平衡、可逆、散度补偿和小步条件，若 \(P_{\rm same}\le X^{-\nu}\)，仍须
\( k't_{\rm run}^2\ge c_\nu\beta^{3/2}XL^2\log X\)。这里的 \(t_{\rm run}\) 与 EX12 的 \(\tau\)、EX23 的 \(T\) 分开。没有把必要长度反作混合时间上端。

