# 短时正测度把最高两阶分解到各个能量

2026-12-31。用 [V1、V10–12](Vary.md) 的记号。增补的唯一前件是对每个 \(\tau>0\)，同一有限根表 \(J_\tau\) 都由联合正有限测度 \(\nu_\tau\) 实现。\(0<\tau<1\) 时不假设实频率读数非负。以下均为极限表内的命题，不交换物理层与短时极限。

## 1　多项式的最高两阶

把 \(U=u^2\) 当作一个变量。\(\mathcal P\) 在 \(u\) 偶，系数实，这也可由全部 \(\tau\ge1\) 的迹相等、时间整延拓及 Newton 恒等式得到。令 \(\Pi_s\) 为 \(J\) 的谱投影，\(n_s=\operatorname{rank}\Pi_s\)，\(\Gamma_{st}=\Pi_s\Gamma\Pi_t\) 按对应的块理解。用 V10 的首一多项式 \(D_s\) 定义
\[
 \begin{split}
 Q_\epsilon(z;U,W)&=\epsilon^r\mathcal P(z/\epsilon;u/\sqrt\epsilon,W/\epsilon),\\
 B_{s,\epsilon}(z;U)&=\epsilon^{n_s}D_s(z/\epsilon;u/\sqrt\epsilon),\\
 B_\epsilon(z;U,W)&=\prod_s B_{s,\epsilon}(z-sW;U).
 \end{split}                                                     \tag{C1}
\]
三式均为多项式。第一、三式在 \(z,U,W,\epsilon\) 总齐次 \(r\) 次。记
\(B_{s,0}(z;U)=\prod_{j=1}^{n_s}(z+a_{sj}U)\)，故 \(-a_{sj}\) 是 V11 的二次系数。则
\[
 \boxed{\quad Q_\epsilon=B_\epsilon+O_{\rm poly}(\epsilon^2),\qquad
    \mathcal H(z;U,W)=Q_0=\prod_{s,j}(z-sW+a_{sj}U).\quad}       \tag{C2}
\]
这里 \(O_{\rm poly}(\epsilon^2)\) 指在多项式环里被 \(\epsilon^2\) 整除。等价地，
\(\mathcal P(z;u,w)-\prod_s D_s(z-sw;u)\) 在 \((z,u^2,w)\) 的总次数至多 \(r-2\)。这比只分离 [J3](Joint.md) 的实部零根多确定了全部二次根的热斜率及下一阶系数。

**证明。** V11 的取原子计算在每个正时长成立。固定实 \(u\)，沿 \(w=ix\) 有 \(n_s\) 个根为 \(isx+c_{s,j}(u)+o(1)\)，对 \(e^{-i\tau sx}J_\tau(u,ix)\) 作 Cesàro 平均即可，复 \(u\) 用延拓。于是去掉各 \(V=\tau s\) 上的测度后，剩余正测度 \(\omega_\tau\) 的质量为
\[
 \|\omega_\tau\|=\operatorname{Tr}e^{-\tau\Gamma}
        -\sum_s\operatorname{Tr}e^{-\tau\Gamma_{ss}}
       =\tau^2\sum_{s<t}\|\Gamma_{st}\|_{\rm HS}^2+O(\tau^3).     \tag{C3}
\]
常数和一次项都相消。若各非对角块为零，余量在全部时长恒为零。

对任一首一多项式 \(F\)，记 \(\mathfrak T_b F=\sum_{F(\lambda)=0}e^{b\lambda}\)，按重数计。这是 \(b\) 及多项式系数的整函数，可用伴随矩阵指数的迹。固定实 \(u\)、纯虚 \(W\)、任意 \(b>0\)，用时长 \(\tau=b\epsilon\) 得
\[
 (\mathfrak T_b Q_\epsilon-\mathfrak T_b B_\epsilon)(U,W)
   =\int e^{iuR/\sqrt\epsilon+WV/\epsilon}\,d\omega_{b\epsilon}
   =O_b(\epsilon^2).
\]
比较 \(\epsilon^0,\epsilon^1\) 系数，所得两条关于 \(b\) 的整函数恒等式可在零取前 \(r\) 阶导，故前 \(r\) 个根幂和模 \(\epsilon^2\) 相同。Newton 恒等式给 C2，最后按 \(U,W\) 多项式恒等延拓。若 \([\Gamma,J]=0\)，同理得到 **整个** \(Q_\epsilon=B_\epsilon\)。这里没有对碰撞根逐个选支。

## 2　两种短时缩放

设 \(k_s=\#\{j:a_{sj}=0\}\)。由 V1 的复频率上界，逐个非零 \(a=a_{sj}\) 有
\[
                   \Re a>0,\qquad |a|^2\le C\Re a.
                                                                  \tag{C4}
\]
确实 V11 沿复射线给 \(\Re[-a(x+iy)^2]\le Cy^2\)，取二次型判别式。取右半平面的平方根，令
\[
 g_s(x)=\sum_{a_{sj}\ne0}
       \frac{\exp(-x^2/(4a_{sj}))}{\sqrt{4\pi a_{sj}}}.
\]
在有限正测度的弱收敛意义下有
\[
  (R/\sqrt\tau,V/\tau)_*\nu_\tau
   \longrightarrow\sum_s\big[k_s\delta_0(dx)+g_s(x)\,dx\big]\delta_s(dy),
       \qquad g_s(x)\ge0\quad(x\in\mathbb R).                    \tag{C5}
\]
用 C2 取 \(b=1\)，联合特征函数局部一致收敛到 \(\sum_{s,j}e^{sW-a_{sj}u^2}\)。总质量趋 \(r\)，在原点连续，故由特征函数连续性定理得到弱收敛。复高斯反演从正实 \(a\) 延至右半平面；连续密度的非负性来自每个能量上极限测度的正性。相同证明或直接用 V11，逐条原子能量线也收敛到对应的那一项。伴随矩阵公式给变换在复紧集上的局部一致收敛，故每个固定阶混合矩也收敛。

再用 [V2、V7、V9](Vary.md) 的点集 \(P\) 和重数 \(m_p\)。有
\[
 (R/\tau,V/\tau)_*\nu_\tau
    \xrightarrow{\rm vague}\sum_{p=(v,s)\in P}m_p\delta_{(v,s)},
 \qquad \sum_{p:s_p=s}m_p=k_s.                                  \tag{C6}
\]
第二式即 V12。第一式可直接在任意 \(u\ne0\) 和实 \(t\) 取 \(J_\tau(u/\tau,it/\tau)\)，沿 \(b=t/u\) 的固定投影使用 V2。二次非零项指数衰减，其余趋 \(\sum_p m_pe^{i(v_pu+s_pt)}\)。总质量一致有界，用 Schwartz 测试函数反演，\(u=0\) 的例外集为零测集，故得依紧支撑连续函数的收敛。每个点质量 \(A_p(\tau)=m_p+O(\tau)\)，因为 V9 和无碰撞方向的取原子论证仍适用，故未列出的份数全在此尺度逃离紧集。若全部 \(a_{sj}=0\)，C6 为弱收敛，且 V5、V7 给 \(\operatorname{supp}\nu_\tau\subset\tau\operatorname{conv}P\)。

## 3　复扩散的必要条件及边界

若 \(h_{2,s}>0\)，则在该能量上必有一个实数 \(A_s>0\) 属于 \(\{a_{sj}\}\)，并有
\[
               |a_{sj}|^2\le A_s\Re a_{sj},\qquad A_s\le C.      \tag{C7}
\]
可取 \(A_s\) 为最大的实扩散系数。特别地，若非零二次根只有一份或两份，它们必全实。

证明时固定 \(s\)，把不同的非零 \(a\) 的重数记作 \(m_a\)，令 \(\rho=\min_a\Re(1/a)\)。以 \(y=x^2/4\) 写
\[
  \sqrt{4\pi}e^{\rho y}g_s(2\sqrt y)=
   \sum_{\Re(1/a)=\rho}m_a a^{-1/2}e^{-i\Im(1/a)y}+o(1)
      =T(y)+o(1).
\]
有限个相位有趋于无穷的共同回归时刻。例如在相位环面上对正整数时刻取收敛子列，再取彼此相距趋于无穷的两项之差。故 \(T\) 在整条实轴非负。它不恒零，因为频率不同。其常数系数必正，否则由 \(0\le T^2\le\|T\|_\infty T\) 取长区间平均，与平方平均为各系数模方和矛盾。因此 \(A_s=1/\rho\) 出现，给 C7。对达到等号的非实 \(a\)，同样对 \(T\) 乘单相位后取平均，得
\[
              m_{A_s}\ge m_a\sqrt{A_s/|a|}>m_a.
\]
实根的存在只保证最宽的尾部有一个实高斯项，未要求其余各项单独给正测度。

若 \(s\) 是最大或最小热斜率，且 \(n_s\le3\)，则所有 \(a_{sj}\) 为实数。还须排除的唯一情形是 \(A_s,a,\overline a\) 各一份，其中 \(a\) 非实，\(\Re a<A_s\) 由 C7。端点的 V11 读数在每个固定 \(\tau\ge1\) 和实频率上非负，由 V1 对实热偏置取无穷远得到。三个二次系数互异，故隐函数定理在 \(1/u^2=0\) 给对应根 \(-a u^2+c+O(u^{-2})\)，另两根同理。选 \(u\to\infty\) 使 \(\tau\Im(-a u^2+c)\) 为奇数倍 \(\pi\)，共轭对之和为负并压倒实根，矛盾。

**一个四份例子。** 取同一斜率 \(s<0\)，四根为
\[
 sw-3u^2,\qquad sw-\tfrac{19}{20}u^2,\qquad
 sw-1-(1\pm i/2)u^2 .                                           \tag{C8}
\]
此时 \(J=sI\)，\(\Gamma=\operatorname{diag}(0,0,1,1)\)，V1 的常数可取 \(C=3\)。对实 \(u,w\)、\(\tau\ge1\)，第二项压过共轭对，因为 \(2e^{-\tau}<1\)。每个 \(\tau>0\) 的逆变换均为正测度。确实置 \(a=1+i/2\)，\(y=R^2/(4\tau)\)。去掉正公因子后，共轭对为
\[
 2e^{-\tau}|a|^{-1/2}e^{-4y/5}
             \cos\big(2y/5-\tfrac12\arctan(1/2)\big).
\]
在 \(0\le y\le3\) 余弦为正。\(y\ge3\) 时，该对的绝对值除以第一项至多
\(2\sqrt3\exp(-7y/15)<1\)。然而 C5 极限的实频率读数在 \(u^2=2\pi,W=0\) 为
\(e^{-2\pi}(e^{-4\pi}+e^{\pi/10}-2)<0\)。这同时说明短时联合正测度不能推出短时实频率点值非负。

若要在内部斜率用三份实现复系数，可留 \(sw-3u^2\) 与 \(sw-(1\pm i/2)u^2\)，再加两根 \((s\pm1)w-19u^2/20\)，取 \(s<-1\)。同一个密度估计仍成立，两个外侧能量的实频率之和由 \(\cosh(\tau w)\ge1\) 压住共轭对。此例 \(\Gamma=0\)，在全部正时长有实频率非负性。

## 4　零二次系数与速度

令
\[
       \kappa_s=\sup_{q\in\mathbb R}\{sq-\ell_1(q)\}.
\]
则 \(0\le\kappa_s\le\lambda_{\min}(\Gamma_{ss})\)，前者取 \(q=0\)，后者把最大 Rayleigh 商限在 \(E_s\)。端点 \(s\) 有等号 \(\kappa_s=\lambda_{\min}(\Gamma_{ss})\)，沿相应的 \(q\to\pm\infty\) 用其余能量块的逆为 \(O(1/|q|)\) 即得。把 V11 的取根过程改在 \(W=q+ix\) 上，再对 \(q\) 取下确界，便有
\[
    \Re c_{s,j}(u)\le-\kappa_s+C|\Im u|^2.
\]
沿该能量用 V2，在 \(u=x+iy\) 令 \(x\to\infty\)，若根为 \(ivu+c+o(1)\)，取 \(y=-v/(2C)\) 得
\[
                \Re c\le-\kappa_s-v^2/(4C).
\]
若该能量 \(h_{2,s}=0\)，各根的和是实偶多项式且二次系数为零，故恒为 \(-\operatorname{Tr}\Gamma_{ss}\)。取实部并相加得到
\[
     \sum_{p:s_p=s}m_p v_p^2
          \le 4C\big(\operatorname{Tr}\Gamma_{ss}-n_s\kappa_s\big). \tag{C9}
\]
所以在这个能量上，若 \(\Gamma_{ss}=\kappa_s I\)，全部速度必零，V5、V11 使原子能量线的动量恒为零。即使 \(h_{2,s}>0\)，这个标量条件也迫使该能量的根全部为 \(-\kappa_s-a_{sj}u^2\)。证明是各移位根 \(c_{s,j}(u)+\kappa_s\) 在零消失，实部上界为 \(C|u|^2\)。若某支首个非零 Puiseux 幂小于二，沿有限绕行必有方向使其实部违反上界。因此第 \(l\) 个初等对称式在零至少消失 \(2l\) 阶，再用 V10 的次数上界即得。

**全零仍允许。** 单根 \(sw\) 已满足全部条件。非零速度也无需非零二次系数。[Vary §7](Vary.md) 的静止根加两态切换模型，其切换展开在每个 \(\tau>0\) 均给正测度，含 \(\pm\tau v\) 两点和二者之间的连续质量。另取 \(sw,\ sw-\alpha\pm ivu\) 且 \(\alpha\ge\log2\)，则全为点质量。此例可取 \(C=v^2/(4\alpha)\)，有 \(\kappa_s=0\)，C9 取等。没有从短时正性推出 \(h_2>0\)，也没有从 \(h_2=0\) 推出无速度。全部二次系数为零时，点以外质量的首项另见 [Segments](Segments.md)。

## 5　去掉原子能量线的首项

设 \(K=[\epsilon^2]\, (Q_\epsilon-B_\epsilon)\)，为 \(z,U,W\) 的齐次 \(r-2\) 次式，\(r=1\) 时取零。则
\[
 \tau^{-2}(R/\sqrt\tau,V/\tau)_*\omega_\tau\ \Longrightarrow\ \Omega,
 \qquad
 \int e^{iux+Wy}\,d\Omega=
 -\frac{1}{2\pi i}\oint e^z
          \frac{K(z;u^2,W)}{\mathcal H(z;u^2,W)}\,dz .           \tag{C10}
\]
圈围住全部根。确实根和是 \(e^z\partial_z\log Q_\tau\) 的围道积分，减去 \(B_\tau\) 项后用 C2，再对 \(z\) 分部积分。局部可用统一大圈，故极限变换连续，C3 给总质量，正测度连续性定理给结论。令 \(u=0\)，在 \(J\) 的特征基底中展开
\(\det(z-WJ+\epsilon\Gamma)\) 至二阶，减去各对角块的行列式之积得
\[
 \frac{K(z;0,W)}{\mathcal H(z;0,W)}
      =-\sum_{s<t}\frac{\|\Gamma_{st}\|_{\rm HS}^2}
                       {(z-sW)(z-tW)}.
\]
所以 \(\Omega\) 的能量边缘为
\[
      \sum_{s<t}\|\Gamma_{st}\|_{\rm HS}^2
              \frac{\mathbf1_{s<y<t}}{t-s}\,dy .                 \tag{C11}
\]
其变换在实 \(u\)、纯虚 \(W\) 上的模不超过 C3 的二次系数，可检验候选 \(K\)。若全部 \(a_{sj}=0\)，C10 右边在 \(u\) 中为有界多项式，故为常数，\(\Omega\) 在 \(x=0\) 上。

例如只有两个不同斜率且各一份时，\(K\) 为常数，C2、C10 已定出整个多项式
\[
 \mathcal P=(z-sw+\Gamma_{ss}+a_su^2)(z-tw+\Gamma_{tt}+a_tu^2)
                           -|\Gamma_{st}|^2 ,\qquad a_s,a_t\ge0.
\]
在 C11 的均匀区间内给定 \(y=(1-b)s+bt\)，C10 给方差 \(2((1-b)a_s+ba_t)\) 的中心高斯，允许退化。若 \(\Gamma_{st}=0\)，该区间无质量。

以上例子只检验有限根表的逻辑边界，未构造 Wilson 历史，未证明物理扩散严格正或质量隙。
