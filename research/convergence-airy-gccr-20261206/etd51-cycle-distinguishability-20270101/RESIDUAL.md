# R · 把二阶配对面元从交换费中分离

**PROVED-DRAFT / CONDITIONAL。** [ETD50 WP2–3](../etd50-collar-information-20270101/PROJECTED.md) 中 $\sum_e q D_{1e}D_{2e}$ 的逐场费用可达 n 阶。本稿将它在**归一交换费**中的影响压到一张普通圆的压力差。在所列方向压力条件下，能彻底去掉双副本耦合，只保留两层确定性时间耦合的改变。结论不需要已知质量隙、热迹界或正关联猜想。**未证明指定各向同性轨道满足所列压力条件，也未估掉确定性层改变本身。** 以下不对混合导的绝对值积分作此替换。

**优先看 R8–9。** 通过独立符号的条件信息，新上界将方向耦合平均下的纯度差压到零，改进了指定各向同性点上的加性损失。

## R1 · 结论及输入

普通 SU(2) Wilson 体系，时间周期 $2b$，三条空间周期及 b 与 n 同阶，单片顶点数 $V\asymp n^3$，$\beta\asymp\log n$。空间耦合为 $\beta$。允许时间面按三空间方向取 $u_j\beta$，$u\in[1/2,3/2]^3$，目标 $u=(1,1,1)$。两缝也按方向使用相同裸参数。取 $0<h\le L/n$，两缝向内偏移 $x_1,x_2\in[0,h]$。$D_*$ 为 WP3 的原内矩形费用 $D(x_1,x_2)$。缝号 $\alpha=1,2$，空间方向 j。记
$$
 z_{\alpha j}=\beta u_j x_\alpha,\qquad
 q_{\alpha j}=z_{\alpha j}^2/4,\qquad
 w_{\alpha j}=(z_{\alpha j}-q_{\alpha j})/\beta,\qquad
 \lambda_{\alpha j}=q_{\alpha j}/\beta^2 .
$$
对时间面记 $X_e=\beta(1-f_e)$，$f_e$ 为面元半实迹。角点**单份短圆**上的两层相距 b。在每层同方向把所有 $X_e$ 的指数系数增加 $v_{\alpha j}$，即时间耦合降到 $\beta(u_j-v_{\alpha j})$。配分以面权 $\exp[-t(1-f_e)]$ 计。记这张单圆的 $\log Z/V$ 为 $F(v)$，不除首根。置
$$
 \mu=\nabla F(w),\qquad v_*=w+\lambda\mu
$$
（逐坐标乘）。每个 $\mu_{\alpha j}$ 正是该方向一个面的平均 X，均为 $O(1)$，见 R3。记 $D_{\rm lin}$ 为按 $v_*$ 改两层、其余不动的交换费。即两条独立短圆对一条把该时序重复两次的长圆，取配分比的自然对数。**此处保留 $\lambda\mu$，不假定可免费删除。**

以下两种上界任选。

* **普通体压力。** $f(u)$ 为未改层的 $\log Z/(2bV)$，$\mathbf e_j$ 是第 j 个方向。令
$$
 \Gamma_h=\frac1{h^2}\sum_{j=1}^3
 \left[f(u+64h\mathbf e_j)+f(u-64h\mathbf e_j)-2f(u)\right],
 \qquad A=V h^3\Gamma_h .
$$
* **单圆改层压力。** $M$ 为 $\|v-w\|_\infty\le C_0 h^2\log n$ 内 $\|\nabla^2 F(v)\|_{\rm op}$ 的上界。令 $A=V h^4 M$。$C_0$ 取足够大的固定常数，按 R4 的截断定。一个充分条件为 $M=o(n)$。

两种情况下，令 $\eta=C(A+V\beta^4 h^4+n^{-4})$。存在固定 C，使充分大 n 时
$$
 \boxed{
 \tfrac14 D_{\rm lin}-\eta\le D_*\le D_{\rm lin}+\eta,\qquad
 |e^{-D_*}-e^{-D_{\rm lin}}|\le C\sqrt\eta\quad(\eta\le1).
 }\tag{R1}
$$
特别地 $h=L/n$ 时只需 $\Gamma_h=O(1)$ 或 $M=O(n)$，两费用一致有界即等价。若 $M=o(n)$，两纯度之差为 $o(1)$，任一费用有界则两费用相差 $o(1)$。再者
$$
 \int_{[1/2,3/2]^3}\Gamma_h\,du=O(1).
$$
所以在方向裸耦合平均下，R1 中的加性损失确实有界，包含 $h=L/n$。这是对原固定裸参数结果的补充，不能把平均直接当作各向同性点值。

## R2 · 先改成逐键一次的乘积

将 WP2 的二次作用逐键写成
$$
 v_*(X_e+X'_e)+\lambda(X_e-\mu)(X'_e-\mu)-\lambda\mu^2 .
$$
方向和缝号暂略。最后一项在两配分中抵消。WP1 展开中每次出现的 $z$ 现在各用该边的 $z_{\alpha j}$，用共同缩放变量作一元 Cauchy 估计即可，半径只需换成最大 $|z_{\alpha j}|$ 对应的半径。保留二阶的对数误差为 $O(V\beta^4 h^4)$。因 $0\le X_e\le 2\beta$，将剩余指数换成每条键的
$$
 1+\lambda(X_e-\mu)(X'_e-\mu)
$$
再相乘，同阶误差，充分大 n 时每个因子为正。对数误差逐场成立，故作用在上、下两个配分上都成立。以下两种物理配分共用未加该乘积的直配值归一。直配时两份独立，交配时同一长圆上两次相应插入相距 $2b$。

## R3 · 在电场基底处理交换的符号

单键核 $e^{t f}$ 的第 k 个 SU(2) 表示本征值为 $a_k(t)=2 I_k(t)/t$，$k\ge1$，含表示维数归一，见 [L4](../etd50-collar-information-20270101/LOOPS.md)。这里不含 $e^{-t}$，$t=\beta(u_j-v_{*\alpha j})$。同一键若多乘 $X_e-\mu$，本征值变为 $a_k g_e$，其中
$$
 g_e=\beta(1-\partial_t\log a_k)-\mu_{\alpha j}.
$$
选未投影的实正交谐波基，索引含全部简并度。乘积基底中两层的动能对角阵为 $A_1,A_2$。磁半权为 W，Gauss 投影为 P，普通传递为 T。置
$$
 H=PWT^{b-1}WP,\qquad
 B=\frac{A_1^{1/2}H A_2^{1/2}}{\|A_1^{1/2}H A_2^{1/2}\|_{HS}},
 \quad p_{ij}=|B_{ij}|^2,\quad
 \tau=\operatorname{Tr}[(BB^*)^2]=e^{-D_{\rm lin}}.
$$
这是直接循环取迹，两道缝保留全部 Gauss 平均。缝内每键至多一次插入，因此可以直接用
$$
 R_1(i,i')=\prod_{e\ {\rm in}\ 1}[1+\lambda_e g_e(i)g_e(i')],\qquad
 R_2(j,j')=\prod_{e\ {\rm in}\ 2}[1+\lambda_e g_e(j)g_e(j')].
$$
电场因子可有负值，不可在此再取对数。以未加乘积的**直配**配分归一，两配分成为
$$
 E=\sum p_{ij}p_{i'j'} R_1 R_2,\qquad
 O=\sum B_{ij}B_{i'j}B_{i'j'}B_{ij'}R_1 R_2 .\tag{R2}
$$
展开每个子集再逐个取迹即可。固定格上谐波本征值有阶乘尾，插入有固定多项式增长。也可先截断基底再由 R4 的矩和绝对收敛取极限。$D_*=\log(E/O)+O(V\beta^4 h^4)$。

**两种几何的下端。** 回到实场的指数作用。直配时中心乘积的平均是均值差的平方。交配时每个对应面元对的中心乘积期望也非负。确实，两次插入相隔整段相同的时序，一次插入的缝核 S 自伴，另一缝与两侧普通弧组成 $K=T^{b-1}S_{\rm other}T^{b-1}\succeq0$。该对的未归一积分为 $\operatorname{Tr}(SKSK)=\|K^{1/2} S K^{1/2}\|_{HS}^2$。故由 Jensen 及 R2 逐场误差，
$$
 E\ge e^{-C V\beta^4 h^4},\qquad O\ge \tau e^{-C V\beta^4 h^4} .\tag{R3}
$$

**单层尾与二阶矩。** 对任一层改变一组时间面时，余弧正如上面的 K，算子非负且核逐点非负。因此 [L4](../etd50-collar-information-20270101/LOOPS.md) 的同时下调给任意子集 S
$$
 \mathbb E_{\rm phys}\exp\Big(\tfrac12\sum_{e\in S}t_e(1-f_e)\Big)
 \le 2^{3|S|/2}.
$$
对 w 和 $v_*$ 都适用，先用 w 得 $\mu=O(1)$，再知 $v_*$ 对应 $t_e\asymp\beta$。相同量级适用于后述邻域。令 p 的本层边缘为 $\pi$。有
$$
 \mathbb E_\pi\prod_{e\in S}(1+g_e^2)\le C^{|S|}.\tag{R4}
$$
证明如下。$I_{k+1}/I_k$ 为 z 在 $[-1,1]$ 上权 $e^{tz}(1-z^2)^{k-1/2}$ 的均值。令 $d=1-z$，相对 Gamma 形状 $k+1/2$、速率 t 为递减重权，故 $t\mathbb E d\le k+1/2$。另对 $e^{tz}(1-z^2)^{k+1/2}$ 分部，得 $t\mathbb E(2d-d^2)=(2k+1)(1-\mathbb E d)$。因 $\partial_t\log a_k=(k-1)/t+I_{k+1}/I_k$，得 $|g_e|\le C(1+k^2/\beta)$。电场下乘 $(k^2-1)^2$ 等同于在该键动能核上施加两次球面 Laplacian。对 $F(f)=e^{tf}$ 取 $\Delta F=(1-f^2)F''-3fF'$，直接展开给
$$
 |\Delta^2 F|/F\le C\beta^2(1+X_e^2).
$$
于是先用非负电场边缘展开 $\prod(1+(k^2-1)^2/\beta^2)$，回到实场取绝对值，利用上述同时下调及 $X^2\le C e^{t(1-f)/2}$，便得 R4。这里没有把带符号的电场单键插入当作正随机变量。

## R4 · 控制每道缝的四次矩

要证
$$
 \mathbb E_{\pi\otimes\pi} R_\alpha^4\le e^\eta . \tag{R5}
$$

**普通压力到单层。** 写 $\bar F(v)=F(v)-F(0)-\nabla F(0)\cdot v$。$\|v\|_\infty\le4h$ 时 $0\le\bar F(v)\le C h^2\Gamma_h$。下端是凸性，上端先在六个层方向和上用六因子 Hölder。对每个单层单方向，按时间轴把这一步的传递重复整圈，Schatten Hölder 给中心化对数矩除以 V 至多为 $f(u-6v_{\alpha j}\mathbf e_j)-f(u)+6v_{\alpha j}\partial_j f(u)$。在 $[-64h,64h]$ 上每个方向的中心化凸函数由两端值之和控制。弦斜率于是给 $\|\nabla\bar F\|_\infty\le Ch\Gamma_h$ 于 $\|v\|_\infty\le3h$。方向下调的单面界给 $|\partial_j f|\le C$，故 $\Gamma_h\le C/h$，各方向二阶差分沿该方向积分又给 $\int\Gamma_h\,du\le C$，因为二阶差分等于曲率对三角核的卷积，核质量 $(64h)^2$。

**空间棋盘。** 对单层单方向逐键小实源 $s_e$，在 $v_*$ 的物理短圆上有
$$
 \log\mathbb E_{\rm phys} e^{\sum s_e(X_e-\mu_{\alpha j})}
 \le \sum_e\big[F(v_*+s_e\mathbf e_{\alpha j})-F(v_*)-s_e\mu_{\alpha j}\big]. \tag{R6}
$$
这里右侧每次把一个源填满该层同一方向的全部 V 个位置，并已除以 V。证明按三个空间轴逐次均匀化。首先以 j 为传递轴，被改的是跨步面。固定 j 层内的所有源，得到一正传递因子，因每个被改动的面耦合仍正。沿 j 周期用 Schatten Hölder，得到每个源片重复满轴的对数配分之平均。其余两轴上，这些面均在片内。此时把每个片内正乘子 L 与公共动能传递 K 排列成 $K^{1/2}L K^{1/2}$ 后再用同样的迹 Hölder。所有其他面耦合沿所选空间轴平移不变。三个轴完成后恰得 R6，既不要求非负源也不要求二幂周期。方法对照 [Biskup，Reflection Positivity and Phase Transitions，式 (5.46) 的逐轴均匀化](https://arxiv.org/pdf/math-ph/0610025#page=46)。本稿直接用正传递检验面位于片内和跨步两种情形。

右端的单项在 $|s|\le C_1 h^2\log n$ 下至多
$$
 C h\Gamma_h |s|,\qquad\text{或}\qquad C M(s^2+h^2|s|).
$$
第一式用前段弦斜率，第二式用 $\mu=\nabla F(w)$、$\|v_*-w\|_\infty=O(h^2)$ 及 Taylor。三个方向同时加源时先用三因子 Hölder，在 M 的邻域半径里计入因子 3。

**从物理键回到电场系数。** $a_k(t)$ 由 Bessel 幂级数具有非负 Taylor 系数。对给定 k 用各阶贡献归一化抽取次数 m，均值 $t\partial_t\log a_k$。Jensen 给
$$
 e^{s g_e}a_k(t)\le e^{s(\beta-\mu)}a_k(t e^{-s\beta/t}).
$$
逐键用非负电场边缘，再回到物理积分，置 $r_e=t_e(1-e^{-s_e\beta/t_e})/\beta$，则
$$
 \log\mathbb E_\pi e^{\sum s_e g_e}\le
 \sum_e(s_e-r_e)(\beta-\mu_e)
 +\log\mathbb E_{\rm phys}e^{\sum r_e(X_e-\mu_e)} .\tag{R7}
$$
对小源 $|r_e|\le 2|s_e|,\ |r_e-s_e|\le C s_e^2$。因此上界为 $C\sum_e[\beta s_e^2+h\Gamma_h |s_e|]$，或 $C\sum_e[(\beta+M)s_e^2+M h^2|s_e|]$。此外取任一子集 S 上 $\pm 1$ 源，直接由 R7 及 $X_e\le2\beta$，逐个符号选择求和，给
$$
 \mathbb E_\pi e^{\sum_{e\in S}|g_e|}\le \exp(C_2\beta |S|).
$$

**截断只在矩证明内使用。** 取 $K_0=C_3\log n$。两份独立电场标签中任一 $|g_e|>K_0$ 的键为坏键，余为好键。$C_3$ 取到使 $K_0/2\ge 2C_2\beta+24\log n$，再取 $C_0$ 足以覆盖 $C_3$ 乘下述所有源的固定因子。按坏集 S 分组，对两组乘积使用 Cauchy。坏组的八次矩带全 S 为坏的指示，至多 $n^{-24|S|}$。因为
$$
 |1+\lambda gg'|^8\le\exp(8\sqrt\lambda(|g|+|g'|))
$$
且 $8\sqrt\lambda\le1/2$，余半用于坏组阈值。

好组八次矩保留两份都好的指示。固定第二份好组数值后，逐键 $|1+\lambda gg'|^8\le e^{8\lambda gg'}$。**先**在好集上作此替换，再丢掉第一份好的指示，在 R7 取 $s_e=8\lambda_e g'_e$。条件期望不超过
$$
 \exp\left(C\sum_{e\notin S}[(\beta h^4+h^3\Gamma_h)(1+|g'_e|^2)]\right),
$$
或将括号中的系数换为 $(\beta+M)h^4$。在 M 路线只需讨论 $M\le h^{-2}$，否则先前 $\Gamma_h\le C/h$ 的上界已足够。每个指数项在第二份的好集上为 $o(1)$，可将指数上界为 1 加两倍该项。展开后应用 R4，得好组八次矩至多 $\exp(C[V\beta h^4+A])$。最后将 Cauchy 后的 $n^{-12|S|}$ 按坏集 S 求和，额外倍数至多 $(1+n^{-12})^{3V}$。这证明 R5。若直接把电场因子用未截断的双线性指数支配，大标签尾未必可积。

## R5 · 四环的符号不能先取绝对值

式 (R5) 和 Cauchy 给 $E\le e^\eta$。若用绝对值粗放大 O，纯度 $\tau$ 会丢失。以下在 (R2) 中保留这个量。令 $p_i=\sum_j p_{ij}$、$q_j=\sum_i p_{ij}$，忽略零权行。令 $u_i$ 是 B 第 i 行除以 $\sqrt{p_i}$，$v_i=u_i\otimes u_i$，$\Phi=\sum_i p_i v_i v_i^\top$，$G=\operatorname{diag}(R_2(j,j'))$。用 Cauchy，
$$
 |O|^2\le\mathbb E_{p_i p_{i'}}R_1^2\cdot
 \sum_{i,i'}p_i p_{i'}(v_i^\top G v_{i'})^2
 =\mathbb E R_1^2\cdot \operatorname{Tr}(\Phi G\Phi G).
$$
最后一个迹至多 $\sum_{jj'} d_{jj'} R_2(j,j')^2$，其中 $d_{jj'}=(\Phi^2)_{jj',jj'}$，直接对 $G_lG_k$ 用 $2G_lG_k\le G_l^2+G_k^2$。并且
$$
 \sum d_{jj'}=\sum p_i p_{i'}(u_i\cdot u_{i'})^4\le\tau,\qquad
 d_{jj'}\le\left(\sum_i p_i|u_{ij}u_{ij'}|\right)^2\le q_j q_{j'} .
$$
后一式来自 $\|\Phi e_{jj'}\|\le\sum_i p_i |u_{ij}u_{ij'}|$。再用一次 Cauchy 和 R5 得 $|O|\le e^{C\eta}\tau^{1/4}$。结合 R3 及逐场误差，得 R1 的双边费用界。这个步骤允许带符号的四环权。

最后 $E\ge e^{-C\eta}$，且 $\mathbb E_{p\otimes p}(R_1R_2)^2\le e^\eta$，所以 $\mathbb E_{p\otimes p}|R_1R_2-1|\le C\sqrt\eta$ 当 $\eta\le1$。四环的绝对权至多 $[p_{ij}p_{i'j'}+p_{i'j}p_{ij'}]/2$，而 $|R_1R_2-1|$ 在 $j,j'$ 交换下不变。故 $|O-\tau|\le C\sqrt\eta$，给出 R1 第二式。

[residual.py](residual.py) 核对负号四环、对角权支配、中心多线性替换、Bessel 导数和小格棋盘式。均为代数或有限数值诊断。R1 的物理后续须分别核实普通压力条件和确定性改层的费用，不能由本稿直接推出间隙。

## R6 · M 可以只用有限个压力值

无需在六维邻域求 Hessian 的上确界。取六维坐标基 $e_l$，设 $s_r=2^r h^2$，从 $r=0$ 取到 $s_r\ge 12 C_0 h^2\log n$ 的首个 r。定义
$$
 M_{\rm sec}=\max_{r,l}\frac{F(w+s_r e_l)+F(w-s_r e_l)-2F(w)}{s_r^2}.
$$
在 R1 中可把 M 换成 $M_{\rm sec}$。只需中心值及 $12\,O(\log\log n)$ 个**单层单方向**扰动压力。证明令 $G(d)=F(w+d)-F(w)-\mu\cdot d$，则 $G\ge0$，$G(\pm s_r e_l)\le M_{\rm sec}s_r^2$。取刚好满足 $s_r\ge\|d\|_1$ 的首档，由凸组合得 $G(d)\le M_{\rm sec}(h^4+4\|d\|_1^2)$。R6 的单项为 $G(v_*-w+s_e\mathbf e_{\alpha j})-G(v_*-w)$，故至多 $C M_{\rm sec}(s_e^2+h^4)$。R7 后好组截断仍给 $C M_{\rm sec}h^4(1+|g'_e|^2)$，后续全同。若 $M_{\rm sec}>h^{-2}$ 则仍用普通压力的粗界。

例如 $h=L/n$，实测若想认证 $M_{\rm sec}=O(n)$，在最细档 $\delta=h^2$ 需要控制真实 **$\log Z$** 二阶差分至 $O(Vn h^4)=O(1)$，而要得 $M_{\rm sec}=o(n)$ 则该档需 $o(1)$。这些差分可用同一张 w 短圆下的两个指数矩相乘取对数，线性中心精确抵消。所有方向与档位需要同时误差控制。

## R7 · 各向同性点上无条件能给多少

固定 $u=(1,1,1)$。取 [ETD49 WC2](../etd49-seam-response-20270101/CORNER.md) 的 $R=\min(\text{最短四维周期},\lfloor\beta^{1/24}\rfloor)$ 和 $\epsilon=\log(e\beta)/R+R^6\beta^{-1/3}$。则
$$
 \Gamma_h\le C(1+\sqrt\epsilon/h),\qquad
 \eta\le C(V h^3+V h^2\sqrt\epsilon+V\beta^4 h^4+n^{-4}).
$$
WC2 的开块证明只需对单一时间面方向改权。具体地，树规范下的块旋度、坏面截尾、边界投影和行列式估计仅用逐面权在 $[1/2,3/2]$，均保持不变。高斯 Hessian 的改变量从所有时间面二次型换成一个方向的子和，仍在 0 与全 Hessian 之间，故每单位格点的二阶导上界不增。于是 $g(s)=f(u+s\mathbf e_j)$ 满足 $|g(s)-g(0)-d_js|\le C(\epsilon+s^2)$ 于 $|s|\le1/2$。在 $|s|\le64h$ 处取两侧间距 $\max(\sqrt\epsilon,64h)$ 的弦，凸性给 $|g'(s)-d_j|\le C(\sqrt\epsilon+h)$，积分得上式。

所以 $h=L/n$ 时 R1 的加性损失逐格为 $o(n)$，而在 $h=o(V^{-1/2}\epsilon^{-1/4})$ 时两纯度差无条件趋零。此处只对比配对面元和确定性改层两种作用，不能当作删去整带的误差。

## R8 · 用独立符号检验替代双线性上界

**更强的普通压力判据。** 保留 R1 的 $h\le L_0/n$ 与 $D_{\rm lin}$，记 $K=C_3\log n$，取 R4 的充分大常数，$H=(Kh^2)^{1/3}$。令 $\Gamma_H$ 为将 R1 的 **体** 压力差中的 h 换成 H 后的量。则 R1 还可取
$$
 \boxed{A=V h^2 H^2(1+\Gamma_H^2).}\tag{R8}
$$
当 $h=L_0/n$，该项为 $O(n^{-1/3}(\log n)^{2/3}(1+\Gamma_H^2))$。故 $\Gamma_H=o(1/(\sqrt n H))$ 时，两纯度之差趋零。尤其对方向耦合平均，**无需任何曲率假设**即可得
$$
 \int_{[1/2,3/2]^3}|e^{-D_*}-e^{-D_{\rm lin}}|\,du
 \le C\big[n^{-1/6}(\log n)^{1/3}+n^{-1/2}(\log n)^2\big]=o(1).
$$
这里用 R1、纯度至多 1、$\int\Gamma_H\,du\le C$。费用差本身在低纯度尾上可能放大，不能对这个平均界直接取对数。

**证明。** 仅需重做 R4 的好组八次矩。固定任一缝和好组位置集合 J。令 $g=(g_e)_{e\in J}$ 服从该缝电场边缘 $\pi$，$\Theta=\{\max_{e\in J}|g_e|\le K\}$。R4 的指数尾和并合给 $\pi(\Theta)\ge1-n^{-12}$。令 $a_e=\sqrt{\lambda_e}\le C h$，对每个 e 取八个独立等概率符号 $\sigma_{el}$，总符号律为 $\rho$。定义
$$
 w_\sigma(g)=1_\Theta(g)\prod_{e\in J,1\le l\le8}(1+a_e\sigma_{el}g_e),
 \quad Z_\sigma=\mathbb E_\pi w_\sigma,
 \quad \nu_\sigma=w_\sigma\pi/Z_\sigma,\quad m_e=\mathbb E_{\nu_\sigma}g_e.
$$
在好组上各因子正。所求八次矩恰是 $T=\mathbb E_\rho Z_\sigma^2$。取联合律 $\rho\pi\pi'$ 乘 $w_\sigma(g)w_\sigma(g')/T$，记期望为 $\mathbb E$。给定符号，两个标签是独立的 $\nu_\sigma$ 样本。给定两标签，符号独立，均值为
$$
 y_e=\frac{a_e(g_e+g'_e)}{1+a_e^2 g_e g'_e}.
$$
符号边缘 $Q=\rho Z_\sigma^2/T$。由 $\mathbb E_Q(1/Z_\sigma)=\pi(\Theta)/T$ 及 Jensen，
$$
 \mathbb E_Q\log Z_\sigma\ge\log T-\log\pi(\Theta)\ge\log\pi(\Theta),\qquad
 \log T\le D_{\rm KL}(Q\Vert\rho).
$$

**符号揭示的信息。** 记 $L=\mathbb E_Q D_{\rm KL}(\nu_\sigma\Vert\pi)$，$S=\mathbb E\sum_{e\in J}g_e^2$。由 $\log(1+x)\le x$ 和给定两标签的符号均值，
$$
 L=\mathbb E\log w_\sigma(g)-\mathbb E_Q\log Z_\sigma
 \le\sum_{e,l}a_e\mathbb E(g_e y_e)+C n^{-12}
 \le C h^2 S+C n^{-12}.
$$
在 $\Theta$ 上 $\exp(\sum g_e^2/K^2)\le\prod(1+2g_e^2/K^2)$，由 R4 的子集矩给右侧在 $\pi$ 下的均值至多 $\exp(CV/K^2)$。熵变分不等式对截断函数 $1_\Theta\sum g_e^2/K^2$ 给 $S\le K^2 L+CV$，吸收 $C h^2 K^2=o(1)$ 后得到 $L\le CVh^2+C n^{-12}$。这里及下文的熵变分只用 $\mathbb E_\nu f\le D_{\rm KL}(\nu\Vert\pi)+\log\mathbb E_\pi e^f$，由 Jensen 即得。

**后验均值的平方。** 对 $|s_e|\le H/64$，R4 的普通压力论证将 h 的比较窗扩大到 H 后给
$$
 \log \mathbb E_\pi e^{\sum s_e g_e}
 \le C\beta\sum s_e^2+C H\Gamma_H\sum |s_e|.
$$
确切地，R7 的物理源至多 $2|s_e|$，乘三因子 Hölder 后仍落在 R4 的 $3H$ 内域，因为 $v_*,w=O(h)=o(H)$。对每个符号历史取 $s_e=H m_e/(64K)$ 做熵变分。除以 $H/(64K)$ 后吸收 $C\beta H/K=o(1)$，用平方配方处理 $CH\Gamma_H\sum|m_e|$，得
$$
 \mathbb E_Q\sum m_e^2\le C (K/H)L+C V H^2\Gamma_H^2.
$$

**回到八次矩。** 按链式法则，$D_{\rm KL}(Q\Vert\rho)$ 至多为每一符号给定其余全部符号时的条件 KL 之和取均值。理由是增加条件只会增加对固定均匀律的平均 KL。均值为 x 的符号对均匀律的 KL 至多为其 $\chi^2=x^2$。给定其余符号的均值等于 $\mathbb E[y_e\mid\sigma_{-(el)}]$。先对全体符号条件化得到
$$
 \mathbb E[y_e\mid\sigma]=2a_e m_e+O(h^3 K^3)
$$
（左侧是对**函数** $y_e$ 条件化），再用条件 Jensen。因此
$$
 \log T\le C h^2\mathbb E_Q\sum m_e^2+C V h^6 K^6
 \le C V h^2 H^2(1+\Gamma_H^2)+C n^{-12}.
$$
这里 $h^2 K/H=H^2$，且 $h^4K^6=o(H^2)$。此界对所选 J 一致，接回 R4 的坏组和 R5 即证。方法核对 [van Handel，Probability in High Dimension，定理 3.14](https://web.math.princeton.edu/~rvan/APC550.pdf#page=63)。这里给出有限符号空间的直接链式证明，未假设电场标签独立。


## R9 · 将短圆比较交给各向同性点

用 [C1、C3](CYLINDER.md) 的 $\epsilon_\beta=\beta^{-1/4}\sqrt{\log(e\beta)}$，可将 R7 的逐格误差再改进为
$$
 \boxed{\eta\le C\left[Vh^2(\epsilon_\beta+H^2)+V\beta^4 h^4+n^{-4}\right],\qquad H=(Kh^2)^{1/3}.}
$$
尤其 $h=L_0/n$ 时是 $O(n\epsilon_\beta)$，$h=o(V^{-1/2}\epsilon_\beta^{-1/2})$ 时两纯度差趋零。前一上界**还会增长**。后一尺度大于 R7 的无条件纯度窗口，仍小于 $1/n$。这两条都保留改层作用 $v_*$。

证明取偶数短周长 $j\asymp\epsilon_\beta^{-1/4}$，$j\le 2b$。记 $f_j=\log\mathcal Z_j/(jV)$。传递谱的 $\ell^p$ 范数单调，故任意允许的方向耦合下 $f\le f_j$。各向同性点 $\mathbf1$ 还满足
$$
 0\le f_j(\mathbf1)-f(\mathbf1)
 \le\frac{D_{j/2}}{jV}\le C\epsilon_\beta .
$$
第二步由首根 $\lambda_0$ 给 $f\ge V^{-1}\log\lambda_0$，并用 $\log\operatorname{Tr}[(T/\lambda_0)^j]\le D_{j/2}$。最后一步用 C1。由 C3，短圆的压力在 $\mathbf1+s\mathbf e_k$、$|s|\le1/2$ 上与圆柱高斯压力相差 $O(\epsilon_\beta)$。后者对 s 的二阶导绝对值至多常数，因为精度的方向导数是全二次型在一个面方向上的子和，取相对精度后算子范数至多 2，维数 $O(jV)$，再除以 $jV$。故对长圆压力有单侧
$$
 f(\mathbf1+s\mathbf e_k)\le f(\mathbf1)+d_ks+C(s^2+\epsilon_\beta).
$$
这里 $d_k$ 是短圆高斯压力的方向导数。取 $s_*= \max(\sqrt{\epsilon_\beta},64H)$，对中心二阶差分先用凸性由半径 $s_*$ 缩至 $64H$，上界乘 $64H/s_*$，故 $H\Gamma_H\le C(\sqrt{\epsilon_\beta}+H)$。代入 R8 即得。

[residual.py](residual.py) 还核对了带截断、相关标签下的八重符号分解、条件均值、信息链式上界和短圆首根夹逼。有限例子用于检错，不提供 Wilson 压力余项的数值起点。

