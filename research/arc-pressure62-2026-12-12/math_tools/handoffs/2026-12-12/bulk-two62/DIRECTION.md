# 保留真非线性读数，只对两层的方向展开

本页采用 [SETUP](SETUP.md) 的共同原切片、两次真粗化和每盒局部噪声小球限制。原场绝对幅度不作一阶替换。只需在 \(A\) 的给定方向及独立噪声的给定方向上计算原最优分支导数。实矩阵采用归一 Hilbert–Schmidt 结构，\(\Pi\) 是到 Lie 代数的正交投影，导数为正边左乘速度。

## 1　站点修正规范可以实际取值

先对任一小分支的一步核写块长 \(l\)、卷积次数 \(j\)、半宽 \(H=(j+3)l\)、小角 \(a_0\)、\(d=Ha_0\ll1\)。记输入为 \(U^0\)，预测为 \(Q^0\)，站点框架为 \(h_s(x)\)，确定偏移权为 \(\omega(x)\)。引入只用于估计的站点群元及输出规范
\[
       p_s=\pi_G\left(\sum_x\omega(x)h_s(x)\right),\qquad
             \widehat Q_b^0=p_s^{-1}Q_b^0p_t,\qquad b=(s,t).
\]
\(\pi_G\) 是环境矩阵到 \(G\) 的局部最近点投影。[FRAME (218)](../bulk-loop61/FRAME.md) 保证在单位元同一小管内，\(|p_s-I|+|\widehat Q_b^0-I|\le Cd\)。投影光滑且双侧等变，见 [GAUGE §3](../bulk-box60/GAUGE.md)。这个选择只改变**输出规范**。若此后乘真终层噪声，噪声可同时按起点共轭，实际轨道和所取球限制均保持。

写输入速度 \(u\)，定义平坦背景下的确定平均
\[
 ({\cal A}_{l,j}u)_{s,i}=\sum_x\omega(x)
                     \sum_{r=0}^{l-1} u_{ls+x+r\hat i,i}
\]
其中 \(s\) 用输出格坐标。若 \(q_b^0,\widehat q_b^0\) 表两种预测的左平凡化速度，则在同一小规有
\[
 \begin{split}
   q_{s,i}^0&=({\cal A}_{l,j}u)_{s,i}
       +\bar\eta_s-\bar\eta_{s+\hat i}+O(Cd H\|u\|_\infty),\\
   \widehat q_{s,i}^0&=({\cal A}_{l,j}u)_{s,i}
                                      +O(Cd H\|u\|_\infty),\\
  \max_s|\bar\eta_s|&\le C H\|u\|_\infty,\qquad
                      \|\widehat q^0\|_2\le \frac{1+C d j}{l}\|u\|_2 .
 \end{split}                                                       \tag{313}
\]
若只在所求键及两端补丁、连接道有共同小规，则左边只计这些键，右边取它们实际读取的输入，延零补齐其他方向即可。

证明用 [FRAME (221)–(223)](../bulk-loop61/FRAME.md) 的 \(\eta_s(x)=\dot h_s(x)h_s(x)^{-1}\)，\(\bar\eta_s=\sum_x\omega(x)\eta_s(x)\)，\(\delta_s(x)=\eta_s(x)-\bar\eta_s\) 及 \(M\)。[REPLICA §1](../bulk-loop61/REPLICA.md) 给非负表 \(T_s(u)\)，满足
\[
    \sum_x\omega(x)|\delta_s(x)|\le C T_s(u),\quad
   \|T(u)\|_2\le C j\,l^{-1}\|u\|_2,\quad
                   T_s(u)\le C H\|u\|_\infty .
\]
同节的逐点方程给 \(\max_x|\eta_s^0(x)|\le C H\|u\|_\infty\)，其中上标指扣去补丁均匀均值。因中心速度为零，也得 \(\max_x|\eta_s(x)|\le C H\|u\|_\infty\)。
按 (222)，主路径的旋转及乘 \(\Omega_x\) 偏离恒等至多 \(Cd\)，故
\((Mu)_b=({\cal A}_{l,j}u)_b+O(Cd H\|u\|_\infty)\)。
将 \(\operatorname{Ad}_{Q_b^0}\bar\eta_t\) 换成 \(\bar\eta_t\) 再付相同费用，得到第一行。

令 \(\theta_s=\dot p_s p_s^{-1}\)。对 \(\pi_G\) 用左等变性，常速度 \(\bar\eta_s\) 精确提出。其余输入为
\(\sum_x\omega(x)\delta_s(x)(h_s(x)-I)\)，因 \(\sum_x\omega(x)\delta_s(x)=0\)。所以
\[
          |\theta_s-\bar\eta_s|\le C d T_s(u).
\]
直接微分 \(\widehat Q^0\) 得
\[
   \widehat q_b^0=\operatorname{Ad}_{p_s^{-1}}\!
          \big[(Mu)_b-(\theta_s-\bar\eta_s)
                         +\operatorname{Ad}_{Q_b^0}(\theta_t-\bar\eta_t)\big].
\]
由 (245) 与上述 \(T\) 的二范数上端，站点相邻键数固定，得到 (313) 的二范数式。用 \(|p_s-I|\le Cd\) 和一致范数上端得第二行。以上每次估计都在真实小分支取值，未假设 \(\bar\eta_s\) 本身能作为一个站点函数的全微分。

## 2　两层合成的带号主项

第一步保留真预测 \(Q\)，第二步对预测 \(P\) 取上节的实际输出规范，记作 \(\widehat P\)。令原切片沿 \(A+\lambda X/\sqrt\beta\) 变化，\(X\in{\cal H}\) 为确定上链。给定满足 [SETUP §3](SETUP.md) 的同一份第一步噪声 \(n\)，各层的 \({\cal A}_{L,J},{\cal A}_{L',K}\) 依次记为 \({\cal A}_1,{\cal A}_2\)，\(\widehat p\) 表 \(\widehat P\) 的左平凡化速度。则
\[
 \begin{split}
 \sqrt\beta\,\widehat p_{s,i}
       &=({\cal A}_2{\cal A}_1 X)_{s,i}+\psi_s-\psi_{s+\hat i}
                                            +{\cal E}_{s,i},\\
        \|\psi\|_\infty &\le C H_1\|X\|_\infty,\qquad
          \|{\cal E}\|_\infty \le C d_2 H_1H_2\|X\|_\infty ,\\
       \sqrt\beta\|\widehat p\|_\infty&\le C H_1 H_2\|X\|_\infty .
 \end{split}                                                       \tag{314}
\]
确实原输入速度乘 \(\sqrt\beta\) 后为 \(X+O(a\|X\|_\infty)\)，由指数微分得到。第一步用 (313) 第一行。对 \(V=nQ\) 的速度再乘 \(\operatorname{Ad}_{n}\)，多付 \(C r_\beta H_1\|X\|_\infty\)。第二步用 (313) 第二行。因为 \({\cal A}_2\) 对第一步站点差分先沿 \(L'\) 步求和再按同一个偏移表平均，结果正是两端点相同偏移平均的差，置入 \(\psi\) 即可。其他误差由 (312) 支配，得到 (314)。全程在同一当前小规内计算，未将第一步输出噪声视作独立于第二步预测的量。

设 \(\mu_l\) 为单次居中均匀 \(l\) 盒偏移，\(\mu_{L'}^{\uparrow L}\) 由将 \(L'\) 盒偏移坐标乘 \(L\) 得到。则
\[
    \omega_*=\mu_L^{*J}*(\mu_{L'}^{\uparrow L})^{*K},\qquad
   ({\cal A}_2{\cal A}_1 X)_{s,i}=
       \sum_z\omega_*(z)\sum_{r=0}^{T-1} X_{Ts+z+r\hat i,i}.           \tag{315}
\]
这是确定卷积与两段正向求和的直接合成，第二层偏移位于 \(L\) 倍格上。各步中的站点轴序最优项已经按 (314) 留成粗站点梯度。

## 3　实际试验及其变化率

每个 \(\Lambda_w\) 以 \(x_i\) 为对应原根。采用 [THRESHOLD (293)](../bulk-loop61/THRESHOLD.md) 的 \(12\) 面常二形式最小势 \(B_w\)，令 \(m_w^2=\|B_w\|_2^2\asymp w^6\)，并写
\[
      B_w=d^* C_w,\qquad
      \gamma_w=C_w/m_w^2 .
\]
这里 \(C_w\) 是二维 Dirichlet 逆作用于常数一后横向常延拓的正面表，只取面向 \(12\)。非负性由离散极小值原理得到，且
\(\sum C_w=\langle d B_w,C_w\rangle=m_w^2\)，所以 \(\gamma_w\) 是输出小盒内确定的面概率。该段的 \(d,d^*\) 是输出自由盒差分，原层对应差分将在 [CAPACITY](CAPACITY.md) 中另行注明。

对输出表 \(F\) 定义 Lie 值量
\[
  {\cal Z}_i(F)=
    \frac{K\sqrt\beta}{m_w^2}
         \sum_{e=(x,y)\subset\Lambda_w} (B_w)_e\,
                 \Pi\big(R_x(F) F_e R_y(F)^{-1}-I\big),
      \qquad
  Z_i(A)=E_n\,{\cal Z}_i(\widehat P(n Q(e^A))) .                     \tag{316}
\]
\(R_x(F)\) 为从该盒根到 \(x\) 的固定轴序路径积。期望是第一步**实际独立噪声限制在小球后的乘积律**。取条件均值仅用于建立确定的目标量，实测量用 \(|{\cal Z}_i(W)|\)。它在全输出的任意顶点规范变换下不变。\(Z_i(A)\) 用选定壳规范下的切片代表计算，大小仅在后续条件估计中出现，不要求其向量方向具有内在物理含义。任意给定原输入在切片内的代表差别，由两次真核等变性、噪声限制的共轭不变性及最终取模消除。

在原细格上记 \(j_i\) 为如下加性闭流。先取 \(\gamma_w\) 分布的正面，其原提升为边长 \(T\) 的方环。再把方环按 \(\omega_*\) 平移求平均，原点取 \(x_i\)。所有读数和方环都在给定原盒内。则有
\[
 \boxed{\quad
   \left|D_{X/\sqrt\beta}Z_i(A)-K\sum_e j_i(e) X_e\right|
     \le C K w\, d_2 H_1H_2\|X\|_\infty .
 \quad}                                                            \tag{317}
\]
这是对整个原切片统一的确定性微分估计。

证明在每个 \(n\) 上，(316) 的角点树走线长度至多 \(Cw\)，单步 \(\widehat P\) 含逆均距一至多 \(C d_2\)。对该线的 Lie 投影求导，在每个正向或反向出现处插入左速度。把所有前缀、后缀和边本身换成恒等，总误差在乘 \(\sqrt\beta\) 后至多
\(Cw^2 d_2 H_1H_2\|X\|_\infty\) 由 (314) 得到。线性树增量与 \(B_w\) 配对时按 \(d_0^*B_w=0\) 精确消去，留下边表的线性速度。\(\psi\) 的站点差分也以同一理由消去。用 \(\sum|B_w|\le C w^2 m_w\) 得树误差及 (314) 中 \({\cal E}\) 的总额至多 (317) 右端。主项中
\[
   m_w^{-2}\langle B_w,{\cal A}_2{\cal A}_1 X\rangle
                =\langle\gamma_w,d{\cal A}_2{\cal A}_1X\rangle
                =\sum_e j_i(e)X_e
\]
由 (315) 得到。给定噪声的小球与原 \(A\) 无关，导数有统一上端，可以积分得 (317)。
