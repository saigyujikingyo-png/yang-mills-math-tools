# 共用原面力的两级信息量

沿 [SY1–9](Sync.md)，用[高频证明](Smooth.md)及[截断](Cutoff.md)。这里 \(q\) 是**连续**实测层数，\(\tau=q/(6\beta m)\to t_*\in(0,\infty),\ \beta,m\to\infty,\ N_{\min}/\beta\to\infty\)。两根真预留线与选键之间无公共面。两路共用同一批选键、同一份面力和每层相同的空间接头。这里的两根预留线与它们之间的接头决定两条不同的传输。\(O\) 给全部预留线，\(\mathcal B\) 不给这两条预留线。每路先在自己的起点用真逆闭合，所得 \(Z,Z'\) 同根共轭。两个单路条件密度严格相同，写成 \(p_1\)，只依赖 \(\mathcal B\)。\(p\) 为双路给 \(O\) 的密度，\(Q=p_1\otimes p_1\)。对每份 \(O\) 独立地把两只变量各作一次 Haar 共轭平均，记密度为 \(p^\circ\)。这条通道恰好等价于只读两只半迹。

## 1　结论

对给定 \(O\) 的记录定义两个非负随机量
\[
 D_{\rm dir}(O)=D(p\Vert Q),\qquad D_{\rm tr}(O)=D(p^\circ\Vert Q).
\]
每个量在 \(O\) 上的均值才是相应的条件互信息。令 \(k=k_{t_*}\) 是单位三球相对于概率 Haar 的热密度，生成元 \(\Delta/2\)。置
\[
 U=\frac13\int|\nabla k|^2/k,\qquad V=\int(\Delta k)^2/k,\qquad
 F=\sqrt m\, d\sum_{t<q}B_t,\qquad R=\|F\|_{\rm F}^2.
\]
\(U,V\) 对有限正 \(t_*\) 均严格正。\(J\) 沿 SY1。则在原场一范数下同时有
\[
 \boxed{\quad
 mD_{\rm dir}(O)=\frac{U^2}{2}R+o(1),\qquad
 m^2D_{\rm tr}(O)=\frac{V^2}{648}R^2+o(1).
 \quad}                                                         \tag{MI1}
\]
\(R\Rightarrow(t_*J/9)\chi^2_9\)，各固定阶矩收敛。因此
\[
 \begin{aligned}
 m I(Z:Z'\mid O)&\longrightarrow \tfrac12 U^2 t_*J,\\
 m^2 I(\Re Z:\Re Z'\mid O)&\longrightarrow
                \tfrac{11}{9}\frac{V^2}{648}(t_*J)^2,\\
 m^2 I(\Re Z:\Re Z'\mid\mathcal B)&\longrightarrow
                         \frac{V^2}{648}(t_*J)^2.                 \tag{MI2}
 \end{aligned}
\]
末两行均将接路用于定义读数，只改变**还给不给出接路本身**。若 \(A=\infty\)，三个极限为零，不在极限常数为零时声称相对当量。只要 \(J>0\)，给两路方向时共享力的首个旋转相关可见，分别只给半迹则损失完整一阶。仍有可量化的二阶效应。共同的规范旋转下方向信息账本自身不变。

## 2　精确边缘上的展开

以 \(E=\{\bar\delta\le1/16\}\) 为好外部，沿 [T1–2](Cutoff.md) 取 \(J_0=1+j+k\le A_0\sqrt{\log m}\) 的低频表。\(j,k\) 表示两种不可约表示的次数，本节与热核 \(k\) 用法分开。记
\[
 \lambda_j=j(j+2),\quad H_j^a=d\pi_j(e_a),\qquad
 \mathfrak C_{jk}(B)=\sum_{a,b=1}^3 B_{ba}H_j^a\otimes H_k^b .
\]
\(H_j^a\) 反厄米且无迹。对任一实矩阵 \(B,C\)，归一迹满足
\[
 {\rm tr}_0\,\mathfrak C_{jk}(B)=0,\qquad
 {\rm tr}_0\,[\mathfrak C_{jk}(B)\mathfrak C_{jk}(C)]
   =\frac{\lambda_j\lambda_k}{9}\langle B,C\rangle_{\rm F}.       \tag{MI3}
\]
这是旋转对称与 \(-\sum_a(H_j^a)^2=\lambda_j I\) 的直接结果。

分别取两个单路的单步标量 Fourier 系数之积 \(l_{jk,t}\)，用同一份外部。沿 [S14](Smooth.md) 以变号对称的角平均展开，单步联合乘子为
\[
 M_{jk,t}=l_{jk,t}I+d(1-\delta_t)\mathfrak C_{jk}(B_t)
                                  +O_{\rm op}(J_0^4d^2).
\]
\(l_{jk,t}=1-(\lambda_j+\lambda_k)d(1-\delta_t)/2+O(J_0^4d^2)\)。
将整段按原序乘。令
\(L_{jk}=\prod_t l_{jk,t}\) 和 \(B^*=\sqrt m\,d\sum_t(1-\delta_t)B_t\)。
整个低频表上 \(J_0^2d=o(1)\)，所有 \(l_{jk,t}\ge1/2\)。为避免四次误差经频率求和后要求 \((\log m)^c/\beta\to0\)，再以真实共轭方向的 Haar 平均将每个单步分成标量和零均值项。令
\[
 z_t=\int M_{jk,t}(g)\,dg,\qquad A_t=M_{jk,t}/z_t-I .
\]
这里把数和数乘恒等矩阵等同。给 \(\mathcal B\) 后，\(z_t=E[\varphi_j(V_t)\varphi_k(V_t)\mid\mathcal B]\)，因为只将第二条路对第一条的共轭作 Haar 平均，就已由单步自身的共轭不变性得到双路的独立共轭不变性。这里无需假设同一角度独立。\(z_t\) 是标量，\(\operatorname{tr}_0 M_{jk,t}(g)=z_t\) 对每个 \(g\) 成立。于是
\[
 \begin{aligned}
 |z_t-l_{jk,t}|&\le C J_0^4d^2,\quad z_t\ge1/2,\quad
 A_t=d(1-\delta_t)\mathfrak C_{jk}(B_t)+E_t,\\
 \|E_t\|_{\rm op}&\le C J_0^4d^2,\qquad
 \int E_t(g)\,dg=0,\quad {\rm tr}_0 A_t=0.
 \end{aligned}
\]
好外部上至少 \(3q/4\) 个时刻 \(\delta_t\le1/4\)。低频单步二阶式给
\[
  L_{jk},\ \prod_t z_t\ \le C e^{-cJ_0^2},\qquad
           \Big|\prod_t z_t-L_{jk}\Big|\le C e^{-cJ_0^2}J_0^4d .  \tag{MI4}
\]
对最后一式按位置留空一项再望远镜即可。零表示由常数 \(C\) 覆盖，若一侧次数为零，联合与乘积的差严格为零。

[SY7](Sync.md) 也适用于任意固定 \(L^p\) 范数。取偶整数 \(2r\ge p\) 展开 \(2r\) 份，时标有序交织数至多 \((2r)^{2rh}\)，\(h\) 为乘积阶。Haar 重启段至少吃两因子，所以至多 \(rh\) 个自由间隔。逐元估计并从矩阵元回到算子范可多付 \(((j+1)(k+1))^{h+1}\)。从而在 \(\mathcal B\) 的条件 \(L^p\) 下，乘 \(\prod_t(I+A_t)\) 时 \(h\) 阶项范至多
\[
               J_0^2(C_{p,T}J_0^4/\sqrt m)^h .
\]
若其中一处用 \(E_t\)，另付 \(C J_0^2 d\)，有至多 \(h\) 个标记位置。任意给定 \(A_0\) 时频率窗内公比最终小于 \(1/2\)。按原序展开，保留一阶，再对独立共轭平均保留二阶。有
\[
 \begin{aligned}
 \hat p_{jk}-\hat Q_{jk}
    &=m^{-1/2}L_{jk}\mathfrak C_{jk}(B^*)+
                   O_{L^p}(C_p e^{-c'J_0^2}/m),\\
 \widehat{p^\circ}_{jk}-\hat Q_{jk}
    &=\frac{L_{jk}\lambda_j\lambda_k}{18m}\|B^*\|^2_{\rm F}I+
                   O_{L^p}(C_p e^{-c'J_0^2}(m^{-3/2}+d)).
                                                                  \tag{MI5}
 \end{aligned}
\]
确实独立共轭平均给归一迹。一次项精确为零。二次项由 MI3 将有序求和改成全平方的一半，再扣对角
\(O(\lambda_j\lambda_k qd^2)\)。MI4 的指数因子使所有固定幂次损失可以吸入 \(e^{-c'J_0^2}\)。在 \(m d=1/(6\beta)\to0\) 下，第二行的误差严格小于主尺度。

## 3　反演及真实 KL

用 [截断 T2](Cutoff.md) 在好外部给任意固定 \(C^r,L^p\) 的 \(m^{-3}\) 尾。取 \(A_0\) 至少为相应单边尾截断常数的两倍。两个边缘也是联合的单边频表，故 \(Q\) 的尾可用两个单边尾加上多项式个低频因子控制。\(B^*\) 有任意固定阶矩界，且 \(B^*-F\to0\) 在所有这些范数成立，见 SY7–8 及 Hölder。\(L_{jk}\to e^{-t_*(\lambda_j+\lambda_k)/2}\) 对固定表示在好外部按原律各有限次均方收敛，由 \(E\bar\delta=O(1/\beta)\) 和单步展开得出。MI4 的一致指数上界容许先截固定次数再送次数至无穷。因此随原场变化的密度有
\[
 \begin{aligned}
 \sqrt m(p-Q)&=\sum_{a,b} F_{ba}\,\partial_a k\otimes\partial_b k+o(1),\\
 m(p^\circ-Q)&=(R/18)\Delta k\otimes\Delta k+o(1) .              \tag{MI6}
 \end{aligned}
\]
误差限制在好外部，在原场 \(L^p\) 中量 \(C^r\) 范数。取 \(\partial_a f(x)=\frac d{ds}f(\exp(se_a)x)|_{s=0}\)，一次 Fourier 矩给负号，两边相乘后为正。\(p\) 与 \(p^\circ\) 均相对两份概率 Haar。

在同一好外部上 \(Q\) 一致远离零，由 [截断的边缘界](Cutoff.md) 或对 \(\tau(1-\bar\delta)\) 用单边反演即得。设 \(P=p\) 或 \(p^\circ\)。对所有 \(x\ge-1\)，
\[
 \big|(1+x)\log(1+x)-x-x^2/2\big|\le C|x|^3
\]
按零点 Taylor、\([-1,-1/2]\) 连续及大 \(x\) 的 \(\log(1+x)\le x\) 即证。故 KL 的二次主项为 \(\tfrac12\int (P-Q)^2/Q\)，均值误差至多相应三阶矩乘常数。分母由上面的一致下端和 \(Q\to k\otimes k\) 替换。利用
\(\int(\partial_a k)(\partial_b k)/k=\delta_{ab} U\)，得 MI1 的两项。

坏外部上用 \(D(p\Vert Q)\le D(p\Vert1)\le\int p^2-1\)。由[高频 S19–22](Smooth.md)，乘坏外部指示后的此上端在原律的期望比 \(m^{-2}\) 小任意固定幂。对半迹和对 \(\mathcal B\) 的条件混合可分别用数据加工和 Jensen，边缘始终为同一份 \(p_1\)。结合 SY2、SY7 即得前两项的期望，\(\chi^2_9\) 的二次矩为 99。第三项先在 MI6 第二行取给 \(\mathcal B\) 的条件平均。系数 \(E[R\mid\mathcal B]\to t_*J\) 由 SY9 在 \(L^1\) 下成立，全矩有界可升至各固定阶，再作同一二次展开。

**非阿贝尔输入和范围。** 此处的 \(Z,Z'\) 是三球上的两只方向，沿各自真实接路插入后再闭合。若在 \(U(1)^3\) 上沿原三份交换群作用重做，对同一批插入的两个方向始终相等。只要共用读数有连续成分，就不能用独立积比较得到有限趋零的 KL。SY6 对两只群元的前缀仍可能成立，但伴随表示恒等，所以 SY7 的中心化对 \(B_t\) 失效。这里使用了真实伴随运输。若在三色高斯外另抽非交换矩阵，已经改变读数。结论只限这一套特意共用输入的局部试验。即使在同一历史 \(\beta a_{\rm lat}\to0,\ 6\beta m a_{\rm lat}\to\ell>0\) 上，SY9 也只使用相距阶 \(\beta\) 的矩形，不能将 MI2 的正系数当作真正的红外衰减或单尺度 32 门槛。共形与固定短周期的限制见 [Gap](Gap.md)。
