# 逐面分配热时的多尺度分界

2026-12-17，EZ1–16。先核对 [EX96–109](../physical-press169/TRIPLE.md) 和 [EX110–118](../physical-press169/FOUR.md)。没有发现足以推翻这两条推导的缺口。下面只用其原输入，重新构造能接受任意宽度权重的试量。全宽度去权和真迹在[四带合成](TABLE.md)，固定宽的对数收益在[小盒重抽](BOX.md)。

## 1　输入和原式核查

按[同史原提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md) 无界支和[共同输入](../physical-stride168/INPUT.md)。四边同长 \(La_{\rm lat}=16u,\ 8\mid L\)，\(X=K_n(1)^2/K_n(2)\to\infty\) 仍在空间 \(u(4,8,32)\) 读。基本 \(SU(2)\)，正边概率 Haar，反边取逆，面半迹 \(\Re P_p\)，
\[
 S=\sum_p(1-\Re P_p),\qquad \rho=Z^{-1}e^{-\beta S},\qquad
 {\cal D}=\beta^{-1/2}d,\qquad H_0={\cal D}^*_\rho{\cal D}.
 \tag{EZ1}
\]
先固定有限物理层、布局和精度，在同史充分晚的外盒取各层充分细的相容格，再增长物理层。保留指定相接口、共同四体积减法、完整 Gauss 迹、电通量、平移标记、首根一份、重数及实际整数步。用 [B1、11、12](../physical-bands140/README.md)、[FO1](../physical-fisher159/README.md) 的硬号 \(A\)，取平移多数 \(I\) 及原点规，未加轴交换。\(D_r(z)\) 收两端皆在最大环距半径 \(r\) 内的正边，\(P_D=E_\rho[\cdot\mid U_{D^c}],\ Q_D=1-P_D\)。

* EX100–102 的权 \(Y\) 必须在本带各切口公共外侧，故作用分解后可只改外热积分。\(l=h\) 的内源例外应先给 \(Z\) 换成 \(1-\pi\)。吸收层中向外的时间键合法，因为两张完整空间片已隔开内外。对一根边，层平均的 Cauchy 再省 \(1/n\)，合热方程的一份共 \(1/n^2\)。EX107 中 \(x^2r(x)^2\le(X/R)\min(x,X/R)\)，且两确定权平方和一，故截断散度配对没有隐含带外损失。
* EX105 的核差只付一次依赖 \(\sum_j B_j\le1\)。EX112 在删去一个带后用三个余带真迹，插入核无须自伴。EX113 外权只用余带，没对硬号掩码求导。EX115 的零端不用 Lipschitz 放大，真端才须三核。EX116–118 的两份表各行至多一项，故差的平方代价是两倍对角，梯度一倍。以上结论没有给出 \(X\) 倍片端误差趋零。
* 不能直接按 EX102 把微分换成一次整盒重抽。以下新分界取得全宽度方差，同时保留导数的对数因子。有限跳步的不同见 EZ3 和[检验](LIMITS.md)。

## 2　一带引理

取中心 \(t_0\)，记 \(b(v)\) 为格点 \(v\) 的时间坐标到它的整数环距。内源 \(J\in\{0,1\}\) 只读 \(b\le i-4\) 的边，点规不变。令 \(B_s\) 收至少一端 \(b<s\) 的边，\(\mathcal A_s=\sigma(U_{B_s^c})\)，\(P_s=E[J\mid\mathcal A_s]\)。在 \(i\le s\le i+w\) 工作，\(i,w\) 为整格步，\(w\) 取 \(64\) 的整次幂且 \(w\asymp L,\ i+w<L/4\)。外权 \(0\le Y\le1\) 只读 \(B_{i+w}^c\)。令
\[
 \epsilon=X^{-1/16},\qquad l=\log((1+\epsilon)/\epsilon)\asymp\log X,
 \qquad a(p)=\frac1l\log\frac{1+\epsilon}{1+\epsilon-p}.
 \tag{EZ2}
\]
取 \(l\ge1\)。\(a(0)=0,\ a(1)=1,\ 0\le a(p)\le p,\ (a')^2=a''/l\)。写 \(D_a(x,y)=a(x)-a(y)-a'(y)(x-y)\)，\(z=\log((1+\epsilon-x)/(1+\epsilon-y))\)。则
\[
 lD_a=e^z-1-z,\qquad
 |a(x)-a(y)|^2\le \frac{C(1+(-z)_+)}{l}D_a(x,y)
                        \le C D_a(x,y).
 \tag{EZ3}
\]
对 \(z\ge0\) 用指数二阶下端，负半轴用 \(e^{-t}-1+t\ge t^2/(2+2t)\)，后式由积分 \(1-e^{-s}\ge s/(1+s)\) 即得。

每档二幂 \(1\le r\le w/4096\)，取极大 \(r\)-分离四维网，网心记 \(z\)，网盒 \(D=D_{2r}(z)\)。给任意 \(\lambda_r\ge0,\ \sum_r\lambda_r\le1\) 与固定小数 \(\eta>0\)，存在型域标量 \(0\le K^\lambda\le1\)，点规不变，只读 \(i-2\le b\le i+w+2\) 的边。下文 \(K_*\) 用平分界、同源及同一个 \(a\)，不依赖 \(\lambda\)。有
\[
 \boxed{\begin{aligned}
 &|K^\lambda-K_*|\le\eta,\qquad
 \operatorname{osc}_{D_R(x)}K^\lambda\le C R/L\quad(R\ge1),\\
 &E_\rho Y |{\cal D}K^\lambda|^2
                  \le C E_\rho(YJ)/(L^2 l),\\
 &\sum_{r,z}\frac{\lambda_r}{r^2}E_\rho Y|Q_D K^\lambda|^2
                  \le C E_\rho(YJ)/L^2 .
 \end{aligned}}\tag{EZ4}
\]
这里对网盒取方差时，要求 \(Y\) 不读可能碰到本带的网盒。一般外权只需把最后一行限于 \(Y\) 不读的网盒。第一行取一切只改该盒的两份场，非本质上确界。还会用到
\[
 K^\lambda\le C(H_0^{\rm av}+K_*),\qquad
 1-K^\lambda\le C(2-H_0^{\rm av}-K_*).
 \tag{EZ5}
\]
\(H_0^{\rm av}\) 是第零级有起伏的平均。两份平均都是在给原场后，平均 \(a\) 作用于内源的真后验。常数允许依赖固定 \(w/L,\eta\)。一张 \(K^\lambda\) 同时对全部上述外权成立。

## 3　不要求一格 Lipschitz 的界面

在单段 \([u,u+d]\subset[i,i+w]\) 用 [CF6–11](../physical-clock160/README.md) 的高度，范围只取 \(r\le d/4096\) 的网。具体取 \(a_d=c_*(d/L)^4\)，对 \(\nu=(r,z,m),\ s_\nu=2^m r\le d,\ m\ge0\)，令 \(\varphi_\nu\) 在半径 \(2r+2\) 球上一，向外经 \(s_\nu\) 格线性降零。\(p_\nu=a_d\lambda_r2^{-8m}\)，\(Y_\nu\) 为独立几何数目的独立均匀 \([0,1]\) 量之和，项数律 \((1-p_\nu)p_\nu^n\)。几何变量与外权 \(Y\) 无关。写
\[
 H(v)=\sum_\nu s_\nu Y_\nu\varphi_\nu(v),\qquad
 A(v)=b(v)-H(v),\quad A_e=\min_{v\in e} A(v),\qquad u<t<u+d/2 .
 \tag{EZ6}
\]
接纳 \(\|H\|_\infty\le d/16\)，取接纳后高度与均匀 \(t\) 的平均。平分界则取 \(H=0\)，在完整段均匀取 \(t\)。

原边 \(A_e\le t\) 在内。任一跨面必有两条相邻内边，故内外都是连续弧。对每面置 \(m_p=\min_{e\in p}A_e,\ M_p=\max_{e\in p}A_e,\ d_p=M_p-m_p\)。跨面在 \(m_p<t<M_p\) 时用
\[
 \theta_p=(t-m_p)/d_p,\qquad
 Z_p=(1-\theta_p)x_p+\theta_p y_p+
       \sqrt{\theta_p(1-\theta_p)/\beta}\,N_p .
 \tag{EZ7}
\]
\(d_p=0\) 时不会插入。内弧积 \(x_p\) 与外弧逆积 \(y_p\) 同起终点，独立标准四维高斯按面给。由 \(|x_p-y_p|^2/2=1-\Re P_p\)，给 \(Z\) 后两侧条件独立。记 \(\pi=E[J\mid Z,U_{\rm out}]=E[J\mid Z]\)，\(G(U)=E_N a(\pi)\)。积分掉噪声后只读跨面边。

**任意两个嵌套状态。** 若所有 \(t-A(v)\) 只增，仍跨界的面上 \(0<\theta_p\le\theta'_p<1\)。吸收中间原边后 \(x'=l_p x r_p,\ y'=l_p y r_p\)，\(l_p,r_p\) 只读旧外场。先令 \(Z^0=l_p Z r_p\)，再按
\[
 Z'=\frac{1-\theta'}{1-\theta}Z^0+
       \frac{\theta'-\theta}{1-\theta}y'
      +\sqrt{\frac{(\theta'-\theta)(1-\theta')}{\beta(1-\theta)}}\,N' .
 \tag{EZ8}
\]
给原场的均值和方差恰为新桥，等时也成立。新出现的跨面全由旧外边和新噪声生成。新外场是旧外场的一部分。因此新数据可由旧数据再加独立随机数生成，\(E[\pi\mid Z',U'_{\rm out}]=\pi'\)。下文所有段端均为整数。若一面含 \(B_u\) 的边，其四顶点皆有 \(b\le u\)，不会跨界。中间数据可由 \(\mathcal A_u\) 加噪声生成，内边全属 \(B_{u+d}\)，故中间数据包含 \(\mathcal A_{u+d}\)。这给两端真预测与中间桥同一条件收缩次序。特别
\[
 E_\rho Y |G-G'|^2\le C E\,Y D_a(\pi,\pi')
               =C E\,Y[a(\pi)-a(\pi')] .
 \tag{EZ9}
\]
第一步先给原场作耦合 Jensen。相等号处只说去掉线性项的等式。旧外权若还读新内侧，这一步不适用。

**逐面热方程。** 对固定高度，在不跨过任一 \(A_e\) 的开区间，固定每张面的两弧。内热卷积 \(u_t\) 及带源版 \(u_{t,J}\) 满足 \(2\beta\partial_t u_t=\sum_p d_p^{-1}\Delta_{Z_p}u_t\)，外侧先乘 \(Y\) 后满足反向式，商 \(\pi=u_{t,J}/u_t\)。如 [EX102](../physical-press169/TRIPLE.md) 分部得
\[
 -2\partial_t E\,Y a(\pi)
   =l\,E\,Y\sum_{p:\,m_p<t<M_p}
           \frac{|\nabla_{Z_p}a(\pi)|^2}{\beta d_p}.
 \tag{EZ10}
\]
在开区间的闭内段分部由高斯尾及条件矩保证。各开段端点间按 EZ8、条件 Jensen 单调衔接，只需上界。记
\(\Delta_{u,d}(Y)=E_\rho Y[a(P_u)-a(P_{u+d})]\ge0\)。
对任一接纳高度，右端在该段积分至多 \(2\Delta_{u,d}(Y)\)。平分界相同。给一根原边 \(e\)，先按 \(p\ni e\)、高度、\(t\)、噪声用 Cauchy，因弧积的逐边导数范数至多一，第一因子至多
\(\sum_{p\ni e}E^+\int_{m_p}^{M_p}d_p\,dt=\sum_{p\ni e}E^+d_p^2\le C\)；
第二因子取 EZ10 的 \(1/d_p\)。这个平方矩来自 CF10 在一格球的界。令 \(h\) 为本段 \(G\) 的平均，则
\[
 E_\rho Y|{\cal D}h|^2\le C\Delta_{u,d}(Y)/(l d^2).
 \tag{EZ11}
\]
每面只计四次。先截各面两端及零长时段，再在型域取弱极限，未加权界提供紧性，带权平方下半连续。没有把高度的最大格差当作常数，也没有在 EZ11 留额外的 \(\beta\)。

## 4　跳一次收整盒

按 \(s_\nu\) 递减排，令 \(v_\nu=2^{-1-n_\nu}\)，其中 \(n_\nu\) 数此前活动且与其支撑球相交的项。支撑半径至多 \(5s_\nu\)。因此 [CF7–11](../physical-clock160/README.md) 的证明适用，把 CF11 的计数半径常数增到 16。特别接纳率至少一半，任一半径 \(r\) 盒的 \(1+\operatorname{osc}H/r\) 有任意固定阶矩，局部重叠数有任意固定指数矩。为核对统一性，每个网在半径 \(16s_\nu\) 内至多 \(C2^{4m}\) 项，乘 \(p_\nu\) 求和至多 \(Ca_d\)。大档用局部和，小档用 \(C(r/s)^4\) 个球的最大值乘 \(s/r\) 后求和。全格八次矩给 \(\|\|H\|_\infty\|_8\le C a_d^{1/8}\sum_{s\le d}s(L/s)^{1/2}\le Cc_*^{1/8}d\)。

把顶点参数 \(t-A(v)\) 逐点截在 \([u+\xi-b(v),u+d-\xi-b(v)]\) 后定义势 \(m=-E\,Y a(\pi)\)，其中 \(0<\xi<1/4\)。顶点参数有零时可用共同参数从右趋近的单侧极限。按 EZ8，势对各参数单增，范围至多 \(\Delta_{u,d}(Y)\)。按 CF7 的均匀末项积分和 CF8 有
\[
 \sum_\nu\frac{p_\nu}{s_\nu}E\int_u^{u+d/2}
       v_\nu[m(t,Y_\cdot+\mathbf e_\nu)-m(t,Y_\cdot)]\,dt
 \ \le\ \Delta_{u,d}(Y).
 \tag{EZ12}
\]
此处 \(Y_\cdot\) 表示整组高度变量，势含外权积分。对被截函数用非负光滑小核卷积，再复合未截参数，\(\sum_\nu{\bf1}_{Y_\nu>0}(v_\nu/s_\nu)\partial_{Y_\nu}m\le\partial_t m\)。对末项积分，积 \(t\)，再让卷积半径趋零。沿共同 \(t\) 方向单调，卷积在几乎每个 \(t\) 处由两侧极限夹住。在下述接纳且被选的项，只需 \(t>u+\xi\)，跃后仍严格低于上截点。其余增量非负可舍。令 \(\xi\downarrow0\) 即可，全程用未限制几何律。

若网盒 \(D_{2r}(z)\) 读到跨面，\(t\) 落在半径 \(2r+2\) 球的顶点 \(A\) 极值之间，时长至多 \(Cr Z,\ Z=1+\operatorname{osc}_{2r+2}H/r\)。在 \(\nu=(r,z,m)\) 中取最小档使 \(s_\nu\ge 10r+\operatorname{osc}_{2r+2}H\)。由接纳，\(s_\nu<d/4\)，上截点有余量。把 \(Y_\nu\) 加一，整个球入内，新 \(G'\) 不读 \(D\)。在 \(Y\) 不读该网盒时，\(E_\rho Y|Q_DG|^2\) 至多 EZ9。对平均后的 \(Q_D h\) 用 Cauchy，一因子为
\[
 E\int {\bf1}_{\rm 接纳、碰到}\frac{s_\nu}{p_\nu v_\nu}\,dt
       \le C r^2/(a_d\lambda_r).
\]
因 \(s_\nu/r\le C Z\)，局部矩收 \(Z^{10}/v_\nu\)。另一因子带 \(p_\nu v_\nu/s_\nu\)，放大到 EZ12。每个 \(\nu\) 对应一个网盒，故
\[
 \sum_{r\le d/4096,z}\frac{\lambda_r}{r^2}E_\rho Y |Q_D h|^2
        \le C \Delta_{u,d}(Y)/(a_d d^2).
 \tag{EZ13}
\]
任意半径 \(R\) 的盒按碰到时长有 \(\operatorname{osc}_{D_R(x)} h\le\min(1,CR/d)\)，平分界亦然。EZ12 的势须按全部外权共用，不能给每个网心重付一次。


## 5　分级截取，控制每一列的共同参照

令 \(N_n=64^n,\ d_n=w/N_n\)，在首个 \(d_{n_*}<4096\) 处停。把 \([i,i+w]\) 等分成 \(N_n\) 段。\(n<n_*\) 时每段取 §3–4 的有起伏平均 \(h_k\)，记平分界平均为 \(h^*_k\)，令 \(H_n^{\rm av}=N_n^{-1}\sum_k h_k\)。所有级的 \(N_n^{-1}\sum_k h^*_k\) 都是同一 \(K_*\)。设 \(H_{n_*}^{\rm av}=K_*,\ K_{n_*}=K_*\)，倒推
\[
 \delta_n=\delta_*4^{-n},\quad 0<\delta_*=\min(\eta/2,1/8),\qquad
 K_n=\operatorname{med}(K_{n+1}-\delta_n,H_n^{\rm av},K_{n+1}+\delta_n),
 \qquad K^\lambda=K_0 .
 \tag{EZ14}
\]
由 \(\sum_n\delta_n\le\eta\) 得逐点参照差。若第 \(n\) 步严格截取，必有
\(\mathcal E_n=\{|H_n^{\rm av}-K_*|>\delta_n/2\}\)，因以后各级总允许差为 \(\delta_n/3\)。在第零步若没截取直接等于 \(H_0^{\rm av}\)，若截取则 \(H_0^{\rm av}+K_*,2-H_0^{\rm av}-K_*\) 均大于 \(\delta_*/2\)，给出 EZ5。每级在一个 \(R\) 盒至多碰到 \(C(1+R/d_n)\) 段，乘每段振幅差再均分得到 \(CR/w\)。中位数对最大范数收缩，倒推不积累常数。

**非线性预测的条件尾。** 固定 \(n<n_*\)，略去级标，记 \(X_k=h_k-h^*_k\)。沿段号递减看递增的外场信息。对第 \(k\) 段 \([u,u+d]\)，记 \(E_o=E[\cdot\mid\mathcal A_{u+d}],\ R_i=a(P_u),\ R_o=a(P_{u+d})\)。\(X_k\) 可用 \(\mathcal A_u\) 读取。由 EZ8 后的条件次序，
\[
 R_o\le E_o h_k,\ E_o h^*_k\le E_o R_i,\qquad
 |E_o X_k|\le E_oR_i-R_o,\qquad
 E_o X_k^2\le4(E_o R_i^2-R_o^2).
\]
第一组两个条件均值均在该闭区间内。最后一步各减 \(R_o\)，先用 \(E_o h_k^2\le E_o R_i^2\) 及平界同式，再用下端。两份变换后的平均之差通常没有条件均值零。

对任何连续段集的和 \(S'\)，记该段集最外端为 \(o'\)，\(t_n=N_n\delta_n/8,\ q_n=C_\eta e^{-cN_n\delta_n^2}\)。有
\[
 \Pr(|S'|\ge t_n\mid\mathcal A_{o'})
    \le q_n,\qquad
 \Pr(|S'|\ge t_n\mid\mathcal A_{o'})
    \le q_n P_{o'} .
 \tag{EZ15}
\]
事实上去均值部分为有界鞅差和。条件漂移总绝对值至多
\(\sum (E_oR_i-R_o)\le 1+\big|\sum(R_i-E_oR_i)\big|\)，右端又是有界鞅差和加一。由条件指数矩或逐步 Hoeffding 界，任意后续段和在阈值 \(t_n/4\) 有第一式同阶尾。按上面的二阶式望远镜，
\(E[\sum X_k^2\mid\mathcal A_{o'}]\le4P_{o'}\)。
在部分和首次达到模 \(t_n/2\) 处停，达到概率至多 \(16N_n P_{o'}/t_n^2\)。当 \(t_n\ge4\) 时至多超出一，剩余段还须走 \(t_n/4\)。在停处用前一条件尾；当 \(t_n<4\) 只用二阶界。因 \(N_n\delta_n^2=\delta_*^2 4^n\)，放大固定常数即得 EZ15，且 \(\sum_n N_n^p q_n<\infty\) 对每个固定 \(p\) 成立。于是 \(E_\rho Y{\bf1}_{\mathcal E_n}\le q_n E_\rho YJ\)。

## 6　两侧条件化同时支付梯度和网盒

沿 EZ14 求弱导数，模平方上端为各级 \(|{\cal D}H_n^{\rm av}|^2\) 的和，第零级照付，第 \(n\ge1\) 级只在 \(\mathcal E_{n-1}\) 上付。等号水平集上的弱导数相同。对网盒条件独立两场 \(U,V\) 的差完全同理，限制事件改为 \(\mathcal E_{n-1}(U)\cup\mathcal E_{n-1}(V)\)，按对称只核一根。若 \(r>d_n/4096\)，直接付一，按网心数 \(C(L/r)^4\) 及 EZ15，第 \(n\ge1\) 级加权总费用至多 \(C q_{n-1}L^4 d_n^{-6} E_\rho YJ\)。零级没有这种盒。

余下各档和梯度，对每根原边或每只网盒，至多固定个段 \(k\) 有贡献。故用 \(C/N_n^2\) 乘单段平方和。无限制时 EZ11、13 及 \(\sum_k\Delta_{u,d}(Y)\le E_\rho YJ\) 足够处理零级。末级只需平分界的 EZ11 处理梯度。对 \(n\ge1\)，如 [CF21–25](../physical-clock160/README.md) 取包含该段的父段，删去它及其两邻段。若发生 \(\mathcal E_{n-1}\)，余下更内侧或更外侧的父级段和有模至少 \(t_{n-1}\)，除固定有限个小 \(n\) 外成立。小 \(n\) 用无限制式并增大常数。

* 外侧事件 \(A^+\) 只读本段的外场，且不读任何可能碰到本段的上述网盒。对本段用 \(Y{\bf1}_{A^+}\) 替换 \(Y\)。由 EZ15 和塔式，\(\Delta_{u,d}(Y{\bf1}_{A^+})\le E_\rho Y{\bf1}_{A^+}\le q_{n-1}E_\rho YJ\)。对各段合计至多另添 \(N_n\)。
* 内侧事件 \(A^-\) 给 \(\mathcal A_{u-d}\) 后概率至多 \(q_{n-1}\)。这是因内侧段最外端至多 \(u-64d\)。本段梯度只读跨面边，给 \(U\) 对 \(V\) 积分的差平方只另需网盒及其一层共面外邻，均可用 \(\mathcal A_{u-d}\) 读取。末级 \(d_{n_*}=64\) 也有余量。故把 \(q_{n-1}\) 乘在无限制式上即可。

写 \(N=N_n,\ d=d_n\)，则对 \(n\ge1\)，梯度与小网盒的两项费用分别至多
\[
 C E_\rho YJ\ \frac{(1+N)q_{n-1}}{N^2d^2}
                  \left(\frac1l,\ \frac1{a_d}\right).
 \tag{EZ16}
\]
由 \(Nd=w,\ a_d^{-1}\le C N^4\) 及 EZ15 可求和，得 EZ4。这里不需要将未加权梯度或网盒方差乘以稀有事件的无条件概率。

