# 第 200 轮　薄室的正谱、四道短缝和两道纯磁截口

2026-12-21。诺特，式号 NTR。接[本轮原史](../physical-memory200/INPUT.md)、[PA34–49](../physical-pairing199/README.md)、[NRX108–123](../physical-response199/README.md)、[ESL67–96](../physical-slices199/README.md) 和 [NPU72–78](../physical-pulse198/README.md)。下端均以 PA2 可辨子列为前提。

**最短的局部检验见第十五节。** 在 ESL93 时间规的四个短缺口分别预填空间边。一道一道换回实得值。每次只看离本缝向室内一步的空间边，按该缝的运动方向投影。把固定实得中截面和放开中截面的两份均值相减，沿端值变化积分再乘 \(\beta\)。除指数小的例外，任何顺序下总有一步达到 \(d/4\asymp U^2\)，见 NTR127。若直接用原耦合量一次条件方差，四缝联合路径长度至少 \(\pi-o(1)\)，见 NTR126。两者都不需要外核。

**两张不同的正谱表。** 第十二节 NTR97–105 用在实际条件信息高的两栏，包括上述四缝和中截面。先给一栏作条件平均，再从自伴表取正根。允许按整根任意删样本。第十六节 NTR130–134 直接用 PA49 原来的一条及其两端，保留共墙转移，只对删后实际联合上的换配表取正根，不假定单条两端信息高。两式都把大根压到对数。第十、十一节的截面扩散与这两张表分开使用。

**只读磁面的一种做法。** 取一条固定横长、时间高 \(b\asymp U^{-1/3}\) 的真条，\(U=\log W\)。在时间规中给上下底。在离条心两种固定横距的地方，各只读横跨截口的空间磁面的一条边、同起终点的另三条边，两路径的四元数相加乘 \(\sqrt\beta\)。每一截口含左右两侧。给这两列量各加独立单位高斯噪声，实得的条件信息密度至少 \(d-O(U)\)，\(d\asymp U^2\)。报告不含原来的左、中、右三张短截面。实际取根仍用同一条原律。

* **不加观测噪声。** NTR73–90 另给一条直接的真 Wilson 必要条件。只改一个中截面的参考律，测真实两侧空间磁钉的条件均值差。它的平方必须支付该截面扩散的第 \(\lfloor e^{d-2U}\rfloor+1\) 根。可用同一开条上的两端混合导数，或直接取真边缘下两份协方差之差。允许同时看两端和中截面再删，只多付截幅的实际梯度。
* **只作开条积分。** NTR16–21 只算两个局部磁响应向量之差。给同一真根，在内截口施加同一线性源，外截口分别给实得源和零源。将均值差先平方再积分，真根上必须达到 \(2d-o(d)\)，失守率 \(Ce^{-cU}\)。可用相隔固定距离的两处混合二阶变分替代向量差。无需外核、真边缘或配分比。
* **两道都只给实际读数。** NTR22–27、41–55 检验真实后验中的磁面协方差。取其 Hilbert–Schmidt 平方，对两份观测强度从零积到一，记作 \(H\)。裸均值至少 \(2d-o(d)\) 还不够排除稀有点买单。这里另证在真路径的趋一概率上 \(H\ge(1/2-o(1))\log d\)。给响应在一条参数轴上的分布加一次相对熵后，量级可回到 \(d\)，低尾有 NTR47。这两种检验也都有只用一根静态真场而积去辅助噪声的版本。
* **删掉信号和样本。** NTR28–40 可先把两列中任意预定的部分信号公开，只算余部的磁协方差。费用按两列在同一根上的联合协方差付半个对数行列式。还可按整根任意删减，再按删后律计算。若坚持在原后验上计算，NTR56–61 给另一种真实删减的收费。公共底、删后律和测量噪声分开记账。

上述均为必要条件。没有取得足以排掉四维 \(SU(2)\) 可辨支的统一物理上端。第八节给自由非紧场的相反上端和一个只验零源会失效的有限反例。

## 一　同一薄室上的出发点

沿[普通 S1](../physical-stride168/INPUT.md)全尾、同一裸史、指定相和共同四体积扣除。基本表示 \(SU(2)\)，正边取概率 Haar，反边取逆，正基本面各计一次，\(\Re\) 取半迹。用 \(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\) 的首根归零 Gauss 全热迹 \(K_n\)，保留全部重数、真实整数动量和通量。工作方圆四周 \(L a_{\rm lat}=16u_n\)，周长记一。采用 [NCX1](../physical-central195/README.md) 的时间规条件。
\[
 dP=Z^{-1}e^{\beta\sum_p\Re U_p}\prod_e dU_e,\qquad
 0<\beta=O(\log L),\qquad
 X_*=\frac{K_n(1)^2}{K_n(2)}\to\infty,\quad
 X_*\left[\frac{K_n(1)K_n(3)}{K_n(2)^2}-1\right]=O(1).
 \tag{NTR1}
\]
每个有限物理前缀先定布局、阈值、公倍数和取整余量，再选充分晚外盒及充分细的相容偶格。先依原史加细和扩盒，最后增长物理层。全用真整步。以下参数 \(t,s\in[0,1]\) 是观测强度，不是物理热时间或物理转移的分数幂。

保留两片原号 \(I=F_t(Z_0,Z_{1/8})\)，给号真律 \(P_i=P(\cdot\mid I=i)\)，平坦空间中心 \(h\)，在固定号上为零的对称真实一次权 \(a_i=a_{hi}\ge0\)，\(\sum a_i^2\le C\)。先去小先验号、常数个例外号和伙伴。\(Y_0\) 在两原片之间留固定余量，时间和 \(x\) 投影宽各严格小于 \(1/16\)，另两周 \(y,z\) 绕满。事件上确界定义 TV。固定 \(\delta>0\)，沿附加子列
\[
 \begin{gathered}
 S_\delta=\{i:\operatorname{TV}(P_i^{Y_0},P_{hi}^{Y_0})\ge\delta\},
 \quad W=\sum_{i\in S_\delta}a_i\to\infty,\quad U=\log W,\quad
 \pi_i=a_i{\bf1}_{S_\delta}/W,\qquad \Sigma=\sum_i\pi_iP_i,\\
 d=\frac{\delta\lfloor\kappa U\rfloor U}{25600}=t_*/5,\qquad
 b=H_0U^{-1/3},\quad n_b=bL+O(1),\qquad 2r=a/5 .
 \end{gathered}
 \tag{NTR2}
\]
按 ESL67 取 \(\kappa>0,a>0\) 固定充分小，\(H_0\) 固定充分大。真条为时间 \([0,b]\)、横向 \([-r,r]\) 乘两整周，平移到指定位置。按 ESL84 在整条或全空间短段上取时间规。以 \(\zeta\) 表条上所需的场，\(w\) 为规变后上下底空间边，\(B=(l,r')\) 为左右两个短截面的私有横边，\(u\) 为中央截面私有横边。私有边只沿 \(y,z\)，时间严格在两底之间。写 \(p\) 为这条的 \(\Sigma\) 真律。给 \(w,B\) 后，内部空间边的密度正比于
\[
 \exp\left\{
 \beta\sum_{j=0}^{n_b-1}\sum_e \mathbf u_{e,j}\cdot\mathbf u_{e,j+1}
 +\beta\sum_{j=0}^{n_b}\sum_{p_0\ {\rm 空间面}}\Re U_{p_0,j}
 \right\}.
 \tag{NTR3}
\]
点取实四元数内积，面保留有序乘积。两侧界面已给的纯边界项可整体移出。按 ESL86 取真预测，得
\[
 {\mathbb P}\{\imath_p(u:B\mid w)<d\}\le Ce^{-cU},\qquad
 \imath_p(u:B\mid w)=\log\frac{p(u\mid B,w)}{p(u\mid w)} .
 \tag{NTR4}
\]

**对输入的核查。** 对每个时间直列从底取 \(h_0=1,\ h_{j+1}=h_jU_{t,j}\)。空间键两端分别乘 \(h_j\) 及另一端的逆，顶片也动。给整段时间键时这在内部逐边保 Haar，作用恰是 NTR3。未给内部空间边时，整列有 \(n_b\gg(1+\beta)\log L\) 个互不共面的私有时间键。NCX5–7 在其它列给定后仍能约束列积，逐列取条件平均，联合相对误差可小至 \(e^{\pm L^{-10}}\)。给列积的逐边分解靠内部点规。这个近均匀步骤用于 ESL52 的分母，NTR3 本身来自换元。没有同时钉中间横边再让原时间键独立。PA34 把未给列在积分中设成单位元时固定原顶片，和此处变换真顶片的做法有别。

ESL70、77 的四处从内端到中截面再到外端的真链先给全部公共资料。给两端后是四个本条核的积。中截面对两端的实得信息等于两端信息加两项条件信息。两次条件负尾及换成四个本条预测扣 \(3U\)。于是四处的对数和至少 \(t_*-8U\) 除指数小。每处都低于 \(d\) 则违反此式。四条按 ESL67 错开，放开公共资料后按 ESL73 在给同号时作积比较，再取四次方根。时间规只读本条，故成立。不能把给四条共墙后的实际四处当作独立。也可从 ESL89–90 的两张常距完整真片按全空间短桥起步，使用该实验自己的 \(p\)。以下每条定理只用 NTR3、4 和相应共同底。额外另取的独立真号、单独重抽顶片或普通圆无权底都未获许可。

## 二　两道纯空间磁面

取两种预定横距 \(r/4,3r/4\)，左右各开两道格间截口。可在两侧分别挪动固定小幅，保留各个固定正隙。内两道合称第一口，外两道合称第二口。每口只看时间 \(1,\ldots,n_b-1\) 的 \(xy,xz\) 空间面，每面跨本口一个 \(x\) 格。

沿由内到外的 \(x\) 方向写每面。内侧的横边为 \(P_e\)，从其起点沿外向 \(x\) 边、外侧同向横边、末端 \(x\) 边的逆组成 \(Q_e\)。左口的外向边须按实际方向反读。于是
\[
 \Re U_p=P_e\cdot Q_e,\qquad
 F=(\sqrt\beta(P_e+Q_e))_{\rm 第一口},\qquad
 G=(\sqrt\beta(P_e+Q_e))_{\rm 第二口}.
 \tag{NTR5}
\]
每列有 \(4(n_b-1)L^2\) 个四元数，包含两侧，另乘四才是实维数。两条路径在两端同时受同一个点规作用。标准高斯和内积对该变换不变。不能把不同根的原场未经框架处理就相加。

### 2.1　公共底不动时逐口分隔

给整根场，以两份独立标准实布朗运动读
\[
        X_t=tF+W_t^1,\qquad Y_s=sG+W_s^2,\qquad X=X_1,\quad Y=Y_1.
 \tag{NTR6}
\]
路径只在证明和可选的路径检验中用。给 \(w\) 后，直到两时刻的全部记录由终值充分统计。真实后验等于原 \(p(d\zeta\mid w)\) 乘
\[
  \exp\{X_t\cdot F-t|F|^2/2+Y_s\cdot G-s|G|^2/2\}
 \quad\text{再归一。} \tag{NTR7}
\]
这由高斯增量密度连乘或终点给定后只余独立标准布朗桥得到。一个受观测的第一口面在对数作用中变为
\[
 \beta P_e\cdot Q_e+\sqrt\beta(X_t)_e\cdot(P_e+Q_e)
                     -t\beta |P_e+Q_e|^2/2
 =(1-t)\beta P_e\cdot Q_e+\sqrt\beta(X_t)_e\cdot(P_e+Q_e)-t\beta .
 \tag{NTR8}
\]
第二口同式。没有负的混合耦合。把横跨口的全部 \(x\) 向空间边列分到外侧，NTR3 的逐时边链不跨口。\(yz\) 面与不跨口的 \(xy,xz\) 面都只用同侧变量，两底已给。强度一时 NTR8 的两项线性源分别只用内外变量。两口均给到一，给 \(X,Y,w\) 后真条分为三个互相独立的区域，最外两段可由真实外权任意耦合。特别地，给 \(w\) 有链
\[
                   u\longrightarrow X\longrightarrow Y\longrightarrow B.
 \tag{NTR9}
\]
在该链上 \(\imath(X:B)=\imath(u:B)+\imath(X:B\mid u)\)，再把 \(B\) 换到 \(Y\) 获得 \(\imath(X:Y)=\imath(X:B)+\imath(X:Y\mid B)\)。公共底始终给定。任一条件信息小于 \(-v\) 的概率至多 \(e^{-v}\)，因为在真实条件联合律下取逆似然的均值至多一。故
\[
          {\mathbb P}\{L<d-2U\}\le Ce^{-cU},\qquad
          L=\imath(X:Y\mid w).
 \tag{NTR10}
\]
这把原端片和中央截面全从读数中去掉。要生成样本，仍按 NTR2 抽同一根原场，在同一 \(w\) 上读两口。

### 2.2　为什么后面只用磁面

写 \({\cal Z}_{ts}(x,y)\) 为 NTR7 在公参给定后的积分，\(a,b_1,C\) 依次表示两份后验均值与矩阵。下标 \(b_1\) 不指薄室高度。
\[
 a_{ts}=\partial_x\log{\cal Z}_{ts}=E(F\mid X_t,Y_s,w),\qquad
 b_{1,ts}=\partial_y\log{\cal Z}_{ts}=E(G\mid X_t,Y_s,w),\qquad
 C_{ts}=\partial_x\partial_y\log{\cal Z}_{ts}=\operatorname{Cov}(F,G\mid X_t,Y_s,w).
 \tag{NTR11}
\]
导数在实得 \(x=X_t,y=Y_s\) 上算。各格紧致，逐格可求导。协方差含全部路径和的交叉，不能只算同类边的两项。\(s=1\) 时所有 \(a_{t1}\) 和 \(C_{t1}\) 只需第二口以内的开条积分。具体地，最外部分从 \({\cal Z}_{t1}\) 提出与 \(x\) 无关的正因子，第二口只余 \(\sqrt\beta\,y\cdot P_{\rm 外口}\)。对 \(s<1\)，这个结论通常失效。后文用到两参数全方形时始终用真实外权。

## 三　一根真条和一只开条的向量差

给 \(w\) 后选一份预定的参考信号分布 \(Q\)，只需是有界向量 \(F'\) 的概率律，加与 NTR6 相同的独立高斯。可以用把第二口源填为 \(y_0(w)=0\) 的内部开条，或给任意预定的 \(y_0\)。在同一 \(X_t\) 上取
\[
  m_t(X_t)=E_Q(F'\mid tF'+W_t^1=X_t),\qquad
  D_t=a_{t1}-m_t(X_t),\qquad A_Q=\int_0^1 |D_t|^2\,dt.
 \tag{NTR12}
\]
本节还容许随机预填，给 \(w\) 后与主根及新增噪声独立，照实把种子给两边。以 \(q_X\) 表相应参考的终点密度。由 NTR10 再付一次真实 \(p(X\mid w)/q_X(X)\) 的负尾，
\[
 {\mathbb P}\{L_Q<d-3U\}\le Ce^{-cU},\qquad
 L_Q=\log\frac{p(X\mid Y,w)}{q_X(X)} .
 \tag{NTR13}
\]

### 3.1　给定一侧实测值的恒等式

在给 \(w,Y\) 后的 \(X\) 观测过滤中，
\[
 d\widetilde X_t=dX_t-a_{t1}dt,\qquad
 L_Q=\int_0^1 D_t\cdot d\widetilde X_t+\frac12 A_Q .
 \tag{NTR14}
\]
第一式给标准创新布朗运动。给过去条件平均时，增量漂移恰为信号的条件平均，减去后为连续鞅，二次变差为单位阵乘时间。也可直接用齐次指数检验其条件特征函数。第二式逐格验证如下。任意先验 \(\mu\) 的终值相对标准布朗终值的密度为 \(f_\mu(t,x)=\int e^{x\cdot v-t|v|^2/2}d\mu(v)\)。它满足反向热方程，故
\[
 \left(\partial_t+\tfrac12\Delta_x\right)\log f_\mu
       =-\tfrac12|\nabla\log f_\mu|^2,\qquad
 \nabla\log f_\mu(t,X_t)=E_\mu(v\mid X_t).
 \tag{NTR15}
\]
把给 \(Y\) 的真信号先验与参考先验相减，代入 \(dX_t=a_{t1}dt+d\widetilde X_t\) 即得。没有将参考密度当成实际漂移。

若 \(0<\ell<2h\)，则鞅指数给
\[
 {\mathbb P}\{L_Q\ge h,\ A_Q\le2h-\ell\}\le
       \exp[-\ell^2/(16h)] .
 \tag{NTR16}
\]
在该事件上鞅末值至少 \(\ell/2\)，变差不超过 \(2h\)，取指数参数 \(\ell/(4h)\)。每格信号有界，正局部鞅的均值上端一也足够。取 \(h=d-3U\)，\(\ell=4\sqrt{hU}\)，有
\[
 \boxed{\qquad
 {\mathbb P}\{A_Q< 2(d-3U)-4\sqrt{(d-3U)U}\}\le Ce^{-cU}.
 \qquad} \tag{NTR17}
\]
这是真根的读数，不必先对所有根取期望。允许在 \(e^{o(U)}\) 个预定规则中选最小者。若在内口把 \(P_e,Q_e\) 的系数分别改成 \(c_e\sqrt\beta,c_e^{-1}\sqrt\beta\)，\(c_e>0\) 依公共资料预定，则 NTR8 的混合项仍为 \((1-t)\beta P_e\cdot Q_e\)，余常数改成 \(-t\beta(c_e^2+c_e^{-2})/2\)。外口也允许同样改变。不能在同一个检验中只从路径和中任删一臂。

### 3.2　混合二阶变分，不算配分比

令 \(a_{t1}(x,y)\) 及 \(C_{t1}(x,y)\) 表 NTR11 作为源的函数。取 \(Q\) 为给 \(Y=y_0,w\) 的信号律，它由上节的开条定义，所有 \(y_0\) 皆可。则
\[
 \begin{aligned}
 D_t&=a_{t1}(X_t,Y)-a_{t1}(X_t,y_0)\\
    &=\int_0^1 C_{t1}(X_t,y_0+v(Y-y_0))(Y-y_0)\,dv,\\
 C_{t1}(x,y)&=\sqrt\beta\,
    \operatorname{Cov}_{\rm 内开条;\,x,y}(F,P_{\rm 外口}) .
 \end{aligned}
 \tag{NTR18}
\]
最后一式写对称系数。这里先在 \(v\) 和所有源方向上相加，后取平方。两组磁面间横距 \(r/2\) 减取整。协方差不含直接接触项。真实外源和零源都合法，但不需要对一切可能的外源成立，只在指定的真根及噪声底上检验。若仅做一个预定开条的计算，直接用首行。

可以把新增噪声全部积掉。给原根 \(\zeta\)，以 \(N,N'\) 表独立标准实高斯，
\[
 {\cal A}_{y_0}(\zeta)=\int_0^1 E_{N,N'}\left|
 a_{t1}(tF+\sqrt tN,G+N')-a_{t1}(tF+\sqrt tN,y_0)\right|^2dt.
 \tag{NTR19}
\]
它就是 \(E(A_Q\mid\zeta)\)。若 NTR17 的右端为 \(\epsilon\)，在除去至多 \(\sqrt\epsilon\) 的原根后，给本根的低概率至多 \(\sqrt\epsilon\)。故
\[
 {\mathbb P}_\Sigma\{{\cal A}_{y_0}<2d-O(\sqrt{dU}+U)\}
         \le Ce^{-cU}.
 \tag{NTR20}
\]
这里以及下文的 \(d-O(\cdot)\) 表有可固定的正扣除常数。也可完全避免无界平均，用 \(h=d-3U\) 和
\[
 {\cal B}_Q(\zeta)=E\left[\left.
      \min\left(1,\frac{A_Q}{\,2h-4\sqrt{hU}\,}\right)\right|\zeta\right],
 \qquad E_\Sigma(1-{\cal B}_Q)\le Ce^{-cU}.
 \tag{NTR21}
\]
此时对整条观测路径只截一次，不能先把每个 \(t\) 的读数截成一再积分。为计算 NTR19 不需储存一整条辅助路径。由 NTR20，在固定正质量的根上只要对一个这样的 \(y_0\) 有 \(o(b^{-6})\) 上端，就排除 NTR2。还可用一只给 \(w\) 后独立重取的真实 \(Y'\) 作 \(y_0\)。两根须共用上下底。

## 四　真实后验的两道磁面协方差

选 \(Q\) 为 \(F\mid w\) 的实际先验，故 \(m_t=a_{t0}\)。记
\[
 D_t=a_{t1}-a_{t0},\qquad A=\int_0^1 |D_t|^2dt,\qquad
 c_{ts}^2=\|C_{ts}\|_{\rm HS}^2,\qquad H_t=\int_0^1 c_{ts}^2\,ds,\quad
 H=\int_0^1 H_t\,dt .
 \tag{NTR22}
\]
记号 \(H\) 只在本文指此非负积分。\(s,t\) 的实际路径来自同一根 NTR6。给 \(w,X_t\) 后，\(\widetilde Y^{(t)}_s=Y_s-\int_0^s b_{1,tv}\,dv\) 是本过滤的创新布朗运动，且
\[
                 d_s a_{ts}=C_{ts}d\widetilde Y^{(t)}_s .
 \tag{NTR23}
\]
确实分子用 \(F\) 插入 NTR7，分子分母都被 \(s\) 的反向热算子消去。商的漂移为 \(-C_{ts}b_{1,ts}\)，导数为 \(C_{ts}\)。因此
\[
 \boxed{\quad 2 I_p(X:Y\mid w)=E(A\mid w)=E(H\mid w).\quad}
 \tag{NTR24}
\]
这里 \(I_p\) 取逐个 \(w\) 的条件均值。首式用 NTR14，次式先在给 \(X_t,w\) 后对 NTR23 用等距再积分。也可交换两轴。若用静态积分，把 NTR22 中两观测分别换为 \(tF+\sqrt tN,\ sG+\sqrt sN'\)，再对两噪声积分。如此得到 \(E(H\mid\zeta)\)，在全部原根取平均仍是 NTR24。联合参数路径的低尾不能单凭各自的一时边缘来算。

令 \(\varepsilon(w)=p\{L<d-2U\mid w\}\)。NTR10 和条件负尾给
\[
 p_w\{\varepsilon(w)>e^{-c_0U}\}\le Ce^{-c_0 U},\qquad
 E(H\mid w)\ge 2(d-2U)(1-\varepsilon(w))-2
 \tag{NTR25}
\]
对充分小 \(c_0>0\) 成立。更重要的是
\[
                 {\mathbb P}\{A<d\}\le Ce^{-cU}.
 \tag{NTR26}
\]
它直接来自 NTR17。NTR24 只给均值恒等式。NTR23 里的布朗运动依 \(t\) 改变，通常不能把 \(A\) 当作一个共同鞅的平方、把 \(H\) 当作它的变差就取路径尾。

若要只验一处给定的 \(w\)，可以用 NTR24；若筛掉极端根，再取少量实验，以下几节给出不同强度的读法。在任何固定正质量的 \(\zeta\) 集上，以下任一原响应上端都足以排除 NTR2，
\[
 {\cal A}_{0}(\zeta)=o(U^2),\qquad
 E({\cal T}_\omega\mid\zeta)=o(U^2),\qquad
 E(H\mid\zeta)=o(\log U).
 \tag{NTR27}
\]
第一项只用局部开条，后两项用真实后验，\({\cal T}_\omega\) 在 NTR45 定义。后两项不能在积分时把真实外权换成自由端。

## 五　先公开低信号，再测余部

以下所有线性表先按 \(w\) 预选。可在明示删减后按该律预选。将两列拆成公开和未公开的两部分，取实矩阵满足
\[
 P^*P+R^*R=1,\qquad Q^*Q+S^*S=1,\qquad
 Z=(PF,QG),\qquad F_0=RF,\quad G_0=SG .
 \tag{NTR28}
\]
这里 \(P,Q\) 是矩阵。可直接选子坐标，或在若干方向只公开固定份额。给 \(\zeta,w\) 新取独立高斯，设
\[
 C_1=PF+N_1,\quad C_2=QG+N_2,\quad C_0=(C_1,C_2),\qquad
 X_0=F_0+N_3,\quad Y_0'=G_0+N_4 .
 \tag{NTR29}
\]
实测时，若选择普通子坐标，只需把完整高斯表按子坐标分割。一般情形，等距嵌入后再取正交补的独立纯噪声。将 \((C_1,X_0)\) 作同侧正交变换，首组就是 \(F\) 加标准噪声，其余为独立标准噪声，另一侧相同。故整对实得信息 \(L_{\rm all}\) 和 \(L\) 同分布，且可逐点耦合相等。给 \(w,C_0\) 后对 \(F_0,G_0\) 用 NTR6 的新路径和 NTR11、22 的记号，余部信息与费用记为 \(L_0,A_0,H_0'\)。这里 \(H_0'\) 与 NTR2 固定常数有别。选一般矩阵后，后验会有线性组合的二次惩罚；若要 NTR8 逐面保留，只取逐面分割或逐面份额。公开后不再要求余部的终点单独分隔原格。

### 5.1　一次联合收费

以下各信息都给 \(w\)。由真实链式和给整根后四份噪声独立，有逐点式
\[
 \begin{aligned}
 L_{\rm all}&=L_0+\imath(C_1:C_2,Y_0')+\imath(X_0:C_2\mid C_1),\\
 L_{\rm all}-L_0
  &=\imath(C_0:\zeta)
      -\imath(C_1:\zeta\mid C_2,Y_0')
      -\imath(C_2:\zeta\mid C_1,X_0).
 \end{aligned}
 \tag{NTR30}
\]
第二行用的是同一个 \(Z\)，没有把两份公开读数按独立信号估价。给 \(w\) 后任取向量 \(m\)、实对称 \(D\succeq1\)，令
\[
 B_0=1-D^{-1},\quad z=Z-m,\quad q=z^*D^{-1}z,\qquad
 c(Z)=\tfrac12(\log\det D-\operatorname{tr}B_0+q)\ge0 .
 \tag{NTR31}
\]
将 \(C_0\mid\zeta,w\) 的单位协方差高斯比到 \(\mathcal N(m,D)\)，在 \(C_0=Z+N\) 的实得值上对数为
\[
 c(Z)+T,\qquad
 T=z^*D^{-1}N-\tfrac12(N^*B_0N-\operatorname{tr}B_0).
 \tag{NTR32}
\]
对每个 \(\lambda\ge0\) 有
\[
 \begin{aligned}
 \log E(e^{\lambda T}\mid\zeta,w)
 &=\tfrac12\big[\lambda\operatorname{tr}B_0-\log\det(1+\lambda B_0)\big]
   +\tfrac{\lambda^2}2 z^* D^{-1}(1+\lambda B_0)^{-1} D^{-1} z\\
 &\le \lambda^2(\operatorname{tr} B_0^2/4+q/2)
 \le \lambda^2 c(Z).
 \end{aligned}
 \tag{NTR33}
\]
首式直接配方。上端用 \(v-\log(1+v)\le v^2/2\) 及每个 \(0\le b'<1\) 的 \(-\log(1-b')-b'\ge(b')^2/2\)。故 \(T>2\sqrt{c(Z)U}\) 的概率至多 \(e^{-U}\)，\(c=0\) 时 \(T=0\)。参考高斯密度比真实 \(C_0\) 边缘的实得对数超过 \(U\) 也至多 \(e^{-U}\)。合 NTR10、30 得
\[
 \boxed{\quad
 {\mathbb P}\{L_0<d-4U-(\sqrt{c(Z)}+\sqrt U)^2\}
       \le Ce^{-cU} .
 \quad} \tag{NTR34}
\]
所以即使看过两边的全部真实值再查 \(c(Z)\)，在 \(c(Z)\le(1-\epsilon)d\) 的部分，余部实得信息仍至少 \(\epsilon d-O(\sqrt{dU}+U)\)，除了全局指数小的质量。由 NTR16，在这部分还可取 \(A_0\ge 2\epsilon d-O(\sqrt{dU}+U)\)。只需在给 \(w,C_0\) 后用 NTR16 再放开公共条件，不能先按 \(c(Z)\) 的事件改掉滤波律。若全部公开，余部恒零，故对任一这样的预定线性表
\[
                 {\mathbb P}\{c(F,G)<d-O(\sqrt{dU}+U)\}
                    \le Ce^{-cU}.
 \tag{NTR35}
\]
此式对横跨截口的原磁路径和计费；它不是 PA49 的对数核谱。

### 5.2　两端一同删减后的确定均值

预定保留率 \(0\le z_*(w,\zeta)\le1\)，\(\tau(w)=E(z_*\mid w)\)，保留后的归一条律记为 \(\lambda_w\)。可以读左右两端、两口和同一根的其它变量，不用尚未抽的独立观测噪声。给每个 \(w\)，先按 \(\lambda_w\) 取根再作 NTR29。用 \(\Gamma_w=\operatorname{Cov}_{\lambda_w} Z\)。NTR31 取 \(m=E_{\lambda_w}Z,\ D=1+\Gamma_w\)，有
\[
 E_{\lambda_w}c(Z)=\tfrac12\log\det(1+\Gamma_w),\qquad
 I_{\lambda_w}(C_0:\zeta)\le\tfrac12\log\det(1+\Gamma_w).
 \tag{NTR36}
\]
这是因为 \(E q=\operatorname{tr}B_0\)，且比到参考高斯比互信息正好多参考边缘的 KL 费用。第二式不对左右各做一次。\(H_{0,\lambda}'\) 是**保留律**给 \(w,C_0\) 后两余列的 NTR22 积分，内外所有后验均用保留律。由 NTR24、30
\[
  I_{\lambda_w}\big((C_1,X_0):(C_2,Y_0')\big)
       \le\tfrac12\log\det(1+\Gamma_w)+\tfrac12 E_{\lambda_w}H_{0,\lambda}' .
 \tag{NTR37}
\]

另一方面，NTR25 的好 \(w\) 上，保留联合和两边缘相对各自原律的密度均至多 \(1/\tau(w)\)。保留律下，联合对原联合的实得对数低于 \(-U\) 的概率至多 \(e^{-U}\)。因此
\[
 {\mathbb P}_{\lambda_w}\left\{
 L_{\rm all}^{\lambda}<d-3U-2\log(1/\tau(w))\right\}
       \le e^{-c_0U}/\tau(w)+e^{-U}.
 \tag{NTR38}
\]
原底高分来自 NTR10，先对**完整**两列分割前验收，所用的拆分不改变整列信息。用保留律的对数负尾，取 \(0<c_1<\min(c_0/2,1/4)\)，对于原边缘除去 \(Ce^{-c_0U}\) 的 \(w\)，一切 \(\tau(w)\ge e^{-c_1U}\) 的上述删减在充分晚层都满足
\[
 \boxed{\quad
       \log\det(1+\Gamma_w)+E_{\lambda_w}H_{0,\lambda}'
                  \ \ge\ 2d-8U .
 \quad} \tag{NTR39}
\]
好 \(w\) 只验总分，故可按所留联合来选择要公开的矩阵，无须再对这些矩阵数目取并。只要求所作选择有可测版本。给任意保留权时 NTR3 在新律下一般不再成立；NTR37 用的是任意有界先验都成立的观测恒等式。第七节改为始终用原后验。

特别地，对真实保留的 \(F,G\) 联合向量，若 \(\lambda_j\) 是它的协方差全部实根，则
\[
             \sum_j \log(1+\lambda_j)\ge 2d-8U .
 \tag{NTR40}
\]
这是 NTR39 的全公开情形。其缺点是局部紫外噪声也会抬高左边。较小的检验可先公开微弱方向或近重复方向，再只对剩余方向作 NTR39；两口上的共同高斯底仍是条件于一根原场。若不把信号分为两组，可直接以 NTR39 的空公开、保留律后验测原两列。

## 六　不让罕见协方差支付全部积分

本节先以完整的两口和真实后验为例。证明只用 NTR6、11、22、23 的有界先验观测模型。若给 \(w,C_0\) 后用余部，以下每个 \({\mathbb P}\{A\ge D_*,\ldots\}\) 的上端在 \(A_0,H_0'\) 上也成立，且可再与 NTR34 的低信号事件求交。这里 \(D_*>0\) 是任意预定门槛，完整两口可取 \(D_*=d\)。

### 6.1　收一次参数方向的相对熵

固定 \(t,w,X_t\)。令 \(M_s=a_{ts}-a_{t0}\)，\(V_s=\int_0^s c_{tv}^2dv\)。对任意这时已定的 \(h_t>0\)，有
\[
 E\left(\left.\Phi_t\right|w,X_t\right)\le1,\qquad
 \Phi_t=\left(\frac{h_t}{h_t+H_t}\right)^{1/2}
       \exp\!\left(\frac{|D_t|^2}{2(h_t+H_t)}\right).
 \tag{NTR41}
\]
用 NTR23，令 \(B=h_t+V_s,\ D'=C_{ts}C_{ts}^*\)。以 \(M_s,V_s\) 代入右边的过程，它的漂移除以自身是
\[
   \frac{M_s^*D'M_s-|M_s|^2\operatorname{tr}D'}{2B^2}\le0 .
 \tag{NTR42}
\]
初值一，局部化后取 Fatou。这里预因子只付半个对数，和第一列实维数无关。

取任一正概率密度 \(\omega_t\) 在 \([0,1]\) 上，可依 \(w\)。令 \(h_t=h\omega_t\)，\(h>0\) 预定。由 NTR41，\(J=\int\omega_t\Phi_tdt\) 均值至多一。记
\[
 V_t'=h\omega_t+H_t,\qquad
 B_h=\int_0^1 V_t'\log\frac{V_t'}{h\omega_t}\,dt,\qquad
 A\le 3B_h+2(h+H)\log\frac{hJ}{h+H}.
 \tag{NTR43}
\]
因为 \(A=2\int V_t'\log\Phi_t\,dt+B_h\)，给概率密度 \(V_t'/(h+H)\) 用 Jensen 估 \(\log(h\omega_t\Phi_t/V_t')\) 即得。若熵无穷，上端取无穷。再用混合的相对熵凸性，
\[
 K=\int_0^1 \frac{H_t}{H}\log\frac{H_t}{H\omega_t}\,dt,\qquad
 B_h\le HK+(h+H)\log(1+H/h).
 \tag{NTR44}
\]
\(H=0\) 时约定 \(K=0\)，各式按极限。定义
\[
                  {\cal T}_\omega=H(1+K).
 \tag{NTR45}
\]
\(K\) 只衡量一轴上积分分布和预定密度的差。可把 \(\omega\) 选成已知参考给出的高响应时段分布，不要求均匀。交换两口可把另一轴作为该轴。

对任意 \(v\ge1\)，取 \(h=D_* /(16v)\)。在 \({\cal T}_\omega\le h\) 上，\(H\le h,\ B_h\le h+2h\log2\le3h\)。若又有 \(J\le e^v\)，则 \(A\le9h+4vh<D_*\)。故
\[
                 {\mathbb P}\{A\ge D_*,\ {\cal T}_\omega\le D_* /(16v)\}
                          \le e^{-v}.
 \tag{NTR46}
\]
结合 NTR26，得两份可用的下尾估计
\[
 \boxed{\begin{aligned}
 {\mathbb P}\{{\cal T}_\omega\le d/(16v)\}&\le Ce^{-cU}+e^{-v},\\
 {\mathbb P}_\Sigma\{E({\cal T}_\omega\mid\zeta)\le d/(32v)\}
         &\le 2Ce^{-cU}+2e^{-v}.
 \end{aligned}} \tag{NTR47}
\]
第二行用条件 Markov。因 \(v\) 可取任意充分大常数，在固定正质量上的 \(o(d)\) 足以反查。若要只算静态两时积分且保留一个对数，对 \(h=d/(16v)\) 还可用
\[
 B_h\le \iint
    (h\omega_t+c_{ts}^2)\log\left(1+\frac{c_{ts}^2}{h\omega_t}\right)dt\,ds .
 \tag{NTR48}
\]
用 \(x\mapsto(h\omega_t+x)\log(1+x/(h\omega_t))\) 凸。也有 \(H\le B_h\)。右边不超过 \(h\) 时，NTR43 在 \(J\le e^v\) 上给 \(A<D_*\)（此处 \(D_*=d\)）。因此右边在真根上的条件均值不超过 \(h/2\) 的概率有 NTR47 第二行相同上端，不需沿一整条辅助路径取值。逐个 \(t,s\) 积独立的静态噪声就够。

### 6.2　完全不收参数熵时，仍有无界的路径下端

以下保留两参数先后次序。关键在于先给**另一轴的全部记录**后用一个共同的创新布朗运动，同时支付多行的平方。写
\[
 \begin{gathered}
 u_{ts}=a_{t1}-a_{ts},\qquad v_{ts}=b_{1,1s}-b_{1,ts},\\
 d\widetilde Y_s=dY_s-b_{1,1s}\,ds,\qquad
 d\widetilde X_t=dX_t-a_{t1}\,dt,\\
 u_{ts}=\int_s^1 C_{tq}\,d\widetilde Y_q+\int_s^1 C_{tq}v_{tq}\,dq,\qquad
 v_{ts}=\int_t^1 C_{ps}^*\,d\widetilde X_p+\int_t^1 C_{ps}^*u_{ps}\,dp .
 \end{gathered}
 \tag{NTR49}
\]
\(\widetilde Y\) 用给全部 \(X\) 路径后逐步见 \(Y\) 的过滤，\(\widetilde X\) 用相反过滤。终值充分统计且其余桥独立。等式可对 NTR11 的商直接用 Itô。**两个漂移均保留**。没有同时使用两种过滤下的独立增量，也未把这两份创新当作互相独立。所有函数有连续版本，积分可由右端的均值差和常规时间积分反定连续版本。

记 \(M(t),N(s)\) 分别为 NTR49 两项随机积分对其下限取范数上确界，\(P(t)=\sup_s |u_{ts}|,\ Q(s)=\sup_t |v_{ts}|\)。对任意 \(h>0\)，
\[
 E[{\bf1}_{H\le h}\|M\|_2^2]\le16h,\qquad
 E[{\bf1}_{H\le h}\|N\|_2^2]\le16h.
 \tag{NTR50}
\]
证明第一式时，预给 \(X\) 全路径，在 \(\int_0^s\int_0^1 c_{tq}^2dt\,dq\) 首次超过 \(h\) 时停住，至迟停在一。此为同一个合法停时，累计连续，停下时不超过 \(h\)。在 \(H\le h\) 时不提前停。每行的末值减前值的模至多是前向积分最大模的两倍。逐行用二次 Doob 和等距，再积 \(t\)，得 \(4\cdot4h\)。第二式反向做。若恰有平台，用超过 \(h\) 的首时取下确界，空集取一。

令 \(k(t)=\sqrt{H_t}\)，有 \(\|k\|_2^2=H\)。先在第二式保留 \(p\ge t\)，代回第一式，再对 \(s\) 取上确界，得到
\[
 \begin{aligned}
 Q(s)&\le N(s)+\int_0^1 c_{ps}P(p)\,dp,\\
 P(t)&\le M(t)+k(t)\|N\|_2+k(t)\int_t^1 k(p)P(p)\,dp .
 \end{aligned}
 \tag{NTR51}
\]
具体用的是 \(|v_{ts}|\le N(s)+\int_t^1 c_{ps}P(p)dp\)，再在 \(s\) 方向对两行 \(c\) 作 Cauchy。若一开始只用第一行的 \(Q\)，就会丢掉有向积分。写 \(f=M+k\|N\|_2,\ g(t)=\int_t^1 k(p)P(p)dp\)。从 \(-g'\le k f+k^2g,\ g(1)=0\) 乘积分因子，得
\[
 \sup_t g(t)\le e^H\sqrt H\|f\|_2,\qquad
 \sqrt A\le\|P\|_2\le (1+H e^H)(\|M\|_2+\sqrt H\|N\|_2).
 \tag{NTR52}
\]
所以完全不需假定信号在两个参数上的分布。由 NTR50、52
\[
 \boxed{\quad
 {\mathbb P}\{A\ge D_*,\,H\le h\}
      \le 32h(1+h)(1+h e^h)^2/D_* .
 \quad} \tag{NTR53}
\]
取 \(D_*=d\) 及 \(0<\epsilon<1/2\) 固定，配 NTR26 给
\[
 {\mathbb P}\{H\le(1/2-\epsilon)\log d\}
    \le Ce^{-cU}+C(1+\log d)^4d^{-2\epsilon}.
 \tag{NTR54}
\]
特别地，给原根的协方差平方积分的静态均值 \({\cal H}(\zeta)=E(H\mid\zeta)\) 满足
\[
 {\mathbb P}_\Sigma\{{\cal H}(\zeta)\le(1/2-\epsilon)\log d\}
    \le C_\epsilon[e^{-cU}+(1+\log d)^4d^{-\epsilon}].
 \tag{NTR55}
\]
这是因为在此事件上，按给 \(\zeta\) 的 Markov，\(H\le(1/2-\epsilon/2)\log d\) 至少有一固定正概率。相同论证可令 \(\epsilon\downarrow0\) 足够慢。这就完成 NTR27。NTR53 只用了平方积分，不需要每一个磁面都有统一响应，也不给无熵情形下 \(H\) 逐路径的 \(d\) 级下端。

## 七　按任意联合事件筛选，仍只算原后验

这里给 NTR39 另一种形式。可以按原根、两份测量甚至额外独立币选择 \(0\le Z_*\le1\)。原后验不随筛选改变。仍在任意公共资料下，写
\[
 \gamma_{ts}=E(Z_*\mid w,X_{[0,t]},Y_{[0,s]}),\qquad
 {\cal W}(\gamma)=1+\log(1/\gamma)+2\log^2(1/\gamma).
 \tag{NTR56}
\]
若选取只看原场，条件只需两终值。令 \(\gamma{\cal W}(\gamma)=0\) 于零。对每一 \(w\) 有
\[
 \boxed{\quad E[Z_* A\mid w]\le
  E\left[\left. Z_*\iint {\cal W}(\gamma_{ts})c_{ts}^2\,dt\,ds\right|w\right] .
 \quad} \tag{NTR57}
\]
证明固定整段 \(X_{[0,t]}\)，再沿 \(Y\) 方向。\(M_s=a_{ts}-a_{t0}\) 仍按 NTR23，\(\gamma_s=\gamma_{ts}\) 是有界鞅。取 \(f(x)=x(1+\log(1/x))\)，\(0<x\le1\)，它不小于 \(x\)。\(f'=\log(1/x),\ f''=-1/x\)。对 \(f(\gamma_s)|M_s|^2\) 用乘法公式。若 \(d\gamma_s=\theta_s\cdot d\widetilde Y_s^{(t)}\)，漂移满足
\[
 \begin{aligned}
 f(\gamma)c_{ts}^2+2f'(\gamma)M_s^*C_{ts}\theta_s
       -|M_s|^2|\theta_s|^2/(2\gamma)
     &\le \big(f(\gamma)+2\gamma f'(\gamma)^2\big)c_{ts}^2\\
     &=\gamma{\cal W}(\gamma)c_{ts}^2.
 \end{aligned}
 \tag{NTR58}
\]
在 \(Z_*\) 只看根时，对 NTR7 之商求导便得 \(\theta_s\)。一般情形可先对有限个路径时刻的有界光滑柱函数作证明。给 \(w,X_{[0,t]}\) 后，先投影到整个 \(Y\) 路径，后者由有界信号的混合与 Wiener 律等价。在 Wiener 底上对光滑柱函数乘最终相对密度，按未来高斯增量卷积，在相邻柱时刻间解反向热方程。除以当前高斯相对密度，得到所写的创新形式。相邻端点条件期望连续。对柱函数先取截在 \([\varepsilon,1]\) 的版本，消去零分母。再在本路径律下以这类柱函数作 \(L^1\) 逼近，条件期望收缩，\(x{\cal W}(x)\) 有界连续，固定格的 \(c_{ts}\) 有界，逐个 \(t\) 取极限即可。\(M_0=0\)，末值用 \(f\ge x\)，右端将 \(\gamma\) 换回 \(Z_*\) 作权，积分即得 NTR57。此证明不要求跨格统一的鞅表示界。

用 NTR26，在真底上任何 \(\tau=E Z_*>0\) 都有
\[
 \frac1\tau E\left[Z_*\iint{\cal W}(\gamma_{ts})c_{ts}^2\,dt\,ds\right]
            \ge d\,(1-Ce^{-cU}/\tau).
 \tag{NTR59}
\]
还可和 NTR34 同时使用。对余部，把 \(w,C_0\) 作为公共资料，\(\gamma\) 加给 \(C_0\)，令 \(c_{0,ts}^2\) 是原余后验的平方。若 \(Z_*\) 只选 \(c(Z)\le (1-\epsilon)d\) 的根，则
\[
 \frac1\tau E\left[Z_*\iint{\cal W}(\gamma_{ts})c_{0,ts}^2dt\,ds\right]
   \ge (2\epsilon d-O(\sqrt{dU}+U))(1-Ce^{-cU}/\tau).
 \tag{NTR60}
\]
也可直接按给定 \(w\) 使用 NTR57，把平均价格留在左边。设选择只看原根，\(m,D\) 取 NTR36 的保留联合值。NTR34 的尾对任一给定 \(w\) 至多 \(\varepsilon(w)+4e^{-U}\)，且对每一门槛 \(h\) 可用 NTR16。对随机价格的划分用 \(U\) 为步长，只在 \(c(Z)\le d\) 内向上取整，至多 \(O(U)\) 次。于是，NTR25 好 \(w\)、\(\tau(w)\ge e^{-c_1U}\) 下，
\[
 \boxed{\quad
 \log\det(1+\Gamma_w)+
 \frac{E\left[\left.Z_*\iint{\cal W}(\gamma_{ts})c_{0,ts}^2dt\,ds\right|w\right]}
      {\tau(w)}
       \ge 2d-O(\sqrt{dU}+U).
 \quad} \tag{NTR61}
\]
具体地，除了给 \(w\) 的指数小质量，\(A_0\ge [2d-2c(Z)-C\sqrt{dU}-CU]_+\)。在门槛不高于 \(4U\) 时只用非负，在其余处用 NTR16 的 \(\ell=4\sqrt{hU}\)。据此乘 \(Z_*\) 积分，坏质量至多损 \(2d\) 乘其保留概率。用 NTR36 的首式与 NTR57。NTR61 的信号价格按**同一删后联合**，所算协方差却保留**原共同底的真后验**，另付筛选率的函数。不能两头都选较便宜的部分直接拼接。NTR39 和 NTR61 中任一左侧在可保留的一批 \(w\) 上低于 \(2d\) 固定比例，便反驳 NTR2。

## 八　可直接反查的两个模型

### 8.1　保留纵向分量的自由格

在这节改用 [ESL54–63、81–82](../physical-slices199/README.md) 的非紧实二次场。使用时间规，固定上下底。若先对时间势取列平均，给完整端片后其二次涨落按 ESL54 与中间空间边分离。用同一格上 \(\beta\|dA\|^2/2\) 作作用，跨口一面记为 \(\beta|P_e-Q_e|^2/2\)，\(P_e,Q_e\) 用实有序路径和。仍读 \(\sqrt\beta(P_e+Q_e)\)，加标准噪声。参数一后混合项准确相消，原来就有的单边平方仍保留。可加任意半正定的高斯外作用及固定一次项，外部给两端后不得再读条内；零作用方向取商。此处只用同一背景中的高斯涨落。

在第一口、第二口之间另取两对左右切向面，半径 \(3r/8,5r/8\)，都和报告的支撑隔正隙。把内一对所有的切向空间边写作 \(D_1\)，外一对写作 \(D_2\)。由逐面分隔，给 \(w\) 有 \(X,D_1,D_2,Y\) 的链。左右两道中间层相同，层长 \(m_x=rL/4+O(1)\)。时间用零端正弦模 \(j=1,\ldots,n_b-1\)，横向 \(k\) 遍历两周期频率并按实重数计，置
\[
 m=2\sin(\pi j/(2n_b)),\quad
 \kappa_y^2=4\sum_{\ell=1}^2\sin^2(\pi k_\ell/L),\qquad
 \lambda=m^2+\kappa_y^2,\qquad
 \gamma=2\operatorname{arsinh}(\sqrt\lambda/2).
 \tag{NTR62}
\]
垂直于横梯度的分量，格间平方系数为一，节点质量为 \(\lambda\)。平行分量消元用
\[
 |v-\kappa_y q|^2+m^2|q|^2=
 \lambda |q-\kappa_y v/\lambda|^2+(m^2/\lambda)|v|^2 .
 \tag{NTR63}
\]
故格间系数为 \(c_0=m^2/\lambda\)，节点质量为 \(c_0\lambda\)；正交分量取 \(c_0=1\)。不舍掉此处的小系数。两端节点各给一半，极小解按相距端点的双曲正弦插值。含 \(\beta\) 的端点精度阵为
\[
 d_j'\begin{pmatrix}1&-\theta_j\\-\theta_j&1\end{pmatrix},
 \quad d_j'=\beta c_0\sinh\gamma\coth(m_x\gamma),\quad
 \theta_j=\operatorname{sech}(m_x\gamma).
 \tag{NTR64}
\]
由差分方程 \(v_{a+1}-2v_a+v_{a-1}=\lambda v_a\) 及端点半质量 \(1+\lambda/2=\cosh\gamma\) 即得。把 \(D=\operatorname{diag}(d_j')\)，\(\Theta=\operatorname{diag}(\theta_j)\) 按全部上述指标和两侧组装。积掉两侧余场后，只有两个对角块各自加半正定阵 \(A',B'\)，因为两边通过中间层隔开。标准化的精度交叉块为
\[
 T=(D+A')^{-1/2}D^{1/2}\Theta D^{1/2}(D+B')^{-1/2},
 \qquad \sigma_j(T)\le \sigma_j(\Theta).
 \tag{NTR65}
\]
两侧乘数都为收缩。对标准化双栏再作奇异分解成一组二元高斯，端点的典型相关系数就是这些奇异值。两报告的典型相关系数 \(\rho_j\) 还不超过它们，因为根据高斯链，标准化协方差沿链相乘。由 NTR24
\[
 H=2I(X:Y\mid w)=\sum_j-\log(1-\rho_j^2)
 \le\sum_j-\log(1-\theta_j^2)
 \le C(1+r^{-1})^2e^{-c r/b}.
 \tag{NTR66}
\]
第一式在此逐路径成立，因高斯后验协方差与源值无关。最后用 \(m_x\gamma\ge c(rj/b+r(|k_1|_L+|k_2|_L))\) 及几何和，要求 \(r/b\) 充分大。三独立色乘三。NTR24 对这个高斯先验可直接配方验证，或用实得联合高斯的协方差求导，不依赖有界支撑。

还可核对局部量。令 \(y_0=E(Y\mid w)\)，以 \(X\mid Y=y_0,w\) 作参考。在相同标准化的典型变量上 \(X\mid Y\) 的方差为 \(1-\rho_j^2\)，平均差为 \(\rho_j\) 乘标准化的 \(Y\)。由两相同协方差高斯的 KL 和 NTR14，
\[
 E A_Q=\sum_j\frac{\rho_j^2}{1-\rho_j^2}
       \le C(1+r^{-1})^2 e^{-c r/b}.
 \tag{NTR67}
\]
若 \(y_0\) 用给 \(w\) 的独立真 \(Y'\)，上式的和加倍。固定非零背景下任取裸零源未必有此界。有限格高斯漂移均为有界系数的仿射式，NTR14 的鞅有有限二阶矩。NTR62 的 \(m\) 来自给两端的狄利克雷问题，不是物理谱隙。

### 8.2　只测未改原场的一次协方差不够

取 \(A,B\in\{1,3\}\) 两个等边缘幅度，以概率 \(3/4\) 相同、\(1/4\) 不同。给独立均匀符号 \(\epsilon,\eta\)，令 \(F=\epsilon A,\ G=\eta B\)。每个符号幅度组合都有严格正质量。用 NTR6 的实际高斯读数有
\[
 C_{0s}=C_{t0}=0,\qquad
 \operatorname{Cov}(X^2,Y^2)=\operatorname{Cov}(A^2,B^2)=8 .
 \tag{NTR68}
\]
未读的那一侧符号仍独立均匀，第一项成立。第二项说明 \(I(X:Y)>0\)。作 \(m\) 个独立坐标积，信息均值按 \(m\) 线性增长，而两条参数轴上的磁协方差始终为零。对数似然有有限二阶矩，故以趋一概率实得值也在正线性量级。另将相关幅度换成相同边缘独立抽取，所有一侧无条件信号读数分布和 NTR40 左端均不变，NTR24 右端则为零。这个有限表隔离了不能从零源或原信号协方差逆推的步骤，并未实现 Wilson 原史。

## 九　同史核对及限度

* **紧致 \(U(1)\)。** 依 [G §9](../physical-group120/README.md) 和 [PE §12](../physical-pressure137/README.md)，逐固定物理形状先取 \(\beta=B_*\log(1/a_{\rm lat})\)，\(B_*>8\)，保留磁通量和紧平坦角。令 \(v_j=\coth(\pi j/32)\)，一色和三独立色有
\[
 \limsup\frac{K(2)}{\sqrt{K(1)K(3)}}
       \le [4v_1v_3/(v_1+v_3)^2]^q<1,\quad q=1,3.
 \tag{NTR69}
\]
  无界热秩下这已与 NTR1 矛盾。NTR66 未用非紧涨落代替这个判断。
* **三色 Maxwell。** 保留整数电磁通量，取热长 \(j\rho x\)，空间 \((x,Y,Z_c')\)。固定 \(Z_c'\)，同增 \(x=Y\)，通量因子渐近 \([x/(j\rho Z_c')]^3\)，三时比 \(64/27\)。固定两横长再拉长 \(x\)，热秩有界。去谐和后的最低纵动量横光子，记 \(n_y=Y/a_{\rm lat},\ n_x=x/a_{\rm lat}\)，则
\[
 Y E_\gamma=2n_y\operatorname{arsinh}\sin(\pi/n_x)
   \ \longrightarrow\ 2\pi\ \ (n_x=n_y\to\infty),\qquad
 Y E_\gamma\longrightarrow0\ \ (n_x/n_y\to\infty).
 \tag{NTR70}
\]
  方盒反动量对 \(4\pi<32\)。裸格纵向系数 NTR63 不取恒正下界，横纵限序没有对换。
* **等边共形、固定 Ising 临界宽。** 固定正形状时，若各所需首根归零全迹均有正有限极限，则有效秩有界。两根权 \(u,v\) 和重数 \(p,q\) 有
\[
 (pu+qv)(pu^3+qv^3)-(pu^2+qv^2)^2=pquv(u-v)^2 .
 \tag{NTR71}
\]
  伴随两味的形式两圈零点 \(2-40z=0\) 不证明存在共形相。热边界超杨–米尔斯的模空间与费米自旋结构须另验，超迹不在原输入。三维 Ising 解禁闭临界宽 \(Z_c=1/T_c\) 固定时 \(Z_c/u_n\to0\)，固定裸时间步数则 \(N_\tau a_{\rm lat}\to0\)。均非本轮四边等比的物理前缀。
* **紫外。** 对 \(\beta=O(\log L)\)，
\[
 4\sin^2(\pi/L)\ll1/\beta,\quad
 \sin^2(kx)+\cos^2(kx)=1,\quad
 8\sin^2((\pi/2)/2)=4,\quad
 gg''-(g')^2=ab(v-w)^2 e^{-(v+w)t},\quad g=ae^{-vt}+be^{-wt}.
 \tag{NTR72}
\]
  恢复物理平方单位还要乘 \(a_{\rm lat}^{-2}\)。同点平方和不辨频率，NTR8 的平方来自同一有序面的两条路径；不能拆掉交叉抵消。[原输入](../physical-stride168/INPUT.md) (29)、(54)–(60) 的同色逐边保和、共同系数和 Gram、正窗、\(d\chi\)、有序色括号及混合项仍需完整保留。两份高斯观测的强度和真正热时间无换算公式。

## 十　直接用未加源的真截面，量一个磁力差

另给一项只调用原作用的检验。它和前面的两参数观测独立使用。仍取 NTR2–4 的同一薄条。\(du\) 为中截面空间边的概率 Haar 积，\(k_B(u)=p(u\mid w,B)\)，\(q(u)=p(u\mid w)\)。在每一有限格上两者光滑严格正。这里没有 NTR6 的任何噪声或新增外源。

### 10.1　允许事后把实际根再截掉任意一块

定义
\[
             R_*=\lfloor\exp(d-2U)\rfloor,\qquad
             \phi_B(u)=\sqrt{k_B(u)}\in L^2(du).
 \tag{NTR73}
\]
对任何按 \(w\) 预选的正交投影 \(P_w\)，秩 \(1\le k\le R_*\)，有一批概率至少 \(1-Ce^{-cU}\) 的实际 \((w,B)\)，在每个这样的边界上同时对一切可测 \(0\le m_B(u)\le1\)
\[
                 \boxed{\ \|P_w(m_B\phi_B)\|_2^2\le Ce^{-cU}.\ }
 \tag{NTR74}
\]
投影选在前，截幅允许知道 \(B,u\)，也可把 \(m_B\) 换成模不超过一的实复数。没有对一切投影同时取并。

证明。取投影的一组正交单位基 \(e_j\)，用
\[
       q_P(u)=k^{-1}\sum_{j=1}^k|e_j(u)|^2,\quad
       {\cal A}_B=\{u:k_B(u)\ge e^{d-U}q_P(u)\}.
 \tag{NTR75}
\]
\(q_P\) 归一，NTR4 先换一次分母，故 \(\varepsilon_B=\int_{{\cal A}_B^c}k_Bdu\) 在真 \((w,B)\) 上均值至多 \(Ce^{-cU}\)。投影内任一单位 \(f\) 的模平方至多 \(kq_P\)，因此
\[
 |\langle f,m_B\phi_B\rangle|\le
       \sqrt{k}\,e^{-(d-U)/2}\int_{{\cal A}_B}k_Bdu+\sqrt{\varepsilon_B}
       \le e^{-U/2}+\sqrt{\varepsilon_B}.
 \tag{NTR76}
\]
取上确界后作 Markov 即得。不要求在极少见的 \(u\) 上对磁力或梯度给一致上端。若有若干候选子空间，可直接用总维数至多 \(R_*\) 的线性包。因此即使在读到左右端后从表里挑选，结论仍成立。

### 10.2　只让两侧空间磁面进入差值

用中截面各边的左乘速度，三球积度量，梯度记 \(D_u\)。把 NTR3 中只依赖 \(u,w\) 的部分写成 \(\beta T_w(u)\)，包括全部本截面的时间链和 \(yz\) 面。令 \(J(u,\xi)\) 为所有碰到 \(u\) 的 \(xy,xz\) 面半迹之和在 \(u\) 上的梯度，每边只有左右两钉。其它内部边合记 \(\xi\)。在条件于 \(u,w,B\) 的原开条内，置
\[
       M_B(u)=E(J\mid w,u,B),\qquad
       D_u\log k_B=\beta[D_u T_w+M_B].
 \tag{NTR77}
\]
按原有序面求导，负向边遵守 \((e^{t v}U)^{-1}=U^{-1}e^{-t v}\)。此处的 \(J\) 与 NTR43 标量无关。取任一预定的实光滑参考场 \(M_*(u)\) 和正定光滑对称矩阵 \(A(u)\)，两者可依 \(w\)。在截面的 \(L^2(du)\) 上取
\[
 {\cal D}_* f=D_u f-\tfrac{\beta}{2}(D_uT_w+M_*)f,\qquad
 {\cal G}_*=\beta^{-1}{\cal D}_*^* A\,{\cal D}_*,\qquad
 0\le\lambda_1\le\lambda_2\le\cdots .
 \tag{NTR78}
\]
这里只在每个有限格计算。紧积球上系数光滑且逐格严格椭圆，闭型域为一阶 Sobolev 空间，紧嵌入给离散谱，根按重数计。若选 \(M_*=M_{B_*}\)，\(B_*\) 由 \(w\) 预定，则乘 \(\sqrt{k_{B_*}}\) 把 \(\beta^{-1}D_u^* A D_u\) 从参考概率底酉送入 NTR78，前者伴随依该概率底。此选择甚至只需同一只局部开条在一份已知参考端上的边缘。允许取 \(A=1\)。若不把 \(M_*\) 选为梯度修正，可能连零根也没有。

取 \(P_w\) 为最前 \(R_*\) 根。重根截止处任选可测基，亦可只取严格低于 \(\lambda_{R_*+1}\) 的谱投影。可测性可在固定 Haar 空间用一张可数光滑稠密表在型域中作有限维极小极大，再用 resolvent 的变分最小化和连续函数逼近求开区间投影。由 NTR74、77 对充分大层的同一批 \((w,B)\)，
\[
 \boxed{\quad
 \frac{\beta}{4}\int k_B\, |M_B-M_*|_A^2\,du
       \ \ge\ (1-Ce^{-cU})\,\lambda_{R_*+1}({\cal G}_*).
 \quad} \tag{NTR79}
\]
确实左边恰为 \(\langle\phi_B,{\cal G}_*\phi_B\rangle\)，而低根上投影的平方和至多 \(Ce^{-cU}\)。这是一个下端，单独把第 \(R_*+1\) 根估得非常小并不反驳 NTR2。若在正质量边界上，左边比该根小一个固定比例，就排除 NTR2。参考 \(B_*\) 版本完全不需原外权。若有任意 \(s>0\) 的热迹估计，可用
\[
 s\lambda_{R_*+1}\ge\log(R_*+1)-\log\operatorname{Tr}e^{-s{\cal G}_*}.
 \tag{NTR80}
\]
这里的辅助扩散只在一张短截面上，时间方向的边链作为势全部在内。没有要求 \(\beta^{-1}\) 量纲下有跨格固定正隙。

更一般地，任取读了本根后选的 \(0\le m_B\le1\)，有弱一阶导数，令 \(\tau_B=\int m_B^2 k_Bdu\)。在 NTR79 的同一好集上
\[
 \begin{aligned}
 \lambda_{R_*+1}(\tau_B-Ce^{-cU})
 &\le\int k_B\left|
      \beta^{-1/2}D_um_B+
           \tfrac12\sqrt\beta\,m_B(M_B-M_*)\right|_A^2du\\
 &\le\left(
   \sqrt{\beta^{-1}\int k_B|D_um_B|_A^2du}
    +\sqrt{\tfrac{\beta}{4}\int k_B m_B^2|M_B-M_*|_A^2du}
                              \right)^2 .
 \end{aligned}
 \tag{NTR81}
\]
首式由 NTR74 和乘积求导，第二式为三角不等式。第一行保留交叉项。若只在一批左右端上使用，\(m_B\) 不读 \(u\)，就没有截幅梯度。若按联合区域选择则通常要保留这笔费用。还可从 NTR79 把任一预定子空间的响应拿走，只要把它在低谱正交补中的逆像维数也计入预算。具体令 \(T=\beta^{-1/2}A^{1/2}{\cal D}_*\)，取正根的单位向量 \(e_j\)，则 \(g_j=T e_j/\sqrt{\lambda_j}\) 正交。若 \(L\) 为另选的 \(m\) 维向量场空间，\(k+m\le R_*\)，\(\lambda_{k+1}>0\)，有
\[
 \boxed{\quad
 \operatorname{dist}^2(T\phi_B,L)\ge
           (1-Ce^{-cU})\lambda_{k+1}.
 \quad} \tag{NTR82}
\]
在 \(j>k\) 的坐标上用 \(Sg=\sum_{j>k}\langle g_j,g\rangle e_j/\sqrt{\lambda_j}\)。其范数至多 \(\lambda_{k+1}^{-1/2}\)，\(ST\phi_B\) 是去掉前 \(k\) 根后的 \(\phi_B\)。对前 \(k\) 根与 \(SL\) 的线性包用 NTR74 即证。所删的是有 \(\sqrt{k_B}\) 权的向量场方向，不能把 \(m\) 个点态坐标分量直接算成 \(m\) 维函数空间。

### 10.3　真底的协方差差，或未改耦合的混合二阶变分

选 \(M_*(u)=E(J\mid w,u)=\overline M(u)\)，则参考密度恰为 \(q\)。先按 \(w\) 将 NTR79 的坏边界用 Markov 分离，余下 \(w\) 的质量至少 \(1-Ce^{-cU}\)。由全协方差公式
\[
 \begin{aligned}
 {\cal S}(w)&= E_{u\mid w}\operatorname{tr}\!\left[
 A(u)\left\{\operatorname{Cov}(J\mid w,u)
 -E[\operatorname{Cov}(J\mid w,u,B)\mid w,u]\right\}\right],\\
 \frac{\beta}{4}{\cal S}(w)
     &=\frac{\beta}{4}E_{u,B\mid w}|M_B-\overline M|_A^2
       \ge (1-Ce^{-cU})\lambda_{R_*+1}.
 \end{aligned}
 \tag{NTR83}
\]
两项局部涨落可以各自很大；它们在同一条件底上相减后才是待检验的真实量。也等于两次独立抽 \(B\mid w,u\) 的均值差平方的一半再平均。这里两次先共 \(w,u\)，不是只共 \(w\)。

再定义 \(J_B\) 为触及左右端 \(B\) 的、在条内的 \(xy,xz\) 面半迹和对 \(B\) 的梯度。与中截面所用面相隔固定正距，故
\[
 D_B M_B(u)=\beta{\cal C}(u,B),\quad
 {\cal C}(u,B)=\operatorname{Cov}(J,J_B\mid w,u,B),\qquad
 D_BD_u\log k_B=\beta^2 {\cal C}.
 \tag{NTR84}
\]
按矩阵把 \(B\) 的切向速度送到 \(u\) 的切向速度。外权在原条件积分里已消去，纯端面和端点时间链为给定常数，换序求导不产生原面接触项。NTR79 若用一份 \(B_*\)，则
\[
 M_B-M_{B_*}
      =\beta\int_0^1{\cal C}(u,B(v))\dot B(v)\,dv ,
 \tag{NTR85}
\]
其中同一 \(w\) 下任取连接 \(B_*,B\) 的分段光滑群路径，速度按同一左乘约定。此式在路径上有非实际点，但始终只用原耦合。若只要求在实得点测，可用下面的加权形式。

在真实 \(p(B\mid w,u)\) 上取任一正定光滑对称场 \(K(B;u)\) 并用该底取伴随。记 \(L_B=D_B^* K D_B\)，\(\nu_2(u)>0\) 是去常数后的第一根。容许 \(A,K\) 随格变。令 \({\cal R}_B=L_B^{-1}D_B^*K\)，逆只在零均值上取。对 \({\cal C}\) 的每个输出行分别施加。有
\[
 {\cal S}(w)
  =\beta^2 E_{u,B\mid w}|{\cal R}_B{\cal C}|_A^2
  \le \beta^2 E_{u,B\mid w}
       \frac{\|A^{1/2}{\cal C}K^{1/2}\|_{\rm HS}^2}{\nu_2(u)} .
 \tag{NTR86}
\]
因为 \({\cal R}_B D_B\) 正是去掉该纤维均值，第二式为逐分量的 Poincaré。这里需要的只是给 \(u\) 后真实端点律的一次逆，和 [NRX40–42](../physical-response199/README.md) 两个独立底上的混合谱不同。若选择 \(A\) 使 NTR78 的许多方向成本较高，必须同时按相同 \(A\) 支付真力差或混合响应。**一个无新增观测、只用真点的必要物理量**为
\[
 \boxed{\quad
  \frac{\beta^3}{4}\,E_{u,B\mid w}
     \frac{\|A^{1/2}{\cal C}K^{1/2}\|_{\rm HS}^2}{\nu_2(u)}
          \ge(1-Ce^{-cU})\,\lambda_{R_*+1}({\cal G}_{\overline M}).
 \quad} \tag{NTR87}
\]
若 \(\nu_2\) 太小，可用 NTR86 首式或直接用 NTR83。NTR87 需要真实条件谱，不能仅据空间距离固定就抹掉 \(\nu_2\)。

### 10.4　修正纵模的一个具体矩阵

可选 \(A=1+D_\perp(-\Delta_t)^{-1}D_\perp^*\)。这里 \(D_\perp\) 只在中截面同一时刻作 \(y,z\) 两向的协变点规微分，\(\xi\mapsto(\xi_{e^-}-\operatorname{Ad}_{u_e}\xi_{e^+})_e\)，时间顶底的 \(\xi=0\)。\(-\Delta_t\) 是单位格的一维零端差分正算子，对每点每色分别作用，使用时间规同一列的框架。这个矩阵给较小纵向精度配上较快的扩散，响应平方也要相应放大。它对每个真实 \(u\) 光滑正定。无论是否用此矩阵，NTR79–87 对有限格原 \(SU(2)\) 律成立。

验第八节的同背景实高斯。零端正弦与横向 Fourier 下，线性化的 \(A\) 在两个分量上分别为 \(1,1+\kappa_y^2/m^2\)，恰是 NTR63 的 \(c_0^{-1}\)。写 \(m_r=rL+O(1)\)，\(D=\operatorname{diag}(\beta c_0\sinh\gamma\coth(m_r\gamma))\)，\(\Theta=\operatorname{diag}(\operatorname{sech}(m_r\gamma))\)。把两边端点各一半节点质量收入开层，\(u\) 处两半加满。中截面条件精度 \(P_1\) 与真实边缘精度 \(P_0\) 满足
\[
 P_1=2D,\qquad 2D(1-\Theta^2)\preceq P_0\preceq 2D .
 \tag{NTR88}
\]
给 \(u\) 的两端余作用任意半正定，不直接读 \(u\)。Schur 补中先放掉该余作用给下端，上端用正定序。此处 \(P_0\) 不必与 \(A\) 对易。按高斯得分方差，
\[
 \frac{\beta}{4}{\cal S}(w)
  =\frac{1}{4\beta}\operatorname{tr}[A(P_1-P_0)]
  \le \frac12\sum_{j,k,{\rm 分量}}\sinh\gamma\,\coth(m_r\gamma)\,
                                      \operatorname{sech}^2(m_r\gamma)
  \le C_r L^{-1}e^{-c r/b}.
 \tag{NTR89}
\]
末步用格频率 \(\gamma\) 有上界，\(\sinh\gamma\le C\gamma\)，以 \(x e^{-2x}\le C e^{-x}\) 吸收 \(m_r\gamma\)，再用 NTR66 的几何和。边缘扩散是高斯线性漂移，换成单位协方差坐标并正交化，张量 Hermite 多项式给
\[
 \lambda_2=\beta^{-1}\lambda_{\min}(A^{1/2}P_0 A^{1/2})
        \ge c/(bL)\qquad(r/b\ \text{充分大}).
 \tag{NTR90}
\]
故左端费用连第一非常数根都远远付不起，无须真的数到 \(R_*\)。若把纵向的 \(c_0\) 删掉而仍沿用未加权的 \(A=1\)，就会误报这一比较。未将线性化的 \(P_0,P_1\) 或谱下端用于真实非交换场。


## 十一　只查磁力差较小的一层，允许上尾任意大

NTR79 的均值可能被很少的巨大力差支付。下面把大力差完全放开，只在一个预选的小区间内测一个方向的二阶响应。采用 NTR78 的 \(A\) 以及 \(M_*=M_{B_*}\) 或 \(\overline M\)。在给 \(w\) 后取任何已知的
\(0<\ell\le\lambda_{R_*+1}\)，若有足够的第一非常数根下界也可直接用。设
\[
 \Delta=M_B-M_* ,\qquad z=\frac{\sqrt\beta}{2\sqrt\ell}|\Delta|_A,\qquad
 K=\frac{|D_u|\Delta|_A|_A}{2\ell}.
 \tag{NTR91}
\]
内层范数是先形成的一个标量，外层范数用在这个标量的梯度。在 \(z=0\) 处约定 \(K=0\)，只在正层内使用其导数公式。当 \(A\) 随 \(u\) 变，必须微分 \(A\)。本节的 \(z,K\) 与前文变量分开。写 \(\mu_B\) 为 \(k_Bdu\)，\(\varepsilon=Ce^{-cU}\) 取 NTR74 的统一误差。在其同一批好 \((w,B)\) 上，对每个 \(0\le a_0<b_0<1\)，有
\[
 \boxed{\quad
 \int_{\{a_0<z<b_0\}}K^2\,d\mu_B
 \ \ge\ (b_0-a_0)^2(1-b_0)\left[(1-b_0)\mu_B\{z\le a_0\}-\varepsilon\right].
 \quad} \tag{NTR92}
\]
若在 \((w,B,u)\) 真联合下 \(\Pr(z\le a_0)\) 有正下界，左端的联合平均就不能趋零。只需在这一层内估响应，层外斜率、力差都不付费。坏边界的左端按零下界抛掉，右端的概率至多损指数小。换成给 \(w\) 的真边缘版本同样可用 Markov。

**证明。** 任取 \(h\) 从 \([0,\infty)\) 到 \([0,1]\)，在 \([0,a_0]\) 等于一，在 \([b_0,\infty)\) 等于零，中间连续分段线性。NTR81 取 \(m_B=h(z)\)，利用 \(|D_uz|_A^2/(\beta\ell)=K^2\)。在正水平集的折点处若测度为正，水平集上梯度几乎处处为零；梯度不为零的部分局部为超曲面。零水平同理按范数的 Lipschitz 复合取弱导数。由 \(|x+y|^2\le |x|^2/(1-b_0)+|y|^2/b_0\)，得
\[
 \begin{aligned}
 E_{\mu_B}h^2-\varepsilon
  &\le \frac{E_{\mu_B}(|h'(z)|^2 K^2)}{1-b_0}
           +\frac{E_{\mu_B}(z^2 h^2)}{b_0}\\
  &\le \frac{E_{\mu_B}(|h'(z)|^2 K^2)}{1-b_0}+b_0E_{\mu_B}h^2 .
 \end{aligned}
 \tag{NTR93}
\]
取一整段线性下降即证 NTR92。也可**在给 \(B\) 后**任取分点 \(a_0=t_0<\cdots<t_m=b_0\)，令 \(d_i=t_i-t_{i-1}\)，\(s_i=\int_{t_{i-1}<z<t_i} K^2\,d\mu_B\)。优化 \(h\) 在各段的下降量，
\[
 \boxed{\quad
 \left(\sum_{i=1}^m\frac{d_i^2}{s_i}\right)^{-1}
    \ge (1-b_0)^2\mu_B\{z\le a_0\}-(1-b_0)\varepsilon .
 \quad} \tag{NTR94}
\]
任一 \(s_i=0\) 时左端为零。否则最省的下降量正比于 \(d_i^2/s_i\)，代回 NTR93 即得。与在整个区间用同一斜率相比，某处很大的响应未必能够补上另一处很低的响应。这一步直接用 NTR74 的同时性，不在读到本次 \(u\) 后另改测度。

还可给一个逐层的指数率。若在等宽的 \(m\) 个小区间都满足
\[
 s_i\le \frac{(1-b_0)^2(b_0-a_0)^2}{4m^2}
                 \,\mu_B\{t_{i-1}<z<t_i\},
 \qquad
 \boxed{\quad \mu_B\{z\le a_0\}\le5^{-m}+\frac{\varepsilon}{1-b_0}.\quad}
 \tag{NTR95}
\]
第一项是前提。对第 \(i\) 段单独降低，NTR93 中统一用 \(b_0\)。记 \(p_i=\mu_B\{z\le t_i\}\)，即有 \(p_i\ge5p_{i-1}-4\varepsilon/(1-b_0)\)。迭代后以 \(p_m\le1\) 收尾。如果只在联合平均控制每个 \(s_i\)，取确定分点，先按好边界平均 NTR93，换回未删概率时对 \(p_{i-1}\) 只再损一份坏边界质量，同一递推仍成立，右端误差常数相应加大。

### 11.1　单位矩阵时，层内只看一个方向

取 \(A=1\)。在 \(z>0\) 的点令 \(v=\Delta/|\Delta|\)。对每根中截面横边 \(e\) 记 \(T_e^x\) 为以它为内横边的左右两张磁面半迹之和，条件期望差写作 \(\Delta E\)，先给 \(w,u,B\)，再减去参考端或只给 \(w,u\) 的相应期望。协方差差 \(\Delta\operatorname{Cov}\) 也按此顺序。则恰好有
\[
 \boxed{\qquad
 K=\frac{1}{2\ell}
    \left|\left[-\operatorname{diag}_e\{\Delta E(T_e^x)\,1_3\}
                +\beta\,\Delta\operatorname{Cov}(J,J)\right]v\right|.
 \qquad} \tag{NTR96}
\]
每个相关面只用一根中截面横边，固定其它边后该面是该单位四元数上的实线性函数。在单位三球上，沿任意单位速大圆求两次导数，得到该函数的负值，故协变 Hessian 为负函数值乘度量。不同中截面横边没有直接混合项。对 NTR77 的均值再微分，归一密度导数给 \(\beta\operatorname{Cov}(J,J)\)，两参考的 \(D_uT_w\) 以及它的全部二阶导数相消。只给 \(w,u\) 时也直接在原外权下求导，外权不读 \(u\)。于是 \(D^{\rm LC}_u\Delta\) 是显示的实对称矩阵，\(D_u|\Delta|=(D^{\rm LC}_u\Delta)^*v\)。这一步用 Levi-Civita 导数，避免把非交换标架连续左导的非对称部分错当 Hessian。分开对角项和协方差取绝对值可能丢掉主要抵消。

例如取 \(a_0=1/4,b_0=1/2\)。若原根有正概率达到 \(\sqrt{\beta}|\Delta|\le\sqrt{\ell}/2\)，则在 \(\sqrt{\ell}/2<\sqrt{\beta}|\Delta|<\sqrt\ell\) 上，NTR96 的方向平方在除以 \(4\ell^2\) 后的**未归一**真均值至少为该小力概率的 \(1/64\) 减指数小量。高于 \(\sqrt\ell\) 的整个区域不必检查。选 \(M_*=M_{B_*}\) 时此式的两个均值、两组协方差和同一截面的参考谱都只由原开条给出。它没有证明真实小力概率有正下界，也没有证明层内方向平方可小到矛盾所需。


## 十二　先按真实一栏作条件平均，只付剩下的正谱

这一步直接改进小响应时的 NRX117 路线。只需一张自伴表，没有附加谱隙假定。它也适用于任何给公参后由正交互核和两单栏因子组成的联合律。下文固定 \(w\)，取 \(B\) 作一栏，\(u\) 作另一栏，\(p,q,k_B\) 按第十节。允许用 \((w,B,u)\) 乃至整根作任意保留，逐个 \(w\) 保留质量 \(\tau>0\)。归一后在两栏上的律记作 \(r\)，边缘为 \(\lambda(dB),r^u(du)\)，写 \(r_B(du)=r(du\mid B)\)。原条分母和对数始终用 **\(k_B\)**，不改成 \(r_B\)。两次抽样的两个端值各含一整对左右端。

在 \(L^2(\lambda)\) 取去均值投影 \(P\)。核的积分以 \(\lambda\) 为底。定义一张**有符号**的表以及相应算子
\[
 \begin{split}
 J_r(B,B')&=\int [r_B(du)-r_{B'}(du)] \log\frac{k_B(u)}{k_{B'}(u)},\\
 H_r&=-\tfrac12 P J_r P,\qquad
 s_1\ge s_2\ge\cdots>0\quad\text{为 }H_r\text{ 的全部正根。}
 \end{split} \tag{NTR97}
\]
无删减或仅按 \(B\) 保留时，\(J_r\) 为两个方向的相对熵之和。一般删减后可能为负。连前一种情形也没有假定 \(H_r\) 正半定。它的非零谱只需从一个端值空间计算。以下代价按此真实底计算，
\[
 \begin{split}
 G(s)&=\min_{t\ge0}\left(\tfrac12\log(1+t)+\frac{s}{1+t}\right)
   =\begin{cases}s,&0\le s\le1/2,\\
       (1+\log(2s))/2,&s>1/2,\end{cases}\\
 E_r\,\imath_p(u:B\mid w)
   &\le D(r^u\Vert q)+\sum_j G(s_j).
 \end{split} \tag{NTR98}
\]
尤其对 NTR2 的真实可辨支，有 \(c_1,c_2>0\)，除概率 \(Ce^{-c_2U}\) 的 \(w\) 外，**同时对所有** \(\tau\ge e^{-c_1U}\) 的保留律，
\[
                    \boxed{\qquad \sum_jG(s_j)\ge d-2U .\qquad}
 \tag{NTR99}
\]
也能交换两栏重新压缩。选择一栏后始终以另外那栏的真实条件律求均值。此处没有要求删减为直积，没有按左右端各交一份价格。

### 12.1　带精确余项的证明

给 \(B\) 另作一次任意观测 \(Y\)，在 \(r\) 下与 \(u\) 条件独立。再给 \(Y\) 独立从该后验取 \(B,B'\)，记 \(r_Y\) 为 \(u\mid Y\) 的分布。先用有限信息的观测。直接乘开 NTR97，得到
\[
 \begin{aligned}
 E_r\,\imath_p
 &= I_r(u:Y)+D(r^u\Vert q)
       +\tfrac12 E J_r(B,B')- E_{Y,B}D(r_Y\Vert k_B)\\
 &\le I_r(B:Y)+D(r^u\Vert q)+\tfrac12 E J_r(B,B') .
 \end{aligned} \tag{NTR100}
\]
事实上半份 \(E J_r\) 等于 \(E\int(r_B-r_Y)\log k_B\)。剩下的是 \(E\int r_Y\log(k_B/q)\)。后者按 \(r_Y\) 拆开给首行。原式中没有 \(D(r_B\Vert k_B)\) 的损失。此处只要 \(r\ll p,\,dr/dp\le1/\tau\)，所需相对熵均有限，尤其 \(D(r^u\Vert q)\le\log(1/\tau)\)。

令 \(C f=E_\lambda(f(B)\mid Y)\)，\(C^*C\) 是后验重抽的一次正收缩。则
\[
 \tfrac12 E J_r(B,B')=\operatorname{tr}[(1-C^*C)H_r]
 \le \sum_j s_j\, E\operatorname{Var}(e_j(B)\mid Y) ,
 \tag{NTR101}
\]
其中 \(e_j\) 为正根的实正交单位函数。为核实迹以及对角项，以 \(du\) 为概率 Haar，置 \(a_B=dr_B/du,\ h_B=\log k_B\)，两者均在 \(L^2(\lambda\otimes du)\)。对 \(h_B\) 来自紧致严格正，对 \(a_B\) 可直接使用 \(k_B\) 有界、保留率的倒数可积。具体说 \(t_B=E_p(z_*\mid B,w)\)，则 \(\int a_B^2du\le\sup k_B/t_B\)，而 \(d\lambda=t_B\,dp^B/\tau\)，零保留端略去。把两函数分别减去按 \(B\) 平均的函数，写成从 \(L^2(du)\) 到 \(L^2(\lambda)\) 的 Hilbert–Schmidt 算子 \(A,D\)。有
\[
 H_r=(AD^*+DA^*)/2,\qquad
 \operatorname{tr}H_r=\langle A,D\rangle_{\rm HS},\qquad
 \operatorname{tr}(C^*C H_r)=\langle CA,CD\rangle_{\rm HS}.
 \tag{NTR102}
\]
这直接给 NTR101 首式，绕开任意可测核的对角取值问题。后式由 \(1-C^*C\succeq0\) 去掉负谱。也可只用 \(r_B\) 作为概率测度，在固定有限格对光滑 \(h_B\) 作绝对可和的分离展开。真根和删后根都不需格距一致的密度上界。

对所有 \(s_j>1/2\) 共作一次 \(Y_j=\sqrt{t_j}\,e_j(B)+N_j\)，\(t_j=2s_j-1\)，独立单位实高斯。其余取 \(t_j=0\) 而不观测。迹类保证实测有限。正根与常数正交。协方差上界和单坐标最佳线性预测分别给
\[
 I_r(B:Y)\le\tfrac12\sum_j\log(1+t_j),\qquad
 E\operatorname{Var}(e_j\mid Y)
 \le E\left(e_j-\frac{\sqrt{t_j}}{1+t_j}Y_j\right)^2
 =\frac1{1+t_j}.
 \tag{NTR103}
\]
代回得 NTR98。小根只按一次正迹给价。对 NTR99 先从 NTR4 丢弃指数小的 \(w\)，使剩下每个 \(w\) 的失率至多 \(e^{-3c_1 U}\)。在同一批 \(w\) 上，任取所列保留，低于 \(d\) 的概率至多 \(e^{-2c_1 U}\)，并且
\[
 E_r(\imath_p)_-\le\int_0^\infty\min(1,e^{-v}/\tau)\,dv
       =1+\log(1/\tau).
 \tag{NTR104}
\]
于是 \(\sum G\ge d(1-e^{-2c_1U})-1-2c_1U\)。选 \(c_1<1/2\) 即可。这里没有对一切保留作并的损失。对其它给定公参的正两栏也可直接用 NTR97–104，只需换成其原信息密度和相应门槛。

### 12.2　与对数分解的区别

若将 \(\log k_B(u)\) 除去单栏项后精确写成 \(\langle f(B),g(u)\rangle\)，令 \(f_0=f-E_r f,\ g_0(B)=E_r(g\mid B)-E_r g\)，视为列函数算子。则
\[
 H_r=\tfrac14[(f_0+g_0)(f_0+g_0)^*-(f_0-g_0)(f_0-g_0)^*],
 \qquad
 s_j\le \lambda_j^\downarrow\!\left(\tfrac14\operatorname{Cov}_r(f+g)\right).
 \tag{NTR105}
\]
用正项控制正根，再用全协方差式即可。NTR98 的标量 \(G\) 与 NRX32 的 \(F\) 在 \(0\le s\le1/4\) 相同，较大根有 \(F\le G\le F+1/4\)。因此可以选较好的整套上端，不能把 \(G\) 直接换成 \(F\)。允许另取 \(\log k_B\) 的一致误差 \(e\) 的近似核算 NTR97，余项由 NTR100 的 \(\frac12 E J_r\) 最多另付 \(2e\)。只在入选的原配对上控制误差不够，重抽的交叉点也要覆盖。

一个不带改权的有限例子说明条件平均可真正省下幂次。令 \(M=2^m\)，\(D_M\) 为 \(M\) 阶 Walsh 符号阵。两栏都取 \((i,\sigma)\)，\(1\le i\le M,\ \sigma=\pm1\)，均匀底，写
\[
 S_{i\sigma,j\rho}=\sigma\rho(D_M)_{ij},\quad
 p/(\lambda\otimes q)=1+\epsilon S,\quad
 v=\operatorname{arctanh}\epsilon,\quad 0<\epsilon<1 .
 \tag{NTR106}
\]
混合对数是 \(vS\)。符号表每行每列均值零，在均匀底上 \(M\) 个非零奇异值全是 \(M^{-1/2}\)。由 NTR102，\(H_r\) 有 \(M\) 个 \(\epsilon v/M\) 的正根，因而
\[
               \sum G(s_j)\le\epsilon v,\qquad
               \|vS\|_1=v\sqrt M .
 \tag{NTR107}
\]
更具体地，任何**精确** NRX116 向量分解在这同一未删底上的联合 \(\Gamma\) 至少有 \(M\) 根不小于 \((1-\epsilon)v/(2\sqrt M)\)。分别用均匀边缘中心化两侧成列算子 \(X,Y\)，\(XY^*=vS\)。记把 \(X,Y\) 上下叠置的算子为 \(Z\)。在两边函数的直和空间，
\[
  ZZ^*\succeq 2\begin{pmatrix}0&XY^*\\ YX^*&0\end{pmatrix},
  \qquad \Gamma\succeq (1-\epsilon)Z^*Z/4 .
 \tag{NTR108}
\]
首式之差为叠置 \(X,-Y\) 的正平方。后式用真实密度比的下界及两栏均值为零。由此固定 \(\epsilon\) 后精确分解的 \(\operatorname{tr}F(\Gamma)\) 至少为 \(c_\epsilon\sqrt M\)。这不排除用一致有界误差直接忽略整表，也没有把有限符号表当作 Wilson 物理实现。


## 十三　只用端面磁力的标量检验

### 13.1　正谱的磁力表示

NTR97 的混合对数可以完全消去配分。固定同一 \(w\)，在端值群积上取从 \(B'\) 到 \(B\) 的任意分段光滑路径 \(B_t\)。用 NTR84 的端面梯度，定义
\[
 T_t(u)=\beta\,E\big(\langle J_B,\dot B_t\rangle\mid w,u,B_t\big),
 \qquad
 \partial_t\log k_{B_t}(u)=T_t(u)-E_{k_{B_t}}T_t .
 \tag{NTR109}
\]
纯端项对一切 \(u\) 相同而消去。沿路径的每个开条都用 NTR3 的原耦合，内部仍然积分。于是无论如何删减，
\[
 J_r(B,B')=\int_0^1 dt\int T_t(u)\,[r_B(du)-r_{B'}(du)] .
 \tag{NTR110}
\]
若只按 \(B\) 保留或无删减，\(r_{B_t}=k_{B_t}du\) 可沿整条路径用原律延拓。再对积分权求导，得
\[
 J_r(B,B')=\int_0^1\!\!\int_0^1
        \operatorname{Cov}_{k_{B_s}}(T_s,T_t)\,ds\,dt .
 \tag{NTR111}
\]
外层是 \(k_{B_s}\)，两个函数的内层开条分别使用 \(B_s,B_t\)。不能将 NTR111 替换为对角方差积分。所有不在实际根上的点只用于真实端值之间的积分恒等式。

同背景的实高斯中，按 NTR88 写 \(k_B=N(m_B,P_1^{-1})\)，只在未删底检验。此时 NTR97 的表是 \(|m_B-m_{B'}|_{P_1}^2\)，正谱整个由 \(\operatorname{Cov}(P_1^{1/2}m_B)\) 给出。因此
\[
 \sum G(s_j)\le\operatorname{tr}\{P_1(P_0^{-1}-P_1^{-1})\}
   \le\sum_{j,k,{\rm 分量}}\frac{\operatorname{sech}^2(m_r\gamma)}
                                 {1-\operatorname{sech}^2(m_r\gamma)}
   \le C_r e^{-c r/b}.
 \tag{NTR112}
\]
这里不必单独控制电纵模的裸方差。\(P_0^{-1}-P_1^{-1}\) 等于条件均值的协方差，来自全方差式。第二步先对正定序作逆再乘同一精度取迹。有限高斯模型中可直接对 \(m_B\) 用有限秩式，NTR102 的紧致论证无需搬到无限空间。三色逐色计数。没有在真实 \(SU(2)\) 上假定这一上端。

### 13.2　只积单份条件方差，允许先公开一份端值读数

另有一条不需计算谱、不取两个不同参数的交叉协方差的检验。给 \(w\)，对联合端值 \(B=(l,r')\) 作任意观测 \(Y\sim Q_B\)，在真实 \(p\) 下给 \(B\) 后独立于 \(u\)。取预定的概率 \(\rho_w\) 支配 \(Q_B\)，再仅按 \(Y,w\) 生成任意参考端 \(B'\)。允许从 \(Y\) 后验重抽。定义
\[
 a(B,Y)=\log\frac{dQ_B}{d\rho_w}(Y),\qquad
 \alpha(B,B')=\int\sqrt{k_B k_{B'}}\,du,\qquad
 V_t=\operatorname{Var}_{k_{B_t}} T_t .
 \tag{NTR113}
\]
观测可以是常数，\(B'\) 即可为预定的固定端。也能用有限码表，\(\rho_w\) 取均匀，至多 \(e^{d-2U}\) 个可能读数。以下失率始终按原 \(w,B\)、读数和参考的联合律计算。

按 NTR4，在该实验中
\[
 \Pr\left\{\log\frac{k_B(u)}{k_{B'}(u)}<d-a(B,Y)-U\right\}
       \le Ce^{-cU}.
 \tag{NTR114}
\]
确实 \(E[e^{-a}k_{B'}(u)/q(u)\mid w]\le1\)。换回参考读数后，\(B'\) 与 \(u\) 独立且 \(u\) 按真实 \(q\) 分布，可能缺失的 \(dQ_B/d\rho_w=0\) 区域只能使非负积分减少。就 NTR114 的失守事件给 \(w,B,Y,B'\) 作一次 Markov，再对低似然集用 Cauchy，故除 \(Ce^{-cU}\) 外凡 \(a\le d-2U\) 都有 \(\alpha\le Ce^{-cU}\)。这是给实得端值的开条重叠。它没有给热迹作额外假定。

由 NTR109，\(L^2(du)\) 单位球上 \(t\mapsto\sqrt{k_{B_t}}\) 的速率为 \(\sqrt{V_t}/2\)。故同一批通过的端值对上，同时对连接它们的**所有**分段光滑路径，
\[
 \boxed{\quad
 a\le d-2U\quad\Longrightarrow\quad
 \left(\int_0^1 V_t\,dt\right)^{1/2}
 \ge\int_0^1\!\sqrt{V_t}\,dt\ge 2\arccos\alpha\ge \pi-Ce^{-cU}.
 \quad} \tag{NTR115}
\]
中间一步直接对移动单位向量与起点内积的反余弦求导。速度垂直于本点向量，起点在切空间的投影长度正好消去分母，重合处取极限。推论也可用 NTR74 同时处理预定表。若以 \(V_t\) 定义路径长度，对数大小小于 \(d-2U\) 的表，其半径固定小于 \(\pi\) 的球并只能覆盖指数小的真端值质量。这里只用长度的下确界，不要求该度量非退化。

例如取任意按 \(w\) 选的向量 \(Z(B)\)，两端可共用坐标，\(Y=Z+N\) 加独立单位高斯。NTR31–33 中取 \(\rho_w=N(m,D)\)，\(m=E Z,\ D=1+\operatorname{Cov}Z\)，均按 \(p^B\) 算。除 \(e^{-U}\) 外 \(a\le(\sqrt{c(Z)}+\sqrt U)^2\)。故在 \(c(Z)\le (1-\epsilon)d\) 的端值上，NTR115 只有全局指数小的例外。如果给定 \(w\) 后的 \(\log\det D\le2(1-\epsilon)d\)，则 \(c(Z)\le(1-\epsilon/2)d\) 的概率至少 \(\epsilon/(2-\epsilon)\)。尤其允许后验重抽，确定地用任意规则连接。由 NTR100 还同时得到另一量级，
\[
             \boxed{\quad
       \log\det D+E J_p(B,B')\ge 2d-O(1).
             \quad} \tag{NTR116}
\]
这条均值式只对后验重抽，除指数小的 \(w\) 外成立。无删减时 NTR4 和条件负尾给 \(E(\imath_p\mid w)\ge d-O(1)\)。NTR115 只要单份方差，采取固定正阈值，NTR116 要异参乘积，可以检出 \(U^2\) 量级。若预先给任一固定正质量的保留事件，NTR115 的原例外率除以其概率即可，保留后的真实条件律不拿来代替这条路径中的 \(k_B\)。

同背景 Maxwell、未观测、两真端独立时，直线连接下 \(T_t\) 的中心化就是条件均值变化对应的高斯得分，
\[
            V_t=|m_B-m_{B'}|_{P_1}^2,\qquad
            E\int_0^1 V_t\,dt\le 2 C_r e^{-c r/b} .
 \tag{NTR117}
\]
最后一步用 NTR112。此处两份端的全部真实相关均保留在各自的条件抽样内。一般 Wilson 模型中，\(V_t\) 只看沿一次端变动的磁力在给定中截面后的条件均值起伏，直接取全端力涨落作为上端可能引入很大的局部项。


## 十四　一根真场上的纯磁能量起伏

若愿意只改变选定截口的磁面系数，可以不用端值路径，也不用对端值微分。还可同时处理任意多道内截口。固定 NTR5 的外口，向里取任意有限组依距离排列、互不重合且嵌套的双侧截口，最外口编号为 \(m\)，各口互相隔至少两格。沿 NTR3 给 \(w,B\)，其余面不变，只让各口内时刻的跨口面取
\[
 S_j=\beta\sum_{p\ {\rm 跨第}\ j\ {\rm 口}}\Re U_p,\qquad
   \text{对数权中把 } S_j \text{ 换成 }\lambda_j S_j,\quad
                 0\le\lambda_j\le1 .
 \tag{NTR118}
\]
记相应开条的中截面密度为 \(k_{\boldsymbol\lambda}\)。只关最外口时，中截面对 \(B\) 完全独立，记其密度为 \(k_0(w)\)，与选了哪些内口无关。在其它口全开时它只需要外口内部的磁面和时间链。由 NTR4 换一次预测，实得根 \((w,B,u)\) 有
\[
 \begin{aligned}
 \boxed{\displaystyle
 \int_{[0,1]^m}\!\!
   \left[\operatorname{cum}_{\boldsymbol\lambda}(S_1,\ldots,S_m\mid u)
          -\operatorname{cum}_{\boldsymbol\lambda}(S_1,\ldots,S_m)\right]
                         d\boldsymbol\lambda
             =\log\frac{k_B(u)}{k_0(u)} }\ \ge d-U
 \end{aligned} \tag{NTR119}
\]
除概率 \(Ce^{-cU}\) 外，对同一外口的**一切内口组同时成立**。这里两份累积量都给 \(w,B\)，按对数矩母函数的混合导数定义。第一份还钉住实得 \(u\)，第二份积分掉 \(u\)。一口为均值差，两口为两份相隔固定距离的标量协方差之差。与 [NRX14–16](../physical-response199/README.md) 的端面变分相比，这里全用横跨内部截口的纯磁面，只用两份积分，外口一经固定即可遍历全部内口。

证明是在同一有限格上对 \(\log k_{\boldsymbol\lambda}(u)\) 逐参求导后积分。若某内口已关，NTR8 的几何分隔在零源下给出中截面密度与所有更外面的强度无关，故在角点交替和中按最外口的开关两两相消。只余两项。这对依格增多的有限口数仍是恒等式，但口数增多时不承诺各口仍隔固定物理距离。各面先按整口求和，不能先取绝对值再期待紫外抵消。

一口还可只看方差。写 \(S=S_1\)，按 \(\lambda=1\) 端展开至零，
\[
 \log\frac{k_B(u)}{k_0(u)}
 = E_1(S\mid u)-E_1 S+
      \int_0^1\lambda\,[\operatorname{Var}_{\lambda}S
                       -\operatorname{Var}_{\lambda}(S\mid u)]\,d\lambda .
 \tag{NTR120}
\]
再按原 \(k_B\) 积分，首项消去。除指数小的 \((w,B)\) 外，
\[
 \boxed{\quad
 \int_0^1\lambda\,[\operatorname{Var}_{\lambda}S-
       E_{u\sim k_B}\operatorname{Var}_{\lambda}(S\mid u)]\,d\lambda
       =D(k_B\Vert k_0)\ge d-U-O(1) .
 \quad} \tag{NTR121}
\]
下端用 NTR119 的条件失率以及 \(E_{k_B}(\log(k_B/k_0))_-\le1\)。内层 \(u\) 按原耦合送入各个弱化开条。若改成按当时的 \(k_\lambda\) 平均，被积差改为 \(V_\lambda=\operatorname{Var}_{k_\lambda}E_\lambda(S\mid u)\ge0\)。此时由 NTR115 同一球面证明只直接得到
\[
          \int_0^1\sqrt{V_\lambda}\,d\lambda\ge\pi-Ce^{-cU},
           \qquad \int_0^1 V_\lambda\,d\lambda\ge\pi^2-Ce^{-cU}.
 \tag{NTR122}
\]
这里重叠用 NTR119 的条件失率估计，导数是 \(E_\lambda(S\mid u)-E_\lambda S\)。没有把 NTR121 的带号量级送给 NTR122。NTR119–122 使用的端点和中截面取自原条，插值开条在弱化的磁作用下重算；原耦合的检验见 NTR97–117。


## 十五　直接用于 ESL93，四道缺口只看相邻一个时刻

最后把第十二、十三节放在 [ESL91–95](../physical-slices199/README.md) 的更短私有读数上。这时连三边磁路径都可从被测量中删去。以下另起局部符号。

按 ESL91 取时间规。在两底各去位于 \(\pm r/2\) 附近、宽 \(g=H_4U^{-1/3}\ge4b\) 的两个横向开缝，读一端落入缝内的所有底片空间边为 \(j=(j_1,j_2,j_3,j_4)\)。其它底边和左右两个完整端读数全部给出为 \(Z\)，只把 \(j,u\) 留作两栏。记 \(k_j=p(u\mid Z,j)\)。缝与中截面相隔至少 \(r/3\)。由 ESL91–93，NTR4 以 \((Z,j)\) 替 \((w,B)\) 成立，门槛仍为 \(d\)。这一步额外调用了 ESL92 的给号分离，不能仅由 NTR4 在删去水平资料后推出。

对每个缺口里的边，取同一正空间边在**向室内一步**时的单位四元数 \(V_e\)。底部取时刻 1，顶部取时刻 \(n_b-1\)，不要对顶边再取逆。令
\[
       A(j,u)=E(V\mid Z,j,u),\qquad \bar A(j)=E(V\mid Z,j).
 \tag{NTR123}
\]
以上两个量均按给定边界在 NTR3 积分，前者多钉中截面。所有直接读 \(j\) 的空间面只在本底上，纯给定量在归一化中整个消失。涉及内部的对数权恰多 \(\beta\langle j,V\rangle\)。所以沿任何真实群路径 \(j_t\)，在 \(Z\) 不变时，
\[
       \boxed{\quad \partial_t\log k_{j_t}(u)
             =\beta\langle\dot j_t,A(j_t,u)-\bar A(j_t)\rangle .\quad}
 \tag{NTR124}
\]
这里用四元数的嵌入速度和实内积。内积先在同一根的相应列标架中算，再对各列求和。

* **删根后的正谱。** 给 \(Z\) 后按整根任意保留，所得律仍记为 \(r\)，\(r_j=r(du\mid j,Z)\)。只需把 NTR97 的表换成
\[
 J_r(j,j')=\beta\int_0^1
     \left\langle\dot j_t,\int A(j_t,u)\,[r_j(du)-r_{j'}(du)]\right\rangle dt,
 \qquad \sum_i G(s_i)\ge d-2U.
 \tag{NTR125}
\]
路径从 \(j'\) 到 \(j\)。谱与门槛的量词全同 NTR99。四缝作为一栏统一压缩，已给出的两侧端值、另一底、同根各缝之间的相关全保留。

* **只看一个投影的方差。** 按 NTR113 从 \(j\) 作联合读数并预测 \(j'\)。在 \(a\le d-2U\) 的点，除全局指数小的例外，同时对一切连接路径，
\[
 \boxed{\qquad
 \beta\int_0^1\sqrt{\operatorname{Var}_{u\sim k_{j_t}}
              \langle\dot j_t,A(j_t,u)\rangle}\,dt\ge\pi-Ce^{-cU}.
 \qquad} \tag{NTR126}
\]
这一项只有一个条件均值的标量投影。全 \(V\) 自身的条件涨落并没有如此小的要求。采用固定预填时不必知道任何外核，开条内 \(u\) 必须按当下的 \(k_{j_t}\) 积去。

* **一次只动一道的实得检验。** 固定 \(Z\) 的预填 \(j^0\)。按任意顺序把四缝逐一从 \(j^0\) 改到实得 \(j\)，第 \(i\) 段只动当前缝，其路径记作 \(j_{it}\)。在同一根真实 \(u\) 上，除概率 \(Ce^{-cU}\) 外，
\[
 \boxed{\quad
 \max_{1\le i\le4}\ \beta\int_0^1
       \langle\dot j_{it},A(j_{it},u)-\bar A(j_{it})\rangle\,dt
                      \ge d/4 .
 \quad} \tag{NTR127}
\]
确实四段相加就是 \(\log(k_j(u)/k_{j^0}(u))\)，按 ESL91 的预定预测直接得 \(d\)。不扣换分母损失，且**同时**对一切顺序、所有路径成立。NTR126 的同一分段走法还有至少一段的长度达到 \(\pi/4-Ce^{-cU}\)。这两个较大段未必相同，未动的三缝混合使用原值和预填值，没有保证在另三缝全取实得值时某一固定缝仍有大响应。若采用报告后的随机预测，NTR127 右端可取 \((d-a-U)/4\)，用 NTR114。

* **允许弱化一步时间键时的方差差。** 仍用 \(j^0\)，将只作用于 \(V\) 的端源改成 \(\beta[(1-t)j^0+tj]\)。此处按实向量线性插值，不是群路径，等价于逐边改端值并把相应一步时间耦合乘以插值向量的模，零向量时切掉该耦合。其余内部项保持。令 \(S=\beta\langle j-j^0,V\rangle\)。同 NTR120–121 得，除指数小的 \((Z,j)\) 外，
\[
 \boxed{\quad
 \int_0^1 t\left[\operatorname{Var}_t S-
      E_{u\sim k_j}\operatorname{Var}_t(S\mid u)\right]dt
     =D(k_j\Vert k_{j^0})\ge d-O(1).
 \quad} \tag{NTR128}
\]
这里原 \(k_j\) 的作用是把实得检验按同一端值平均，ESL91 的失率已对给定 \(Z,j\) 作 Markov。若不许修改任何耦合，用 NTR124–127 即可。

对以上读法可以给一个不依赖各缝彼此独立的高斯反查。在 ESL95 同背景实高斯里，令 \(P_c\) 是给 \(Z,j\) 后的 \(u\) 精度，\(m_j=E(u\mid Z,j)\)，\(s_i\) 是给 \(Z\) 后 \(P_c^{1/2}m_j\) 的协方差根。此处不删根。NTR97 的表仍是两均值之差的 \(P_c\) 范数平方。由正定高斯条件熵公式和 ESL95，
\[
 \sum_i G(s_i)\le\sum_i s_i
 \le\prod_i(1+s_i)-1=e^{2I(u:j\mid Z)}-1
          \le C_r e^{-c r/b}.
 \tag{NTR129}
\]
取给 \(Z\) 后独立重抽的 \(j^0\) 并同时作直线连接，NTR126 左端的平方均值及 NTR128 的相对熵均值分别为 \(2\sum s_i,\sum s_i\)。这里对照的线性高斯端源带相应的二次作用系数。未将联合小响应分摊到四个不同时动的段，缝间抵消仍是可能的。


## 十六　回到 PA49 原来的一条，只需双端联合上的正谱

这里保留 PA34–49 自己的 \(w\)、两侧时间键、上下底和原坐标，直接处理 \(l,r'\) 两端，没有加中央读数。不能在单条上先假定 \(\imath(l:r'\mid w)\) 高。以下直接用 [NRX118–122](../physical-response199/README.md) 的正核比较，把选择比较坐标的步骤做成谱公式。

给 \(w\) 后按原两端联合任意保留，质量 \(\tau\)，所得律为 \(\lambda(dz)\)，\(z=(l,r')\)。写 \(h=\log M_w^0\) 或 \(\log M_w\)。用两份可能入选的真配对定义
\[
 \begin{split}
 \Delta_h(z,z')&=h(l,r')+h(\tilde l,\tilde r)-h(l,\tilde r)-h(\tilde l,r'),
                \quad z'=(\tilde l,\tilde r),\\
 \widehat H&=-\tfrac12 P_\lambda\Delta_h P_\lambda,
       \qquad P_\lambda f=f-E_\lambda f .
 \end{split} \tag{NTR130}
\]
这里 \(h(l,r')\) 的 \(r'\) 就是第一对的右端。只要实际换配的表，故也可先用真实端值之间的混合变分求表。两根的共同底必须是同一 \(w\)。和 NTR97 相比，NTR130 尚未把 \(r'\) 给 \(l\) 作条件平均。令 \(\widehat s_i>0\) 为 \(\widehat H\) 的全部正根，记
\[
 \begin{split}
 \Phi(s)&=\min_{b'>0}
   \left\{\log\frac{1+b'}{2\sqrt{b'}}+\frac{4s b'}{1+b'}\right\},\quad
 b'_s=(\sqrt{1+16s^2}+4s)^{-1},\\
 0\le \Phi(s)&\le\min\{2s,\ \tfrac12\log(1+8s)+1/2\}.
 \end{split} \tag{NTR131}
\]
导数符号是 \(b'^2+8s b'-1\) 的符号，正根即所列最优参数。上端分别代 \(1,(1+8s)^{-1}\)。则有 \(c_1,c_2>0\)，对每个预定保留规则，
\[
 \boxed{\quad
 \Pr_\Sigma\left\{\tau\ge e^{-c_1U},\
       \sum_i\Phi(\widehat s_i)<D_1/4-3U\right\}
       \le Ce^{-c_2U},\qquad D_1=5d .
 \quad} \tag{NTR132}
\]
这是在 PA49 的同一单条上的检验。只取保留后的真实联合，自伴表的负根全部可删。由 NTR105 同样的和、差展开，精确分解时 \(\widehat s_i\le\lambda_i^\downarrow(\Gamma)\)，此处右边只比较正根。NTR131 的小根系数为二，不能声称逐根优于 NRX117。优势是可以直接对有符号换配作谱计算，不再搜分离分解，也不需按两个真实边缘的积取奇异值。

**证明。** 在每个有限格上 \(h\) 是紧群乘积上的光滑函数。用有限张光滑图、单位分解并延拓到周期盒，足够多次 Fourier 分部积分给绝对一致可和的分离展开，常数可依格。故 \(\widehat H\) 为迹类。写其全部非零实谱为 \(\sigma_i,e_i\)，按 \(\lambda\) 正交归一。则对 \(\lambda\otimes\lambda\) 几乎处处，
\[
 \Delta_h(z,z')
     =\sum_i \sigma_i(e_i(z)-e_i(z'))^2
     \le \tfrac14\|W(z)-W(z')\|^2,\qquad
 W_i=2\sqrt{\sigma_i}\,e_i\quad(\sigma_i>0).
 \tag{NTR133}
\]
要核实对角项，可以对任一可测集 \(A_0\) 在左边乘其指示算子。绝对一致可和的原分离展开给
\(\operatorname{tr}({\bf1}_{A_0}\widehat H)=\int_{A_0}\widehat H(z,z)d\lambda\)，谱展开给同一值为 \(\int_{A_0}\sum_i\sigma_i e_i^2d\lambda\)。正负部分分别可积。故对角的两式几乎处处相等，非对角用平方可积核的唯一性。最后 \(\Delta_h(z,z)=0\) 使中心化后的平方差恰还原原表。没有假设删减以后的支撑是矩形。

取支撑为实际保留密度严格为正且上述特征坐标平方可和的集，在外面把价格置无穷。按 PA48 的可测选基，先对有限个正根使用 NTR131 的最优参数，其余用一。NRX121 取 \(m=0\)，\(a=0\) 或用 PA34 时 \(a=2L^{-D_0}\)。相应点价和保留均值为
\[
 C_0(z)=2a+\sum_i\left[
  \log\frac{1+b'_i}{2\sqrt{b'_i}}
     +\frac{4\widehat s_i b'_i}{1+b'_i}e_i(z)^2\right],
 \qquad E_\lambda C_0=2a+\sum_i\Phi(\widehat s_i)
 \quad\text{在全部优化后。} \tag{NTR134}
\]
未优化尾部的点价按 \(2\widehat s_i e_i^2\) 求和。各对数常数非负，且最优时至多 \(2\widehat s_i\)，特征平方系数至多 \(2\widehat s_i\)。故原支撑上取极限时 \(C_0\) 几乎处处收敛，NRX120 用 Fatou 仍成立。若在同一支撑上只知 \(h\) 对原对数作用有一致误差 \(e\)，用 \(a=2e\) 即可，四个角都要满足该误差。

注意 NTR133 是在同一给定 \(w\) 的入选联合上几乎处处。PA44 给 \(\Omega\) 后本条两端的条件律仍对原 Haar 积绝对连续，放开 \(\Omega\) 后再给 \(w\) 是这些密度的混合。因此几乎每个 \(\Omega\) 下限制到上述支撑的本条两端律对 \(\lambda\) 绝对连续。给 \(\Omega\) 的两次独立真抽也相应对 \(\lambda\otimes\lambda\) 绝对连续。足以在 NRX120 的二次积分里用 NTR133，无需改成交叉点也入选。四条按 PA44 共墙，用张量积和 NRX122 得本条 \(C_0\ge D_1/4-3U/2\) 除指数小。再扔掉指数小的 \(w\)，保留质量至少 \(e^{-c_1U}\) 时条件失率仍指数小。用 \(C_0\ge0\) 取保留均值，吸收 PA34 的误差即得 NTR132。此处的保留规则在转移四条前预定，和 NTR99 在同一批 \(w\) 上对所有删减同时成立的理由有别。


**原两端的 Maxwell 比较。** 仍在固定同背景的实高斯格上，不删根。NTR64 的层长改为整条横长 \(2rL+O(1)\)，按同一公式写 \(D,\Theta\)，并记
\[
 P_{\rm op}=\begin{pmatrix}D&-D\Theta\\-D\Theta&D\end{pmatrix},
 \quad K=\tfrac12\begin{pmatrix}0&D\Theta\\D\Theta&0\end{pmatrix},
 \qquad
 \sum_i\Phi(\widehat s_i)
 \le 2\operatorname{tr}(K_+P_{\rm op}^{-1})
 =\sum_j\frac{\theta_j}{1-\theta_j}
 \le C_r e^{-c r/b}.
 \tag{NTR135}
\]
这里的外部高斯作用允许同时耦合左右端，只要求附加精度半正定。因而真实端值向量的协方差 \(\Sigma_z\preceq P_{\rm op}^{-1}\)。对数作用的混合项为 \(l^*D\Theta r'\)，故 NTR130 的中心化核是 \((z-Ez)^*K(z'-Ez)\)。将 \(K\) 换成正部后控制全部正根之和，所得迹为 \(\operatorname{tr}(K_+\Sigma_z)\)。取两端和、差坐标得显示的等号，最后用 NTR66 的几何和。该比较保留纵向的 \(c_0\)，未要求左右端真实独立，也未把非紧对照替换为原 Wilson 端律。

## 十七　怎样用这些结论，怎样复算

* 对 PA49 的原几何，若一批固定正质量的 \(w\) 允许保留固定正质量、在 NTR132 中达到 \(o(b^{-6})\)，即可排掉 NTR2。也可用 \(2\sum_i\widehat s_i\) 或 NTR131 的逐根较小上端。它检验的是**原条两端的联合换配**。
* 对 ESL93，优先查 NTR126 的单投影。若某种预定填法及连接在固定正质量的原边界上使左边低于 \(\pi\) 固定正量，即出矛盾。若更易按根测 NTR127，只需在固定正质量的根上给出一种顺序，使全部四段均为 \(o(b^{-6})\)。不要求原边界处处满足此式。NTR125 给另一种可删减的谱检验。
* 若更易控制相隔正距的两份磁面，NTR119 的两口式直接验两份标量协方差的差，NTR17、47、55 分别给向量差、带一次熵和不带熵的协方差平方检验。用 NTR92 而已有谱下端时，只查小力层也够。各量中给定的数据、实际积分律以及允许的改动不同，不能把一个量的阈值套到另一个上。

在本目录运行以下命令。

```sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
```

[独立复算](./check.py)核式号、相对链接和全部定理名，检查有序群路径、逐面分隔、真联合删减、混合导数、高斯积分、双向反馈、纵横模、层内截幅、带符号条件谱及稀疏支撑的换配正谱。末段用 260 个有限删后律、六种 Walsh 阶数、四缝的 72 种参数与次序组合、90 个稀疏换配表等复算。固定种子、有限矩阵、数值积分和有限例子都没有用来估算连续极限的真实 Wilson 上端。

[Lean 复算](./Audit.lean)使用只读 VerifiedCore 的 Lean 4.32.0 和本地库，共 133 条定理，警告作错，逐条核公理。所证范围是有限和、标量不等式、若干求导、矩阵估计逐项所需代数及余项。实际场的分离、连续概率与随机积分、算子迹、正谱转移和物理极限按正文论证。没有把本文全篇或前稿条件形式化。

**仍缺的输入。** 紧致 \(SU(2)\) 原史上，尚无以上任一项足以造成矛盾的统一实际物理上端。非紧高斯、固定临界宽和紧致对照只按第八、九节所述范围使用。结论均以前稿的可辨子列为前提，未处理不可辨支、一般普通峰或零动量堆积，未跨过单尺度 32，未证指定相的质量隙。

