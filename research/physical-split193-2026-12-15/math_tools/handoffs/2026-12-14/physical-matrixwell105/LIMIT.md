# 交换谷内的离散桥、热迹与谱

本页完成[总稿 (M2)](README.md)，并给出只需比较倍时长配分比的回传引理。

## 1　离散桥在大半径处的一致上端

令 \(V(w)=\frac{V_s}{2}\sum_{i<l}|[w_i,w_l]|^2\)，
\(p_s(x,y)=(V_s/(2\pi s))^{d/2}\exp(-V_s|x-y|^2/(2s))\)。
\(O\) 为 \(k\in G\) 的同时伴随作用，端点 \(w_T=Ow_0\)。
固定 \(0<\tau_-\le T\delta=\tau\le \tau_+<\infty\)。
记底链和最大值为
\[
 d\mu_{\delta,O}=\prod_{j=0}^{T-1}p_\delta(w_j,w_{j+1})\,dw_j,
             \qquad R=\max_j |w_j|.
\]
底链全空间总质量可无穷大。存在 \(c,c_0,C>0\)，对 \(L\ge1,\ \delta L\le c_0\)，
\[
  \int_{L\le R\le 2L}
          \exp\!\left(-\frac12\delta\sum_j V(w_j)\right)d\mu_{\delta,O}
               \le C e^{-c L}.                                     \tag{L1}
\]
端点可有任意扭角，常数对它一致。

固定起点 \(a\)，剩下是 \(p_\tau(a,Oa)\) 乘高斯桥。
若 \(|a|\le L/2\)，端点线段始终在 \(L/2\) 球内，
偏差桥的最大值尾给 \(C e^{-c L^2}\)。可逐坐标写偏差为
\(B_s-(s/\tau)B_\tau\)，用普通布朗运动的反射界。
若 \(L/2<|a|\le 2L\)，取 \(|a_i|\ge L/(2\sqrt3)\) 的一个空间方向。
在前 \(\tau/8\) 内，该方向端点线段长度至少为 \(3|a_i|/4\)。
除概率 \(C e^{-c L^2}\) 的事件，整段上 \(|w_i|\ge c L\)。
固定此方向的整条路径，取另一方向 \(l\ne i\)。
各方向的偏差桥相互独立。只用这对方向在前 \(\tau/8\) 上的势能。
对方向 \(l\) 的桥连同它的 \(p_\tau(a_l,Oa_l)\)，在所用区间之后的自由核
有固定上端，故这一段可按自由布朗运动从 \(a_l\) 出发计算。
其余未用的方向也只付有界自由核。这里 \(Oa_l\) 表示单色空间上的同一伴随旋转。

把前段分成整块，每块 \(N=\lceil1/(\delta L)\rceil\) 步。
去掉不足一块的尾。对充分大 \(L\) 至少有 \(c L\) 个整块。
每块固定其左端，取 \(q=1,\dots,N\) 的代价值。可以取最后一个整块的右端
不超过 \(\lfloor T/8\rfloor\)，所以每个代价值在原和里只计一次。
方向 \(l\) 在这些点的自由高斯协方差为
\(C_{qu}=\delta\min(q,u)I_D/V_s\)。
对应的正半定二次型阵可取
\[
       B=\operatorname{diag}_{q}
             \big[(V_s\delta/2)
              \operatorname{ad}(w_{i,q})^\dagger\operatorname{ad}(w_{i,q})\big] .
\]
下标 \(q\) 在每块重新起算。因为
\(\|\operatorname{ad}Y\|_{\rm HS}^2\ge c|Y|^2\)，
\[
 \operatorname{Tr}(CB)\ge c\delta^2 L^2\sum_{q=1}^N q\ge c'>0 .
\]
对任意左端，非中心高斯的 \(\exp(-X^\dagger B X/2)\) 积分至多
\(\det(I+C^{1/2}BC^{1/2})^{-1/2}\le(1+c')^{-1/2}<1\)，由配方立得。
逐块用 Markov 性，从最后一块开始估至第一块，给 \(C e^{-c L}\)。
再积起点至多 \(C L^d\) 的体积，缩小 \(c\) 得 (L1)。
这一步只用到李中心为零。即使起点的三个分量全部交换，估计仍然有效。

## 2　连续算子和其迹

对任意正时间 \(s\)，固定起止点 \(a,b\) 的离散链乘上
\(\exp(-\delta\sum_j V(w_j))\) 后的核在 \(T\delta\to s\) 时趋于
\[
  K_s(a,b)=p_s(a,b)\,
          {\mathbb E}_{a\to b,s}\exp\!\left(-\int_0^s V(w(r))\,dr\right).
                                                                  \tag{L2}
\]
只需在单位区间上用同一连续偏差桥，作端点线性插值和方差缩放。
在端点、正时间的任意紧集上，逐样本的 Riemann 和一致收敛，
因指数不超过一，可取期望。势能系数趋于一时也一样。
(L1) 的连续版本可对固定 \(L\) 取稍大的开壳，由桥耦合和 Fatou 得到，
或直接以连续块的 \(L^2\) 协方差重复证明。因此
\(\int K_s(a,Oa)\,da<\infty\)，壳尾对 \(O\) 一致。

为明确算子选取，先用 \(V_m=\min(V,m)\)。
对有界势把 (L2) 的指数展开后按时序积分，逐项是自由热半群与乘法
\(V_m\) 的 Duhamel 级数，算子范数有 \((ms)^j/j!\) 上端。
故其核给 \(-\Delta/(2V_s)+V_m\) 的热半群。
这些非负闭二次型递增到
\((2V_s)^{-1}\|\nabla u\|_2^2+\|\sqrt V u\|_2^2\)，定义域
\(H^1\cap L^2(V\,dQ)\)。截去无穷远再光滑化，紧支光滑函数在此型范数稠密。
对任意 \(g\in L^2\)，在型上加 \(\|u-g\|_2^2\) 后取极小元，
由弱紧性和每一固定截断的弱下半连续性，所有弱极限都是极限型的唯一极小元。
再用极小值差控制两个极小元的 \(L^2\) 距离平方，得强收敛。
故加一的逆强收敛，多项式逼近其上的 \(e^{-s(1/x-1)}\)（零点取零）
给热半群强收敛。在紧支测试函数上取 (L2) 的逐点极限，
即得总稿 (M1) 的 Friedrichs 半群。

核对称、严格正并满足半群律。由
\(\int K_s(a,a)da<\infty\)，半时长核为 Hilbert–Schmidt，故
\[
     \int K_s(a,Oa)\,da
       =\operatorname{Tr}\left(e^{-s{\cal H}}U_O\right),
          \qquad U_O u(x)=u(O^{-1}x).                              \tag{L3}
\]
用两份半时核作乘积即可，迹的循环性给同式。
对 \(K_f\) 的概率 Haar 平均就是正交投影。
严格正核使最大特征值单，因取绝对值会严格提高变号实函数的 Rayleigh 商，
两份正本征函数也不可能正交。唯一的正基态对每个 \(K_f\) 不变。
因此 \({\bf H}\) 的最低能量 \(\lambda_0\) 与 \({\cal H}\) 的相同，
其重数恰为 \(|{\cal C}|\)。这只说缩放极限中的基态簇，不主张每个原格有等重的严格零能。

## 3　实际 Haar 域的双向估计

上端先用 [FAR (F1)](FAR.md)，再用 [SLICE (S4)–(S7)](SLICE.md)
与 [SLOW (Q3)、(Q4)](SLOW.md)。
扣掉 (M3) 后，每个中心图由 \(K_f\) 上概率平均的
\[
       (1+o(1))\int
       1_{\{R\le\mathcal P\beta^{1/3-\gamma}\}}\,
       e^{-(1-C\eta){\cal V}_\delta(w)+\beta^{-\gamma/2}R}\,
       d\mu_{\delta,\operatorname{Ad}k}
\]
控制。实质上 (Q3) 的差分平方和限制也可保留。
此处 \(\delta R=o(1)\) 一致成立，故 (L1) 在所有所需二进壳上都可用。
增长因子被 \(e^{-cL}\) 吸收。先截到固定大球，再用 (L2) 和壳尾，
得到上极限至多 \(\int_{K_f}\int K_\tau(a,\operatorname{Ad}k\,a)\,da\,dk\)。
这里及下文若 \(\tau\) 不收敛，就在任一收敛子列上用其极限时间。

下端先固定 \(R\le L\)。按自由桥，除去趋零质量，
\(\max_j|\nabla w_j|\le C\sqrt{\delta\log\beta}\)。
由 (Q2) 得
\[
 \|x\|_\infty\le C_L y^C\delta,\qquad
 \|e\|_\infty\le C_L y^C\delta^{3/2}\sqrt{\log\beta},\qquad
 \|c\|_\infty\le C_L y^C\delta^2 .
\]
这些上端对每个固定 \(L\) 成立。按 SLICE 的条件高斯取 \(v\)，
有 \(\|v\|_\infty\le\epsilon\mathcal P\) 以一致趋一概率成立。
实际直接面的一阶项 \(L^{\rm dir}_{x,k,b}v\) 每个坐标的方差至多 \(C y^C/\beta\)，
因 \(A_{x,k,b}\succeq y^{-C}(L^{\rm dir}_{x,k,b})^\dagger L^{\rm dir}_{x,k,b}\)。
故其最大值至多 \(C y^C\epsilon\sqrt{\log\beta}\) 亦有一致趋一概率。
二阶余项逐面为 \(O(\epsilon^2\mathcal P)=o(\epsilon)\)，
时间常值面用 \(e\) 控制，空间常值面用 \(c\) 控制。
因此面截断及 (F2) 均满足。后者的 \(C_0\) 可以预先选大，
空间常值面的 \(C_L\delta^2=o(\epsilon)\)，时间增量的端点漂移为
\(O_L(\delta)\) 在 \(w\) 坐标，严格小于布朗增量上端，故无须使 \(C_0\) 随 \(L\) 增长。
由时间零片的空间边界又有
\(\rho(H)\le C n(\|x\|_\infty+\|z\|_\infty)=o(\beta^{-\gamma})\)，
落在对应中心图的唯一逆区。
所有上述概率陈述在 \(|a|\le L\) 的自由桥上先去掉失效事件，再乘
\(1_{\{R\le L\}}\)，不需条件在小概率的球内事件上。
(S5) 的 \(L^1\) 损失趋零，(Q4) 的指数误差在固定球内也趋零。
取内部开球、用 (L2) 后令 \(L\to\infty\) 即给下端。
各图求和按 (L3) 证 (M2)。

此证明还给下述总变差结论，供 [BANDS](BANDS.md) 使用。
在归一后，可用无误差的慢链
\(e^{-{\cal V}_\delta(w)}d\mu_{\delta,\operatorname{Ad}k}\,dk\)
和给定 \(x\) 的横向中心高斯来生成实际边，使用 (S1)、(S2) 和各点概率 Haar。
这里慢链可取 \(R\le L_\beta\) 截断，\(L_\beta\to\infty\) 足够慢，
例如 \(L_\beta=\log\beta\)。确切说，先在任意固定球上比较两份未归一密度，
共同的好事件上 \(L^1\) 差趋零，球外双方由 (L1) 一致控制到所需截断，
归一化分母趋于严格正数。乘 \(R\le L_\beta\) 让这一说法不依赖于
\(\delta R\) 很大处的自由链性质。

## 4　Wilson 转移与谱

普通 Wilson 积分的单步转移 \(\mathscr T\) 在 Gauss 不变空间上为非负自伴。
时间面卷积的单边核
\(e^{-\beta}e^{\beta\,\Re\operatorname{Tr}(g^{-1}h)/\mathrm{repDim}}\)
为正定核，因实迹给实 Gram 阵，逐项张量幂保持正定。
取乘积，作点规变平均，左右各乘空间半权，即给 \(\mathscr T\)。
时间圆就是它的幂迹，位移闭合插入酉平移。令
\(A=e^{-B_{n,\beta}}\mathscr T\)，\(m=\lfloor\delta^{-1}\rfloor\)，
\(x_j\) 为 \(A^m\) 的正特征值，含重数。
由 (M2)，对每个正整数 \(r\)，
\[
       \sum_j x_j^r\ \longrightarrow\ \operatorname{Tr} e^{-r{\bf H}} .
\]
一次矩给统一紧支集。有限测度 \(\sum_j x_j\delta_{x_j}\) 的全部矩收敛，
故弱收敛至相应极限测度，远离零再除以坐标给所有无边界谱点的区间计数。
特别按从大到小排列时，每个固定序号的特征值都收敛到 \(e^{-\lambda_j({\bf H})}\)。
于是
\[
 \boxed{\begin{aligned}
  -\delta^{-1}\log\!\left(\lambda_j(\mathscr T)/\|\mathscr T\|\right)
       &\longrightarrow \lambda_j({\bf H})-\lambda_0,\\
      Z_{T,0}/\|\mathscr T\|^T
       &=\operatorname{Tr} e^{-\tau({\bf H}-\lambda_0)}+o(1).
 \end{aligned}}                                                     \tag{L4}
\]
\(\mathscr T\) 的特征值在第一行按降序，\({\bf H}\) 按升序。
对所有整格位移平均 (M2) 就是投影到零空间动量，
故非零空间动量的真空归一总热迹趋零，在任意固定的缩放能量窗内最终没有这种本征态。
在实时间以正谱定义，利用真空归一迹的单调性夹相邻网格即可，
各固定阶导数由更早正时间的热迹支配。
带行平方的辅助积分没有使用上述转移正性，(L4) 对它不作断言。

## 5　怎样只用原格倍时长比

令 \(K_u(t)\) 是另一张含完整重数、最高特征值已归一的真实热迹，
时间 \(t\) 可以预先乘任一随 \(u\) 变化的共同正尺度。
若能独立证明对每个固定 \(t>0\)，
\[
 \frac{K_u(2t)}{K_u(t)^2}
   =\frac{Z^{\rm aux}_{2T,0}}{(Z^{\rm aux}_{T,0})^2}+o(1),
    \qquad T\delta\to t/c_G^{1/3},                                  \tag{L5}
\]
则
\[
     K_u(t)\ \longrightarrow\
            \operatorname{Tr}\exp[-(t/c_G^{1/3})({\bf H}-\lambda_0)] .
                                                                    \tag{L6}
\]
确实 (M2) 使右侧的比值趋于矩阵热迹的相同比值 \(R(t)>0\)。
记左侧 \(R_u(t)\)。因 \(K_u\) 非增且至少为一，
\(1\le K_u(t)\le R_u(t)^{-1}\)。半对数的精确迭代给
\[
 \log K_u(t)=-\sum_{j=0}^{m-1}2^{-j-1}\log R_u(2^j t)
                     + 2^{-m}\log K_u(2^m t).
\]
末项在固定 \(t\) 下一致为 \(O_t(2^{-m})\)。先 \(u\to0\)，再 \(m\to\infty\)，
矩阵真空归一迹有同一迭代，即证 (L6)。
只给每个正有理 \(t\) 的比较也够，用单调性和极限连续性夹住实数。
再用上节的矩方法得到逐级谱和所有连续点计数。
若时间为 \(uH^{1/3}t\)，对应的缩放能级是 \(u H^{1/3}E_j\)，
极限为 \(c_G^{-1/3}(\lambda_j({\bf H})-\lambda_0)\)。
(L5) 是这里尚须外部原格工作提供的比较，不能由固定长宽比的 \(o(1)\) 自动推出。
