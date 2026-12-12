# 冻结两臂的有限替换和 \(t/4\) 系数

接 [CENTER](CENTER.md)。固定 \(t>0\)，只需 \(V\le Ca\) 或 \(Q\le Ca\)。原梯度可无统一上端。记 \(w=Y+Z\)，在两张中心片的原顶点框架表示。对于任意两个只在固定有限表上不同的原场 \(\omega,\omega'\)，写
\[
  d^2=\sum_e d_{S^3}(X_e,X'_e)^2,\qquad b=\|w-w'\|_2 .
\]
本稿证明 \(\nu_{a,t}\) 的任一弱极限几乎处处有
\[
       S(\omega)\le S(\omega')+
                     \frac{t}{4}\big[(1/t+C_0)d+b\big]^2.            \tag{19}
\]
\(C_0\) 是中心片磁力及各左旋力的一致 Lipschitz 常数，可取充分大的绝对常数。特别地，固定中心片时罚项只有 \(t\|\Delta(Y+Z)\|_2^2/4\)。保持近邻和不变时无罚项。中心片平移到零后只有一处切口出现在无限格极限。作用差按有限接触面求和。

## 1　局部随机积分怎样分摊总预算

在给定初场 \(\omega\) 时，取中心热流的独立实 Brownian 驱动 \(W_{e,l}\)，\(l\) 遍历三个标准单位纯虚四元数。令 \(d_J(\omega)\) 为 \(F=f(X_t)\) 在闭子空间
\[
                 \left\{\sum_{e\in J,l}\int_0^t A_{e,l}(s)dW_{e,l}(s)\right\}
\]
上的投影范数平方。允许任意平方可积可预测系数，包括读取全部驱动历史的系数。不同驱动坐标的随机积分正交，所有积分均值为零。因此若各 \(J_e\) 只覆盖每一驱动边至多 \(b_0\) 次，则
\[
                E\sum_e d_{J_e}\le b_0\min\{2tQ,V\}                  \tag{20}
\]
由 [CENTER (5)](CENTER.md)。增添独立辅助驱动不影响该数值。确实 \(F\) 只读物理驱动，投影配对中辅助驱动的积分贡献零，物理系数可先对辅助历史条件平均，范数不增。以上只用等距性，不要求各积分的系数空间相互独立。

## 2　两条中心路径的局部换元

把单位四元数的切向量用左乘速度表示。给定冻结臂 \(A\)，写 \(T_A(x)\) 为 \(\nabla_X S\) 在此框架的系数向量。中心热流的 Stratonovich 方程为
\[
               dx_s=\left[-T_A(x_s)ds+
                        \sqrt{2/\beta}\circ dW_s\right]x_s ,
\]
逐边左乘，三个旋转场的平方和为球面 Laplace。以初场 \(\omega'\) 为基准，记路径 \(x'_s\)，驱动 \(W\)。取逐边确定旋转 \(R_s\)，使 \(R_0X'=X,\ R_t=1\)，每边按常速最短测地线走，平局任选可测支。为对起端 \(X_e\) 求一个左旋导数，另在该边的 \(R_s\) 左边乘 \(e^{\theta(1-s/t)l}\)，所得记 \(R_s^\theta\)。记 \(z_s^\theta=R_s^\theta x'_s\)。置
\[
 h_s^\theta=\frac1{\sqrt2}\operatorname{Ad}_{(R_s^\theta)^{-1}}
   \left[-T_A(z_s^\theta)-\dot R_s^\theta(R_s^\theta)^{-1}
                          +\operatorname{Ad}_{R_s^\theta}T_{A'}(x'_s)\right].
\]
若把 \(dW_s\) 写为 \(dB_s+\sqrt\beta h_s^\theta ds\)，则 \(z_s^\theta\) 就满足目标起点及目标冻结臂的方程，物理驱动为 \(\operatorname{Ad}_{R_s^\theta}dB_s\)。这是逐边确定的正交变换。终点始终为 \(x'_t\)。

在 \(\theta=0\) 记 \(h=h^0,\ h'=\partial_\theta h^\theta|_0\)。有
\[
   |h_s|\le \frac1{\sqrt2}[(1/t+C_0)d+b]=:H,\qquad |h_s'|\le C_t .   \tag{21}
\]
这里 \(\|\dot R R^{-1}\|_2=d/t\)；比较相同冻结臂时每边旋转造成的力及框架差有界于 \(C_0d\)；仅改冻结臂时中心力差是 \(w-w'\) 的切向投影。\(h,h'\) 只在与替换表和导数边相邻的固定有限驱动集 \(J_e\) 上有非零坐标。各根采用同一相对表，故 (20) 适用。

记基准概率为 \(P\)。令
\[
  L_s^\theta=\exp\!\left(\sqrt\beta\int_0^s h_r^\theta\cdot dW_r
                    -\frac\beta2\int_0^s|h_r^\theta|^2dr\right).
\]
系数有界，随机指数为均值一的鞅，二阶矩可由 Itô 和 Gronwall 直接上控。在 \(L_t^\theta dP\) 下，\(B_s=W_s-\sqrt\beta\int_0^s h_r^\theta dr\) 是标准 Brownian 运动。此处可把 \(L_s^\theta B_s\) 用乘积公式展开验证新测度下鞅性，协变差矩阵仍为 \(sI\)。所以 \(E_P L_t^\theta f(x'_t)\) 即目标带旋转的 \(g_t\)。

## 3　精确半系数的截取

直接对 \(L_t\) 取二矩会把临界罚项放大一倍。只把导数乘上终点似然截断又可能破坏 (20) 的局部性。下面以一个辅助的独立 Brownian 坐标同时保留局部性和半系数。

取任意小的 \(\eta>0\)，记 \(k=H^2+\eta\)。在 \(h_s^\theta\) 后附加一个坐标
\[
                       \sqrt{k-|h_s^\theta|^2}.
\]
只需 \(\theta\) 在零的小邻域内。由 (21) 及有界的导数，可令根号内统一大于 \(\eta/2\)。物理方程不读辅助坐标，换元后的物理边缘不变。以同一符号表示添坐标后的向量、驱动和密度。在 \(P^*=L_t^0 P\) 下定义
\[
             N_s=\int_0^s h_r\cdot dB_r,\qquad
             J_s=\int_0^s h'_r\cdot dB_r .
\]
于是 \(\langle N\rangle_s=ks,\ \langle N,J\rangle_s=0\)，且 \(\langle J\rangle_t\le C_{t,\eta}\)。对任意固定有限替换表这些常数一致。直接微分随机指数得
\[
  \beta^{-1/2}\partial_\theta L_t^\theta|_0=L_t^0J_t,\qquad
  \beta^{-1/2}D_{e,l}g_t(\omega)=E_{P^*}J_t f(x'_t).
\]
微分可在二范数内作，有界系数和其一二阶导数给出固定有限维下所需的随机指数矩。

取事件 \(G=\{N_t\le\eta\sqrt\beta\}\)。由于 \(N/\sqrt k\) 在全部驱动的滤过中为标准 Brownian 运动，\(p_s=P^*(G\mid\mathcal F_s)\) 是 \(s,N_s\) 的一维热核函数，鞅微分只沿 \(dN_s\)。因此 \(p_sJ_s,(1-p_s)J_s\) 都是均值为零的鞅，驱动仅在 \(J_e\) 和辅助坐标内。乘 \(L_s^0\) 变回 \(P\) 时由乘积公式仍是这些驱动坐标上的随机积分。故可对 \(J_t1_{G^c}\) 在目标律中、\(L_t^0 J_t1_G\) 在基准律中分别使用 (20)。目标物理驱动只是逐边正交旋转，且目标路径 \(z_t=x'_t\)。

高斯尾和有界四阶矩给
\[
         E_{P^*}|J_t|^2 1_{G^c}\le C_{t,\eta}e^{-c_{t,\eta}\beta}.
\]
在 \(G\) 上有 \(\log L_t^0=\sqrt\beta N_t+\beta kt/2\le\beta(\eta+kt/2)\)。因此
\[
        E_P|L_t^0 J_t|^2 1_G\le
                 C_{t,\eta}\exp\!\big(\beta(\eta+kt/2)\big).
\]
对三个正交方向求和，得
\[
 q_{e,t}(\omega)\le C_{t,\eta}\left[
       e^{-c_{t,\eta}\beta} d_{J_e}(\omega)
             + e^{\beta(\eta+kt/2)}d_{J_e}(\omega')\right].          \tag{22}
\]
其中 \(\eta+kt/2=\tfrac t4[(1/t+C_0)d+b]^2+(1+t/2)\eta\)。特别是零罚项附近也可固定小的 \(\eta\) 再令截止去掉。

## 4　从积分到有限替换

若某张固定表上 \(S(\omega)-S(\omega')-\tfrac t4[(1/t+C_0)d+b]^2\) 的最大值超过 \(\delta>0\)，则其超过 \(\delta/2\) 的替换占乘积 Haar 至少一个统一正数。取 \((1+t/2)\eta<\delta/4\)。在此表上积分 (22)，第二项乘原 Boltzmann 权后至多为
\[
          C_{t,\eta}e^{-\beta\delta/4}
                    e^{-\beta S(\omega')}d_{J_e}(\omega').
\]
释放旧表、对新表及原场积分。再用 (20)，第一项也可求和，故该事件的 \(\nu_{a,t}\) 质量趋零。连续的有限替换降幅取开集，按可数表与有理 \(\delta\) 穷尽得到 (19)。

固定 \(X\) 时，还可用 [CENTER 第 3 节](CENTER.md) 的拼接把 (19) 传给任意有限作用半臂替换，费用只由两束首电面决定。如果只知道 \(D=O(a)\)，可按每个固定 \(t\) 先取弱极限，再沿 \(t\downarrow0\) 取总量有界的子列或乘 \(t\) 使总量有界。任一所得极限都满足固定中心片的无罚项替换极小性与全驻点。这个操作不保证保留正质量，镜像力结论另需 [MIRROR](MIRROR.md) 的预算和等长条件。
