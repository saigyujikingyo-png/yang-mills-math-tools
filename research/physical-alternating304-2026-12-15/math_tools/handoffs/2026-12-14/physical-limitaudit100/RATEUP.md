# 过渡体积上界，固定外部后仍保留全部体积常数

证明 [RATE (V7)](RATE.md)。取 \(0<a<m\)，\(\epsilon=\beta^{-1/2}\)。
母场采用普通 Wilson 律，条件小盒的谱估计允许任意外部；
排除正比例粗面仍用普通律。所有小盒先固定格步 \(q\)，再使 \(\beta\) 足够大。

## 1　给定外部的小盒指数矩

取 [NEUMANN](NEUMANN.md) 的 \(B=[1,q]^4\)、小面事件 \(A_B\)，
及 [RATE](RATE.md) 的角向费用 \(\mathcal A_B\)。
固定 \(M,L>0\)、\(t\ge0\)、\(v\in\mathcal C,\ |v|\le M\)、\(\zeta>0\)。
取小盒左下角 \(o\)，令
\[
 Z_B(v,t)={\bf1}_{A_B}\sup_p \exp(-t\beta\mathcal A_B(U,p)),
\]
其中空集上取零，约束为
\[
      |p_x|\le M,\quad |\bar p_o-v|\le\zeta,\qquad
           \beta\sum_{e=(x,y)\subset B}|R(U_e)p_y-p_x|^2\le L q^4 .
\]
这是有限维紧集上的最大值，事件可测。
对每个固定的这组参数，有
\[
 \limsup_{q\to\infty}\limsup_{\beta\to\infty}
       q^{-4}\log\sup_{\mathrm{ext}}\mathbf E[ Z_B(v,t)\mid\mathrm{ext}]
 \le -\min_{\substack{|w|\le M\\|\bar w-v|\le\zeta}} B_w(t).       \tag{U1}
\]

先固定 \(q\)。按 [NEUMANN §1–2](NEUMANN.md)，
\(Z_B\) 非零要求截到趋向单位元的局部坐标，分母可限到固定球。
沿任一近极值外场子列，中心 \(X_*\to0\)，
\(b=(X-X_*)/\epsilon\) 的球内密度以 \(L^1\) 趋向 (N4) 高斯，
\(P_\beta=\operatorname{pr}_{\ker T(X_*)^*}\to P\)，且 (N5) 成立。
从 \(\Pi_B\) 的像再去掉至多 \(D^2\) 个方向，得到边空间正交投影 \(Q\)，使
\[
                       Q\otimes I_D\le P .
\]
取 (N5) 所损失的至多 \(D\) 个向量，拆成各 \(D\) 个颜色分量，
从无散边空间去掉全部这些分量的张成即可。这一步令 \(Q\) 无须依赖待测色向量。

对固定 \(b\) 沿上极限子列选取极大 \(p\)，在局部标架中再取子列。
因 \(q,L\) 固定，\(p_x\to w\) 为常向量，
\(y_e=\lim \epsilon^{-1}(R(U_e)p_y-p_x)\) 存在。
中心项投影消失给 \(P y=P A_b w\)，记号同 (N6)。
按 (V5) 的下界，
\[
        \liminf\beta\mathcal A_B
        \ge\sum_e|\operatorname{pr}_{[\mathfrak g,w]}y_e|^2
        \ge\|(Q\otimes I_D)A_b w\|^2 .
\]
第二步因为 \(Q\) 只动边指标，且所有 \(dR(b_e)w\) 都是轨道切向。
这也处理 \(w=0\)。有界反向 Fatou 后，只需上控确定 \(Q\) 下的高斯期望
\[
       \mathbf E\sup_{|w|\le M,\ |\bar w-v|\le\zeta}
                       \exp[-t\|(Q\otimes I_D) A_b w\|^2] .         \tag{U2}
\]

## 2　高斯行列式的体积率

记 \(K_B\) 如 (N7)。对固定 \(w\)，(U2) 中的单项期望为
\[
             \det(I+2t Q K_B Q\otimes S_w)^{-1/2}.
\]
其负对数除以 \(q^4\) 趋向 \(B_w(t)\)，对允许的 \(Q\) 和 \(|w|\le M\) 一致。
先去掉 \(Q\) 所缺的有限秩，特征值交错及
\(\|K_B\|\le C q^2\) 给 \(O_{t,M,D}(\log(2+q))\) 的总误差。
再用 \(K_{B,n}=\Pi_B G_n(\Delta_{E_B})\Pi_B\preceq K_B\)。
由 (N8)–(N9)，差的迹除以体积趋向 \(3(g_4-g_{4,n})\)。
用 \(\log\det\) 在正方向的导数界替换，单位体积误差上极限至多
\(C_{t,M}(g_4-g_{4,n})\)。

说明固定 \(n\) 的谱迹极限。对任何固定正整数 \(k\)，
\[
  q^{-4}\operatorname{tr}(K_{B,n})^k\to
                3\int_{\mathbb T^4} G_n(\lambda)^k\,\frac{dp}{(2\pi)^4}.
\]
把 \(\Pi_B\) 换成无限无散投影在内部边的压缩，每次迹误差
至多 \(C_{n,k}(q^3-1)\)，由 (N8) 前的正迹差。
\(G_n\) 换成全格再压缩只损失固定厚的边界行。
在这些乘积中要移除中间压缩，不能假设无散投影有限程。
设 \(J_B\) 为全格边空间上内部边指示。对任一有界平移不变算子 \(T\)，有
\[
   q^{-4}\|(1-J_B)T J_B\|_{\rm HS}^2\to0 .
\]
事实上每个固定偏移越界的比例趋零，行核平方可和，按偏移支配收敛。
插入或移除一次压缩产生上述 \(o(q^2)\) 的 HS 因子，再以另一端
\(O(q^2)\) 的 HS 因子控制迹。因此可用无限格乘积的对角，
其 Fourier 符号上 \(G_n\) 为标量，无散秩为三。
固定 \(n\) 后在有界谱区间用零常数项多项式逼近
\(\log(1+2t s x)\)，对 \(s\) 在有界区间可一致逼近，
例如先逼近单变量 \(\log(1+y)\) 再代 \(y=2t s x\)。
令 \(n\to\infty\)，由 \(\lambda^{-1}\) 可积，得到所述行列式极限。

最后在 (U2) 中作精度 \(q^{-5}\) 的网，取点仍在约束集合内，
数目至多 \(C_M q^{5D}\)。记 \(Y=\sum_i\|\Pi_B b_i\|^2\)，\(i\) 遍历李坐标。
\(\operatorname{tr}K_B\le C q^4,\ \|K_B\|\le C q^2\) 给
\(\log\mathbf E\exp(cY/q^2)\le C q^2\)，可对角化逐根积分。
故 \(Y>q^7\) 的概率至多 \(e^{-c' q^5}\)。
在余下事件上，替换网点的指数差至多 \(C_{M,t}q^{-5}Y=O(q^2)\)。
对网点求和，体积归一后所有附加项消失，即得 (U1)。

## 3　把全部局部费用同时加回

设被测盒零延拓后位于一个固定重标方盒 \(D_0\) 的内部，留固定正余量。
若 \(\beta\lambda_1^D\le a\)，选 \(\epsilon^4\sum |p|^2=1\) 的第一向量。
全格重标总能量 \(\epsilon^4\beta\sum|d_U p|^2\le a\)，
且 \(\|p\|_\infty\le M_a\)，由热时间一及自由核支配。
写 \(f_\epsilon=\bar p\)，
\(G_\epsilon=\epsilon^4\beta\sum|d_0 f_\epsilon|^2\le a\)。
常值嵌入后的 \(f_\epsilon\) 有强 \(L^2\) 收敛子列，
极限 \(f\in\mathcal F\) 满足 \(G(f)\le\liminf G_\epsilon\)。
可用逐轴线性插值与常值嵌入差 \(O(\epsilon)\) 及重标弱差商的分部积分证明。

固定 \(\eta>0\)。在所有支于 \(\overline D_0\)、\(G(f)\le a\) 的这类极限函数上，
存在有限个 \(t_j\ge0\)，使
\[
          \max_j\left\{t_j(G(f)-a)+\int B_f(t_j)\right\}
                                > I(a)-\eta .
\]
因为该集合在 \(L^2\) 紧，每个括号下半连续，(V1) 给开覆盖。
若集合空，所测事件最终不可能。
同一组 \(t_j\) 对格向量用 \(G_\epsilon\) 和常值嵌入积分代入，
充分小 \(\epsilon\) 时统一给 \(I(a)-2\eta\) 下端，否则抽取反例子列矛盾。

在 \(D_0\) 内排 \(q\) 步方盒，沿每轴间隔两格，残余边带不用。
略去不满足 \(A_B\) 的盒，若其总重标体积超过固定 \(\gamma>0\)，
则至少有 \(c\gamma\beta^2/q^4\) 张不同粗面。
按 [EDGE §1](EDGE.md) 并界后，此事件对固定 \(\gamma,q\)
的 \(\beta^{-2}\log\Pr\) 趋于负无穷。
还略去总局部能量 \(\beta\sum_{e\subset B}|d_U p|^2>L q^4\) 的盒，
这类重标体积至多 \(a/L\)。
未覆盖的条带体积 \(O_{D_0}(1/q)+o_\beta(1)\)。
其余盒称为保留盒，指定 \(v_B\) 为 \(\bar p_o\) 在半径 \(M_a\)
室内球上一份有限 \(\zeta\) 网的近点。
在每个保留盒，\(\bar p\) 与 \(\bar p_o\) 的最大差至多 \(C_{q,L}\epsilon\)，
由局部能量和 (V4)。用 (V1) 的连续性估计，
对上述某个 \(j\) 有
\[
 t_j(G_\epsilon-a)+S_j\ge I(a)-3\eta,\qquad
 S_j=\epsilon^4 q^4\sum_{B\ {\rm 保留}} B_{v_B}(t_j) .             \tag{U3}
\]
先取 \(\gamma,\zeta\) 小且 \(L\) 大，再固定足够大 \(q\)，最后令 \(\beta\) 大。
所有近似花费可控，因为有限个 \(t_j\) 已先选定，且 \(|p|\le M_a\)。

对每个保留集合、网点表及 \(j\)，以上事件要求
\[
       \prod_{B\ {\rm 保留}} Z_B(v_B,t_j)
               \ \ge\ \exp[-\beta^2(S_j-I(a)+3\eta)] .
\]
这是由保留盒的角向总能量在重标下至多 \(a-G_\epsilon\)，以及 (U3)。
给定这些盒内部边以外的场，因盒间留缝，条件律为乘积。
(U1) 及网点连续性把乘积期望上控为
\(\exp[-\beta^2(S_j-\eta)]\)，可按 \(D_0\) 的体积先缩小每格误差。
Markov 给 \(\exp[-\beta^2(I(a)-4\eta)]\)。
保留集合及网点表的总数至多
\(C\exp(C_{\zeta,D_0}\beta^2/q^4)\)，仍可在选 \(q\) 时支付。
最后令 \(\eta\downarrow0\)，即得 (V7)。
未从一个已见场的极小向量反推各盒独立，条件乘积仅用于预先枚举的表。
