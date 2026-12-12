# 局部实验的临界方差、互信息与小盒首项

本页和 [LOCAL](LOCAL.md)、[LOCAL-KL](LOCAL-KL.md) 用 [TRAIN (335)](TRAIN.md)，故 \(r\) 可以发散，但总倍率 \(T\le\beta^{1/4}\ell^{-4}\)。群 \(G\) 非平凡、紧连通且半单，\(g=\dim G\)。记 \(U=U_N,\ W=U_{N-r}\)。对最终输出中的 \(\Lambda_w=\{0,\ldots,w\}^4\)，\(1\le w<n_r\)，写 \([W]_w\) 为盒内全部边对盒内顶点规范的轨道。令
\[
 V_w=\sup_{|F|\le1}\operatorname{Var}\big(E[F([W]_w)\mid U]\big),
                 \qquad I_w=I([U];[W]_w)=I(U;[W]_w)
\]
其中 \(F\) 取实值 Borel 函数。用 [THRESHOLD (293)](../bulk-loop61/THRESHOLD.md) 的六个最小二范数势 \(B^\alpha\)、\(b^\alpha=B^\alpha/m_w\)、\(m_w\sim b w^3\)，置
\[
 \kappa=b_0\beta_{r-1},\quad \sigma=(\sqrt\beta K)^{-1},\quad
        t=t_w=\sqrt\kappa\,\sigma m_w,\qquad v=\frac9{2\pi^2}.
\]
令 \(E=\mathfrak g^6,\ d_0=6g\)。\(G\) 在 \(E\) 上同时共轭，记其作用 \(R_h\)。\({\cal S}\) 为 \(E\) 上与所有 \(R_h\) 交换的实对称算子空间，\({\cal R}M=\int R_h M R_h^*\,dh\) 为其在对称算子中的正交投影。标准高斯 \(N\) 和 \(\Gamma\sim{\cal N}(0,v I_{d_0})\) 独立，\(h\) 是再独立的 Haar 群元。对 \(|f|\le1\) 的同时共轭不变函数，记
\[
     {\cal P}f(x)= E f(N+x),\qquad
                      H_f=E[f(N)(NN^*-I)]\in{\cal S}.
\]

## 1　结果

* 若 \(w=o(K^{1/3})\)，包括恒定 \(w=1\)，则
\[
 \boxed{\qquad
 \frac{I_w}{t^4}\longrightarrow \frac{v^2}2\dim{\cal S},\qquad
 \frac{V_w}{t^4}\longrightarrow
                 \frac{v^2}2\sup_{|f|\le1,\ {\rm inv}}\|H_f\|_{\rm HS}^2 .
 \qquad}                                                           \tag{379}
\]
两常数都严格正。取 \(f(y)=e^{-|y|^2/2}\) 可见后者非零。若 \(\mathfrak g\) 为紧简单 Lie 代数，则 \(\dim{\cal S}=21\)。确实其复化是复简单 Lie 代数，伴随表示的复线性自同态按 Schur 引理只有标量，故实交换子也只有实标量，六份直和的对称交换子即六阶实对称矩阵。一般表述不用这个维数化简。
* 若 \(w/K^{1/3}\to c\in(0,\infty)\)，写 \(t_0=\sqrt{b_0}\, b c^3\)。则
\[
 \begin{split}
 I_w&\longrightarrow I(\Gamma;N+t_0R_h\Gamma),\\
 V_w&\longrightarrow
       \sup_{|f|\le1,\ {\rm inv}}
                     \operatorname{Var}_\Gamma({\cal P}f(t_0\Gamma)).
 \end{split}                                                       \tag{380}
\]
这里观察者不知道 \(h\)。高斯输出和输入都可各自只保留共同共轭轨道，互信息不变。
* 若 \(w/K^{1/3}\to\infty\)，则 \(V_w\to1,\ I_w\to\infty\)。若取 [TRAIN (341)](TRAIN.md) 的原点锚及原点六个正面，记
\[
                    X_\alpha=\sigma^{-1} f_0(p_\alpha),
\]
对任意有界 Lipschitz 同时共轭不变 \(f\)，有盒内有界轨道观测的回拉与 \(f(X)\) 的均方差趋零。所有这些断言都允许在原场到 \(W\) 的同一真实历史上计算。

这些极限对应移动的短程盒。它们没有给固定物理支撑的谱隙或时间衰减。单步的临界方差及定性阈值见 [THRESHOLD](../bulk-loop61/THRESHOLD.md)，本页加入多步、亚临界首项及互信息。

## 2　确定的原场变量与条件位移

对所有六向和全部输入用同一原点规。\(X\) 是原场的确定函数，在原规范下只按根站点共同共轭。由 [READOUT (344)–(345)](READOUT.md)，
\(X\Rightarrow\Gamma\)，各固定阶混合矩收敛且有统一上端。

令 \({\cal B}:E\to{\cal H}_w=\mathfrak g^{\operatorname{Edges}(\Lambda_w)}\) 为
\[
                 ({\cal B}x)_e=\sum_\alpha b_e^\alpha x_\alpha.
\]
它是等距嵌入，由 (293) 及六个势的正交性，并与同时共轭交换。先假设 \(w\le C\sqrt[3]K\)。给定原场及先前全部抽样一直到最后预测表 \(P\)，可对 \(P\) 施加依这些数据选择的顶点规范，再写为 \(\exp(V_e/\sqrt\kappa)\)，\(V\in{\cal H}_w\)。可使
\[
          \|V-t{\cal B}X\|_{L^m(\ell^2)}=o(t),\qquad
                    \|V\|_{L^m(\ell^2)}\le C_m t                   \tag{381}
\]
对每个固定 \(m<\infty\) 成立。末次噪声仍是原乘积律，取轨道后条件实验没有改变。

证明先将 \(P\) 按角点树规范化，单边结果 \(R_e\) 是从盒根出发的闭路。由于相邻两条轴序树路只需把最后一步移入相应方向，(295) 用的带号填充至多 \(Cw\) 张面，带号各向总重数为 \(a_e^\alpha\)，\(d a^\alpha=C^\alpha\)。由 (342) 及 (344) 的一阶差分
\[
 \sqrt\kappa\,
 \left\|R_e-\exp\!\left(\sigma\sum_\alpha a_e^\alpha X_\alpha\right)
                     \right\|_m
      \le C_m\left[\frac{w^2}{K\sqrt K}
              +(wK^2+w^2)\ell^{-4}+\frac w{L_r}\right]
                 + O(\beta^{-\infty}).
\]
最后预测的中间噪声已由 (342) 计入。因 \(a^\alpha-B^\alpha=d_0\chi^\alpha\)，原点取零，沿树求和得 \(\|\chi^\alpha\|_\infty\le C w^4\)，这里 \(d_0\) 作算子时表示顶点梯度。再对 \(R_e\) 施加
\(\exp(\sigma\sum_\alpha\chi^\alpha(x) X_\alpha)\) 的站点规范，得 \(\widetilde P\)。逐边二阶乘积误差的 \(L^m\) 范数至多 \(C_m w^8\sigma^2\)。各规范均可在盒外任意延拓。

取 \(V_e/\sqrt\kappa\) 为 \(\widetilde P_e\) 的最短可测对数。只需在单位元邻域取唯一小对数，域外可取任意有界可测分支，紧连通群的最短测地线给出有界原像，闭图的紧值集合可按依次最小化各坐标选取。对任意 \(z\in\mathfrak g\)，有
\[
        |\log\widetilde P_e-z|
              \le C|\widetilde P_e-e^z|+C|z|^2 .
\]
当两者都在小图内且 \(z\) 小时用局部逆 Lipschitz，若 \(z\) 小而 \(\widetilde P_e\) 远则第一项足够，其余由第二项。对单边比较用 \(z=\sigma\sum B_e^\alpha X_\alpha\)，其二次上端也已包含在 \(C_m w^8\sigma^2\) 内。按 \(O(w^4)\) 条边取二范数，若 \(m<2\) 先升阶，再除 \(t\asymp w^3/K\)，得
\[
 \frac{\|V-t{\cal B}X\|_{L^m(\ell^2)}}{t}
   \le C_m\left[\frac w{\sqrt K}
       +(K^3+wK)\ell^{-4}+\frac K{L_r}
             +\frac{w^7}{\sqrt\beta\,K}\right]+O(\beta^{-\infty})
                                                          =o(1).
\]
这证明 (381)，在 \(w=1\) 时仍成立。

## 3　辅助高斯与实际读数

令 \(\xi\) 为 \({\cal H}_w\) 的标准高斯，\(h\) 独立 Haar。在 \({\cal H}_w\) 上也写 \(R_h\) 表逐边同时共轭。给定 \(V\) 可在实际条件输出上多作一次该共轭，不改变轨道。由 [THRESHOLD (298)](../bulk-loop61/THRESHOLD.md) 的局部密度展开，实际轨道和
\[
           \left[\exp\!\left((\xi+R_h V)/\sqrt\kappa\right)\right]_w
                                                                    \tag{382}
\]
的平均条件总变差为 \(O_A(K^{-A})\)，对任意固定 \(A>0\)。确实 \(\|V\|\le\ell\) 时每边误差至多 \(C\ell^C/\sqrt\kappa\)，总边数仅为对数幂。其余按 (381) 升至所需固定矩即可。\(V\) 为条件随机位移，此处不需把各边位移当成独立。用于互信息上端时将另外比较真实密度，见 [LOCAL-KL](LOCAL-KL.md)。

对任何实际盒表 \(Y\)，定义六向向量
\[
 {\cal Y}_\alpha(Y)=\sqrt\kappa\sum_{e=(x,y)}b_e^\alpha\,
               \Pi(R_x(Y)Y_e R_y(Y)^{-1}-I).
\]
这里 \(R_x\) 表固定轴序路径积。该向量只在根共同共轭，故其轨道可由 \([Y]_w\) 读取。对 (382) 中的高斯表 \(Y\)，每个固定 \(m\ge1\) 有
\[
 \|{\cal Y}(Y)-{\cal B}^*(\xi+R_h V)\|_m
                    \le C_m w^4(1+t)^2/\sqrt\kappa .               \tag{383}
\]
证明同 (300)，每条树闭路有 \(O(w)\) 项，沿共同指数参数作两次乘积微分，余项上端为 \(C_m w^2(1+t)^2/\sqrt\kappa\)，再乘 \(\sum_e |b_e^\alpha|\le C w^2\)。线性树项因 \(d_0^* b^\alpha=0\) 消失。本页的比较只用在 \(t\) 有界时。

[LOCAL](LOCAL.md) 给 (379)–(380) 的方差式和超临界恢复，[LOCAL-KL](LOCAL-KL.md) 给互信息式。
