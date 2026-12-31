# 三条分离时间带迫使辅助错号率趋零

2026-12-17，EX96–109。主证明可单独读。沿 [共同输入](../physical-stride168/INPUT.md) 的同史原提取，采用 [B1、B11](../physical-bands140/README.md)、[W2](../physical-wide119/README.md) 在同史立方圆上的结论和 [FO1](../physical-fisher159/README.md) 的原硬号。下文不需要新设正隙、强混合或逐场梯度上端。

**结论。** 记 \(I_j={\bf1}_{A=j}\)，\(H_0={\cal D}^*_\rho{\cal D}\)，\(E_0=XL^2H_0\)。对充分细的相容原格、每个实数 \(R\ge2\) 同时有
\[
 \boxed{\quad
      \sum_j\langle I_j,\min(E_0,X/R)I_j\rangle
                       \ \le\ {C\over\log R}.
 \quad}                                                         \tag{EX96}
\]
这里是原硬号的全谱，含高于阈值的截平费用。特别地，令 \(p(T)=\Pr(A(U_0)\ne A(U_{T XL^2}))\)，辅助扩散平稳启动，则
\[
 \boxed{\qquad p(T)\le {C T\over\log(XT)}\quad(XT\ge2),\qquad
    p_*=p(1)=O(1/\log X)\longrightarrow0 .\qquad}                 \tag{EX97}
\]
从而真实正窗的正比例维分支不能成立。[四带法](FOUR.md) 另给出同一批 \(X-O(X^{7/10})\) 个原号的互斥平台，归一误差平方和仍为 \(O(1)\)，总梯度费用多省 \(\log X\)。这里走通的是另一条反向，未用或证明 \(X\sum p_j\|(1-\Pi_{\mathcal S}) f_{e_j}\|^2=o(1)\)。无界 \(X\) 支本身未被排除。

## 1　需要的原输入及三处片位

原格 \(L^4\) 四边物理长 \(16u\)，\(8\mid L\)，正边概率 Haar，基本 \(SU(2)\) 单面 Wilson 律 \(\rho\propto e^{-\beta S}\)，\(S=\sum_p(1-\Re P_p)\)，\(\Re\) 为半迹，\({\cal D}=\beta^{-1/2}d\)，\(Z_*=XL^2\)。先选物理前缀和精度，再沿同史加细格、取充分晚外盒，最后增大物理层。\(X\) 沿用标准空间 \(u(4,8,32)\) 的读数。以下常数只需在原有限前缀共同提取后统一。

* 完整 Gauss 的普通**物理**传递在工作圆按圆周一归一，记实际整步的正核 \(W_s=e^{cs}T_s\)，\(X_{\rm cir}={\rm Tr}\,W_1=X+O(1)\)。标准空间和工作圆的比较按 [W2 及其前提](../physical-wide119/README.md)。在下文所需的固定正长度范围内，
  \[
     \|W_s\|_{\rm op}\le C,\qquad
     \|W_s-W_{1-s}\|_{\rm HS}^2\le C\quad(1/4\le s\le1/3).
                                                               \tag{EX98}
  \]
  后一条也可由 \({\rm Tr}(W_{2s}-2W_1+W_{2-2s})\) 及 B1 得。正时热迹的统一上端只需固定区间两端的凸性及中间普通读数。用原片核关于片测度的对称版本。任意给定闭时间段内的非负有界读数，给定其两端空间片作真桥平均，再逐点乘 \(W_s\) 即为插入核。圆上分离的闭带依时序放入迹，中间乘真空隙核，最后除以 \(X_{\rm cir}\)。这是给定所有分片后的原作用因子分解，含各段的时间键。共同标量平移在归一时消失。内号点规不变，跨面两弧在端点规变下作同一左右正交变换，插入噪声的律不变，故积掉噪声的后验函数也点规不变，插入核可在原 Gauss 片空间使用。
* \(a=L/8\)。取中心 \(t_1=0,\ t_2,t_3\) 为 \(L/3,2L/3\) 的最近整数。在 \(t_h\pm a\) 读同一个硬号 \(A_h\)，\(A_1=A,\ I_{h,j}={\bf1}_{A_h=j}\)，\(p_j=E I_{h,j}\)。由 B11，
  \[
   p_j\asymp X^{-1},\quad M=X+O(1),\quad
   d_j=\sum_{h<l} E(I_{h,j}-I_{l,j})^2,\qquad
   \sum_j d_j\le C/X .                                         \tag{EX99}
  \]
  真正用到的是三处在同一场上两两错配 \(O(1/X)\)。若只给 FO1 的全平移平均，也可取两个中心在上述位置附近的固定小比例区间中，连同切向平移一起抽，再固定一组满足 EX99 的位置。两两平移差的分布相对于均匀平移密度有固定上端。各自的切向平移只改变号函数，不改变时间带。
* 记 \(b_h(t)\) 为到 \(t_h\) 的整数环距。取
  \[
    {\cal K}=[26L/192,28L/192]\cap\mathbb Z,\qquad n=|{\cal K}|\asymp L .
  \]
  第 \(h\) 处用到的所有边都在 \(b_h\le28L/192+1\) 内。三段互不相交，空隙长至少固定比例 \(L\)。所有片位随格取实际整数。不会对每一个 \(k\) 分别作物理提取。

## 2　只给一次真实切口，号错时的梯度可按对数降费

固定 \(h,j\)。以 \(b_h(t)\) 给空间边分层，时间键取两端较小的层号，内侧收层号不大于 \(k\) 的边。仅跨两臂的时间面同时含两侧边。每张这种面切成同起终点的两条路径积 \(x,y\)，内侧三边和外侧一边，必要时取逆。单位四元数满足 \(|x-y|^2/2=1-\Re P\)。给原场后插入互相独立的四维标准高斯
\[
 Z_p=(1-\theta)x+\theta y+
                   \sqrt{\theta(1-\theta)/\beta}\,N_p,\qquad
 \pi=\Pr(I_{h,j}=1\mid Z),\qquad 0<\theta<1.                    \tag{EX100}
\]
给定 \(h,k,\theta\)，\(Z\) 收全部跨面。乘入条件高斯后，原跨面因子恰好成为两个热核之积（乘与场无关的常数）。给 \(Z\) 后内外独立。特别 \(I_{l,j}\) 于 \(l\ne h\) 为外侧读数，\(\pi\) 等于再给全部外场后的内源预测。给定 \(U\) 的 \(Z\) 只读两臂的跨面原边。

下文 \(E_*\) 给原场后按均匀 \(k\in{\cal K}\)、均匀 \(\theta\in(0,1)\) 和噪声平均，\(E\) 再含原场。对任意有界非负 Borel \(g\) 有
\[
 \begin{aligned}
  E(1-I_{l,j})\,g(\pi)\,\beta^{-1}|\nabla_Z\pi|^2
       &\le {C d_j\over n}\int_0^1 (1-t)g(t)\,dt
                                    &&(l=1,2,3),\\
  E\,g(\pi)\,\beta^{-1}|\nabla_Z\pi|^2
       &\le {C d_j\over n}\int_0^1 g(t)\,dt .
 \end{aligned}                                                   \tag{EX101}
\]
\(E\) 收整份后续乘积。为便于独立复核，详述如下。

给第 \(k\) 层全部边后，内源的预测 \(P_k\) 就是给 \(t_h\pm k\) 两张完整空间片后的预测，因该层所含向外的时间键在两片之外。各面只跨相邻层，给一层即可隔开更内和更外。写 \(i=\min{\cal K},\ o=1+\max{\cal K}\)。外权取 \(Y=1\) 或 \(Y=1-I_{l,j},\ l\ne h\)，则
\[
 {n\over\beta}\,E Yg(\pi)|\nabla_Z\pi|^2
 \le 2\int_0^1g(t)\, E_\rho Y[(P_i-t)_+-(P_o-t)_+]\,dt .       \tag{EX102}
\]
事实上对固定 \(k\)，桥密度为内侧热卷积 \(u_\theta\) 乘外侧热卷积 \(v_{1-\theta}\)，统一归一常数吸入其中。带权时直接在外侧积分乘 \(Y\)，不重新归一。内源预测 \(\pi=u_{\theta,j}/u_\theta\) 不变。令 \(H(r)=\int g(t)(r-t)_+dt\)。由热方程和分部
\[
 -2\beta\,\partial_\theta\int u_\theta v_{1-\theta} H(\pi)
       =\int u_\theta v_{1-\theta}H''(\pi)|\nabla_Z\pi|^2 .
\]
先取连续 \(g\) 和闭内段，中心有界、商导数由条件矩控制。给第 \(k\) 层、第 \(k+1\) 层的两次条件 Jensen 在带权律仍成立，内源预测分别是原 \(P_k,P_{k+1}\)，因为权在外侧。因此左端原函数夹在 \(E_\rho YH(P_k)\) 和 \(E_\rho YH(P_{k+1})\) 之间。扩到开区间、对 \(k\) 望远镜，再由有限测度比较延到 Borel \(g\) 即为 EX102。

若 \(Y=1-I_{l,j}\)，用 \((P_i-t)_+\le (1-t)P_i\) 和 \(E_\rho YP_i=E_\rho Y I_{h,j}\le d_j\)。若 \(Y=1\)，各层均可用 \(I_{l,j}\) 作外侧比较，故 \(E_\rho P_k(1-P_k)\le d_j\)，从而 \(E_\rho|P_k-I_{h,j}|\le2d_j\)，铰链差至多 \(4d_j\)。这给出无权上端。最后 \(l=h\) 时先给 \(Z\) 即将 \(1-I_{h,j}\) 换成 \(1-\pi\)，再用无权式。这是同侧和异侧用法的差异。

取 \(0<\varepsilon<1/2,\ l_*=\log(1/(2\varepsilon))\)，置
\[
 \phi(t)=\int_0^t \frac{{\bf1}_{(\varepsilon,1/2)}(v)}{l_*v}\,dv,\qquad
 g_{h,j}=E_* \phi(1-\pi),\qquad
 J_j=\prod_{h=1}^3 I_{h,j},\qquad F_j=1-\prod_{h=1}^3 g_{h,j}.
\]
\(\phi\) 在零点为零，在 \(1/2\) 以上为一。每个 \(g_{h,j}\in[0,1]\) 只读本段两臂的跨面边。\(F_j\) 全部配置导数只在三处这样的臂上。若 \(l_*\ge c_0>0\)，则
\[
 \boxed{\quad
 \|F_j-I_j\|^2\le C\varepsilon^{-2}d_j,\qquad
 \|(1-J_j){\cal D}F_j\|^2\le {C d_j\over L^2 l_*}.
 \quad}                                                          \tag{EX103}
\]
第一项用 \(E|\pi-I_{h,j}|^2\le d_j\)、EX99、Lipschitz 上端及三项乘积的差。第二项先按 \(1-J_j\le\sum_l(1-I_{l,j})\) 求和。对一根原边，它只参与有界多个 \(k\) 的跨面；路径积沿任一根微分的范数至多一，入射次数有界。因此先在各边用 Cauchy 再相加，得
\[
 \|(1-I_{l,j}){\cal D}g_{h,j}\|^2
    \le {C\over n} E (1-I_{l,j})|\phi'(1-\pi)|^2
                          \beta^{-1}|\nabla_Z\pi|^2
    \le {C d_j\over n^2 l_*}.
\]
最后用 \(\int_0^1 t|\phi'(t)|^2dt=1/l_*\)。无权型域性由 EX101 第二行在固定格固定 \(\varepsilon\) 给出。可先截 \(\theta\) 两端、取弱导数极限，台阶角点的导数代表无关，平滑标量在给定水平集上梯度几乎处处为零。没有微分 \(J_j\)，也没有假定三处预测独立。

## 3　三处都报同一号时，用原传递迹收下标量残差

若 \(J_j=1\)，则 \(F_j-1=-\prod_h g_{h,j}\)。这里需要总平方比 \(1/X\) 更小。固定 \(h,k,j\)，令 \(g_{h,k,j}\) 为 \(g_{h,j}\) 尚未平均 \(k\) 的版本。置
\[
 B_{h,k,j}=I_{h,j} g_{h,k,j}^2,\qquad
 s_k=2(k+1)/L,\qquad
 K_{h,k,j}=W_{s_k}\circ E[B_{h,k,j}\mid U_{t_h-(k+1)},U_{t_h+(k+1)}] .
\]
后一个乘法为端点核的逐点乘法。整段含全部跨面边，因而是真桥插入。给原场后已积净高斯噪声。由 Jensen 和 EX100，
\[
 \sum_j E_\rho B_{h,k,j}
  \le\sum_j E_{U,\theta,N}\pi_j{\bf1}_{1-\pi_j\ge\varepsilon}
  \le {1\over\varepsilon}\sum_j E_{U,\theta,N}\pi_j(1-\pi_j)
  \le {C\over\varepsilon X}.                                    \tag{EX104}
\]
这些源的后验向量在同一 \(Z\) 上取。平方范数使用整张核表付款。写 \(W=W_{s_k},\ V=W_{1-s_k}\)，逐点 \(W^2\le2WV+(W-V)^2\)。因 \(\sum_j B_{h,k,j}\le1\)，有
\[
 \sum_j\|K_{h,k,j}\|_{\rm HS}^2
   \le 2 X_{\rm cir}\sum_j E_\rho B_{h,k,j}+\|W-V\|_{\rm HS}^2
   \le C/\varepsilon .                                           \tag{EX105}
\]
第二项只付一次。没有把这张核的 Hilbert–Schmidt 范数直接当作原概率。

记 \(b_{hj}=n^{-1}\sum_{k\in{\cal K}}\|K_{h,k,j}\|_{\rm HS}^2\)。对任意 \(\tau>0\) 只筛一次
\(\mathcal J=\{j:\max_h b_{hj}\le\tau\}\)，则
\[
 \boxed{\quad
 \sum_{j\notin\mathcal J}p_j\le {C\over X\varepsilon\tau},\qquad
 \sum_{j\in\mathcal J}\|J_j(F_j-1)\|^2
                 \le {C\sqrt\tau\over X\varepsilon}.
 \quad}                                                          \tag{EX106}
\]
第一项由 EX99、105。第二项先对三个 \(g_{h,j}^2\) **分别**用 Jensen，上界为独立均匀抽三个位置 \(k_h\) 后，原场上 \(\prod_h B_{h,k_h,j}\) 的平均。独立的只有位置。每个确定三元组给出真迹
\[
 E_\rho\prod_h B_{h,k_h,j}
  = X_{\rm cir}^{-1}\operatorname{Tr}
       (K_{1,k_1,j}W_{\rm gap\,1}K_{2,k_2,j}W_{\rm gap\,2}
                             K_{3,k_3,j}W_{\rm gap\,3})
  \le {C\over X}\prod_h\|K_{h,k_h,j}\|_{\rm HS}.
\]
用两个 Hilbert–Schmidt 因子的迹配对，剩下核的算子范数不超过它的 Hilbert–Schmidt 范数，空隙用 EX98。对三位置平均得至多 \(C X^{-1}\sqrt{b_{1j} b_{2j} b_{3j}}\)。好号上提出一个 \(\sqrt\tau\)，其余两份按 Cauchy 和 EX105 收。两处带只能得到 \(C/(X\varepsilon)\)，多出来的第三处正是严格降阶所需。

## 4　带外也按原谱结算

固定 \(R\ge2\)，\(A_*=X/R,\ Y=\min(E_0,A_*)\)，\(r(x)=\min(x,A_*)/x,\ r(0)=1\)。置 \(a_j=I_j/\sqrt{p_j}\) 及
\[
 v_j=\sqrt{Z_*}{\cal D}r(E_0)a_j,\qquad
 m_j=\langle a_j,Ya_j\rangle,\qquad
 \bar m=\sum_j p_j m_j .
\]
按原谱定理及精确性，
\[
 \sqrt{Z_*}{\cal D}^*_\rho v_j=Ya_j,\qquad
 \|v_j\|^2\le m_j\le A_*,\qquad
 \mathfrak h(v_j)=\|{\cal D}^*_\rho v_j\|^2\le A_*m_j/Z_* .
\]
未假定 \(a_j\) 在型域，也未要求 \(v_j\) 平移不变。取确定的时间权 \(h_e\in[0,1]\)，在全部跨面所用原边等于一，在所有 \(I_{l,j}\) 所读原边等于零。可先在 \(b_l/L\in[26/192,28/192]\) 两侧略加宽，在 \(\le25/192\) 及 \(\ge30/192\) 处归零，三处取并。用 \(h_e=\sin\theta_e,\ \tilde h_e=\cos\theta_e\)，角由边的时间中点分段线性插值，往相邻边的差 \(O(1/L)\)。由 [EX1](../physical-einstein168/SLICE.md) 加和，或直接用 [SV7](../physical-survival164/README.md) 的平方分解，
\[
 \begin{split}
 \|{\cal D}^*_\rho(hv_j)\|^2
   &\le \mathfrak h(hv_j)+\mathfrak h(\tilde h v_j)\\
   &\le \mathfrak h(v_j)+ C L^{-2}\|v_j\|^2
      \le C L^{-2}m_j .                                         \tag{EX107}
 \end{split}
\]
第二行只有共面异边 Hessian 与边表不交换，乘上两权差平方后按每根有界面度、异边块范数至多一收取。配置导数与这两份**确定权**交换。本式先取有限谱再在一形式型域逼近，故不需要 \(\|H_1v_j\|\)，也没有把 \(h v_j\) 当作闭形式。

对好号，配对 \(\sqrt{Z_*p_j}\langle v_j,{\cal D}F_j\rangle\)，总和与 \(\sum_{\mathcal J}p_j m_j\) 的差至多
\[
  \left(\sum_jp_j\|Ya_j\|^2\right)^{1/2}
            \left(\sum_j\|F_j-I_j\|^2\right)^{1/2}
       \le C\sqrt{\bar m}\,\varepsilon^{-1}R^{-1/2}.
\]
好号左边按 \(1-J_j,J_j\) 分成两份。前一份由 EX103 和 \(\|v_j\|^2\le m_j\) 至多 \(C\sqrt{\bar m/l_*}\)。后一份严格地有
\[
 \langle v_j,J_j{\cal D}F_j\rangle
       =\langle {\cal D}^*_\rho(hv_j),J_j(F_j-1)\rangle .
\]
\(h=1\) 于试探导数支撑且 \(h=0\) 于 \(J\) 的全部读取根。可先用同一组读取根的有界光滑函数逼近硬掩码，再以支配收敛通过等式。微分掩码项恒为零。故后一份由 EX106–107 至多 \(C\sqrt{\bar m}\,\tau^{1/4}/\sqrt\varepsilon\)。坏号由 \(m_j\le A_*\) 和 EX106 收。合并得到
\[
 \boxed{\quad
 \bar m\le {C\over R\varepsilon\tau}+
 C\sqrt{\bar m}\left({1\over\varepsilon\sqrt R}
             +{1\over\sqrt{l_*}}+{\tau^{1/4}\over\sqrt\varepsilon}\right).
 \quad}                                                          \tag{EX108}
\]
取 \(\varepsilon=\tfrac12 R^{-1/8},\ \tau=R^{-1/2}\)，则 \(l_*=(\log R)/8\)。首项 \(O(R^{-3/8})\)，括号首尾分别为 \(O(R^{-3/8}),O(R^{-1/16})\)。用一次 Young 即得 EX96。因为 \(1-e^{-Tx}\le T\min(x,1/T)\)，取 \(R=XT\) 即得 EX97，启动恒等式是 [ST2](../physical-stride168/WINDOW.md)。1/8 与 1/2 只为给出一组可复核选参。

## 5　回到同批谱投影

用 [共同输入](../physical-stride168/INPUT.md) 的 \(Q=\mathbf1_{[0,X]}(E_0)\Pi_{\mathscr G}\) 和 \(f_z=Q{\mathsf A}z\)。取 \(R=X\)，EX96 控制整表的 \(\min(E_0,1)\)。任意固定 \(0<a'<b'<\infty\) 上，\(\mathbf1_{[a',b']}(x)x\le\max(1,b')\min(x,1)\)，故
\[
 {1\over M}\operatorname{tr}{\cal U}^*{\cal U}
   \le {C_{b'}\over\log X},\qquad
 {1\over M}\operatorname{tr}{\cal U}^*\chi{\cal U}
   \le {C_{b'}\over\log X}.                                    \tag{EX109}
\]
这里 \({\cal U}z=\sqrt{Z_*}{\cal D}\mathbf1_{[a',b']}(E_0) f_z\)，第二项只用 \(0\le\chi\le1\) 比较质量，完全没有展开 \({\cal D}(\chi u)\)。若要用混合 Hessian，仍须按 [EX56](WALL.md)、[EX67](PRESS.md) 另付 \(d\chi\)。本证明的截断乘子是确定的弧权，不曾把原 \(\chi\) 的导数抹去。

令 \(\eta=(\log X)^{-1/3}\)。在原号系数表上，投影到 \(E_0>\eta\) 的归一 Gram 迹至多 \(C/(\eta\log X)\)，而丢掉平移及点规不变性的归一费用由 FO1 或 (55) 至多 \(C/X\)。两份费用相加后只丢 \(O(X\eta)\) 维，即得同一个 \(X-O(X\eta)\) 维单位球上
\[
 \|(1-\mathbf1_{[0,\eta]}(E_0)\Pi_{\mathscr G}){\mathsf A}z\|^2
                     \le C\eta .
\]
因此原 \(f_z\) 与原号一同集中在 \(H_0\le\eta/(XL^2)\)；需要中心化可再去一维。这个投影逼近仍未给 \(X\) 倍的两片误差小量，也未将极慢辅助根转为物理热隙。物理对照及原限序见 [TEST.md §4](TEST.md)。
