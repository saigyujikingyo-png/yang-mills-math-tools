# 第 157 轮　大盒内的条件亲和度与扩散尺度的谱计数

2026-12-16。式号 LS。本页给出一个有限概率表的算子引理及其在 [RT1–24](../physical-return156/README.md) 下的条件推论。也允许连续坐标。使用一份相容的局部作用，所有相对熵按自然对数计。

## 1　正向衔接

保留第 156 轮的普通四轴 \(t=16u\) 周期盒、基本表示 \(SU(2)\) Wilson 历史、完整 Gauss 热表和共同四体积减法。令
\[
 \begin{gathered}
 u=u_n=2^n u_0,\quad D=4/d_{v'},\quad L=16u/D,\quad
 X=K_n(1)^2/K_n(2),\quad M=X+O(1),\\
 \epsilon=b^{\rm cub}_{n+3}+1/X,\qquad x=b_m+\log(2+u).
 \end{gathered}                                                     \tag{LS1}
\]
\(K_n\) 仍取空间 \(u(4,8,32)\)。取同史普通 S1 的 \(X\to\infty\) 子列，\(X=O(\log(2+u))\)，\(\epsilon=O(1)\)。这包括待检验的 P1a，**不要求** \(\epsilon\to0\)。\(b_m\) 是第 \(m\) 层时钟。固定可对齐的 \(D\)，\(u_0\) 取 RT1 的固定倍数，因而 \(L\) 是固定整数乘 \(2^n\)。每个有限物理前缀先定几何、层 \(m\)、网、精度和试验参数，再取充分晚外盒 \(R^4\)、充分细裸格 \(N>m\)，经共同提取后才送 \(n\) 增长。取 RT2 允许的 IN2 或更深层，保持 RT16–20 的条件。

记 \(p\) 为目标全部第 \(m\) 层正边 \(T\) 的真律，\(q=Q_t^{\rm loc}\) 为 RT16–19 的同一份局部试验律。用积 Haar 空间。\(P_J\) 为 [QO17](../physical-quotient155/README.md) 的 \(q\) 条件振幅投影，\(J\) 给出更新的坐标，\(J^c\) 全部保留。记 \(\Pi\) 为点规变及四轴 \(D\) 整平移的平均。令
\[
 \begin{split}
 H_D&=\sum_{i\text{ 为 }D\text{ 室}}(1-P_i),\qquad
 H_e=\sum_{e\text{ 为 }m\text{ 层正边}}(1-P_{\{e\}}),\\
 a_D&=(D/u)^2,\qquad a_e=x^{420}(1/(u d_m))^2,\\
 \mathcal A&=H_D/a_D+H_e/a_e,\qquad
 \mathcal A_0=\mathcal A|_{\operatorname{ran}\Pi}.
 \end{split}                                                       \tag{LS2}
\]
室按正边起点半开分配。两个和都与 \(\Pi\) 交换。可只取第一项。尺度与[同轮 DF1](../physical-diffusion157/README.md) 相同。

**结论。** 令 \(E_\omega={\bf1}_{[0,\omega]}(\mathcal A_0)\)，\(r_\omega=\operatorname{rank}E_\omega\)，\(\lambda_j=\inf\{\omega:r_\omega\ge j\}\)。有
\[
 \boxed{\quad
 \frac1M\sum_{j=1}^M \log(1+\min(\lambda_j,X^3))\le C(1+\epsilon).
 \quad}                                                           \tag{LS3}
\]
不要求紧预解，截断保留在式中。于是
\[
 \boxed{\quad
 r_\omega\ \ge\ M\left(1-
       {C(1+\epsilon)\over\log(1+\min(\omega,X^3))}\right),\quad \omega>0 .
 \quad}                                                           \tag{LS4}
\]
足够大的固定 \(\omega\) 给 \(cX\) 维，任意 \(\omega_n\to\infty\) 给 \((1-o(1))X\) 维。这些方向**同时**有 \(H_D\le\omega a_D,\ H_e\le\omega a_e\) 的二次型上界。若只读 \(H_D\)，就是 RT22 的 \(H_0\) 在 \(O((D/u)^2)\) 窗的固定比例，或在任意慢放大此窗后的全领先比例。小费用支可用 DF3 的更小窗，§7 也对二者的加权和给出相应的共同子空间。

证明有两个不同的费用。各大盒内部的总条件 KL 可以为常数，用亲和度保留它的指数下端。大盒之间留下窄走廊，在其附近做局部比较才要求费用小。一个有界多项式把走廊上的改动限制到给定距离。整个论证不使用 \(D(p\Vert q)\) 的全表上界。

## 2　只用真外场的三项输入

写
\[
 d_J=E_pD_{\rm KL}(p_{J|J^c}\Vert q_{J|J^c}),\qquad
 Q_J f=f-E_p[f\mid T_{J^c}].
\]
以下也可当成与物理无关的假设，连同第 3 节的相容性和有限读径便足够。令 \(K=2^{-40}L\)，只取 \(n\) 充分大。用边长 \(K\) 个 \(D\) 室的半开大立方 \(C\) 铺满四维网，各轴从零开始。去掉每个 \(C\) 在各轴首尾的一层 \(D\) 室，留下内部 \(B_C\)，写
\[
             A=\bigcup_C B_C,\qquad S=A^c .
\]
这里 \(A\) 表示坐标集合，原硬号另记为 \(a\)。

1. 对所用的边长 \(l\) 个室、\(l\mid L,\ l\le K\) 的任何平移立方 \(J\)，有
   \[
              d_J\le C_1\epsilon(l/L)^4 .                         \tag{LS5}
   \]
   由 RT2 的换室宽版取 \(D'=lD\)，用真平移除以室数。也可直接从 RT19、20 得 \(C(lD/u)^4\epsilon+C(lD)^3\mathfrak e_0\)，后一项由 \(u^4\mathfrak e_0/D=o(1/X)\) 吸收。同一模板给全部 \(J\)。若 \(I\subset J\)，在给定 \(T_{J^c}\) 后先揭 \(T_{J\setminus I}\)，链式法则给 \(d_I\le d_J\)。

2. 固定下文所用的一档 \(4k\le K\)。有 \(\Pi\) 不变的 \(M\) 维概率向量函数 \(f\)，使每只边长 \(4k\) 的立方 \(J\) 都满足
   \[
      E_p\|f-e_a\|^2\le C/X,\qquad
      \|Q_J f\|_{L^2(p)}^2\le C(k/L)^6/X .                       \tag{LS6}
   \]
   第一式用含原号的真联合律。取 [SF16](../physical-surface154/README.md) 向上一档权至少 \(1/2\)，再用 QO2–3、24 的平均。常数 \(2^{-40}\) 给向上取整留足余量。\(f\) 只读墙，给全余表后仍含墙上全部未撤坐标。令 \(\Psi=\sqrt p\, f\) 为列矩阵，\(\Pi\Psi=\Psi,\ \|\Psi\|_{\rm HS}^2\le1\)。将 \(f\) 换成给外部的真均值，再把条件振幅 \(\sqrt{p_{J|J^c}}\) 换成 \(\sqrt{q_{J|J^c}}\)。因真均值长度至多一，有
   \[
     \|(1-P_J)\Psi\|_{\rm HS}^2
           \le 2\|Q_J f\|^2+2d_J .                              \tag{LS7}
   \]

3. 有**与 \(k\) 无关**的号 \(h=h(T_S)\in\{1,\ldots,M\}\)，使
   \[
    \Pr(h\ne a)\le C/X,\qquad
    \|\pi-{\rm Unif}_M\|_{\rm TV}\le C/\sqrt X,\quad \pi_j=\Pr(h=j).
                                                                    \tag{LS8}
   \]
   具体取 \(\pm4u\) 两张分隔面，读其 \(\rho_m\) 内的第 \(m\) 层墙表 \(Z_0\)。两面都是大立方的边界，\(\rho_m=o(D)\)，所读都在 \(S\)。令 \(a'\) 为移 \(8u\) 的原号。由 SF1 和 QO §2 的连续墙版本，
   \[
     \Pr(a\ne a')\le C/X,\qquad I(a:a'\mid Z_0)\le C u^3\mathfrak e_0.
   \]
   保持 \(Z_0\) 的分布，给定它后令两号按各自边缘独立。该积条件律的错号率不超原错号率两倍加上条件互信息两倍。逐点用 \(v\le2w+2(\sqrt v-\sqrt w)^2\)，再用根密度平方差积分不超 KL 即得。用 \(Z_0\) 预测 \(a\) 的最大后验号 \(h\) 的错率不超按第二边缘随机猜的错率，故有第一式。第二式由 [B11](../physical-bands140/README.md) 及错号率给出。没有把条件互信息中的 \(Z_0\) 任意加到整份 \(T_S\)。

## 3　内部只付一次条件熵

转到 \(L^2(q)\) 时 \(P_J\) 就是给 \(T_{J^c}\) 的条件期望。故 \(I\subset J\) 时 \(P_I P_J=P_J\)。两个不交集合没有共同作用项时，给其余坐标后独立，两个投影交换。由于 RT16 的作用径为 \(O(x^{70}/d_m)=o(D)\)，给定 \(S\) 后 \(q\) 在各 \(B_C\) 上为乘积。于是
\[
             d_A\le\sum_C d_{B_C}\le\sum_C d_C\le C\epsilon .      \tag{LS9}
\]
第一步按任意顺序揭 \(B_C\)，每一步的参考条件行只依 \(S\)。将真条件加到所有其它 \(B\) 后，由凸性各项只增。无需 \(p\) 有条件乘积结构。

令 \(\Phi=\sqrt p\,e_h\)，\(Z=T_S\)。定义
\[
 \begin{split}
 D_Z&=D_{\rm KL}(p_{A|Z}\Vert q_{A|Z}),\quad
 b_Z=\left(\int \sqrt{p_{A|Z}q_{A|Z}}\right)^2,\\
 W&=\Phi^*P_A\Phi=\operatorname{diag}(w_j),\quad
 w_j=E_p[{\bf1}_{h=j} b_Z].
 \end{split}                                                       \tag{LS10}
\]
给外场后号已知，故这里确为对角阵。Jensen 先给 \(b_Z\ge e^{-D_Z}\)，再给
\[
 0\le w_j\le\pi_j,\qquad
 \sum_{j:\pi_j>0}\pi_j\log(\pi_j/w_j)\le E_pD_Z=d_A\le C\epsilon .
                                                                    \tag{LS11}
\]
质量为零的号略去。\(W\) 对每个后续谱窗都相同。由 LS6、8，
\[
 \Psi^*P_A\Psi\succeq \tfrac12 W-R_{\rm wall},\quad
 R_{\rm wall}=(\Psi-\Phi)^*(\Psi-\Phi),\qquad \operatorname{Tr}R_{\rm wall}\le C/X .
                                                                    \tag{LS12}
\]
这一步允许 \(\Phi\) 不在 \(\Pi\) 中。统一的谱秩结论使用 \(\Psi\) 的不变性。

## 4　有界多项式的局部性

### 4.1　两条有限算子不等式

给一列正交投影 \(P_i\)，令 \(U=P_m\cdots P_1\)，本小节的 \(m\) 只表示列长。投影间不交换图最大度为 \(\Delta\)，\(H=\sum_i(1-P_i)\)。有
\[
 \|H^{1/2}Uv\|^2\le \Delta^2(\|v\|^2-\|Uv\|^2),\qquad
 T H T\preceq\Delta^2(T-T^2),\quad T=UU^* .                     \tag{LS13}
\]
令 \(v_i=P_i v_{i-1},\ v_0=v\)。第 \(i\) 项的缺陷 \(\|(1-P_i)v_j\|\) 在 \(j=i\) 为零，随后交换步不增，其余步至多增加 \(\|v_j-v_{j-1}\|\)。对每项用 Cauchy 后求和，每个增量被用至多 \(\Delta\) 次，增量平方和望远镜。第二式将输入换为 \(U^*v\)。这也给出了所需投影乘积估计的证明。以下在算子式中用 \(T\) 表示正收缩，坐标仍以带集合下标的 \(T_J\) 表示。

对整数 \(s\ge1\)，在 \(0\le z=\cos^2\theta\le1,\ 0\le\theta\le\pi/2\) 上设
\[
 G_s(z)=\left(\frac{\sin(s\theta)}{s\sin\theta}\right)^2,\qquad
 F_s(z)=z^2G_s(z),\qquad G_s(1)=1 .                              \tag{LS14}
\]
等比和的模平方给 \(G_s\) 为 \(z\) 的 \(s-1\) 次多项式，\(0\le G_s\le1\)，\(0\le F_s\le1\)，\(F_s(1)=1\)。有
\[
 (1-z)G_s(z)\le s^{-2},\qquad
 s^2(1-z^2)\,[zG_s(z)]^2\le256[1-F_s(z)^2].                      \tag{LS15}
\]
第一式直接。第二式在 \(s=1\) 直接，\(y=1-z\ge2/s^2\) 时 \(G_s\le1/(s^2 y)\le1/2\)，左端至多一。其余情形用
\[
 1-G_s=\frac4{s^2}\sum_{j=1}^{s-1}(s-j)\sin^2(j\theta).
\]
保留 \(j\le\lfloor s/2\rfloor\)，此时 \(j\theta\le\pi\sqrt2/4\)，\(\sin(j\theta)\ge2j\sqrt y/\pi\)。由 \(\lfloor s/2\rfloor\ge s/3\) 得 \(1-G_s\ge 8s^2y/(81\pi^2)\)，足够。**不假定 \(F_s(T)\) 逐点保正**，只用谱序和次数。

### 4.2　只查室时的简化版

每室取 \(P_i\)，按四轴奇偶向量排成 16 层，每层内交换。异室只在网格最大距离至多一时可能不交换。令 \(U_D\) 为这 16 层的乘积，\(T=U_DU_D^*\)。由 LS13，
\[
       0\preceq T\preceq1,\quad T H_D T\preceq C(T-T^2).
                                                                    \tag{LS16}
\]
只要 \(H_D\) 的结论，直接用此 \(T\) 跳到 §4.4。以下多作一次滤波，保证同一子空间也能查单边。

### 4.3　两个尺度共同使用的算子

将每个 \(D\) 室每轴分成 \(b\) 段，各段相差至多一个第 \(m\) 层格步，重复同一划法。取
\[
       b=\left\lfloor {D d_m\over C_0 x^{70}}\right\rfloor\ge128
\]
且 \(C_0\) 足够大，使最短段严格大于局部作用格径。由 RT16 的读径及层选择，充分晚时可行。称这些小室为细胞，距离用其指标的最大圆距，\(H_b\) 是每细胞速率一的投影和。每细胞至多 \(C x^{280}\) 条正边，故
\[
 H_e\preceq C x^{280} H_b,\qquad
 \mathcal A\preceq C L^2 (H_D+b^2H_b).                            \tag{LS17}
\]
后一式使用 \(b\asymp Dd_m/x^{70}\)。细胞间也只在距离一以内可能不交换。按奇偶作 16 层 \(U_b\)，记 \(T_b=U_bU_b^*\)。

每个 \(D\) 室 \(i\) 再取其相邻各一室的 \(3^4\) 室并 \(J_i\)，\(H_+=\sum_i(1-P_{J_i})\)。按中心模四作 \(4^4\) 层 \(U_+\)，最大不交换度为绝对常数。取
\[
       s=\lfloor b/64\rfloor,\qquad
       V=F_s(T_b)U_+,\qquad T=VV^* .                              \tag{LS18}
\]
先说明实际用到的有限传播。若 \(v\) 满足某区域 \(B\) 内所有 \(P_Iv=v,\ I\subset B\)，加一层彼此交换的局部投影 \(P_J\) 后，在向内缩去
\(\max_J(\operatorname{diam}J+1)\) 个细胞的区域内仍满足此条件。对其中的 \(I\)，与 \(P_I\) 可能不交换的 \(J\) 全含于 \(B\)，在本层先作用这些 \(P_J\)，它们保持 \(v\)，其余都与 \(P_I\) 交换。初态在 \(\operatorname{ran} P_B\) 即可起步。结论对同样总传播距离内的单项式的任意线性组合都成立。

因 \(32(s+1)\le b\)，\(F_s(T_b)\) 的每个单项式总传播至多一室。故
\[
 (1-P_i)F_s(T_b)P_{J_i}=0,\qquad
 F_s(T_b)H_DF_s(T_b)\preceq H_+ .                                \tag{LS19}
\]
第二式逐项用 \(F_s\) 的收缩性。再由 LS13、15 及 \(s\ge b/128\) 得
\[
 b^2 F_s(T_b)H_bF_s(T_b)\preceq C[1-F_s(T_b)^2].
\]
把两式作用在 \(U_+v\) 上，前项由 LS13 收费，后项恰由余下的范数亏损支付。因此
\[
 \|(H_D+b^2H_b)^{1/2}Vv\|^2\le C(\|v\|^2-\|Vv\|^2),\qquad
 T(H_D+b^2 H_b)T\preceq C(T-T^2).                                \tag{LS20}
\]
每个 \(P_{J_i}\) 层总传播至多 \(3b\) 个细胞。故 \(V\) 每个单项式至多 \((3\cdot256+1)b\)，\(T\) 至多 \(1538b\)。次数很大时仍只用最大传播距离，无需估计多项式系数绝对值之和。

### 4.4　去掉走廊上的更新

取 \(k\mid K\) 且 \(8192\le k\le K/16,\ K/k\) 是二的幂。记
\[
            \tau=k/L,\qquad r=\lfloor k/4096\rfloor,\qquad F=F_r(T).
\]
按 \(k\) 个室的边长另作细分立方 \(C'\)，只选碰 \(S\) 的那些，数目至多 \(8(L/K)(L/k)^3\)。将每个所选 \(C'\) 沿各轴向前扩 \(k\)、向后扩 \(2k\) 个室，得 \(J(C')\)，边长 \(4k\)。按细分立方编号模八分 \(8^4\) 类，同类的 \(J(C')\) 之间无共同作用项。

依次处理各类。处理一类时，把本类 \(C'\) 内的走廊室记为 \(S'\)，将 \(T\) 中所有更新集合与 \(S'\) 相交的投影换成恒等，包含 \(P_{J_i}\) 和细胞投影，已删的保留删除。每一步都从同一公式 LS16 或 LS18 重建 \(T\)，各自仍是正收缩。比较相邻两步的 \(F_r(T)\)。令 \(R\) 为本类 \(P_{J(C')}\) 的乘积，是正交投影。**两步的差在 \(\operatorname{ran}R\) 上为零。** 事实上，每个要删的投影都在某个 \(C'\) 的 \(3b\) 细胞邻域内，整个单项式的传播距离加上此余量不超过
\[
                 [1538(r+1)+3]b\le kb .
\]
故作用到这个位置时，按 §4.3 的逐层论证它仍保持当前向量。单室版按 \(b=1\)、传播 \(32(r+1)\) 即可。同层内先做待删投影。两边按同一多项式展开逐项相同。

两步的差自伴，范数至多一，故其正负两面都由 \(1-R\preceq\sum_{C'\ {\rm 本类}}(1-P_{J(C')})\) 控制。所有类删完只剩 \(A\) 内的更新，每个都保持 \(\operatorname{ran}P_A\)，最终多项式在其上为恒等，在正交补上非负。由此得到全空间算子式
\[
 \boxed{\qquad
 F_r(T)\succeq P_A-\sum_{C'\cap S\ne\varnothing}(1-P_{J(C')}).
 \qquad}                                                         \tag{LS21}
\]
这是走廊只付体积比例的关键。没有要求整条绕圆走廊的联合 KL 小，也没有让每一个细步重付大盒费用。

## 5　从二次型到谱分布

LS5–7 按走廊立方数相加，得
\[
 \operatorname{Tr}\Psi^*\sum_{C'\cap S\ne\varnothing}
             (1-P_{J(C')})\Psi
       \le C(\epsilon\tau+\tau^3/X).
                                                                    \tag{LS22}
\]
另一方面，LS17、20 和 LS15 给
\[
 \|\mathcal A^{1/2}F^{1/2}\|^2
 \le C L^2\sup_{0\le z\le1}(z-z^2)G_r(z)\le C/\tau^2 .            \tag{LS23}
\]
这里 \(F^{1/2}=T G_r(T)^{1/2}\)。单室版用 LS16。\(F\) 可破坏网平移。将 \(E_\omega\) 在 \(\Pi\) 的正交补上延零，由 \([\Pi,\mathcal A]=0\) 得
\(\|F^{1/2}(\Pi-E_\omega)\|^2\le C/(\omega\tau^2)\)。分解不变输入 \(\Psi\)，可得
\[
 \Psi^* F\Psi\preceq2\Psi^*E_\omega\Psi+
                      {C\over\omega\tau^2}\Psi^*\Psi .
\]
合并 LS12、21–23，
\[
 \tfrac12 W\preceq 2\Psi^*E_\omega\Psi+R_\omega,\qquad
 R_\omega\succeq0,\quad
 \operatorname{Tr}R_\omega\le C\left[X^{-1}+\epsilon\tau+
                                      (\omega\tau^2)^{-1}\right].
                                                                    \tag{LS24}
\]

将 \(w_j\) 降序排成 \(w_j^\downarrow\)，相同置换作用在 \(\pi\) 上得 \(\pi'_j\)。把 LS24 沿 \(\ker(E_\omega\Psi)\) 取迹，删除至多 \(r_\omega\) 个方向至多丢掉最大的 \(r_\omega\) 个对角元之和。于是
\[
 \boxed{\quad\sum_{j>r_\omega}w_j^\downarrow
     \le C[X^{-1}+\epsilon\tau+(\omega\tau^2)^{-1}].\quad}         \tag{LS25}
\]
也可直接用 LS11。若 \(z=(1-r_\omega/M-C/\sqrt X)_+>0\)，则左边至少 \(z\exp(-C\epsilon/z)\)。理由是相应 \(\pi'\) 质量至少 \(z\)，各项损失均非负，在此尾部用 Jensen。

为证较强的 LS3，在 \(1\le\omega\le X^3\) 取 \(\tau\asymp 2^{-44}\omega^{-1/3}\) 的下一档二进分割。\(X=O(\log(2+u))\) 保证最窄一档仍有 \(k\to\infty\) 且整除可行。外盒与细格只需同时满足这一有限批参数。此时
\[
 \sum_{\lambda_j>\omega} w_j^\downarrow
         \le C(1+\epsilon)\omega^{-1/3}.
\]
令 \(Y_j=1+\min(\lambda_j,X^3)\)。按尾积分，固定 \(\alpha=1/6\)，有 \(\sum_j w_j^\downarrow Y_j^\alpha\le C(1+\epsilon)\)。由于 \(W\) 和所排的次序与 \(\omega\) 无关，Jensen 与 LS11 给
\[
 \alpha\sum_j\pi'_j\log Y_j
 \le \sum_j\pi'_j\log(\pi'_j/w_j^\downarrow)
           +\log\sum_jw_j^\downarrow Y_j^\alpha
 \le C\epsilon+\log[C(1+\epsilon)] .                             \tag{LS26}
\]
由 LS8 换成均匀权至多损失 \(C\log(1+X^3)/\sqrt X\)，证明 LS3。对 \(j>r_\omega\) 有 \(\lambda_j\ge\omega\)，故得 LS4。整个证明只对 \(M\) 列取有限迹。

## 6　正反路径与一般概率版

沿用 [QO19、24–25](../physical-quotient155/README.md) 的设定。在任意预置次序中，每个 \(D\) 室出现至多 \(k_D\) 次，每条单边至多 \(k_e\) 次，中间可以插入任意多次 \(\Pi\)。设乘积为 \(U\)，\(V_0=\Pi U\Pi\)。对 \(v\in\operatorname{ran}E_\omega\)，输入各项缺陷平方的和至多 \(\omega(k_Da_D+k_ea_e)\|v\|^2\)。由投影乘积的望远镜估计 QO19，
\[
        \|V_0v\|^2\ge[1-4\omega(k_Da_D+k_ea_e)]\|v\|^2 .           \tag{LS27}
\]
当 \(k_Da_D+k_ea_e=o(1)\)，取慢增 \(\omega\to\infty\)，由 LS4 得至少 \((1-o(1))X\) 个方向的最小增益趋一。若有完整覆盖使核有界，特别是先完整扫所有 \(D\) 室再取商，RT21 的正反积分满足
\[
                   {\cal R}=\|V_0\|_{\rm HS}^2\ge(1-o(1))X .
                                                                    \tag{LS28}
\]
单室试验可扫 \(o((u/D)^2)\) 轮。这里对真外场的费用只出现在 LS9、22。路径各步用同一 \(q\) 的真实条件行，非相容的两组行不具备本证明所用的投影包含。若中间随机平移导致漏更，仍有 LS27，写 LS28 前要保证完整覆盖。

**去掉 LS8 的较弱版。** 在一般概率表，若只知 LS5–7 及 \(\|\Psi^*\Psi-I_M/M\|_1=O(X^{-1/2})\)，仍可在固定大窗得 \(cX\) 维。另要求每只大盒 \(C\) 有 \(\|Q_C f\|^2=O(1/X)\)，并有接近硬号的 LS6 首式。令 \(l=\arg\max f\)，\(\Theta=\sqrt p\,e_l\)，则 \(\|\Psi-\Theta\|_{\rm HS}^2=O(1/X)\)。给 \(B_C^c\) 用条件均值的最大分量预测 \(l\)，其错率 \(O(1/X)\)，因为 \(f\) 与 \(e_l\) 及与条件均值的均方差都为 \(O(1/X)\)。故 \(I(l:T_{B_C}\mid T_{B_C^c})=O(\log X/X)\)，可对错号指示及错时余下 \(M-1\) 项直接算熵。条件在 \(l\) 后再用 LS9 的链式比较并平均，
\[
 E_{p(Z,l)}D_{\rm KL}(p_{A|Z,l}\Vert q_{A|Z})
 \le\sum_C[d_{B_C}+I(l:T_{B_C}\mid T_{B_C^c})]
 \le C\epsilon+O(\log X/X).
\]
大盒数为固定常数。逐号计算 \(P_A\Theta\) 的列范数再用 Jensen，得到
\[
       \operatorname{Tr}\Theta^*P_A\Theta\ge
             \exp[-C\epsilon-O(\log X/X)].                        \tag{LS29}
\]
此时不要求投影后的列正交。先选足够小的固定 \(\tau\)，再选足够大的固定 \(\omega\)，用 LS21–24 的迹版得 \(\operatorname{Tr}\Psi^*E_\omega\Psi\ge c>0\)，而此迹至多 \(r_\omega/M+O(X^{-1/2})\)。这证明 \(r_\omega\ge c'X\)。在物理应用中，LS8 提供了同一张固定对角表，故能加强为 LS3–4。

**重复同一往返。** 若一次预置的完整覆盖给 \(V_0\)，设 \(B=V_0^*V_0\) 限制在不变空间，\(d=k_Da_D+k_ea_e=o(1)\) 只计一次单向表。此表反复正反执行，每次转向都按 QO25 取商。由 LS27 的二次型证明，\(1-B\preceq4d\,\mathcal A_0\)。取固定 \(\omega_*\) 使 LS4 至少给 \(cX\) 维。充分晚有 \(4\omega_*d\le1/2\)。对任意整数 \(j\ge1\)，
\[
 \boxed{\quad \operatorname{Tr}B^j\ge cX(1-4\omega_*d)^j
                              \ge cX e^{-8\omega_*jd} .\quad}     \tag{LS30}
\]
所以每室一次的固定顺序在任意固定倍扩散时间 \(j\le C_*(u/D)^2\) 仍给 \(c(C_*)X\)。甚至 \(jd=o(\log X)\) 时仍有 \(X^{1-o(1)}\)。这一步用同一个正算子的幂，未将变化扫序的奇异值逐个相乘。

## 7　两个加强

**小费用时的共同子空间。** 固定 \(k=K/16\)，即固定 \(\tau\)。LS10–11 给 \(\|(1-P_A)\Phi\|_{\rm HS}^2=1-\sum_j w_j\le d_A\)，用 \(\|\Psi-\Phi\|_{\rm HS}^2\le C/X\)，再用 LS21–22 得
\[
 \operatorname{Tr}\Psi^*(1-F)\Psi\le C\epsilon,\qquad
 F\mathcal A F\preceq C(1-F^2).                                  \tag{LS31}
\]
第二式由 LS17、20 后用 LS15 的**第二式**，\(L^2/r^2\) 此时有界。令 \(\Xi=\Pi F\Psi\)，因 \(\Pi\) 约化 \(\mathcal A\)，
\[
 \operatorname{Tr}\Xi^*\mathcal A\Xi\le C\epsilon,\qquad
 0\preceq\Psi^*\Psi-\Xi^*\Xi,\qquad
 \operatorname{Tr}(\Psi^*\Psi-\Xi^*\Xi)\le C\epsilon .             \tag{LS32}
\]
末式中先付 \(1-F^2\)，再付 \(\|(1-\Pi)F\Psi\|_{\rm HS}^2\le\|(1-F)\Psi\|_{\rm HS}^2\)。按 LS6、8 的秩一差或 QO20 前的 Gram 比较，\(\|\Psi^*\Psi-I_M/M\|_1\le C/\sqrt X\)。保留 \(\Xi^*\Xi\) 中至少 \(1/(2M)\) 的方向后按实际长度归一，得不变空间内的正交组 \((v_i)\)，
\[
 \#\{v_i\}\ge M(1-C/\sqrt X-C\epsilon),\quad
 \frac1M\sum_i\langle v_i,\mathcal A_0v_i\rangle\le C\epsilon,\quad
 r_\eta\ge M[1-C/\sqrt X-C\epsilon(1+1/\eta)] .                    \tag{LS33}
\]
末式用每个归一化向量在 \(E_\eta\) 以外的质量至多为能量除以 \(\eta\)，再用正交性。这一步没有将两个单独的低谱子空间直接求交。沿 RT24 的 P1b 小首根偏差列用 \(n+2\) 取本页层号，实际边长 \(64u_n\)，在该层 \(\epsilon=O(c_n+1/X_n)\)。当 \(\epsilon\to0,\ \eta\gg\epsilon\) 时，LS33 给出同一批 \((1-o(1))X\) 维方向。

**同时允许合并细边。** 取 \(R_0=\lceil C_{\rm loc} x^{70}\rceil\) 个 \(m\) 层格步，覆盖 RT16 的作用径。沿用前面的 \(b\)，增大 \(C_0\) 使最短细胞边长大于 \(R_0\)。令 \(H_b^+\) 为以每个细胞为中心，合其各轴相邻各一细胞再作投影的和。对 \(1\le l\le R_0\) 取起点为 \(z\)、边长 \(l\) 格步的盒 \(I_{z,l}\)，令
\[
 \bar H_l=l^{-4}\sum_z(1-P_{I_{z,l}}),\qquad
 a(l)= (l/(ud_m))^2(1+R_0/l)^6 .
\]
将各盒交给起点所在细胞，整盒含于其扩展中，每细胞至多 \(C R_0^4\) 个起点。得
\[
 \bar H_l\preceq C(R_0/l)^4 H_b^+,\qquad
 \mathcal A+\bar H_l/a(l)\preceq C\mathcal B,\qquad
 \mathcal B=L^2(H_D+b^2 H_b^+).                                  \tag{LS34}
\]
同样适用于一次不重叠的 \(l\) 网铺满，按每室速率一，每细胞涉及的盒数至多 \(C(R_0/l)^4\)。这里网是否保原平移只影响后者本身的谱解释，LS34 是全空间二次型。

对 \(\mathcal B|_{\operatorname{ran}\Pi}\) 重作 LS18–33。仅须在细胞一级按模四排 \(4^4\) 层，内滤波取 \(s=\lfloor b/2048\rfloor,\ b\ge8192\)。因
\[
  2\cdot 4^4\cdot 3(s+1)\le b,\qquad b/s\le4096,                  \tag{LS35}
\]
内层传播仍不超一室，两次 LS13 的度都为常数，LS19–23 的外层传播与几何完全不变。细胞划法逐 \(D\) 室重复，\(\mathcal B\) 约化 \(\Pi\)。故 LS4 或 LS33 给出的这一次子空间对 **全部** \(l\le R_0\) 同时有 \(\bar H_l\le C\omega a(l)\) 的二次型界，无须再按档数计费。这不意味着把所有 \(l\) 的归一化和按相同常数上控。

## 8　怀疑派核查、否证与复算

* 这给出原历史的必要条件。在 P1a 上，若同一 \(q\) 的 \(H_D|_{\operatorname{ran}\Pi}\) 在某个任意慢放大的扩散窗中只有 \((1-\delta)X\) 个方向，\(\delta>0\) 固定，或某次符合 LS28 的完整试验所得返回低于 \((1-\delta)X\)，即与上述条件矛盾。尚无这样的上界。辅助谱不等于原 Gauss 热根。未证明普通 S1、P1a 退出、严格单尺度初值或指定相质量隙。
* LS9 要求局部作用在走廊两边确实分开。即使每一张单室行都归一，若没有共同参考律，投影包含和 LS9 都可能失效。LS21 也不能省去走廊扩张，复算中保留了扩张不足时的非零残差。LS3 的 \(X^3\) 截断用于控制 LS12 的小量，不外推到无限谱。
* **两位反向对照。** 只删 LS9 的分离条件，保留严格正且相容的行。取 \(q(00)=q(11)=(1-\delta)/2,\ q(01)=q(10)=\delta/2,\ 0<\delta<1/2\)。将第一位为零的质量乘 \(3/2\)，为一的乘 \(1/2\)，得 \(p\)。记 \(b(t)=t\log(2t)+(1-t)\log(2-2t)\)。由链式法则，
  \[
    d_{\{1,2\}}=b(3/4)>0,\qquad d_{\{2\}}=0,\qquad
    d_{\{1\}}=b(3/4)-b(3/4-\delta/2)\longrightarrow0
              \quad(\delta\downarrow0).                         \tag{LS36}
  \]
  两只相邻室都有正确的条件费用，合在一起不能照用 LS9。该例只针对跳过分离的一步。
* 对紧致 \(U(1)\) 与三色 Maxwell，规变取商仍允许绕数和长波。自由纵模 \(E=2\pi/x_{\rm long}\)，在 \(x_{\rm long}=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 再 \(x_{\rm long}\to\infty\) 则趋零。一般投影论证不排这些情形，RT16 的单连通修补另有群条件。Banks–Zaks 与热边界 \(\mathcal N=4\) 的共形长波、\(Z_c=1/T_c\) 处三维 Ising 解禁闭临界，也可能使辅助更新变慢。没有在这些对照上假定统一快混合。
* LS15 用有理数核对 1,900 组。LS21 在 80 位正 Ising 圆 \(q(\sigma)\propto\prod_i(2+\sigma_i\sigma_{i+1})\) 上另核 280 个整数等式。单点条件均值是 \(2(\sigma_{i-1}+\sigma_{i+1})/5\)，故在单自旋线性张成内可以逐层保留公分母。对 \(F_s\) 的 \(s=1,\ldots,8\)，删去零点更新后，所有距它超过 \(4(s+1)\) 的单自旋输出不变，距离三的输出均改变。
* 另查 249 个四维几何、72 组正概率表谱窗和 17 个 LS36 对照。128 点单粒子条件投影仅用于测 LS13–23 的算子代数，未拿它验证 LS9。12 次矩阵比较在走廊扩张不足时的最小 Frobenius 残差为 \(0.706258\)（六位小数）。矩阵断言的浮点容差为 \(2\cdot10^{-10}\) 量级。
* 在项目根运行 `python3 -B math_tools/handoffs/2026-12-15/physical-cost157/check.py`。仅用 Python 标准库和 NumPy，确定性运算，不写文件。核对有限条件投影、条件 KL、保留的对角亲和度、单项式传播、两级滤波、谱序、截断对数及反向对照。取自本库上述原稿和本轮独立推导，无新增物理采样或外部输入。
