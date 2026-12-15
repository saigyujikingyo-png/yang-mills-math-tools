# 局部距离的配置导数和有限格速率

本页细化 [SPEED §3–5](../physical-speed94/SPEED.md) 的参数。
仍在原 Wilson 权及同一表示度量上，所有格点周期偶且至少四。
设 \(N\) 为四维顶点数，支架之间实际物理距离至少 \(r>0\)。
令 \(F\) 规范不变。\(G\) 只需平方可积。
在固定物理盒上，若 \(\beta\ge c\log(1/a)\)，
\(\|F\|_\infty\le a^{-b}\)，则任意 \(q_*>0,\ U>0,\ u_*>0\)
均可取固定 \(C\)，对充分小 \(a\) 及 \(u_*\le u\le U\log(1/a)\) 有
\[
 \boxed{\quad
   |\langle G,Y(Y+u^2)^{-1}F\rangle|
    \le e^{-ur+C u[\log(1/a)]^{-1/5}}\|G\|_2
                        \big(\|F\|_2+a^{q_*}\big).\quad}             \tag{A1}
\]
这里 \(r\) 固定，\(C\) 可依赖所列参数、群、表示及盒。
只需各物理周期有正下端且 \(N\le C_0a^{-n}\)，
也可让盒随原格增长，并按这个多项式上端选择 \(C\)。
这只是交叉预解式估计上的同时取极限。
原词见证、Schatten 取整及其余物理输入仍各用原先的限序。

对固定物理盒的定性式，还可把
\(\beta\ge c\log(1/a)\)、输入的多项式上确界一起换成
\[
  L=\log(1/a),\quad \log(2+\|F\|_\infty)+L=o(\beta^2),\qquad
  a\,\frac{\log(2+\|F\|_\infty)+L}{\beta}\longrightarrow0.           \tag{A2}
\]
仍要求两端二范数有界。于是有界源只需 \(\beta/\sqrt{L}\to\infty\)。
在原 \(\beta\asymp L\) 下，\(\log(2+\|F\|_\infty)=o(L^2)\) 即可。
这些是充分条件，未确定临界增长速率。

## 1　面阈值计数

记 \(l_p=1-\Re\operatorname{tr}P_p/d\)。按原稿的胞棋盘，
对任意 \(m\) 张指定不同面，每张各选一只包含它的胞，去重后剩
\(k\le m\) 只。若所有指定面的 \(l_p\ge t\)，则
\[
   \sum_{\text{所选胞 }B}\sum_{p\subset B}l_p\ \ge\ m t .
\]
这保留了同胞多张面的贡献。由原稿的全铺上端，
\[
   \Pr(l_p\ge t\text{ 对全部指定面})
     \le \exp\{-\beta tm/8+k[\log C_G+2\dim G\log(1+\beta)]\}
     \le e^{-\beta tm/16},                                         \tag{A3}
\]
末式只需 \(\beta t\ge16[\log C_G+2\dim G\log(1+\beta)]\)。
对阈值 \(t/2\) 同理，费用变为 \(e^{-\beta tm/32}\)。
即使 \(m\) 和阈值随格变化，这个证明也没有额外的胞组合数。

## 2　方和估计

对 \(l_p\) 的每一条链接求单位速度导数，
减去零实迹的恒等矩阵项并用归一 Hilbert–Schmidt Cauchy，得
\[
           |\nabla_e l_p|\le\sqrt{2l_p},\qquad
           |\nabla^{\rm conf} l_p|^2\le8l_p .
\]
反向边使用 \(-\operatorname{Ad}(U_e^{-1})\) 保持速度模。
把原稿的转向因子取成固定光滑函数 \(h(l_p/t)\)，在 1 以下取一、2 以上取零。
每个被改动的转向成本是 \((|\psi_e-\psi_f|+\epsilon)h(l_p/t)\)，
梯度平方至多 \(C/t\)，只有 \(t\le l_p\le2t\) 时才可能非零。

式 (7) 的有限最小值可从一开始就只在简单路径中取。
任意一条简单路径至多用同一张面的四个转向对，
任一原链接至多属于六张面。因此每个配置坐标至多有 24 个梯度分量相加。
按坐标作 Cauchy 后求和，长度不超过 \(J\) 的路径值 \(p_{\rm cost}\) 满足
\[
  |\nabla^{\rm conf}p_{\rm cost}|^2\le C J/t,\qquad
  |\nabla^{\rm conf}p_{\rm cost}|^2\le C m/t\quad(\mathcal B^c).      \tag{A4}
\]
第二式因为图球内少于 \(m\) 张达到阈值的面。
在每个有限格上，路径族虽大仍有限。局部坐标下有限个光滑函数的最小值
有弱一阶导数，几乎处处等于某个获胜函数的导数。
可用 \(\min(f,g)=(f+g-|f-g|)/2\) 逐项取最小，
在相等集上 \(f-g\) 的梯度几乎处处为零。
故 (A4) 也适用于 \(\phi_e\)，没有乘路径数或配置坐标总数。
同样，原稿用在 \(m\) 张指定面上的截断乘积满足
\[
  |D\eta|^2\le \frac{C m}{\beta t}
               \mathbf1_{\{l_p\ge t/2\ \text{对全部指定面}\}} .
\]

取 \(X=D(A+u^2a^2)^{-1}F\)。按原稿以 \(\eta^2 v\) 测试标量预解，
对半径 \(J+2\) 的邻接图球，涉及的面至多 \(C(J+3)^4\) 张，
可用原格四维坐标盒覆盖。并界后得到
\[
  a^2\mathbb E\mathbf1_{\mathcal B}|X|^2
  \le C_{u_*}N [C(J+3)^4]^m
       \left(1+\frac{m}{a^2\beta t}\right)
             \|F\|_\infty^2 e^{-\beta tm/32}.                       \tag{A5}
\]
这是标量方程给出的带权界。只用事件概率不能替换左边。
球中少于 \(m\) 张不同面时直接没有该事件。

## 3　平衡参数

在 (A1) 中令
\[
   \epsilon=L^{-1/5},\quad t=\epsilon^2/(4d),\quad
   m=\lceil K\epsilon^{-2}\rceil,\quad
   J=\lceil12m/\epsilon\rceil+3,\quad \delta=\epsilon,\quad
   r_0=r-6\delta .
\]
\(K\) 是固定充分大的数。物理距离先减 \(2\delta\)，截断到 \([0,r_0]\)，
再以半径 \(\delta\) 卷积。得到一 Lipschitz 光滑函数，
二阶导数范数至多 \(C/\delta\)。因为 \(aJ=o(\delta)\)，
源端和目标端不受局部路径修改，仍分别为零和 \(r_0\) 的平台。

此时 \(\beta t/\log(1+\beta)\to\infty,\ m\log(J+3)=o(L)\)，
而 \(\beta tm/32\ge cK L/(128d)\)。
在 (A5) 中乘上
\[
      e^{2ur}(1+u^2)(1+J^2+J/(\beta t))
\]
后，由 \(u\le U L\) 仍可通过增大固定 \(K\) 使结果至多 \(a^{2q_*+1}\)。
增大 \(K\) 只改变 \(m,J\) 的固定前因子。

在好事件上，原稿 (9) 的半行预算至多
\(1+C(\epsilon+a/\delta)\)。
取 \(B_e=e^{\lambda a\phi_e}\)，用 (A4) 得联络损失系数至多
\[
        C\lambda^2 a^2 \frac{m}{\beta t}
          \le C_K\lambda^2 a^2 \epsilon .
\]
相邻边上 \(|\lambda a\Delta\phi|\le ULa(2J+1)=o(\sqrt\epsilon)\)，
故双曲余弦二次上端的相对余项也是 \(o(\epsilon)\)。
令 \(\lambda=u(1-C_1\epsilon)\)，在选定 \(K\) 后
取 \(C_1\) 足够大，可把好事件的两类误差严格吸收到 \(u^2a^2\)。
在坏事件上只需 \(|\Delta\phi|\le2J+1\) 和 (A4) 的第一式，
误差由 (A5) 加上述乘子控制。于是
\[
       \|D^*(BX)\|_2^2\le\|F\|_2^2+a^{2q_*}.
\]
用目标端平台和
\(-\lambda r_0\le-ur+(C_1r+6)u\epsilon\) 得 (A1)。
有限格光滑逼近可在每个实际支架内作，收缩保持上确界和规范不变性。

## 4　较慢的耦合增长

证明 (A2) 时先固定 \(u,\lambda<u,r_0<r,\delta,\epsilon\)，
预留 (9) 的严格余量。记
\(L_*=\log(2+\|F\|_\infty)+L\)，
取 \(m=\lceil K L_*/(\beta t)\rceil\) 及上节相同定义的 \(J\)。
此时 \(m/\beta=o(1),\ aJ=o(1)\)。
若 \(m\) 有界，候选组合费用有界。若 \(m\) 增长，因 \(m=o(\beta)\)，
\(m\log(J+3)=o(\beta m)\)。两种情形下，
\(N\le C e^{4L}\)，取固定 \(K\) 大即可使 (A5) 乘粗误差后趋零。
(A4) 使好事件上的配置导数损失为 \(o(a^2)\)。
在原稿相同限序下即得定性式。

甚至可不要求上确界。若 \(\beta\asymp L\)，两端二范数有界且
\[
                  \mathbb E |F|^2\log_+|F|=o(L^2),
\]
选 \(v_a\to\infty,\ v_a=o(L^2)\)，使左式为 \(o(v_a)\)。
把 \(F\) 截断在模 \(e^{v_a}\) 的圆盘中，二范数误差趋零，
支架和规范不变性保留。用标量预解乘子的二范数收缩及 (A2) 即得同一结论。
