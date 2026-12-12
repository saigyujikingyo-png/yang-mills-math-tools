# 对照第 56 轮的中性谱窗与有限矩阵

本页给出 [HARDY (71)](HARDY.md) 之后可直接转用的尺度。记
\[
 h=\log(2+\beta),\quad \zeta=\beta^{-3/4}h,\quad
 M=2\lfloor c_1\beta^{1/4}\rfloor,\qquad \mathfrak a=g\pi^2/45 .
\]
空间三周期均至少 \(M\)，\(V\) 是空间格点数。普通时间长度是格步，能量按原转移除以其真实首值后取负对数。这里 \(S(w)\) 与 \(S_2(w)\) 同 [PRESSURE](PRESSURE.md)。

## 1　哪些类型保留新的尺度

[第 56 轮原压力](../charge-pressure56/README.md) 的 \(\epsilon=(1+\beta)^{-1/4}h^{5/4}\) 给长圆单位空间体积余项 \(C\epsilon^{3/4}\)。[中性能量段](../neutral-growth/MICROCANONICAL.md) 的热迹主项要求 \(n^4\epsilon\to0\)，累计能量计数主项要求 \(E/V\) 远大于 \(\epsilon\)。该证明还用了单独的空间类型标记损失 \(C n\log(2+\beta V)\)。本页将两类损失分别保留。

考虑 \(\beta\to\infty,\ n\to\infty\)。全空间新的热迹主项
\(\log Z(n)=(\mathfrak a+o(1))V/n^3\)
只需 \(n^3\zeta\to0\)。另按 [MARKER](../neutral-growth/MARKER.md) 限制为正维紧连通半单群和偶周期立方空间，记
\(B_V=\log(2+\beta V)\)。以中性表示三个空间方向的中心皆平凡，分以下两种情况。

* 对中性且完全空间不变的类型，保持同一条件 \(n^3\zeta\to0\)。共同不变投影的有限群平均中，所有扭转迹非负，因为原转移的正整数幂有非负配置核。只保留单位元，损失至多 \(\log(48|Z(G)|^3 V)\)。因 \(V\ge c\beta^{3/4}\)，有 \(\log V/V\le C\zeta\)。
* 对任意指定中性空间类型，包括零动量剪切双重态，按 [MARKER (1)](../neutral-growth/MARKER.md) 再要求 \(n^4 B_V/V\to0\)。这保证偶数 \(n\) 上标记损失为 \(o(V/n^3)\)。最近的两个偶数夹逼给出其他实数 \(n\to\infty\) 的主项。仅由 \(n^3\zeta\to0\) 不能推出这条附加条件。

对两个投影情形都可用 [TILT (1)](../neutral-growth/TILT.md) 的有限荷矩阵。按第 56 轮能量段第 2 节的证明，原单步遗漏相对于等型迹至多
\(e^{-c V+C n B_V}\)，第一种情况可把 \(C n B_V\) 换为 \(C+\log V\)。因为这些指数误差乘 \(n\) 也趋零，Schatten Hölder 后仍保留同一主项。两个矩阵都用未截断的真空值。

记 \(r=E/V\to0\)。全空间及第一种投影取 \(\zeta^{4/3}/r\to0\)，第二种另取 \(B_V/(V r)\to0\)。则相应的正谱能量满足
\[
     \log\#\{i:e_i\le E\}
        =\left(\frac{4}{3^{3/4}}\mathfrak a^{1/4}+o(1)\right)
                              V^{1/4}E^{3/4}.                      \tag{72}
\]
同一主项适用于 \((1-\theta)E<e_i\le E\) 的任意固定 \(0<\theta<1\)。确实中心倾斜步数 \(n_0=(3\mathfrak a/((1-\delta)r))^{1/4}\) 和它的任一固定正倍数满足刚才对应的条件，而且 \(V/n_0^3\to\infty\)。[第 56 轮能量段第 3 节](../neutral-growth/MICROCANONICAL.md) 的上下指数倾斜逐项适用。这里
\(\zeta^{4/3}=\beta^{-1}h^{4/3}\)，在最小的 \(V\asymp\beta^{3/4}\) 下，全空间热步数可取任意固定幂 \(0<\alpha<1/4\) 的 \(\lfloor\beta^\alpha\rfloor\)，任意指定中性类型由上述证明可取 \(0<\alpha<3/16\)。不声称标记费用最优。

## 2　三条原圆共用一个有限压缩

本节重新允许 [HODGE](HODGE.md) 的一般群。在固定有限格上，以 \(A\) 为未除首值的原自伴转移，任选 [第 56 轮有限荷压缩 (5)–(7)](../charge-pressure56/README.md) 的 \(B\)，使
\[
 (1-\eta)\lambda_A\le\lambda_B\le\lambda_A,\qquad
 (1-\eta)^u\le\frac{\operatorname{Tr}B^u}{\operatorname{Tr}A^u}\le1
\]
对所有正整数 \(u\) 成立，\(0<\eta<1\)。记 \(d_\eta=-\log(1-\eta)\)，以 \(S_B\) 表 \(B\) 除自己首值的对数热迹。对 \(L>n\ge2M\)，\(J=L+K(L-n)\) 及任意正整数 \(K\)，有
\[
   |\Xi_K^A(n,L)-\Xi_K^B(n,L)|
                      \le (1+1/K)L d_\eta .                        \tag{73}
\]
因为三条圆在对数权上的误差均落在 \([-u d_\eta,0]\)，而正、负权重分别乘各自长度之和都为 \((1+1/K)L\)。真空系数在各矩阵内先消去。第三圆本身可能很长，却没有乘 \(K\) 的误差放大。

在 \(B\) 上再取 \(v>0\)，令
\[
   s_*=\frac{S_B(M)+v}{n-M},\quad
   P_*={\bf1}_{[\lambda_B e^{-s_*},\lambda_B]}(B),\qquad B_*=B P_* .
\]
则
\[
 \begin{split}
       \log\operatorname{rank}P_*&\le 2C_G V\zeta+2M d_\eta+v ,\\
       |\Xi_K^B-\Xi_K^{B_*}|
                 &\le (1+1/K)[-\log(1-e^{-v})] .                 \tag{74}
 \end{split}
\]
确实 \(S_B(M)\le S(M)+M d_\eta\)。保留的本征值各在 \(M\) 步贡献至少 \(e^{-M s_*}\)，故对数秩至多 \(S_B(M)+M s_*\le2S_B(M)+v\)。对全部 \(u\ge n\)，遗漏的归一总迹至多
\(e^{S_B(M)-(u-M)s_*}\le e^{-v}\)，原首值仍保留。对数相对误差遂都在 \([\log(1-e^{-v}),0]\)，按正负项分别计即得 (74)。

综合 [EXCESS (49)](EXCESS.md)，得到
\[
  |\mathcal H(n,L)-\Xi_K^{B_*}(n,L)|
  \ \le\ C_G V\zeta/K+(1+1/K)
              \{L d_\eta-\log(1-e^{-v})\}.                         \tag{75}
\]
例如取 \(K=V,\ \eta=(\beta L)^{-1},\ v=\log\beta\)，所有整数 \(L>n\ge2M\) 共同有 \(O_G(\zeta)\) 的绝对误差。所需压缩的对数秩至多 \(C'_G V\zeta\)，因 \(V\zeta\ge c h\)。可由有限荷矩阵的真实非零谱计算，未知的原真空首值不出现在代理中。

进一步，若愿保留有限矩阵自身的首值，可直接用 \(\mathcal H_{B_*}=S_{B_*}(n)-S_{B_*}(L)\)，有
\[
          |\mathcal H-\mathcal H_{B_*}|
                  \le Ld_\eta-\log(1-e^{-v}).                     \tag{76}
\]
对 \(A\) 到 \(B\)，误差写成两个未归一迹对数误差之差再加 \((L-n)\log(\lambda_B/\lambda_A)\)，下端 \(-Ld_\eta\)，上端 \(Ld_\eta\)。对 \(B\) 到 \(B_*\) 首值不变，按同号误差区间即得。式 (75) 允许只看三条整数原幂迹，(76) 允许计算首值。两种表达都不要求先验控制 \(S(L)\) 的常值部分。这里没有断言 \(\Xi_K^{B_*}\) 或 \(\mathcal H_{B_*}\) 在固定物理极限下已有所需的增长上端。

