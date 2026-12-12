# 从次临界衰减到原格 \(r^{-4}\) 端点

对照 [NECK](../shell-extension/NECK.md) 与 [BUBBLE](../shell-extension/BUBBLE.md)。考虑基本 \(SU(2)\) 表示的四维各向同性 Wilson 作用、有限作用无限格驻点，取 \(0<S\le M<2\pi^2\)。沿用正向开路差 \(F\)、模长 \(u\)、核心集 \(\mathcal C=\{u\ge\epsilon\}\) 以及欧氏距离 \(r(x)=\mathrm{dist}(x,\mathcal C)\)。其中 \(\epsilon\) 如 NECK 的选取，\(\#\mathcal C\le N\)。本文证明
\[
                 u(x)\le C(1+r(x))^{-4},\qquad
                 \sum_{r(x)\ge R}u(x)^2\le C(1+R)^{-4}.             \tag{A}
\]
常数只依赖 \(M,\epsilon\)。所需先验为
\[
                 u(x)\le C_0(1+r(x))^{-4+\sigma},\qquad
                 \sigma=1/100.                                    \tag{B}
\]
[Maxwell 去点证明](MAXWELL.md) 从 NECK (18) 第一式得到 (B)。下文从 (B) 推 (A) 的部分只用单个局部规范，不需全局选规、多个核心的分组或连接的连续紧性。

## 1　固定球上构造定量调和近似

固定格点 \(x\)，令 \(R=r(x)\) 充分大，\(h=1/R\)，以 \(x\) 为原点，格距变到 \(h\)。写 \(G(z)=R^4F(x+Rz)\) 于格点，用半开立方作常值延拓，以下记此延拓为 \(G_h\)。在 \(\|z\|_\infty<1/3\) 中有 \(r(x+Rz)\ge R/3\)，多付有限格步不影响估计。各式的 \(C\) 可增大，独立于 \(x,R,U\)。从 [DIFFUSE (3)–(5)](../shell-extension/DIFFUSE.md)，
\[
 \sup |G|\le CR^\sigma,\qquad
 \sup |LG|\le C R^{-4+2\sigma},\qquad
 L^0|G|^2\le C R^{-4+3\sigma}.                                     \tag{1}
\]
这里 \(L,L^0\) 都未除 \(h^2\)。第二项用每个 \(db,WF\) 的模由有限个近邻曲率乘积上控，第三项来自 \(L^0\) 的模平方恒等式。

在此坐标盒沿 [BUBBLE 第 1 节](../shell-extension/BUBBLE.md) 的轴向树规范，有 \(|U_i-1|\le C R^{-3+\sigma}\)。在固定稍小盒中，用 \(\eta^2G\) 测 \(LG\)，\(\eta\) 为等于一的内截断，邻差至多 \(Ch\)，即得
\[
       \sum_i\|(T_i-I)G/h\|_{2,h}\le C R^\sigma .
\]
事实上平方法的右端至多 \(C(R^{-2+3\sigma}+R^{2\sigma})\)。这里 \(\|\cdot\|_{2,h}\) 的体积权是 \(h^4\)。因链接与单位元的差，改为普通前后差商仍有同样上界。用 \(d_h^+\) 表示普通前差商外乘，\(\delta_h^-\) 表示其收缩伴随。由 \(dF=0,d^*F=b\) 及上述选规，
\[
             |d_h^+G|+|\delta_h^-G|\le C R^{-2+2\sigma}.              \tag{2}
\]
逐项的链接误差为 \(O(h^{-1}R^{-3+\sigma}R^\sigma)\)，径向项为 \(O(R^5 R^{-8+2\sigma})\)。

令 \(\mathcal B=B(0,1/4)\)，\(\delta\) 表示连续的 \(d\) 的形式伴随。所有用到的格点与路径都在较大盒内部。取连续 \(H^{-1}(\mathcal B)\) 范数，有
\[
             \|dG_h\|_{H^{-1}}+\|\delta G_h\|_{H^{-1}}
                     \le C R^{-1+\sigma}=:e .                        \tag{3}
\]
为说明这一点，前差商是沿 \(i\) 方向长度 \(h\) 的正向平均的分布导数。阶梯延拓与其平均在内域的二范数差至多 \(h\|\nabla_{h,i}^+ G\|_{2,h}\)，右侧用稍大域。确实 \(s\in[0,h]\) 平移的差的平方积分，逐个小立方最多付 \(s/h\) 乘相邻差的平方积分。反向平均也一样。故 (2) 与普通差商二范数界推出 (3)。

在 \(\mathcal B\) 中将 \(G_h\) 按 \(L^2\) 正交投影到各分量均调和的二形式，记作 \(Q\)。有
\[
       \|G_h-Q\|_{L^2(\mathcal B)}\le C e .
\]
确实调和子空间恰为 \(\Delta C_c^\infty(\mathcal B)\) 像的正交补。对试二形式 \(\psi\)，由 \(-\Delta=d\delta+\delta d\) 及 (3)，
\[
 |\langle G_h,\Delta\psi\rangle|
      \le C e\|\psi\|_{H^2}\le C' e\|\Delta\psi\|_2 .
\]
末步用两次分部积分的 \(\|\nabla^2\psi\|_2=\|\Delta\psi\|_2\) 和固定球上的 Poincaré。由此在 \(B(0,3/16)\)
\[
     |Q|+|\nabla Q|\le CR^\sigma,\qquad |dQ|+|\delta Q|\le C e .      \tag{4}
\]
后两项的 \(H^{-1}(\mathcal B)\) 范数由 (3) 和投影误差控制。它们本身调和，故可用固定小半径的光滑径向平均精确求值，其中测试函数的 \(H^1\) 范数一致有界。

## 2　从内球的近似次调和到格点均值

置 \(f=|Q|\)。由 [DIFFUSE 第 3 节的投影](../shell-extension/DIFFUSE.md)，\(\nabla Q\) 到外乘与收缩两代数核之交的距离至多 \(C e\)。故
\[
      |\nabla f|\le \sqrt{2/3}|\nabla Q|+C e,\qquad
      \Delta f^2=2|\nabla Q|^2\ge 3|\nabla f|^2-C R^{-1+2\sigma}
\]
几乎处处成立。置 \(V=(f^2+R^{-1/2})^{1/4}\)。作 [BUBBLE 第 2 节](../shell-extension/BUBBLE.md) 的链式计算，负梯度项被吸收，得到
\[
       \Delta V\ge -C R^{-1+2\sigma+3/8},\qquad
       |V-\sqrt f|\le R^{-1/8}.
\]
将上式误差乘 \(|z|^2/8\) 加到 \(V\) 可用次调和均值不等式。写 \(B=B(0,1/8)\)，因
\(\fint_B |\sqrt f-\sqrt{|G_h|}|\le C\|Q-G_h\|_2^{1/2}\)，可得
\[
                    \sqrt{|Q(0)|}\le \fint_B\sqrt{|G_h|}+C R^{-1/8}. \tag{5}
\]

还须单独控制格点中心。令 \(X_k\) 为从零出发、步长为 \(h\) 的八邻简单随机游走，\(\tau\) 是首次退出 \(B\) 的时刻，\(m=\lfloor R^{8/5}\rfloor\)。由 (1) 和 \(L^0=8(I-P)\)，
\[
 |G(0)|^2\le E|G(X_{\tau\wedge m})|^2+C m R^{-4+3\sigma}.
\]
按 \(|X_k|^2-kh^2\) 的鞅有 \(\Pr(\tau\le m)\le 64mh^2\)，退出贡献至多 \(C R^{2\sigma}mh^2\)。对走满 \(m\) 步且未退出的部分，把每个格点的质量均匀摊在对应半开小立方。所得次概率密度至多 \(C h^{-4}m^{-2}\le C R^{4/5}\)，支撑在 \(B(0,3/16)\) 内。这里用自由游走热核的上界，杀死的核更小。于是用 \(|Q|^2\) 替换 \(|G_h|^2\) 的总误差至多
\[
           C R^{4/5}\,\|G_h-Q\|_2 (\|G_h\|_2+\|Q\|_2)
                             \le C R^{-1/5+2\sigma}.
\]
而 \(\sup|\nabla|Q|^2|\le C R^{2\sigma}\)，摊开后的第一矩至多 \(h\sqrt m+2h\)，故再换成 \(|Q(0)|^2\) 的误差也是 \(O(R^{-1/5+2\sigma})\)。综合得
\[
          |G(0)|^2\le |Q(0)|^2+C R^{-1/5+2\sigma}.
\]
取四次根的损失至多 \(C R^{-9/200}\)。与 (5) 合并并除以 \(R^2\)，给出原格上的均值估计
\[
       \sqrt{u(x)}\le \fint_B\sqrt{u(x+\lfloor Rz\rfloor)}\,dz
                                    +C R^{-2-1/25}.                  \tag{6}
\]
各坐标取下整，平均是概率权。此处 \(R\) 不必是整数。

## 3　多中心比较

取 \(\lambda=1/50\)。对每个核心 \(c\) 先在 \(y\ne c\) 处定义
\[
       g_c(y)=|y-c|^{-2}-\tfrac12|y-c|^{-2-\lambda}.
\]
限制到格点时再置 \(g_c(c)=1\)，因此格上处处为正。记 \(g=\sum_{c\in\mathcal C} g_c\)。对 \(R=r(x)\) 充分大，连续球 \(B(x,R/8)\) 中
\[
        \Delta g=-\tfrac12(2+\lambda)\lambda
                       \sum_c |y-c|^{-4-\lambda}\le -c_* R^{-4-\lambda}
\]
其中下端只要保留一个最近核心。由均值不等式，或加 \(c_* R^{-4-\lambda}|y-x|^2/8\) 得超调和函数，
\[
      g(x)-\fint_B g(x+Rz)\,dz\ge c' R^{-2-\lambda}.
\]
取整误差由 \(|\nabla g|\le C N R^{-3}\) 上控，故在可能增大的统一阈值以上，
\[
       g(x)-\fint_B g(x+\lfloor Rz\rfloor)\,dz\ge c'' R^{-2-\lambda}.
\]
取 \(K\) 充分大，使 (6) 的误差在上述阈值外严格小于 \(K c''R^{-2-\lambda}\)，且在阈值内有 \(\sqrt u\le K g\)，后者利用格上 \(\sup u\le 2\sqrt6\) 与最近核心项的正下界。若 \(\sqrt u-Kg\) 有正上确界，因每个场的核心数有限且两项均趋零，该上确界在远区某格点取得。该点的值由 (6) 严格小于周围值的概率平均，矛盾。故 \(\sqrt u\le Kg\le C(1+r)^{-2}\)。按最近核心分摊并求和得到 (A)。

本证明的 \(C\) 用到了 (B) 的常数，未给出单一驻点有效的最小尺度，也未归类有限作用驻点。作用的代数衰减发生在驻点的格距单位中。
